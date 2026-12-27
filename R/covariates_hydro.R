#' Names of 3DEP hydrologic and multi-scale valley topography predictors
#'
#' Lists the 6 hydrologic/valley-bottom terrain features derived from the 30 m
#' USGS 3DEP DEM: fine (`150 m`) and broad (`1500 m`) topographic position
#' indices, height above nearest local drainage (`hand_250m`, `hand_1000m`),
#' valley cold-air depth (`valley_depth_1000m`), and Topographic Wetness Index
#' (`twi_30m`).
#'
#' @return Character vector of 6 predictor names.
hydro_feature_names <- function() {
  c(
    "tpi_150m",
    "tpi_1500m",
    "hand_250m",
    "hand_1000m",
    "valley_depth_1000m",
    "twi_30m"
  )
}

#' Compute hydrologic and multi-scale valley topography derivatives from a 30 m DEM
#'
#' Computes 6 terrain-hydrology layers from a buffered projected `EPSG:5070`
#' 30 m DEM `SpatRaster` (`dem`). Broad-scale (`1000 m`, `1500 m`) windows are
#' evaluated on a `3x` aggregated (`90 m`) DEM and bilinearly resampled back to
#' 30 m for a ~9x speedup with virtually identical macro-valley values.
#'
#' @param dem Single-layer projected `terra::SpatRaster` of elevation in meters
#'   (recommended: buffered by at least `1800 m` beyond target extent).
#'
#' @return A 6-layer `terra::SpatRaster` aligned to `dem` with layer names from
#'   [hydro_feature_names()].
compute_hydro_derivatives <- function(dem) {
  r_cell <- terra::res(dem)[[1]]

  mk_circle_w <- function(r_obj, radius_m) {
    r_px <- terra::res(r_obj)[[1]]
    max_rad <- max(
      r_px,
      floor((min(terra::nrow(r_obj), terra::ncol(r_obj)) - 1L) * 0.45) * r_px
    )
    rad <- min(max(radius_m, 2 * r_px), max_rad)
    w <- terra::focalMat(r_obj, rad, type = "circle")
    w[w > 0] <- 1
    w[w == 0] <- NA
    w
  }

  # Fine 150 m TPI & 250 m HAND at native 30 m resolution
  w150 <- mk_circle_w(dem, 150)
  tpi_150 <- dem - terra::focal(dem, w = w150, fun = "mean", na.rm = TRUE)

  w250 <- mk_circle_w(dem, 250)
  min_250 <- terra::focal(dem, w = w250, fun = "min", na.rm = TRUE)
  hand_250 <- terra::ifel(dem - min_250 < 0, 0, dem - min_250)

  # Broad 1000 m HAND / valley depth & 1500 m TPI on 3x aggregated (~90 m) DEM
  agg_fac <- if (terra::nrow(dem) >= 36L && terra::ncol(dem) >= 36L) 3L else 1L
  dem_c <- if (agg_fac > 1L) {
    terra::aggregate(dem, fact = agg_fac, fun = "mean", na.rm = TRUE)
  } else {
    dem
  }

  w1000 <- mk_circle_w(dem_c, 1000)
  min_1000_c <- terra::focal(dem_c, w = w1000, fun = "min", na.rm = TRUE)
  max_1000_c <- terra::focal(dem_c, w = w1000, fun = "max", na.rm = TRUE)

  w1500 <- mk_circle_w(dem_c, 1500)
  mean_1500_c <- terra::focal(dem_c, w = w1500, fun = "mean", na.rm = TRUE)

  if (agg_fac > 1L) {
    min_1000 <- terra::resample(min_1000_c, dem, method = "bilinear")
    max_1000 <- terra::resample(max_1000_c, dem, method = "bilinear")
    mean_1500 <- terra::resample(mean_1500_c, dem, method = "bilinear")
  } else {
    min_1000 <- min_1000_c
    max_1000 <- max_1000_c
    mean_1500 <- mean_1500_c
  }

  hand_1000 <- terra::ifel(dem - min_1000 < 0, 0, dem - min_1000)
  vdepth_1000 <- terra::ifel(max_1000 - dem < 0, 0, max_1000 - dem)
  tpi_1500 <- dem - mean_1500

  # Topographic Wetness Index via D8 flow accumulation on 30 m DEM
  fdir <- terra::terrain(dem, v = "flowdir")
  facc <- terra::flowAccumulation(fdir)
  slope_rad <- terra::terrain(dem, v = "slope", unit = "radians")
  twi <- log((facc + 1) * (r_cell * r_cell) / (tan(slope_rad) + 0.01))

  out <- c(tpi_150, tpi_1500, hand_250, hand_1000, vdepth_1000, twi)
  names(out) <- c(
    "tpi_150m",
    "tpi_1500m",
    "hand_250m",
    "hand_1000m",
    "valley_depth_1000m",
    "twi_30m"
  )
  out
}

#' Extract 3DEP hydrologic & valley-bottom topography at plots via STAC
#'
#' Queries Microsoft Planetary Computer `3dep-seamless` (30 m), groups plots
#' into 25 km × 25 km spatial blocks (padded by `2 km` for clean 1.5 km focal
#' windows & D8 flow accumulation), computes [compute_hydro_derivatives()] per
#' block in parallel PSOCK workers, and extracts values at exact plot coords.
#'
#' @param plots_sf An `sf` point data frame (`EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param block_m Numeric spatial grouping tile size in meters (`25000` default).
#' @param workers Integer PSOCK workers. Defaults to `8L`.
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"3dep-seamless"`).
#' @param gsd Numeric nominal 3DEP GSD (`30`).
#'
#' @return Tibble keyed by `source`, `source_plot_id`, `obs_year` with the 6
#'   columns in [hydro_feature_names()].
extract_3dep_hydro_at_plots <- function(
  plots_sf,
  block_m = 25000,
  workers = 8L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "3dep-seamless",
  gsd = 30
) {
  cols <- hydro_feature_names()
  if (nrow(plots_sf) == 0L) {
    out <- tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    )
    for (nm in cols) {
      out[[nm]] <- numeric()
    }
    return(out)
  }

  pts_5070 <- sf::st_transform(plots_sf, "EPSG:5070")
  xy <- sf::st_coordinates(pts_5070)
  blk_id <- paste(
    floor(xy[, 1] / block_m),
    floor(xy[, 2] / block_m),
    sep = "_"
  )
  groups <- split(seq_len(nrow(pts_5070)), blk_id)

  # Query 3DEP STAC tiles covering the whole AOI once and sign fresh URLs
  bb_4326 <- sf::st_bbox(sf::st_transform(pts_5070, 4326))
  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(
        bb_4326[["xmin"]] - 0.05,
        bb_4326[["ymin"]] - 0.05,
        bb_4326[["xmax"]] + 0.05,
        bb_4326[["ymax"]] + 0.05
      ),
      limit = 500
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  feats <- purrr::keep(items$features, function(f) {
    g <- f$properties$gsd
    !is.null(g) && abs(as.numeric(g) - gsd) < 1
  })
  if (length(feats) == 0L) {
    feats <- items$features
  }
  items$features <- feats
  signed <- rstac::items_sign(
    items,
    sign_fn = rstac::sign_planetary_computer()
  )
  item_info <- purrr::map(signed$features, function(f) {
    list(href = f$assets$data$href, bbox = as.numeric(f$bbox))
  })

  # Build self-contained tasks per 25 km block
  tasks <- lapply(groups, function(idx) {
    sub_p <- pts_5070[idx, ]
    b5070 <- sf::st_bbox(sub_p)
    pad <- 2000
    ext_vec <- c(
      floor((b5070[["xmin"]] - pad) / 30) * 30 + 15,
      ceiling((b5070[["xmax"]] + pad) / 30) * 30 + 15,
      floor((b5070[["ymin"]] - pad) / 30) * 30 + 15,
      ceiling((b5070[["ymax"]] + pad) / 30) * 30 + 15
    )
    poly_5070 <- sf::st_as_sfc(sf::st_bbox(
      c(
        xmin = ext_vec[1],
        ymin = ext_vec[3],
        xmax = ext_vec[2],
        ymax = ext_vec[4]
      ),
      crs = "EPSG:5070"
    ))
    b4326 <- sf::st_bbox(sf::st_transform(poly_5070, 4326))
    hrefs <- vapply(
      item_info,
      function(it) {
        ov <- it$bbox[1] <= b4326[["xmax"]] &&
          it$bbox[3] >= b4326[["xmin"]] &&
          it$bbox[2] <= b4326[["ymax"]] &&
          it$bbox[4] >= b4326[["ymin"]]
        if (ov) it$href else NA_character_
      },
      character(1)
    )
    hrefs <- stats::na.omit(hrefs)
    list(
      meta = sub_p |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      xy = sf::st_coordinates(sub_p),
      ext_vec = ext_vec,
      hrefs = as.character(hrefs)
    )
  })

  run_one <- function(task, hydro_fn, col_names) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")
    terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "45")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "3")

    if (length(task$hrefs) == 0L) {
      return(NULL)
    }
    tmpl <- terra::rast(
      xmin = task$ext_vec[1],
      xmax = task$ext_vec[2],
      ymin = task$ext_vec[3],
      ymax = task$ext_vec[4],
      resolution = 30,
      crs = "EPSG:5070"
    )
    vrt_src <- terra::vrt(paste0("/vsicurl/", task$hrefs))
    dem <- tryCatch(
      terra::project(vrt_src, tmpl, method = "bilinear"),
      error = function(e) NULL
    )
    if (is.null(dem)) {
      return(NULL)
    }
    h_stk <- hydro_fn(dem)
    pts_v <- terra::vect(task$xy, type = "points", crs = "EPSG:5070")
    ex <- terra::extract(h_stk, pts_v, method = "bilinear", ID = FALSE)
    dplyr::bind_cols(
      task$meta,
      tibble::as_tibble(ex[, col_names, drop = FALSE])
    )
  }

  n_w <- min(as.integer(workers), length(tasks))
  res_list <- if (n_w > 1L) {
    cl <- parallel::makeCluster(n_w)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::parLapply(
      cl,
      tasks,
      run_one,
      hydro_fn = compute_hydro_derivatives,
      col_names = cols
    )
  } else {
    lapply(
      tasks,
      run_one,
      hydro_fn = compute_hydro_derivatives,
      col_names = cols
    )
  }

  res_df <- dplyr::bind_rows(purrr::compact(res_list))
  # Preserve input row order and handle any missed plots cleanly as NA
  plots_sf |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id", "obs_year") |>
    dplyr::left_join(
      res_df |>
        dplyr::distinct(
          .data$source,
          .data$source_plot_id,
          .data$obs_year,
          .keep_all = TRUE
        ),
      by = c("source", "source_plot_id", "obs_year")
    )
}

#' Build an aligned 6-band 3DEP hydrologic topography 30 m COG for a tile
#'
#' Streams a 2 km-buffered 30 m 3DEP DEM for `template_grid` (`EPSG:5070`),
#' computes [compute_hydro_derivatives()], crops to `template_grid`, writes a
#' ZSTD COG to `out_path`, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param out_path Character destination `.tif` path.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID (`"3dep-seamless"`).
#' @param gsd Numeric nominal 3DEP GSD (`30`).
#'
#' @return Character `out_path`.
build_3dep_hydro_raster_stack <- function(
  template_grid,
  out_path,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "3dep-seamless",
  gsd = 30
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  e <- terra::ext(template_grid)
  res_m <- terra::res(template_grid)[[1]]
  pad <- 2010 # multiple of 30 m (> 1500 m max focal radius)
  buf_grid <- terra::rast(
    xmin = e$xmin - pad,
    xmax = e$xmax + pad,
    ymin = e$ymin - pad,
    ymax = e$ymax + pad,
    resolution = res_m,
    crs = terra::crs(template_grid)
  )

  poly_4326 <- terra::project(
    terra::as.polygons(terra::ext(buf_grid), crs = terra::crs(buf_grid)),
    "EPSG:4326"
  )
  b4 <- terra::ext(poly_4326)
  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(b4$xmin - 0.02, b4$ymin - 0.02, b4$xmax + 0.02, b4$ymax + 0.02),
      limit = 100
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  feats <- purrr::keep(items$features, function(f) {
    g <- f$properties$gsd
    !is.null(g) && abs(as.numeric(g) - gsd) < 1
  })
  if (length(feats) == 0L) {
    feats <- items$features
  }
  items$features <- feats
  signed <- rstac::items_sign(
    items,
    sign_fn = rstac::sign_planetary_computer()
  )
  hrefs <- vapply(signed$features, function(f) f$assets$data$href, character(1))

  vrt_src <- terra::vrt(paste0("/vsicurl/", hrefs))
  dem_buf <- terra::project(vrt_src, buf_grid, method = "bilinear")
  hydro_buf <- compute_hydro_derivatives(dem_buf)
  hydro_crop <- terra::crop(hydro_buf, template_grid)
  names(hydro_crop) <- hydro_feature_names()

  write_zstd_cog(hydro_crop, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
