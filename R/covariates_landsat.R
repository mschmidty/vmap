#' Compute standard vegetation spectral indices from Landsat surface reflectance
#'
#' Appends `ndvi`, `nbr`, `ndmi`, and `evi` layers to a 6-band Landsat surface
#' reflectance `SpatRaster` (`blue`, `green`, `red`, `nir`, `swir1`, `swir2`,
#' scaled to `[0, 1]`). Preserves input CRS, resolution, and grid alignment.
#'
#' @param sr_rast A 6-layer `terra::SpatRaster` named `blue`, `green`, `red`,
#'   `nir`, `swir1`, `swir2` in reflectance units `[0, 1]`.
#'
#' @return A 10-layer `terra::SpatRaster` containing the 6 reflectance bands
#'   plus `ndvi`, `nbr`, `ndmi`, and `evi`.
compute_landsat_indices <- function(sr_rast) {
  blue <- sr_rast[["blue"]]
  red <- sr_rast[["red"]]
  nir <- sr_rast[["nir"]]
  swir1 <- sr_rast[["swir1"]]
  swir2 <- sr_rast[["swir2"]]

  ndvi <- (nir - red) / (nir + red)
  nbr <- (nir - swir2) / (nir + swir2)
  ndmi <- (nir - swir1) / (nir + swir1)
  evi <- 2.5 * (nir - red) / (nir + 6 * red - 7.5 * blue + 1)

  out <- c(sr_rast, ndvi, nbr, ndmi, evi)
  names(out) <- c(names(sr_rast), "ndvi", "nbr", "ndmi", "evi")
  out
}

#' Compute seasonal Landsat phenology delta features
#'
#' Derives deciduous-vs-evergreen and seasonal moisture contrast indices
#' (`ls_d_ndvi_sum_fall`, `ls_d_ndvi_sum_spr`, `ls_d_ndmi_sum_fall`,
#' `ls_d_ndvi_sum_win`) on either a plot training data frame or a multi-season
#' `terra::SpatRaster`. Summer bands may be prefixed `ls_` (matching cached
#' summer extraction) or `ls_summer_`.
#'
#' @param x A data frame / `sf` table or `terra::SpatRaster` containing seasonal
#'   Landsat index columns/layers.
#'
#' @return `x` with any computable `ls_d_*` phenology delta columns/layers
#'   appended.
compute_phenology_deltas <- function(x) {
  nm <- names(x)
  sum_ndvi <- if ("ls_ndvi" %in% nm) {
    "ls_ndvi"
  } else if ("ls_summer_ndvi" %in% nm) {
    "ls_summer_ndvi"
  } else {
    NULL
  }
  sum_ndmi <- if ("ls_ndmi" %in% nm) {
    "ls_ndmi"
  } else if ("ls_summer_ndmi" %in% nm) {
    "ls_summer_ndmi"
  } else {
    NULL
  }

  pairs <- list(
    ls_d_ndvi_sum_fall = c(sum_ndvi, "ls_fall_ndvi"),
    ls_d_ndvi_sum_spr = c(sum_ndvi, "ls_spring_ndvi"),
    ls_d_ndmi_sum_fall = c(sum_ndmi, "ls_fall_ndmi"),
    ls_d_ndvi_sum_win = c(sum_ndvi, "ls_winter_ndvi")
  )

  if (inherits(x, "SpatRaster")) {
    extra <- list()
    for (out_nm in names(pairs)) {
      p <- pairs[[out_nm]]
      if (length(p) == 2L && all(p %in% nm)) {
        r_diff <- x[[p[[1]]]] - x[[p[[2]]]]
        names(r_diff) <- out_nm
        extra[[out_nm]] <- r_diff
      }
    }
    if (length(extra) > 0L) {
      x <- c(x, terra::rast(extra))
    }
    return(x)
  }

  for (out_nm in names(pairs)) {
    p <- pairs[[out_nm]]
    if (length(p) == 2L && all(p %in% nm)) {
      x[[out_nm]] <- as.numeric(x[[p[[1]]]]) - as.numeric(x[[p[[2]]]])
    }
  }
  x
}

#' Build a growing-season Landsat Collection 2 L2 composite COG via STAC
#'
#' Queries Microsoft Planetary Computer `landsat-c2-l2` via `rstac`, streams
#' cloud-masked observations through `gdalcubes` directly onto `template_grid`
#' (`EPSG:5070`, 30 m USGS ARD / NLCD grid), applies official Collection 2 L2
#' surface reflectance scaling (`DN * 0.0000275 - 0.2`), appends `ndvi`, `nbr`,
#' `ndmi`, and `evi`, writes a ZSTD-compressed Cloud-Optimized GeoTIFF to
#' `out_path`, removes temporary files, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` from [make_template_grid()] in
#'   `EPSG:5070` (30 m resolution, meters).
#' @param year Integer target growing-season year (e.g. `2024L`).
#' @param out_path Character destination `.tif` path for the output COG.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param mask_snow Logical; if `TRUE` mask QA_PIXEL bits `0:5` (including snow),
#'   otherwise mask bits `0:4` (retaining snow-understory winter scenes).
#' @param stac_url Character STAC API endpoint. Defaults to Planetary Computer.
#' @param collection Character STAC collection ID. Defaults to `"landsat-c2-l2"`.
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character path `out_path` to the aligned 10-band COG.
build_landsat_composite <- function(
  template_grid,
  year,
  out_path,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_tile = 4L,
  mask_snow = TRUE,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  ext_5070 <- terra::ext(template_grid)
  res_5070 <- terra::res(template_grid)
  bbox_4326 <- sf::st_as_sfc(sf::st_bbox(
    as.vector(ext_5070)[c("xmin", "ymin", "xmax", "ymax")],
    crs = sf::st_crs(terra::crs(template_grid))
  )) |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  start_yr <- if (start_mmdd > end_mmdd) {
    as.integer(year) - 1L
  } else {
    as.integer(year)
  }
  t0 <- sprintf("%04d-%s", start_yr, start_mmdd)
  t1 <- sprintf("%04d-%s", as.integer(year), end_mmdd)

  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(
        bbox_4326[["xmin"]],
        bbox_4326[["ymin"]],
        bbox_4326[["xmax"]],
        bbox_4326[["ymax"]]
      ),
      datetime = sprintf("%sT00:00:00Z/%sT23:59:59Z", t0, t1),
      limit = 500
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  # Filter cloud cover and exclude Landsat 7 SLC-off when L8/L9 are available
  keep_idx <- purrr::map_lgl(items$features, function(ft) {
    cc <- ft$properties$`eo:cloud_cover`
    plat <- ft$properties$platform
    ok_cc <- is.null(cc) || cc <= max_cloud_cover
    ok_plat <- as.integer(year) < 2013L || !identical(plat, "landsat-7")
    ok_cc && ok_plat
  })
  items$features <- items$features[keep_idx]

  if (length(items$features) == 0L) {
    stop(
      sprintf(
        "No Landsat C2 L2 STAC items found for %s..%s with cloud cover <= %s%%.",
        t0,
        t1,
        max_cloud_cover
      ),
      call. = FALSE
    )
  }

  # Cap to clearest scenes per WRS-2 Path/Row for fast regional compositing
  if (!is.null(max_scenes_per_tile) && is.finite(max_scenes_per_tile)) {
    meta_rows <- purrr::imap(items$features, function(ft, i) {
      wrs <- paste0(
        ft$properties$`landsat:wrs_path`,
        "_",
        ft$properties$`landsat:wrs_row`
      )
      cc <- ft$properties$`eo:cloud_cover`
      tibble::tibble(
        idx = i,
        wrs = wrs,
        cloud = if (is.null(cc)) 50 else as.numeric(cc)
      )
    }) |>
      dplyr::bind_rows()
    keep_s <- meta_rows |>
      dplyr::arrange(.data$wrs, .data$cloud) |>
      dplyr::group_by(.data$wrs) |>
      dplyr::slice_head(n = as.integer(max_scenes_per_tile)) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")
    items$features <- items$features[keep_s]
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

  assets <- c("blue", "green", "red", "nir08", "swir16", "swir22", "qa_pixel")
  ic <- gdalcubes::stac_image_collection(
    signed$features,
    asset_names = assets,
    url_fun = function(x) paste0("/vsicurl/", x)
  )

  # Mask QA_PIXEL bits 0:5 (including snow) or 0:4 (clouds/shadow only, for winter)
  qa_bits <- if (isTRUE(mask_snow)) 0:5 else 0:4
  qa_mask <- gdalcubes::image_mask(
    "qa_pixel",
    bits = qa_bits,
    values = 0,
    invert = TRUE
  )

  view <- gdalcubes::cube_view(
    srs = "EPSG:5070",
    extent = list(
      left = as.numeric(ext_5070$xmin),
      right = as.numeric(ext_5070$xmax),
      bottom = as.numeric(ext_5070$ymin),
      top = as.numeric(ext_5070$ymax),
      t0 = t0,
      t1 = t1
    ),
    dx = res_5070[[1]],
    dy = res_5070[[2]],
    dt = "P1Y",
    aggregation = "median",
    resampling = "bilinear"
  )

  tmp_dir <- tempfile("landsat_cube_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gdalcubes::gdalcubes_options(parallel = as.integer(threads))

  cube <- gdalcubes::raster_cube(ic, view, mask = qa_mask) |>
    gdalcubes::select_bands(c(
      "blue",
      "green",
      "red",
      "nir08",
      "swir16",
      "swir22"
    )) |>
    gdalcubes::reduce_time(c(
      "median(blue)",
      "median(green)",
      "median(red)",
      "median(nir08)",
      "median(swir16)",
      "median(swir22)"
    ))

  raw_tif <- gdalcubes::write_tif(cube, dir = tmp_dir, prefix = "ls_")[[1]]

  # Scale Landsat C2 L2 surface reflectance DN -> [0, 1] and append indices
  r_dn <- terra::rast(raw_tif)
  names(r_dn) <- c("blue", "green", "red", "nir", "swir1", "swir2")
  r_sr <- terra::clamp(
    r_dn * 0.0000275 - 0.2,
    lower = 0,
    upper = 1,
    values = TRUE
  )
  r_out <- compute_landsat_indices(r_sr)

  write_zstd_cog(r_out, out_path)

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Build a multi-season Landsat C2 L2 + phenology-delta 30m COG for a tile
#'
#' Builds aligned seasonal composites (summer named `ls_*` to match cached
#' training tables; other seasons named `ls_<season>_*`), appends phenology
#' deltas via [compute_phenology_deltas()], writes a single ZSTD COG to
#' `out_path`, and deletes intermediate seasonal rasters.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param seasons_cfg Named list of season specs (`start_mmdd`, `end_mmdd`,
#'   `max_cloud_cover`, `mask_snow`).
#' @param out_path Character destination `.tif` path.
#' @param summer_cog_path Optional existing aligned summer COG path to reuse.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID.
#' @param threads Integer `gdalcubes` worker threads.
#'
#' @return Character `out_path` to the aligned multi-season Landsat COG.
build_landsat_seasonal_composite <- function(
  template_grid,
  year,
  seasons_cfg,
  out_path,
  summer_cog_path = NULL,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  tmp_dir <- tempfile("ls_seas_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  season_rasts <- purrr::imap(seasons_cfg, function(scfg, sname) {
    path_i <- if (
      identical(sname, "summer") &&
        !is.null(summer_cog_path) &&
        file.exists(summer_cog_path)
    ) {
      summer_cog_path
    } else {
      build_landsat_composite(
        template_grid = template_grid,
        year = year,
        out_path = file.path(tmp_dir, paste0(sname, ".tif")),
        start_mmdd = scfg$start_mmdd,
        end_mmdd = scfg$end_mmdd,
        max_cloud_cover = scfg$max_cloud_cover,
        max_scenes_per_tile = max(
          2L,
          as.integer(scfg$max_scenes_per_tile %||% 2L)
        ),
        mask_snow = if (is.null(scfg$mask_snow)) {
          TRUE
        } else {
          isTRUE(scfg$mask_snow)
        },
        stac_url = stac_url,
        collection = collection,
        threads = threads
      )
    }

    r <- terra::rast(path_i)
    assert_grid_aligned(r, template_grid, check_extent = TRUE)
    pref <- if (identical(sname, "summer")) "ls_" else paste0("ls_", sname, "_")
    names(r) <- paste0(pref, names(r))
    r
  })

  stacked <- do.call(c, unname(season_rasts)) |>
    compute_phenology_deltas()

  write_zstd_cog(stacked, out_path)

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Extract Landsat composite covariates matched to each plot's observation year
#'
#' Extracts mean surface reflectance and spectral index values within a
#' circular buffer around each plot (default 30 m radius in `EPSG:5070`,
#' matching Landsat 30 m / FIA & AIM plot footprints) using `exactextractr`, or
#' point values when `buffer_m = 0`.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` with columns
#'   `source`, `source_plot_id`, and `obs_year`.
#' @param composite_paths Named character vector of Landsat COG paths named by
#'   4-digit year (e.g. `c("2024" = "outputs/landsat_2024.tif")`).
#' @param buffer_m Numeric extraction buffer radius in meters. Defaults to `30`.
#'
#' @return A tibble with `source`, `source_plot_id`, `obs_year`, and extracted
#'   `ls_<band>` columns for plots whose `obs_year` is present in
#'   `composite_paths`.
extract_landsat_at_plots <- function(plots_sf, composite_paths, buffer_m = 30) {
  years_avail <- intersect(
    as.character(unique(plots_sf$obs_year)),
    names(composite_paths)
  )
  if (length(years_avail) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    ))
  }

  purrr::map(years_avail, function(yr) {
    r <- terra::rast(composite_paths[[yr]])
    sub_plots <- plots_sf[as.character(plots_sf$obs_year) == yr, ]

    if (!terra::same.crs(r, sf::st_crs(sub_plots)$wkt)) {
      stop("Plot CRS does not match Landsat composite CRS.", call. = FALSE)
    }

    vals <- if (buffer_m > 0) {
      polys <- sf::st_buffer(sub_plots, dist = buffer_m)
      exactextractr::exact_extract(
        r,
        polys,
        fun = "mean",
        progress = FALSE
      ) |>
        stats::setNames(paste0("ls_", names(r)))
    } else {
      ex <- terra::extract(r, terra::vect(sub_plots), ID = FALSE)
      stats::setNames(ex, paste0("ls_", names(r)))
    }

    dplyr::bind_cols(
      sub_plots |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      tibble::as_tibble(vals)
    )
  }) |>
    dplyr::bind_rows()
}
