#' Scale Sentinel-2 L2A reflectance DN accounting for ESA Processing Baseline offset
#'
#' Starting with Sentinel-2 Processing Baseline `04.00` (January 25, 2022, plus
#' Collection-1 reprocessed archives), ESA added a `+1000` BOA_ADD_OFFSET to
#' L2A reflectance digital numbers. Applies `(dn - 1000) / 10000` when
#' `processing_baseline >= 4.0` and `dn / 10000` otherwise, clamped to `[0, 1]`.
#'
#' @param dn Numeric vector or `terra::SpatRaster` of Sentinel-2 L2A reflectance
#'   DNs.
#' @param processing_baseline Character or numeric ESA `s2:processing_baseline`
#'   version (e.g. `"05.11"`, `"03.00"`, or `NA`).
#' @param apply_pb4_offset Logical; `TRUE` for Planetary Computer raw ESA DNs
#'   (where `PB >= 4.0` includes `+1000`), `FALSE` for Element 84 Earth Search
#'   COGs (which pre-subtract the `+1000` offset during COG generation).
#'
#' @return Scaled surface reflectance in `[0, 1]` matching the type of `dn`.
scale_s2_reflectance <- function(
  dn,
  processing_baseline,
  apply_pb4_offset = TRUE
) {
  pb_num <- suppressWarnings(as.numeric(processing_baseline))
  has_offset <- isTRUE(apply_pb4_offset) &&
    isTRUE(!is.na(pb_num) && pb_num >= 4.0)
  if (inherits(dn, "SpatRaster")) {
    sr <- if (has_offset) (dn - 1000) / 10000 else dn / 10000
    return(terra::clamp(sr, lower = 0, upper = 1, values = TRUE))
  }
  sr <- if (has_offset) {
    (as.numeric(dn) - 1000) / 10000
  } else {
    as.numeric(dn) / 10000
  }
  ifelse(is.na(sr), NA_real_, pmin(pmax(sr, 0), 1))
}

#' Compute Sentinel-2 Red-Edge vegetation and moisture indices
#'
#' Appends `ndre1` (`(B8A - B05) / (B8A + B05)`), `ndre2`
#' (`(B8A - B06) / (B8A + B06)`), `cire` (`B07 / max(B05, 0.005) - 1`), and
#' `ndmi_n` (`(B8A - B11) / (B8A + B11)`) to a 5-band Sentinel-2 surface
#' reflectance `SpatRaster` (`re1`, `re2`, `re3`, `nir_n`, `swir1` in `[0, 1]`).
#'
#' @param sr_rast A 5-layer `terra::SpatRaster` named `re1`, `re2`, `re3`,
#'   `nir_n`, `swir1` in `[0, 1]`.
#'
#' @return A 9-layer `terra::SpatRaster` with the 5 reflectance bands plus
#'   `ndre1`, `ndre2`, `cire`, and `ndmi_n`.
compute_s2_indices <- function(sr_rast) {
  re1 <- sr_rast[["re1"]]
  re2 <- sr_rast[["re2"]]
  re3 <- sr_rast[["re3"]]
  nir_n <- sr_rast[["nir_n"]]
  swir1 <- sr_rast[["swir1"]]

  ndre1 <- (nir_n - re1) / (nir_n + re1)
  ndre2 <- (nir_n - re2) / (nir_n + re2)
  cire <- re3 / terra::clamp(re1, lower = 0.005, values = TRUE) - 1
  ndmi_n <- (nir_n - swir1) / (nir_n + swir1)

  out <- c(sr_rast, ndre1, ndre2, cire, ndmi_n)
  names(out) <- c(names(sr_rast), "ndre1", "ndre2", "cire", "ndmi_n")
  out
}

#' Summarize clear Sentinel-2 L2A Red-Edge scene extractions to plot-year medians
#'
#' @param obs_df Data frame of SCL-masked Sentinel-2 surface reflectance
#'   observations (`[0, 1]`) with `source`, `source_plot_id`, `obs_year`, `re1`,
#'   `re2`, `re3`, `nir_n`, `swir1`.
#' @param prefix Character column prefix (`"s2_"` for summer, `"s2_fall_"` for
#'   fall). Defaults to `"s2_"`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>*` bands, Red-Edge indices, and `<prefix>n_obs`.
summarize_s2_obs <- function(obs_df, prefix = "s2_") {
  metric_cols <- c(
    "re1",
    "re2",
    "re3",
    "nir_n",
    "swir1",
    "ndre1",
    "ndre2",
    "cire",
    "ndmi_n",
    "n_obs"
  )
  if (nrow(obs_df) == 0L) {
    empty_vals <- c(
      rep(list(numeric()), length(metric_cols) - 1L),
      list(integer())
    )
    names(empty_vals) <- paste0(prefix, metric_cols)
    return(dplyr::bind_cols(
      tibble::tibble(
        source = character(),
        source_plot_id = character(),
        obs_year = integer()
      ),
      tibble::as_tibble(empty_vals)
    ))
  }

  out <- obs_df |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c("source", "source_plot_id", "obs_year")))
    ) |>
    dplyr::summarise(
      re1 = stats::median(.data$re1, na.rm = TRUE),
      re2 = stats::median(.data$re2, na.rm = TRUE),
      re3 = stats::median(.data$re3, na.rm = TRUE),
      nir_n = stats::median(.data$nir_n, na.rm = TRUE),
      swir1 = stats::median(.data$swir1, na.rm = TRUE),
      n_obs = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      ndre1 = (.data$nir_n - .data$re1) / (.data$nir_n + .data$re1),
      ndre2 = (.data$nir_n - .data$re2) / (.data$nir_n + .data$re2),
      cire = .data$re3 / pmax(.data$re1, 0.005) - 1,
      ndmi_n = (.data$nir_n - .data$swir1) / (.data$nir_n + .data$swir1)
    ) |>
    dplyr::select(
      "source",
      "source_plot_id",
      "obs_year",
      dplyr::all_of(metric_cols)
    )

  names(out)[-(1:3)] <- paste0(prefix, metric_cols)
  out
}

#' Extract seasonal Sentinel-2 L2A Red-Edge medians at plot locations via STAC
#'
#' Queries Microsoft Planetary Computer `sentinel-2-l2a` for each plot
#' `obs_year`, selects the clearest `max_scenes_per_tile` scenes per MGRS tile,
#' masks cloudy/shadow/snow pixels via the 20 m Scene Classification Layer
#' (`SCL %in% c(4, 5, 6, 7)`), streams the five native 20 m Red-Edge / Narrow-NIR
#' / SWIR1 bands (`B05`, `B06`, `B07`, `B8A`, `B11`), applies per-scene ESA
#' Processing Baseline offset scaling via [scale_s2_reflectance()], and computes
#' plot-year medians and Red-Edge indices (`ndre1`, `ndre2`, `cire`, `ndmi_n`).
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `35`.
#' @param max_scenes_per_tile Integer clearest scenes retained per MGRS tile per
#'   year. Defaults to `2L`.
#' @param mask_snow Logical; if `TRUE` mask SCL snow class `11`. Defaults to
#'   `TRUE`.
#' @param buffer_m Numeric extraction radius in meters (in scene UTM CRS) to
#'   match the 30 m target grid. Defaults to `15`.
#' @param prefix Character column prefix (`"s2_"` or `"s2_fall_"`).
#' @param workers Integer parallel PSOCK workers. Defaults to `16L`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID (`"sentinel-2-l2a"`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>*` bands, Red-Edge indices, and `<prefix>n_obs`.
extract_s2_points_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 35,
  max_scenes_per_tile = 2L,
  mask_snow = TRUE,
  buffer_m = 15,
  prefix = "s2_",
  workers = 16L,
  stac_url = "https://earth-search.aws.element84.com/v1",
  collection = "sentinel-2-l2a"
) {
  if (nrow(plots_sf) == 0L) {
    return(summarize_s2_obs(data.frame(), prefix = prefix))
  }

  plots_4326 <- sf::st_transform(plots_sf, 4326)
  years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))
  valid_scl <- if (isTRUE(mask_snow)) {
    c(4L, 5L, 6L, 7L)
  } else {
    c(4L, 5L, 6L, 7L, 11L)
  }
  is_pc <- grepl("planetarycomputer", stac_url, ignore.case = TRUE)

  band_map <- if (is_pc) {
    c(re1 = "B05", re2 = "B06", re3 = "B07", nir_n = "B8A", swir1 = "B11")
  } else {
    c(
      re1 = "rededge1",
      re2 = "rededge2",
      re3 = "rededge3",
      nir_n = "nir08",
      swir1 = "swir16"
    )
  }
  scl_asset <- if (is_pc) "SCL" else "scl"

  tasks <- list()
  for (yr in years) {
    yr_idx <- which(as.integer(plots_sf$obs_year) == yr)
    yr_plots_4326 <- plots_4326[yr_idx, ]
    yr_coords <- sf::st_coordinates(yr_plots_4326)
    yr_meta <- yr_plots_4326 |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year")
    bb <- sf::st_bbox(yr_plots_4326)
    pad <- 0.01
    q_bb <- c(
      bb[["xmin"]] - pad,
      bb[["ymin"]] - pad,
      bb[["xmax"]] + pad,
      bb[["ymax"]] + pad
    )

    start_yr <- if (start_mmdd > end_mmdd) yr - 1L else yr
    t0 <- sprintf("%04d-%sT00:00:00Z", start_yr, start_mmdd)
    t1 <- sprintf("%04d-%sT23:59:59Z", yr, end_mmdd)

    items <- rstac::stac(stac_url) |>
      rstac::stac_search(
        collections = collection,
        bbox = q_bb,
        datetime = paste0(t0, "/", t1),
        limit = 200
      ) |>
      rstac::ext_query("eo:cloud_cover" <= max_cloud_cover) |>
      rstac::post_request() |>
      rstac::items_fetch()

    meta_rows <- purrr::imap(items$features, function(ft, i) {
      cc <- ft$properties$`eo:cloud_cover`
      sb <- ft$bbox
      ok_cc <- is.null(cc) || cc <= max_cloud_cover
      hits <- any(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (!ok_cc || !hits || is.null(ft$assets[[scl_asset]]$href)) {
        return(NULL)
      }
      mgrs <- ft$properties$`grid:code`
      if (is.null(mgrs)) {
        mgrs <- ft$properties$`s2:mgrs_tile`
      }
      tibble::tibble(
        idx = i,
        mgrs = if (is.null(mgrs)) paste0("unk_", i) else as.character(mgrs),
        cloud = if (is.null(cc)) 50 else as.numeric(cc)
      )
    }) |>
      dplyr::bind_rows()

    if (nrow(meta_rows) == 0L) {
      next
    }

    keep_idx <- meta_rows |>
      dplyr::arrange(.data$mgrs, .data$cloud) |>
      dplyr::group_by(.data$mgrs) |>
      dplyr::slice_head(n = as.integer(max_scenes_per_tile)) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")

    items$features <- items$features[keep_idx]
    signed <- if (is_pc) {
      rstac::items_sign(items, rstac::sign_planetary_computer())
    } else {
      items
    }

    for (ft in signed$features) {
      sb <- ft$bbox
      in_box <- which(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (length(in_box) == 0L || is.null(ft$assets[[scl_asset]]$href)) {
        next
      }
      hrefs <- stats::setNames(
        vapply(
          band_map,
          function(a) {
            h <- ft$assets[[a]]$href
            if (is.null(h)) NA_character_ else h
          },
          character(1)
        ),
        names(band_map)
      )
      pb <- ft$properties$`s2:processing_baseline`
      tasks[[length(tasks) + 1L]] <- list(
        scl_href = ft$assets[[scl_asset]]$href,
        band_hrefs = hrefs,
        processing_baseline = if (is.null(pb)) {
          NA_character_
        } else {
          as.character(pb)
        },
        apply_pb4_offset = is_pc,
        valid_scl = valid_scl,
        lon = yr_coords[in_box, 1],
        lat = yr_coords[in_box, 2],
        buffer_m = as.numeric(buffer_m),
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }
  }

  if (length(tasks) == 0L) {
    return(summarize_s2_obs(data.frame(), prefix = prefix))
  }

  run_task <- function(task) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "3")
    terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "2")

    scl_r <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$scl_href)),
      error = function(e) NULL
    )
    if (is.null(scl_r)) {
      return(NULL)
    }

    pts_wgs <- terra::vect(
      cbind(task$lon, task$lat),
      type = "points",
      crs = "EPSG:4326"
    )
    pts_utm <- terra::project(pts_wgs, terra::crs(scl_r))
    scl_vals <- tryCatch(
      as.integer(terra::extract(scl_r, pts_utm, ID = FALSE)[[1]]),
      error = function(e) NULL
    )
    if (is.null(scl_vals)) {
      return(NULL)
    }

    clear_mask <- !is.na(scl_vals) & (scl_vals %in% task$valid_scl)
    if (!any(clear_mask)) {
      return(NULL)
    }

    pts_clear <- pts_utm[clear_mask]
    ex_method <- if (isTRUE(task$buffer_m > 0)) "bilinear" else "simple"
    out_df <- task$meta[clear_mask, , drop = FALSE]

    pb_num <- suppressWarnings(as.numeric(task$processing_baseline))
    has_offset <- isTRUE(task$apply_pb4_offset) &&
      isTRUE(!is.na(pb_num) && pb_num >= 4.0)

    for (nm in names(task$band_hrefs)) {
      href <- task$band_hrefs[[nm]]
      if (is.na(href)) {
        out_df[[nm]] <- NA_real_
      } else {
        dn <- tryCatch(
          {
            r <- terra::rast(paste0("/vsicurl/", href))
            v <- as.numeric(terra::extract(
              r,
              pts_clear,
              method = ex_method,
              ID = FALSE
            )[[1]])
            ifelse(is.finite(v) & v > 0, v, NA_real_)
          },
          error = function(e) rep(NA_real_, nrow(out_df))
        )
        sr <- if (has_offset) (dn - 1000) / 10000 else dn / 10000
        out_df[[nm]] <- ifelse(is.na(sr), NA_real_, pmin(pmax(sr, 0), 1))
      }
    }

    out_df
  }

  n_workers <- min(as.integer(workers), length(tasks))
  scene_obs <- if (n_workers > 1L) {
    cl <- parallel::makePSOCKcluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::parLapplyLB(cl, tasks, run_task)
  } else {
    lapply(tasks, run_task)
  }

  per_year <- scene_obs |>
    purrr::keep(is.data.frame) |>
    dplyr::bind_rows()

  summarize_s2_obs(per_year, prefix = prefix)
}

#' Build a single-season Sentinel-2 L2A Red-Edge 30m COG aligned to template_grid
#'
#' Streams SCL-masked 20 m Red-Edge (`B05`, `B06`, `B07`), narrow-NIR (`B8A`),
#' and SWIR1 (`B11`) scenes through `gdalcubes` onto `template_grid`
#' (`EPSG:5070`, 30 m), applies ESA Processing Baseline offset scaling via
#' [scale_s2_reflectance()], appends `ndre1`, `ndre2`, `cire`, and `ndmi_n` via
#' [compute_s2_indices()], writes a ZSTD COG, and asserts grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param out_path Character destination `.tif` path.
#' @param start_mmdd Character season start (`"MM-DD"`).
#' @param end_mmdd Character season end (`"MM-DD"`).
#' @param max_cloud_cover Numeric maximum cloud cover `%`.
#' @param mask_snow Logical; if `TRUE` mask SCL snow class `11`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID (`"sentinel-2-l2a"`).
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character `out_path` to the aligned 9-band Red-Edge COG.
build_s2_composite <- function(
  template_grid,
  year,
  out_path,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 35,
  max_scenes_per_tile = 4L,
  mask_snow = TRUE,
  stac_url = "https://earth-search.aws.element84.com/v1",
  collection = "sentinel-2-l2a",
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
  is_pc <- grepl("planetarycomputer", stac_url, ignore.case = TRUE)
  b_assets <- if (is_pc) {
    c("B05", "B06", "B07", "B8A", "B11")
  } else {
    c("rededge1", "rededge2", "rededge3", "nir08", "swir16")
  }
  scl_asset <- if (is_pc) "SCL" else "scl"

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
      limit = 200
    ) |>
    rstac::ext_query("eo:cloud_cover" <= max_cloud_cover) |>
    rstac::post_request() |>
    rstac::items_fetch()

  keep_idx <- purrr::map_lgl(items$features, function(ft) {
    cc <- ft$properties$`eo:cloud_cover`
    (is.null(cc) || cc <= max_cloud_cover) &&
      !is.null(ft$assets[[scl_asset]]$href)
  })
  items$features <- items$features[keep_idx]
  if (length(items$features) == 0L) {
    stop(
      sprintf(
        "No Sentinel-2 L2A STAC items found for %s..%s with cloud cover <= %s%%.",
        t0,
        t1,
        max_cloud_cover
      ),
      call. = FALSE
    )
  }

  # Keep consistent processing baseline group if mixed (prefer PB >= 4.0)
  pbs <- vapply(
    items$features,
    function(ft) {
      suppressWarnings(as.numeric(ft$properties$`s2:processing_baseline`))
    },
    numeric(1)
  )
  has_pb4 <- !is.na(pbs) & pbs >= 4.0
  use_pb4 <- any(has_pb4)
  if (use_pb4 && any(!has_pb4)) {
    items$features <- items$features[has_pb4]
  }

  # Cap to clearest scenes per MGRS tile for fast wall-to-wall compositing
  if (!is.null(max_scenes_per_tile) && is.finite(max_scenes_per_tile)) {
    meta_rows <- purrr::imap(items$features, function(ft, i) {
      mgrs <- ft$properties$`grid:code` %||%
        ft$properties$`s2:mgrs_tile` %||%
        paste0("unk_", i)
      cc <- ft$properties$`eo:cloud_cover`
      tibble::tibble(
        idx = i,
        mgrs = as.character(mgrs),
        cloud = if (is.null(cc)) 50 else as.numeric(cc)
      )
    }) |>
      dplyr::bind_rows()
    keep_s <- meta_rows |>
      dplyr::arrange(.data$mgrs, .data$cloud) |>
      dplyr::group_by(.data$mgrs) |>
      dplyr::slice_head(n = as.integer(max_scenes_per_tile)) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")
    items$features <- items$features[keep_s]
  }

  signed <- if (is_pc) {
    rstac::items_sign(items, rstac::sign_planetary_computer())
  } else {
    items
  }
  ic <- gdalcubes::stac_image_collection(
    signed$features,
    asset_names = c(b_assets, scl_asset),
    url_fun = function(x) paste0("/vsicurl/", x)
  )

  mask_vals <- if (isTRUE(mask_snow)) {
    c(0, 1, 2, 3, 8, 9, 10, 11)
  } else {
    c(0, 1, 2, 3, 8, 9, 10)
  }
  scl_mask <- gdalcubes::image_mask(scl_asset, values = mask_vals)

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

  tmp_dir <- tempfile("s2_cube_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gdalcubes::gdalcubes_options(parallel = as.integer(threads))
  cube <- gdalcubes::raster_cube(ic, view, mask = scl_mask) |>
    gdalcubes::select_bands(b_assets) |>
    gdalcubes::reduce_time(paste0("median(", b_assets, ")"))

  raw_tif <- gdalcubes::write_tif(cube, dir = tmp_dir, prefix = "s2_")[[1]]
  r_dn <- terra::rast(raw_tif)
  names(r_dn) <- c("re1", "re2", "re3", "nir_n", "swir1")
  r_sr <- scale_s2_reflectance(
    r_dn,
    if (use_pb4) "05.00" else "03.00",
    apply_pb4_offset = is_pc
  )
  r_out <- compute_s2_indices(r_sr)

  write_zstd_cog(r_out, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Build a multi-season Sentinel-2 L2A Red-Edge + phenology-delta 30m COG
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param seasons_cfg Named list of season specs (`start_mmdd`, `end_mmdd`,
#'   `max_cloud_cover`, `mask_snow`).
#' @param out_path Character destination `.tif` path.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID.
#' @param threads Integer `gdalcubes` worker threads.
#'
#' @return Character `out_path` to the aligned multi-season Sentinel-2 COG.
build_s2_seasonal_composite <- function(
  template_grid,
  year,
  seasons_cfg,
  out_path,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "sentinel-2-l2a",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  tmp_dir <- tempfile("s2_seas_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  season_rasts <- purrr::imap(seasons_cfg, function(scfg, sname) {
    p_i <- build_s2_composite(
      template_grid = template_grid,
      year = year,
      out_path = file.path(tmp_dir, paste0(sname, ".tif")),
      start_mmdd = scfg$start_mmdd,
      end_mmdd = scfg$end_mmdd,
      max_cloud_cover = scfg$max_cloud_cover,
      mask_snow = if (is.null(scfg$mask_snow)) {
        TRUE
      } else {
        isTRUE(scfg$mask_snow)
      },
      stac_url = stac_url,
      collection = collection,
      threads = threads
    )
    r <- terra::rast(p_i)
    assert_grid_aligned(r, template_grid, check_extent = TRUE)
    pref <- if (identical(sname, "summer")) "s2_" else paste0("s2_", sname, "_")
    names(r) <- paste0(pref, names(r))
    r
  })

  stacked <- do.call(c, unname(season_rasts)) |>
    compute_sentinel_deltas()

  write_zstd_cog(stacked, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
