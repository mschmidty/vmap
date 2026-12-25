#' Names of base multi-scale focal stand-context predictors (250 m & 500 m)
#'
#' Lists the 30 base focal neighborhood predictors computed identically for
#' Stage A plot extractions (`extract_*_focal_stac()`) and wall-to-wall 30 m
#' tile prediction ([compute_tile_focal_rasters()]). Three additional focal
#' cross-season and SAR-optical interactions (`ls_d_ndvi_sum_fall_f500`,
#' `ls_d_tc_wet_sum_fall_f500`, `s1_vh_x_tcw_f500`) are derived by
#' [compute_ecological_features()].
#'
#' @return Character vector of 30 base focal predictor names.
focal_feature_names <- function() {
  c(
    # Summer Landsat 250 m & 500 m means + 500 m SD texture
    "ls_ndvi_f250",
    "ls_nbr_f250",
    "ls_ndmi_f250",
    "ls_tc_wet_f250",
    "ls_swir2_f250",
    "ls_red_f250",
    "ls_ndvi_f500",
    "ls_nbr_f500",
    "ls_ndmi_f500",
    "ls_tc_wet_f500",
    "ls_swir2_f500",
    "ls_red_f500",
    "ls_ndvi_sd500",
    "ls_nbr_sd500",
    "ls_tc_wet_sd500",
    "ls_swir2_sd500",
    # Fall Landsat 250 m & 500 m means
    "ls_fall_ndvi_f250",
    "ls_fall_ndvi_f500",
    "ls_fall_tc_wet_f500",
    # Summer Sentinel-1 RTC SAR 250 m & 500 m means + 500 m SD
    "s1_vh_db_f250",
    "s1_vv_db_f250",
    "s1_vh_db_f500",
    "s1_vv_db_f500",
    "s1_rvi_f500",
    "s1_vh_db_sd500",
    # 3DEP Topography 500 m context & macro TPI
    "elev_f500",
    "elev_sd500",
    "tpi_500m",
    "slope_f500",
    "hli_f500"
  )
}

# Internal helper: clean non-finite values to NA_real_
.clean_finite <- function(x) {
  x <- as.numeric(x)
  ifelse(is.finite(x), x, NA_real_)
}

# Internal helper: extract circular buffer mean/stdev cleanly for 1+ layers
.extract_buf_stats <- function(r_stack, buf_sf, funs = "mean") {
  ex <- exactextractr::exact_extract(
    r_stack,
    buf_sf,
    fun = funs,
    progress = FALSE
  )
  lyrs <- names(r_stack)
  if (!is.data.frame(ex)) {
    out <- tibble::tibble(v = .clean_finite(ex))
    names(out) <- paste0(funs[[1]], ".", lyrs[[1]])
    return(out)
  }
  if (length(lyrs) == 1L && all(names(ex) %in% funs)) {
    names(ex) <- paste0(names(ex), ".", lyrs[[1]])
  }
  dplyr::mutate(
    tibble::as_tibble(ex),
    dplyr::across(dplyr::everything(), .clean_finite)
  )
}

# Internal helper: summarize per-scene focal extractions to plot-year medians
.summarize_focal_obs <- function(obs_df, metric_cols) {
  keys <- c("source", "source_plot_id", "obs_year")
  if (is.null(obs_df) || nrow(obs_df) == 0L) {
    empty_vals <- stats::setNames(
      rep(list(numeric()), length(metric_cols)),
      metric_cols
    )
    return(dplyr::bind_cols(
      tibble::tibble(
        source = character(),
        source_plot_id = character(),
        obs_year = integer()
      ),
      tibble::as_tibble(empty_vals)
    ))
  }

  obs_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(metric_cols),
        ~ {
          v <- .x[is.finite(.x)]
          if (length(v) == 0L) NA_real_ else stats::median(v)
        }
      ),
      .groups = "drop"
    )
}

#' Extract multi-scale (250 m & 500 m) Landsat focal context at plots via STAC
#'
#' Streams cloud-masked Landsat Collection 2 Level-2 COG overviews
#' (`OVERVIEW_LEVEL = 0`, 60 m spatially averaged) over `/vsicurl/`, crops to
#' each scene's buffered plot extent, computes surface reflectance indices
#' (`ndvi`, `nbr`, `ndmi`, Baig et al. 2014 `tc_wet`, `swir2`, `red`), and
#' summarizes circular 250 m and 500 m focal means and 500 m spatial standard
#' deviations via `exactextractr::exact_extract()`.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`).
#' @param end_mmdd Character season end (`"MM-DD"`).
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`.
#' @param max_scenes_per_tile Integer clearest scenes per WRS-2 tile per year.
#' @param mask_snow Logical; mask snow QA bit 5 (`63L`) if `TRUE`, else `31L`.
#' @param season Character `"summer"` (16 metrics) or `"fall"` (3 metrics).
#' @param overview_level Integer GDAL COG overview level (`0L` = 60 m).
#' @param workers Integer PSOCK workers. Defaults to `12L`.
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"landsat-c2-l2"`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   summer or fall Landsat focal metrics.
extract_landsat_focal_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_tile = 2L,
  mask_snow = TRUE,
  season = c("summer", "fall"),
  overview_level = 0L,
  workers = 12L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2"
) {
  season <- match.arg(season)
  metric_cols <- if (season == "summer") {
    c(
      "ls_ndvi_f250",
      "ls_nbr_f250",
      "ls_ndmi_f250",
      "ls_tc_wet_f250",
      "ls_swir2_f250",
      "ls_red_f250",
      "ls_ndvi_f500",
      "ls_nbr_f500",
      "ls_ndmi_f500",
      "ls_tc_wet_f500",
      "ls_swir2_f500",
      "ls_red_f500",
      "ls_ndvi_sd500",
      "ls_nbr_sd500",
      "ls_tc_wet_sd500",
      "ls_swir2_sd500"
    )
  } else {
    c("ls_fall_ndvi_f250", "ls_fall_ndvi_f500", "ls_fall_tc_wet_f500")
  }

  if (nrow(plots_sf) == 0L) {
    return(.summarize_focal_obs(data.frame(), metric_cols))
  }

  plots_4326 <- sf::st_transform(plots_sf, 4326)
  years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))
  qa_bitmask <- if (isTRUE(mask_snow)) 63L else 31L
  band_map <- c(
    blue = "blue",
    green = "green",
    red = "red",
    nir = "nir08",
    swir1 = "swir16",
    swir2 = "swir22"
  )

  run_task <- function(task) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")
    terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "30")
    terra::setGDALconfig("GDAL_HTTP_CONNECTTIMEOUT", "15")
    terra::setGDALconfig("GDAL_HTTP_LOW_SPEED_TIME", "15")
    terra::setGDALconfig("GDAL_HTTP_LOW_SPEED_LIMIT", "1024")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "2")
    terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "2")

    ovr_opt <- paste0("OVERVIEW_LEVEL=", as.integer(task$overview_level))
    qa_r <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$qa_href), opts = ovr_opt),
      error = function(e) NULL
    )
    if (is.null(qa_r)) {
      return(NULL)
    }

    pts_wgs <- terra::vect(
      cbind(task$lon, task$lat),
      type = "points",
      crs = "EPSG:4326"
    )
    pts_utm <- terra::project(pts_wgs, terra::crs(qa_r))
    b500 <- terra::buffer(pts_utm, width = 500)
    b250 <- terra::buffer(pts_utm, width = 250)
    ext_sub <- terra::intersect(terra::ext(b500), terra::ext(qa_r))
    if (is.null(ext_sub)) {
      return(NULL)
    }

    qa_c <- tryCatch(terra::crop(qa_r, ext_sub), error = function(e) NULL)
    if (is.null(qa_c)) {
      return(NULL)
    }
    qa_vals <- terra::values(qa_c, mat = FALSE)
    clear <- !is.na(qa_vals) &
      bitwAnd(as.integer(qa_vals), as.integer(task$qa_bitmask)) == 0L
    if (!any(clear)) {
      return(NULL)
    }

    # Stream & crop 6 reflectance bands at 60 m overview
    bands <- list()
    for (nm in names(task$band_hrefs)) {
      href <- task$band_hrefs[[nm]]
      if (is.na(href)) {
        return(NULL)
      }
      rc <- tryCatch(
        terra::crop(
          terra::rast(paste0("/vsicurl/", href), opts = ovr_opt),
          ext_sub
        ),
        error = function(e) NULL
      )
      if (is.null(rc)) {
        return(NULL)
      }
      sr <- terra::values(rc, mat = FALSE) * 0.0000275 - 0.2
      bands[[nm]] <- ifelse(
        clear & !is.na(sr),
        pmin(pmax(sr, 0), 1),
        NA_real_
      )
    }

    b <- bands$blue
    g <- bands$green
    r <- bands$red
    n <- bands$nir
    s1 <- bands$swir1
    s2 <- bands$swir2

    ndvi <- (n - r) / (n + r)
    tc_wet <- 0.1511 *
      b +
      0.1973 * g +
      0.3283 * r +
      0.3407 * n -
      0.7117 * s1 -
      0.4559 * s2

    mk_r <- function(v, nm) {
      out <- terra::rast(qa_c)
      terra::values(out) <- ifelse(is.finite(v), v, NA_real_)
      names(out) <- nm
      out
    }

    b250_sf <- sf::st_as_sf(b250)
    b500_sf <- sf::st_as_sf(b500)

    if (task$season == "summer") {
      nbr <- (n - s2) / (n + s2)
      ndmi <- (n - s1) / (n + s1)
      stk_all <- c(
        mk_r(ndvi, "ndvi"),
        mk_r(nbr, "nbr"),
        mk_r(ndmi, "ndmi"),
        mk_r(tc_wet, "tc_wet"),
        mk_r(s2, "swir2"),
        mk_r(r, "red")
      )
      ex250 <- .extract_buf_stats(stk_all, b250_sf, funs = "mean")
      ex500 <- .extract_buf_stats(stk_all, b500_sf, funs = c("mean", "stdev"))
      out_df <- dplyr::bind_cols(
        task$meta,
        tibble::tibble(
          ls_ndvi_f250 = ex250$mean.ndvi,
          ls_nbr_f250 = ex250$mean.nbr,
          ls_ndmi_f250 = ex250$mean.ndmi,
          ls_tc_wet_f250 = ex250$mean.tc_wet,
          ls_swir2_f250 = ex250$mean.swir2,
          ls_red_f250 = ex250$mean.red,
          ls_ndvi_f500 = ex500$mean.ndvi,
          ls_nbr_f500 = ex500$mean.nbr,
          ls_ndmi_f500 = ex500$mean.ndmi,
          ls_tc_wet_f500 = ex500$mean.tc_wet,
          ls_swir2_f500 = ex500$mean.swir2,
          ls_red_f500 = ex500$mean.red,
          ls_ndvi_sd500 = ex500$stdev.ndvi,
          ls_nbr_sd500 = ex500$stdev.nbr,
          ls_tc_wet_sd500 = ex500$stdev.tc_wet,
          ls_swir2_sd500 = ex500$stdev.swir2
        )
      )
    } else {
      stk_fall <- c(mk_r(ndvi, "ndvi"), mk_r(tc_wet, "tc_wet"))
      ex250 <- .extract_buf_stats(stk_fall[["ndvi"]], b250_sf, funs = "mean")
      ex500 <- .extract_buf_stats(stk_fall, b500_sf, funs = "mean")
      out_df <- dplyr::bind_cols(
        task$meta,
        tibble::tibble(
          ls_fall_ndvi_f250 = ex250$mean.ndvi,
          ls_fall_ndvi_f500 = ex500$mean.ndvi,
          ls_fall_tc_wet_f500 = ex500$mean.tc_wet
        )
      )
    }

    keep <- rowSums(!is.na(out_df[, task$metric_cols, drop = FALSE])) > 0L
    if (!any(keep)) NULL else out_df[keep, , drop = FALSE]
  }

  # Process year-by-year so Planetary Computer SAS tokens stay fresh
  all_obs <- list()
  for (yr in years) {
    yr_idx <- which(as.integer(plots_sf$obs_year) == yr)
    yr_plots_4326 <- plots_4326[yr_idx, ]
    yr_coords <- sf::st_coordinates(yr_plots_4326)
    yr_meta <- yr_plots_4326 |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year")
    bb <- sf::st_bbox(yr_plots_4326)
    pad <- 0.01

    start_yr <- if (start_mmdd > end_mmdd) yr - 1L else yr
    t0 <- sprintf("%04d-%sT00:00:00Z", start_yr, start_mmdd)
    t1 <- sprintf("%04d-%sT23:59:59Z", yr, end_mmdd)

    items <- rstac::stac(stac_url) |>
      rstac::stac_search(
        collections = collection,
        bbox = c(
          bb[["xmin"]] - pad,
          bb[["ymin"]] - pad,
          bb[["xmax"]] + pad,
          bb[["ymax"]] + pad
        ),
        datetime = paste0(t0, "/", t1),
        limit = 500
      ) |>
      rstac::get_request() |>
      rstac::items_fetch()

    meta_rows <- purrr::imap(items$features, function(ft, i) {
      cc <- ft$properties$`eo:cloud_cover`
      plat <- ft$properties$platform
      sb <- ft$bbox
      ok_cc <- is.null(cc) || cc <= max_cloud_cover
      ok_plat <- yr < 2013L || !identical(plat, "landsat-7")
      hits <- any(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (!ok_cc || !ok_plat || !hits) {
        return(NULL)
      }
      wrs <- paste0(
        ft$properties$`landsat:wrs_path`,
        "_",
        ft$properties$`landsat:wrs_row`
      )
      tibble::tibble(
        idx = i,
        wrs = wrs,
        cloud = if (is.null(cc)) 50 else as.numeric(cc)
      )
    }) |>
      dplyr::bind_rows()

    if (nrow(meta_rows) == 0L) {
      next
    }

    keep_idx <- meta_rows |>
      dplyr::arrange(.data$wrs, .data$cloud) |>
      dplyr::group_by(dplyr::across(dplyr::all_of("wrs"))) |>
      dplyr::slice_head(n = as.integer(max_scenes_per_tile)) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")

    items$features <- items$features[keep_idx]
    signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

    yr_tasks <- list()
    for (ft in signed$features) {
      sb <- ft$bbox
      in_box <- which(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (length(in_box) == 0L || is.null(ft$assets$qa_pixel$href)) {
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
      yr_tasks[[length(yr_tasks) + 1L]] <- list(
        qa_href = ft$assets$qa_pixel$href,
        band_hrefs = hrefs,
        lon = yr_coords[in_box, 1],
        lat = yr_coords[in_box, 2],
        qa_bitmask = qa_bitmask,
        season = season,
        overview_level = as.integer(overview_level),
        metric_cols = metric_cols,
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }

    if (length(yr_tasks) == 0L) {
      next
    }

    n_workers <- min(as.integer(workers), length(yr_tasks), 12L)
    yr_obs <- if (n_workers > 1L) {
      cl <- parallel::makePSOCKcluster(n_workers)
      parallel::clusterExport(
        cl,
        c(".clean_finite", ".extract_buf_stats"),
        envir = environment()
      )
      res <- tryCatch(
        parallel::parLapplyLB(cl, yr_tasks, run_task),
        finally = parallel::stopCluster(cl)
      )
      res
    } else {
      lapply(yr_tasks, run_task)
    }
    all_obs <- c(all_obs, yr_obs)
  }

  per_year <- all_obs |>
    purrr::keep(is.data.frame) |>
    dplyr::bind_rows()

  .summarize_focal_obs(per_year, metric_cols)
}

#' Extract multi-scale (250 m & 500 m) Sentinel-1 RTC SAR focal context via STAC
#'
#' Streams Sentinel-1 RTC `vv` and `vh` 80 m COG overviews (`OVERVIEW_LEVEL=2`),
#' converts valid positive linear gamma0 to decibels (`vv_db`, `vh_db`) and
#' `rvi`, and extracts circular 250 m means plus 500 m means and SDs via
#' `exactextractr::exact_extract()`.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_scenes_per_track Integer maximum scenes per track per year.
#'   Defaults to `2L`.
#' @param overview_level Integer GDAL COG overview level (`2L` = 80 m).
#' @param workers Integer PSOCK workers. Defaults to `12L`.
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"sentinel-1-rtc"`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `s1_vh_db_f250`, `s1_vv_db_f250`, `s1_vh_db_f500`, `s1_vv_db_f500`,
#'   `s1_rvi_f500`, and `s1_vh_db_sd500`.
extract_s1_focal_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_scenes_per_track = 2L,
  overview_level = 2L,
  workers = 12L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "sentinel-1-rtc"
) {
  metric_cols <- c(
    "s1_vh_db_f250",
    "s1_vv_db_f250",
    "s1_vh_db_f500",
    "s1_vv_db_f500",
    "s1_rvi_f500",
    "s1_vh_db_sd500"
  )
  if (nrow(plots_sf) == 0L) {
    return(.summarize_focal_obs(data.frame(), metric_cols))
  }

  plots_4326 <- sf::st_transform(plots_sf, 4326)
  years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))

  run_task <- function(task) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "30")
    terra::setGDALconfig("GDAL_HTTP_CONNECTTIMEOUT", "15")
    terra::setGDALconfig("GDAL_HTTP_LOW_SPEED_TIME", "15")
    terra::setGDALconfig("GDAL_HTTP_LOW_SPEED_LIMIT", "1024")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "2")
    terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "2")

    ovr_opt <- paste0("OVERVIEW_LEVEL=", as.integer(task$overview_level))
    r_vh <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$vh_href), opts = ovr_opt),
      error = function(e) NULL
    )
    r_vv <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$vv_href), opts = ovr_opt),
      error = function(e) NULL
    )
    if (is.null(r_vh) || is.null(r_vv)) {
      return(NULL)
    }

    pts_wgs <- terra::vect(
      cbind(task$lon, task$lat),
      type = "points",
      crs = "EPSG:4326"
    )
    pts_utm <- terra::project(pts_wgs, terra::crs(r_vh))
    b500 <- terra::buffer(pts_utm, width = 500)
    b250 <- terra::buffer(pts_utm, width = 250)
    ext_sub <- terra::intersect(terra::ext(b500), terra::ext(r_vh))
    if (is.null(ext_sub)) {
      return(NULL)
    }

    vh_c <- tryCatch(terra::crop(r_vh, ext_sub), error = function(e) NULL)
    vv_c <- tryCatch(terra::crop(r_vv, ext_sub), error = function(e) NULL)
    if (is.null(vh_c) || is.null(vv_c)) {
      return(NULL)
    }

    vh_v <- terra::values(vh_c, mat = FALSE)
    vv_v <- terra::values(vv_c, mat = FALSE)
    ok <- !is.na(vh_v) & vh_v > 0 & !is.na(vv_v) & vv_v > 0
    if (!any(ok)) {
      return(NULL)
    }

    mk_r <- function(v, nm) {
      out <- terra::rast(vh_c)
      terra::values(out) <- ifelse(ok & is.finite(v), v, NA_real_)
      names(out) <- nm
      out
    }

    vh_db <- ifelse(ok, 10 * log10(pmax(vh_v, 1e-6)), NA_real_)
    vv_db <- ifelse(ok, 10 * log10(pmax(vv_v, 1e-6)), NA_real_)
    rvi <- ifelse(ok, 4 * vh_v / (vv_v + vh_v), NA_real_)

    stk <- c(mk_r(vh_db, "vh_db"), mk_r(vv_db, "vv_db"), mk_r(rvi, "rvi"))
    b250_sf <- sf::st_as_sf(b250)
    b500_sf <- sf::st_as_sf(b500)

    ex250 <- .extract_buf_stats(
      stk[[c("vh_db", "vv_db")]],
      b250_sf,
      funs = "mean"
    )
    ex500 <- .extract_buf_stats(stk, b500_sf, funs = c("mean", "stdev"))

    out_df <- dplyr::bind_cols(
      task$meta,
      tibble::tibble(
        s1_vh_db_f250 = ex250$mean.vh_db,
        s1_vv_db_f250 = ex250$mean.vv_db,
        s1_vh_db_f500 = ex500$mean.vh_db,
        s1_vv_db_f500 = ex500$mean.vv_db,
        s1_rvi_f500 = ex500$mean.rvi,
        s1_vh_db_sd500 = ex500$stdev.vh_db
      )
    )
    keep <- rowSums(!is.na(out_df[, task$metric_cols, drop = FALSE])) > 0L
    if (!any(keep)) NULL else out_df[keep, , drop = FALSE]
  }

  all_obs <- list()
  for (yr in years) {
    yr_idx <- which(as.integer(plots_sf$obs_year) == yr)
    yr_plots_4326 <- plots_4326[yr_idx, ]
    yr_coords <- sf::st_coordinates(yr_plots_4326)
    yr_meta <- yr_plots_4326 |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year")
    bb <- sf::st_bbox(yr_plots_4326)
    pad <- 0.01

    start_yr <- if (start_mmdd > end_mmdd) yr - 1L else yr
    t0 <- sprintf("%04d-%sT00:00:00Z", start_yr, start_mmdd)
    t1 <- sprintf("%04d-%sT23:59:59Z", yr, end_mmdd)

    items <- rstac::stac(stac_url) |>
      rstac::stac_search(
        collections = collection,
        bbox = c(
          bb[["xmin"]] - pad,
          bb[["ymin"]] - pad,
          bb[["xmax"]] + pad,
          bb[["ymax"]] + pad
        ),
        datetime = paste0(t0, "/", t1),
        limit = 500
      ) |>
      rstac::get_request() |>
      rstac::items_fetch()

    meta_rows <- purrr::imap(items$features, function(ft, i) {
      has_vv <- !is.null(ft$assets$vv$href)
      has_vh <- !is.null(ft$assets$vh$href)
      sb <- ft$bbox
      hits <- any(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (!has_vv || !has_vh || !hits) {
        return(NULL)
      }
      orb <- ft$properties$`sat:orbit_state` %||% "unk"
      rel <- ft$properties$`sat:relative_orbit` %||% 0L
      lat_band <- round((sb[[2]] + sb[[4]]) / 2)
      dt <- ft$properties$datetime %||% ""
      tibble::tibble(
        idx = i,
        track = paste(orb, rel, lat_band, sep = "_"),
        datetime = dt
      )
    }) |>
      dplyr::bind_rows()

    if (nrow(meta_rows) == 0L) {
      next
    }

    keep_idx <- meta_rows |>
      dplyr::arrange(.data$track, .data$datetime) |>
      dplyr::group_by(dplyr::across(dplyr::all_of("track"))) |>
      dplyr::summarise(
        idx = list({
          n <- length(.data$idx)
          k <- min(n, as.integer(max_scenes_per_track))
          .data$idx[unique(round(seq(1, n, length.out = k)))]
        }),
        .groups = "drop"
      ) |>
      dplyr::pull("idx") |>
      unlist(use.names = FALSE)

    items$features <- items$features[keep_idx]
    signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

    yr_tasks <- list()
    for (ft in signed$features) {
      sb <- ft$bbox
      in_box <- which(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (length(in_box) == 0L) {
        next
      }
      yr_tasks[[length(yr_tasks) + 1L]] <- list(
        vv_href = ft$assets$vv$href,
        vh_href = ft$assets$vh$href,
        lon = yr_coords[in_box, 1],
        lat = yr_coords[in_box, 2],
        overview_level = as.integer(overview_level),
        metric_cols = metric_cols,
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }

    if (length(yr_tasks) == 0L) {
      next
    }

    n_workers <- min(as.integer(workers), length(yr_tasks), 12L)
    yr_obs <- if (n_workers > 1L) {
      cl <- parallel::makePSOCKcluster(n_workers)
      parallel::clusterExport(
        cl,
        c(".clean_finite", ".extract_buf_stats"),
        envir = environment()
      )
      res <- tryCatch(
        parallel::parLapplyLB(cl, yr_tasks, run_task),
        finally = parallel::stopCluster(cl)
      )
      res
    } else {
      lapply(yr_tasks, run_task)
    }
    all_obs <- c(all_obs, yr_obs)
  }

  per_year <- all_obs |>
    purrr::keep(is.data.frame) |>
    dplyr::bind_rows()

  .summarize_focal_obs(per_year, metric_cols)
}

#' Extract 500 m focal 3DEP topographic context at plot locations via STAC
#'
#' Queries Microsoft Planetary Computer `3dep-seamless` (`gsd = 30`), streams
#' tile overviews (`OVERVIEW_LEVEL = 0`, ~60 m) through a temporary seamless
#' VRT so 1-degree tile boundaries are artifact-free, projects each tile window
#' to `EPSG:5070` at 60 m, computes `slope_deg` and `hli`, and extracts 500 m
#' circular neighborhood means/SDs (`elev_f500`, `elev_sd500`, `tpi_500m`,
#' `slope_f500`, `hli_f500`). Deduplicates remeasured plot visits before
#' extraction.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"3dep-seamless"`).
#' @param gsd Numeric nominal DEM resolution (`30`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `elev_f500`, `elev_sd500`, `tpi_500m`, `slope_f500`, and `hli_f500`.
extract_3dep_focal_stac <- function(
  plots_sf,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "3dep-seamless",
  gsd = 30
) {
  metric_cols <- c(
    "elev_f500",
    "elev_sd500",
    "tpi_500m",
    "slope_f500",
    "hli_f500"
  )
  if (nrow(plots_sf) == 0L) {
    return(.summarize_focal_obs(data.frame(), metric_cols))
  }

  # Static topography: deduplicate by unique (source, source_plot_id)
  uniq_plots <- plots_sf |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE)
  uniq_4326 <- sf::st_transform(uniq_plots, 4326)
  bb <- sf::st_bbox(uniq_4326)
  pad <- 0.02

  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(
        bb[["xmin"]] - pad,
        bb[["ymin"]] - pad,
        bb[["xmax"]] + pad,
        bb[["ymax"]] + pad
      ),
      limit = 200
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  items$features <- purrr::keep(
    items$features,
    ~ isTRUE(all.equal(.x$properties$gsd, gsd))
  )
  if (length(items$features) == 0L) {
    stop("No 3DEP items found intersecting plots.", call. = FALSE)
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())
  urls <- purrr::map_chr(
    signed$features,
    ~ paste0("/vsicurl/", .x$assets$data$href)
  )

  tmp_vrt <- tempfile(fileext = ".vrt")
  on.exit(unlink(tmp_vrt), add = TRUE)
  vrt_dem <- terra::vrt(urls, filename = tmp_vrt, overwrite = TRUE)

  coords_ll <- sf::st_coordinates(uniq_4326)
  uniq_5070 <- sf::st_transform(uniq_plots, "EPSG:5070")

  per_tile <- purrr::map(signed$features, function(ft) {
    tb <- ft$bbox
    idx <- which(
      coords_ll[, 1] >= tb[[1]] &
        coords_ll[, 1] <= tb[[3]] &
        coords_ll[, 2] >= tb[[2]] &
        coords_ll[, 2] <= tb[[4]]
    )
    if (length(idx) == 0L) {
      return(NULL)
    }

    sub_ll <- uniq_4326[idx, ]
    sub_5070 <- uniq_5070[idx, ]
    sub_bb <- sf::st_bbox(sub_ll)
    pad_deg <- 0.015 # ~1.5 km margin for artifact-free 500 m circular buffers

    win_ll <- terra::crop(
      vrt_dem,
      terra::ext(
        sub_bb[["xmin"]] - pad_deg,
        sub_bb[["xmax"]] + pad_deg,
        sub_bb[["ymin"]] - pad_deg,
        sub_bb[["ymax"]] + pad_deg
      )
    )
    # Aggregate 30 m -> 60 m before projecting to EPSG:5070 at 60 m (fast & scale-matched)
    win_60_ll <- terra::aggregate(win_ll, fact = 2L, fun = "mean", na.rm = TRUE)
    b500_5070 <- sf::st_buffer(sub_5070, dist = 500)
    b_ext <- sf::st_bbox(b500_5070)
    tpl_60 <- make_template_grid(
      bbox = c(
        xmin = b_ext[["xmin"]] - 180,
        xmax = b_ext[["xmax"]] + 180,
        ymin = b_ext[["ymin"]] - 180,
        ymax = b_ext[["ymax"]] + 180
      ),
      crs = "EPSG:5070",
      res = 60,
      origin = c(15, 15)
    )
    dem_60 <- terra::project(win_60_ll, tpl_60, method = "bilinear")
    topo_60 <- compute_topo_derivatives(dem_60)

    elev_pt <- as.numeric(
      terra::extract(
        topo_60[["elev_m"]],
        terra::vect(sub_5070),
        method = "bilinear",
        ID = FALSE
      )[[1]]
    )
    ex500 <- .extract_buf_stats(
      topo_60[[c("elev_m", "slope_deg", "hli")]],
      b500_5070,
      funs = c("mean", "stdev")
    )

    dplyr::bind_cols(
      sub_5070 |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id"),
      tibble::tibble(
        elev_f500 = ex500$mean.elev_m,
        elev_sd500 = ex500$stdev.elev_m,
        tpi_500m = .clean_finite(elev_pt - ex500$mean.elev_m),
        slope_f500 = ex500$mean.slope_deg,
        hli_f500 = ex500$mean.hli
      )
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE)

  # Map static plot topography back onto every (source, source_plot_id, obs_year)
  plots_sf |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id", "obs_year") |>
    dplyr::distinct() |>
    dplyr::left_join(per_tile, by = c("source", "source_plot_id"))
}

# Internal helper: safe circular binary focal weight matrix (handles small test rasters)
.safe_circle_weights <- function(r_agg, radius_m) {
  w <- terra::focalMat(r_agg, d = radius_m, type = "circle")
  w_bin <- ifelse(w > 0, 1, NA_real_)
  max_dim <- min(terra::nrow(r_agg), terra::ncol(r_agg))
  if (nrow(w_bin) > max_dim || ncol(w_bin) > max_dim) {
    odd_dim <- max(3L, 2L * floor((max_dim - 1L) / 2L) + 1L)
    if (odd_dim > max_dim) {
      return(matrix(1, nrow = 1L, ncol = 1L))
    }
    mid <- ceiling(nrow(w_bin) / 2)
    half <- (odd_dim - 1L) / 2L
    w_bin <- w_bin[
      (mid - half):(mid + half),
      (mid - half):(mid + half),
      drop = FALSE
    ]
  }
  w_bin
}

#' Compute multi-scale (250 m & 500 m) focal rasters on the fly for a 30 m tile
#'
#' Aggregates aligned 30 m tile layers (`EPSG:5070`) to match Stage A COG
#' overview scales (60 m for Landsat/3DEP, 90 m for Sentinel-1), runs circular
#' 250 m and 500 m focal means and 500 m SDs, and resamples back to the exact
#' 30 m tile template. Allows [predict_tree_species_tile()] to generate all 30
#' base focal features dynamically without modifying cached 30 m covariate COGs.
#'
#' @param r_in Multi-layer `terra::SpatRaster` aligned to the 30 m `EPSG:5070`
#'   tile grid.
#' @param requested_cols Optional character vector of focal column names needed;
#'   only layers whose required inputs exist in `r_in` are computed.
#'
#' @return A `terra::SpatRaster` aligned to `r_in` containing computed focal
#'   layers (or `NULL` if none are computable).
compute_tile_focal_rasters <- function(
  r_in,
  requested_cols = focal_feature_names()
) {
  req <- intersect(requested_cols, focal_feature_names())
  if (length(req) == 0L) {
    return(NULL)
  }

  r_tpl <- terra::rast(r_in[[1]])
  nm <- names(r_in)
  out_layers <- list()

  run_focal_group <- function(r_src, fact, specs) {
    if (terra::nrow(r_src) < fact * 2L || terra::ncol(r_src) < fact * 2L) {
      r_agg <- r_src
    } else {
      r_agg <- terra::aggregate(
        r_src,
        fact = as.integer(fact),
        fun = "mean",
        na.rm = TRUE
      )
    }
    w250 <- .safe_circle_weights(r_agg, 250)
    w500 <- .safe_circle_weights(r_agg, 500)

    res_list <- list()
    for (sp in specs) {
      if (!(sp$out_name %in% req) || !(sp$src_name %in% names(r_agg))) {
        next
      }
      w_use <- if (sp$radius == 250) w250 else w500
      rf <- terra::focal(
        r_agg[[sp$src_name]],
        w = w_use,
        fun = sp$fun,
        na.rm = TRUE,
        na.policy = "omit"
      )
      rf_30 <- terra::resample(rf, r_tpl, method = "bilinear")
      names(rf_30) <- sp$out_name
      res_list[[sp$out_name]] <- rf_30
    }
    res_list
  }

  # 1. Summer Landsat (60 m aggregation = OVERVIEW_LEVEL=0)
  ls_sum_req <- grep(
    "^ls_(ndvi|nbr|ndmi|tc_wet|swir2|red)_(f250|f500|sd500)$",
    req,
    value = TRUE
  )
  if (length(ls_sum_req) > 0L) {
    ls_parts <- list()
    for (b in c("ls_ndvi", "ls_nbr", "ls_ndmi", "ls_swir2", "ls_red")) {
      if (b %in% nm) {
        ls_parts[[b]] <- r_in[[b]]
      }
    }
    ls_oli <- c(
      "ls_blue",
      "ls_green",
      "ls_red",
      "ls_nir",
      "ls_swir1",
      "ls_swir2"
    )
    if (all(ls_oli %in% nm)) {
      tcw <- 0.1511 *
        r_in[["ls_blue"]] +
        0.1973 * r_in[["ls_green"]] +
        0.3283 * r_in[["ls_red"]] +
        0.3407 * r_in[["ls_nir"]] -
        0.7117 * r_in[["ls_swir1"]] -
        0.4559 * r_in[["ls_swir2"]]
      names(tcw) <- "ls_tc_wet"
      ls_parts[["ls_tc_wet"]] <- tcw
    }
    if (length(ls_parts) > 0L) {
      specs <- list(
        list(
          src_name = "ls_ndvi",
          radius = 250,
          fun = "mean",
          out_name = "ls_ndvi_f250"
        ),
        list(
          src_name = "ls_nbr",
          radius = 250,
          fun = "mean",
          out_name = "ls_nbr_f250"
        ),
        list(
          src_name = "ls_ndmi",
          radius = 250,
          fun = "mean",
          out_name = "ls_ndmi_f250"
        ),
        list(
          src_name = "ls_tc_wet",
          radius = 250,
          fun = "mean",
          out_name = "ls_tc_wet_f250"
        ),
        list(
          src_name = "ls_swir2",
          radius = 250,
          fun = "mean",
          out_name = "ls_swir2_f250"
        ),
        list(
          src_name = "ls_red",
          radius = 250,
          fun = "mean",
          out_name = "ls_red_f250"
        ),
        list(
          src_name = "ls_ndvi",
          radius = 500,
          fun = "mean",
          out_name = "ls_ndvi_f500"
        ),
        list(
          src_name = "ls_nbr",
          radius = 500,
          fun = "mean",
          out_name = "ls_nbr_f500"
        ),
        list(
          src_name = "ls_ndmi",
          radius = 500,
          fun = "mean",
          out_name = "ls_ndmi_f500"
        ),
        list(
          src_name = "ls_tc_wet",
          radius = 500,
          fun = "mean",
          out_name = "ls_tc_wet_f500"
        ),
        list(
          src_name = "ls_swir2",
          radius = 500,
          fun = "mean",
          out_name = "ls_swir2_f500"
        ),
        list(
          src_name = "ls_red",
          radius = 500,
          fun = "mean",
          out_name = "ls_red_f500"
        ),
        list(
          src_name = "ls_ndvi",
          radius = 500,
          fun = "sd",
          out_name = "ls_ndvi_sd500"
        ),
        list(
          src_name = "ls_nbr",
          radius = 500,
          fun = "sd",
          out_name = "ls_nbr_sd500"
        ),
        list(
          src_name = "ls_tc_wet",
          radius = 500,
          fun = "sd",
          out_name = "ls_tc_wet_sd500"
        ),
        list(
          src_name = "ls_swir2",
          radius = 500,
          fun = "sd",
          out_name = "ls_swir2_sd500"
        )
      )
      out_layers <- c(
        out_layers,
        run_focal_group(terra::rast(ls_parts), fact = 2L, specs = specs)
      )
    }
  }

  # 2. Fall Landsat (60 m aggregation = OVERVIEW_LEVEL=0)
  ls_fall_req <- grep("^ls_fall_", req, value = TRUE)
  if (length(ls_fall_req) > 0L) {
    fall_parts <- list()
    if ("ls_fall_ndvi" %in% nm) {
      fall_parts[["ls_fall_ndvi"]] <- r_in[["ls_fall_ndvi"]]
    }
    fall_oli <- c(
      "ls_fall_blue",
      "ls_fall_green",
      "ls_fall_red",
      "ls_fall_nir",
      "ls_fall_swir1",
      "ls_fall_swir2"
    )
    if (all(fall_oli %in% nm)) {
      ftcw <- 0.1511 *
        r_in[["ls_fall_blue"]] +
        0.1973 * r_in[["ls_fall_green"]] +
        0.3283 * r_in[["ls_fall_red"]] +
        0.3407 * r_in[["ls_fall_nir"]] -
        0.7117 * r_in[["ls_fall_swir1"]] -
        0.4559 * r_in[["ls_fall_swir2"]]
      names(ftcw) <- "ls_fall_tc_wet"
      fall_parts[["ls_fall_tc_wet"]] <- ftcw
    }
    if (length(fall_parts) > 0L) {
      specs <- list(
        list(
          src_name = "ls_fall_ndvi",
          radius = 250,
          fun = "mean",
          out_name = "ls_fall_ndvi_f250"
        ),
        list(
          src_name = "ls_fall_ndvi",
          radius = 500,
          fun = "mean",
          out_name = "ls_fall_ndvi_f500"
        ),
        list(
          src_name = "ls_fall_tc_wet",
          radius = 500,
          fun = "mean",
          out_name = "ls_fall_tc_wet_f500"
        )
      )
      out_layers <- c(
        out_layers,
        run_focal_group(terra::rast(fall_parts), fact = 2L, specs = specs)
      )
    }
  }

  # 3. Summer Sentinel-1 RTC SAR (90 m aggregation ~ 80 m OVERVIEW_LEVEL=2)
  s1_req <- grep("^s1_", req, value = TRUE)
  if (length(s1_req) > 0L) {
    s1_names <- intersect(c("s1_vh_db", "s1_vv_db", "s1_rvi"), nm)
    if (length(s1_names) > 0L) {
      specs <- list(
        list(
          src_name = "s1_vh_db",
          radius = 250,
          fun = "mean",
          out_name = "s1_vh_db_f250"
        ),
        list(
          src_name = "s1_vv_db",
          radius = 250,
          fun = "mean",
          out_name = "s1_vv_db_f250"
        ),
        list(
          src_name = "s1_vh_db",
          radius = 500,
          fun = "mean",
          out_name = "s1_vh_db_f500"
        ),
        list(
          src_name = "s1_vv_db",
          radius = 500,
          fun = "mean",
          out_name = "s1_vv_db_f500"
        ),
        list(
          src_name = "s1_rvi",
          radius = 500,
          fun = "mean",
          out_name = "s1_rvi_f500"
        ),
        list(
          src_name = "s1_vh_db",
          radius = 500,
          fun = "sd",
          out_name = "s1_vh_db_sd500"
        )
      )
      out_layers <- c(
        out_layers,
        run_focal_group(r_in[[s1_names]], fact = 3L, specs = specs)
      )
    }
  }

  # 4. 3DEP Topography (60 m aggregation = extract_3dep_focal_stac)
  topo_req <- intersect(
    c("elev_f500", "elev_sd500", "tpi_500m", "slope_f500", "hli_f500"),
    req
  )
  if (length(topo_req) > 0L) {
    topo_names <- intersect(c("elev_m", "slope_deg", "hli"), nm)
    if (length(topo_names) > 0L) {
      need_elev_f500 <- any(c("elev_f500", "tpi_500m") %in% topo_req)
      specs <- list(
        list(
          src_name = "elev_m",
          radius = 500,
          fun = "mean",
          out_name = "elev_f500"
        ),
        list(
          src_name = "elev_m",
          radius = 500,
          fun = "sd",
          out_name = "elev_sd500"
        ),
        list(
          src_name = "slope_deg",
          radius = 500,
          fun = "mean",
          out_name = "slope_f500"
        ),
        list(
          src_name = "hli",
          radius = 500,
          fun = "mean",
          out_name = "hli_f500"
        )
      )
      if (need_elev_f500 && !("elev_f500" %in% req)) {
        req <- c(req, "elev_f500")
      }
      topo_res <- run_focal_group(r_in[[topo_names]], fact = 2L, specs = specs)
      if (
        "tpi_500m" %in%
          topo_req &&
          "elev_m" %in% nm &&
          "elev_f500" %in% names(topo_res)
      ) {
        tpi_r <- r_in[["elev_m"]] - topo_res[["elev_f500"]]
        names(tpi_r) <- "tpi_500m"
        topo_res[["tpi_500m"]] <- tpi_r
      }
      if (!("elev_f500" %in% requested_cols)) {
        topo_res[["elev_f500"]] <- NULL
      }
      out_layers <- c(out_layers, topo_res)
    }
  }

  if (length(out_layers) == 0L) {
    return(NULL)
  }
  terra::rast(out_layers)
}
