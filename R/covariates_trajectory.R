#' Names of 10-year Landsat disturbance and recovery trajectory predictors
#'
#' Lists the 11 multi-year growing-season spectral trajectory metrics computed
#' strictly over `[obs_year - 9, obs_year]` (no future leakage) by
#' [summarize_trajectory_series()], [extract_landsat_trajectory_stac()], and
#' [build_landsat_trajectory_tile()].
#'
#' @return Character vector of 11 trajectory predictor names.
trajectory_feature_names <- function() {
  c(
    "ls_traj_nbr_min10",
    "ls_traj_nbr_max10",
    "ls_traj_nbr_drop10",
    "ls_traj_nbr_recovery",
    "ls_traj_yrs_since_min_nbr",
    "ls_traj_nbr_slope5",
    "ls_traj_nbr_slope10",
    "ls_traj_ndvi_min10",
    "ls_traj_ndvi_drop10",
    "ls_traj_ndvi_slope5",
    "ls_traj_ndmi_slope5"
  )
}

# Internal helper: fast vectorized OLS slope across columns of a numeric matrix
# (rows = observations/pixels, cols = ordered years with integer time vector t_vec).
.row_ols_slope <- function(mat, t_vec) {
  n_rows <- nrow(mat)
  if (n_rows == 0L) {
    return(numeric())
  }
  valid <- is.finite(mat)
  n_ok <- rowSums(valid)
  x_mat <- matrix(t_vec, nrow = n_rows, ncol = ncol(mat), byrow = TRUE)
  x_mat[!valid] <- 0
  y_mat <- mat
  y_mat[!valid] <- 0

  sum_x <- rowSums(x_mat)
  sum_y <- rowSums(y_mat)
  sum_xx <- rowSums(x_mat * x_mat)
  sum_xy <- rowSums(x_mat * y_mat)

  denom <- n_ok * sum_xx - sum_x * sum_x
  slope <- ifelse(
    n_ok >= 2L & denom > 1e-12,
    (n_ok * sum_xy - sum_x * sum_y) / denom,
    NA_real_
  )
  slope
}

# Internal helper: causal pre-trough drop (max before/at min minus min),
# trough index, and post-trough recovery for a matrix ordered oldest -> newest.
.row_disturbance_stats <- function(mat) {
  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  if (n_rows == 0L) {
    return(list(
      min_val = numeric(),
      max_val = numeric(),
      drop = numeric(),
      recovery = numeric(),
      yrs_since_min = numeric()
    ))
  }

  min_val <- rep(NA_real_, n_rows)
  max_val <- rep(NA_real_, n_rows)
  drop <- rep(NA_real_, n_rows)
  recovery <- rep(NA_real_, n_rows)
  yrs_since_min <- rep(NA_real_, n_rows)

  for (i in seq_len(n_rows)) {
    v <- mat[i, ]
    ok <- which(is.finite(v))
    if (length(ok) == 0L) {
      next
    }
    v_ok <- v[ok]
    mn <- min(v_ok)
    mx <- max(v_ok)
    # If tied, take the most recent trough occurrence
    min_pos <- ok[max(which(v_ok == mn))]
    pre_ok <- ok[ok <= min_pos]
    pre_max <- max(v[pre_ok])
    last_val <- v[max(ok)]

    min_val[[i]] <- mn
    max_val[[i]] <- mx
    drop[[i]] <- pre_max - mn
    recovery[[i]] <- last_val - mn
    yrs_since_min[[i]] <- as.numeric(n_cols - min_pos)
  }

  list(
    min_val = min_val,
    max_val = max_val,
    drop = drop,
    recovery = recovery,
    yrs_since_min = yrs_since_min
  )
}

#' Summarize 10-year annual summer NBR, NDVI, and NDMI matrices into trajectory metrics
#'
#' Pure deterministic trajectory summarizer shared identically by Stage A plot
#' extraction ([extract_landsat_trajectory_stac()]) and Stage B 30 m tile
#' compositing ([build_landsat_trajectory_tile()]). Columns of `nbr_mat`,
#' `ndvi_mat`, and `ndmi_mat` must be ordered oldest-to-newest (`t - 9` through
#' `t`). Computes disturbance severity (`drop10` = pre-trough max minus trough),
#' post-trough recovery (`recovery`), years since trough (`yrs_since_min_nbr`),
#' and 5-year / 10-year OLS slopes (`slope5`, `slope10`).
#'
#' @param nbr_mat Numeric matrix (`n x w`) of annual summer NBR (`w = 10`).
#' @param ndvi_mat Numeric matrix (`n x w`) of annual summer NDVI.
#' @param ndmi_mat Numeric matrix (`n x w`) of annual summer NDMI.
#'
#' @return A tibble with `nrow(nbr_mat)` rows and the 11 columns in
#'   [trajectory_feature_names()].
summarize_trajectory_series <- function(nbr_mat, ndvi_mat, ndmi_mat) {
  nbr_mat <- as.matrix(nbr_mat)
  ndvi_mat <- as.matrix(ndvi_mat)
  ndmi_mat <- as.matrix(ndmi_mat)
  w <- ncol(nbr_mat)
  if (w < 2L) {
    stop(
      "Trajectory matrices must have at least 2 annual columns.",
      call. = FALSE
    )
  }

  nbr_st <- .row_disturbance_stats(nbr_mat)
  ndvi_st <- .row_disturbance_stats(ndvi_mat)

  idx5 <- seq.int(max(1L, w - 4L), w)
  t10 <- seq_len(w) - w
  t5 <- seq_along(idx5) - length(idx5)

  tibble::tibble(
    ls_traj_nbr_min10 = nbr_st$min_val,
    ls_traj_nbr_max10 = nbr_st$max_val,
    ls_traj_nbr_drop10 = nbr_st$drop,
    ls_traj_nbr_recovery = nbr_st$recovery,
    ls_traj_yrs_since_min_nbr = nbr_st$yrs_since_min,
    ls_traj_nbr_slope5 = .row_ols_slope(nbr_mat[, idx5, drop = FALSE], t5),
    ls_traj_nbr_slope10 = .row_ols_slope(nbr_mat, t10),
    ls_traj_ndvi_min10 = ndvi_st$min_val,
    ls_traj_ndvi_drop10 = ndvi_st$drop,
    ls_traj_ndvi_slope5 = .row_ols_slope(ndvi_mat[, idx5, drop = FALSE], t5),
    ls_traj_ndmi_slope5 = .row_ols_slope(ndmi_mat[, idx5, drop = FALSE], t5)
  )
}

#' Extract 10-year Landsat disturbance & recovery trajectories at plots via STAC
#'
#' Deduplicates unique physical plot locations, queries Microsoft Planetary
#' Computer `landsat-c2-l2` once per calendar year across
#' `[min(obs_year) - 9, max(obs_year)]` (Landsat 5 TM for `<= 2011`, Landsat 7
#' ETM+ for `2012`, Landsat 8/9 OLI for `>= 2013`), extracts cloud-masked
#' `120 m` spatially averaged COG overviews (`OVERVIEW_LEVEL = 1`) via fast cell
#' lookup, and summarizes each `(source, source_plot_id, obs_year)` strictly
#' over `[obs_year - 9, obs_year]` using [summarize_trajectory_series()].
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param window_years Integer trajectory lookback length including `obs_year`.
#'   Defaults to `10L`.
#' @param start_mmdd Character growing-season start (`"MM-DD"`). Defaults to
#'   `"06-15"`.
#' @param end_mmdd Character growing-season end (`"MM-DD"`). Defaults to
#'   `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param max_scenes_per_tile Integer clearest scenes retained per WRS-2 tile
#'   per year. Defaults to `2L`.
#' @param overview_level Integer GDAL COG overview level (`1L` = 120 m).
#' @param workers Integer PSOCK workers. Defaults to `12L`.
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"landsat-c2-l2"`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with the 11
#'   columns from [trajectory_feature_names()].
extract_landsat_trajectory_stac <- function(
  plots_sf,
  window_years = 10L,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_tile = 2L,
  overview_level = 1L,
  workers = 12L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2"
) {
  metric_cols <- trajectory_feature_names()
  if (nrow(plots_sf) == 0L) {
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

  window_years <- as.integer(window_years)
  obs_years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))
  cal_years <- seq.int(min(obs_years) - window_years + 1L, max(obs_years))

  # Extract each calendar year once across unique physical plot locations
  uniq_plots <- plots_sf |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE)
  uniq_4326 <- sf::st_transform(uniq_plots, 4326)
  u_coords <- sf::st_coordinates(uniq_4326)
  u_meta <- uniq_4326 |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id") |>
    dplyr::mutate(pt_idx = dplyr::row_number())
  bb <- sf::st_bbox(uniq_4326)
  pad <- 0.02

  band_map <- c(red = "red", nir = "nir08", swir1 = "swir16", swir2 = "swir22")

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
    xy_utm <- terra::crds(pts_utm)
    cells <- terra::cellFromXY(qa_r, xy_utm)
    ok_cell <- !is.na(cells)
    if (!any(ok_cell)) {
      return(NULL)
    }

    qa_vals <- tryCatch(
      as.integer(qa_r[cells[ok_cell]][[1]]),
      error = function(e) NULL
    )
    if (is.null(qa_vals)) {
      return(NULL)
    }
    # Mask fill, dilated cloud, cirrus, cloud, cloud shadow, snow (bits 0:5 = 63L)
    clear_sub <- !is.na(qa_vals) & bitwAnd(qa_vals, 63L) == 0L
    if (!any(clear_sub)) {
      return(NULL)
    }

    clear_cells <- cells[ok_cell][clear_sub]
    pt_idx_clear <- task$pt_idx[ok_cell][clear_sub]

    vals <- list()
    for (nm in names(task$band_hrefs)) {
      href <- task$band_hrefs[[nm]]
      if (is.na(href)) {
        return(NULL)
      }
      dn <- tryCatch(
        {
          r <- terra::rast(paste0("/vsicurl/", href), opts = ovr_opt)
          as.numeric(r[clear_cells][[1]])
        },
        error = function(e) NULL
      )
      if (is.null(dn)) {
        return(NULL)
      }
      sr <- dn * 0.0000275 - 0.2
      vals[[nm]] <- ifelse(is.finite(sr), pmin(pmax(sr, 0), 1), NA_real_)
    }

    r_v <- vals$red
    n_v <- vals$nir
    s1_v <- vals$swir1
    s2_v <- vals$swir2

    nbr <- ifelse((n_v + s2_v) > 1e-6, (n_v - s2_v) / (n_v + s2_v), NA_real_)
    ndvi <- ifelse((n_v + r_v) > 1e-6, (n_v - r_v) / (n_v + r_v), NA_real_)
    ndmi <- ifelse((n_v + s1_v) > 1e-6, (n_v - s1_v) / (n_v + s1_v), NA_real_)

    ok_idx <- is.finite(nbr) | is.finite(ndvi) | is.finite(ndmi)
    if (!any(ok_idx)) {
      return(NULL)
    }
    tibble::tibble(
      pt_idx = pt_idx_clear[ok_idx],
      cal_year = as.integer(task$cal_year),
      nbr = nbr[ok_idx],
      ndvi = ndvi[ok_idx],
      ndmi = ndmi[ok_idx]
    )
  }

  # Annual panels: n_uniq_plots x length(cal_years)
  n_u <- nrow(u_meta)
  n_y <- length(cal_years)
  nbr_panel <- matrix(NA_real_, nrow = n_u, ncol = n_y)
  ndvi_panel <- matrix(NA_real_, nrow = n_u, ncol = n_y)
  ndmi_panel <- matrix(NA_real_, nrow = n_u, ncol = n_y)

  for (yi in seq_along(cal_years)) {
    yr <- cal_years[[yi]]
    t0 <- sprintf("%04d-%sT00:00:00Z", yr, start_mmdd)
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
      plat <- ft$properties$platform %||% ""
      sb <- ft$bbox
      ok_cc <- is.null(cc) || cc <= max_cloud_cover
      # Avoid L7 SLC-off scan gaps whenever L8/9 (2013+) or L5 (<=2011) exist
      ok_plat <- if (yr >= 2013L) {
        !identical(plat, "landsat-7")
      } else if (yr <= 2011L) {
        identical(plat, "landsat-5")
      } else {
        TRUE
      }
      hits <- any(
        u_coords[, 1] >= sb[[1]] &
          u_coords[, 1] <= sb[[3]] &
          u_coords[, 2] >= sb[[2]] &
          u_coords[, 2] <= sb[[4]]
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
        u_coords[, 1] >= sb[[1]] &
          u_coords[, 1] <= sb[[3]] &
          u_coords[, 2] >= sb[[2]] &
          u_coords[, 2] <= sb[[4]]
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
        lon = u_coords[in_box, 1],
        lat = u_coords[in_box, 2],
        pt_idx = in_box,
        cal_year = yr,
        overview_level = as.integer(overview_level)
      )
    }

    if (length(yr_tasks) == 0L) {
      next
    }

    n_workers <- min(as.integer(workers), length(yr_tasks), 12L)
    yr_obs <- if (n_workers > 1L) {
      cl <- parallel::makePSOCKcluster(n_workers)
      res <- tryCatch(
        parallel::parLapplyLB(cl, yr_tasks, run_task),
        finally = parallel::stopCluster(cl)
      )
      res
    } else {
      lapply(yr_tasks, run_task)
    }

    yr_df <- yr_obs |>
      purrr::keep(is.data.frame) |>
      dplyr::bind_rows()

    if (nrow(yr_df) > 0L) {
      yr_med <- yr_df |>
        dplyr::group_by(.data$pt_idx) |>
        dplyr::summarise(
          nbr = stats::median(.data$nbr, na.rm = TRUE),
          ndvi = stats::median(.data$ndvi, na.rm = TRUE),
          ndmi = stats::median(.data$ndmi, na.rm = TRUE),
          .groups = "drop"
        )
      nbr_panel[yr_med$pt_idx, yi] <- yr_med$nbr
      ndvi_panel[yr_med$pt_idx, yi] <- yr_med$ndvi
      ndmi_panel[yr_med$pt_idx, yi] <- yr_med$ndmi
    }
  }

  # Slice strictly [obs_year - window_years + 1, obs_year] for each plot-year
  req_keys <- plots_sf |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id", "obs_year") |>
    dplyr::distinct() |>
    dplyr::left_join(u_meta, by = c("source", "source_plot_id"))

  out_list <- purrr::map(obs_years, function(yr) {
    sub_k <- req_keys[as.integer(req_keys$obs_year) == yr, , drop = FALSE]
    if (nrow(sub_k) == 0L) {
      return(NULL)
    }
    col_idx <- match(seq.int(yr - window_years + 1L, yr), cal_years)
    p_idx <- sub_k$pt_idx
    traj_df <- summarize_trajectory_series(
      nbr_mat = nbr_panel[p_idx, col_idx, drop = FALSE],
      ndvi_mat = ndvi_panel[p_idx, col_idx, drop = FALSE],
      ndmi_mat = ndmi_panel[p_idx, col_idx, drop = FALSE]
    )
    dplyr::bind_cols(
      sub_k[, c("source", "source_plot_id", "obs_year"), drop = FALSE],
      traj_df
    )
  })

  dplyr::bind_rows(out_list)
}

#' Build an aligned 30 m 10-year Landsat disturbance & recovery trajectory COG
#'
#' Builds 10 annual summer (`06-15` to `09-15`) Landsat C2 L2 median composites
#' over `[year - window_years + 1, year]` at `120 m` resolution (scale-matched
#' to Stage A `OVERVIEW_LEVEL = 1` extraction) via `gdalcubes`, computes the 11
#' trajectory features from [summarize_trajectory_series()], bilinearly
#' resamples onto `template_grid` (`EPSG:5070`, 30 m), writes a ZSTD COG, and
#' asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target prediction year (e.g. `2024L`).
#' @param out_path Character destination `.tif` path.
#' @param window_years Integer lookback window including `year`. Defaults to `10L`.
#' @param start_mmdd Character growing-season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character growing-season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param max_scenes_per_year Integer clearest scenes per WRS-2 tile per year.
#'   Defaults to `2L`.
#' @param coarse_res Numeric working resolution in meters (`120`).
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"landsat-c2-l2"`).
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character `out_path` to the aligned 11-band trajectory COG.
build_landsat_trajectory_tile <- function(
  template_grid,
  year,
  out_path,
  window_years = 10L,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_year = 2L,
  coarse_res = 120,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  year <- as.integer(year)
  window_years <- as.integer(window_years)
  cal_years <- seq.int(year - window_years + 1L, year)

  ext_5070 <- terra::ext(template_grid)
  crs_5070 <- terra::crs(template_grid)
  # Padded 120 m coarse grid covering template_grid cleanly
  pad_m <- coarse_res * 2
  coarse_tpl <- make_template_grid(
    bbox = c(
      xmin = unname(ext_5070$xmin) - pad_m,
      xmax = unname(ext_5070$xmax) + pad_m,
      ymin = unname(ext_5070$ymin) - pad_m,
      ymax = unname(ext_5070$ymax) + pad_m
    ),
    crs = crs_5070,
    res = coarse_res,
    origin = terra::origin(template_grid)
  )
  c_ext <- terra::ext(coarse_tpl)
  nx <- terra::ncol(coarse_tpl)
  ny <- terra::nrow(coarse_tpl)
  n_cells <- nx * ny

  bbox_4326 <- sf::st_as_sfc(sf::st_bbox(
    as.vector(c_ext)[c("xmin", "ymin", "xmax", "ymax")],
    crs = sf::st_crs(crs_5070)
  )) |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  gdalcubes::gdalcubes_options(parallel = as.integer(threads))
  qa_mask <- gdalcubes::image_mask(
    "qa_pixel",
    bits = 0:5,
    values = 0,
    invert = TRUE
  )

  nbr_mat <- matrix(NA_real_, nrow = n_cells, ncol = window_years)
  ndvi_mat <- matrix(NA_real_, nrow = n_cells, ncol = window_years)
  ndmi_mat <- matrix(NA_real_, nrow = n_cells, ncol = window_years)

  tmp_dir <- tempfile("vmap_traj_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  for (yi in seq_along(cal_years)) {
    yr <- cal_years[[yi]]
    t0 <- sprintf("%04d-%sT00:00:00Z", yr, start_mmdd)
    t1 <- sprintf("%04d-%sT23:59:59Z", yr, end_mmdd)

    items <- rstac::stac(stac_url) |>
      rstac::stac_search(
        collections = collection,
        bbox = c(
          bbox_4326[["xmin"]],
          bbox_4326[["ymin"]],
          bbox_4326[["xmax"]],
          bbox_4326[["ymax"]]
        ),
        datetime = paste0(t0, "/", t1),
        limit = 200
      ) |>
      rstac::get_request() |>
      rstac::items_fetch()

    meta_rows <- purrr::imap(items$features, function(ft, i) {
      cc <- ft$properties$`eo:cloud_cover`
      plat <- ft$properties$platform %||% ""
      ok_cc <- is.null(cc) || cc <= max_cloud_cover
      ok_plat <- if (yr >= 2013L) {
        !identical(plat, "landsat-7")
      } else if (yr <= 2011L) {
        identical(plat, "landsat-5")
      } else {
        TRUE
      }
      if (!ok_cc || !ok_plat) {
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
      dplyr::slice_head(n = as.integer(max_scenes_per_year)) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")

    items$features <- items$features[keep_idx]
    signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

    col_obj <- gdalcubes::stac_image_collection(
      signed$features,
      asset_names = c("red", "nir08", "swir16", "swir22", "qa_pixel"),
      url_fun = function(u) paste0("/vsicurl/", u)
    )

    v <- gdalcubes::cube_view(
      srs = "EPSG:5070",
      extent = list(
        left = unname(c_ext$xmin),
        right = unname(c_ext$xmax),
        bottom = unname(c_ext$ymin),
        top = unname(c_ext$ymax),
        t0 = sprintf("%04d-%s", yr, start_mmdd),
        t1 = sprintf("%04d-%s", yr, end_mmdd)
      ),
      nx = nx,
      ny = ny,
      nt = 1L,
      aggregation = "median",
      resampling = "bilinear"
    )

    cube <- gdalcubes::raster_cube(col_obj, v, mask = qa_mask) |>
      gdalcubes::select_bands(c("red", "nir08", "swir16", "swir22")) |>
      gdalcubes::reduce_time(c(
        "median(red)",
        "median(nir08)",
        "median(swir16)",
        "median(swir22)"
      ))
    written <- gdalcubes::write_tif(
      cube,
      dir = tmp_dir,
      prefix = sprintf("yr_%04d_", yr)
    )
    if (length(written) == 0L || !file.exists(written[[1]])) {
      next
    }
    r_yr <- terra::rast(written[[1]])
    names(r_yr) <- c("red", "nir08", "swir16", "swir22")
    read_band <- function(bname) {
      sr <- terra::values(r_yr[[bname]], mat = FALSE) * 0.0000275 - 0.2
      ifelse(is.finite(sr), pmin(pmax(sr, 0), 1), NA_real_)
    }
    r_v <- read_band("red")
    n_v <- read_band("nir08")
    s1_v <- read_band("swir16")
    s2_v <- read_band("swir22")
    nbr_mat[, yi] <- ifelse(
      (n_v + s2_v) > 1e-6,
      (n_v - s2_v) / (n_v + s2_v),
      NA_real_
    )
    ndvi_mat[, yi] <- ifelse(
      (n_v + r_v) > 1e-6,
      (n_v - r_v) / (n_v + r_v),
      NA_real_
    )
    ndmi_mat[, yi] <- ifelse(
      (n_v + s1_v) > 1e-6,
      (n_v - s1_v) / (n_v + s1_v),
      NA_real_
    )
    unlink(written)
  }

  traj_df <- summarize_trajectory_series(nbr_mat, ndvi_mat, ndmi_mat)
  coarse_out <- terra::rast(coarse_tpl, nlyrs = ncol(traj_df))
  names(coarse_out) <- names(traj_df)
  terra::values(coarse_out) <- as.matrix(traj_df)

  fine_out <- terra::resample(coarse_out, template_grid, method = "bilinear")
  names(fine_out) <- names(traj_df)

  write_zstd_cog(fine_out, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
