#' Compute Sentinel-1 RTC dB backscatter and radar vegetation indices
#'
#' Converts linear terrain-flattened gamma0 power values (`vv`, `vh > 0`) to
#' decibels (`vv_db`, `vh_db`), cross-to-co-pol ratio (`vh_vv_db`), and Radar
#' Vegetation Index (`rvi = 4 * vh / (vv + vh)`). Works on either a 2-layer
#' `terra::SpatRaster` (`vv`, `vh`) or a numeric data frame.
#'
#' @param x A 2-layer `terra::SpatRaster` named `vv` and `vh` (linear gamma0),
#'   or a data frame containing numeric `vv` and `vh` columns.
#'
#' @return A 4-layer `terra::SpatRaster` or data frame with `vv_db`, `vh_db`,
#'   `vh_vv_db`, and `rvi`.
compute_s1_indices <- function(x) {
  if (inherits(x, "SpatRaster")) {
    vv <- terra::ifel(x[["vv"]] > 0, x[["vv"]], NA)
    vh <- terra::ifel(x[["vh"]] > 0, x[["vh"]], NA)
    vv_db <- 10 * log10(vv)
    vh_db <- 10 * log10(vh)
    vh_vv_db <- vh_db - vv_db
    rvi <- 4 * vh / (vv + vh)
    out <- c(vv_db, vh_db, vh_vv_db, rvi)
    names(out) <- c("vv_db", "vh_db", "vh_vv_db", "rvi")
    return(out)
  }

  vv <- ifelse(!is.na(x$vv) & x$vv > 0, as.numeric(x$vv), NA_real_)
  vh <- ifelse(!is.na(x$vh) & x$vh > 0, as.numeric(x$vh), NA_real_)
  vv_db <- 10 * log10(vv)
  vh_db <- 10 * log10(vh)
  tibble::tibble(
    vv_db = vv_db,
    vh_db = vh_db,
    vh_vv_db = vh_db - vv_db,
    rvi = 4 * vh / (vv + vh)
  )
}

#' Summarize per-scene linear Sentinel-1 RTC observations to plot-year medians
#'
#' Aggregates linear gamma0 (`vv`, `vh > 0`) via median per
#' `(source, source_plot_id, obs_year)` before transforming to dB (`vv_db`,
#' `vh_db`, `vh_vv_db`) and `rvi` so radiometric speckle averaging occurs in
#' linear power units.
#'
#' @param obs_df Data frame with `source`, `source_plot_id`, `obs_year`, `vv`,
#'   and `vh` (linear gamma0 power).
#' @param prefix Character column prefix (`"s1_"` for summer, `"s1_winter_"` for
#'   winter). Defaults to `"s1_"`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>vv_db`, `<prefix>vh_db`, `<prefix>vh_vv_db`, `<prefix>rvi`, and
#'   `<prefix>n_obs`.
summarize_s1_obs <- function(obs_df, prefix = "s1_") {
  metric_cols <- c("vv_db", "vh_db", "vh_vv_db", "rvi", "n_obs")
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

  med_df <- obs_df |>
    dplyr::filter(
      !is.na(.data$vv),
      .data$vv > 0,
      !is.na(.data$vh),
      .data$vh > 0
    ) |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c("source", "source_plot_id", "obs_year")))
    ) |>
    dplyr::summarise(
      vv = stats::median(.data$vv, na.rm = TRUE),
      vh = stats::median(.data$vh, na.rm = TRUE),
      n_obs = dplyr::n(),
      .groups = "drop"
    )

  if (nrow(med_df) == 0L) {
    return(summarize_s1_obs(data.frame(), prefix = prefix))
  }

  idx_df <- compute_s1_indices(med_df)
  out <- dplyr::bind_cols(
    med_df[, c("source", "source_plot_id", "obs_year"), drop = FALSE],
    idx_df,
    tibble::tibble(n_obs = as.integer(med_df$n_obs))
  )
  names(out)[-(1:3)] <- paste0(prefix, metric_cols)
  out
}

#' Compute cross-season Sentinel-1 and Sentinel-2 phenology deltas
#'
#' Appends seasonal contrast features (`s1_d_vh_sum_win`, `s1_d_vh_vv_sum_win`,
#' `s2_d_ndre1_sum_fall`, `s2_d_cire_sum_fall`) whenever both contributing
#' seasonal columns/layers exist on a data frame or `terra::SpatRaster`.
#'
#' @param x A data frame / `sf` table or `terra::SpatRaster`.
#'
#' @return `x` with any computable Sentinel seasonal delta columns/layers
#'   appended.
compute_sentinel_deltas <- function(x) {
  nm <- names(x)
  pairs <- list(
    s1_d_vh_sum_win = c("s1_vh_db", "s1_winter_vh_db"),
    s1_d_vh_vv_sum_win = c("s1_vh_vv_db", "s1_winter_vh_vv_db"),
    s2_d_ndre1_sum_fall = c("s2_ndre1", "s2_fall_ndre1"),
    s2_d_cire_sum_fall = c("s2_cire", "s2_fall_cire")
  )

  if (inherits(x, "SpatRaster")) {
    extra <- list()
    for (out_nm in names(pairs)) {
      p <- pairs[[out_nm]]
      if (all(p %in% nm)) {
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
    if (all(p %in% nm)) {
      x[[out_nm]] <- as.numeric(x[[p[[1]]]]) - as.numeric(x[[p[[2]]]])
    }
  }
  x
}

#' Extract seasonal Sentinel-1 RTC backscatter medians at plot locations via STAC
#'
#' Queries Microsoft Planetary Computer `sentinel-1-rtc` (10 m radiometrically
#' terrain-corrected C-band SAR) for each plot `obs_year`, selects up to
#' `max_scenes_per_track` evenly spaced passes per orbit-footprint track to
#' reduce speckle and balance ascending/descending mountain geometry, extracts
#' linear gamma0 (`vv`, `vh`) within `buffer_m` (default 15 m, matching the 30 m
#' grid and suppressing 10 m speckle), and converts temporal medians to dB and
#' RVI via [summarize_s1_obs()].
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_scenes_per_track Integer maximum scenes retained per
#'   `(orbit_state, relative_orbit, lat_band)` footprint per year. Defaults to
#'   `3L`.
#' @param buffer_m Numeric extraction buffer radius in meters (in scene UTM CRS)
#'   averaged in linear gamma0 power units. Defaults to `15`.
#' @param prefix Character column prefix (`"s1_"` or `"s1_winter_"`).
#' @param workers Integer parallel PSOCK workers. Defaults to `16L`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID (`"sentinel-1-rtc"`).
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>*` SAR features and `<prefix>n_obs`.
extract_s1_points_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_scenes_per_track = 3L,
  buffer_m = 15,
  prefix = "s1_",
  workers = 16L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "sentinel-1-rtc"
) {
  if (nrow(plots_sf) == 0L) {
    return(summarize_s1_obs(data.frame(), prefix = prefix))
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

    # Use 40m (OVERVIEW_LEVEL=1) spatially averaged COG overview for ~30m grid
    # speckle reduction and 4x fewer Azure West Europe HTTP range requests
    open_opts <- if (isTRUE(task$buffer_m > 0)) {
      "OVERVIEW_LEVEL=1"
    } else {
      character()
    }
    r_vv <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$vv_href), opts = open_opts),
      error = function(e) NULL
    )
    if (is.null(r_vv)) {
      return(NULL)
    }
    r_vh <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$vh_href), opts = open_opts),
      error = function(e) NULL
    )
    if (is.null(r_vh)) {
      return(NULL)
    }

    pts_wgs <- terra::vect(
      cbind(task$lon, task$lat),
      type = "points",
      crs = "EPSG:4326"
    )
    pts_utm <- terra::project(pts_wgs, terra::crs(r_vv))
    xy_utm <- terra::crds(pts_utm)

    extract_one <- function(r) {
      tryCatch(
        {
          cells <- terra::cellFromXY(r, xy_utm)
          v <- rep(NA_real_, length(cells))
          ok_c <- !is.na(cells)
          if (any(ok_c)) {
            v[ok_c] <- as.numeric(r[cells[ok_c]][[1]])
          }
          ifelse(is.finite(v) & v > 0, v, NA_real_)
        },
        error = function(e) rep(NA_real_, nrow(task$meta))
      )
    }

    vv_vals <- extract_one(r_vv)
    vh_vals <- extract_one(r_vh)
    ok <- is.finite(vv_vals) & vv_vals > 0 & is.finite(vh_vals) & vh_vals > 0
    if (!any(ok)) {
      return(NULL)
    }

    out_df <- task$meta[ok, , drop = FALSE]
    out_df$vv <- vv_vals[ok]
    out_df$vh <- vh_vals[ok]
    out_df
  }

  # Cap Azure Blob concurrency to 12 workers and process year-by-year so SAS
  # tokens stay fresh and progress is visible
  n_workers <- min(as.integer(workers), 12L)
  cl <- if (n_workers > 1L) {
    parallel::makePSOCKcluster(n_workers)
  } else {
    NULL
  }
  if (!is.null(cl)) {
    on.exit(parallel::stopCluster(cl), add = TRUE)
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
        limit = 500
      ) |>
      rstac::get_request() |>
      rstac::items_fetch()

    meta_rows <- purrr::imap(items$features, function(ft, i) {
      sb <- ft$bbox
      if (is.null(ft$assets$vv$href) || is.null(ft$assets$vh$href)) {
        return(NULL)
      }
      hits <- any(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (!hits) {
        return(NULL)
      }
      lat_band <- round((sb[[2]] + sb[[4]]) / 2, 0)
      track_id <- paste0(
        ft$properties$`sat:orbit_state`,
        "_",
        ft$properties$`sat:relative_orbit`,
        "_",
        lat_band
      )
      dt_str <- ft$properties$datetime
      tibble::tibble(
        idx = i,
        track_id = track_id,
        dt = if (is.null(dt_str)) "" else as.character(dt_str)
      )
    }) |>
      dplyr::bind_rows()

    if (nrow(meta_rows) == 0L) {
      next
    }

    keep_idx <- meta_rows |>
      dplyr::arrange(.data$track_id, .data$dt) |>
      dplyr::group_by(.data$track_id) |>
      dplyr::group_modify(function(df, key) {
        n_tot <- nrow(df)
        k <- min(n_tot, as.integer(max_scenes_per_track))
        pos <- unique(round(seq(1, n_tot, length.out = k)))
        df[pos, , drop = FALSE]
      }) |>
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
      if (length(in_box) == 0L) {
        next
      }
      yr_tasks[[length(yr_tasks) + 1L]] <- list(
        vv_href = ft$assets$vv$href,
        vh_href = ft$assets$vh$href,
        lon = yr_coords[in_box, 1],
        lat = yr_coords[in_box, 2],
        buffer_m = as.numeric(buffer_m),
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }

    if (length(yr_tasks) == 0L) {
      next
    }

    t_yr <- proc.time()[[3]]
    yr_obs <- if (!is.null(cl) && length(yr_tasks) > 1L) {
      parallel::parLapplyLB(cl, yr_tasks, run_task)
    } else {
      lapply(yr_tasks, run_task)
    }
    yr_df <- yr_obs |>
      purrr::keep(is.data.frame) |>
      dplyr::bind_rows()
    message(sprintf(
      "[S1 %s%d] %d scenes -> %d obs across %d plots (%.1fs)",
      prefix,
      yr,
      length(yr_tasks),
      nrow(yr_df),
      length(yr_idx),
      proc.time()[[3]] - t_yr
    ))
    if (nrow(yr_df) > 0L) {
      all_obs[[length(all_obs) + 1L]] <- yr_df
    }
  }

  per_year <- dplyr::bind_rows(all_obs)
  summarize_s1_obs(per_year, prefix = prefix)
}

#' Build a single-season Sentinel-1 RTC 30m COG aligned to template_grid
#'
#' Streams linear `vv` and `vh` gamma0 through `gdalcubes` with spatial
#' averaging (`resampling = "average"`) onto `template_grid` (`EPSG:5070`,
#' 30 m), computes temporal medians in linear power units, converts to dB and
#' RVI via [compute_s1_indices()], writes a ZSTD COG, and asserts grid
#' alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param out_path Character destination `.tif` path.
#' @param start_mmdd Character season start (`"MM-DD"`).
#' @param end_mmdd Character season end (`"MM-DD"`).
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID (`"sentinel-1-rtc"`).
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character `out_path` to the aligned 4-band SAR COG.
build_s1_composite <- function(
  template_grid,
  year,
  out_path,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_scenes_per_track = 3L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "sentinel-1-rtc",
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

  keep <- purrr::map_lgl(items$features, function(ft) {
    !is.null(ft$assets$vv$href) && !is.null(ft$assets$vh$href)
  })
  items$features <- items$features[keep]
  if (length(items$features) == 0L) {
    stop(
      sprintf("No Sentinel-1 RTC STAC items found for %s..%s.", t0, t1),
      call. = FALSE
    )
  }

  # Cap scenes per orbit-footprint track to evenly spaced dates for fast tiling
  if (!is.null(max_scenes_per_track) && is.finite(max_scenes_per_track)) {
    meta_rows <- purrr::imap(items$features, function(ft, i) {
      sb <- ft$bbox
      lat_band <- round((sb[[2]] + sb[[4]]) / 2, 0)
      tibble::tibble(
        idx = i,
        track_id = paste0(
          ft$properties$`sat:orbit_state`,
          "_",
          ft$properties$`sat:relative_orbit`,
          "_",
          lat_band
        ),
        dt = as.character(ft$properties$datetime %||% "")
      )
    }) |>
      dplyr::bind_rows()
    keep_idx <- meta_rows |>
      dplyr::arrange(.data$track_id, .data$dt) |>
      dplyr::group_by(.data$track_id) |>
      dplyr::group_modify(function(df, key) {
        k <- min(nrow(df), as.integer(max_scenes_per_track))
        df[unique(round(seq(1, nrow(df), length.out = k))), , drop = FALSE]
      }) |>
      dplyr::ungroup() |>
      dplyr::pull("idx")
    items$features <- items$features[keep_idx]
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())
  ic <- gdalcubes::stac_image_collection(
    signed$features,
    asset_names = c("vv", "vh"),
    url_fun = function(x) paste0("/vsicurl/", x)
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
    resampling = "average"
  )

  tmp_dir <- tempfile("s1_cube_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gdalcubes::gdalcubes_options(parallel = as.integer(threads))
  cube <- gdalcubes::raster_cube(ic, view) |>
    gdalcubes::select_bands(c("vv", "vh")) |>
    gdalcubes::reduce_time(c("median(vv)", "median(vh)"))

  raw_tif <- gdalcubes::write_tif(cube, dir = tmp_dir, prefix = "s1_")[[1]]
  r_lin <- terra::rast(raw_tif)
  names(r_lin) <- c("vv", "vh")
  r_out <- compute_s1_indices(r_lin)

  write_zstd_cog(r_out, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Build a multi-season Sentinel-1 RTC + seasonal-delta 30m COG for a tile
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param seasons_cfg Named list of season specs (`start_mmdd`, `end_mmdd`).
#' @param out_path Character destination `.tif` path.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID.
#' @param threads Integer `gdalcubes` worker threads.
#'
#' @return Character `out_path` to the aligned multi-season Sentinel-1 COG.
build_s1_seasonal_composite <- function(
  template_grid,
  year,
  seasons_cfg,
  out_path,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "sentinel-1-rtc",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  tmp_dir <- tempfile("s1_seas_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  season_rasts <- purrr::imap(seasons_cfg, function(scfg, sname) {
    p_i <- build_s1_composite(
      template_grid = template_grid,
      year = year,
      out_path = file.path(tmp_dir, paste0(sname, ".tif")),
      start_mmdd = scfg$start_mmdd,
      end_mmdd = scfg$end_mmdd,
      stac_url = stac_url,
      collection = collection,
      threads = threads
    )
    r <- terra::rast(p_i)
    assert_grid_aligned(r, template_grid, check_extent = TRUE)
    pref <- if (identical(sname, "summer")) "s1_" else paste0("s1_", sname, "_")
    names(r) <- paste0(pref, names(r))
    r
  })

  stacked <- do.call(c, unname(season_rasts)) |>
    compute_sentinel_deltas()

  write_zstd_cog(stacked, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
