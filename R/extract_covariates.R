#' Summarize clear Landsat C2 L2 scene extractions to plot-year medians
#'
#' Computes median surface reflectance (`blue`, `green`, `red`, `nir`, `swir1`,
#' `swir2`) and spectral indices (`ndvi`, `nbr`, `ndmi`, `evi`) plus clear
#' observation count (`ls_n_obs`) per `(source, source_plot_id, obs_year)`.
#'
#' @param obs_df Data frame of cloud-masked per-scene surface reflectance
#'   observations (`[0, 1]`) with `source`, `source_plot_id`, `obs_year`,
#'   `blue`, `green`, `red`, `nir`, `swir1`, `swir2`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `ls_*` columns.
summarize_landsat_obs <- function(obs_df) {
  if (nrow(obs_df) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer(),
      ls_blue = numeric(),
      ls_green = numeric(),
      ls_red = numeric(),
      ls_nir = numeric(),
      ls_swir1 = numeric(),
      ls_swir2 = numeric(),
      ls_ndvi = numeric(),
      ls_nbr = numeric(),
      ls_ndmi = numeric(),
      ls_evi = numeric(),
      ls_n_obs = integer()
    ))
  }

  obs_df |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c("source", "source_plot_id", "obs_year")))
    ) |>
    dplyr::summarise(
      ls_blue = stats::median(.data$blue, na.rm = TRUE),
      ls_green = stats::median(.data$green, na.rm = TRUE),
      ls_red = stats::median(.data$red, na.rm = TRUE),
      ls_nir = stats::median(.data$nir, na.rm = TRUE),
      ls_swir1 = stats::median(.data$swir1, na.rm = TRUE),
      ls_swir2 = stats::median(.data$swir2, na.rm = TRUE),
      ls_n_obs = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      ls_ndvi = (.data$ls_nir - .data$ls_red) / (.data$ls_nir + .data$ls_red),
      ls_nbr = (.data$ls_nir - .data$ls_swir2) /
        (.data$ls_nir + .data$ls_swir2),
      ls_ndmi = (.data$ls_nir - .data$ls_swir1) /
        (.data$ls_nir + .data$ls_swir1),
      ls_evi = 2.5 *
        (.data$ls_nir - .data$ls_red) /
        (.data$ls_nir + 6 * .data$ls_red - 7.5 * .data$ls_blue + 1)
    )
}

#' Extract growing-season Landsat C2 L2 medians directly at plot locations via STAC
#'
#' Queries Microsoft Planetary Computer `landsat-c2-l2` for each plot
#' `obs_year`, selects the clearest `max_scenes_per_tile` scenes per WRS-2
#' Path/Row, masks pixels where any of QA_PIXEL bits 0..5 are set (Fill,
#' Dilated Cloud, Cirrus, Cloud, Cloud Shadow, Snow), streams only clear pixel
#' values over `/vsicurl/` via a PSOCK worker cluster (safe with GDAL/libcurl),
#' applies official C2 L2 scaling (`DN * 0.0000275 - 0.2`), and computes
#' plot-year medians and spectral indices (`ndvi`, `nbr`, `ndmi`, `evi`).
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param max_scenes_per_tile Integer clearest scenes retained per WRS-2
#'   Path/Row per year. Defaults to `3L`.
#' @param workers Integer parallel PSOCK workers. Defaults to `10L`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID. Defaults to `"landsat-c2-l2"`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `ls_*` surface reflectance bands, spectral indices, and `ls_n_obs`.
extract_landsat_points_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_tile = 3L,
  workers = 10L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2"
) {
  if (nrow(plots_sf) == 0L) {
    return(summarize_landsat_obs(data.frame()))
  }

  plots_4326 <- sf::st_transform(plots_sf, 4326)
  years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))

  band_map <- c(
    blue = "blue",
    green = "green",
    red = "red",
    nir = "nir08",
    swir1 = "swir16",
    swir2 = "swir22"
  )

  # Build plain serializable scene tasks across all years
  tasks <- list()
  for (yr in years) {
    yr_idx <- which(as.integer(plots_sf$obs_year) == yr)
    yr_plots_4326 <- plots_4326[yr_idx, ]
    yr_coords <- sf::st_coordinates(yr_plots_4326)
    yr_meta <- yr_plots_4326 |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year")
    bb <- sf::st_bbox(yr_plots_4326)

    t0 <- sprintf("%04d-%sT00:00:00Z", yr, start_mmdd)
    t1 <- sprintf("%04d-%sT23:59:59Z", yr, end_mmdd)

    items <- rstac::stac(stac_url) |>
      rstac::stac_search(
        collections = collection,
        bbox = c(bb[["xmin"]], bb[["ymin"]], bb[["xmax"]], bb[["ymax"]]),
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
      tasks[[length(tasks) + 1L]] <- list(
        qa_href = ft$assets$qa_pixel$href,
        band_hrefs = hrefs,
        lon = yr_coords[in_box, 1],
        lat = yr_coords[in_box, 2],
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }
  }

  if (length(tasks) == 0L) {
    return(summarize_landsat_obs(data.frame()))
  }

  run_task <- function(task) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")

    qa_r <- tryCatch(
      terra::rast(paste0("/vsicurl/", task$qa_href)),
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

    qa_vals <- terra::extract(qa_r, pts_utm, ID = FALSE)[[1]]
    clear_mask <- !is.na(qa_vals) & bitwAnd(as.integer(qa_vals), 63L) == 0L
    if (!any(clear_mask)) {
      return(NULL)
    }

    pts_clear <- pts_utm[clear_mask]
    out_df <- task$meta[clear_mask, , drop = FALSE]

    for (nm in names(task$band_hrefs)) {
      href <- task$band_hrefs[[nm]]
      if (is.na(href)) {
        out_df[[nm]] <- NA_real_
      } else {
        r <- terra::rast(paste0("/vsicurl/", href))
        dn <- terra::extract(r, pts_clear, ID = FALSE)[[1]]
        sr <- as.numeric(dn) * 0.0000275 - 0.2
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

  summarize_landsat_obs(per_year)
}

#' Assemble plot-level training table by joining extracted covariate tibbles
#'
#' Left-joins one or more covariate tibbles keyed by
#' `(source, source_plot_id, obs_year)` onto `plots_sf`, preserving `EPSG:5070`
#' geometry and asserting no unexpected row duplication.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` from
#'   [harmonize_plots()].
#' @param covariate_list List of covariate tibbles keyed by `source`,
#'   `source_plot_id`, and `obs_year`.
#'
#' @return An `sf` data frame with all plot attributes and joined covariates.
assemble_training_table <- function(plots_sf, covariate_list) {
  keys <- c("source", "source_plot_id", "obs_year")
  out <- plots_sf

  for (cov_df in covariate_list) {
    if (is.null(cov_df) || nrow(cov_df) == 0L) {
      next
    }
    cov_dedup <- dplyr::distinct(
      cov_df,
      dplyr::across(dplyr::all_of(keys)),
      .keep_all = TRUE
    )
    out <- dplyr::left_join(out, cov_dedup, by = keys)
  }

  if (nrow(out) != nrow(plots_sf)) {
    stop("Covariate join changed plot row count.", call. = FALSE)
  }

  out
}
