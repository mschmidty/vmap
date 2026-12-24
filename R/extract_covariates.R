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
#' `obs_year`, masks pixels where any of QA_PIXEL bits 0..5 are set (Fill,
#' Dilated Cloud, Cirrus, Cloud, Cloud Shadow, Snow), streams only clear pixel
#' values over `/vsicurl/` without building wall-to-wall rasters, applies
#' official C2 L2 scaling (`DN * 0.0000275 - 0.2`), and computes plot-year
#' medians and spectral indices (`ndvi`, `nbr`, `ndmi`, `evi`).
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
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

  per_year <- purrr::map(years, function(yr) {
    yr_idx <- which(as.integer(plots_sf$obs_year) == yr)
    yr_plots_4326 <- plots_4326[yr_idx, ]
    yr_coords <- sf::st_coordinates(yr_plots_4326)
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

    keep_idx <- purrr::map_lgl(items$features, function(ft) {
      cc <- ft$properties$`eo:cloud_cover`
      plat <- ft$properties$platform
      ok_cc <- is.null(cc) || cc <= max_cloud_cover
      ok_plat <- yr < 2013L || !identical(plat, "landsat-7")
      ok_cc && ok_plat
    })
    items$features <- items$features[keep_idx]
    if (length(items$features) == 0L) {
      return(NULL)
    }

    signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

    scene_obs <- purrr::map(signed$features, function(ft) {
      sb <- ft$bbox
      in_box <- which(
        yr_coords[, 1] >= sb[[1]] &
          yr_coords[, 1] <= sb[[3]] &
          yr_coords[, 2] >= sb[[2]] &
          yr_coords[, 2] <= sb[[4]]
      )
      if (length(in_box) == 0L) {
        return(NULL)
      }

      qa_href <- ft$assets$qa_pixel$href
      if (is.null(qa_href)) {
        return(NULL)
      }

      qa_r <- tryCatch(
        terra::rast(paste0("/vsicurl/", qa_href)),
        error = function(e) NULL
      )
      if (is.null(qa_r)) {
        return(NULL)
      }

      pts_utm <- yr_plots_4326[in_box, ] |>
        sf::st_transform(terra::crs(qa_r)) |>
        terra::vect()

      qa_vals <- terra::extract(qa_r, pts_utm, ID = FALSE)[[1]]
      clear_mask <- !is.na(qa_vals) &
        bitwAnd(as.integer(qa_vals), 63L) == 0L
      if (!any(clear_mask)) {
        return(NULL)
      }

      clear_idx <- in_box[clear_mask]
      pts_clear <- pts_utm[clear_mask]

      band_vals <- purrr::imap(band_map, function(asset_nm, out_nm) {
        href <- ft$assets[[asset_nm]]$href
        if (is.null(href)) {
          return(rep(NA_real_, length(clear_idx)))
        }
        r <- terra::rast(paste0("/vsicurl/", href))
        dn <- terra::extract(r, pts_clear, ID = FALSE)[[1]]
        sr <- as.numeric(dn) * 0.0000275 - 0.2
        ifelse(is.na(sr), NA_real_, pmin(pmax(sr, 0), 1))
      })

      dplyr::bind_cols(
        yr_plots_4326[clear_idx, ] |>
          sf::st_drop_geometry() |>
          dplyr::select("source", "source_plot_id", "obs_year"),
        tibble::as_tibble(band_vals)
      )
    })

    dplyr::bind_rows(scene_obs)
  }) |>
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
