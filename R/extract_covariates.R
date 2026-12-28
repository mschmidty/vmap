#' Summarize clear Landsat C2 L2 scene extractions to plot-year medians
#'
#' Computes median surface reflectance (`blue`, `green`, `red`, `nir`, `swir1`,
#' `swir2`) and spectral indices (`ndvi`, `nbr`, `ndmi`, `evi`) plus clear
#' observation count (`<prefix>n_obs`) per `(source, source_plot_id, obs_year)`.
#'
#' @param obs_df Data frame of cloud-masked per-scene surface reflectance
#'   observations (`[0, 1]`) with `source`, `source_plot_id`, `obs_year`,
#'   `blue`, `green`, `red`, `nir`, `swir1`, `swir2`.
#' @param prefix Character column prefix (e.g. `"ls_"` for summer,
#'   `"ls_fall_"` for fall). Defaults to `"ls_"`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>*` columns.
summarize_landsat_obs <- function(obs_df, prefix = "ls_") {
  metric_cols <- c(
    "blue",
    "green",
    "red",
    "nir",
    "swir1",
    "swir2",
    "ndvi",
    "nbr",
    "ndmi",
    "evi",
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
      blue = stats::median(.data$blue, na.rm = TRUE),
      green = stats::median(.data$green, na.rm = TRUE),
      red = stats::median(.data$red, na.rm = TRUE),
      nir = stats::median(.data$nir, na.rm = TRUE),
      swir1 = stats::median(.data$swir1, na.rm = TRUE),
      swir2 = stats::median(.data$swir2, na.rm = TRUE),
      n_obs = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      ndvi = (.data$nir - .data$red) / (.data$nir + .data$red),
      nbr = (.data$nir - .data$swir2) / (.data$nir + .data$swir2),
      ndmi = (.data$nir - .data$swir1) / (.data$nir + .data$swir1),
      evi = 2.5 *
        (.data$nir - .data$red) /
        (.data$nir + 6 * .data$red - 7.5 * .data$blue + 1)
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

#' Extract seasonal Landsat C2 L2 medians directly at plot locations via STAC
#'
#' Queries Microsoft Planetary Computer `landsat-c2-l2` for each plot
#' `obs_year`, selects the clearest `max_scenes_per_tile` scenes per WRS-2
#' Path/Row, masks pixels using `QA_PIXEL` (`bits 0:5` when `mask_snow = TRUE`,
#' `bits 0:4` when `mask_snow = FALSE`), streams only clear pixel values over
#' `/vsicurl/` via a PSOCK worker cluster, applies official C2 L2 scaling
#' (`DN * 0.0000275 - 0.2`), and computes plot-year medians and spectral
#' indices (`ndvi`, `nbr`, `ndmi`, `evi`). Supports year-wrapping windows (e.g.
#' winter `"11-16"` to `"03-31"`) and optional focal buffer extraction for
#' fuzzed FIA plots (`fuzzed_buffer_m > 0`).
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param max_scenes_per_tile Integer clearest scenes retained per WRS-2
#'   Path/Row per year. Defaults to `3L`.
#' @param mask_snow Logical; if `TRUE` mask snow bit 5 (bitmask `63L`), else
#'   mask clouds/shadows only (`31L`). Defaults to `TRUE`.
#' @param prefix Character column prefix for returned metrics. Defaults to `"ls_"`.
#' @param fuzzed_buffer_m Numeric focal radius in meters applied to
#'   `coord_precision == "fuzzed"` plots (`0` extracts point pixel). Defaults to `0`.
#' @param workers Integer parallel PSOCK workers. Defaults to `10L`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID. Defaults to `"landsat-c2-l2"`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `<prefix>*` surface reflectance bands, spectral indices, and `<prefix>n_obs`.
extract_landsat_points_stac <- function(
  plots_sf,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  max_scenes_per_tile = 3L,
  mask_snow = TRUE,
  prefix = "ls_",
  fuzzed_buffer_m = 0,
  workers = 10L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2"
) {
  if (nrow(plots_sf) == 0L) {
    return(summarize_landsat_obs(data.frame(), prefix = prefix))
  }

  plots_4326 <- sf::st_transform(plots_sf, 4326)
  years <- sort(unique(stats::na.omit(as.integer(plots_sf$obs_year))))
  qa_bitmask <- if (isTRUE(mask_snow)) 63L else 31L
  has_prec <- "coord_precision" %in% names(plots_sf)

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

    start_yr <- if (start_mmdd > end_mmdd) yr - 1L else yr
    t0 <- sprintf("%04d-%sT00:00:00Z", start_yr, start_mmdd)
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
        is_fuzzed = if (has_prec) {
          as.character(yr_plots_4326$coord_precision[in_box]) == "fuzzed"
        } else {
          rep(FALSE, length(in_box))
        },
        qa_bitmask = qa_bitmask,
        fuzzed_buffer_m = as.numeric(fuzzed_buffer_m),
        meta = yr_meta[in_box, , drop = FALSE]
      )
    }
  }

  if (length(tasks) == 0L) {
    return(summarize_landsat_obs(data.frame(), prefix = prefix))
  }

  run_task <- function(task) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "3")
    terra::setGDALconfig("GDAL_HTTP_RETRY_DELAY", "2")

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

    qa_vals <- tryCatch(
      terra::extract(qa_r, pts_utm, ID = FALSE)[[1]],
      error = function(e) NULL
    )
    if (is.null(qa_vals)) {
      return(NULL)
    }
    clear_mask <- !is.na(qa_vals) &
      bitwAnd(as.integer(qa_vals), as.integer(task$qa_bitmask)) == 0L
    if (!any(clear_mask)) {
      return(NULL)
    }

    pts_clear <- pts_utm[clear_mask]
    fuzzed_clear <- task$is_fuzzed[clear_mask]
    use_buf <- isTRUE(task$fuzzed_buffer_m > 0) && any(fuzzed_clear)
    buf_polys <- if (use_buf) {
      terra::buffer(pts_clear[fuzzed_clear], width = task$fuzzed_buffer_m)
    } else {
      NULL
    }
    out_df <- task$meta[clear_mask, , drop = FALSE]

    for (nm in names(task$band_hrefs)) {
      href <- task$band_hrefs[[nm]]
      if (is.na(href)) {
        out_df[[nm]] <- NA_real_
      } else {
        dn <- tryCatch(
          {
            r <- terra::rast(paste0("/vsicurl/", href))
            vals <- as.numeric(terra::extract(r, pts_clear, ID = FALSE)[[1]])
            if (use_buf) {
              buf_dn <- terra::extract(
                r,
                buf_polys,
                fun = stats::median,
                na.rm = TRUE,
                ID = FALSE
              )[[1]]
              vals[fuzzed_clear] <- as.numeric(buf_dn)
            }
            vals
          },
          error = function(e) rep(NA_real_, nrow(out_df))
        )
        sr <- dn * 0.0000275 - 0.2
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

  summarize_landsat_obs(per_year, prefix = prefix)
}

#' Assemble plot-level training table by joining extracted covariate tibbles
#'
#' Left-joins one or more covariate tibbles keyed by
#' `(source, source_plot_id, obs_year)` onto `plots_sf`, computes seasonal
#' Landsat phenology deltas when multi-season columns are present, optionally
#' substitutes FIA's published plot topography (`plot_elev_m`,
#' `plot_slope_deg`, `plot_northness`, `plot_eastness`, and recomputed `hli`)
#' on fuzzed FIA rows to eliminate coordinate-fuzzing topographic error, and
#' asserts no unexpected row duplication.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` from
#'   [harmonize_plots()].
#' @param covariate_list List of covariate tibbles keyed by `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param use_fia_plot_topo Logical; if `TRUE`, prefer FIA's published plot
#'   topography over 3DEP extractions on `source == "fia"` rows (falling back
#'   to 3DEP where FIA fields are `NA`). Defaults to `TRUE`.
#'
#' @return An `sf` data frame with all plot attributes and joined covariates.
assemble_training_table <- function(
  plots_sf,
  covariate_list,
  use_fia_plot_topo = TRUE,
  riparian_gallery_contrast_max = 0.35
) {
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

  out <- compute_phenology_deltas(out)
  out <- compute_sentinel_deltas(out)

  if (isTRUE(use_fia_plot_topo) && "source" %in% names(out)) {
    is_fia <- out$source == "fia"
    if (any(is_fia, na.rm = TRUE)) {
      if ("plot_elev_m" %in% names(out) && "elev_m" %in% names(out)) {
        ok <- is_fia & !is.na(out$plot_elev_m)
        out$elev_m[ok] <- out$plot_elev_m[ok]
      }
      if ("plot_slope_deg" %in% names(out) && "slope_deg" %in% names(out)) {
        ok <- is_fia & !is.na(out$plot_slope_deg)
        out$slope_deg[ok] <- out$plot_slope_deg[ok]
      }
      if ("plot_northness" %in% names(out) && "northness" %in% names(out)) {
        ok <- is_fia & !is.na(out$plot_northness)
        out$northness[ok] <- out$plot_northness[ok]
      }
      if ("plot_eastness" %in% names(out) && "eastness" %in% names(out)) {
        ok <- is_fia & !is.na(out$plot_eastness)
        out$eastness[ok] <- out$plot_eastness[ok]
      }
      if (
        all(
          c("plot_slope_deg", "plot_northness", "plot_eastness", "hli") %in%
            names(out)
        )
      ) {
        ok <- is_fia &
          !is.na(out$plot_slope_deg) &
          !is.na(out$plot_northness) &
          !is.na(out$plot_eastness)
        if (any(ok)) {
          lats <- sf::st_coordinates(sf::st_transform(out[ok, ], 4326))[, 2]
          asp_deg <- (atan2(out$plot_eastness[ok], out$plot_northness[ok]) *
            180 /
            pi) %%
            360
          out$hli[ok] <- compute_heat_load_index(
            lat_deg = lats,
            slope_deg = out$plot_slope_deg[ok],
            aspect_deg = asp_deg
          )
        }
      }
    }
  }

  # Harmonized tree canopy height (m): eliminates BLM AIM shrub-height clash
  # (0 m on treeless AIM/FIA, NA on treed AIM where Hgt_Woody_Avg is shrub-biased,
  # measured 95th-pct tree canopy height on FIA & NEON).
  if ("canopy_height_m" %in% names(out) && "source" %in% names(out)) {
    cov_tree <- if ("cover_tree_pct" %in% names(out)) {
      as.numeric(out$cover_tree_pct)
    } else {
      rep(NA_real_, nrow(out))
    }
    tot_ba <- if ("total_tree_ba_m2_ha" %in% names(out)) {
      as.numeric(out$total_tree_ba_m2_ha)
    } else {
      rep(NA_real_, nrow(out))
    }
    has_naip_contrast <- "naip_crown_contrast" %in% names(out)
    rip_overhang <- if (
      has_naip_contrast &&
        !is.null(riparian_gallery_contrast_max) &&
        is.finite(as.numeric(riparian_gallery_contrast_max))
    ) {
      out$source == "blm_riparian" &
        !is.na(cov_tree) &
        cov_tree <= 0 &
        !is.na(out$naip_crown_contrast) &
        as.numeric(out$naip_crown_contrast) >
          as.numeric(riparian_gallery_contrast_max)
    } else {
      rep(FALSE, nrow(out))
    }
    out$tree_height_m <- dplyr::case_when(
      rip_overhang ~ NA_real_,
      out$source %in%
        c("blm_aim", "blm_riparian") &
        !is.na(cov_tree) &
        cov_tree <= 0 ~ 0.0,
      out$source %in% c("blm_aim", "blm_riparian") ~ NA_real_,
      out$source %in%
        c("fia", "neon") &
        is.na(out$canopy_height_m) &
        !is.na(tot_ba) &
        tot_ba <= 0 ~ 0.0,
      TRUE ~ as.numeric(out$canopy_height_m)
    )
  }

  compute_ecological_features(out)
}

#' Names of derived biogeographic, bioclimatic, Tasseled Cap, and SAR-optical features
#'
#' @return Character vector of feature column names computed by
#'   [compute_ecological_features()].
ecological_feature_names <- function() {
  c(
    "lat_deg",
    "lon_deg",
    "elev_lat_adj_m",
    "climate_aridity",
    "climate_hli_vpd",
    "climate_snow_proxy",
    "climate_gdd_proxy",
    "ls_tc_bright",
    "ls_tc_green",
    "ls_tc_wet",
    "ls_fall_tc_wet",
    "ls_d_tc_wet_sum_fall",
    "s1_vh_x_ndvi",
    "s1_rvi_x_cire",
    "s1_vh_x_tcw",
    "ls_d_ndvi_sum_fall_f500",
    "ls_d_tc_wet_sum_fall_f500",
    "s1_vh_x_tcw_f500",
    "gedi_canopy_ratio",
    "gedi_rh98_x_cover",
    "prism_ppt_anom",
    "prism_tmean_anom",
    "prism_vpdmax_anom",
    "naip_crown_x_ndvi",
    "ls_spring_snow_masked"
  )
}

#' Compute biogeographic, bioclimatic, Tasseled Cap, and SAR-optical interaction features
#'
#' Pure deterministic feature generator applied identically during Stage B
#' training ([assemble_training_table()]) and 30 m tiled prediction
#' ([predict_tree_species_tile()]). Derives WGS84 coordinates (`lat_deg`,
#' `lon_deg` from `sf` geometry or pre-attached columns), latitude-adjusted
#' treeline elevation (`elev_lat_adj_m = elev_m + 100 * (lat_deg - 39)`),
#' climate moisture/thermal interactions, Baig et al. (2014) Landsat OLI
#' Tasseled Cap Brightness/Greenness/Wetness, and Sentinel-1 × optical
#' structural interactions whenever contributing inputs exist.
#'
#' @param x An `sf` object or plain data frame containing base covariate columns
#'   (and `lat_deg`/`lon_deg` if not `sf`).
#'
#' @return `x` with computable derived columns from [ecological_feature_names()]
#'   appended.
compute_ecological_features <- function(x) {
  if (inherits(x, "sf") && nrow(x) > 0L) {
    ll <- sf::st_coordinates(sf::st_transform(x, 4326))
    x$lon_deg <- as.numeric(ll[, 1])
    x$lat_deg <- as.numeric(ll[, 2])
  }
  nm <- names(x)

  if (all(c("elev_m", "lat_deg") %in% nm)) {
    x$elev_lat_adj_m <- as.numeric(x$elev_m) +
      100 * (as.numeric(x$lat_deg) - 39.0)
  }
  if (all(c("prism_ppt", "prism_vpdmax_summer") %in% nm)) {
    x$climate_aridity <- as.numeric(x$prism_ppt) /
      pmax(as.numeric(x$prism_vpdmax_summer), 1.0)
  }
  if (all(c("hli", "prism_vpdmax_summer") %in% nm)) {
    x$climate_hli_vpd <- as.numeric(x$hli) * as.numeric(x$prism_vpdmax_summer)
  }
  if (all(c("prism_ppt_winter", "prism_tmin_jan") %in% nm)) {
    x$climate_snow_proxy <- as.numeric(x$prism_ppt_winter) *
      pmax(-as.numeric(x$prism_tmin_jan), 0)
  }
  if (all(c("prism_tmean", "prism_ppt_winter_frac") %in% nm)) {
    x$climate_gdd_proxy <- pmax(as.numeric(x$prism_tmean), 0) *
      (1 - as.numeric(x$prism_ppt_winter_frac))
  }

  ls_sum <- c("ls_blue", "ls_green", "ls_red", "ls_nir", "ls_swir1", "ls_swir2")
  if (all(ls_sum %in% nm)) {
    b <- as.numeric(x$ls_blue)
    g <- as.numeric(x$ls_green)
    r <- as.numeric(x$ls_red)
    n <- as.numeric(x$ls_nir)
    s1 <- as.numeric(x$ls_swir1)
    s2 <- as.numeric(x$ls_swir2)
    x$ls_tc_bright <- 0.3029 *
      b +
      0.2786 * g +
      0.4733 * r +
      0.5599 * n +
      0.5080 * s1 +
      0.1872 * s2
    x$ls_tc_green <- -0.2941 *
      b -
      0.2430 * g -
      0.5424 * r +
      0.7276 * n +
      0.0713 * s1 -
      0.1608 * s2
    x$ls_tc_wet <- 0.1511 *
      b +
      0.1973 * g +
      0.3283 * r +
      0.3407 * n -
      0.7117 * s1 -
      0.4559 * s2
  }

  ls_fall <- c(
    "ls_fall_blue",
    "ls_fall_green",
    "ls_fall_red",
    "ls_fall_nir",
    "ls_fall_swir1",
    "ls_fall_swir2"
  )
  if (all(ls_fall %in% nm)) {
    x$ls_fall_tc_wet <- 0.1511 *
      as.numeric(x$ls_fall_blue) +
      0.1973 * as.numeric(x$ls_fall_green) +
      0.3283 * as.numeric(x$ls_fall_red) +
      0.3407 * as.numeric(x$ls_fall_nir) -
      0.7117 * as.numeric(x$ls_fall_swir1) -
      0.4559 * as.numeric(x$ls_fall_swir2)
  }

  nm <- names(x)
  if (all(c("ls_tc_wet", "ls_fall_tc_wet") %in% nm)) {
    x$ls_d_tc_wet_sum_fall <- as.numeric(x$ls_tc_wet) -
      as.numeric(x$ls_fall_tc_wet)
  }
  if (all(c("s1_vh_db", "ls_ndvi") %in% nm)) {
    x$s1_vh_x_ndvi <- as.numeric(x$s1_vh_db) * as.numeric(x$ls_ndvi)
  }
  if (all(c("s1_rvi", "s2_cire") %in% nm)) {
    x$s1_rvi_x_cire <- as.numeric(x$s1_rvi) * as.numeric(x$s2_cire)
  }
  if (all(c("s1_vh_db", "ls_tc_wet") %in% nm)) {
    x$s1_vh_x_tcw <- as.numeric(x$s1_vh_db) * as.numeric(x$ls_tc_wet)
  }
  if (all(c("ls_ndvi_f500", "ls_fall_ndvi_f500") %in% nm)) {
    x$ls_d_ndvi_sum_fall_f500 <- as.numeric(x$ls_ndvi_f500) -
      as.numeric(x$ls_fall_ndvi_f500)
  }
  if (all(c("ls_tc_wet_f500", "ls_fall_tc_wet_f500") %in% nm)) {
    x$ls_d_tc_wet_sum_fall_f500 <- as.numeric(x$ls_tc_wet_f500) -
      as.numeric(x$ls_fall_tc_wet_f500)
  }
  if (all(c("s1_vh_db_f500", "ls_tc_wet_f500") %in% nm)) {
    x$s1_vh_x_tcw_f500 <- as.numeric(x$s1_vh_db_f500) *
      as.numeric(x$ls_tc_wet_f500)
  }
  # Causal post-disturbance mask on static NASA GEDI (mission archive ~2019-2023):
  # Mask gedi_* to NA on recent severe disturbances (<= 4 yr MTBS burn or recent
  # NBR drop > 0.25 within <= 4 yr) so native-NA GBDTs route via current-year
  # optical, SAR, NAIP, and 10-yr trajectory bands rather than pre-fire LiDAR.
  gedi_cols_present <- intersect(gedi_feature_names(), nm)
  if (length(gedi_cols_present) > 0L) {
    is_recent_fire <- if ("mtbs_years_since_fire" %in% nm) {
      ysf_raw <- as.numeric(x$mtbs_years_since_fire)
      !is.na(ysf_raw) & ysf_raw >= 0 & ysf_raw <= 4
    } else {
      rep(FALSE, nrow(x))
    }
    is_recent_drop <- if (
      all(c("ls_traj_nbr_drop10", "ls_traj_yrs_since_min_nbr") %in% nm)
    ) {
      drp <- as.numeric(x$ls_traj_nbr_drop10)
      ysm <- as.numeric(x$ls_traj_yrs_since_min_nbr)
      !is.na(drp) & drp > 0.25 & !is.na(ysm) & ysm <= 4
    } else {
      rep(FALSE, nrow(x))
    }
    gedi_dist_mask <- is_recent_fire | is_recent_drop
    if (any(gedi_dist_mask)) {
      for (gc in gedi_cols_present) {
        x[[gc]][gedi_dist_mask] <- NA_real_
      }
    }
  }
  if (all(c("gedi_rh50_mean", "gedi_rh98_mean") %in% nm)) {
    x$gedi_canopy_ratio <- as.numeric(x$gedi_rh50_mean) /
      pmax(as.numeric(x$gedi_rh98_mean), 1.0)
  }
  if (all(c("gedi_rh98_mean", "gedi_cover_mean") %in% nm)) {
    x$gedi_rh98_x_cover <- as.numeric(x$gedi_rh98_mean) *
      as.numeric(x$gedi_cover_mean)
  }
  if (all(c("prism_ppt", "prism800_ppt") %in% nm)) {
    x$prism_ppt_anom <- as.numeric(x$prism_ppt) - as.numeric(x$prism800_ppt)
  }
  if (all(c("prism_tmean", "prism800_tmean") %in% nm)) {
    x$prism_tmean_anom <- as.numeric(x$prism_tmean) -
      as.numeric(x$prism800_tmean)
  }
  if (all(c("prism_vpdmax", "prism800_vpdmax") %in% nm)) {
    x$prism_vpdmax_anom <- as.numeric(x$prism_vpdmax) -
      as.numeric(x$prism800_vpdmax)
  }
  if (all(c("naip_crown_contrast", "naip_ndvi_mean") %in% nm)) {
    x$naip_crown_x_ndvi <- as.numeric(x$naip_crown_contrast) *
      as.numeric(x$naip_ndvi_mean)
  }
  if ("mtbs_years_since_fire" %in% nm) {
    ysf <- as.numeric(x$mtbs_years_since_fire)
    ysf[is.na(ysf)] <- 100.0
    x$mtbs_years_since_fire <- ysf
  }
  if ("ls_spring_ndvi" %in% nm) {
    x$ls_spring_snow_masked <- as.numeric(is.na(x$ls_spring_ndvi))
  }

  x
}
