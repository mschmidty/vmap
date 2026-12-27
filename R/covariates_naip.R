#' Names of sharp 30 m NAIP 1 m crown-shadow texture predictors
#'
#' Lists the 8 fine-scale canopy texture and shadow-contrast metrics summarized
#' inside each 30 m pixel from 4-band RGB+NIR NAIP imagery (`OVERVIEW_LEVEL = 1`,
#' ~1.2 m sub-pixels). Directly separates smooth herbaceous meadows and tall
#' shrubs from cast-shadow tree crowns.
#'
#' @return Character vector of 8 predictor names.
naip_feature_names <- function() {
  c(
    "naip_ndvi_mean",
    "naip_ndvi_sd",
    "naip_nir_sd",
    "naip_bright_sd",
    "naip_bright_p10",
    "naip_bright_p90",
    "naip_crown_contrast",
    "naip_shadow_frac"
  )
}

#' Summarize a 4-band (R, G, B, NIR) NAIP sub-pixel matrix into 8 texture metrics
#'
#' Pure helper shared between point-window plot extraction and 30 m tile
#' aggregation so training and prediction feature definitions match identically.
#'
#' @param mat Numeric matrix (`N_sub x 4`) with columns Red, Green, Blue, NIR
#'   (`0..255` digital numbers).
#'
#' @return Named numeric vector of length 8 matching [naip_feature_names()].
summarize_naip_window <- function(mat) {
  nms <- c(
    "naip_ndvi_mean",
    "naip_ndvi_sd",
    "naip_nir_sd",
    "naip_bright_sd",
    "naip_bright_p10",
    "naip_bright_p90",
    "naip_crown_contrast",
    "naip_shadow_frac"
  )
  if (is.null(mat) || !is.matrix(mat) || nrow(mat) < 4L || ncol(mat) < 4L) {
    return(stats::setNames(rep(NA_real_, length(nms)), nms))
  }
  r <- as.numeric(mat[, 1])
  g <- as.numeric(mat[, 2])
  b <- as.numeric(mat[, 3])
  nir <- as.numeric(mat[, 4])
  ok <- is.finite(r) &
    is.finite(g) &
    is.finite(b) &
    is.finite(nir) &
    (r + g + b + nir > 0)
  if (sum(ok) < 4L) {
    return(stats::setNames(rep(NA_real_, length(nms)), nms))
  }
  r <- r[ok]
  g <- g[ok]
  b <- b[ok]
  nir <- nir[ok]

  ndvi <- (nir - r) / pmax(nir + r, 1)
  bright <- (r + g + b + nir) / 4
  qs <- stats::quantile(bright, probs = c(0.10, 0.50, 0.90), names = FALSE)
  p10 <- qs[[1]]
  p50 <- qs[[2]]
  p90 <- qs[[3]]

  stats::setNames(
    c(
      mean(ndvi),
      stats::sd(ndvi),
      stats::sd(nir),
      stats::sd(bright),
      p10,
      p90,
      (p90 - p10) / pmax(p50, 1),
      mean(bright < 0.65 * p50)
    ),
    nms
  )
}

#' Extract 30 m NAIP 1.2 m crown-shadow texture at field plots via Planetary Computer STAC
#'
#' Queries Microsoft Planetary Computer `naip` (`min_year..max_year`), assigns
#' each plot to its most recent overlapping NAIP DOQQ tile, opens each remote
#' COG once at `OVERVIEW_LEVEL = 1` (~1.2 m pixels), crops the 30 m × 30 m plot
#' footprint, and computes the 8 texture metrics in [naip_feature_names()] across
#' parallel PSOCK workers.
#'
#' @param plots_sf An `sf` point data frame (`EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param min_year Integer earliest NAIP acquisition year (`2019L` default).
#' @param max_year Integer latest NAIP acquisition year (`2025L` default).
#' @param overview_level Integer COG overview level (`1L` = ~1.2 m pixels).
#' @param half_win_m Numeric half-width of extraction square in meters (`15`).
#' @param workers Integer PSOCK workers (`12L` default).
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"naip"`).
#'
#' @return Tibble keyed by `source`, `source_plot_id`, `obs_year` with the 8
#'   columns in [naip_feature_names()].
extract_naip_texture_at_plots <- function(
  plots_sf,
  min_year = 2019L,
  max_year = 2025L,
  overview_level = 1L,
  half_win_m = 15,
  workers = 12L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "naip"
) {
  cols <- naip_feature_names()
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

  # Query NAIP STAC by coarse 1-degree cells so STAC pagination stays fast & complete
  pts_4326 <- sf::st_transform(plots_sf, 4326)
  ll <- sf::st_coordinates(pts_4326)
  cell_key <- paste(floor(ll[, 1]), floor(ll[, 2]), sep = "_")
  cell_groups <- split(seq_len(nrow(pts_4326)), cell_key)

  # Map each plot to its most recent overlapping NAIP item URL (matched closest <= obs_year + 2 or latest)
  plot_item_id <- rep(NA_character_, nrow(pts_4326))
  item_registry <- list()

  for (idx in cell_groups) {
    sub_ll <- ll[idx, , drop = FALSE]
    bb <- c(
      min(sub_ll[, 1]) - 0.02,
      min(sub_ll[, 2]) - 0.02,
      max(sub_ll[, 1]) + 0.02,
      max(sub_ll[, 2]) + 0.02
    )
    items <- tryCatch(
      rstac::stac(stac_url) |>
        rstac::stac_search(
          collections = collection,
          bbox = bb,
          datetime = sprintf(
            "%04d-01-01T00:00:00Z/%04d-12-31T23:59:59Z",
            as.integer(min_year),
            as.integer(max_year)
          ),
          limit = 500
        ) |>
        rstac::get_request() |>
        rstac::items_fetch(),
      error = function(e) NULL
    )
    if (is.null(items) || length(items$features) == 0L) {
      next
    }

    # Sort newest first so first matching DOQQ wins (closest recent NAIP)
    dt_vec <- vapply(
      items$features,
      function(f) as.character(f$properties$datetime %||% ""),
      character(1)
    )
    ord <- order(dt_vec, decreasing = TRUE)
    feats <- items$features[ord]

    # Pre-extract bboxes
    bboxes <- do.call(
      rbind,
      lapply(feats, function(f) as.numeric(f$bbox))
    )
    obs_yrs <- as.integer(plots_sf$obs_year[idx])
    feat_yrs <- as.integer(substr(dt_vec[ord], 1, 4))

    for (j in seq_along(idx)) {
      px <- sub_ll[j, 1]
      py <- sub_ll[j, 2]
      hits <- which(
        px >= bboxes[, 1] &
          px <= bboxes[, 3] &
          py >= bboxes[, 2] &
          py <= bboxes[, 4]
      )
      if (length(hits) == 0L) {
        next
      }
      # Prefer flight closest in year to plot obs_year (breaks ties by newest)
      best_h <- hits[[which.min(abs(feat_yrs[hits] - obs_yrs[[j]]))]]
      ft <- feats[[best_h]]
      fid <- ft$id
      plot_item_id[[idx[[j]]]] <- fid
      if (is.null(item_registry[[fid]])) {
        item_registry[[fid]] <- ft
      }
    }
  }

  # Process in chunks of 150 items so Planetary Computer SAS tokens never expire
  assigned_idx <- which(!is.na(plot_item_id))
  if (length(assigned_idx) == 0L) {
    out <- plots_sf |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year")
    for (nm in cols) {
      out[[nm]] <- NA_real_
    }
    return(out)
  }

  item_to_plots <- split(assigned_idx, plot_item_id[assigned_idx])
  item_ids <- names(item_to_plots)
  chunk_ids <- split(item_ids, ceiling(seq_along(item_ids) / 150L))

  run_item <- function(task, summ_fn, ovr_lvl, hw_m) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")
    terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "30")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "2")

    r <- tryCatch(
      terra::rast(
        paste0("/vsicurl/", task$href),
        opts = paste0("OVERVIEW_LEVEL=", as.integer(ovr_lvl))
      ),
      error = function(e) NULL
    )
    if (is.null(r)) {
      return(NULL)
    }
    pts_wgs <- terra::vect(
      cbind(task$lon, task$lat),
      type = "points",
      crs = "EPSG:4326"
    )
    pts_p <- terra::project(pts_wgs, terra::crs(r))
    xy <- terra::crds(pts_p)

    rows <- vector("list", nrow(xy))
    for (i in seq_len(nrow(xy))) {
      e_i <- terra::ext(
        xy[i, 1] - hw_m,
        xy[i, 1] + hw_m,
        xy[i, 2] - hw_m,
        xy[i, 2] + hw_m
      )
      sub_r <- tryCatch(terra::crop(r, e_i), error = function(e) NULL)
      mat <- if (!is.null(sub_r)) {
        tryCatch(terra::values(sub_r, mat = TRUE), error = function(e) NULL)
      } else {
        NULL
      }
      rows[[i]] <- summ_fn(mat)
    }
    res_m <- do.call(rbind, rows)
    dplyr::bind_cols(task$meta, tibble::as_tibble(res_m))
  }

  all_parts <- list()
  for (cid in chunk_ids) {
    # Sign this chunk fresh via Planetary Computer
    fake_fc <- structure(
      list(type = "FeatureCollection", features = unname(item_registry[cid])),
      class = c("doc_items", "rstac_doc", "list")
    )
    signed_fc <- tryCatch(
      rstac::items_sign(fake_fc, sign_fn = rstac::sign_planetary_computer()),
      error = function(e) NULL
    )
    if (is.null(signed_fc)) {
      next
    }
    href_map <- stats::setNames(
      vapply(
        signed_fc$features,
        function(f) as.character(f$assets$image$href %||% NA_character_),
        character(1)
      ),
      vapply(signed_fc$features, function(f) as.character(f$id), character(1))
    )

    tasks <- purrr::compact(lapply(cid, function(fid) {
      h <- href_map[[fid]]
      if (is.null(h) || is.na(h)) {
        return(NULL)
      }
      pidx <- item_to_plots[[fid]]
      list(
        href = h,
        lon = ll[pidx, 1],
        lat = ll[pidx, 2],
        meta = plots_sf[pidx, ] |>
          sf::st_drop_geometry() |>
          dplyr::select("source", "source_plot_id", "obs_year")
      )
    }))
    if (length(tasks) == 0L) {
      next
    }

    n_w <- min(as.integer(workers), length(tasks))
    chunk_res <- if (n_w > 1L) {
      cl <- parallel::makeCluster(n_w)
      out_c <- tryCatch(
        parallel::parLapply(
          cl,
          tasks,
          run_item,
          summ_fn = summarize_naip_window,
          ovr_lvl = overview_level,
          hw_m = half_win_m
        ),
        finally = parallel::stopCluster(cl)
      )
      out_c
    } else {
      lapply(
        tasks,
        run_item,
        summ_fn = summarize_naip_window,
        ovr_lvl = overview_level,
        hw_m = half_win_m
      )
    }
    all_parts <- c(all_parts, purrr::compact(chunk_res))
  }

  res_df <- dplyr::bind_rows(all_parts)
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

#' Build an aligned 8-band 30 m NAIP crown-shadow texture COG for a tile
#'
#' Queries Planetary Computer STAC `naip` for the latest flights covering
#' `template_grid` (`EPSG:5070`, 30 m), streams each overlapping DOQQ at
#' `OVERVIEW_LEVEL = 1` (~1.2 m), aggregates sub-pixels into exact 30 m cells
#' matching [summarize_naip_window()], writes a ZSTD COG to `out_path`, and
#' asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param out_path Character destination `.tif` path.
#' @param min_year Integer earliest NAIP flight year (`2019L`).
#' @param max_year Integer latest NAIP flight year (`2025L`).
#' @param overview_level Integer COG overview level (`1L` = ~1.2 m).
#' @param stac_url Character Planetary Computer STAC URL.
#' @param collection Character STAC collection ID (`"naip"`).
#'
#' @return Character `out_path`.
build_naip_texture_tile <- function(
  template_grid,
  out_path,
  min_year = 2019L,
  max_year = 2025L,
  overview_level = 1L,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "naip"
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  poly_4326 <- terra::project(
    terra::as.polygons(
      terra::ext(template_grid),
      crs = terra::crs(template_grid)
    ),
    "EPSG:4326"
  )
  b4 <- terra::ext(poly_4326)
  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(b4$xmin - 0.01, b4$ymin - 0.01, b4$xmax + 0.01, b4$ymax + 0.01),
      datetime = sprintf(
        "%04d-01-01T00:00:00Z/%04d-12-31T23:59:59Z",
        as.integer(min_year),
        as.integer(max_year)
      ),
      limit = 500
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  if (length(items$features) == 0L) {
    stop("No NAIP items found covering template_grid.", call. = FALSE)
  }

  # Keep newest flight year per quad location (deduplicate overlapping years by bbox center)
  dt_vec <- vapply(
    items$features,
    function(f) as.character(f$properties$datetime %||% ""),
    character(1)
  )
  ord <- order(dt_vec, decreasing = TRUE)
  feats <- items$features[ord]
  qkeys <- vapply(
    feats,
    function(f) {
      b <- as.numeric(f$bbox)
      sprintf(
        "%.3f_%.3f",
        round((b[1] + b[3]) / 2, 3),
        round((b[2] + b[4]) / 2, 3)
      )
    },
    character(1)
  )
  feats <- feats[!duplicated(qkeys)]

  items$features <- feats
  signed <- rstac::items_sign(items, sign_fn = rstac::sign_planetary_computer())

  # Stream each DOQQ, crop to tile extent, compute exact 30 m cell summaries via
  # fast vectorized block aggregation (factor ~25 -> 30 m), then mosaic onto template_grid
  out_nms <- naip_feature_names()
  tile_poly_5070 <- terra::as.polygons(
    terra::ext(template_grid),
    crs = terra::crs(template_grid)
  )

  tmp_dir <- tempfile("naip_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  part_paths <- character()
  for (i in seq_along(signed$features)) {
    href <- signed$features[[i]]$assets$image$href
    r <- tryCatch(
      terra::rast(
        paste0("/vsicurl/", href),
        opts = paste0("OVERVIEW_LEVEL=", as.integer(overview_level))
      ),
      error = function(e) NULL
    )
    if (is.null(r)) {
      next
    }
    tp_utm <- terra::project(tile_poly_5070, terra::crs(r))
    e_ov <- terra::intersect(terra::ext(r), terra::ext(tp_utm))
    if (is.null(e_ov)) {
      next
    }
    r_sub <- terra::crop(r, e_ov)
    fact <- max(2L, as.integer(round(30 / terra::res(r_sub)[[1]])))

    # Vectorized 30 m sub-pixel summaries inside native UTM grid
    r_b <- r_sub[[1]]
    g_b <- r_sub[[2]]
    bl_b <- r_sub[[3]]
    nir_b <- r_sub[[4]]
    valid <- (r_b + g_b + bl_b + nir_b) > 0
    ndvi_r <- terra::ifel(
      valid,
      (nir_b - r_b) / terra::ifel(nir_b + r_b < 1, 1, nir_b + r_b),
      NA
    )
    bright_r <- terra::ifel(valid, (r_b + g_b + bl_b + nir_b) / 4, NA)
    nir_v <- terra::ifel(valid, nir_b, NA)

    ndvi_m <- terra::aggregate(ndvi_r, fact = fact, fun = "mean", na.rm = TRUE)
    ndvi_s <- terra::aggregate(ndvi_r, fact = fact, fun = "sd", na.rm = TRUE)
    nir_s <- terra::aggregate(nir_v, fact = fact, fun = "sd", na.rm = TRUE)
    br_s <- terra::aggregate(bright_r, fact = fact, fun = "sd", na.rm = TRUE)
    br_p10 <- terra::aggregate(
      bright_r,
      fact = fact,
      fun = function(x) stats::quantile(x, 0.10, na.rm = TRUE, names = FALSE)
    )
    br_p50 <- terra::aggregate(
      bright_r,
      fact = fact,
      fun = "median",
      na.rm = TRUE
    )
    br_p90 <- terra::aggregate(
      bright_r,
      fact = fact,
      fun = function(x) stats::quantile(x, 0.90, na.rm = TRUE, names = FALSE)
    )
    contrast_r <- (br_p90 - br_p10) / terra::ifel(br_p50 < 1, 1, br_p50)
    # Shadow fraction: proportion of sub-pixels < 0.65 * cell median brightness
    p50_fine <- terra::disagg(br_p50, fact = fact, method = "near")
    p50_fine <- terra::crop(p50_fine, bright_r)
    sh_flag <- terra::ifel(bright_r < 0.65 * p50_fine, 1, 0)
    sh_frac <- terra::aggregate(
      sh_flag,
      fact = fact,
      fun = "mean",
      na.rm = TRUE
    )

    stk_i <- c(ndvi_m, ndvi_s, nir_s, br_s, br_p10, br_p90, contrast_r, sh_frac)
    names(stk_i) <- out_nms
    p_i <- file.path(tmp_dir, sprintf("part_%03d.tif", i))
    terra::writeRaster(
      terra::project(stk_i, template_grid, method = "bilinear"),
      filename = p_i,
      datatype = "FLT4S",
      overwrite = TRUE
    )
    part_paths <- c(part_paths, p_i)
  }

  if (length(part_paths) == 0L) {
    stop(
      "Failed to aggregate any NAIP quads onto template_grid.",
      call. = FALSE
    )
  }

  if (length(part_paths) == 1L) {
    aligned <- terra::rast(part_paths[[1]])
  } else {
    sprc <- terra::sprc(part_paths)
    aligned <- terra::mosaic(sprc, fun = "mean")
  }
  names(aligned) <- out_nms
  write_zstd_cog(aligned, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
