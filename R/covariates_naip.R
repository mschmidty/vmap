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
      # Causal NAIP flight selection: prefer flights <= obs_year (closest prior/same-year)
      # to avoid matching post-disturbance NAIP to pre-disturbance field observations;
      # fall back to closest available flight when no earlier flight exists.
      prior_hits <- hits[feat_yrs[hits] <= obs_yrs[[j]]]
      best_h <- if (length(prior_hits) > 0L) {
        prior_hits[[which.max(feat_yrs[prior_hits])]]
      } else {
        hits[[which.min(abs(feat_yrs[hits] - obs_yrs[[j]]))]]
      }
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
#' @param workers Integer PSOCK workers for parallel DOQQ processing (`10L`).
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
  workers = 10L,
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

  out_nms <- naip_feature_names()
  tpl_ext <- as.vector(terra::ext(template_grid))
  tpl_res <- terra::res(template_grid)
  tpl_crs <- as.character(terra::crs(template_grid))

  tmp_dir <- tempfile("naip_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  # Worker: stream one NAIP DOQQ at OVERVIEW_LEVEL, compute fast vectorized
  # 30 m sub-pixel block texture stats, and project only onto its overlapping
  # cropped footprint of template_grid.
  process_one_quad <- function(
    task,
    ovr_lvl,
    out_nms,
    tpl_ext,
    tpl_res,
    tpl_crs
  ) {
    terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
    terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
    terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")
    terra::setGDALconfig("GDAL_HTTP_TIMEOUT", "45")
    terra::setGDALconfig("GDAL_HTTP_MAX_RETRY", "3")

    r <- tryCatch(
      terra::rast(
        paste0("/vsicurl/", task$href),
        opts = paste0("OVERVIEW_LEVEL=", as.integer(ovr_lvl))
      ),
      error = function(e) NULL
    )
    if (is.null(r) || terra::nlyr(r) < 4L) {
      return(NULL)
    }
    tpl_full <- terra::rast(
      xmin = tpl_ext[["xmin"]],
      xmax = tpl_ext[["xmax"]],
      ymin = tpl_ext[["ymin"]],
      ymax = tpl_ext[["ymax"]],
      resolution = tpl_res,
      crs = tpl_crs
    )
    tp_utm <- terra::project(
      terra::as.polygons(terra::ext(tpl_full), crs = tpl_crs),
      terra::crs(r)
    )
    e_ov <- terra::intersect(terra::ext(r), terra::ext(tp_utm))
    if (is.null(e_ov)) {
      return(NULL)
    }
    # Pad overlap slightly so edge 30 m cells stay complete before projection
    pad_m <- 60
    e_pad <- terra::intersect(
      terra::ext(r),
      terra::ext(
        e_ov$xmin - pad_m,
        e_ov$xmax + pad_m,
        e_ov$ymin - pad_m,
        e_ov$ymax + pad_m
      )
    )
    r_sub <- tryCatch(terra::crop(r, e_pad), error = function(e) NULL)
    if (is.null(r_sub)) {
      return(NULL)
    }

    dx <- terra::res(r_sub)[[1]]
    dy <- terra::res(r_sub)[[2]]
    fact <- max(2L, as.integer(round(30 / dx)))
    nr_f <- terra::nrow(r_sub)
    nc_f <- terra::ncol(r_sub)
    nr_out <- as.integer(floor(nr_f / fact))
    nc_out <- as.integer(floor(nc_f / fact))
    if (nr_out < 1L || nc_out < 1L) {
      return(NULL)
    }
    nc_use <- nc_out * fact

    n_cells <- nr_out * nc_out
    out_mat <- matrix(NA_real_, nrow = n_cells, ncol = 8L)

    col_sd_fast <- function(mat, n_ok, mu) {
      s2 <- colSums(mat * mat, na.rm = TRUE)
      v <- (s2 - n_ok * mu * mu) / pmax(n_ok - 1, 1)
      ifelse(n_ok >= 4L, sqrt(pmax(v, 0)), NA_real_)
    }

    strip_out <- 32L
    for (r0 in seq(1L, nr_out, by = strip_out)) {
      s_out <- min(strip_out, nr_out - r0 + 1L)
      n_fine_r <- s_out * fact
      vals <- tryCatch(
        terra::values(
          r_sub,
          row = (r0 - 1L) * fact + 1L,
          nrows = n_fine_r,
          mat = TRUE
        ),
        error = function(e) NULL
      )
      if (is.null(vals)) {
        next
      }
      if (nc_use < nc_f) {
        keep_c <- rep(
          c(rep(TRUE, nc_use), rep(FALSE, nc_f - nc_use)),
          times = n_fine_r
        )
        vals <- vals[keep_c, , drop = FALSE]
      }
      rv <- as.numeric(vals[, 1])
      gv <- as.numeric(vals[, 2])
      bv <- as.numeric(vals[, 3])
      nv <- as.numeric(vals[, 4])
      ok <- is.finite(rv) &
        is.finite(gv) &
        is.finite(bv) &
        is.finite(nv) &
        (rv + gv + bv + nv > 0)

      ndvi <- ifelse(ok, (nv - rv) / pmax(nv + rv, 1), NA_real_)
      bright <- ifelse(ok, (rv + gv + bv + nv) / 4, NA_real_)
      nir_v <- ifelse(ok, nv, NA_real_)

      to_blk <- function(v) {
        dim(v) <- c(fact, nc_out, fact, s_out)
        matrix(
          aperm(v, c(1L, 3L, 2L, 4L)),
          nrow = fact * fact,
          ncol = nc_out * s_out
        )
      }
      m_ndvi <- to_blk(ndvi)
      m_nir <- to_blk(nir_v)
      m_br <- to_blk(bright)

      n_ok <- colSums(!is.na(m_br))
      good <- which(n_ok >= 4L)
      if (length(good) == 0L) {
        next
      }

      mu_ndvi <- ifelse(n_ok >= 4L, colMeans(m_ndvi, na.rm = TRUE), NA_real_)
      sd_ndvi <- col_sd_fast(m_ndvi, n_ok, mu_ndvi)
      mu_nir <- ifelse(n_ok >= 4L, colMeans(m_nir, na.rm = TRUE), NA_real_)
      sd_nir <- col_sd_fast(m_nir, n_ok, mu_nir)
      mu_br <- ifelse(n_ok >= 4L, colMeans(m_br, na.rm = TRUE), NA_real_)
      sd_br <- col_sd_fast(m_br, n_ok, mu_br)

      n_blk <- nc_out * s_out
      p10_v <- rep(NA_real_, n_blk)
      p90_v <- rep(NA_real_, n_blk)
      con_v <- rep(NA_real_, n_blk)
      sh_v <- rep(NA_real_, n_blk)

      for (j in good) {
        x <- m_br[, j]
        x <- x[!is.na(x)]
        nx <- length(x)
        i10 <- max(1L, min(nx, as.integer(round(1 + 0.10 * (nx - 1)))))
        i50 <- max(1L, min(nx, as.integer(round(1 + 0.50 * (nx - 1)))))
        i90 <- max(1L, min(nx, as.integer(round(1 + 0.90 * (nx - 1)))))
        xs <- sort.int(x, partial = unique(c(i10, i50, i90)))
        q10 <- xs[[i10]]
        q50 <- xs[[i50]]
        q90 <- xs[[i90]]
        p10_v[[j]] <- q10
        p90_v[[j]] <- q90
        con_v[[j]] <- (q90 - q10) / max(q50, 1)
        sh_v[[j]] <- mean(x < 0.65 * q50)
      }

      idx_out <- ((r0 - 1L) * nc_out + 1L):((r0 + s_out - 1L) * nc_out)
      out_mat[idx_out, 1L] <- mu_ndvi
      out_mat[idx_out, 2L] <- sd_ndvi
      out_mat[idx_out, 3L] <- sd_nir
      out_mat[idx_out, 4L] <- sd_br
      out_mat[idx_out, 5L] <- p10_v
      out_mat[idx_out, 6L] <- p90_v
      out_mat[idx_out, 7L] <- con_v
      out_mat[idx_out, 8L] <- sh_v
    }

    e_sub <- terra::ext(r_sub)
    r_utm30 <- terra::rast(
      nrows = nr_out,
      ncols = nc_out,
      nlyrs = 8L,
      xmin = e_sub$xmin,
      xmax = e_sub$xmin + nc_out * fact * dx,
      ymin = e_sub$ymax - nr_out * fact * dy,
      ymax = e_sub$ymax,
      crs = terra::crs(r_sub)
    )
    terra::values(r_utm30) <- out_mat
    names(r_utm30) <- out_nms

    # Project ONLY onto the overlapping footprint of template_grid (snapped exactly!)
    poly_5070 <- terra::project(
      terra::as.polygons(terra::ext(r_utm30), crs = terra::crs(r_utm30)),
      tpl_crs
    )
    e_5070 <- terra::intersect(terra::ext(tpl_full), terra::ext(poly_5070))
    if (is.null(e_5070)) {
      return(NULL)
    }
    tpl_crop <- terra::crop(tpl_full, e_5070, snap = "out")
    r_proj <- terra::project(r_utm30, tpl_crop, method = "bilinear")
    names(r_proj) <- out_nms
    terra::writeRaster(
      r_proj,
      filename = task$out_file,
      datatype = "FLT4S",
      overwrite = TRUE
    )
    task$out_file
  }

  # Sign & process in chunks of 40 DOQQs so Planetary Computer SAS tokens stay fresh
  feat_chunks <- split(
    seq_along(feats),
    ceiling(seq_along(feats) / 40L)
  )
  part_paths <- character()
  for (ch in feat_chunks) {
    sub_fc <- structure(
      list(type = "FeatureCollection", features = feats[ch]),
      class = c("doc_items", "rstac_doc", "list")
    )
    signed <- rstac::items_sign(
      sub_fc,
      sign_fn = rstac::sign_planetary_computer()
    )
    tasks <- lapply(seq_along(ch), function(k) {
      idx_global <- ch[[k]]
      list(
        href = signed$features[[k]]$assets$image$href,
        out_file = file.path(tmp_dir, sprintf("part_%04d.tif", idx_global))
      )
    })

    n_w <- min(as.integer(workers), length(tasks))
    res_ch <- if (n_w > 1L) {
      cl <- parallel::makeCluster(n_w)
      out_ch <- tryCatch(
        parallel::parLapply(
          cl,
          tasks,
          process_one_quad,
          ovr_lvl = overview_level,
          out_nms = out_nms,
          tpl_ext = tpl_ext,
          tpl_res = tpl_res,
          tpl_crs = tpl_crs
        ),
        finally = parallel::stopCluster(cl)
      )
      out_ch
    } else {
      lapply(
        tasks,
        process_one_quad,
        ovr_lvl = overview_level,
        out_nms = out_nms,
        tpl_ext = tpl_ext,
        tpl_res = tpl_res,
        tpl_crs = tpl_crs
      )
    }
    part_paths <- c(part_paths, unlist(purrr::compact(res_ch)))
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
  aligned <- terra::crop(
    terra::extend(aligned, template_grid),
    template_grid
  )
  names(aligned) <- out_nms
  write_zstd_cog(aligned, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
