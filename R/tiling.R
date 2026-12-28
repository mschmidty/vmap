#' Build an aligned `EPSG:5070` 30 m tile grid covering an AOI polygon
#'
#' Snaps the AOI bounding box outward to exact multiples of `res` on the
#' canonical USGS Landsat ARD / NLCD grid (`origin = c(15, 15)`), partitions it
#' into `tile_size_m x tile_size_m` cells (`tile_size_m` must be an exact
#' multiple of `res`), and retains only tiles intersecting `aoi_sf`. Every tile
#' is guaranteed to align pixel-for-pixel with neighboring tiles and with
#' [make_template_grid()].
#'
#' @param aoi_sf An `sf` polygon layer (transformed to `crs` if needed).
#' @param tile_size_m Numeric tile width/height in meters (must be a multiple
#'   of `res`). Defaults to `45000` (`1500 x 1500` pixels at 30 m).
#' @param crs Character canonical CRS (`"EPSG:5070"`).
#' @param res Numeric spatial resolution in meters (`30`).
#' @param origin Numeric length-2 grid origin (`c(15, 15)`).
#'
#' @return An `sf` polygon tibble in `crs` with `tile_id`, `row_idx`, `col_idx`,
#'   `xmin`, `xmax`, `ymin`, `ymax`, and `aoi_frac`.
make_aoi_tile_grid <- function(
  aoi_sf,
  tile_size_m = 45000,
  crs = "EPSG:5070",
  res = 30,
  origin = c(15, 15)
) {
  if (tile_size_m %% res != 0) {
    stop("tile_size_m must be an exact multiple of res.", call. = FALSE)
  }

  aoi_proj <- sf::st_transform(aoi_sf, crs) |> sf::st_make_valid()
  ext_snapped <- terra::ext(make_template_grid(
    bbox = sf::st_bbox(aoi_proj),
    crs = crs,
    res = res,
    origin = origin
  ))
  bb_snapped <- as.vector(ext_snapped)

  xs <- seq(bb_snapped[["xmin"]], bb_snapped[["xmax"]], by = tile_size_m)
  if (utils::tail(xs, 1L) < bb_snapped[["xmax"]]) {
    xs <- c(xs, utils::tail(xs, 1L) + tile_size_m)
  }
  ys <- seq(bb_snapped[["ymin"]], bb_snapped[["ymax"]], by = tile_size_m)
  if (utils::tail(ys, 1L) < bb_snapped[["ymax"]]) {
    ys <- c(ys, utils::tail(ys, 1L) + tile_size_m)
  }

  n_cols <- length(xs) - 1L
  n_rows <- length(ys) - 1L

  polys <- vector("list", n_rows * n_cols)
  meta <- vector("list", n_rows * n_cols)
  k <- 0L
  for (r in seq_len(n_rows)) {
    for (c_idx in seq_len(n_cols)) {
      k <- k + 1L
      x0 <- xs[[c_idx]]
      x1 <- xs[[c_idx + 1L]]
      y0 <- ys[[r]]
      y1 <- ys[[r + 1L]]
      polys[[k]] <- sf::st_polygon(list(rbind(
        c(x0, y0),
        c(x1, y0),
        c(x1, y1),
        c(x0, y1),
        c(x0, y0)
      )))
      meta[[k]] <- tibble::tibble(
        tile_id = sprintf("r%02d_c%02d", r, c_idx),
        row_idx = r,
        col_idx = c_idx,
        xmin = x0,
        xmax = x1,
        ymin = y0,
        ymax = y1
      )
    }
  }

  grid_sf <- sf::st_sf(
    dplyr::bind_rows(meta),
    geometry = sf::st_sfc(polys, crs = crs)
  )

  aoi_union <- sf::st_union(aoi_proj)
  hits <- lengths(sf::st_intersects(grid_sf, aoi_union)) > 0L
  grid_hit <- grid_sf[hits, , drop = FALSE]

  tile_area <- tile_size_m^2
  inter_area <- vapply(
    seq_len(nrow(grid_hit)),
    function(i) {
      inter <- suppressWarnings(sf::st_intersection(
        sf::st_geometry(grid_hit)[i],
        aoi_union
      ))
      if (length(inter) == 0L) 0 else as.numeric(sum(sf::st_area(inter)))
    },
    numeric(1)
  )
  grid_hit$aoi_frac <- round(pmin(pmax(inter_area / tile_area, 0), 1), 4)
  grid_hit
}

#' Build regional coarse PRISM and SoilGrids rasters once for an entire AOI
#'
#' Avoids hitting PRISM and ISRIC SoilGrids WCS endpoints hundreds of times
#' across tiles by projecting annual+seasonal PRISM (`4 km` native in
#' `EPSG:5070`) and SoilGrids (`250 m` native in `EPSG:5070`) once over the
#' buffered AOI extent. Per-tile staging then bilinearly crops/warps these
#' lightweight regional files onto each 30 m tile in <0.2 seconds.
#'
#' @param aoi_sf An `sf` polygon layer in `EPSG:5070`.
#' @param year Integer target prediction year.
#' @param config Parsed list from `config/data.yml`.
#' @param out_dir Character output directory for regional ancillary COGs.
#'
#' @return Named character vector (`prism`, `soilgrids`).
build_regional_ancillary_rasters <- function(aoi_sf, year, config, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  aoi_5070 <- sf::st_transform(aoi_sf, config$grid$crs)
  bb <- sf::st_bbox(aoi_5070)
  pad_m <- 10000
  bb_pad <- c(
    xmin = bb[["xmin"]] - pad_m,
    xmax = bb[["xmax"]] + pad_m,
    ymin = bb[["ymin"]] - pad_m,
    ymax = bb[["ymax"]] + pad_m
  )

  prism_path <- file.path(out_dir, sprintf("prism_regional_%d.tif", year))
  if (!file.exists(prism_path)) {
    tpl_4km <- terra::rast(
      xmin = bb_pad[["xmin"]],
      xmax = bb_pad[["xmax"]],
      ymin = bb_pad[["ymin"]],
      ymax = bb_pad[["ymax"]],
      resolution = 4000,
      crs = config$grid$crs
    )
    build_prism_raster_stack(
      template_grid = tpl_4km,
      year = year,
      out_path = prism_path,
      vars = unlist(config$data_sources$prism$vars),
      seasonal = isTRUE(config$data_sources$prism$seasonal),
      res = config$data_sources$prism$resolution,
      api_base = config$data_sources$prism$api_base
    )
  }

  soil_path <- file.path(out_dir, "soilgrids_regional_250m.tif")
  if (!file.exists(soil_path)) {
    tpl_250m <- terra::rast(
      xmin = bb_pad[["xmin"]],
      xmax = bb_pad[["xmax"]],
      ymin = bb_pad[["ymin"]],
      ymax = bb_pad[["ymax"]],
      resolution = 250,
      crs = config$grid$crs
    )
    build_soilgrids_raster_stack(
      template_grid = tpl_250m,
      out_path = soil_path,
      props = unlist(config$data_sources$soilgrids$props),
      depth = config$data_sources$soilgrids$depth,
      wcs_url = config$data_sources$soilgrids$wcs_url
    )
  }

  c(prism = prism_path, soilgrids = soil_path)
}

#' Stage aligned 30 m covariate COGs for a single AOI tile (resumable)
#'
#' Reuses pre-built regional PRISM and SoilGrids rasters when supplied (warping
#' bilinearly onto the tile's 30 m grid locally without network requests),
#' builds 3DEP, 4-season Landsat, MTBS, Sentinel-1, and Sentinel-2 COGs into
#' `file.path(cov_root_dir, tile_id)`, skips any already-aligned layers, and
#' asserts exact `EPSG:5070` 30 m grid alignment on every output.
#'
#' @param tile_row Single-row `sf` or data frame from [make_aoi_tile_grid()].
#' @param year Integer target prediction year.
#' @param config Parsed list from `config/data.yml`.
#' @param mtbs_perims An `sf` polygon layer from [fetch_mtbs_perimeters()].
#' @param cov_root_dir Character root directory for cached tile covariates.
#' @param regional_prism Optional path to regional PRISM raster from
#'   [build_regional_ancillary_rasters()].
#' @param regional_soilgrids Optional path to regional SoilGrids raster.
#' @param threads Integer `gdalcubes` worker threads per tile. Defaults to `4L`.
#'
#' @return Named character vector of aligned 30 m covariate COG paths.
stage_tile_covariates <- function(
  tile_row,
  year,
  config,
  mtbs_perims,
  cov_root_dir,
  regional_prism = NULL,
  regional_soilgrids = NULL,
  threads = 4L
) {
  tile_id <- as.character(tile_row$tile_id[[1]])
  tile_dir <- file.path(cov_root_dir, tile_id)
  dir.create(tile_dir, recursive = TRUE, showWarnings = FALSE)

  tpl <- make_template_grid(
    bbox = c(
      xmin = tile_row$xmin[[1]],
      xmax = tile_row$xmax[[1]],
      ymin = tile_row$ymin[[1]],
      ymax = tile_row$ymax[[1]]
    ),
    crs = config$grid$crs,
    res = config$grid$resolution,
    origin = unlist(config$grid$origin)
  )

  # Fast local warp of regional PRISM & SoilGrids onto tile 30m grid
  prism_target <- file.path(tile_dir, sprintf("prism_%d.tif", year))
  if (
    !file.exists(prism_target) &&
      !is.null(regional_prism) &&
      file.exists(regional_prism)
  ) {
    r_p <- terra::project(terra::rast(regional_prism), tpl, method = "bilinear")
    write_zstd_cog(r_p, prism_target)
    assert_grid_aligned(terra::rast(prism_target), tpl, check_extent = TRUE)
  }

  soil_target <- file.path(tile_dir, "soilgrids.tif")
  if (
    !file.exists(soil_target) &&
      !is.null(regional_soilgrids) &&
      file.exists(regional_soilgrids)
  ) {
    r_s <- terra::project(
      terra::rast(regional_soilgrids),
      tpl,
      method = "bilinear"
    )
    write_zstd_cog(r_s, soil_target)
    assert_grid_aligned(terra::rast(soil_target), tpl, check_extent = TRUE)
  }

  # Delegate remaining layers (skips existing aligned COGs cleanly)
  build_covariate_stack_tile(
    template_grid = tpl,
    year = year,
    config = config,
    mtbs_perims = mtbs_perims,
    out_dir = tile_dir
  )
}

#' Build seamless GDAL VRT mosaics (and optional ZSTD COGs) across predicted tiles
#'
#' Scans `pred_root_dir` for completed tile subdirectories containing
#' `tree_community_<year>.tif`, `tree_expected_ba_<year>.tif`,
#' `tree_presence_prob_<year>.tif`, and `forest_structure_<year>.tif`, assembles
#' seamless `EPSG:5070` 30 m VRT mosaics preserving band names, and optionally
#' materializes single-file ZSTD COGs.
#'
#' @param pred_root_dir Character root directory containing per-tile prediction
#'   folders (`rXX_cYY/`).
#' @param year Integer target prediction year.
#' @param out_dir Character output directory for mosaics.
#' @param build_cogs Logical; if `TRUE`, also translate each VRT into a single
#'   ZSTD COG (`COMPRESS=ZSTD`, `BIGTIFF=YES`). Defaults to `FALSE`.
#'
#' @return Named character vector of written mosaic file paths.
build_tile_mosaics <- function(
  pred_root_dir,
  year,
  out_dir,
  build_cogs = FALSE,
  file_tag = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tag_suffix <- if (!is.null(file_tag) && nzchar(as.character(file_tag))) {
    paste0("_", gsub("[^A-Za-z0-9_-]+", "_", as.character(file_tag)))
  } else {
    ""
  }
  stems <- c(
    community = "tree_community",
    expected_ba = "tree_expected_ba",
    presence_prob = "tree_presence_prob",
    structure = "forest_structure"
  )
  out_dir_norm <- normalizePath(out_dir, mustWork = FALSE)

  out_paths <- character()
  for (nm in names(stems)) {
    stem <- stems[[nm]]
    pat <- sprintf("^%s_%d(?:_[^/]+)?\\.tif$", stem, as.integer(year))
    tile_files <- sort(list.files(
      pred_root_dir,
      pattern = pat,
      recursive = TRUE,
      full.names = TRUE
    ))
    tile_files <- tile_files[
      !startsWith(normalizePath(tile_files, mustWork = FALSE), out_dir_norm)
    ]
    if (length(tile_files) == 0L) {
      next
    }
    tile_files <- normalizePath(tile_files, mustWork = TRUE)
    band_names <- names(terra::rast(tile_files[[1]]))
    vrt_name <- sprintf("%s_%d%s.vrt", stem, as.integer(year), tag_suffix)
    vrt_path <- file.path(out_dir_norm, vrt_name)
    if (file.exists(vrt_path)) {
      unlink(vrt_path)
    }
    sf::gdal_utils(
      util = "buildvrt",
      source = tile_files,
      destination = vrt_path,
      options = character()
    )
    # Preserve exact band descriptions inside VRT XML
    vrt_txt <- readLines(vrt_path, warn = FALSE)
    b_idx <- grep("<VRTRasterBand ", vrt_txt)
    if (length(b_idx) == length(band_names)) {
      for (j in rev(seq_along(b_idx))) {
        ln <- b_idx[[j]]
        vrt_txt <- append(
          vrt_txt,
          sprintf("    <Description>%s</Description>", band_names[[j]]),
          after = ln
        )
      }
      writeLines(vrt_txt, vrt_path)
    }

    # Copy matching QGIS .qml sidecar next to community VRT so it auto-styles
    if (identical(nm, "community")) {
      src_qml <- sub("\\.tif$", ".qml", tile_files[[1]])
      if (file.exists(src_qml)) {
        file.copy(
          src_qml,
          sub("\\.vrt$", ".qml", vrt_path),
          overwrite = TRUE
        )
      }
    }

    if (isTRUE(build_cogs)) {
      cog_path <- file.path(
        out_dir,
        sprintf("%s_%d%s.tif", stem, as.integer(year), tag_suffix)
      )
      sf::gdal_utils(
        util = "translate",
        source = vrt_path,
        destination = cog_path,
        options = c(
          "-of",
          "COG",
          "-co",
          "COMPRESS=ZSTD",
          "-co",
          "PREDICTOR=YES",
          "-co",
          "BIGTIFF=YES",
          "-co",
          "NUM_THREADS=ALL_CPUS"
        )
      )
      out_paths[[nm]] <- cog_path
    } else {
      out_paths[[nm]] <- vrt_path
    }
  }
  out_paths
}

#' Run resumable tiled regional covariate staging, prediction, and VRT mosaicking
#'
#' End-to-end regional inference driver for an AOI (such as the full Southern
#' Rockies ecoregion). Pre-builds regional PRISM & SoilGrids once, stages and
#' caches aligned 30 m tile covariates under `cov_root_dir/<tile_id>/`, streams
#' predictions from a portable `pins` `model_bundle` (skipping pixels outside
#' `aoi_sf` and skipping already-completed tiles on restart), and writes
#' seamless GDAL VRT mosaics into `file.path(pred_root_dir, "_mosaic")`.
#'
#' @param aoi_sf An `sf` polygon layer defining the prediction region.
#' @param year Integer target prediction year (e.g. `2024L`).
#' @param data_config Parsed list from `config/data.yml`.
#' @param mtbs_perims An `sf` polygon layer from [fetch_mtbs_perimeters()].
#' @param model_bundle Loaded bundle from [load_model_bundle()].
#' @param group_defs Tibble from [load_tree_species_groups()].
#' @param cov_root_dir Character directory for cached per-tile covariates.
#' @param pred_root_dir Character directory for per-tile prediction COGs.
#' @param tile_size_m Numeric tile size in meters (`45000`).
#' @param tile_ids Optional character vector of `tile_id`s to run (defaults to
#'   all tiles intersecting `aoi_sf`).
#' @param compute_species_intervals Logical; `FALSE` skips the 11 per-species
#'   `ranger` quantile calls for ~4-5x faster regional inference while keeping
#'   calibrated 90% intervals on `cover_tree_pct` and `canopy_height_m`.
#' @param tile_workers Integer parallel tile workers (`1L` sequential; `4L`
#'   recommended for full regional runs on 20-core workstations).
#' @param num_threads Integer CPU threads per tile prediction (`16L` when
#'   `tile_workers = 1L`; `4L` when `tile_workers = 4L`).
#' @param block_nrows Integer rows per inference chunk (`250L`).
#' @param build_cogs Logical; passed to [build_tile_mosaics()].
#' @param versioned Logical; if `TRUE` (default) and `model_bundle` carries a
#'   `pins` version in `attr(model_bundle, "pin_meta")$local$version`, writes
#'   outputs under `file.path(pred_root_dir, pin_version)` with
#'   `prediction_meta.json` instead of overwriting `pred_root_dir` directly.
#' @param update_latest Logical; when `versioned = TRUE`, update the sibling
#'   `latest` symlink in `pred_root_dir`. Defaults to `TRUE`.
#'
#' @return A list with `tile_grid`, `tile_log` (tibble with per-tile timings),
#'   `regional_ancillary`, `mosaics`, `pred_dir`, and `pin_version`.
run_regional_prediction <- function(
  aoi_sf,
  year,
  data_config,
  mtbs_perims,
  model_bundle,
  group_defs,
  cov_root_dir,
  pred_root_dir,
  tile_size_m = 45000,
  tile_ids = NULL,
  compute_species_intervals = FALSE,
  tile_workers = 1L,
  num_threads = 8L,
  block_nrows = 250L,
  build_cogs = FALSE,
  versioned = TRUE,
  update_latest = TRUE
) {
  tile_grid <- make_aoi_tile_grid(
    aoi_sf = aoi_sf,
    tile_size_m = tile_size_m,
    crs = data_config$grid$crs,
    res = data_config$grid$resolution,
    origin = unlist(data_config$grid$origin)
  )
  if (!is.null(tile_ids)) {
    tile_grid <- tile_grid[tile_grid$tile_id %in% tile_ids, , drop = FALSE]
  }
  if (nrow(tile_grid) == 0L) {
    stop("No matching AOI tiles selected.", call. = FALSE)
  }

  anc_dir <- file.path(cov_root_dir, "_regional")
  anc <- build_regional_ancillary_rasters(
    aoi_sf = aoi_sf,
    year = year,
    config = data_config,
    out_dir = anc_dir
  )

  pin_meta <- attr(model_bundle, "pin_meta")
  pin_ver <- if (!is.null(pin_meta$local$version)) {
    as.character(pin_meta$local$version)
  } else {
    NULL
  }
  short_ver <- if (!is.null(pin_ver)) sub("^.*-", "", pin_ver) else NULL
  eff_pred_dir <- if (isTRUE(versioned) && !is.null(pin_ver)) {
    file.path(pred_root_dir, pin_ver)
  } else {
    pred_root_dir
  }

  non_forest_thresh <- model_bundle$model_config$tree_species$non_forest_prob_thresh %||%
    0.25
  has_forest_mask <- !is.null(model_bundle$forest_mask_model)
  use_smooth <- isTRUE(
    model_bundle$model_config$tree_species$smooth_forest_probs
  )
  use_water_gate <- has_forest_mask

  run_one_tile <- function(i) {
    row_i <- tile_grid[i, , drop = FALSE]
    tid <- row_i$tile_id[[1]]
    tile_tag <- if (!is.null(short_ver)) paste0(tid, "_", short_ver) else tid
    t_out_dir <- file.path(eff_pred_dir, tid)
    done_marker <- file.path(
      t_out_dir,
      sprintf("tree_community_%d_%s.tif", year, tile_tag)
    )
    legacy_marker <- file.path(
      t_out_dir,
      sprintf("tree_community_%d.tif", year)
    )

    t0 <- proc.time()[[3]]
    cov_paths <- stage_tile_covariates(
      tile_row = row_i,
      year = year,
      config = data_config,
      mtbs_perims = mtbs_perims,
      cov_root_dir = cov_root_dir,
      regional_prism = anc[["prism"]],
      regional_soilgrids = anc[["soilgrids"]]
    )
    t_cov <- proc.time()[[3]] - t0

    t1 <- proc.time()[[3]]
    if (!file.exists(done_marker) && !file.exists(legacy_marker)) {
      predict_tree_species_tile(
        cov_stack = unname(cov_paths),
        group_models = model_bundle$group_models,
        group_defs = group_defs,
        year = year,
        out_dir = t_out_dir,
        non_forest_prob_thresh = non_forest_thresh,
        total_ba_model = model_bundle$total_ba_model,
        cover_tree_model = model_bundle$cover_tree_model,
        canopy_height_model = model_bundle$canopy_height_model,
        community_meta_model = model_bundle$community_meta_model,
        forest_mask_model = model_bundle$forest_mask_model,
        lidar_height_model = model_bundle$lidar_height_model,
        functional_cover_models = model_bundle$functional_cover_models,
        shrub_group_models = model_bundle$shrub_group_models,
        invasive_group_models = model_bundle$invasive_group_models,
        smooth_forest_probs = use_smooth,
        water_barren_gate = use_water_gate,
        aoi_mask = aoi_sf,
        file_tag = tile_tag,
        compute_species_intervals = compute_species_intervals,
        num_threads = num_threads,
        block_nrows = block_nrows
      )
      status <- "predicted"
    } else {
      status <- "skipped_existing"
    }
    t_pred <- proc.time()[[3]] - t1

    message(sprintf(
      "[%d/%d %s | aoi=%.0f%%] cov=%.1fs | pred=%.1fs (%s)",
      i,
      nrow(tile_grid),
      tid,
      100 * row_i$aoi_frac[[1]],
      t_cov,
      t_pred,
      status
    ))
    tibble::tibble(
      tile_id = tid,
      aoi_frac = row_i$aoi_frac[[1]],
      cov_sec = round(t_cov, 2),
      pred_sec = round(t_pred, 2),
      status = status
    )
  }

  n_w <- min(as.integer(tile_workers), nrow(tile_grid))
  log_rows <- if (n_w > 1L) {
    parallel::mclapply(
      seq_len(nrow(tile_grid)),
      run_one_tile,
      mc.cores = n_w,
      mc.preschedule = FALSE
    )
  } else {
    lapply(seq_len(nrow(tile_grid)), run_one_tile)
  }

  if (isTRUE(versioned) && !is.null(pin_ver)) {
    write_prediction_metadata(
      version_dir = eff_pred_dir,
      pin_version = pin_ver,
      meta = list(
        pin_name = pin_meta$name %||% NA_character_,
        run_label = model_bundle$provenance$run_label %||% NA_character_,
        git_sha = model_bundle$provenance$git_sha %||% NA_character_,
        data_fingerprint = model_bundle$provenance$data_fingerprint %||%
          NA_character_,
        year = as.integer(year),
        options = list(
          has_forest_mask = has_forest_mask,
          smooth_forest_probs = use_smooth,
          water_barren_gate = use_water_gate,
          non_forest_prob_thresh = non_forest_thresh,
          compute_species_intervals = isTRUE(compute_species_intervals)
        )
      ),
      update_latest = isTRUE(update_latest)
    )
  }

  mosaics <- build_tile_mosaics(
    pred_root_dir = eff_pred_dir,
    year = year,
    out_dir = file.path(eff_pred_dir, "_mosaic"),
    build_cogs = build_cogs,
    file_tag = short_ver
  )

  list(
    tile_grid = tile_grid,
    tile_log = dplyr::bind_rows(log_rows),
    regional_ancillary = anc,
    mosaics = mosaics,
    pred_dir = eff_pred_dir,
    pin_version = pin_ver
  )
}
