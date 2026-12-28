#' Write a SpatRaster or GeoTIFF file to a ZSTD-compressed Cloud-Optimized GeoTIFF
#'
#' Uses `sf::gdal_utils("translate")` (`-of COG -co COMPRESS=ZSTD -co PREDICTOR=YES`)
#' to avoid GDAL `MEM` driver creation-option warnings while guaranteeing a valid
#' tiled COG with overviews.
write_zstd_cog <- function(x, dst) {
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  src_path <- if (is.character(x)) {
    x
  } else {
    tmp_tif <- tempfile(fileext = ".tif")
    on.exit(unlink(tmp_tif), add = TRUE)
    terra::writeRaster(
      x,
      filename = tmp_tif,
      datatype = "FLT4S",
      overwrite = TRUE
    )
    tmp_tif
  }
  if (file.exists(dst)) {
    unlink(dst)
  }
  sf::gdal_utils(
    util = "translate",
    source = src_path,
    destination = dst,
    options = c("-of", "COG", "-co", "COMPRESS=ZSTD", "-co", "PREDICTOR=YES")
  )
  dst
}

#' Build an aligned 30m COG of ISRIC SoilGrids layers for a prediction tile
#'
#' Downloads ephemeral 250 m SoilGrids WCS subsets for the tile bounding box,
#' scales native integer units via [scale_soilgrids_prop()], projects
#' bilinearly onto `template_grid` (`EPSG:5070`, 30 m), writes a ZSTD COG,
#' cleans up temporary files, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param out_path Character destination `.tif` path.
#' @param props Character vector of SoilGrids property names.
#' @param depth Character SoilGrids depth interval (e.g. `"0-5cm"`).
#' @param wcs_url Character ISRIC WCS endpoint URL.
#'
#' @return Character `out_path` to the aligned SoilGrids COG.
build_soilgrids_raster_stack <- function(
  template_grid,
  out_path,
  props = c("clay", "sand", "soc", "phh2o", "bdod"),
  depth = "0-5cm",
  wcs_url = "https://maps.isric.org/mapserv"
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  ext_5070 <- terra::ext(template_grid)
  bb <- sf::st_as_sfc(sf::st_bbox(
    as.vector(ext_5070)[c("xmin", "ymin", "xmax", "ymax")],
    crs = sf::st_crs(terra::crs(template_grid))
  )) |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  pad <- 0.05
  lon_sub <- sprintf("long(%.4f,%.4f)", bb[["xmin"]] - pad, bb[["xmax"]] + pad)
  lat_sub <- sprintf("lat(%.4f,%.4f)", bb[["ymin"]] - pad, bb[["ymax"]] + pad)

  tmp_dir <- tempfile("soilgrids_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  tmp_paths <- file.path(tmp_dir, sprintf("%s_%s.tif", props, depth))
  reqs <- purrr::map(props, function(prop) {
    httr2::request(wcs_url) |>
      httr2::req_url_query(
        map = sprintf("/map/%s.map", prop),
        SERVICE = "WCS",
        VERSION = "2.0.1",
        REQUEST = "GetCoverage",
        COVERAGEID = sprintf("%s_%s_mean", prop, depth),
        FORMAT = "GEOTIFF_INT16",
        SUBSETTINGCRS = "http://www.opengis.net/def/crs/EPSG/0/4326",
        SUBSET = lon_sub,
        SUBSET = lat_sub
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_timeout(180)
  })

  httr2::req_perform_parallel(
    reqs,
    paths = tmp_paths,
    max_active = min(length(props), 5L),
    progress = FALSE
  )

  layers <- purrr::map2(props, tmp_paths, function(prop, pth) {
    r <- terra::rast(pth)
    r_proj <- terra::project(r, template_grid, method = "bilinear")
    r_scaled <- r_proj * scale_soilgrids_prop(1, prop)
    names(r_scaled) <- paste0("soil_", prop)
    r_scaled
  })

  out_r <- terra::rast(layers)
  write_zstd_cog(out_r, out_path)

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Build an aligned 30m COG of MTBS fire disturbance covariates for a tile
#'
#' Rasterizes `mtbs_perims` strictly with `fire_year <= year` onto
#' `template_grid` (`EPSG:5070`, 30 m) to produce `mtbs_burned_ever`,
#' `mtbs_burned_10yr`, `mtbs_n_fires_prior`, and `mtbs_years_since_fire`.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param mtbs_perims An `sf` polygon layer from [fetch_mtbs_perimeters()] in
#'   `EPSG:5070`.
#' @param year Integer target prediction year.
#' @param out_path Character destination `.tif` path.
#'
#' @return Character `out_path` to the aligned 4-band MTBS COG.
build_mtbs_raster_stack <- function(
  template_grid,
  mtbs_perims,
  year,
  out_path
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  if (!terra::same.crs(template_grid, sf::st_crs(mtbs_perims)$wkt)) {
    stop("template_grid and mtbs_perims CRS must match.", call. = FALSE)
  }

  ext_poly <- sf::st_as_sfc(
    sf::st_bbox(
      as.vector(terra::ext(template_grid))[c("xmin", "ymin", "xmax", "ymax")],
      crs = sf::st_crs(terra::crs(template_grid))
    )
  )

  sub_p <- mtbs_perims |>
    dplyr::filter(
      !is.na(.data$fire_year),
      .data$fire_year <= as.integer(year)
    ) |>
    sf::st_filter(ext_poly)

  zero_r <- terra::rast(template_grid)
  terra::values(zero_r) <- 0
  na_r <- terra::rast(template_grid)
  terra::values(na_r) <- NA_real_

  if (nrow(sub_p) == 0L) {
    out_r <- c(zero_r, zero_r, zero_r, na_r)
  } else {
    v <- terra::vect(sub_p)
    n_fires <- terra::rasterize(v, template_grid, fun = "count", background = 0)
    last_yr <- terra::rasterize(
      v,
      template_grid,
      field = "fire_year",
      fun = "max",
      background = NA
    )
    ysf <- as.numeric(year) - last_yr
    burned_ever <- terra::ifel(n_fires > 0, 1, 0)
    burned_10yr <- terra::ifel(!is.na(ysf) & ysf <= 10, 1, 0)
    out_r <- c(burned_ever, burned_10yr, n_fires, ysf)
  }

  names(out_r) <- c(
    "mtbs_burned_ever",
    "mtbs_burned_10yr",
    "mtbs_n_fires_prior",
    "mtbs_years_since_fire"
  )

  write_zstd_cog(out_r, out_path)

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Build all aligned 30m covariate COGs for a prediction tile
#'
#' Assembles multi-season Landsat + phenology deltas, 3DEP topo + HLI, annual +
#' seasonal PRISM, SoilGrids, and MTBS rasters aligned strictly to
#' `template_grid` (`EPSG:5070`, 30 m).
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target prediction year.
#' @param config Parsed list from `config/data.yml`.
#' @param mtbs_perims An `sf` polygon layer from [fetch_mtbs_perimeters()].
#' @param out_dir Character output directory for component covariate COGs.
#' @param summer_landsat_path Optional existing aligned summer Landsat COG to
#'   reuse.
#'
#' @return Named character vector of aligned component COG file paths.
build_covariate_stack_tile <- function(
  template_grid,
  year,
  config,
  mtbs_perims,
  out_dir,
  summer_landsat_path = NULL,
  regional_gedi_path = NULL
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  ls_target <- file.path(out_dir, sprintf("landsat_seasonal_%d.tif", year))
  ls_ok <- file.exists(ls_target) &&
    "ls_d_ndvi_sum_fall" %in% names(terra::rast(ls_target))
  ls_path <- if (ls_ok) {
    ls_target
  } else {
    build_landsat_seasonal_composite(
      template_grid = template_grid,
      year = year,
      seasons_cfg = config$temporal$landsat_seasons,
      out_path = ls_target,
      summer_cog_path = summer_landsat_path,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  }

  dem_target <- file.path(out_dir, "dem_3dep.tif")
  dem_ok <- file.exists(dem_target) &&
    "hli" %in% names(terra::rast(dem_target))
  dem_path <- if (dem_ok) {
    dem_target
  } else {
    build_3dep_derivatives(
      template_grid = template_grid,
      out_path = dem_target,
      stac_url = config$data_sources$dem_3dep$stac_url,
      collection = config$data_sources$dem_3dep$collection,
      gsd = config$data_sources$dem_3dep$gsd
    )
  }

  prism_target <- file.path(out_dir, sprintf("prism_%d.tif", year))
  prism_path <- if (file.exists(prism_target)) {
    prism_target
  } else {
    build_prism_raster_stack(
      template_grid = template_grid,
      year = year,
      out_path = prism_target,
      vars = unlist(config$data_sources$prism$vars),
      seasonal = isTRUE(config$data_sources$prism$seasonal),
      res = config$data_sources$prism$resolution,
      api_base = config$data_sources$prism$api_base
    )
  }

  soil_target <- file.path(out_dir, "soilgrids.tif")
  soil_path <- if (file.exists(soil_target)) {
    soil_target
  } else {
    build_soilgrids_raster_stack(
      template_grid = template_grid,
      out_path = soil_target,
      props = unlist(config$data_sources$soilgrids$props),
      depth = config$data_sources$soilgrids$depth,
      wcs_url = config$data_sources$soilgrids$wcs_url
    )
  }

  mtbs_target <- file.path(out_dir, sprintf("mtbs_%d.tif", year))
  mtbs_path <- if (file.exists(mtbs_target)) {
    mtbs_target
  } else {
    build_mtbs_raster_stack(
      template_grid = template_grid,
      mtbs_perims = mtbs_perims,
      year = year,
      out_path = mtbs_target
    )
  }

  paths <- c(
    landsat = ls_path,
    dem = dem_path,
    prism = prism_path,
    soilgrids = soil_path,
    mtbs = mtbs_path
  )

  if (
    !is.null(config$data_sources$sentinel1) &&
      !is.null(config$temporal$sentinel1_seasons)
  ) {
    s1_target <- file.path(out_dir, sprintf("s1_%d.tif", year))
    s1_ok <- file.exists(s1_target) &&
      "s1_d_vh_sum_win" %in% names(terra::rast(s1_target))
    s1_path <- if (s1_ok) {
      s1_target
    } else {
      build_s1_seasonal_composite(
        template_grid = template_grid,
        year = year,
        seasons_cfg = config$temporal$sentinel1_seasons,
        out_path = s1_target,
        stac_url = config$data_sources$sentinel1$stac_url,
        collection = config$data_sources$sentinel1$collection
      )
    }
    paths <- c(paths, sentinel1 = s1_path)
  }

  if (
    !is.null(config$data_sources$sentinel2) &&
      !is.null(config$temporal$sentinel2_seasons)
  ) {
    s2_target <- file.path(out_dir, sprintf("s2_%d.tif", year))
    s2_ok <- file.exists(s2_target) &&
      "s2_d_ndre1_sum_fall" %in% names(terra::rast(s2_target))
    s2_path <- if (s2_ok) {
      s2_target
    } else {
      build_s2_seasonal_composite(
        template_grid = template_grid,
        year = year,
        seasons_cfg = config$temporal$sentinel2_seasons,
        out_path = s2_target,
        stac_url = config$data_sources$sentinel2$stac_url,
        collection = config$data_sources$sentinel2$collection
      )
    }
    paths <- c(paths, sentinel2 = s2_path)
  }

  traj_target <- file.path(out_dir, sprintf("landsat_traj_%d.tif", year))
  traj_ok <- file.exists(traj_target) &&
    all(trajectory_feature_names() %in% names(terra::rast(traj_target)))
  traj_path <- if (traj_ok) {
    traj_target
  } else {
    build_landsat_trajectory_tile(
      template_grid = template_grid,
      year = year,
      out_path = traj_target,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  }
  paths <- c(paths, trajectory = traj_path)

  gedi_reg <- regional_gedi_path %||% config$data_sources$gedi$regional_path
  if (!is.null(gedi_reg) && file.exists(gedi_reg)) {
    gedi_target <- file.path(out_dir, "gedi_500m.tif")
    gedi_ok <- file.exists(gedi_target) &&
      all(gedi_feature_names() %in% names(terra::rast(gedi_target)))
    gedi_path <- if (gedi_ok) {
      gedi_target
    } else {
      build_gedi_tile_raster(
        template_grid = template_grid,
        regional_gedi_path = gedi_reg,
        out_path = gedi_target
      )
    }
    paths <- c(paths, gedi = gedi_path)
  }

  prism800_target <- file.path(out_dir, "prism800_normals.tif")
  prism800_ok <- file.exists(prism800_target) &&
    all(prism800_feature_names() %in% names(terra::rast(prism800_target)))
  prism800_path <- if (prism800_ok) {
    prism800_target
  } else {
    build_prism800_raster_stack(
      template_grid = template_grid,
      out_path = prism800_target
    )
  }
  paths <- c(paths, prism800 = prism800_path)

  hydro_target <- file.path(out_dir, "dem_hydro_30m.tif")
  hydro_ok <- file.exists(hydro_target) &&
    all(hydro_feature_names() %in% names(terra::rast(hydro_target)))
  hydro_path <- if (hydro_ok) {
    hydro_target
  } else {
    build_3dep_hydro_raster_stack(
      template_grid = template_grid,
      out_path = hydro_target,
      stac_url = config$data_sources$dem_3dep$stac_url,
      collection = config$data_sources$dem_3dep$collection,
      gsd = config$data_sources$dem_3dep$gsd
    )
  }
  paths <- c(paths, hydro = hydro_path)

  naip_target <- file.path(out_dir, "naip_texture_30m.tif")
  naip_ok <- file.exists(naip_target) &&
    all(naip_feature_names() %in% names(terra::rast(naip_target)))
  naip_path <- if (naip_ok) {
    naip_target
  } else {
    build_naip_texture_tile(
      template_grid = template_grid,
      out_path = naip_target
    )
  }
  paths <- c(paths, naip = naip_path)

  nlcd_cfg <- config$data_sources$nlcd
  if (!is.null(nlcd_cfg)) {
    nlcd_target <- file.path(out_dir, "nlcd_developed_30m.tif")
    nlcd_ok <- file.exists(nlcd_target) &&
      all(nlcd_developed_feature_names() %in% names(terra::rast(nlcd_target)))
    nlcd_path <- if (nlcd_ok) {
      nlcd_target
    } else {
      build_nlcd_developed_tile(
        template_grid = template_grid,
        out_path = nlcd_target,
        wcs_url = nlcd_cfg$wcs_url,
        landcover_id = nlcd_cfg$landcover_id,
        impervious_id = nlcd_cfg$impervious_id
      )
    }
    paths <- c(paths, nlcd = nlcd_path)
  }

  purrr::walk(paths, function(p) {
    assert_grid_aligned(terra::rast(p), template_grid, check_extent = TRUE)
  })

  paths
}

#' Write a QGIS 3 Paletted/Unique Values `.qml` style file for `tree_community`
#'
#' Generates a sidecar `.qml` symbology file from a `tree_group_lookup.csv`
#' data frame (`dominant_group_id`, `group_label`, optional `color`) so QGIS
#' automatically renders Band 1 (`dominant_group_id`) with canonical species
#' labels and colors on open.
#'
#' @param lookup_df Data frame with `dominant_group_id`, `group_label`, and
#'   optional `color` hex column.
#' @param qml_path Character destination `.qml` path.
#'
#' @return Character `qml_path`.
write_community_qml <- function(lookup_df, qml_path) {
  dir.create(dirname(qml_path), recursive = TRUE, showWarnings = FALSE)
  xml_esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub("\"", "&quot;", x, fixed = TRUE)
  }
  cols <- if ("color" %in% names(lookup_df)) {
    ifelse(
      is.na(lookup_df$color) | !nzchar(lookup_df$color),
      "#6b7280",
      as.character(lookup_df$color)
    )
  } else {
    ifelse(lookup_df$dominant_group_id == 0L, "#e5e7eb", "#2d6a4f")
  }
  entries <- sprintf(
    '        <paletteEntry value="%d" color="%s" alpha="255" label="%d: %s"/>',
    as.integer(lookup_df$dominant_group_id),
    cols,
    as.integer(lookup_df$dominant_group_id),
    xml_esc(lookup_df$group_label)
  )
  lines <- c(
    "<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
    '<qgis version="3.34.0" styleCategories="Symbology">',
    "  <pipe>",
    '    <rasterrenderer type="paletted" band="1" opacity="1" alphaBand="-1" nodataColor="">',
    "      <colorPalette>",
    entries,
    "      </colorPalette>",
    "    </rasterrenderer>",
    "  </pipe>",
    "</qgis>"
  )
  writeLines(lines, qml_path)
  qml_path
}

#' Predict tree species-group presence, basal area, dominant group, and uncertainty COGs
#'
#' Streams a multi-band `EPSG:5070` 30 m covariate stack block-by-block through
#' all fitted two-stage hurdle multi-model ensembles (`ranger` + `lightgbm` +
#' `xgboost`) without loading full rasters into RAM. Writes ZSTD-compressed
#' Cloud-Optimized GeoTIFFs and a categorical group lookup table, asserting
#' exact grid alignment on every output raster.
#'
#' @param cov_stack Either a `terra::SpatRaster` or a character vector of
#'   aligned raster file paths containing all model predictor layers.
#' @param group_models List of fitted hurdle ensembles from
#'   [fit_tree_hurdle_group()].
#' @param group_defs Tibble from [load_tree_species_groups()] used for labels.
#' @param year Integer target prediction year (for output filenames).
#' @param out_dir Character output directory for prediction COGs & lookup CSV.
#' @param non_forest_prob_thresh Numeric probability threshold below which a
#'   pixel is assigned `dominant_group_id = 0` (`"non_forest"`). Defaults to
#'   `0.25`.
#' @param total_ba_model Optional fitted object from [fit_total_tree_ba()];
#'   when supplied, proportionally reconciles per-group expected BAs to sum
#'   identically to the unbiased direct total tree BA prediction.
#' @param cover_tree_model Optional fitted object from
#'   [fit_structural_ensemble()] for `cover_tree_pct`.
#' @param canopy_height_model Optional fitted object from
#'   [fit_structural_ensemble()] for `canopy_height_m`.
#' @param community_meta_model Optional fitted object from
#'   [fit_community_meta_classifier()]; when supplied, drives
#'   `dominant_group_id` and calibrated `dominant_group_prob` instead of the
#'   heuristic `argmax(BA)` rule.
#' @param forest_mask_model Optional fitted sharp 30 m forest/non-forest mask
#'   from [fit_forest_mask_ensemble()].
#' @param lidar_height_model Optional fitted sharp 30 m GEDI L2A LiDAR height
#'   pre-model from [fit_lidar_height_premodel()]; when supplied, computes
#'   `pred_lidar_rh98_30m` dynamically per block before structural/BA inference.
#'
#' @return Named character vector of written output file paths (`presence_prob`,
#'   `expected_ba`, `community`, optional `structure`, and `lookup_csv`).
predict_tree_species_tile <- function(
  cov_stack,
  group_models,
  group_defs,
  year,
  out_dir,
  non_forest_prob_thresh = 0.25,
  total_ba_model = NULL,
  cover_tree_model = NULL,
  canopy_height_model = NULL,
  community_meta_model = NULL,
  forest_mask_model = NULL,
  lidar_height_model = NULL,
  functional_cover_models = NULL,
  shrub_group_models = NULL,
  shrub_group_defs = NULL,
  invasive_group_models = NULL,
  invasive_group_defs = NULL,
  smooth_forest_probs = TRUE,
  water_barren_gate = TRUE,
  developed_gate = TRUE,
  developed_classes = c(22L, 23L, 24L),
  developed_impervious_thresh = 20,
  aoi_mask = NULL,
  file_tag = NULL,
  compute_species_intervals = TRUE,
  num_threads = NULL,
  block_nrows = 250L
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  r_in <- if (inherits(cov_stack, "SpatRaster")) {
    cov_stack
  } else {
    terra::rast(cov_stack)
  }
  k <- length(group_models)
  if (k == 0L) {
    stop("group_models must contain at least one fitted model.", call. = FALSE)
  }

  group_ids <- vapply(group_models, `[[`, character(1), "group_id")
  req_preds <- unique(c(
    unlist(lapply(group_models, `[[`, "predictor_cols")),
    unlist(lapply(group_models, `[[`, "stage2_stand_cols")),
    if (!is.null(total_ba_model)) total_ba_model$predictor_cols,
    if (!is.null(cover_tree_model)) cover_tree_model$predictor_cols,
    if (!is.null(canopy_height_model)) canopy_height_model$predictor_cols,
    if (!is.null(forest_mask_model)) forest_mask_model$predictor_cols,
    if (!is.null(lidar_height_model)) lidar_height_model$predictor_cols,
    if (!is.null(functional_cover_models)) {
      unlist(lapply(functional_cover_models, `[[`, "predictor_cols"))
    },
    if (!is.null(shrub_group_models)) {
      unlist(lapply(shrub_group_models, `[[`, "predictor_cols"))
    },
    if (!is.null(invasive_group_models)) {
      unlist(lapply(invasive_group_models, `[[`, "predictor_cols"))
    },
    if (!is.null(community_meta_model)) community_meta_model$anchor_cols
  ))
  derived_eco <- ecological_feature_names()
  needs_eco <- any(req_preds %in% derived_eco)

  # Compute any requested multi-scale focal layers on the fly from the 30 m tile stack
  focal_needed <- intersect(req_preds, focal_feature_names())
  if ("ls_d_ndvi_sum_fall_f500" %in% req_preds) {
    focal_needed <- union(focal_needed, c("ls_ndvi_f500", "ls_fall_ndvi_f500"))
  }
  if ("ls_d_tc_wet_sum_fall_f500" %in% req_preds) {
    focal_needed <- union(
      focal_needed,
      c("ls_tc_wet_f500", "ls_fall_tc_wet_f500")
    )
  }
  if ("s1_vh_x_tcw_f500" %in% req_preds) {
    focal_needed <- union(focal_needed, c("s1_vh_db_f500", "ls_tc_wet_f500"))
  }
  missing_focal <- setdiff(focal_needed, names(r_in))
  if (length(missing_focal) > 0L) {
    r_focal <- compute_tile_focal_rasters(r_in, requested_cols = missing_focal)
    if (!is.null(r_focal)) {
      r_in <- c(r_in, r_focal)
    }
  }

  raw_req_preds <- setdiff(
    req_preds,
    c(
      derived_eco,
      if (!is.null(lidar_height_model)) "pred_lidar_rh98_30m",
      if (!is.null(functional_cover_models)) {
        paste0("pred_", names(functional_cover_models))
      }
    )
  )
  missing_preds <- setdiff(raw_req_preds, names(r_in))
  if (length(missing_preds) > 0L) {
    stop(
      "Covariate raster stack is missing required predictors: ",
      paste(missing_preds, collapse = ", "),
      call. = FALSE
    )
  }

  # Ensure S3 predict methods (e.g. ranger) are registered in standalone scripts
  invisible(loadNamespace("ranger"))

  # Hydrate all C++ boosters (lightgbm/xgboost) once per tile
  hydrated_list <- purrr::map(group_models, function(gm) {
    list(
      stage1 = purrr::map(gm$final_stage1_fits, hydrate_base_engine),
      stage2 = if (!is.null(gm$final_stage2_fits)) {
        purrr::map(gm$final_stage2_fits, hydrate_base_engine)
      } else {
        NULL
      }
    )
  })
  is_comp_ba <- identical(group_models[[1]]$stage2_mode, "compositional_share")
  hydrated_tot_ba <- if (!is.null(total_ba_model)) {
    if (
      isTRUE(total_ba_model$hurdle) &&
        !is.null(total_ba_model$final_stage1_fits)
    ) {
      list(
        stage1 = purrr::map(
          total_ba_model$final_stage1_fits,
          hydrate_base_engine
        ),
        stage2 = purrr::map(total_ba_model$final_fits, hydrate_base_engine)
      )
    } else {
      purrr::map(total_ba_model$final_fits, hydrate_base_engine)
    }
  } else {
    NULL
  }
  hydrated_cov <- if (!is.null(cover_tree_model)) {
    if (
      isTRUE(cover_tree_model$hurdle) &&
        !is.null(cover_tree_model$final_stage1_fits)
    ) {
      list(
        stage1 = purrr::map(
          cover_tree_model$final_stage1_fits,
          hydrate_base_engine
        ),
        stage2 = purrr::map(cover_tree_model$final_fits, hydrate_base_engine)
      )
    } else {
      purrr::map(cover_tree_model$final_fits, hydrate_base_engine)
    }
  } else {
    NULL
  }
  hydrated_hgt <- if (!is.null(canopy_height_model)) {
    if (
      isTRUE(canopy_height_model$hurdle) &&
        !is.null(canopy_height_model$final_stage1_fits)
    ) {
      list(
        stage1 = purrr::map(
          canopy_height_model$final_stage1_fits,
          hydrate_base_engine
        ),
        stage2 = purrr::map(canopy_height_model$final_fits, hydrate_base_engine)
      )
    } else {
      purrr::map(canopy_height_model$final_fits, hydrate_base_engine)
    }
  } else {
    NULL
  }
  hydrated_meta <- if (!is.null(community_meta_model)) {
    purrr::map(community_meta_model$final_fits, hydrate_base_engine)
  } else {
    NULL
  }
  hydrated_fmask <- if (!is.null(forest_mask_model)) {
    purrr::map(forest_mask_model$final_fits, hydrate_base_engine)
  } else {
    NULL
  }
  hydrated_lidar <- if (!is.null(lidar_height_model)) {
    purrr::map(lidar_height_model$final_fits, hydrate_base_engine)
  } else {
    NULL
  }
  hydrated_func <- if (
    !is.null(functional_cover_models) && length(functional_cover_models) > 0L
  ) {
    purrr::map(functional_cover_models, function(fm) {
      if (isTRUE(fm$hurdle) && !is.null(fm$final_stage1_fits)) {
        list(
          stage1 = purrr::map(fm$final_stage1_fits, hydrate_base_engine),
          stage2 = purrr::map(fm$final_fits, hydrate_base_engine)
        )
      } else {
        purrr::map(fm$final_fits, hydrate_base_engine)
      }
    })
  } else {
    NULL
  }
  write_shrub <- !is.null(shrub_group_models) && length(shrub_group_models) > 0L
  shrub_ids <- if (write_shrub) {
    vapply(shrub_group_models, `[[`, character(1), "group_id")
  } else {
    character()
  }
  hydrated_shrub <- if (write_shrub) {
    purrr::map(shrub_group_models, function(sm) {
      if (isTRUE(sm$hurdle) && !is.null(sm$final_stage1_fits)) {
        list(
          stage1 = purrr::map(sm$final_stage1_fits, hydrate_base_engine),
          stage2 = purrr::map(sm$final_fits, hydrate_base_engine)
        )
      } else {
        purrr::map(sm$final_fits, hydrate_base_engine)
      }
    })
  } else {
    NULL
  }
  write_inv <- !is.null(invasive_group_models) &&
    length(invasive_group_models) > 0L
  inv_ids <- if (write_inv) {
    vapply(invasive_group_models, `[[`, character(1), "group_id")
  } else {
    character()
  }
  hydrated_inv <- if (write_inv) {
    purrr::map(invasive_group_models, function(im) {
      if (isTRUE(im$hurdle) && !is.null(im$final_stage1_fits)) {
        list(
          stage1 = purrr::map(im$final_stage1_fits, hydrate_base_engine),
          stage2 = purrr::map(im$final_fits, hydrate_base_engine)
        )
      } else {
        purrr::map(im$final_fits, hydrate_base_engine)
      }
    })
  } else {
    NULL
  }

  r_tpl <- terra::rast(r_in[[1]])
  tmp_dir <- tempfile("vmap_pred_blk_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  tmp_prob <- file.path(tmp_dir, "prob.tif")
  tmp_ba <- file.path(tmp_dir, "ba.tif")
  tmp_comm <- file.path(tmp_dir, "comm.tif")
  tmp_sp_prob <- file.path(tmp_dir, "sp_prob.tif")
  tmp_fmask <- file.path(tmp_dir, "fmask.tif")
  write_struct <- !is.null(cover_tree_model) || !is.null(canopy_height_model)
  tmp_struct <- file.path(tmp_dir, "struct.tif")
  write_func <- !is.null(functional_cover_models) &&
    length(functional_cover_models) > 0L
  tmp_func <- file.path(tmp_dir, "func_cover.tif")
  tmp_shrub_prob <- file.path(tmp_dir, "shrub_prob.tif")
  tmp_shrub_cov <- file.path(tmp_dir, "shrub_cov.tif")
  tmp_inv_prob <- file.path(tmp_dir, "inv_prob.tif")
  tmp_inv_cov <- file.path(tmp_dir, "inv_cov.tif")
  do_smooth <- isTRUE(smooth_forest_probs) &&
    terra::nrow(r_tpl) >= 3L &&
    terra::ncol(r_tpl) >= 3L

  r_prob <- terra::rast(r_tpl, nlyrs = k)
  names(r_prob) <- group_ids
  r_ba <- terra::rast(r_tpl, nlyrs = k)
  names(r_ba) <- group_ids
  r_comm <- terra::rast(r_tpl, nlyrs = 4L)
  names(r_comm) <- c(
    "dominant_group_id",
    "dominant_group_prob",
    "total_ba_m2_ha",
    "ba_uncertainty_width_m2_ha"
  )
  if (do_smooth) {
    r_sp_prob <- terra::rast(r_tpl, nlyrs = k)
    names(r_sp_prob) <- group_ids
    r_fmask <- terra::rast(r_tpl, nlyrs = 1L)
    names(r_fmask) <- "is_forest"
  }

  struct_names <- c(
    if (!is.null(cover_tree_model)) {
      c("cover_tree_pct", "cover_tree_width_pct")
    },
    if (!is.null(canopy_height_model)) {
      c("canopy_height_m", "canopy_height_width_m")
    }
  )
  if (write_struct) {
    r_struct <- terra::rast(r_tpl, nlyrs = length(struct_names))
    names(r_struct) <- struct_names
  }
  func_ids <- if (write_func) names(functional_cover_models) else character()
  func_names <- if (write_func) {
    unlist(lapply(func_ids, function(nm) {
      c(nm, sub("_pct$", "_width_pct", nm))
    }))
  } else {
    character()
  }
  if (write_func) {
    r_func <- terra::rast(r_tpl, nlyrs = length(func_names))
    names(r_func) <- func_names
  }
  if (write_shrub) {
    r_shrub_prob <- terra::rast(r_tpl, nlyrs = length(shrub_ids))
    names(r_shrub_prob) <- shrub_ids
    r_shrub_cov <- terra::rast(r_tpl, nlyrs = length(shrub_ids))
    names(r_shrub_cov) <- shrub_ids
  }
  if (write_inv) {
    r_inv_prob <- terra::rast(r_tpl, nlyrs = length(inv_ids))
    names(r_inv_prob) <- inv_ids
    r_inv_cov <- terra::rast(r_tpl, nlyrs = length(inv_ids))
    names(r_inv_cov) <- inv_ids
  }

  r_mask <- if (!is.null(aoi_mask)) {
    aoi_v <- if (inherits(aoi_mask, "SpatVector")) {
      aoi_mask
    } else {
      terra::vect(sf::st_transform(aoi_mask, terra::crs(r_tpl)))
    }
    terra::rasterize(aoi_v, r_tpl, field = 1, touches = TRUE)
  } else {
    NULL
  }

  total_rows <- terra::nrow(r_in)
  total_cols <- terra::ncol(r_in)
  chunk_rows <- max(1L, min(as.integer(block_nrows), total_rows))
  row_starts <- seq(1L, total_rows, by = chunk_rows)
  row_counts <- pmin(chunk_rows, total_rows - row_starts + 1L)

  # Precompute WGS84 pixel-center lon/lat vectors once per tile when derived
  # ecological features are requested
  tile_ll <- if (needs_eco) {
    xy_tile <- terra::xyFromCell(r_tpl, seq_len(terra::ncell(r_tpl)))
    terra::project(xy_tile, from = terra::crs(r_tpl), to = "EPSG:4326")
  } else {
    NULL
  }

  terra::readStart(r_in)
  on.exit(terra::readStop(r_in), add = TRUE)
  if (!is.null(r_mask)) {
    terra::readStart(r_mask)
    on.exit(terra::readStop(r_mask), add = TRUE)
  }

  terra::writeStart(
    r_prob,
    filename = tmp_prob,
    overwrite = TRUE,
    datatype = "FLT4S"
  )
  terra::writeStart(
    r_ba,
    filename = tmp_ba,
    overwrite = TRUE,
    datatype = "FLT4S"
  )
  terra::writeStart(
    r_comm,
    filename = tmp_comm,
    overwrite = TRUE,
    datatype = "FLT4S"
  )
  if (write_struct) {
    terra::writeStart(
      r_struct,
      filename = tmp_struct,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }
  if (write_func) {
    terra::writeStart(
      r_func,
      filename = tmp_func,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }
  if (write_shrub) {
    terra::writeStart(
      r_shrub_prob,
      filename = tmp_shrub_prob,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
    terra::writeStart(
      r_shrub_cov,
      filename = tmp_shrub_cov,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }
  if (write_inv) {
    terra::writeStart(
      r_inv_prob,
      filename = tmp_inv_prob,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
    terra::writeStart(
      r_inv_cov,
      filename = tmp_inv_cov,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }
  if (do_smooth) {
    terra::writeStart(
      r_sp_prob,
      filename = tmp_sp_prob,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
    terra::writeStart(
      r_fmask,
      filename = tmp_fmask,
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }

  # Fixed canonical integer IDs from group_defs (0 = non_forest)
  canon_ids <- if ("canonical_id" %in% names(group_defs)) {
    vapply(
      group_ids,
      function(g) {
        idx <- match(g, group_defs$group_id)
        if (is.na(idx)) {
          NA_integer_
        } else {
          as.integer(group_defs$canonical_id[[idx]])
        }
      },
      integer(1)
    )
  } else {
    seq_len(k)
  }
  if (any(is.na(canon_ids))) {
    canon_ids <- seq_len(k)
  }
  id_map <- stats::setNames(c(0L, canon_ids), c("non_forest", group_ids))
  has_wb_bands <- isTRUE(water_barren_gate) &&
    all(c("ls_ndvi", "ls_green", "ls_swir1") %in% names(r_in))
  has_dev_bands <- isTRUE(developed_gate) &&
    any(nlcd_developed_feature_names() %in% names(r_in))
  fmask_thresh <- if (!is.null(forest_mask_model)) {
    as.numeric(forest_mask_model$prob_threshold %||% 0.5)
  } else {
    0.5
  }

  for (i in seq_along(row_starts)) {
    row_i <- row_starts[[i]]
    nrows_i <- row_counts[[i]]
    blk_df <- terra::readValues(
      r_in,
      row = row_i,
      nrows = nrows_i,
      dataframe = TRUE
    )
    n_cells <- nrow(blk_df)

    # Identify completely NA pixels or pixels outside AOI mask
    in_mask <- if (!is.null(r_mask)) {
      !is.na(terra::readValues(r_mask, row = row_i, nrows = nrows_i))
    } else {
      rep(TRUE, n_cells)
    }
    all_na <- rowSums(!is.na(blk_df[, raw_req_preds, drop = FALSE])) == 0L
    valid_idx <- which(in_mask & !all_na)

    prob_mat <- matrix(NA_real_, nrow = n_cells, ncol = k)
    ba_mat <- matrix(NA_real_, nrow = n_cells, ncol = k)
    width_mat <- matrix(NA_real_, nrow = n_cells, ncol = k)
    struct_mat <- if (write_struct) {
      matrix(NA_real_, nrow = n_cells, ncol = length(struct_names))
    } else {
      NULL
    }
    func_mat <- if (write_func) {
      matrix(NA_real_, nrow = n_cells, ncol = length(func_names))
    } else {
      NULL
    }
    shrub_prob_mat <- if (write_shrub) {
      matrix(NA_real_, nrow = n_cells, ncol = length(shrub_ids))
    } else {
      NULL
    }
    shrub_cov_mat <- if (write_shrub) {
      matrix(NA_real_, nrow = n_cells, ncol = length(shrub_ids))
    } else {
      NULL
    }
    inv_prob_mat <- if (write_inv) {
      matrix(NA_real_, nrow = n_cells, ncol = length(inv_ids))
    } else {
      NULL
    }
    inv_cov_mat <- if (write_inv) {
      matrix(NA_real_, nrow = n_cells, ncol = length(inv_ids))
    } else {
      NULL
    }

    comm_mat <- matrix(NA_real_, nrow = n_cells, ncol = 4L)
    sp_prob_mat <- if (do_smooth) {
      matrix(NA_real_, nrow = n_cells, ncol = k)
    } else {
      NULL
    }
    fmask_vec <- if (do_smooth) rep(NA_real_, n_cells) else NULL

    if (length(valid_idx) > 0L) {
      valid_df <- blk_df[valid_idx, , drop = FALSE]
      if (needs_eco) {
        cell_offset <- (row_i - 1L) * total_cols
        valid_cells <- cell_offset + valid_idx
        valid_df$lon_deg <- as.numeric(tile_ll[valid_cells, 1])
        valid_df$lat_deg <- as.numeric(tile_ll[valid_cells, 2])
        valid_df <- compute_ecological_features(valid_df)
      }
      if (!is.null(lidar_height_model)) {
        valid_df$pred_lidar_rh98_30m <- predict_lidar_height_df(
          lidar_height_model,
          valid_df,
          hydrated = hydrated_lidar,
          num_threads = num_threads
        )
      }
      func_preds <- if (write_func) {
        purrr::imap(functional_cover_models, function(fm, nm) {
          fp <- predict_structural_ensemble_df(
            fm,
            valid_df,
            hydrated = hydrated_func[[nm]],
            num_threads = num_threads
          )
          valid_df[[paste0("pred_", nm)]] <<- fp$.pred
          fp
        })
      } else {
        NULL
      }

      cov_pred <- if (!is.null(cover_tree_model)) {
        predict_structural_ensemble_df(
          cover_tree_model,
          valid_df,
          hydrated = hydrated_cov,
          num_threads = num_threads
        )
      } else {
        NULL
      }
      hgt_pred <- if (!is.null(canopy_height_model)) {
        predict_structural_ensemble_df(
          canopy_height_model,
          valid_df,
          hydrated = hydrated_hgt,
          num_threads = num_threads
        )
      } else {
        NULL
      }

      tot_ba_res <- if (!is.null(total_ba_model)) {
        predict_total_tree_ba_df(
          total_ba_model,
          valid_df,
          hydrated = hydrated_tot_ba,
          return_components = TRUE,
          num_threads = num_threads
        )
      } else {
        NULL
      }
      tot_ba_direct <- if (!is.null(tot_ba_res)) tot_ba_res$total_ba else NULL

      if (is_comp_ba && !is.null(tot_ba_res)) {
        for (g in seq_len(k)) {
          prob_mat[valid_idx, g] <- predict_tree_presence_group_df(
            group_models[[g]],
            valid_df,
            hydrated = hydrated_list[[g]],
            num_threads = num_threads
          )
        }
        comp_res <- predict_compositional_ba_shares_df(
          group_models = group_models,
          new_df = valid_df,
          prob_matrix = prob_mat[valid_idx, , drop = FALSE],
          total_ba_vec = tot_ba_res$total_ba,
          total_ba_cond_vec = tot_ba_res$total_ba_cond,
          cover_tree_vec = if (!is.null(cov_pred)) cov_pred$.pred else NULL,
          canopy_height_vec = if (!is.null(hgt_pred)) hgt_pred$.pred else NULL,
          hydrated_list = hydrated_list,
          compute_intervals = isTRUE(compute_species_intervals),
          num_threads = num_threads
        )
        ba_mat[valid_idx, ] <- comp_res$ba_expected_mat
        width_mat[valid_idx, ] <- comp_res$width_mat
      } else {
        for (g in seq_len(k)) {
          pr_g <- predict_tree_hurdle_group_df(
            group_models[[g]],
            valid_df,
            hydrated = hydrated_list[[g]],
            compute_intervals = isTRUE(compute_species_intervals),
            num_threads = num_threads
          )
          prob_mat[valid_idx, g] <- pr_g$.pred_prob
          ba_mat[valid_idx, g] <- pr_g$.pred_ba_expected
          width_mat[valid_idx, g] <- pr_g$.pred_ba_width
        }
      }

      p_sub <- prob_mat[valid_idx, , drop = FALSE]
      b_sub <- ba_mat[valid_idx, , drop = FALSE]
      w_sub <- width_mat[valid_idx, , drop = FALSE]

      max_p <- apply(p_sub, 1L, max)
      tot_ba_sum <- rowSums(b_sub)

      # Sharp 30 m physical water / bare-rock / snow + NLCD urban/developed gate
      is_wb <- if (has_wb_bands) {
        nd_v <- as.numeric(valid_df$ls_ndvi)
        gr_v <- as.numeric(valid_df$ls_green)
        sw_v <- as.numeric(valid_df$ls_swir1)
        mndwi <- (gr_v - sw_v) / pmax(gr_v + sw_v, 1e-6)
        (!is.na(nd_v) & nd_v < 0.14) | (!is.na(mndwi) & mndwi > 0.05)
      } else {
        rep(FALSE, length(valid_idx))
      }
      is_dev <- if (has_dev_bands) {
        is_developed_pixel(
          valid_df,
          classes = developed_classes,
          min_impervious_pct = developed_impervious_thresh
        )
      } else {
        rep(FALSE, length(valid_idx))
      }
      is_nonveg <- is_wb | is_dev

      p_forest <- if (!is.null(forest_mask_model)) {
        pf <- predict_forest_mask_df(
          forest_mask_model,
          valid_df,
          hydrated = hydrated_fmask,
          num_threads = num_threads
        )
        ifelse(is_nonveg, 0.0, pf)
      } else {
        NULL
      }

      sp_p_sub <- p_sub
      if (!is.null(community_meta_model)) {
        meta_blk <- tibble::tibble(
          meta_max_prob = max_p,
          meta_sum_ba = tot_ba_sum
        )
        for (g in seq_len(k)) {
          meta_blk[[paste0("meta_prob_", group_ids[[g]])]] <- p_sub[, g]
          meta_blk[[paste0("meta_ba_", group_ids[[g]])]] <- b_sub[, g]
        }
        if (!is.null(tot_ba_direct)) {
          meta_blk$meta_total_ba <- tot_ba_direct
        }
        if (!is.null(cov_pred)) {
          meta_blk$meta_cover_tree <- cov_pred$.pred
        }
        if (!is.null(hgt_pred)) {
          meta_blk$meta_canopy_height <- hgt_pred$.pred
        }
        for (ac in community_meta_model$anchor_cols) {
          meta_blk[[ac]] <- valid_df[[ac]]
        }
        m_pr <- predict_community_meta_df(
          community_meta_model,
          meta_blk,
          hydrated = hydrated_meta,
          num_threads = num_threads
        )
        dom_id <- unname(id_map[m_pr$pred_dominant_group])
        dom_prob <- m_pr$pred_dominant_prob
        if (all(group_ids %in% colnames(m_pr$prob_matrix))) {
          sp_p_sub <- m_pr$prob_matrix[, group_ids, drop = FALSE]
        }
      } else {
        top_idx <- max.col(b_sub, ties.method = "first")
        dom_id <- ifelse(max_p < non_forest_prob_thresh, 0L, canon_ids[top_idx])
        dom_prob <- ifelse(
          dom_id == 0L,
          1 - max_p,
          p_sub[cbind(seq_along(valid_idx), top_idx)]
        )
      }

      # Apply sharp 30 m forest/non-forest + water/barren/developed ONE-WAY gate
      # When community_meta_model is forest_only, forest_mask_model + nonveg gate
      # solely own the forest/non-forest boundary while meta owns P(species | forest).
      is_decoupled <- !is.null(community_meta_model) &&
        isTRUE(community_meta_model$forest_only)
      if (!is.null(p_forest)) {
        is_for <- !is_nonveg & (dom_id != 0L) & (p_forest >= fmask_thresh)
        dom_id[!is_for] <- 0L
        dom_prob[!is_for] <- ifelse(
          is_nonveg[!is_for],
          1.0,
          if (is_decoupled) {
            1 - p_forest[!is_for]
          } else {
            pmax(1 - p_forest[!is_for], dom_prob[!is_for])
          }
        )
      } else {
        is_for <- !is_nonveg & (dom_id != 0L)
        dom_id[!is_for] <- 0L
        dom_prob[is_nonveg] <- 1.0
      }

      # Continuous structure & BA rasters are gated ONLY by the physical
      # water/barren/developed gate (`is_nonveg`) and their own P(Y > 0) hurdle
      # probabilities, preserving nonzero cover, height, and BA in sparse 1%-9%
      # woodlands while reserving the >=10% `forest_mask_model` strictly for
      # categorical `dominant_group_id = 0`.
      if (write_struct) {
        s_col <- 1L
        if (!is.null(cov_pred)) {
          cov_v <- ifelse(is_nonveg, 0.0, cov_pred$.pred)
          struct_mat[valid_idx, s_col] <- cov_v
          struct_mat[valid_idx, s_col + 1L] <- ifelse(
            is_nonveg,
            0.0,
            cov_pred$.pred_width
          )
          s_col <- s_col + 2L
        }
        if (!is.null(hgt_pred)) {
          hgt_v <- ifelse(is_nonveg, 0.0, hgt_pred$.pred)
          struct_mat[valid_idx, s_col] <- hgt_v
          struct_mat[valid_idx, s_col + 1L] <- ifelse(
            is_nonveg,
            0.0,
            hgt_pred$.pred_width
          )
        }
      }
      if (write_func && !is.null(func_preds)) {
        f_col <- 1L
        for (nm in func_ids) {
          fp <- func_preds[[nm]]
          func_mat[valid_idx, f_col] <- ifelse(is_nonveg, 0.0, fp$.pred)
          func_mat[valid_idx, f_col + 1L] <- ifelse(
            is_nonveg,
            0.0,
            fp$.pred_width
          )
          f_col <- f_col + 2L
        }
      }
      if (write_shrub) {
        for (sg in seq_along(shrub_ids)) {
          sp_pr <- predict_structural_ensemble_df(
            shrub_group_models[[sg]],
            valid_df,
            hydrated = hydrated_shrub[[sg]],
            compute_intervals = FALSE,
            return_prob = TRUE,
            num_threads = num_threads
          )
          shrub_prob_mat[valid_idx, sg] <- ifelse(
            is_nonveg,
            0.0,
            sp_pr$.pred_prob
          )
          shrub_cov_mat[valid_idx, sg] <- ifelse(is_nonveg, 0.0, sp_pr$.pred)
        }
      }
      if (write_inv) {
        for (ig in seq_along(inv_ids)) {
          ip_pr <- predict_structural_ensemble_df(
            invasive_group_models[[ig]],
            valid_df,
            hydrated = hydrated_inv[[ig]],
            compute_intervals = FALSE,
            return_prob = TRUE,
            num_threads = num_threads
          )
          inv_prob_mat[valid_idx, ig] <- ifelse(
            is_nonveg,
            0.0,
            ip_pr$.pred_prob
          )
          inv_cov_mat[valid_idx, ig] <- ifelse(is_nonveg, 0.0, ip_pr$.pred)
        }
      }

      if (!is.null(tot_ba_direct)) {
        tot_ba_final <- ifelse(is_nonveg, 0.0, tot_ba_direct)
        scale_vec <- ifelse(
          is_nonveg | tot_ba_sum <= 0,
          0.0,
          tot_ba_final / tot_ba_sum
        )
        ba_mat[valid_idx, ] <- b_sub * scale_vec
      } else {
        tot_ba_final <- ifelse(is_nonveg, 0.0, tot_ba_sum)
        ba_mat[valid_idx, ] <- ifelse(is_nonveg, 0.0, b_sub)
      }
      mean_w <- if (isTRUE(compute_species_intervals)) {
        rowMeans(w_sub)
      } else {
        rep(NA_real_, length(valid_idx))
      }

      comm_mat[valid_idx, 1L] <- dom_id
      comm_mat[valid_idx, 2L] <- dom_prob
      comm_mat[valid_idx, 3L] <- tot_ba_final
      comm_mat[valid_idx, 4L] <- mean_w

      if (do_smooth) {
        fmask_vec[valid_idx] <- as.numeric(is_for)
        sp_masked <- sp_p_sub
        sp_masked[!is_for, ] <- NA_real_
        sp_prob_mat[valid_idx, ] <- sp_masked
      }
    }

    terra::writeValues(r_prob, prob_mat, start = row_i, nrows = nrows_i)
    terra::writeValues(r_ba, ba_mat, start = row_i, nrows = nrows_i)
    terra::writeValues(r_comm, comm_mat, start = row_i, nrows = nrows_i)
    if (write_struct) {
      terra::writeValues(r_struct, struct_mat, start = row_i, nrows = nrows_i)
    }
    if (write_func) {
      terra::writeValues(r_func, func_mat, start = row_i, nrows = nrows_i)
    }
    if (write_shrub) {
      terra::writeValues(
        r_shrub_prob,
        shrub_prob_mat,
        start = row_i,
        nrows = nrows_i
      )
      terra::writeValues(
        r_shrub_cov,
        shrub_cov_mat,
        start = row_i,
        nrows = nrows_i
      )
    }
    if (write_inv) {
      terra::writeValues(
        r_inv_prob,
        inv_prob_mat,
        start = row_i,
        nrows = nrows_i
      )
      terra::writeValues(
        r_inv_cov,
        inv_cov_mat,
        start = row_i,
        nrows = nrows_i
      )
    }
    if (do_smooth) {
      terra::writeValues(r_sp_prob, sp_prob_mat, start = row_i, nrows = nrows_i)
      terra::writeValues(r_fmask, fmask_vec, start = row_i, nrows = nrows_i)
    }
  }

  terra::writeStop(r_prob)
  terra::writeStop(r_ba)
  terra::writeStop(r_comm)
  if (write_struct) {
    terra::writeStop(r_struct)
  }
  if (write_func) {
    terra::writeStop(r_func)
  }
  if (write_shrub) {
    terra::writeStop(r_shrub_prob)
    terra::writeStop(r_shrub_cov)
  }
  if (write_inv) {
    terra::writeStop(r_inv_prob)
    terra::writeStop(r_inv_cov)
  }
  if (do_smooth) {
    terra::writeStop(r_sp_prob)
    terra::writeStop(r_fmask)

    # 3x3 Gaussian probability smoothing strictly inside the sharp 30 m forest mask
    r_fm <- terra::rast(tmp_fmask)
    r_sp <- terra::rast(tmp_sp_prob)
    r_cm <- terra::rast(tmp_comm)
    w_g <- matrix(c(1, 2, 1, 2, 4, 2, 1, 2, 1), nrow = 3L, ncol = 3L)
    r_is_for <- terra::ifel(r_fm == 1, 1, NA)
    w_denom <- terra::focal(r_is_for, w = w_g, fun = "sum", na.rm = TRUE)

    sm_layers <- lapply(seq_len(k), function(g) {
      sm <- terra::focal(r_sp[[g]], w = w_g, fun = "sum", na.rm = TRUE) /
        w_denom
      terra::ifel(r_fm == 1, sm, NA)
    })
    r_sm <- terra::rast(sm_layers)
    sm_mat <- terra::values(r_sm, mat = TRUE)
    fm_vals <- terra::values(r_fm, mat = FALSE)
    for_px <- which(!is.na(fm_vals) & fm_vals == 1)

    if (length(for_px) > 0L) {
      p_for_m <- sm_mat[for_px, , drop = FALSE]
      scores_m <- p_for_m
      if (
        !is.null(community_meta_model) &&
          isTRUE(community_meta_model$prior_adjust_alpha > 0) &&
          all(group_ids %in% names(community_meta_model$class_priors))
      ) {
        pr_v <- community_meta_model$class_priors[
          group_ids
        ]^community_meta_model$prior_adjust_alpha
        scores_m <- sweep(scores_m, 2L, pr_v, "/")
      }
      scores_m[!is.finite(scores_m)] <- -1
      top_i <- max.col(scores_m, ties.method = "first")
      new_id <- terra::values(r_cm[[1]], mat = FALSE)
      new_pr <- terra::values(r_cm[[2]], mat = FALSE)
      new_id[for_px] <- canon_ids[top_i]
      new_pr[for_px] <- p_for_m[cbind(seq_along(for_px), top_i)]

      r_cm_out <- r_cm
      terra::values(r_cm_out[[1]]) <- new_id
      terra::values(r_cm_out[[2]]) <- new_pr
      tmp_comm_sm <- file.path(tmp_dir, "comm_sm.tif")
      terra::writeRaster(
        r_cm_out,
        filename = tmp_comm_sm,
        datatype = "FLT4S",
        overwrite = TRUE
      )
      tmp_comm <- tmp_comm_sm
    }
  }

  tag_suffix <- if (!is.null(file_tag) && nzchar(as.character(file_tag))) {
    paste0("_", gsub("[^A-Za-z0-9_-]+", "_", as.character(file_tag)))
  } else {
    ""
  }
  out_prob <- file.path(
    out_dir,
    sprintf("tree_presence_prob_%d%s.tif", year, tag_suffix)
  )
  out_ba <- file.path(
    out_dir,
    sprintf("tree_expected_ba_%d%s.tif", year, tag_suffix)
  )
  out_comm <- file.path(
    out_dir,
    sprintf("tree_community_%d%s.tif", year, tag_suffix)
  )
  out_qml <- file.path(
    out_dir,
    sprintf("tree_community_%d%s.qml", year, tag_suffix)
  )
  out_struct <- file.path(
    out_dir,
    sprintf("forest_structure_%d%s.tif", year, tag_suffix)
  )
  out_func <- file.path(
    out_dir,
    sprintf("functional_cover_%d%s.tif", year, tag_suffix)
  )
  out_shrub_prob <- file.path(
    out_dir,
    sprintf("shrub_presence_prob_%d%s.tif", year, tag_suffix)
  )
  out_shrub_cov <- file.path(
    out_dir,
    sprintf("shrub_expected_cover_%d%s.tif", year, tag_suffix)
  )
  out_shrub_lu <- file.path(out_dir, "shrub_group_lookup.csv")
  out_inv_prob <- file.path(
    out_dir,
    sprintf("invasive_presence_prob_%d%s.tif", year, tag_suffix)
  )
  out_inv_cov <- file.path(
    out_dir,
    sprintf("invasive_expected_cover_%d%s.tif", year, tag_suffix)
  )
  out_inv_lu <- file.path(out_dir, "invasive_group_lookup.csv")
  out_lu <- file.path(out_dir, "tree_group_lookup.csv")

  write_cog <- function(src, dst) {
    write_zstd_cog(src, dst)
    assert_grid_aligned(terra::rast(dst), r_tpl, check_extent = TRUE)
  }

  write_cog(tmp_prob, out_prob)
  write_cog(tmp_ba, out_ba)
  write_cog(tmp_comm, out_comm)
  if (write_struct) {
    write_cog(tmp_struct, out_struct)
  }
  if (write_func) {
    write_cog(tmp_func, out_func)
  }
  if (write_shrub) {
    write_cog(tmp_shrub_prob, out_shrub_prob)
    write_cog(tmp_shrub_cov, out_shrub_cov)
    sh_lu <- tibble::tibble(
      band_index = seq_along(shrub_ids),
      group_id = shrub_ids
    )
    if (!is.null(shrub_group_defs) && is.data.frame(shrub_group_defs)) {
      s_cols <- intersect(
        c("group_id", "canonical_id", "group_label", "color"),
        names(shrub_group_defs)
      )
      sh_lu <- dplyr::left_join(
        sh_lu,
        shrub_group_defs[, s_cols, drop = FALSE],
        by = "group_id"
      )
    }
    utils::write.csv(sh_lu, out_shrub_lu, row.names = FALSE)
  }
  if (write_inv) {
    write_cog(tmp_inv_prob, out_inv_prob)
    write_cog(tmp_inv_cov, out_inv_cov)
    iv_lu <- tibble::tibble(
      band_index = seq_along(inv_ids),
      group_id = inv_ids
    )
    if (!is.null(invasive_group_defs) && is.data.frame(invasive_group_defs)) {
      i_cols <- intersect(
        c("group_id", "canonical_id", "group_label", "color"),
        names(invasive_group_defs)
      )
      iv_lu <- dplyr::left_join(
        iv_lu,
        invasive_group_defs[, i_cols, drop = FALSE],
        by = "group_id"
      )
    }
    utils::write.csv(iv_lu, out_inv_lu, row.names = FALSE)
  }

  def_cols <- intersect(
    c("group_id", "group_label", "color"),
    names(group_defs)
  )
  lu_df <- dplyr::bind_rows(
    tibble::tibble(
      dominant_group_id = 0L,
      group_id = "non_forest",
      group_label = "Non-forest / no dominant tree group",
      color = "#e5e7eb"
    ),
    tibble::tibble(
      dominant_group_id = canon_ids,
      group_id = group_ids
    ) |>
      dplyr::left_join(
        group_defs[, def_cols, drop = FALSE],
        by = "group_id"
      )
  ) |>
    dplyr::arrange(.data$dominant_group_id)
  if (!("color" %in% names(lu_df))) {
    lu_df$color <- ifelse(lu_df$dominant_group_id == 0L, "#e5e7eb", "#2d6a4f")
  }
  utils::write.csv(lu_df, out_lu, row.names = FALSE)
  write_community_qml(lu_df, out_qml)

  out_paths <- c(
    presence_prob = out_prob,
    expected_ba = out_ba,
    community = out_comm,
    community_qml = out_qml,
    lookup_csv = out_lu
  )
  if (write_struct) {
    out_paths <- c(out_paths, structure = out_struct)
  }
  if (write_func) {
    out_paths <- c(out_paths, functional_cover = out_func)
  }
  if (write_shrub) {
    out_paths <- c(
      out_paths,
      shrub_presence_prob = out_shrub_prob,
      shrub_expected_cover = out_shrub_cov,
      shrub_lookup_csv = out_shrub_lu
    )
  }
  if (write_inv) {
    out_paths <- c(
      out_paths,
      invasive_presence_prob = out_inv_prob,
      invasive_expected_cover = out_inv_cov,
      invasive_lookup_csv = out_inv_lu
    )
  }
  out_paths
}
