library(targets)

cfg <- yaml::read_yaml("config/default.yml")

tar_option_set(
  packages = c(
    "DBI",
    "RSQLite",
    "dplyr",
    "exactextractr",
    "gdalcubes",
    "httr2",
    "jsonlite",
    "lightgbm",
    "purrr",
    "ranger",
    "recipes",
    "rsample",
    "rstac",
    "sf",
    "spatialsample",
    "terra",
    "tidyr",
    "xgboost",
    "yaml",
    "yardstick"
  ),
  seed = cfg$seed,
  format = "qs"
)

if (!is.null(cfg$terra$tempdir)) {
  terra::terraOptions(
    memfrac = cfg$terra$memfrac,
    tempdir = cfg$terra$tempdir
  )
} else {
  terra::terraOptions(memfrac = cfg$terra$memfrac)
}

terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")

tar_source("R")

predictor_cols <- c(
  "ls_blue",
  "ls_green",
  "ls_red",
  "ls_nir",
  "ls_swir1",
  "ls_swir2",
  "ls_ndvi",
  "ls_nbr",
  "ls_ndmi",
  "ls_evi",
  "elev_m",
  "slope_deg",
  "northness",
  "eastness",
  "tpi_m",
  "prism_ppt",
  "prism_tmean",
  "prism_tmin",
  "prism_tmax",
  "prism_vpdmax",
  "soil_clay",
  "soil_sand",
  "soil_soc",
  "soil_phh2o",
  "soil_bdod",
  "mtbs_burned_ever",
  "mtbs_burned_10yr",
  "mtbs_n_fires_prior",
  "mtbs_years_since_fire"
)

tree_predictor_cols <- c(
  predictor_cols,
  "hli",
  "ls_spring_blue",
  "ls_spring_green",
  "ls_spring_red",
  "ls_spring_nir",
  "ls_spring_swir1",
  "ls_spring_swir2",
  "ls_spring_ndvi",
  "ls_spring_nbr",
  "ls_spring_ndmi",
  "ls_spring_evi",
  "ls_fall_blue",
  "ls_fall_green",
  "ls_fall_red",
  "ls_fall_nir",
  "ls_fall_swir1",
  "ls_fall_swir2",
  "ls_fall_ndvi",
  "ls_fall_nbr",
  "ls_fall_ndmi",
  "ls_fall_evi",
  "ls_winter_blue",
  "ls_winter_green",
  "ls_winter_red",
  "ls_winter_nir",
  "ls_winter_swir1",
  "ls_winter_swir2",
  "ls_winter_ndvi",
  "ls_winter_nbr",
  "ls_winter_ndmi",
  "ls_winter_evi",
  "ls_d_ndvi_sum_fall",
  "ls_d_ndvi_sum_spr",
  "ls_d_ndmi_sum_fall",
  "ls_d_ndvi_sum_win",
  "prism_ppt_winter",
  "prism_ppt_spring",
  "prism_ppt_summer",
  "prism_ppt_fall",
  "prism_ppt_winter_frac",
  "prism_tmin_jan",
  "prism_tmax_jul",
  "prism_temp_range",
  "prism_vpdmax_summer"
)

list(
  tar_target(config_file, "config/default.yml", format = "file"),
  tar_target(config, yaml::read_yaml(config_file)),

  # Pilot region: Southern Rockies EPA Level III ecoregion (US_L3CODE == "21")
  tar_target(
    pilot_aoi,
    fetch_ecoregion_aoi(
      l3_codes = config$study_area$pilot_ecoregion$code,
      source_url = config$study_area$epa_l3_url,
      crs = config$grid$crs
    )
  ),
  tar_target(
    pilot_grid_spec,
    {
      grid <- make_template_grid(
        bbox = sf::st_bbox(pilot_aoi),
        crs = config$grid$crs,
        res = config$grid$resolution,
        origin = unlist(config$grid$origin)
      )
      list(
        bbox = as.vector(terra::ext(grid)),
        crs = config$grid$crs,
        resolution = terra::res(grid),
        origin = terra::origin(grid),
        nrow = terra::nrow(grid),
        ncol = terra::ncol(grid)
      )
    }
  ),
  tar_target(
    smoke_grid_spec,
    {
      grid <- make_template_grid(
        bbox = config$study_area$smoke_bbox,
        crs = config$grid$crs,
        res = config$grid$resolution,
        origin = unlist(config$grid$origin)
      )
      list(
        bbox = as.vector(terra::ext(grid)),
        crs = config$grid$crs,
        resolution = terra::res(grid),
        origin = terra::origin(grid),
        nrow = terra::nrow(grid),
        ncol = terra::ncol(grid)
      )
    }
  ),

  # Plot / training data ingestion
  tar_target(
    aim_plots,
    fetch_aim_plots(
      aoi = pilot_aoi,
      terradat_url = config$data_sources$blm_aim$terradat_url,
      min_year = config$temporal$plot_min_year,
      crs = config$grid$crs
    )
  ),
  tar_target(
    aim_species,
    fetch_aim_species(
      primary_keys = aim_plots$source_plot_id,
      aoi = pilot_aoi,
      species_url = config$data_sources$blm_aim$species_url,
      min_year = config$temporal$plot_min_year
    )
  ),
  tar_target(
    neon_data,
    fetch_neon_plots(
      sites = config$study_area$pilot_ecoregion$neon_sites,
      aoi = pilot_aoi,
      api_base = config$data_sources$neon$api_base,
      woody_product = config$data_sources$neon$woody_product,
      min_year = config$temporal$plot_min_year,
      crs = config$grid$crs
    )
  ),
  tar_target(
    fia_db_paths,
    download_fia_sqlite(
      states = config$study_area$pilot_ecoregion$states,
      raw_dir = config$data_sources$fia$raw_dir,
      datamart_base = config$data_sources$fia$datamart_base
    ),
    format = "file"
  ),
  tar_target(
    fia_data,
    extract_fia_sqlite(
      db_paths = fia_db_paths,
      aoi = pilot_aoi,
      min_year = config$temporal$plot_min_year,
      crs = config$grid$crs,
      ft2_ac_to_m2_ha = config$targets$species_basal_area$fia_ft2_ac_to_m2_ha
    )
  ),
  tar_target(
    harmonized_plots,
    harmonize_plots(
      plot_list = list(aim_plots, neon_data$plots, fia_data$plots),
      species_list = list(aim_species, neon_data$species, fia_data$species),
      aoi = pilot_aoi,
      crs = config$grid$crs
    )
  ),

  # Raster covariate smoke tests on 9x9 km tile (aligned EPSG:5070 30m COGs)
  tar_target(
    landsat_smoke_2024,
    build_landsat_composite(
      template_grid = make_template_grid(
        bbox = smoke_grid_spec$bbox,
        crs = smoke_grid_spec$crs,
        res = smoke_grid_spec$resolution[[1]],
        origin = smoke_grid_spec$origin
      ),
      year = config$temporal$prediction_year,
      out_path = sprintf(
        "outputs/covariates/landsat_smoke_%d.tif",
        config$temporal$prediction_year
      ),
      start_mmdd = config$temporal$landsat_season$start_mmdd,
      end_mmdd = config$temporal$landsat_season$end_mmdd,
      max_cloud_cover = config$temporal$landsat_season$max_cloud_cover,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    dem_smoke_3dep,
    build_3dep_derivatives(
      template_grid = make_template_grid(
        bbox = smoke_grid_spec$bbox,
        crs = smoke_grid_spec$crs,
        res = smoke_grid_spec$resolution[[1]],
        origin = smoke_grid_spec$origin
      ),
      out_path = "outputs/covariates/dem_smoke_3dep.tif",
      stac_url = config$data_sources$dem_3dep$stac_url,
      collection = config$data_sources$dem_3dep$collection,
      gsd = config$data_sources$dem_3dep$gsd
    ),
    format = "file"
  ),

  # Plot-year covariate extraction (pilot recent window for fast iteration)
  tar_target(
    pilot_model_plots,
    harmonized_plots$plots |>
      dplyr::filter(
        .data$obs_year >= config$temporal$landsat_extract_min_year
      )
  ),
  tar_target(
    mtbs_perims,
    fetch_mtbs_perimeters(
      aoi = pilot_aoi,
      source_url = config$data_sources$mtbs$perimeters_url,
      crs = config$grid$crs
    )
  ),
  tar_target(
    cov_mtbs,
    extract_mtbs_at_plots(pilot_model_plots, mtbs_perims)
  ),
  tar_target(
    cov_soilgrids,
    extract_soilgrids_at_plots(
      pilot_model_plots,
      props = unlist(config$data_sources$soilgrids$props),
      depth = config$data_sources$soilgrids$depth,
      wcs_url = config$data_sources$soilgrids$wcs_url
    )
  ),
  tar_target(
    cov_3dep,
    extract_3dep_at_plots(
      pilot_model_plots,
      stac_url = config$data_sources$dem_3dep$stac_url,
      collection = config$data_sources$dem_3dep$collection,
      gsd = config$data_sources$dem_3dep$gsd
    )
  ),
  tar_target(
    cov_prism,
    extract_prism_at_plots(
      pilot_model_plots,
      vars = unlist(config$data_sources$prism$vars),
      res = config$data_sources$prism$resolution,
      api_base = config$data_sources$prism$api_base
    )
  ),
  tar_target(
    cov_landsat,
    extract_landsat_points_stac(
      pilot_model_plots,
      start_mmdd = config$temporal$landsat_season$start_mmdd,
      end_mmdd = config$temporal$landsat_season$end_mmdd,
      max_cloud_cover = config$temporal$landsat_season$max_cloud_cover,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  ),
  tar_target(
    training_table,
    assemble_training_table(
      pilot_model_plots,
      list(cov_landsat, cov_3dep, cov_prism, cov_soilgrids, cov_mtbs)
    )
  ),

  # Spatial block CV (grouped by plot_id) + temporal holdout + baseline models
  tar_target(
    splits_canopy_cover,
    make_spatial_temporal_splits(
      training_table,
      target_col = "canopy_cover_pct",
      v = config$cv$v,
      default_block_size_m = config$cv$default_block_size_m,
      temporal_holdout_year = config$cv$temporal_holdout_year,
      grouping_col = config$cv$grouping_col,
      strata_col = config$cv$strata_col,
      seed = config$seed
    )
  ),
  tar_target(
    model_canopy_cover,
    fit_baseline_rf(
      splits_canopy_cover,
      target_col = "canopy_cover_pct",
      predictor_cols = predictor_cols,
      lower_bound = 0,
      upper_bound = 100,
      num_trees = 300L,
      seed = config$seed,
      num_threads = 8L
    )
  ),
  tar_target(
    splits_canopy_height,
    make_spatial_temporal_splits(
      training_table,
      target_col = "canopy_height_m",
      v = config$cv$v,
      default_block_size_m = config$cv$default_block_size_m,
      temporal_holdout_year = config$cv$temporal_holdout_year,
      grouping_col = config$cv$grouping_col,
      strata_col = config$cv$strata_col,
      seed = config$seed
    )
  ),
  tar_target(
    model_canopy_height,
    fit_baseline_rf(
      splits_canopy_height,
      target_col = "canopy_height_m",
      predictor_cols = predictor_cols,
      lower_bound = 0,
      upper_bound = NULL,
      num_trees = 300L,
      seed = config$seed,
      num_threads = 8L
    )
  ),

  # Harmonized tree canopy cover target (AIM FH_TreeCover + FIA LIVE_CANOPY_CVR_PCT)
  tar_target(
    splits_cover_tree,
    make_spatial_temporal_splits(
      training_table,
      target_col = "cover_tree_pct",
      v = config$cv$v,
      default_block_size_m = config$cv$default_block_size_m,
      temporal_holdout_year = config$cv$temporal_holdout_year,
      grouping_col = config$cv$grouping_col,
      strata_col = config$cv$strata_col,
      seed = config$seed
    )
  ),
  tar_target(
    model_cover_tree,
    fit_baseline_rf(
      splits_cover_tree,
      target_col = "cover_tree_pct",
      predictor_cols = predictor_cols,
      lower_bound = 0,
      upper_bound = 100,
      num_trees = 300L,
      seed = config$seed,
      num_threads = 8L
    )
  ),

  # Multi-season Landsat phenology (reuses cached summer cov_landsat) & seasonal PRISM
  tar_target(
    tree_pilot_plots,
    filter_fia_ownership(
      pilot_model_plots,
      fia_ownership_groups = unlist(config$tree_species$fia_ownership_groups)
    )
  ),
  tar_target(
    cov_landsat_spring,
    extract_landsat_points_stac(
      tree_pilot_plots,
      start_mmdd = config$temporal$landsat_seasons$spring$start_mmdd,
      end_mmdd = config$temporal$landsat_seasons$spring$end_mmdd,
      max_cloud_cover = config$temporal$landsat_seasons$spring$max_cloud_cover,
      max_scenes_per_tile = config$temporal$landsat_seasons$spring$max_scenes_per_tile,
      mask_snow = isTRUE(config$temporal$landsat_seasons$spring$mask_snow),
      prefix = "ls_spring_",
      fuzzed_buffer_m = config$tree_species$fuzzed_landsat_buffer_m,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  ),
  tar_target(
    cov_landsat_fall,
    extract_landsat_points_stac(
      tree_pilot_plots,
      start_mmdd = config$temporal$landsat_seasons$fall$start_mmdd,
      end_mmdd = config$temporal$landsat_seasons$fall$end_mmdd,
      max_cloud_cover = config$temporal$landsat_seasons$fall$max_cloud_cover,
      max_scenes_per_tile = config$temporal$landsat_seasons$fall$max_scenes_per_tile,
      mask_snow = isTRUE(config$temporal$landsat_seasons$fall$mask_snow),
      prefix = "ls_fall_",
      fuzzed_buffer_m = config$tree_species$fuzzed_landsat_buffer_m,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  ),
  tar_target(
    cov_landsat_winter,
    extract_landsat_points_stac(
      tree_pilot_plots,
      start_mmdd = config$temporal$landsat_seasons$winter$start_mmdd,
      end_mmdd = config$temporal$landsat_seasons$winter$end_mmdd,
      max_cloud_cover = config$temporal$landsat_seasons$winter$max_cloud_cover,
      max_scenes_per_tile = config$temporal$landsat_seasons$winter$max_scenes_per_tile,
      mask_snow = isTRUE(config$temporal$landsat_seasons$winter$mask_snow),
      prefix = "ls_winter_",
      fuzzed_buffer_m = config$tree_species$fuzzed_landsat_buffer_m,
      stac_url = config$data_sources$landsat$stac_url,
      collection = config$data_sources$landsat$collection
    )
  ),
  tar_target(
    cov_prism_seasonal,
    extract_prism_seasonal_at_plots(
      tree_pilot_plots,
      res = config$data_sources$prism$resolution,
      api_base = config$data_sources$prism$api_base
    )
  ),

  # Hybrid Western tree species-group targets & shared spatial block CV splits
  tar_target(
    tree_groups_config_file,
    config$tree_species$groups_config,
    format = "file"
  ),
  tar_target(
    tree_group_defs,
    load_tree_species_groups(tree_groups_config_file)
  ),
  tar_target(
    tree_group_targets,
    build_tree_group_targets(
      plots_sf = tree_pilot_plots,
      species_tbl = harmonized_plots$species,
      group_defs = tree_group_defs,
      min_plots_presence = config$tree_species$min_plots_presence,
      min_plots_ba = config$tree_species$min_plots_ba,
      aim_treed_nonhit_as_na = isTRUE(
        config$tree_species$aim_treed_nonhit_as_na
      )
    )
  ),
  tar_target(
    active_tree_groups,
    tree_group_targets$active_groups$group_id
  ),
  tar_target(
    tree_training_table,
    assemble_training_table(
      tree_pilot_plots,
      list(
        cov_landsat,
        cov_landsat_spring,
        cov_landsat_fall,
        cov_landsat_winter,
        cov_3dep,
        cov_prism,
        cov_prism_seasonal,
        cov_soilgrids,
        cov_mtbs,
        tree_group_targets$plot_targets
      ),
      use_fia_plot_topo = isTRUE(config$tree_species$use_fia_plot_topo)
    )
  ),
  tar_target(
    tree_shared_splits,
    make_spatial_temporal_splits(
      tree_training_table,
      target_col = NULL,
      v = config$cv$v,
      default_block_size_m = config$cv$default_block_size_m,
      temporal_holdout_year = config$cv$temporal_holdout_year,
      grouping_col = config$cv$grouping_col,
      strata_col = config$cv$strata_col,
      seed = config$seed
    )
  ),

  # Dynamically branched two-stage hurdle multi-model ensembles per tree group
  tar_target(
    tree_hurdle_models,
    fit_tree_hurdle_group(
      splits_obj = tree_shared_splits,
      group_id = active_tree_groups,
      predictor_cols = tree_predictor_cols,
      engines = unlist(config$tree_species$engines),
      ensemble_method = config$tree_species$ensemble_method,
      num_trees = as.integer(config$tree_species$num_trees),
      seed = config$seed,
      num_threads = 8L
    ),
    pattern = map(active_tree_groups),
    iteration = "list"
  ),
  tar_target(
    tree_community_eval,
    derive_community_predictions(
      group_models = tree_hurdle_models,
      non_forest_prob_thresh = config$tree_species$non_forest_prob_thresh
    )
  ),

  # 9x9 km smoke-tile 30m wall-to-wall tree species COG prediction
  tar_target(
    smoke_cov_stack_2024,
    build_covariate_stack_tile(
      template_grid = make_template_grid(
        bbox = smoke_grid_spec$bbox,
        crs = smoke_grid_spec$crs,
        res = smoke_grid_spec$resolution[[1]],
        origin = smoke_grid_spec$origin
      ),
      year = config$temporal$prediction_year,
      config = config,
      mtbs_perims = mtbs_perims,
      out_dir = sprintf(
        "outputs/covariates/smoke_%d",
        config$temporal$prediction_year
      ),
      summer_landsat_path = landsat_smoke_2024
    ),
    format = "file"
  ),
  tar_target(
    tree_smoke_prediction_2024,
    predict_tree_species_tile(
      cov_stack = smoke_cov_stack_2024,
      group_models = tree_hurdle_models,
      group_defs = tree_group_defs,
      year = config$temporal$prediction_year,
      out_dir = sprintf(
        "outputs/predictions/smoke_%d",
        config$temporal$prediction_year
      ),
      non_forest_prob_thresh = config$tree_species$non_forest_prob_thresh
    ),
    format = "file"
  )
)
