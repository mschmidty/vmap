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
    "purrr",
    "ranger",
    "recipes",
    "rsample",
    "rstac",
    "sf",
    "spatialsample",
    "terra",
    "tidyr",
    "yaml"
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
  )
)
