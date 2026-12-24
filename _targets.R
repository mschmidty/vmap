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
    "rstac",
    "sf",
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

tar_source("R")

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

  # Covariate ingestion smoke test: 2024 Landsat C2 L2 composite on 9x9 km box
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
  )
)
