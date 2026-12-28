# Stage A: Decoupled data acquisition and incremental covariate staging pipeline
# Run via:
#   Rscript -e 'targets::tar_make(script = "_targets_data.R", store = "_targets_data")'
# Or selectively for one season/target, e.g.:
#   Rscript -e 'targets::tar_make(names = c("staged_cov_prism_seasonal", "staged_cov_landsat_fall"), script = "_targets_data.R", store = "_targets_data")'

library(targets)

cfg <- yaml::read_yaml("config/data.yml")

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
    "qs2",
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

terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
terra::setGDALconfig("GDAL_HTTP_MERGE_CONSECUTIVE_RANGES", "YES")
terra::setGDALconfig("GDAL_HTTP_MULTIPLEX", "YES")

tar_source("R")

list(
  tar_target(data_config_file, "config/data.yml", format = "file"),
  tar_target(data_config, yaml::read_yaml(data_config_file)),

  # Pilot AOI & grid specs
  tar_target(
    staged_pilot_aoi,
    stage_if_missing(
      file.path(data_config$processed_dir, "pilot_aoi.qs2"),
      function() {
        fetch_ecoregion_aoi(
          l3_codes = data_config$study_area$pilot_ecoregion$code,
          source_url = data_config$study_area$epa_l3_url,
          crs = data_config$grid$crs
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    smoke_grid_spec,
    {
      bbox <- data_config$study_area$smoke_tiles$niwot_subalpine %||%
        data_config$study_area$smoke_bbox
      grid <- make_template_grid(
        bbox = bbox,
        crs = data_config$grid$crs,
        res = data_config$grid$resolution,
        origin = unlist(data_config$grid$origin)
      )
      list(
        bbox = as.vector(terra::ext(grid)),
        crs = data_config$grid$crs,
        resolution = terra::res(grid),
        origin = terra::origin(grid),
        nrow = terra::nrow(grid),
        ncol = terra::ncol(grid)
      )
    }
  ),
  tar_target(
    smoke_tile_grid_specs,
    {
      tiles <- data_config$study_area$smoke_tiles
      if (is.null(tiles) || length(tiles) == 0L) {
        tiles <- list(niwot_subalpine = data_config$study_area$smoke_bbox)
      }
      purrr::imap(tiles, function(bbox, tile_id) {
        grid <- make_template_grid(
          bbox = bbox,
          crs = data_config$grid$crs,
          res = data_config$grid$resolution,
          origin = unlist(data_config$grid$origin)
        )
        list(
          tile_id = tile_id,
          bbox = as.vector(terra::ext(grid)),
          crs = data_config$grid$crs,
          resolution = terra::res(grid),
          origin = terra::origin(grid),
          nrow = terra::nrow(grid),
          ncol = terra::ncol(grid)
        )
      })
    }
  ),

  # Field plot acquisition (reuses staged files if present; buffer-keyed filenames)
  tar_target(
    aim_buffer_suffix,
    {
      buf_m <- as.numeric(data_config$study_area$aim_buffer_m %||% 0)
      if (is.finite(buf_m) && buf_m > 0) {
        sprintf("_buf%dkm", as.integer(round(buf_m / 1000)))
      } else {
        ""
      }
    }
  ),
  tar_target(
    aim_acquisition_aoi,
    {
      aoi <- stage_read(staged_pilot_aoi)
      buf_m <- as.numeric(data_config$study_area$aim_buffer_m %||% 0)
      if (is.finite(buf_m) && buf_m > 0) {
        sf::st_make_valid(sf::st_buffer(aoi, dist = buf_m))
      } else {
        aoi
      }
    }
  ),
  tar_target(
    staged_buffer_ecoregions,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("buffer_ecoregions%s.qs2", aim_buffer_suffix)
      ),
      function() {
        fetch_ecoregion_aoi(
          l3_codes = NULL,
          source_url = data_config$study_area$epa_l3_url,
          crs = data_config$grid$crs,
          filter_sf = aim_acquisition_aoi
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_aim_plots,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("aim_plots_terradat_lmf%s.qs2", aim_buffer_suffix)
      ),
      function() {
        td <- fetch_aim_plots(
          aoi = aim_acquisition_aoi,
          terradat_url = data_config$data_sources$blm_aim$terradat_url,
          min_year = data_config$temporal$plot_min_year,
          crs = data_config$grid$crs
        )
        lmf_u <- data_config$data_sources$blm_aim$lmf_url
        if (!is.null(lmf_u) && nzchar(lmf_u)) {
          lmf <- fetch_aim_plots(
            aoi = aim_acquisition_aoi,
            terradat_url = lmf_u,
            min_year = data_config$temporal$plot_min_year,
            crs = data_config$grid$crs
          )
          dplyr::bind_rows(td, lmf) |>
            dplyr::distinct(
              .data$source,
              .data$source_plot_id,
              .keep_all = TRUE
            )
        } else {
          td
        }
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_aim_species,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("aim_species_terradat_lmf%s.qs2", aim_buffer_suffix)
      ),
      function() {
        aim_p <- stage_read(staged_aim_plots)
        fetch_aim_species(
          primary_keys = aim_p$source_plot_id,
          aoi = aim_acquisition_aoi,
          species_url = data_config$data_sources$blm_aim$species_url,
          min_year = data_config$temporal$plot_min_year
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_aim_riparian,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("aim_riparian%s.qs2", aim_buffer_suffix)
      ),
      function() {
        fetch_aim_riparian_plots(
          aoi = aim_acquisition_aoi,
          riparian_url = data_config$data_sources$blm_aim$riparian_url,
          min_year = data_config$temporal$plot_min_year,
          crs = data_config$grid$crs
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_neon_data,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("neon_data%s.qs2", aim_buffer_suffix)
      ),
      function() {
        fetch_neon_plots(
          sites = unlist(data_config$study_area$pilot_ecoregion$neon_sites),
          aoi = aim_acquisition_aoi,
          api_base = data_config$data_sources$neon$api_base,
          woody_product = data_config$data_sources$neon$woody_product,
          min_year = data_config$temporal$plot_min_year,
          crs = data_config$grid$crs
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_neon_cover,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("neon_cover%s.qs2", aim_buffer_suffix)
      ),
      function() {
        fetch_neon_cover(
          sites = unlist(data_config$study_area$pilot_ecoregion$neon_sites),
          aoi = aim_acquisition_aoi,
          api_base = data_config$data_sources$neon$api_base,
          cover_product = data_config$data_sources$neon$cover_product,
          min_year = data_config$temporal$plot_min_year,
          crs = data_config$grid$crs
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    fia_db_paths,
    download_fia_sqlite(
      states = data_config$study_area$pilot_ecoregion$states,
      raw_dir = data_config$data_sources$fia$raw_dir,
      datamart_base = data_config$data_sources$fia$datamart_base
    ),
    format = "file"
  ),
  tar_target(
    staged_fia_data,
    stage_save(
      extract_fia_sqlite(
        db_paths = fia_db_paths,
        aoi = aim_acquisition_aoi,
        min_year = data_config$temporal$plot_min_year,
        crs = data_config$grid$crs,
        ft2_ac_to_m2_ha = data_config$data_sources$fia$ft2_ac_to_m2_ha
      ),
      file.path(
        data_config$processed_dir,
        sprintf("fia_data%s.qs2", aim_buffer_suffix)
      )
    ),
    format = "file"
  ),
  tar_target(
    staged_lfrdb_data,
    stage_if_missing(
      file.path(data_config$processed_dir, "lfrdb_data.qs2"),
      function() {
        fetch_lfrdb_plots(
          aoi = stage_read(staged_pilot_aoi),
          mtbs_perims = stage_read(staged_mtbs_perims),
          group_defs = load_tree_species_groups(
            data_config$data_sources$lfrdb$groups_config
          ),
          sw_url = data_config$data_sources$lfrdb$sw_url,
          min_year = data_config$data_sources$lfrdb$min_year,
          max_year = data_config$data_sources$lfrdb$max_year,
          min_tree_cover = data_config$data_sources$lfrdb$min_tree_cover,
          extract_year_floor = data_config$data_sources$lfrdb$extract_year_floor,
          crs = data_config$grid$crs,
          raw_dir = data_config$data_sources$lfrdb$raw_dir
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_harmonized_plots,
    {
      aim_p <- stage_read(staged_aim_plots)
      aim_s <- stage_read(staged_aim_species)
      rip_p <- stage_read(staged_aim_riparian)
      neon <- merge_neon_woody_and_cover(
        stage_read(staged_neon_data),
        stage_read(staged_neon_cover)
      )
      lfrdb <- stage_read(staged_lfrdb_data)
      fia <- stage_read(staged_fia_data)
      h <- harmonize_plots(
        plot_list = list(aim_p, rip_p, neon$plots, lfrdb$plots, fia$plots),
        species_list = list(aim_s, neon$species, lfrdb$species, fia$species),
        aoi = stage_read(staged_pilot_aoi),
        crs = data_config$grid$crs,
        ecoregions_sf = stage_read(staged_buffer_ecoregions)
      )
      stage_save(
        h,
        file.path(data_config$processed_dir, "harmonized_plots.qs2")
      )
    },
    format = "file"
  ),
  tar_target(
    extract_target_plots,
    stage_read(staged_harmonized_plots)$plots |>
      dplyr::filter(
        .data$obs_year >= data_config$temporal$landsat_extract_min_year
      )
  ),

  # Disturbance, soils, topography, & climate covariates (incremental by plot-year)
  tar_target(
    staged_mtbs_perims,
    stage_if_missing(
      file.path(
        data_config$processed_dir,
        sprintf("mtbs_perims%s.qs2", aim_buffer_suffix)
      ),
      function() {
        fetch_mtbs_perimeters(
          aoi = aim_acquisition_aoi,
          source_url = data_config$data_sources$mtbs$perimeters_url,
          crs = data_config$grid$crs
        )
      }
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_mtbs,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_mtbs.qs2"),
      extract_fn = extract_mtbs_at_plots,
      mtbs_perims = stage_read(staged_mtbs_perims)
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_soilgrids,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_soilgrids.qs2"),
      extract_fn = extract_soilgrids_at_plots,
      props = unlist(data_config$data_sources$soilgrids$props),
      depth = data_config$data_sources$soilgrids$depth,
      wcs_url = data_config$data_sources$soilgrids$wcs_url
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_3dep,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_3dep.qs2"),
      extract_fn = extract_3dep_at_plots,
      stac_url = data_config$data_sources$dem_3dep$stac_url,
      collection = data_config$data_sources$dem_3dep$collection,
      gsd = data_config$data_sources$dem_3dep$gsd
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_prism,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_prism.qs2"),
      extract_fn = extract_prism_at_plots,
      vars = unlist(data_config$data_sources$prism$vars),
      res = data_config$data_sources$prism$resolution,
      api_base = data_config$data_sources$prism$api_base
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_prism_seasonal,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_prism_seasonal.qs2"),
      extract_fn = extract_prism_seasonal_at_plots,
      res = data_config$data_sources$prism$resolution,
      api_base = data_config$data_sources$prism$api_base
    ),
    format = "file"
  ),

  # Per-season Landsat point extractions (each cached & incremental by plot-year)
  tar_target(
    staged_cov_landsat_summer,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_landsat_summer.qs2"),
      extract_fn = extract_landsat_points_stac,
      start_mmdd = data_config$temporal$landsat_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$summer$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$summer$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$summer$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$summer$mask_snow),
      prefix = "ls_",
      fuzzed_buffer_m = data_config$temporal$fuzzed_landsat_buffer_m,
      workers = as.integer(data_config$temporal$landsat_workers),
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_landsat_spring,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_landsat_spring.qs2"),
      extract_fn = extract_landsat_points_stac,
      start_mmdd = data_config$temporal$landsat_seasons$spring$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$spring$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$spring$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$spring$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$spring$mask_snow),
      prefix = "ls_spring_",
      fuzzed_buffer_m = data_config$temporal$fuzzed_landsat_buffer_m,
      workers = as.integer(data_config$temporal$landsat_workers),
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_landsat_fall,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_landsat_fall.qs2"),
      extract_fn = extract_landsat_points_stac,
      start_mmdd = data_config$temporal$landsat_seasons$fall$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$fall$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$fall$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$fall$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$fall$mask_snow),
      prefix = "ls_fall_",
      fuzzed_buffer_m = data_config$temporal$fuzzed_landsat_buffer_m,
      workers = as.integer(data_config$temporal$landsat_workers),
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_landsat_winter,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_landsat_winter.qs2"),
      extract_fn = extract_landsat_points_stac,
      start_mmdd = data_config$temporal$landsat_seasons$winter$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$winter$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$winter$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$winter$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$winter$mask_snow),
      prefix = "ls_winter_",
      fuzzed_buffer_m = data_config$temporal$fuzzed_landsat_buffer_m,
      workers = as.integer(data_config$temporal$landsat_workers),
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),

  # Sentinel-1 RTC (summer + winter SAR) & Sentinel-2 L2A (summer + fall Red-Edge)
  tar_target(
    staged_cov_s1_summer,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_s1_summer.qs2"),
      extract_fn = extract_s1_points_stac,
      start_mmdd = data_config$temporal$sentinel1_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$sentinel1_seasons$summer$end_mmdd,
      max_scenes_per_track = data_config$temporal$sentinel1_seasons$summer$max_scenes_per_track,
      buffer_m = data_config$temporal$sentinel1_seasons$summer$buffer_m,
      prefix = "s1_",
      workers = as.integer(data_config$temporal$sentinel_workers),
      stac_url = data_config$data_sources$sentinel1$stac_url,
      collection = data_config$data_sources$sentinel1$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_s1_winter,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_s1_winter.qs2"),
      extract_fn = extract_s1_points_stac,
      start_mmdd = data_config$temporal$sentinel1_seasons$winter$start_mmdd,
      end_mmdd = data_config$temporal$sentinel1_seasons$winter$end_mmdd,
      max_scenes_per_track = data_config$temporal$sentinel1_seasons$winter$max_scenes_per_track,
      buffer_m = data_config$temporal$sentinel1_seasons$winter$buffer_m,
      prefix = "s1_winter_",
      workers = as.integer(data_config$temporal$sentinel_workers),
      stac_url = data_config$data_sources$sentinel1$stac_url,
      collection = data_config$data_sources$sentinel1$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_s2_summer,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_s2_summer.qs2"),
      extract_fn = extract_s2_points_stac,
      start_mmdd = data_config$temporal$sentinel2_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$sentinel2_seasons$summer$end_mmdd,
      max_cloud_cover = data_config$temporal$sentinel2_seasons$summer$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$sentinel2_seasons$summer$max_scenes_per_tile,
      mask_snow = isTRUE(
        data_config$temporal$sentinel2_seasons$summer$mask_snow
      ),
      buffer_m = data_config$temporal$sentinel2_seasons$summer$buffer_m,
      prefix = "s2_",
      workers = as.integer(data_config$temporal$sentinel_workers),
      stac_url = data_config$data_sources$sentinel2$stac_url,
      collection = data_config$data_sources$sentinel2$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_s2_fall,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_s2_fall.qs2"),
      extract_fn = extract_s2_points_stac,
      start_mmdd = data_config$temporal$sentinel2_seasons$fall$start_mmdd,
      end_mmdd = data_config$temporal$sentinel2_seasons$fall$end_mmdd,
      max_cloud_cover = data_config$temporal$sentinel2_seasons$fall$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$sentinel2_seasons$fall$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$sentinel2_seasons$fall$mask_snow),
      buffer_m = data_config$temporal$sentinel2_seasons$fall$buffer_m,
      prefix = "s2_fall_",
      workers = as.integer(data_config$temporal$sentinel_workers),
      stac_url = data_config$data_sources$sentinel2$stac_url,
      collection = data_config$data_sources$sentinel2$collection
    ),
    format = "file"
  ),

  # Multi-scale (250 m & 500 m) focal stand-context plot extractions (incremental)
  tar_target(
    staged_cov_landsat_summer_focal,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(
        data_config$processed_dir,
        "cov_landsat_summer_focal.qs2"
      ),
      extract_fn = extract_landsat_focal_stac,
      start_mmdd = data_config$temporal$landsat_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$summer$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$summer$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$summer$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$summer$mask_snow),
      season = "summer",
      overview_level = 0L,
      workers = 12L,
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_landsat_fall_focal,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(
        data_config$processed_dir,
        "cov_landsat_fall_focal.qs2"
      ),
      extract_fn = extract_landsat_focal_stac,
      start_mmdd = data_config$temporal$landsat_seasons$fall$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$fall$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$fall$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$fall$max_scenes_per_tile,
      mask_snow = isTRUE(data_config$temporal$landsat_seasons$fall$mask_snow),
      season = "fall",
      overview_level = 0L,
      workers = 12L,
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_s1_summer_focal,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(
        data_config$processed_dir,
        "cov_s1_summer_focal.qs2"
      ),
      extract_fn = extract_s1_focal_stac,
      start_mmdd = data_config$temporal$sentinel1_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$sentinel1_seasons$summer$end_mmdd,
      max_scenes_per_track = data_config$temporal$sentinel1_seasons$summer$max_scenes_per_track,
      overview_level = 2L,
      workers = 12L,
      stac_url = data_config$data_sources$sentinel1$stac_url,
      collection = data_config$data_sources$sentinel1$collection
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_3dep_focal,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(
        data_config$processed_dir,
        "cov_3dep_focal.qs2"
      ),
      extract_fn = extract_3dep_focal_stac,
      stac_url = data_config$data_sources$dem_3dep$stac_url,
      collection = data_config$data_sources$dem_3dep$collection,
      gsd = data_config$data_sources$dem_3dep$gsd
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_landsat_trajectory,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(
        data_config$processed_dir,
        "cov_landsat_trajectory.qs2"
      ),
      extract_fn = extract_landsat_trajectory_stac,
      window_years = 10L,
      start_mmdd = data_config$temporal$landsat_seasons$summer$start_mmdd,
      end_mmdd = data_config$temporal$landsat_seasons$summer$end_mmdd,
      max_cloud_cover = data_config$temporal$landsat_seasons$summer$max_cloud_cover,
      max_scenes_per_tile = data_config$temporal$landsat_seasons$summer$max_scenes_per_tile,
      overview_level = 1L,
      workers = 12L,
      stac_url = data_config$data_sources$landsat$stac_url,
      collection = data_config$data_sources$landsat$collection
    ),
    format = "file"
  ),

  # Official NASA GEDI L2A + L2B + L4B 500 m LiDAR structure via Google Earth Engine
  tar_target(
    staged_gedi_regional,
    build_gedi_regional_raster(
      aoi_sf = aim_acquisition_aoi,
      out_path = data_config$data_sources$gedi$regional_path,
      scale = data_config$data_sources$gedi$scale_m,
      crs = data_config$grid$crs,
      workers = as.integer(data_config$data_sources$gedi$workers)
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_gedi,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_gedi.qs2"),
      extract_fn = extract_gedi_at_plots,
      gedi_raster_path = staged_gedi_regional,
      force = TRUE
    ),
    format = "file"
  ),
  tar_target(
    staged_gedi_shots,
    build_gedi_shots_dataset(
      aoi_sf = aim_acquisition_aoi,
      mtbs_perims = stage_read(staged_mtbs_perims),
      out_path = file.path(
        data_config$processed_dir,
        sprintf("gedi_shots%s.qs2", aim_buffer_suffix)
      ),
      years = as.integer(unlist(
        data_config$data_sources$gedi$shots_years %||% 2019:2022
      )),
      shots_per_tile_year = as.integer(
        data_config$data_sources$gedi$shots_per_tile_year %||% 120L
      ),
      workers = as.integer(
        data_config$data_sources$gedi$shots_workers %||% 12L
      ),
      crs = data_config$grid$crs,
      seed = as.integer(data_config$seed)
    ),
    format = "file"
  ),

  # Milestone 2 high-signal biophysical covariates (incremental)
  tar_target(
    staged_cov_prism800,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_prism800.qs2"),
      extract_fn = extract_prism800_at_plots
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_3dep_hydro,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_3dep_hydro.qs2"),
      extract_fn = extract_3dep_hydro_at_plots,
      workers = 8L,
      stac_url = data_config$data_sources$dem_3dep$stac_url,
      collection = data_config$data_sources$dem_3dep$collection,
      gsd = data_config$data_sources$dem_3dep$gsd
    ),
    format = "file"
  ),
  tar_target(
    staged_cov_naip,
    extract_incremental_covariate(
      plots_sf = extract_target_plots,
      out_path = file.path(data_config$processed_dir, "cov_naip.qs2"),
      extract_fn = extract_naip_texture_at_plots,
      min_year = 2015L,
      max_year = 2025L,
      overview_level = 1L,
      workers = 12L
    ),
    format = "file"
  ),

  # 9x9 km aligned 30m smoke-tile covariate COG stack for prediction verification
  tar_target(
    smoke_cov_stack_2024,
    {
      # Refresh GEDI band on niwot_subalpine whenever staged_gedi_regional updates
      niwot_dir <- sprintf(
        "outputs/covariates/smoke_%d",
        data_config$temporal$prediction_year
      )
      niwot_gedi <- file.path(niwot_dir, "gedi_500m.tif")
      if (
        file.exists(niwot_gedi) &&
          file.mtime(staged_gedi_regional) > file.mtime(niwot_gedi)
      ) {
        unlink(niwot_gedi)
      }
      build_covariate_stack_tile(
        template_grid = make_template_grid(
          bbox = smoke_grid_spec$bbox,
          crs = smoke_grid_spec$crs,
          res = smoke_grid_spec$resolution[[1]],
          origin = smoke_grid_spec$origin
        ),
        year = data_config$temporal$prediction_year,
        config = data_config,
        mtbs_perims = stage_read(staged_mtbs_perims),
        out_dir = niwot_dir,
        summer_landsat_path = sprintf(
          "outputs/covariates/landsat_smoke_%d.tif",
          data_config$temporal$prediction_year
        ),
        regional_gedi_path = staged_gedi_regional
      )
    },
    format = "file"
  ),
  tar_target(
    smoke_tiles_cov_stacks_2024,
    {
      extra_specs <- smoke_tile_grid_specs[setdiff(
        names(smoke_tile_grid_specs),
        "niwot_subalpine"
      )]
      paths_all <- purrr::imap(extra_specs, function(sp, tid) {
        tile_dir <- sprintf(
          "outputs/covariates/smoke_%s_%d",
          tid,
          data_config$temporal$prediction_year
        )
        tile_gedi <- file.path(tile_dir, "gedi_500m.tif")
        if (
          file.exists(tile_gedi) &&
            file.mtime(staged_gedi_regional) > file.mtime(tile_gedi)
        ) {
          unlink(tile_gedi)
        }
        build_covariate_stack_tile(
          template_grid = make_template_grid(
            bbox = sp$bbox,
            crs = sp$crs,
            res = sp$resolution[[1]],
            origin = sp$origin
          ),
          year = data_config$temporal$prediction_year,
          config = data_config,
          mtbs_perims = stage_read(staged_mtbs_perims),
          out_dir = tile_dir,
          summer_landsat_path = NULL,
          regional_gedi_path = staged_gedi_regional
        )
      })
      unname(unlist(paths_all))
    },
    format = "file"
  )
)
