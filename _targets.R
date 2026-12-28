# Stage B: Offline modeling, spatial block CV, multi-model ensembles, & COG prediction
# Reads pre-staged datasets from data/processed/ (produced by _targets_data.R) so
# modeling experiments run completely offline in ~1-2 minutes with full hash tracking.

library(targets)

cfg <- yaml::read_yaml("config/model.yml")

tar_option_set(
  packages = c(
    "dplyr",
    "lightgbm",
    "pins",
    "purrr",
    "qs2",
    "ranger",
    "recipes",
    "rsample",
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

tar_source("R")

base_predictor_cols <- c(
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
  "hli",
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
  base_predictor_cols,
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
  "prism_vpdmax_summer",
  "s1_vv_db",
  "s1_vh_db",
  "s1_vh_vv_db",
  "s1_rvi",
  "s1_winter_vv_db",
  "s1_winter_vh_db",
  "s1_winter_vh_vv_db",
  "s1_winter_rvi",
  "s1_d_vh_sum_win",
  "s1_d_vh_vv_sum_win",
  "s2_re1",
  "s2_re2",
  "s2_re3",
  "s2_nir_n",
  "s2_swir1",
  "s2_ndre1",
  "s2_ndre2",
  "s2_cire",
  "s2_ndmi_n",
  "s2_fall_re1",
  "s2_fall_re2",
  "s2_fall_re3",
  "s2_fall_nir_n",
  "s2_fall_swir1",
  "s2_fall_ndre1",
  "s2_fall_ndre2",
  "s2_fall_cire",
  "s2_fall_ndmi_n",
  "s2_d_ndre1_sum_fall",
  "s2_d_cire_sum_fall",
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
  prism800_feature_names(),
  hydro_feature_names(),
  naip_feature_names(),
  "prism_ppt_anom",
  "prism_tmean_anom",
  "prism_vpdmax_anom",
  "naip_crown_x_ndvi",
  "ls_spring_snow_masked"
)

# Full 175-predictor set (sharp 30 m + focal + 10-yr trajectory + GEDI) used for
# stand-scale species presence, basal area, and canopy height;
# tree_sharp_traj_predictor_cols (129 predictors: 118 sharp 30 m + 11 causal
# 10-yr disturbance trajectory) keeps canopy-cover and forest-mask edges crisp
# while catching recent stand-replacing wildfires.
tree_sharp_predictor_cols <- tree_predictor_cols
tree_sharp_traj_predictor_cols <- c(
  tree_sharp_predictor_cols,
  trajectory_feature_names()
)
tree_predictor_cols <- c(
  tree_sharp_predictor_cols,
  focal_feature_names(),
  "ls_d_ndvi_sum_fall_f500",
  "ls_d_tc_wet_sum_fall_f500",
  "s1_vh_x_tcw_f500",
  trajectory_feature_names(),
  gedi_feature_names(),
  "gedi_canopy_ratio",
  "gedi_rh98_x_cover"
)

proc_dir <- cfg$processed_dir
pred_yr <- as.integer(cfg$prediction_year)

list(
  tar_target(model_config_file, "config/model.yml", format = "file"),
  tar_target(raw_model_config, yaml::read_yaml(model_config_file)),
  tar_target(
    model_config,
    raw_model_config[setdiff(
      names(raw_model_config),
      c("registry", "invasive_species")
    )]
  ),
  tar_target(invasive_config, raw_model_config$invasive_species),
  tar_target(registry_config, raw_model_config$registry),

  # Tracked staged inputs from Stage A (_targets_data.R)
  tar_target(
    harmonized_plots_file,
    file.path(proc_dir, "harmonized_plots.qs2"),
    format = "file"
  ),
  tar_target(
    cov_landsat_summer_file,
    file.path(proc_dir, "cov_landsat_summer.qs2"),
    format = "file"
  ),
  tar_target(
    cov_3dep_file,
    file.path(proc_dir, "cov_3dep.qs2"),
    format = "file"
  ),
  tar_target(
    cov_prism_file,
    file.path(proc_dir, "cov_prism.qs2"),
    format = "file"
  ),
  tar_target(
    cov_soilgrids_file,
    file.path(proc_dir, "cov_soilgrids.qs2"),
    format = "file"
  ),
  tar_target(
    cov_mtbs_file,
    file.path(proc_dir, "cov_mtbs.qs2"),
    format = "file"
  ),
  tar_target(
    gedi_shots_file,
    file.path(proc_dir, "gedi_shots_buf50km.qs2"),
    format = "file"
  ),
  # Automatically detects newly staged seasonal covariate tables without requiring them upfront
  tar_target(
    optional_seasonal_cov_manifest,
    {
      paths <- file.path(
        model_config$processed_dir,
        c(
          "cov_landsat_spring.qs2",
          "cov_landsat_fall.qs2",
          "cov_landsat_winter.qs2",
          "cov_prism_seasonal.qs2",
          "cov_s1_summer.qs2",
          "cov_s1_winter.qs2",
          "cov_s2_summer.qs2",
          "cov_s2_fall.qs2",
          "cov_landsat_summer_focal.qs2",
          "cov_landsat_fall_focal.qs2",
          "cov_s1_summer_focal.qs2",
          "cov_3dep_focal.qs2",
          "cov_landsat_trajectory.qs2",
          "cov_gedi.qs2",
          "cov_prism800.qs2",
          "cov_3dep_hydro.qs2",
          "cov_naip.qs2"
        )
      )
      present <- paths[file.exists(paths)]
      if (length(present) == 0L) {
        tibble::tibble(
          path = character(),
          size = numeric(),
          mtime = character()
        )
      } else {
        info <- file.info(present)
        tibble::tibble(
          path = present,
          size = as.numeric(info$size),
          mtime = as.character(info$mtime)
        )
      }
    },
    cue = tar_cue(mode = "always")
  ),

  # Assemble base training table from staged files
  tar_target(
    harmonized_plots,
    stage_read(harmonized_plots_file)
  ),
  tar_target(
    pilot_model_plots,
    harmonized_plots$plots |>
      dplyr::filter(
        .data$obs_year >= model_config$landsat_extract_min_year
      )
  ),
  tar_target(
    training_table,
    assemble_training_table(
      pilot_model_plots,
      list(
        stage_read(cov_landsat_summer_file),
        stage_read(cov_3dep_file),
        stage_read(cov_prism_file),
        stage_read(cov_soilgrids_file),
        stage_read(cov_mtbs_file)
      ),
      use_fia_plot_topo = isTRUE(model_config$tree_species$use_fia_plot_topo)
    )
  ),

  # Structural baseline model for pooled canopy cover (kept for historical comparison)
  tar_target(
    splits_canopy_cover,
    make_spatial_temporal_splits(
      training_table,
      target_col = "canopy_cover_pct",
      v = model_config$cv$v,
      default_block_size_m = model_config$cv$default_block_size_m,
      temporal_holdout_year = model_config$cv$temporal_holdout_year,
      grouping_col = model_config$cv$grouping_col,
      strata_col = model_config$cv$strata_col,
      seed = model_config$seed
    )
  ),
  tar_target(
    model_canopy_cover,
    fit_baseline_rf(
      splits_canopy_cover,
      target_col = "canopy_cover_pct",
      predictor_cols = base_predictor_cols,
      lower_bound = 0,
      upper_bound = 100,
      num_trees = 300L,
      seed = model_config$seed,
      num_threads = 8L
    )
  ),

  # Hybrid Western tree species-group targets & shared spatial block CV splits
  tar_target(
    tree_groups_config_file,
    model_config$tree_species$groups_config,
    format = "file"
  ),
  tar_target(
    tree_group_defs,
    load_tree_species_groups(tree_groups_config_file)
  ),
  tar_target(
    tree_pilot_plots,
    {
      pts <- filter_fia_ownership(
        pilot_model_plots,
        fia_ownership_groups = unlist(
          model_config$tree_species$fia_ownership_groups
        )
      )
      if (!isTRUE(model_config$tree_species$include_lfrdb)) {
        pts <- pts[pts$source != "lfrdb", , drop = FALSE]
      }
      pts
    }
  ),
  tar_target(
    tree_group_targets,
    build_tree_group_targets(
      plots_sf = tree_pilot_plots,
      species_tbl = harmonized_plots$species,
      group_defs = tree_group_defs,
      min_plots_presence = model_config$tree_species$min_plots_presence,
      min_plots_ba = model_config$tree_species$min_plots_ba,
      min_plots_presence_fallback = model_config$tree_species$min_plots_presence_fallback,
      aim_treed_nonhit_as_na = isTRUE(
        model_config$tree_species$aim_treed_nonhit_as_na
      ),
      dominant_cover_threshold = as.numeric(
        model_config$tree_species$dominant_cover_threshold %||% 0
      )
    )
  ),
  tar_target(
    active_tree_groups,
    tree_group_targets$active_groups$group_id
  ),
  tar_target(
    tree_training_table,
    {
      opt_covs <- purrr::map(optional_seasonal_cov_manifest$path, stage_read)
      tbl <- assemble_training_table(
        tree_pilot_plots,
        c(
          list(
            stage_read(cov_landsat_summer_file),
            stage_read(cov_3dep_file),
            stage_read(cov_prism_file),
            stage_read(cov_soilgrids_file),
            stage_read(cov_mtbs_file)
          ),
          opt_covs,
          list(tree_group_targets$plot_targets)
        ),
        use_fia_plot_topo = isTRUE(model_config$tree_species$use_fia_plot_topo)
      )
      nbr_max <- model_config$tree_species$lfrdb_max_nbr_drop10
      if (!is.null(nbr_max) && "ls_traj_nbr_drop10" %in% names(tbl)) {
        keep <- tbl$source != "lfrdb" |
          (!is.na(tbl$ls_traj_nbr_drop10) &
            tbl$ls_traj_nbr_drop10 <= as.numeric(nbr_max) &
            (!"ls_ndvi" %in% names(tbl) |
              is.na(tbl$ls_ndvi) |
              tbl$ls_ndvi >= 0.20))
        tbl <- tbl[keep, , drop = FALSE]
      }
      tbl
    }
  ),
  tar_target(
    tree_shared_splits,
    make_spatial_temporal_splits(
      tree_training_table,
      target_col = NULL,
      v = model_config$cv$v,
      default_block_size_m = model_config$cv$default_block_size_m,
      temporal_holdout_year = model_config$cv$temporal_holdout_year,
      grouping_col = model_config$cv$grouping_col,
      strata_col = model_config$cv$strata_col,
      seed = model_config$seed
    )
  ),
  tar_target(
    model_lidar_rh98_30m,
    if (
      isTRUE(model_config$tree_species$use_lidar_rh98_premodel) &&
        file.exists(gedi_shots_file)
    ) {
      fit_lidar_height_premodel(
        shots_sf = stage_read(gedi_shots_file),
        splits_obj = tree_shared_splits,
        predictor_cols = tree_sharp_traj_predictor_cols,
        engines = unlist(
          model_config$tree_species$lidar_premodel_engines %||%
            c("lightgbm", "xgboost")
        ),
        num_trees = as.integer(
          model_config$tree_species$lidar_premodel_num_trees %||% 500L
        ),
        seed = model_config$seed,
        num_threads = 8L
      )
    } else {
      NULL
    }
  ),
  tar_target(
    tree_shared_splits_lidar,
    attach_lidar_height_to_splits(tree_shared_splits, model_lidar_rh98_30m)
  ),
  tar_target(
    model_functional_cover,
    if (isTRUE(model_config$functional_cover$enabled)) {
      fit_functional_cover_models(
        splits_obj = tree_shared_splits_lidar,
        target_cols = functional_cover_targets(),
        predictor_cols = c(
          tree_sharp_traj_predictor_cols,
          if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m"
        ),
        engines = unlist(model_config$tree_species$engines),
        ensemble_method = model_config$tree_species$ensemble_method,
        hurdle = isTRUE(model_config$functional_cover$hurdle),
        normalize_visits = isTRUE(
          model_config$functional_cover$normalize_visits
        ),
        num_trees = as.integer(model_config$tree_species$num_trees),
        seed = model_config$seed,
        num_threads = 8L
      )
    } else {
      NULL
    }
  ),
  tar_target(
    functional_cover_summary,
    if (!is.null(model_functional_cover)) {
      summarize_functional_cover_metrics(model_functional_cover)
    } else {
      NULL
    }
  ),
  # Step 8: Exact-GPS Western shrub species groups (presence + foliar cover hurdle)
  tar_target(
    shrub_groups_config_file,
    model_config$shrub_species$groups_config,
    format = "file"
  ),
  tar_target(
    shrub_group_defs,
    load_tree_species_groups(shrub_groups_config_file)
  ),
  tar_target(
    shrub_group_targets,
    build_cover_species_targets(
      plots_sf = tree_pilot_plots,
      species_tbl = harmonized_plots$species,
      group_defs = shrub_group_defs,
      min_plots_presence = as.integer(
        model_config$shrub_species$min_plots_presence %||% 40L
      ),
      col_prefix = "shrub_cov_"
    )
  ),
  tar_target(
    active_shrub_groups,
    if (isTRUE(model_config$shrub_species$enabled)) {
      shrub_group_targets$active_groups$group_id
    } else {
      character()
    }
  ),
  tar_target(
    shrub_shared_splits,
    attach_cover_species_targets_to_splits(
      tree_shared_splits_lidar,
      shrub_group_targets$plot_targets
    )
  ),
  tar_target(
    shrub_group_models,
    fit_cover_species_group(
      splits_obj = shrub_shared_splits,
      group_id = active_shrub_groups,
      target_col = paste0("shrub_cov_", active_shrub_groups),
      predictor_cols = c(
        tree_sharp_traj_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m"
      ),
      engines = unlist(model_config$tree_species$engines),
      ensemble_method = model_config$tree_species$ensemble_method,
      normalize_visits = isTRUE(
        model_config$shrub_species$normalize_visits %||% TRUE
      ),
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    ),
    pattern = map(active_shrub_groups),
    iteration = "list"
  ),
  tar_target(
    shrub_group_summary,
    if (length(shrub_group_models) > 0L) {
      summarize_cover_species_metrics(shrub_group_models)
    } else {
      NULL
    }
  ),
  # Step 9: Exact-GPS noxious & invasive grasses/forbs (presence + foliar cover hurdle)
  tar_target(
    invasive_groups_config_file,
    invasive_config$groups_config,
    format = "file"
  ),
  tar_target(
    invasive_group_defs,
    load_tree_species_groups(invasive_groups_config_file)
  ),
  tar_target(
    invasive_group_targets,
    build_cover_species_targets(
      plots_sf = tree_pilot_plots,
      species_tbl = harmonized_plots$species,
      group_defs = invasive_group_defs,
      min_plots_presence = as.integer(
        invasive_config$min_plots_presence %||% 40L
      ),
      col_prefix = "inv_cov_"
    )
  ),
  tar_target(
    active_invasive_groups,
    if (isTRUE(invasive_config$enabled)) {
      invasive_group_targets$active_groups$group_id
    } else {
      character()
    }
  ),
  tar_target(
    invasive_shared_splits,
    attach_cover_species_targets_to_splits(
      tree_shared_splits_lidar,
      invasive_group_targets$plot_targets
    )
  ),
  tar_target(
    invasive_group_models,
    fit_cover_species_group(
      splits_obj = invasive_shared_splits,
      group_id = active_invasive_groups,
      target_col = paste0("inv_cov_", active_invasive_groups),
      predictor_cols = c(
        tree_sharp_traj_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m"
      ),
      engines = unlist(model_config$tree_species$engines),
      ensemble_method = model_config$tree_species$ensemble_method,
      normalize_visits = isTRUE(invasive_config$normalize_visits %||% TRUE),
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    ),
    pattern = map(active_invasive_groups),
    iteration = "list"
  ),
  tar_target(
    invasive_group_summary,
    if (length(invasive_group_models) > 0L) {
      summarize_cover_species_metrics(invasive_group_models)
    } else {
      NULL
    }
  ),
  tar_target(
    tree_shared_splits_func,
    if (
      isTRUE(model_config$functional_cover$feedback_into_tree_mask) &&
        !is.null(model_functional_cover)
    ) {
      attach_functional_cover_to_splits(
        tree_shared_splits_lidar,
        model_functional_cover,
        cols = unlist(
          model_config$functional_cover$feedback_cols %||%
            c("cover_shrub_pct", "cover_bare_soil_pct")
        ),
        num_threads = 8L
      )
    } else {
      tree_shared_splits_lidar
    }
  ),

  # 4-season 3-engine structural ensembles on shared spatial CV folds
  tar_target(
    model_cover_tree,
    fit_structural_ensemble(
      splits_obj = tree_shared_splits_func,
      target_col = "cover_tree_pct",
      predictor_cols = c(
        tree_sharp_traj_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m",
        if (
          isTRUE(model_config$functional_cover$feedback_into_tree_mask) &&
            !is.null(model_functional_cover)
        ) {
          paste0(
            "pred_",
            unlist(
              model_config$functional_cover$feedback_cols %||%
                c("cover_shrub_pct", "cover_bare_soil_pct")
            )
          )
        }
      ),
      engines = unlist(model_config$tree_species$engines),
      ensemble_method = model_config$tree_species$ensemble_method,
      lower_bound = 0,
      upper_bound = 100,
      exact_weight = as.numeric(
        model_config$tree_species$cover_exact_weight %||% 1.0
      ),
      exact_only = isTRUE(model_config$tree_species$cover_exact_only),
      hurdle = isTRUE(model_config$tree_species$cover_hurdle),
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    )
  ),
  tar_target(
    model_forest_mask,
    fit_forest_mask_ensemble(
      splits_obj = tree_shared_splits_func,
      predictor_cols = c(
        tree_sharp_traj_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m",
        if (
          isTRUE(model_config$functional_cover$feedback_into_tree_mask) &&
            !is.null(model_functional_cover)
        ) {
          paste0(
            "pred_",
            unlist(
              model_config$functional_cover$feedback_cols %||%
                c("cover_shrub_pct", "cover_bare_soil_pct")
            )
          )
        }
      ),
      engines = unlist(model_config$tree_species$engines),
      exact_weight = as.numeric(
        model_config$tree_species$forest_mask_exact_weight %||% 3.0
      ),
      exact_only = isTRUE(model_config$tree_species$forest_mask_exact_only),
      cover_threshold = as.numeric(
        model_config$tree_species$forest_mask_cover_threshold %||% 0
      ),
      prob_threshold = model_config$tree_species$forest_mask_prob_threshold,
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    )
  ),
  tar_target(
    model_canopy_height,
    fit_structural_ensemble(
      splits_obj = tree_shared_splits_lidar,
      target_col = "tree_height_m",
      predictor_cols = c(
        tree_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m"
      ),
      engines = unlist(model_config$tree_species$engines),
      ensemble_method = model_config$tree_species$ensemble_method,
      lower_bound = 0,
      upper_bound = NULL,
      exact_weight = as.numeric(
        model_config$tree_species$height_exact_weight %||% 1.0
      ),
      normalize_visits = TRUE,
      hurdle = isTRUE(model_config$tree_species$height_hurdle),
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    )
  ),

  # Dynamically branched two-stage hurdle multi-model ensembles per tree group
  tar_target(
    tree_hurdle_models,
    {
      ag <- tree_group_targets$active_groups
      idx_g <- match(active_tree_groups, ag$group_id)
      fb_cols <- if (
        !is.na(idx_g) &&
          "stage2_ba_fallback" %in% names(ag) &&
          isTRUE(ag$stage2_ba_fallback[[idx_g]])
      ) {
        fc <- ag$functional_class[[idx_g]]
        paste0("ba_", ag$group_id[ag$functional_class == fc])
      } else {
        NULL
      }
      fit_tree_hurdle_group(
        splits_obj = tree_shared_splits,
        group_id = active_tree_groups,
        predictor_cols = tree_predictor_cols,
        engines = unlist(model_config$tree_species$engines),
        ensemble_method = model_config$tree_species$ensemble_method,
        ba_transform = model_config$tree_species$ba_transform,
        exact_weight = as.numeric(
          model_config$tree_species$species_exact_weight %||% 1.0
        ),
        ba_fallback_cols = fb_cols,
        fit_stage2 = !isTRUE(
          model_config$tree_species$stage2_compositional_share
        ),
        num_trees = as.integer(model_config$tree_species$num_trees),
        seed = model_config$seed,
        num_threads = 8L
      )
    },
    pattern = map(active_tree_groups),
    iteration = "list"
  ),
  tar_target(
    tree_total_ba_model,
    fit_total_tree_ba(
      splits_obj = tree_shared_splits_lidar,
      predictor_cols = c(
        tree_predictor_cols,
        if (!is.null(model_lidar_rh98_30m)) "pred_lidar_rh98_30m"
      ),
      engines = unlist(model_config$tree_species$engines),
      ensemble_method = model_config$tree_species$ensemble_method,
      ba_transform = model_config$tree_species$ba_transform,
      hurdle = isTRUE(model_config$tree_species$total_ba_hurdle),
      exact_weight = as.numeric(
        model_config$tree_species$ba_exact_weight %||% 1.0
      ),
      normalize_visits = TRUE,
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    )
  ),
  tar_target(
    tree_group_models,
    if (isTRUE(model_config$tree_species$stage2_compositional_share)) {
      fit_compositional_ba_shares(
        splits_obj = tree_shared_splits_lidar,
        group_models = tree_hurdle_models,
        total_ba_model = tree_total_ba_model,
        cover_tree_model = model_cover_tree,
        canopy_height_model = model_canopy_height,
        top_k_stand = as.integer(
          model_config$tree_species$stage2_top_k_stand_features %||% 45L
        ),
        engines = unlist(model_config$tree_species$engines),
        ensemble_method = model_config$tree_species$ensemble_method,
        exact_weight = as.numeric(
          model_config$tree_species$ba_exact_weight %||% 1.0
        ),
        normalize_visits = TRUE,
        num_trees = as.integer(model_config$tree_species$num_trees),
        seed = model_config$seed,
        num_threads = 8L
      )
    } else {
      tree_hurdle_models
    }
  ),
  tar_target(
    tree_community_meta_model,
    fit_community_meta_classifier(
      splits_obj = tree_shared_splits_func,
      group_models = tree_group_models,
      total_ba_model = tree_total_ba_model,
      cover_tree_model = model_cover_tree,
      canopy_height_model = model_canopy_height,
      engines = unlist(model_config$tree_species$engines),
      prior_adjust_alpha = model_config$tree_species$community_prior_adjust_alpha,
      exact_weight = as.numeric(
        model_config$tree_species$community_exact_weight %||% 1.0
      ),
      forest_only = isTRUE(model_config$tree_species$community_forest_only),
      forest_mask_model = model_forest_mask,
      num_trees = as.integer(model_config$tree_species$num_trees),
      seed = model_config$seed,
      num_threads = 8L
    )
  ),
  tar_target(
    tree_community_eval,
    derive_community_predictions(
      group_models = tree_group_models,
      non_forest_prob_thresh = model_config$tree_species$non_forest_prob_thresh,
      total_ba_model = if (
        isTRUE(model_config$tree_species$reconcile_total_ba)
      ) {
        tree_total_ba_model
      } else {
        NULL
      },
      community_meta_model = if (
        isTRUE(model_config$tree_species$community_meta_enabled)
      ) {
        tree_community_meta_model
      } else {
        NULL
      },
      forest_mask_model = model_forest_mask
    )
  ),

  # Tiled 30m smoke-tile prediction (discovers legacy smoke_<year> as niwot_subalpine
  # plus any staged outputs/covariates/smoke_<tile_id>_<year>/ directories)
  tar_target(
    smoke_cov_stack_manifest,
    {
      cov_root <- "outputs/covariates"
      entries <- list()
      legacy_dir <- file.path(cov_root, sprintf("smoke_%d", pred_yr))
      if (dir.exists(legacy_dir)) {
        entries[["niwot_subalpine"]] <- legacy_dir
      }
      pat <- sprintf("^smoke_(.+)_%d$", pred_yr)
      if (dir.exists(cov_root)) {
        dirs <- list.dirs(cov_root, full.names = TRUE, recursive = FALSE)
        for (d in sort(dirs)) {
          bn <- basename(d)
          if (grepl(pat, bn)) {
            tid <- sub(pat, "\\1", bn)
            entries[[tid]] <- d
          }
        }
      }
      if (length(entries) == 0L) {
        return(tibble::tibble(
          tile_id = character(),
          cov_dir = character(),
          path = character(),
          size = numeric(),
          mtime = character()
        ))
      }
      purrr::imap(entries, function(d, tid) {
        tifs <- sort(list.files(d, pattern = "\\.tif$", full.names = TRUE))
        if (length(tifs) == 0L) {
          return(NULL)
        }
        info <- file.info(tifs)
        tibble::tibble(
          tile_id = tid,
          cov_dir = d,
          path = tifs,
          size = as.numeric(info$size),
          mtime = as.character(info$mtime)
        )
      }) |>
        dplyr::bind_rows()
    },
    cue = tar_cue(mode = "always")
  ),
  tar_target(
    tree_smoke_prediction_2024,
    {
      if (nrow(smoke_cov_stack_manifest) == 0L) {
        message(
          "Smoke covariate stack not staged yet; run ",
          "targets::tar_make(names = 'smoke_cov_stack_2024', ",
          "script = '_targets_data.R', store = '_targets_data') first."
        )
        return(list())
      }
      pin_ver <- if (
        !is.null(tree_model_registry) &&
          !is.null(tree_model_registry$pin_version)
      ) {
        as.character(tree_model_registry$pin_version)
      } else {
        "unversioned"
      }
      short_ver <- sub("^.*-", "", pin_ver)
      use_smooth <- isTRUE(
        model_config$tree_species$smooth_forest_probs %||% TRUE
      )
      tile_ids <- unique(smoke_cov_stack_manifest$tile_id)
      res_list <- purrr::map(tile_ids, function(tid) {
        sub_man <- smoke_cov_stack_manifest[
          smoke_cov_stack_manifest$tile_id == tid,
          ,
          drop = FALSE
        ]
        is_legacy_niwot <- identical(tid, "niwot_subalpine") &&
          identical(
            basename(sub_man$cov_dir[[1]]),
            sprintf("smoke_%d", pred_yr)
          )
        pred_root <- if (is_legacy_niwot) {
          sprintf("outputs/predictions/smoke_%d", pred_yr)
        } else {
          sprintf("outputs/predictions/smoke_%s_%d", tid, pred_yr)
        }
        out_dir <- file.path(pred_root, pin_ver)
        tag_prefix <- if (is_legacy_niwot) "smoke" else tid
        preds <- predict_tree_species_tile(
          cov_stack = sub_man$path,
          group_models = tree_group_models,
          group_defs = tree_group_defs,
          year = pred_yr,
          out_dir = out_dir,
          non_forest_prob_thresh = model_config$tree_species$non_forest_prob_thresh,
          total_ba_model = if (
            isTRUE(model_config$tree_species$reconcile_total_ba)
          ) {
            tree_total_ba_model
          } else {
            NULL
          },
          cover_tree_model = model_cover_tree,
          canopy_height_model = model_canopy_height,
          community_meta_model = if (
            isTRUE(model_config$tree_species$community_meta_enabled)
          ) {
            tree_community_meta_model
          } else {
            NULL
          },
          forest_mask_model = model_forest_mask,
          lidar_height_model = model_lidar_rh98_30m,
          functional_cover_models = model_functional_cover,
          shrub_group_models = if (length(shrub_group_models) > 0L) {
            shrub_group_models
          } else {
            NULL
          },
          shrub_group_defs = shrub_group_defs,
          invasive_group_models = if (length(invasive_group_models) > 0L) {
            invasive_group_models
          } else {
            NULL
          },
          invasive_group_defs = invasive_group_defs,
          smooth_forest_probs = use_smooth,
          file_tag = paste0(tag_prefix, "_", short_ver)
        )
        meta_path <- write_prediction_metadata(
          version_dir = out_dir,
          pin_version = pin_ver,
          meta = list(
            tile_id = tid,
            pin_name = if (!is.null(tree_model_registry)) {
              tree_model_registry$pin_name
            } else {
              NA_character_
            },
            run_label = if (!is.null(tree_model_registry)) {
              tree_model_registry$ledger_row$run_label[[1]]
            } else {
              NA_character_
            },
            git_sha = if (!is.null(tree_model_registry)) {
              tree_model_registry$git_sha
            } else {
              NA_character_
            },
            data_fingerprint = if (!is.null(tree_model_registry)) {
              tree_model_registry$data_fingerprint
            } else {
              NA_character_
            },
            year = pred_yr,
            options = list(
              has_forest_mask = !is.null(model_forest_mask),
              has_lidar_premodel = !is.null(model_lidar_rh98_30m),
              smooth_forest_probs = use_smooth,
              water_barren_gate = TRUE,
              developed_gate = TRUE,
              non_forest_prob_thresh = model_config$tree_species$non_forest_prob_thresh
            )
          ),
          update_latest = TRUE
        )
        c(preds, meta_json = meta_path)
      })
      stats::setNames(res_list, tile_ids)
    }
  ),

  # Versioned pins model bundle + append-only experiment ledger (experiments/runs.csv)
  tar_target(
    tree_model_registry,
    {
      if (!isTRUE(registry_config$enabled)) {
        return(NULL)
      }
      register_model_run(
        group_models = tree_group_models,
        total_ba_model = tree_total_ba_model,
        cover_tree_model = model_cover_tree,
        canopy_height_model = model_canopy_height,
        community_meta_model = if (
          isTRUE(model_config$tree_species$community_meta_enabled)
        ) {
          tree_community_meta_model
        } else {
          NULL
        },
        forest_mask_model = model_forest_mask,
        lidar_height_model = model_lidar_rh98_30m,
        functional_cover_models = model_functional_cover,
        shrub_group_models = if (length(shrub_group_models) > 0L) {
          shrub_group_models
        } else {
          NULL
        },
        shrub_group_summary = shrub_group_summary,
        invasive_group_models = if (length(invasive_group_models) > 0L) {
          invasive_group_models
        } else {
          NULL
        },
        invasive_group_summary = invasive_group_summary,
        community_eval = tree_community_eval,
        model_config = model_config,
        data_files = c(
          harmonized_plots_file,
          cov_landsat_summer_file,
          cov_3dep_file,
          cov_prism_file,
          cov_soilgrids_file,
          cov_mtbs_file,
          gedi_shots_file,
          optional_seasonal_cov_manifest$path
        ),
        board_path = registry_config$board_path,
        pin_name = registry_config$pin_name,
        ledger_path = registry_config$ledger_path,
        run_label = registry_config$run_label,
        max_versions = registry_config$max_versions
      )
    }
  )
)
