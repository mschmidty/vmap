test_that("fit_lidar_height_premodel aligns spatial folds, excludes coarse bands, and predicts tiles", {
  set.seed(42)
  n_plots <- 90L
  x_p <- runif(n_plots, -814515, -813915)
  y_p <- runif(n_plots, 1924515, 1925115)
  ndvi_p <- runif(n_plots, 0.1, 0.85)
  elev_p <- runif(n_plots, 2200, 3200)
  naip_c_p <- pmax(0, 1.4 * ndvi_p + rnorm(n_plots, 0, 0.15))
  hgt_p <- pmax(0, 22 * ndvi_p + 4 * naip_c_p - 2 + rnorm(n_plots, 0, 1.5))
  pres_g1 <- as.integer(ndvi_p > 0.35)
  ba_g1 <- ifelse(pres_g1 == 1L, pmax(1, 20 * ndvi_p + rnorm(n_plots, 0, 2)), 0)

  plots_sf <- sf::st_as_sf(
    tibble::tibble(
      plot_id = sprintf("p_%03d", seq_len(n_plots)),
      source = rep(c("neon", "fia", "blm_aim"), length.out = n_plots),
      coord_precision = ifelse(source == "fia", "fuzzed", "exact"),
      obs_year = c(rep(2021L, n_plots - 12L), rep(2024L, 12L)),
      in_pilot_aoi = TRUE,
      ecoregion_l3 = "21",
      ls_ndvi = ndvi_p,
      elev_m = elev_p,
      naip_crown_contrast = naip_c_p,
      gedi_rh98_mean = hgt_p + rnorm(n_plots, 0, 4),
      ls_ndvi_f500 = ndvi_p + rnorm(n_plots, 0, 0.1),
      tree_height_m = hgt_p,
      total_tree_ba_m2_ha = ba_g1,
      pres_spruce_fir = pres_g1,
      ba_spruce_fir = ba_g1,
      x = x_p,
      y = y_p
    ),
    coords = c("x", "y"),
    crs = "EPSG:5070"
  )

  splits <- make_spatial_temporal_splits(
    plots_sf,
    target_col = NULL,
    v = 3L,
    default_block_size_m = 200,
    temporal_holdout_year = 2024L,
    grouping_col = "plot_id",
    seed = 42L
  )

  n_shots <- 180L
  x_s <- runif(n_shots, -814515, -813915)
  y_s <- runif(n_shots, 1924515, 1925115)
  ndvi_s <- runif(n_shots, 0.1, 0.85)
  elev_s <- runif(n_shots, 2200, 3200)
  naip_c_s <- pmax(0, 1.4 * ndvi_s + rnorm(n_shots, 0, 0.15))
  naip_c_s[sample.int(n_shots, 15L)] <- NA_real_
  rh98_s <- pmax(
    0,
    22 *
      ndvi_s +
      4 * ifelse(is.na(naip_c_s), 1.4 * ndvi_s, naip_c_s) -
      2 +
      rnorm(n_shots, 0, 1.2)
  )

  shots_sf <- sf::st_as_sf(
    tibble::tibble(
      tile_id = sprintf("t_%02d", rep(seq_len(24L), length.out = n_shots)),
      obs_year = rep(2019:2022, length.out = n_shots),
      gedi_shot_rh98 = rh98_s,
      ls_ndvi = ndvi_s,
      elev_m = elev_s,
      naip_crown_contrast = naip_c_s,
      gedi_rh98_mean = rh98_s,
      ls_ndvi_f500 = ndvi_s,
      x_5070 = x_s,
      y_5070 = y_s
    ),
    coords = c("x_5070", "y_5070"),
    crs = "EPSG:5070",
    remove = FALSE
  )

  shot_folds <- assign_shots_to_plot_folds(shots_sf, splits)
  expect_length(shot_folds, n_shots)
  expect_true(all(shot_folds %in% seq_along(splits$resamples$splits)))

  lidar_mod <- fit_lidar_height_premodel(
    shots_sf = shots_sf,
    splits_obj = splits,
    predictor_cols = c(
      "ls_ndvi",
      "elev_m",
      "naip_crown_contrast",
      "gedi_rh98_mean",
      "ls_ndvi_f500"
    ),
    engines = c("lightgbm", "xgboost"),
    num_trees = 40L,
    seed = 42L,
    num_threads = 2L
  )

  expect_setequal(
    lidar_mod$predictor_cols,
    c("ls_ndvi", "elev_m", "naip_crown_contrast")
  )
  expect_length(lidar_mod$train_oof_preds, nrow(splits$train))
  expect_length(lidar_mod$temporal_preds, nrow(splits$temporal_test))
  expect_true(all(is.finite(lidar_mod$train_oof_preds)))
  expect_true(all(is.finite(lidar_mod$temporal_preds)))
  expect_gt(lidar_mod$gedi_cv_metrics$rsq_trad[[1]], 0.5)

  splits_lidar <- attach_lidar_height_to_splits(splits, lidar_mod)
  expect_true("pred_lidar_rh98_30m" %in% names(splits_lidar$train))
  expect_true("pred_lidar_rh98_30m" %in% names(splits_lidar$temporal_test))
  expect_true(
    "pred_lidar_rh98_30m" %in% names(splits_lidar$resamples$splits[[1]]$data)
  )

  hgt_mod <- fit_structural_ensemble(
    splits_obj = splits_lidar,
    target_col = "tree_height_m",
    predictor_cols = c(
      "ls_ndvi",
      "elev_m",
      "naip_crown_contrast",
      "pred_lidar_rh98_30m"
    ),
    engines = c("ranger", "lightgbm"),
    num_trees = 30L,
    seed = 42L,
    num_threads = 2L
  )
  gm1 <- fit_tree_hurdle_group(
    splits_obj = splits,
    group_id = "spruce_fir",
    predictor_cols = c("ls_ndvi", "elev_m"),
    engines = c("ranger", "lightgbm"),
    num_trees = 30L,
    seed = 42L,
    num_threads = 2L
  )

  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  nc <- terra::ncell(tpl)
  r_ndvi <- terra::setValues(terra::rast(tpl), seq(0.15, 0.80, length.out = nc))
  r_elev <- terra::setValues(terra::rast(tpl), rep(2700, nc))
  r_naip <- terra::setValues(terra::rast(tpl), seq(0.2, 1.1, length.out = nc))
  r_stack <- c(r_ndvi, r_elev, r_naip)
  names(r_stack) <- c("ls_ndvi", "elev_m", "naip_crown_contrast")

  tmp_dir <- tempfile("vmap_lidar_tile_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gdefs <- tibble::tibble(
    group_id = "spruce_fir",
    group_label = "Spruce-Fir",
    canonical_id = 1L,
    color = "#1b4332"
  )
  out_paths <- predict_tree_species_tile(
    cov_stack = r_stack,
    group_models = list(gm1),
    group_defs = gdefs,
    year = 2024L,
    out_dir = tmp_dir,
    canopy_height_model = hgt_mod,
    lidar_height_model = lidar_mod,
    water_barren_gate = FALSE,
    smooth_forest_probs = FALSE,
    num_threads = 2L
  )
  r_struct <- terra::rast(out_paths[["structure"]])
  expect_true(assert_grid_aligned(r_struct, tpl, check_extent = TRUE))
  h_vals <- terra::values(r_struct[["canopy_height_m"]], mat = FALSE)
  expect_true(all(is.finite(h_vals)))
  expect_gt(max(h_vals), min(h_vals))
})
