test_that("fit_functional_cover_models fits exact-GPS hurdle models and writes aligned tile COGs", {
  set.seed(77)
  n <- 100L
  ndvi <- runif(n, 0.08, 0.78)
  swir <- runif(n, 0.05, 0.35)
  elev <- runif(n, 1600, 3200)
  src <- rep(c("blm_aim", "neon_cover", "fia"), times = c(55L, 25L, 20L))

  shrub <- ifelse(
    src == "fia",
    NA_real_,
    ifelse(ndvi < 0.28, 0, pmin(100, pmax(0, 35 * (1 - swir) + rnorm(n, 0, 4))))
  )
  pgrass <- ifelse(
    src == "fia",
    NA_real_,
    ifelse(ndvi < 0.20, 0, pmin(100, pmax(0, 50 * ndvi + rnorm(n, 0, 5))))
  )
  agrass <- ifelse(
    src == "fia",
    NA_real_,
    ifelse(elev < 2200, pmin(100, pmax(0, 25 * (1 - ndvi) + rnorm(n, 0, 3))), 0)
  )
  forb <- ifelse(
    src == "fia",
    NA_real_,
    ifelse(ndvi < 0.20, 0, pmin(100, pmax(0, 20 * ndvi + rnorm(n, 0, 3))))
  )
  bare <- ifelse(
    src == "fia",
    NA_real_,
    ifelse(ndvi > 0.62, 0, pmin(100, pmax(0, 75 * (1 - ndvi) + rnorm(n, 0, 5))))
  )

  pres_sf <- as.integer(ndvi > 0.45)
  ba_sf <- ifelse(pres_sf == 1L, pmax(2, 25 * ndvi), 0)

  pts <- sf::st_as_sf(
    tibble::tibble(
      plot_id = sprintf("p_%03d", seq_len(n)),
      source = src,
      source_plot_id = sprintf("sp_%03d", seq_len(n)),
      coord_precision = ifelse(src == "fia", "fuzzed", "exact"),
      obs_year = c(rep(2021L, n - 12L), rep(2024L, 12L)),
      in_pilot_aoi = TRUE,
      ecoregion_l3 = "21",
      ls_ndvi = ndvi,
      ls_swir1 = swir,
      elev_m = elev,
      cover_shrub_pct = shrub,
      cover_peren_grass_pct = pgrass,
      cover_ann_grass_pct = agrass,
      cover_forb_pct = forb,
      cover_bare_soil_pct = bare,
      pres_spruce_fir = pres_sf,
      ba_spruce_fir = ba_sf,
      total_tree_ba_m2_ha = ba_sf,
      x = runif(n, -814515, -813915),
      y = runif(n, 1924515, 1925115)
    ),
    coords = c("x", "y"),
    crs = "EPSG:5070"
  )

  splits <- make_spatial_temporal_splits(
    pts,
    target_col = NULL,
    v = 3L,
    default_block_size_m = 200,
    temporal_holdout_year = 2024L,
    grouping_col = "plot_id",
    seed = 77L
  )

  fmods <- fit_functional_cover_models(
    splits_obj = splits,
    target_cols = c("cover_shrub_pct", "cover_bare_soil_pct"),
    predictor_cols = c("ls_ndvi", "ls_swir1", "elev_m"),
    engines = c("ranger", "lightgbm"),
    num_trees = 30L,
    seed = 77L,
    num_threads = 2L
  )

  expect_named(fmods, c("cover_shrub_pct", "cover_bare_soil_pct"))
  expect_true(all(vapply(fmods, function(m) isTRUE(m$exact_only), logical(1))))

  summ <- summarize_functional_cover_metrics(fmods)
  expect_equal(nrow(summ), 2L)
  expect_true(all(is.finite(summ$rmse)))

  splits_fb <- attach_functional_cover_to_splits(
    splits,
    fmods,
    cols = c("cover_shrub_pct", "cover_bare_soil_pct"),
    num_threads = 2L
  )
  expect_true(all(
    c("pred_cover_shrub_pct", "pred_cover_bare_soil_pct") %in%
      names(splits_fb$train)
  ))
  expect_true(all(is.finite(splits_fb$temporal_test$pred_cover_shrub_pct)))

  # Verify tiled functional_cover COG output & developed_gate zeroing
  gm <- fit_tree_hurdle_group(
    splits_obj = splits,
    group_id = "spruce_fir",
    predictor_cols = c("ls_ndvi", "elev_m"),
    engines = c("ranger"),
    num_trees = 25L,
    seed = 77L,
    num_threads = 2L
  )
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  nc <- terra::ncell(tpl)
  half <- nc / 2L
  r_stack <- c(
    terra::setValues(terra::rast(tpl), rep(0.55, nc)),
    terra::setValues(terra::rast(tpl), rep(0.18, nc)),
    terra::setValues(terra::rast(tpl), rep(2400, nc)),
    terra::setValues(terra::rast(tpl), c(rep(52, half), rep(23, half))),
    terra::setValues(terra::rast(tpl), c(rep(0, half), rep(65, half)))
  )
  names(r_stack) <- c(
    "ls_ndvi",
    "ls_swir1",
    "elev_m",
    "nlcd_landcover",
    "nlcd_impervious_pct"
  )

  tmp_dir <- tempfile("vmap_func_tile_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  gdefs <- tibble::tibble(
    group_id = "spruce_fir",
    group_label = "Spruce-Fir",
    canonical_id = 4L,
    color = "#1b4332"
  )
  out_paths <- predict_tree_species_tile(
    cov_stack = r_stack,
    group_models = list(gm),
    group_defs = gdefs,
    year = 2024L,
    out_dir = tmp_dir,
    functional_cover_models = fmods,
    water_barren_gate = FALSE,
    developed_gate = TRUE,
    smooth_forest_probs = FALSE,
    num_threads = 2L
  )
  expect_true("functional_cover" %in% names(out_paths))
  r_fc <- terra::rast(out_paths[["functional_cover"]])
  expect_true(assert_grid_aligned(r_fc, tpl, check_extent = TRUE))
  expect_equal(
    names(r_fc),
    c(
      "cover_shrub_pct",
      "cover_shrub_width_pct",
      "cover_bare_soil_pct",
      "cover_bare_soil_width_pct"
    )
  )
  vals <- terra::values(r_fc, mat = TRUE)
  expect_true(all(vals[seq_len(half), 1] > 0))
  expect_true(all(vals[seq.int(half + 1L, nc), ] == 0))
})

test_that("build_cover_species_targets and fit_cover_species_group fit shrub hurdles and emit tile COGs", {
  gd <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "shrub_species_groups.yml")
  )
  expect_gte(nrow(gd), 12L)
  expect_true(all(
    c("big_sagebrush", "gambel_shrub_oak", "common_juniper", "willow") %in%
      gd$group_id
  ))

  set.seed(88)
  n <- 90L
  ndvi <- runif(n, 0.10, 0.78)
  elev <- runif(n, 1800, 3100)
  src <- rep(c("blm_aim", "neon_cover", "fia"), times = c(55L, 20L, 15L))
  pts <- sf::st_as_sf(
    tibble::tibble(
      plot_id = sprintf("p_%03d", seq_len(n)),
      source = src,
      source_plot_id = sprintf("sp_%03d", seq_len(n)),
      coord_precision = ifelse(src == "fia", "fuzzed", "exact"),
      obs_year = c(rep(2021L, n - 10L), rep(2024L, 10L)),
      in_pilot_aoi = TRUE,
      ecoregion_l3 = "21",
      ls_ndvi = ndvi,
      elev_m = elev,
      cover_shrub_pct = ifelse(src == "fia", NA_real_, 15),
      pres_spruce_fir = as.integer(ndvi > 0.45),
      ba_spruce_fir = ifelse(ndvi > 0.45, 18, 0),
      total_tree_ba_m2_ha = ifelse(ndvi > 0.45, 18, 0),
      x = runif(n, -814515, -813915),
      y = runif(n, 1924515, 1925115)
    ),
    coords = c("x", "y"),
    crs = "EPSG:5070"
  )

  # Sagebrush present at lower elev, excluded prostrate forb ARLU ignored
  sage_idx <- which(src != "fia" & elev < 2500)
  sp_tbl <- dplyr::bind_rows(
    tibble::tibble(
      source = pts$source[sage_idx],
      source_plot_id = pts$source_plot_id[sage_idx],
      obs_year = pts$obs_year[sage_idx],
      species_code = "ARTRW8",
      scientific_name = "Artemisia tridentata subsp. wyomingensis",
      presence = 1L,
      cover_pct = pmin(50, pmax(2, 30 - 0.01 * (elev[sage_idx] - 1800)))
    ),
    tibble::tibble(
      source = pts$source[1:5],
      source_plot_id = pts$source_plot_id[1:5],
      obs_year = pts$obs_year[1:5],
      species_code = "ARLU",
      scientific_name = "Artemisia ludoviciana",
      presence = 1L,
      cover_pct = 5
    )
  )

  tgts <- build_cover_species_targets(
    plots_sf = pts,
    species_tbl = sp_tbl,
    group_defs = gd,
    min_plots_presence = 10L,
    col_prefix = "shrub_cov_"
  )
  expect_equal(tgts$active_groups$group_id, "big_sagebrush")
  # FIA rows must be NA (never false zeros); surveyed absences must be 0
  expect_true(all(is.na(tgts$plot_targets$shrub_cov_big_sagebrush[
    src == "fia"
  ])))
  expect_true(all(
    !is.na(tgts$plot_targets$shrub_cov_big_sagebrush[src != "fia"])
  ))

  splits <- make_spatial_temporal_splits(
    pts,
    target_col = NULL,
    v = 3L,
    default_block_size_m = 200,
    temporal_holdout_year = 2024L,
    grouping_col = "plot_id",
    seed = 88L
  ) |>
    attach_cover_species_targets_to_splits(tgts$plot_targets)

  sm <- fit_cover_species_group(
    splits_obj = splits,
    group_id = "big_sagebrush",
    target_col = "shrub_cov_big_sagebrush",
    predictor_cols = c("ls_ndvi", "elev_m"),
    engines = c("ranger", "lightgbm"),
    num_trees = 30L,
    seed = 88L,
    num_threads = 2L
  )
  expect_equal(sm$group_id, "big_sagebrush")
  expect_gt(sm$stage1_cv_metrics$roc_auc[[1]], 0.7)

  summ <- summarize_cover_species_metrics(list(sm))
  expect_equal(nrow(summ), 1L)
  expect_true(is.finite(summ$sr_roc_auc[[1]]))

  gm <- fit_tree_hurdle_group(
    splits_obj = splits,
    group_id = "spruce_fir",
    predictor_cols = c("ls_ndvi", "elev_m"),
    engines = c("ranger"),
    num_trees = 25L,
    seed = 88L,
    num_threads = 2L
  )
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  nc <- terra::ncell(tpl)
  half <- nc / 2L
  r_stack <- c(
    terra::setValues(terra::rast(tpl), rep(0.35, nc)),
    terra::setValues(terra::rast(tpl), rep(2000, nc)),
    terra::setValues(terra::rast(tpl), c(rep(52, half), rep(23, half))),
    terra::setValues(terra::rast(tpl), c(rep(0, half), rep(65, half)))
  )
  names(r_stack) <- c(
    "ls_ndvi",
    "elev_m",
    "nlcd_landcover",
    "nlcd_impervious_pct"
  )

  tmp_dir <- tempfile("vmap_shrub_tile_")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  gdefs <- tibble::tibble(
    group_id = "spruce_fir",
    group_label = "Spruce-Fir",
    canonical_id = 4L,
    color = "#1b4332"
  )
  out_paths <- predict_tree_species_tile(
    cov_stack = r_stack,
    group_models = list(gm),
    group_defs = gdefs,
    year = 2024L,
    out_dir = tmp_dir,
    shrub_group_models = list(sm),
    shrub_group_defs = gd,
    water_barren_gate = FALSE,
    developed_gate = TRUE,
    smooth_forest_probs = FALSE,
    num_threads = 2L
  )
  expect_true(all(
    c("shrub_presence_prob", "shrub_expected_cover", "shrub_lookup_csv") %in%
      names(out_paths)
  ))
  r_sp <- terra::rast(out_paths[["shrub_presence_prob"]])
  r_sc <- terra::rast(out_paths[["shrub_expected_cover"]])
  expect_true(assert_grid_aligned(r_sp, tpl, check_extent = TRUE))
  expect_true(assert_grid_aligned(r_sc, tpl, check_extent = TRUE))
  p_vals <- terra::values(r_sp, mat = FALSE)
  c_vals <- terra::values(r_sc, mat = FALSE)
  expect_true(all(p_vals[seq_len(half)] > 0.3))
  expect_true(all(c_vals[seq_len(half)] > 0))
  expect_true(all(p_vals[seq.int(half + 1L, nc)] == 0))
  expect_true(all(c_vals[seq.int(half + 1L, nc)] == 0))

  # Verify invasive taxonomy YAML & invasive tile COG outputs (native DEPI excluded)
  inv_gd <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "invasive_species_groups.yml")
  )
  expect_true(all(
    c("cheatgrass", "invasive_thistle", "halogeton_russian_thistle") %in%
      inv_gd$group_id
  ))
  inv_sp <- dplyr::bind_rows(
    tibble::tibble(
      source = pts$source[sage_idx],
      source_plot_id = pts$source_plot_id[sage_idx],
      obs_year = pts$obs_year[sage_idx],
      species_code = "BRTE",
      scientific_name = "Bromus tectorum",
      presence = 1L,
      cover_pct = 12
    ),
    tibble::tibble(
      source = pts$source[1:5],
      source_plot_id = pts$source_plot_id[1:5],
      obs_year = pts$obs_year[1:5],
      species_code = "DEPI",
      scientific_name = "Descurainia pinnata",
      presence = 1L,
      cover_pct = 8
    )
  )
  inv_tgts <- build_cover_species_targets(
    plots_sf = pts,
    species_tbl = inv_sp,
    group_defs = inv_gd,
    min_plots_presence = 10L,
    col_prefix = "inv_cov_"
  )
  expect_equal(inv_tgts$active_groups$group_id, "cheatgrass")

  inv_splits <- attach_cover_species_targets_to_splits(
    splits,
    inv_tgts$plot_targets
  )
  im <- fit_cover_species_group(
    splits_obj = inv_splits,
    group_id = "cheatgrass",
    target_col = "inv_cov_cheatgrass",
    predictor_cols = c("ls_ndvi", "elev_m"),
    engines = c("ranger", "lightgbm"),
    num_trees = 25L,
    seed = 99L,
    num_threads = 2L
  )
  out_inv <- predict_tree_species_tile(
    cov_stack = r_stack,
    group_models = list(gm),
    group_defs = gdefs,
    year = 2024L,
    out_dir = tmp_dir,
    invasive_group_models = list(im),
    invasive_group_defs = inv_gd,
    water_barren_gate = FALSE,
    developed_gate = TRUE,
    smooth_forest_probs = FALSE,
    num_threads = 2L
  )
  expect_true(all(
    c(
      "invasive_presence_prob",
      "invasive_expected_cover",
      "invasive_lookup_csv"
    ) %in%
      names(out_inv)
  ))
  r_ic <- terra::rast(out_inv[["invasive_expected_cover"]])
  expect_true(assert_grid_aligned(r_ic, tpl, check_extent = TRUE))
  ic_vals <- terra::values(r_ic, mat = FALSE)
  expect_true(all(ic_vals[seq_len(half)] > 0))
  expect_true(all(ic_vals[seq.int(half + 1L, nc)] == 0))
})
