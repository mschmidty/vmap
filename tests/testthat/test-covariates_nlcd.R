test_that("is_developed_pixel flags NLCD 22-24 and >=20% impervious without flagging forest", {
  df <- tibble::tibble(
    nlcd_landcover = c(42, 43, 52, 21, 21, 22, 23, 24, NA),
    nlcd_impervious_pct = c(0, 0, 0, 8, 25, 32, 65, 92, NA)
  )
  got <- is_developed_pixel(df)
  expect_equal(
    got,
    c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE)
  )
})

test_that("predict_tree_species_tile developed_gate screens developed pixels to non_forest & zero structure", {
  set.seed(11)
  n <- 90L
  elev <- runif(n, 2200, 3100)
  ndvi <- runif(n, 0.15, 0.85)
  pres <- as.integer(ndvi > 0.35)
  ba <- ifelse(pres == 1L, pmax(2, 28 * ndvi + rnorm(n, 0, 2)), 0)
  cov <- ifelse(pres == 1L, pmin(95, pmax(15, 80 * ndvi)), 0)
  hgt <- ifelse(pres == 1L, pmax(4, 22 * ndvi), 0)

  pts <- sf::st_as_sf(
    tibble::tibble(
      plot_id = sprintf("p_%03d", seq_len(n)),
      source = rep(c("blm_aim", "fia"), length.out = n),
      coord_precision = ifelse(source == "blm_aim", "exact", "fuzzed"),
      obs_year = c(rep(2021L, n - 10L), rep(2024L, 10L)),
      in_pilot_aoi = TRUE,
      ecoregion_l3 = "21",
      elev_m = elev,
      ls_ndvi = ndvi,
      cover_tree_pct = cov,
      tree_height_m = hgt,
      total_tree_ba_m2_ha = ba,
      pres_spruce_fir = pres,
      ba_spruce_fir = ba,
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
    seed = 11L
  )

  gm <- fit_tree_hurdle_group(
    splits_obj = splits,
    group_id = "spruce_fir",
    predictor_cols = c("elev_m", "ls_ndvi"),
    engines = c("ranger"),
    num_trees = 30L,
    seed = 11L,
    num_threads = 2L
  )
  tot_ba <- fit_total_tree_ba(
    splits_obj = splits,
    predictor_cols = c("elev_m", "ls_ndvi"),
    engines = c("ranger"),
    num_trees = 30L,
    seed = 11L,
    num_threads = 2L
  )
  cov_m <- fit_structural_ensemble(
    splits_obj = splits,
    target_col = "cover_tree_pct",
    predictor_cols = c("elev_m", "ls_ndvi"),
    engines = c("ranger"),
    lower_bound = 0,
    upper_bound = 100,
    num_trees = 30L,
    seed = 11L,
    num_threads = 2L
  )
  hgt_m <- fit_structural_ensemble(
    splits_obj = splits,
    target_col = "tree_height_m",
    predictor_cols = c("elev_m", "ls_ndvi"),
    engines = c("ranger"),
    lower_bound = 0,
    num_trees = 30L,
    seed = 11L,
    num_threads = 2L
  )

  # 10x10 tile: dense green NDVI everywhere, top half = forest (NLCD 42), bottom half = town (NLCD 23, imp 60%)
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  nc <- terra::ncell(tpl)
  half <- nc / 2L
  r_elev <- terra::setValues(terra::rast(tpl), rep(2700, nc))
  r_ndvi <- terra::setValues(terra::rast(tpl), rep(0.72, nc))
  r_lc <- terra::setValues(terra::rast(tpl), c(rep(42, half), rep(23, half)))
  r_imp <- terra::setValues(terra::rast(tpl), c(rep(0, half), rep(60, half)))
  r_stack <- c(r_elev, r_ndvi, r_lc, r_imp)
  names(r_stack) <- c(
    "elev_m",
    "ls_ndvi",
    "nlcd_landcover",
    "nlcd_impervious_pct"
  )

  tmp_dir <- tempfile("vmap_dev_gate_")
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
    total_ba_model = tot_ba,
    cover_tree_model = cov_m,
    canopy_height_model = hgt_m,
    water_barren_gate = FALSE,
    developed_gate = TRUE,
    smooth_forest_probs = FALSE,
    num_threads = 2L
  )

  cm <- terra::values(terra::rast(out_paths[["community"]]), mat = TRUE)
  ba <- terra::values(terra::rast(out_paths[["expected_ba"]]), mat = TRUE)
  st <- terra::values(terra::rast(out_paths[["structure"]]), mat = TRUE)

  # Top half (wildland forest, NLCD 42): forested & positive structure/BA
  expect_true(all(cm[seq_len(half), 1] == 4))
  expect_true(all(cm[seq_len(half), 3] > 5))
  expect_true(all(st[seq_len(half), 1] > 20))
  expect_true(all(st[seq_len(half), 3] > 5))

  # Bottom half (developed town, NLCD 23 / 60% impervious): strictly gated to non_forest & 0
  dev_idx <- seq.int(half + 1L, nc)
  expect_true(all(cm[dev_idx, 1] == 0))
  expect_true(all(cm[dev_idx, 2] == 1))
  expect_true(all(cm[dev_idx, 3] == 0))
  expect_true(all(ba[dev_idx, 1] == 0))
  expect_true(all(st[dev_idx, 1] == 0))
  expect_true(all(st[dev_idx, 3] == 0))
})
