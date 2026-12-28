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
