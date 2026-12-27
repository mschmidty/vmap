test_that("build_mtbs_raster_stack and predict_tree_species_tile write aligned 30m COGs", {
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -813915,
    ymin = 1924515,
    ymax = 1925115
  ))
  coords <- terra::crds(tpl, df = TRUE)

  # Build synthetic MTBS perimeter covering left half of tile in 2020 (and a 2025 future fire ignored for 2024)
  poly <- sf::st_polygon(list(rbind(
    c(-814515, 1924515),
    c(-814215, 1924515),
    c(-814215, 1925115),
    c(-814515, 1925115),
    c(-814515, 1924515)
  )))
  mtbs_perims <- sf::st_sf(
    event_id = c("F2020", "F2025"),
    fire_year = c(2020L, 2025L),
    incid_type = c("Wildfire", "Wildfire"),
    burn_acres = c(1000, 1000),
    geometry = sf::st_sfc(poly, poly, crs = "EPSG:5070")
  )

  tmp_dir <- tempfile("vmap_pred_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  mtbs_cog <- build_mtbs_raster_stack(
    tpl,
    mtbs_perims,
    year = 2024L,
    out_path = file.path(tmp_dir, "mtbs_2024.tif")
  )
  r_mtbs <- terra::rast(mtbs_cog)
  expect_true(assert_grid_aligned(r_mtbs, tpl, check_extent = TRUE))
  expect_equal(
    names(r_mtbs),
    c(
      "mtbs_burned_ever",
      "mtbs_burned_10yr",
      "mtbs_n_fires_prior",
      "mtbs_years_since_fire"
    )
  )
  expect_equal(
    max(terra::values(r_mtbs[["mtbs_n_fires_prior"]]), na.rm = TRUE),
    1
  )
  expect_equal(
    min(terra::values(r_mtbs[["mtbs_years_since_fire"]]), na.rm = TRUE),
    4
  )

  # Fit compact 2-group hurdle ensemble on synthetic data and predict onto aligned 30m stack
  set.seed(7)
  n <- 90L
  elev <- runif(n, 2000, 3400)
  ndvi <- runif(n, 0.05, 0.85)
  pres_a <- rbinom(n, 1, plogis((elev - 2700) / 140 + 3 * (ndvi - 0.35)))
  pres_b <- rbinom(n, 1, plogis((2700 - elev) / 140 + 3 * (ndvi - 0.35)))
  ba_a <- ifelse(pres_a == 1L, exp(1.2 + (elev - 2500) / 800), 0.0)
  ba_b <- ifelse(pres_b == 1L, exp(1.0 + (3000 - elev) / 800), 0.0)

  pts <- tibble::tibble(
    plot_id = sprintf("fia:%03d", seq_len(n)),
    source = "fia",
    source_plot_id = sprintf("cn:%03d", seq_len(n)),
    obs_year = 2023L,
    coord_precision = ifelse(seq_len(n) %% 2L == 0L, "exact", "fuzzed"),
    ecoregion_l3 = "Southern Rockies",
    elev_m = elev,
    ls_ndvi = ndvi,
    ls_ndvi_f500 = ndvi * 0.9 + 0.05,
    pres_spruce_fir = pres_a,
    ba_spruce_fir = ba_a,
    pres_ponderosa_jeffrey_pine = pres_b,
    ba_ponderosa_jeffrey_pine = ba_b,
    total_tree_ba_m2_ha = ba_a + ba_b,
    cover_tree_pct = ifelse(
      ba_a + ba_b == 0,
      0.0,
      pmin(pmax(10 + 80 * ndvi, 0), 100)
    ),
    canopy_height_m = ifelse(ba_a + ba_b == 0, 0.0, pmax(2 + 20 * ndvi, 0)),
    dominant_tree_group = ifelse(
      ba_a + ba_b == 0,
      "non_forest",
      ifelse(ba_a >= ba_b, "spruce_fir", "ponderosa_jeffrey_pine")
    ),
    px = runif(n, -950000, -850000),
    py = runif(n, 1700000, 1900000)
  ) |>
    sf::st_as_sf(coords = c("px", "py"), crs = "EPSG:5070") |>
    compute_ecological_features()

  sp <- make_spatial_temporal_splits(
    pts,
    target_col = NULL,
    v = 3L,
    block_size_m = 30000,
    temporal_holdout_year = 2024L,
    seed = 7L
  )

  preds <- c("elev_m", "ls_ndvi", "lat_deg", "elev_lat_adj_m", "ls_ndvi_f500")
  m_spruce <- fit_tree_hurdle_group(
    sp,
    group_id = "spruce_fir",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  m_pine <- fit_tree_hurdle_group(
    sp,
    group_id = "ponderosa_jeffrey_pine",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )

  # Build aligned covariate stack: north half high elevation, south half low elevation, corner non-forest
  r_elev <- tpl
  terra::values(r_elev) <- 2100 +
    1200 * (coords$y - min(coords$y)) / diff(range(coords$y))
  names(r_elev) <- "elev_m"

  r_ndvi <- tpl
  ndvi_vals <- rep(0.75, terra::ncell(tpl))
  ndvi_vals[1:20] <- 0.02 # barren corner -> non_forest
  terra::values(r_ndvi) <- ndvi_vals
  names(r_ndvi) <- "ls_ndvi"

  defs <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "tree_species_groups.yml")
  )

  m_tot <- fit_total_tree_ba(
    sp,
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    ba_transform = "sqrt",
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  m_cov <- fit_structural_ensemble(
    sp,
    target_col = "cover_tree_pct",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    lower_bound = 0,
    upper_bound = 100,
    exact_weight = 3.0,
    exact_only = TRUE,
    hurdle = TRUE,
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  m_fmask <- fit_forest_mask_ensemble(
    sp,
    predictor_cols = c("elev_m", "ls_ndvi"),
    engines = c("ranger", "lightgbm", "xgboost"),
    exact_weight = 3.0,
    exact_only = TRUE,
    cover_threshold = 10,
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  m_hgt <- fit_structural_ensemble(
    sp,
    target_col = "canopy_height_m",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    lower_bound = 0,
    upper_bound = NULL,
    hurdle = TRUE,
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  m_meta <- fit_community_meta_classifier(
    splits_obj = sp,
    group_models = list(m_spruce, m_pine),
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    engines = c("ranger", "lightgbm", "xgboost"),
    prior_adjust_alpha = 0.25,
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )

  out_files <- predict_tree_species_tile(
    cov_stack = c(r_elev, r_ndvi),
    group_models = list(m_spruce, m_pine),
    group_defs = defs,
    year = 2024L,
    out_dir = file.path(tmp_dir, "pred_out"),
    non_forest_prob_thresh = 0.25,
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    community_meta_model = m_meta,
    forest_mask_model = m_fmask,
    smooth_forest_probs = TRUE
  )

  expect_true(all(file.exists(out_files)))

  r_prob <- terra::rast(out_files[["presence_prob"]])
  r_ba <- terra::rast(out_files[["expected_ba"]])
  r_comm <- terra::rast(out_files[["community"]])
  r_struct <- terra::rast(out_files[["structure"]])
  lu <- utils::read.csv(out_files[["lookup_csv"]], stringsAsFactors = FALSE)

  expect_true(assert_grid_aligned(r_prob, tpl, check_extent = TRUE))
  expect_true(assert_grid_aligned(r_ba, tpl, check_extent = TRUE))
  expect_true(assert_grid_aligned(r_comm, tpl, check_extent = TRUE))
  expect_true(assert_grid_aligned(r_struct, tpl, check_extent = TRUE))
  expect_equal(
    names(r_struct),
    c(
      "cover_tree_pct",
      "cover_tree_width_pct",
      "canopy_height_m",
      "canopy_height_width_m"
    )
  )
  expect_true(all(
    terra::values(r_struct[["cover_tree_pct"]]) >= 0 &
      terra::values(r_struct[["cover_tree_pct"]]) <= 100
  ))
  expect_true(all(terra::values(r_struct[["canopy_height_m"]]) >= 0))
  # Continuous cover & height are gated only by water/barren + hurdle (not hard-zeroed by
  # categorical dominant_group_id == 0 so sparse 1%-9% woodlands remain continuous)
  expect_true(all(is.finite(as.numeric(terra::values(r_struct[[
    "cover_tree_pct"
  ]])))))
  expect_true(all(is.finite(as.numeric(terra::values(r_struct[[
    "canopy_height_m"
  ]])))))

  expect_equal(names(r_prob), c("spruce_fir", "ponderosa_jeffrey_pine"))
  expect_true(all(terra::values(r_prob) >= 0 & terra::values(r_prob) <= 1))
  expect_true(all(terra::values(r_ba) >= 0))
  # Reconciled per-group expected BAs sum identically to total_ba_m2_ha
  ba_sum <- rowSums(terra::values(r_ba))
  tot_ba <- as.numeric(terra::values(r_comm[["total_ba_m2_ha"]]))
  expect_equal(ba_sum, tot_ba, tolerance = 1e-4)
  expect_equal(lu$dominant_group_id, c(0L, 1L, 4L))
  expect_equal(
    lu$group_id,
    c("non_forest", "ponderosa_jeffrey_pine", "spruce_fir")
  )
  expect_true(file.exists(out_files[["community_qml"]]))
  qml_txt <- paste(readLines(out_files[["community_qml"]]), collapse = "\n")
  expect_true(grepl('value="4"', qml_txt, fixed = TRUE))
  expect_true(grepl("Engelmann spruce / subalpine fir", qml_txt, fixed = TRUE))

  # Compositional Stage 2 tile prediction preserves exact pixel-level additivity
  comp_grp <- fit_compositional_ba_shares(
    splits_obj = sp,
    group_models = list(m_spruce, m_pine),
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    top_k_stand = 5L,
    min_pos_ba = 15L,
    engines = c("ranger", "lightgbm", "xgboost"),
    num_trees = 40L,
    seed = 7L,
    num_threads = 2L
  )
  out_comp <- predict_tree_species_tile(
    cov_stack = c(r_elev, r_ndvi),
    group_models = comp_grp,
    group_defs = defs,
    year = 2024L,
    out_dir = file.path(tmp_dir, "pred_comp"),
    non_forest_prob_thresh = 0.25,
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    community_meta_model = m_meta,
    forest_mask_model = m_fmask,
    smooth_forest_probs = TRUE
  )
  r_ba_c <- terra::rast(out_comp[["expected_ba"]])
  r_comm_c <- terra::rast(out_comp[["community"]])
  expect_true(all(terra::values(r_ba_c) >= 0))
  expect_equal(
    rowSums(terra::values(r_ba_c)),
    as.numeric(terra::values(r_comm_c[["total_ba_m2_ha"]])),
    tolerance = 1e-4
  )
})
