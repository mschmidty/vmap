test_that("fit_convex_ensemble_weights recovers valid simplex weights favoring informative models", {
  set.seed(101)
  n <- 200L
  y_bin <- rbinom(n, 1, 0.4)
  p_good <- ifelse(y_bin == 1L, runif(n, 0.65, 0.95), runif(n, 0.05, 0.35))
  p_bad <- runif(n, 0.1, 0.9)
  w_bin <- fit_convex_ensemble_weights(
    cbind(good = p_good, bad = p_bad),
    y_bin,
    task = "binary"
  )

  expect_equal(sum(w_bin), 1.0, tolerance = 1e-8)
  expect_true(all(w_bin >= 0))
  expect_gt(w_bin[["good"]], 0.8)

  y_reg <- rnorm(n, 2, 1)
  r_good <- y_reg + rnorm(n, 0, 0.2)
  r_bad <- rnorm(n, 2, 1.5)
  w_reg <- fit_convex_ensemble_weights(
    cbind(good = r_good, bad = r_bad),
    y_reg,
    task = "regression"
  )

  expect_equal(sum(w_reg), 1.0, tolerance = 1e-8)
  expect_true(all(w_reg >= 0))
  expect_gt(w_reg[["good"]], 0.8)
})

test_that("fit_tree_hurdle_group trains 3-engine ensemble and derive_community_predictions evaluates cleanly", {
  set.seed(2026)
  n <- 120L
  elev <- runif(n, 1800, 3400)
  ndvi <- runif(n, 0.1, 0.8)
  fall_drop <- runif(n, -0.05, 0.4)

  # Group A (spruce): high elevation, evergreen; Group B (aspen): mid-high elev, big fall NDVI drop
  prob_a <- plogis((elev - 2600) / 150 + 2 * (ndvi - 0.35))
  prob_b <- plogis((fall_drop - 0.18) * 22 + 2.0 * (ndvi - 0.3))
  pres_a <- rbinom(n, 1, prob_a)
  pres_b <- rbinom(n, 1, prob_b)

  # Mix FIA (has BA) and BLM AIM (no BA, exact coords, occasional NA non-hit on treed plots)
  src <- ifelse(seq_len(n) <= 95L, "fia", "blm_aim")
  prec <- ifelse(src == "fia", "fuzzed", "exact")

  ba_a <- ifelse(
    src == "fia",
    ifelse(
      pres_a == 1L,
      exp(0.8 + (elev - 2500) / 700 + rnorm(n, 0, 0.2)),
      0.0
    ),
    NA_real_
  )
  ba_b <- ifelse(
    src == "fia",
    ifelse(pres_b == 1L, exp(0.6 + 2.5 * fall_drop + rnorm(n, 0, 0.2)), 0.0),
    NA_real_
  )
  tot_ba <- ifelse(src == "fia", ba_a + ba_b, NA_real_)
  dom_grp <- dplyr::case_when(
    src == "fia" & tot_ba <= 0 ~ "non_forest",
    src == "fia" & ba_a >= ba_b ~ "engelmann_spruce",
    src == "fia" & ba_b > ba_a ~ "aspen",
    pres_a == 1L ~ "engelmann_spruce",
    pres_b == 1L ~ "aspen",
    TRUE ~ "non_forest"
  )

  # Mark a few AIM treed non-hits as NA to ensure Stage 1 ignores them cleanly
  pres_a_obs <- ifelse(
    src == "blm_aim" & pres_a == 0L & pres_b == 1L,
    NA_integer_,
    pres_a
  )

  pts <- tibble::tibble(
    plot_id = sprintf("p:%03d", seq_len(n)),
    source = src,
    source_plot_id = sprintf("sp:%03d", seq_len(n)),
    obs_year = ifelse(seq_len(n) <= 100L, 2022L, 2024L),
    coord_precision = prec,
    ecoregion_l3 = "Southern Rockies",
    in_pilot_aoi = seq_len(n) <= 85L,
    elev_m = elev,
    ls_ndvi = ndvi,
    ls_d_ndvi_sum_fall = fall_drop,
    pres_engelmann_spruce = pres_a_obs,
    ba_engelmann_spruce = ba_a,
    pres_aspen = pres_b,
    ba_aspen = ba_b,
    total_tree_ba_m2_ha = tot_ba,
    dominant_tree_group = dom_grp,
    cover_tree_pct = pmin(pmax(15 + 65 * ndvi + rnorm(n, 0, 5), 0), 100),
    canopy_height_m = pmax(
      4 + 18 * ndvi + (elev - 2200) / 200 + rnorm(n, 0, 1.5),
      0
    ),
    px = runif(n, -950000, -850000),
    py = runif(n, 1700000, 1900000)
  ) |>
    sf::st_as_sf(coords = c("px", "py"), crs = "EPSG:5070")

  sp <- make_spatial_temporal_splits(
    pts,
    target_col = NULL,
    v = 4L,
    block_size_m = 30000,
    temporal_holdout_year = 2024L,
    seed = 2026L
  )

  preds <- c("elev_m", "ls_ndvi", "ls_d_ndvi_sum_fall")
  m_spruce <- fit_tree_hurdle_group(
    sp,
    group_id = "engelmann_spruce",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    ensemble_method = "convex_stack",
    exact_weight = 2.0,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  m_aspen <- fit_tree_hurdle_group(
    sp,
    group_id = "aspen",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    ensemble_method = "convex_stack",
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )

  # Stage 1 & Stage 2 ensemble sanity checks
  expect_gt(m_spruce$presence_cv_metrics$roc_auc, 0.80)
  expect_gt(m_aspen$presence_cv_metrics$roc_auc, 0.80)
  expect_gt(m_spruce$cond_ba_cv_metrics$rsq, 0.30)
  expect_equal(sum(m_spruce$stage1_weights), 1.0, tolerance = 1e-8)
  expect_equal(sum(m_spruce$stage2_weights), 1.0, tolerance = 1e-8)
  expect_equal(nrow(m_spruce$stage1_comparison), 5L) # 3 engines + equal + convex
  expect_equal(nrow(m_spruce$stage2_comparison), 5L)
  expect_equal(nrow(m_spruce$presence_cv_by_precision), 2L)
  expect_equal(nrow(m_spruce$temporal_predictions), 20L)

  # Portable prediction helper works on fresh data frame (validating serialized lgb/xgb reload)
  new_preds <- predict_tree_hurdle_group_df(
    m_spruce,
    sf::st_drop_geometry(pts)[1:5, ]
  )
  expect_equal(nrow(new_preds), 5L)
  expect_true(all(new_preds$.pred_prob >= 0 & new_preds$.pred_prob <= 1))
  expect_true(all(new_preds$.pred_ba_expected >= 0))

  # Direct total tree BA hurdle ensemble & reconciled community evaluation
  m_tot <- fit_total_tree_ba(
    sp,
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    ba_transform = "sqrt",
    hurdle = TRUE,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  expect_true(isTRUE(m_tot$hurdle))
  expect_gt(m_tot$cv_metrics$rsq, 0.20)
  expect_equal(sum(m_tot$weights), 1.0, tolerance = 1e-8)
  expect_equal(sum(m_tot$stage1_weights), 1.0, tolerance = 1e-8)
  expect_true(all(
    m_tot$cv_predictions$.pred_prob >= 0 & m_tot$cv_predictions$.pred_prob <= 1
  ))
  expect_true(all(m_tot$cv_predictions$.pred_total_ba >= 0))

  # Structural 3-engine ensemble + community multiclass meta-classifier
  m_cov <- fit_structural_ensemble(
    sp,
    target_col = "cover_tree_pct",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    lower_bound = 0,
    upper_bound = 100,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  m_hgt <- fit_structural_ensemble(
    sp,
    target_col = "canopy_height_m",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    lower_bound = 0,
    upper_bound = NULL,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  expect_gt(m_cov$cv_metrics$rsq, 0.50)
  expect_gt(m_hgt$cv_metrics$rsq, 0.40)
  expect_equal(sum(m_cov$weights), 1.0, tolerance = 1e-8)

  m_meta <- fit_community_meta_classifier(
    splits_obj = sp,
    group_models = list(m_spruce, m_aspen),
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    engines = c("ranger", "lightgbm", "xgboost"),
    prior_adjust_alpha = 0.25,
    exact_weight = 2.0,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  expect_equal(m_spruce$exact_weight, 2.0)
  expect_equal(m_meta$exact_weight, 2.0)
  expect_gt(m_meta$cv_metrics$accuracy, 0.55)
  expect_equal(nrow(m_meta$engine_comparison), 4L) # 3 engines + ensemble
  expect_false(is.null(m_meta$temporal_metrics))

  # Community derivation with proportional total-BA reconciliation + meta-classifier
  comm <- derive_community_predictions(
    list(m_spruce, m_aspen),
    non_forest_prob_thresh = 0.25,
    total_ba_model = m_tot,
    community_meta_model = m_meta
  )
  expect_identical(comm$dominant_method, "meta_classifier")
  expect_gt(comm$dominant_metrics$accuracy, 0.55)
  expect_false(is.null(comm$dominant_metrics_heuristic))
  expect_true(nrow(comm$confusion_matrix) >= 2L)
  expect_equal(nrow(comm$per_group_summary), 2L)
  expect_equal(nrow(comm$ensemble_summary$presence), 5L)
  expect_equal(nrow(comm$ensemble_summary$cond_ba), 5L)
  expect_false(is.null(comm$total_ba_sum_metrics))

  # Relative shares sum to 1 on forested plots and 0 on non_forest
  forested <- comm$plot_community_preds$pred_dominant_group != "non_forest"
  if (any(forested)) {
    shares <- comm$plot_community_preds$rel_ba_engelmann_spruce[forested] +
      comm$plot_community_preds$rel_ba_aspen[forested]
    expect_true(all(abs(shares - 1.0) < 1e-6))
  }

  # Decoupled architecture: Bayes 0.50 forest mask + forest-only conditional species meta
  m_fmask <- fit_forest_mask_ensemble(
    sp,
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    exact_only = FALSE,
    cover_threshold = 0,
    prob_threshold = 0.50,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  expect_equal(m_fmask$prob_threshold, 0.50)

  m_meta_dec <- fit_community_meta_classifier(
    splits_obj = sp,
    group_models = list(m_spruce, m_aspen),
    total_ba_model = m_tot,
    cover_tree_model = m_cov,
    canopy_height_model = m_hgt,
    engines = c("ranger", "lightgbm", "xgboost"),
    prior_adjust_alpha = 0.25,
    exact_weight = 2.0,
    forest_only = TRUE,
    forest_mask_model = m_fmask,
    num_trees = 60L,
    seed = 2026L,
    num_threads = 2L
  )
  expect_true(isTRUE(m_meta_dec$forest_only))
  expect_false("non_forest" %in% m_meta_dec$class_levels)
  expect_false(is.null(m_meta_dec$temporal_metrics))

  comm_dec <- derive_community_predictions(
    list(m_spruce, m_aspen),
    non_forest_prob_thresh = 0.25,
    total_ba_model = m_tot,
    community_meta_model = m_meta_dec,
    forest_mask_model = m_fmask
  )
  expect_identical(comm_dec$dominant_method, "decoupled_forest_mask_meta")
  expect_gt(comm_dec$dominant_metrics$accuracy, 0.55)
  expect_false(is.null(comm_dec$dominant_metrics_sr))
  expect_equal(comm_dec$dominant_metrics_sr$n, 85L)
  expect_true("rsq_trad" %in% names(m_tot$cv_metrics))
  expect_false(is.null(m_tot$cv_metrics_sr))
  expect_false(is.null(m_cov$cv_metrics_sr))
  expect_false(is.null(m_hgt$temporal_metrics_unseen))
  expect_false(is.null(m_meta_dec$temporal_metrics_unseen))
  expect_equal(sum(m_meta_dec$weights), 1.0, tolerance = 1e-8)
  expect_true(isTRUE(m_meta_dec$native_gbdt_na))
})

test_that("Step 3 spatial early-stop splitting, native NA baking, and multiclass stacking work cleanly", {
  # Disjoint spatial fold holdout never shares a fold or plot_id across train & val
  folds <- rep(1:4, each = 50L)
  y_bin <- rep(c(0L, 1L), length.out = 200L)
  val_idx <- select_spatial_es_val_idx(
    n_obs = 200L,
    y_vec = y_bin,
    task = "binary",
    val_groups = folds,
    seed = 42L
  )
  tr_idx <- setdiff(seq_len(200L), val_idx)
  expect_length(intersect(unique(folds[val_idx]), unique(folds[tr_idx])), 0L)
  expect_equal(length(val_idx), 50L)

  # fast_bake_recipe preserves NAs when impute = FALSE and imputes when impute = TRUE
  df_tr <- tibble::tibble(a = c(1, 2, NA, 4, 5), b = c(10, 20, 30, NA, 50))
  rec <- recipes::recipe(~., data = df_tr) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(training = df_tr)
  b_imp <- fast_bake_recipe(rec, df_tr, impute = TRUE)
  b_raw <- fast_bake_recipe(rec, df_tr, impute = FALSE)
  expect_false(anyNA(b_imp))
  expect_true(is.na(b_raw$a[[3]]) && is.na(b_raw$b[[4]]))

  # Multiclass convex weights favor calibrated model over uniform noise
  lvls <- c("a", "b", "c")
  truth <- rep(lvls, each = 40L)
  p_good <- matrix(0.1, nrow = 120L, ncol = 3L, dimnames = list(NULL, lvls))
  p_good[cbind(seq_len(120L), match(truth, lvls))] <- 0.8
  p_bad <- matrix(1 / 3, nrow = 120L, ncol = 3L, dimnames = list(NULL, lvls))
  w_mc <- fit_convex_multiclass_weights(
    list(good = p_good, bad = p_bad),
    truth,
    lvls
  )
  expect_equal(sum(w_mc), 1.0, tolerance = 1e-8)
  expect_gt(w_mc[["good"]], 0.9)
})

test_that("Step 4 visit-normalized weights and compositional BA shares preserve exact additivity", {
  # Repeat-visit weight normalization: 4-visit exact plot sums to same weight as 1-visit exact plot
  w_df <- tibble::tibble(
    plot_id = c("p_rep", "p_rep", "p_rep", "p_rep", "p_one", "p_fuz"),
    coord_precision = c("exact", "exact", "exact", "exact", "exact", "fuzzed")
  )
  w_norm <- compute_plot_visit_weights(
    w_df,
    exact_weight = 3.0,
    normalize_visits = TRUE
  )
  expect_equal(sum(w_norm[w_df$plot_id == "p_rep"]), 3.0, tolerance = 1e-8)
  expect_equal(sum(w_norm[w_df$plot_id == "p_one"]), 3.0, tolerance = 1e-8)
  expect_equal(w_norm[w_df$plot_id == "p_fuz"], 1.0, tolerance = 1e-8)
  expect_null(compute_plot_visit_weights(
    tibble::tibble(
      plot_id = c("a", "b"),
      coord_precision = c("fuzzed", "fuzzed")
    ),
    exact_weight = 1.0,
    normalize_visits = TRUE
  ))

  # Compact 2-group compositional BA share workflow (including sparse constant-share fallback)
  set.seed(2027)
  n <- 110L
  elev <- runif(n, 2000, 3400)
  ndvi <- runif(n, 0.1, 0.85)
  pres_a <- rbinom(n, 1, plogis((elev - 2650) / 140 + 2.5 * (ndvi - 0.3)))
  pres_b <- rbinom(n, 1, plogis((2700 - elev) / 140 + 2.5 * (ndvi - 0.3)))
  ba_a <- ifelse(pres_a == 1L, exp(1.2 + (elev - 2500) / 800), 0.0)
  ba_b <- ifelse(pres_b == 1L, exp(1.0 + (3000 - elev) / 800), 0.0)
  tot_ba <- ba_a + ba_b

  pts <- tibble::tibble(
    plot_id = sprintf("p:%03d", seq_len(n)),
    source = "fia",
    source_plot_id = sprintf("sp:%03d", seq_len(n)),
    obs_year = ifelse(seq_len(n) <= 95L, 2022L, 2024L),
    coord_precision = ifelse(seq_len(n) %% 4L == 0L, "exact", "fuzzed"),
    ecoregion_l3 = "Southern Rockies",
    in_pilot_aoi = seq_len(n) <= 80L,
    elev_m = elev,
    ls_ndvi = ndvi,
    ls_ndvi_f500 = ndvi * 0.9 + 0.05,
    pres_spruce_fir = pres_a,
    ba_spruce_fir = ba_a,
    pres_aspen = pres_b,
    ba_aspen = ba_b,
    total_tree_ba_m2_ha = tot_ba,
    dominant_tree_group = ifelse(
      tot_ba <= 0,
      "non_forest",
      ifelse(ba_a >= ba_b, "spruce_fir", "aspen")
    ),
    px = runif(n, -950000, -850000),
    py = runif(n, 1700000, 1900000)
  ) |>
    sf::st_as_sf(coords = c("px", "py"), crs = "EPSG:5070")

  sp <- make_spatial_temporal_splits(
    pts,
    target_col = NULL,
    v = 3L,
    block_size_m = 30000,
    temporal_holdout_year = 2024L,
    seed = 2027L
  )
  preds <- c("elev_m", "ls_ndvi", "ls_ndvi_f500")
  m_s1_a <- fit_tree_hurdle_group(
    sp,
    group_id = "spruce_fir",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    fit_stage2 = FALSE,
    num_trees = 40L,
    seed = 2027L,
    num_threads = 2L
  )
  m_s1_b <- fit_tree_hurdle_group(
    sp,
    group_id = "aspen",
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    fit_stage2 = FALSE,
    num_trees = 40L,
    seed = 2027L,
    num_threads = 2L
  )
  expect_identical(m_s1_a$stage2_mode, "stage1_only")
  expect_null(m_s1_a$final_stage2_fits)

  m_tot <- fit_total_tree_ba(
    sp,
    predictor_cols = preds,
    engines = c("ranger", "lightgbm", "xgboost"),
    hurdle = TRUE,
    exact_weight = 3.0,
    normalize_visits = TRUE,
    num_trees = 40L,
    seed = 2027L,
    num_threads = 2L
  )
  expect_true(".pred_total_ba_cond" %in% names(m_tot$cv_predictions))

  comp_models <- fit_compositional_ba_shares(
    splits_obj = sp,
    group_models = list(m_s1_a, m_s1_b),
    total_ba_model = m_tot,
    top_k_stand = 5L,
    min_pos_ba = 15L,
    engines = c("ranger", "lightgbm", "xgboost"),
    exact_weight = 3.0,
    normalize_visits = TRUE,
    num_trees = 40L,
    seed = 2027L,
    num_threads = 2L
  )
  expect_identical(comp_models[[1]]$stage2_mode, "compositional_share")
  expect_equal(nrow(comp_models[[1]]$stage2_comparison), 5L)
  expect_false(is.null(comp_models[[1]]$cond_ba_cv_metrics_sr))
  expect_false(is.null(comp_models[[1]]$temporal_cond_ba_metrics))

  # Exact additivity on fresh data
  new_df <- sf::st_drop_geometry(pts)[1:10, ]
  pmat <- cbind(
    spruce_fir = predict_tree_presence_group_df(comp_models[[1]], new_df),
    aspen = predict_tree_presence_group_df(comp_models[[2]], new_df)
  )
  tot_res <- predict_total_tree_ba_df(m_tot, new_df, return_components = TRUE)
  pr_comp <- predict_compositional_ba_shares_df(
    group_models = comp_models,
    new_df = new_df,
    prob_matrix = pmat,
    total_ba_vec = tot_res$total_ba,
    total_ba_cond_vec = tot_res$total_ba_cond
  )
  expect_equal(
    as.numeric(rowSums(pr_comp$ba_expected_mat)),
    as.numeric(tot_res$total_ba),
    tolerance = 1e-6
  )

  # Community meta classifier temporal holdout works with compositional Stage 2
  m_meta_c <- fit_community_meta_classifier(
    splits_obj = sp,
    group_models = comp_models,
    total_ba_model = m_tot,
    engines = c("ranger", "lightgbm", "xgboost"),
    num_trees = 40L,
    seed = 2027L,
    num_threads = 2L
  )
  expect_false(is.null(m_meta_c$temporal_metrics))
})
