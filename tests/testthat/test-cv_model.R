test_that("make_spatial_temporal_splits prevents plot_id leakage and separates temporal holdout", {
  set.seed(42)
  n_plots <- 60L
  xs <- runif(n_plots, -1000000, -800000)
  ys <- runif(n_plots, 1600000, 2000000)
  pids <- sprintf("fia:%03d", seq_len(n_plots))

  # Create two visits per physical plot (2018 & 2022) + a 2024 temporal holdout subset
  df_train1 <- data.frame(
    plot_id = pids,
    source = "fia",
    source_plot_id = paste0(pids, "_2018"),
    obs_year = 2018L,
    ecoregion_l3 = "Southern Rockies",
    canopy_cover_pct = runif(n_plots, 0, 100),
    x = xs,
    y = ys
  )
  df_train2 <- data.frame(
    plot_id = pids,
    source = "fia",
    source_plot_id = paste0(pids, "_2022"),
    obs_year = 2022L,
    ecoregion_l3 = "Southern Rockies",
    canopy_cover_pct = runif(n_plots, 0, 100),
    x = xs,
    y = ys
  )
  df_holdout <- data.frame(
    plot_id = sprintf("aim:%03d", 1:10),
    source = "blm_aim",
    source_plot_id = sprintf("aim_%03d", 1:10),
    obs_year = 2024L,
    ecoregion_l3 = "Southern Rockies",
    canopy_cover_pct = runif(10, 0, 100),
    x = runif(10, -1000000, -800000),
    y = runif(10, 1600000, 2000000)
  )

  pts <- dplyr::bind_rows(df_train1, df_train2, df_holdout) |>
    sf::st_as_sf(coords = c("x", "y"), crs = "EPSG:5070")

  sp <- make_spatial_temporal_splits(
    pts,
    target_col = "canopy_cover_pct",
    v = 5L,
    block_size_m = 50000,
    temporal_holdout_year = 2024L,
    seed = 42L
  )

  expect_equal(nrow(sp$train), 120L)
  expect_equal(nrow(sp$temporal_test), 10L)
  expect_true(all(sp$temporal_test$unseen_plot))

  # Zero plot_id overlap between analysis and assessment in every fold
  for (s in sp$resamples$splits) {
    tr_ids <- unique(rsample::analysis(s)$plot_id)
    te_ids <- unique(rsample::assessment(s)$plot_id)
    expect_length(intersect(tr_ids, te_ids), 0L)
  }
})

test_that("fit_baseline_rf trains quantile forest and evaluates metrics & coverage", {
  set.seed(123)
  n <- 80L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- pmin(pmax(50 + 18 * x1 - 10 * x2 + rnorm(n, 0, 5), 0), 100)

  pts <- tibble::tibble(
    plot_id = sprintf("p:%03d", seq_len(n)),
    source = rep(c("fia", "blm_aim"), length.out = n),
    source_plot_id = sprintf("sp:%03d", seq_len(n)),
    obs_year = ifelse(seq_len(n) <= 65L, 2022L, 2024L),
    ecoregion_l3 = "Southern Rockies",
    canopy_cover_pct = y,
    ls_ndvi = x1,
    elev_m = x2,
    px = runif(n, -950000, -850000),
    py = runif(n, 1700000, 1900000)
  ) |>
    sf::st_as_sf(coords = c("px", "py"), crs = "EPSG:5070")

  sp <- make_spatial_temporal_splits(
    pts,
    target_col = "canopy_cover_pct",
    v = 4L,
    block_size_m = 30000,
    temporal_holdout_year = 2024L,
    seed = 123L
  )

  res <- fit_baseline_rf(
    sp,
    target_col = "canopy_cover_pct",
    predictor_cols = c("ls_ndvi", "elev_m"),
    lower_bound = 0,
    upper_bound = 100,
    num_trees = 100L,
    seed = 123L,
    num_threads = 2L
  )

  expect_gt(res$cv_metrics$rsq, 0.5)
  expect_true(res$cv_metrics$coverage >= 0.5 && res$cv_metrics$coverage <= 1.0)
  expect_true(all(
    res$cv_predictions$.pred >= 0 & res$cv_predictions$.pred <= 100
  ))
  expect_equal(nrow(res$temporal_predictions), 15L)
  expect_equal(nrow(res$cv_metrics_by_source), 2L)
  expect_equal(res$variable_importance$variable[[1]], "ls_ndvi")
})

test_that("evaluate_predictions computes traditional R^2 (1 - SSE/SST) sensitive to bias", {
  df <- tibble::tibble(
    truth = c(10, 20, 30, 40, 50),
    pred_unbiased = c(10, 20, 30, 40, 50),
    pred_biased = c(20, 30, 40, 50, 60)
  )
  m_unb <- evaluate_predictions(df, "truth", "pred_unbiased")
  m_bia <- evaluate_predictions(df, "truth", "pred_biased")

  expect_equal(m_unb$rsq, 1.0)
  expect_equal(m_unb$rsq_trad, 1.0)
  # Constant +10 shift keeps cor^2 == 1.0, while traditional R^2 drops to 0.5
  expect_equal(m_bia$rsq, 1.0)
  expect_equal(m_bia$rsq_trad, 0.5)
  expect_equal(m_bia$bias, 10.0)
})
