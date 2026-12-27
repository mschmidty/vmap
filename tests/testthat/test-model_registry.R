test_that("register_model_run pins privacy-safe bundle, deduplicates ledger, and reloads cleanly", {
  tmp_dir <- tempfile("vmap_reg_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  board_dir <- file.path(tmp_dir, "board")
  ledger_csv <- file.path(tmp_dir, "runs.csv")
  fake_data <- file.path(tmp_dir, "staged.qs2")
  writeLines("dummy", fake_data)

  # Compact mock models matching vmap schema (including plot-level tables that MUST be stripped)
  gm <- list(
    group_id = "aspen",
    predictor_cols = c("elev_m", "ls_ndvi"),
    cv_predictions = tibble::tibble(plot_id = "secret_fia_1", .pred_prob = 0.8),
    temporal_predictions = tibble::tibble(
      plot_id = "secret_fia_2",
      .pred_prob = 0.7
    ),
    stage1_weights = c(ranger = 0.5, lightgbm = 0.5)
  )
  tba <- list(
    cv_metrics = tibble::tibble(
      n = 100L,
      rmse = 12.4,
      mae = 9.1,
      rsq = 0.31,
      bias = -0.2
    ),
    cv_predictions = tibble::tibble(plot_id = "secret_fia_1")
  )
  cov_m <- list(
    cv_metrics = tibble::tibble(
      n = 200L,
      rmse = 16.4,
      mae = 12.2,
      rsq = 0.55,
      bias = 0.1
    ),
    cv_metrics_by_source = tibble::tibble(
      source = "blm_aim",
      n = 100L,
      rmse = 12.1,
      rsq = 0.73
    ),
    cv_predictions = tibble::tibble(plot_id = "secret_1")
  )
  hgt_m <- list(
    cv_metrics = tibble::tibble(
      n = 180L,
      rmse = 5.9,
      mae = 4.4,
      rsq = 0.58,
      bias = 0.2
    ),
    temporal_metrics = tibble::tibble(
      n = 40L,
      rmse = 5.4,
      mae = 4.0,
      rsq = 0.64,
      bias = 0.5
    ),
    cv_predictions = tibble::tibble(plot_id = "secret_1")
  )
  meta_m <- list(
    temporal_metrics = tibble::tibble(n = 50L, accuracy = 0.61),
    cv_predictions = tibble::tibble(plot_id = "secret_1")
  )
  comm_eval <- list(
    dominant_method = "meta_classifier",
    dominant_metrics = tibble::tibble(
      n = 200L,
      accuracy = 0.564,
      macro_f1 = 0.411,
      balanced_accuracy = 0.685
    ),
    dominant_metrics_by_precision = tibble::tibble(
      coord_precision = c("exact", "fuzzed"),
      n = c(100L, 100L),
      accuracy = c(0.690, 0.477)
    ),
    total_ba_metrics = tibble::tibble(n = 100L, rmse = 12.6, rsq = 0.312),
    per_group_summary = tibble::tibble(group_id = "aspen", roc_auc = 0.91),
    ensemble_summary = list(
      presence = tibble::tibble(
        model = "convex_stack",
        mean_roc_auc = 0.914,
        mean_pr_auc = 0.680,
        mean_brier = 0.0746,
        mean_log_loss = 0.243
      ),
      cond_ba = tibble::tibble(
        model = "convex_stack",
        mean_rmse = 8.25,
        mean_rsq = 0.0731
      )
    )
  )
  cfg <- list(
    tree_species = list(
      engines = c("ranger", "lightgbm", "xgboost"),
      ensemble_method = "convex_stack",
      ba_transform = "sqrt",
      community_prior_adjust_alpha = 0.30
    )
  )

  r1 <- register_model_run(
    group_models = list(gm),
    total_ba_model = tba,
    cover_tree_model = cov_m,
    canopy_height_model = hgt_m,
    community_meta_model = meta_m,
    community_eval = comm_eval,
    model_config = cfg,
    data_files = fake_data,
    board_path = board_dir,
    pin_name = "test_bundle",
    ledger_path = ledger_csv,
    run_label = "unit test run",
    max_versions = 5L
  )

  expect_true(file.exists(ledger_csv))
  expect_true(nzchar(r1$pin_version))
  expect_equal(nchar(r1$data_fingerprint), 12L)

  # Reloaded bundle strips all plot-level prediction tables (FIA privacy hygiene)
  loaded <- load_model_bundle(
    "test_bundle",
    version = r1$pin_version,
    board_path = board_dir
  )
  expect_null(loaded$group_models[[1]]$cv_predictions)
  expect_null(loaded$group_models[[1]]$temporal_predictions)
  expect_null(loaded$total_ba_model$cv_predictions)
  expect_null(loaded$cover_tree_model$cv_predictions)
  expect_null(loaded$community_meta_model$cv_predictions)
  expect_equal(loaded$provenance$run_label, "unit test run")
  expect_equal(attr(loaded, "pin_meta")$user$metrics$dom_exact_acc, 0.69)

  # Re-registering identical bundle reuses version and does NOT duplicate ledger row
  r2 <- register_model_run(
    group_models = list(gm),
    total_ba_model = tba,
    cover_tree_model = cov_m,
    canopy_height_model = hgt_m,
    community_meta_model = meta_m,
    community_eval = comm_eval,
    model_config = cfg,
    data_files = fake_data,
    board_path = board_dir,
    pin_name = "test_bundle",
    ledger_path = ledger_csv,
    run_label = "unit test run",
    max_versions = 5L
  )
  expect_identical(r2$pin_version, r1$pin_version)
  ledger_tbl <- utils::read.csv(ledger_csv, stringsAsFactors = FALSE)
  expect_equal(nrow(ledger_tbl), 1L)
  expect_equal(ledger_tbl$dom_exact_acc[[1]], 0.69)
  expect_equal(ledger_tbl$cover_tree_aim_rsq[[1]], 0.73)
  expect_true(all(
    c(
      "cond_ba_rsq_trad",
      "total_ba_rec_rsq_trad",
      "sr_dom_acc",
      "sr_dom_macro_f1",
      "sr_total_ba_rec_rsq_trad",
      "dom_temp_unseen_acc"
    ) %in%
      names(ledger_tbl)
  ))
})

test_that("write_prediction_metadata writes provenance JSON and manages latest symlink", {
  tmp_dir <- tempfile("vmap_pred_meta_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  v1_dir <- file.path(tmp_dir, "20261225T210000Z-aaa11")
  m1 <- write_prediction_metadata(
    version_dir = v1_dir,
    pin_version = "20261225T210000Z-aaa11",
    meta = list(run_label = "run 1", year = 2024L),
    update_latest = TRUE
  )
  expect_true(file.exists(m1))
  j1 <- jsonlite::read_json(m1)
  expect_equal(j1$pin_version, "20261225T210000Z-aaa11")
  expect_equal(j1$run_label, "run 1")
  expect_equal(
    as.character(Sys.readlink(file.path(tmp_dir, "latest"))),
    "20261225T210000Z-aaa11"
  )

  # Writing an older backfill with update_latest = FALSE preserves latest symlink
  v0_dir <- file.path(tmp_dir, "20261225T100000Z-00000")
  write_prediction_metadata(
    version_dir = v0_dir,
    pin_version = "20261225T100000Z-00000",
    meta = list(run_label = "backfill"),
    update_latest = FALSE
  )
  expect_equal(
    as.character(Sys.readlink(file.path(tmp_dir, "latest"))),
    "20261225T210000Z-aaa11"
  )

  # Newer run with update_latest = TRUE repoints latest symlink cleanly
  v2_dir <- file.path(tmp_dir, "20261225T220000Z-bbb22")
  write_prediction_metadata(
    version_dir = v2_dir,
    pin_version = "20261225T220000Z-bbb22",
    meta = list(run_label = "run 2"),
    update_latest = TRUE
  )
  expect_equal(
    as.character(Sys.readlink(file.path(tmp_dir, "latest"))),
    "20261225T220000Z-bbb22"
  )
})
