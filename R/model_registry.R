#' Open a versioned local `pins` board for `vmap` model bundles
#'
#' Creates `board_path` if needed and opens a versioned folder board via
#' [pins::board_folder()]. Kept as a thin entry point so migrating to a remote
#' board (e.g. `pins::board_s3()`) requires changing only this helper.
#'
#' @param board_path Character directory path for the local `pins` board.
#'   Defaults to `"outputs/model_board"` (git-ignored).
#'
#' @return A `pins` board object with `versioned = TRUE`.
open_model_board <- function(board_path = "outputs/model_board") {
  dir.create(board_path, recursive = TRUE, showWarnings = FALSE)
  pins::board_folder(board_path, versioned = TRUE)
}

#' Register a fitted `vmap` model bundle in `pins` and append to the experiment ledger
#'
#' Strips plot-level prediction tables (`cv_predictions`, `temporal_predictions`)
#' so no plot-level or FIA-derived records are stored inside the pinned artifact,
#' writes a `qs2`-compressed versioned bundle containing all portable prediction
#' models, recipes, calibration constants, config, `sessionInfo()` summary, data
#' fingerprint, and aggregate metrics to `board_path`, optionally prunes old
#' versions beyond `max_versions`, and appends one non-duplicate summary row to
#' the git-tracked CSV ledger at `ledger_path`.
#'
#' @param group_models List of fitted hurdle models from [fit_tree_hurdle_group()].
#' @param total_ba_model Fitted direct total-BA model from [fit_total_tree_ba()].
#' @param cover_tree_model Fitted structural model from [fit_structural_ensemble()].
#' @param canopy_height_model Fitted structural model from [fit_structural_ensemble()].
#' @param community_meta_model Optional fitted meta-classifier from
#'   [fit_community_meta_classifier()].
#' @param community_eval Community evaluation list from
#'   [derive_community_predictions()].
#' @param model_config Parsed list from `config/model.yml`.
#' @param data_files Character vector of staged input data file paths (hashed
#'   into `data_fingerprint` for provenance).
#' @param board_path Character local `pins` board path.
#' @param pin_name Character pin name on the board (e.g. `"vmap_trees_sr"`).
#' @param ledger_path Character path to append-only CSV experiment ledger
#'   (e.g. `"experiments/runs.csv"`).
#' @param run_label Optional human-readable label describing the experiment.
#' @param max_versions Optional integer maximum versions retained on the board
#'   (`NULL` disables pruning). Defaults to `10L`.
#'
#' @return A list with `pin_name`, `pin_version`, `board_path`, `ledger_path`,
#'   `data_fingerprint`, `git_sha`, and `ledger_row` (1-row tibble).
register_model_run <- function(
  group_models,
  total_ba_model,
  cover_tree_model,
  canopy_height_model,
  community_meta_model = NULL,
  forest_mask_model = NULL,
  lidar_height_model = NULL,
  functional_cover_models = NULL,
  shrub_group_models = NULL,
  shrub_group_summary = NULL,
  invasive_group_models = NULL,
  invasive_group_summary = NULL,
  community_eval,
  model_config,
  data_files = character(),
  board_path = "outputs/model_board",
  pin_name = "vmap_trees_sr",
  ledger_path = "experiments/runs.csv",
  run_label = NULL,
  max_versions = 10L
) {
  slim_rec <- function(rec) {
    if (is.null(rec) || !is.list(rec)) {
      return(rec)
    }
    list(
      var_info = rec$var_info,
      steps = lapply(rec$steps, function(st) {
        st$terms <- NULL
        st
      })
    )
  }
  strip_preds <- function(obj) {
    if (is.null(obj) || !is.list(obj)) {
      return(obj)
    }
    obj$cv_predictions <- NULL
    obj$temporal_predictions <- NULL
    obj$train_oof_preds <- NULL
    obj$temporal_preds <- NULL
    if ("final_recipe" %in% names(obj)) {
      obj$final_recipe <- slim_rec(obj$final_recipe)
    }
    if ("final_stage1_recipe" %in% names(obj)) {
      obj$final_stage1_recipe <- slim_rec(obj$final_stage1_recipe)
    }
    if ("final_stage2_recipe" %in% names(obj)) {
      obj$final_stage2_recipe <- slim_rec(obj$final_stage2_recipe)
    }
    obj
  }

  # Git SHA (best-effort; never fails outside a git repo)
  git_sha <- tryCatch(
    {
      sha <- trimws(system2(
        "git",
        c("rev-parse", "--short", "HEAD"),
        stdout = TRUE,
        stderr = FALSE
      ))
      if (length(sha) == 0L || !nzchar(sha[[1]])) "unknown" else sha[[1]]
    },
    error = function(e) "unknown"
  )

  # Compact MD5 fingerprint of staged input files
  valid_files <- sort(unique(data_files[file.exists(data_files)]))
  data_fingerprint <- if (length(valid_files) > 0L) {
    md5s <- tools::md5sum(valid_files)
    tmp_fp <- tempfile("vmap_fp_")
    on.exit(unlink(tmp_fp), add = TRUE)
    writeLines(paste(basename(names(md5s)), unname(md5s), sep = "="), tmp_fp)
    substr(unname(tools::md5sum(tmp_fp)), 1L, 12L)
  } else {
    NA_character_
  }

  # Compact session info snapshot (R + key modeling/spatial packages)
  key_pkgs <- c(
    "terra",
    "sf",
    "ranger",
    "lightgbm",
    "xgboost",
    "recipes",
    "spatialsample",
    "targets",
    "pins",
    "qs2"
  )
  pkg_vers <- stats::setNames(
    vapply(
      key_pkgs,
      function(p) {
        if (requireNamespace(p, quietly = TRUE)) {
          as.character(utils::packageVersion(p))
        } else {
          NA_character_
        }
      },
      character(1)
    ),
    key_pkgs
  )
  session_snap <- list(
    r_version = R.version.string,
    platform = R.version$platform,
    packages = pkg_vers
  )

  # Extract key aggregate metrics safely
  get_val <- function(df, col) {
    if (
      is.null(df) || !is.data.frame(df) || nrow(df) == 0L || !col %in% names(df)
    ) {
      return(NA_real_)
    }
    as.numeric(df[[col]][[1]])
  }

  ens_method <- model_config$tree_species$ensemble_method %||% "convex_stack"
  pres_row <- community_eval$ensemble_summary$presence
  pres_row <- pres_row[pres_row$model == ens_method, , drop = FALSE]
  ba_row <- community_eval$ensemble_summary$cond_ba
  ba_row <- ba_row[ba_row$model == ens_method, , drop = FALSE]

  dom_prec <- community_eval$dominant_metrics_by_precision
  dom_exact <- if (!is.null(dom_prec)) {
    dom_prec[dom_prec$coord_precision == "exact", , drop = FALSE]
  } else {
    NULL
  }
  dom_fuzzed <- if (!is.null(dom_prec)) {
    dom_prec[dom_prec$coord_precision == "fuzzed", , drop = FALSE]
  } else {
    NULL
  }

  cov_src <- cover_tree_model$cv_metrics_by_source
  cov_aim <- if (!is.null(cov_src)) {
    cov_src[cov_src$source == "blm_aim", , drop = FALSE]
  } else {
    NULL
  }

  dom_sr_prec <- community_eval$dominant_metrics_sr_by_precision
  dom_sr_exact <- if (!is.null(dom_sr_prec)) {
    dom_sr_prec[dom_sr_prec$coord_precision == "exact", , drop = FALSE]
  } else {
    NULL
  }
  dom_sr_fuzzed <- if (!is.null(dom_sr_prec)) {
    dom_sr_prec[dom_sr_prec$coord_precision == "fuzzed", , drop = FALSE]
  } else {
    NULL
  }

  cov_sr_src <- cover_tree_model$cv_metrics_sr_by_source
  cov_sr_aim <- if (!is.null(cov_sr_src)) {
    cov_sr_src[cov_sr_src$source == "blm_aim", , drop = FALSE]
  } else {
    NULL
  }

  pgs <- community_eval$per_group_summary
  sr_pres_roc <- if (!is.null(pgs) && "sr_roc_auc" %in% names(pgs)) {
    mean(pgs$sr_roc_auc, na.rm = TRUE)
  } else {
    NA_real_
  }
  sr_pres_pr <- if (!is.null(pgs) && "sr_pr_auc" %in% names(pgs)) {
    mean(pgs$sr_pr_auc, na.rm = TRUE)
  } else {
    NA_real_
  }
  if (is.nan(sr_pres_roc)) {
    sr_pres_roc <- NA_real_
  }
  if (is.nan(sr_pres_pr)) {
    sr_pres_pr <- NA_real_
  }

  metrics_summary <- list(
    n_plots_train = as.integer(get_val(community_eval$dominant_metrics, "n")),
    n_predictors = length(group_models[[1]]$predictor_cols),
    pres_roc_auc = round(get_val(pres_row, "mean_roc_auc"), 4),
    pres_pr_auc = round(get_val(pres_row, "mean_pr_auc"), 4),
    pres_brier = round(get_val(pres_row, "mean_brier"), 5),
    pres_log_loss = round(get_val(pres_row, "mean_log_loss"), 4),
    cond_ba_rmse = round(get_val(ba_row, "mean_rmse"), 3),
    cond_ba_rsq = round(get_val(ba_row, "mean_rsq"), 4),
    total_ba_direct_rmse = round(get_val(total_ba_model$cv_metrics, "rmse"), 3),
    total_ba_direct_rsq = round(get_val(total_ba_model$cv_metrics, "rsq"), 4),
    total_ba_rec_rmse = round(
      get_val(community_eval$total_ba_metrics, "rmse"),
      3
    ),
    total_ba_rec_rsq = round(
      get_val(community_eval$total_ba_metrics, "rsq"),
      4
    ),
    dom_acc = round(get_val(community_eval$dominant_metrics, "accuracy"), 4),
    dom_macro_f1 = round(
      get_val(community_eval$dominant_metrics, "macro_f1"),
      4
    ),
    dom_bal_acc = round(
      get_val(community_eval$dominant_metrics, "balanced_accuracy"),
      4
    ),
    dom_exact_acc = round(get_val(dom_exact, "accuracy"), 4),
    dom_fuzzed_acc = round(get_val(dom_fuzzed, "accuracy"), 4),
    dom_temp_acc = round(
      if (!is.null(community_meta_model)) {
        get_val(community_meta_model$temporal_metrics, "accuracy")
      } else {
        NA_real_
      },
      4
    ),
    cover_tree_rmse = round(get_val(cover_tree_model$cv_metrics, "rmse"), 3),
    cover_tree_rsq = round(get_val(cover_tree_model$cv_metrics, "rsq"), 4),
    cover_tree_aim_rmse = round(get_val(cov_aim, "rmse"), 3),
    cover_tree_aim_rsq = round(get_val(cov_aim, "rsq"), 4),
    height_rmse = round(get_val(canopy_height_model$cv_metrics, "rmse"), 3),
    height_rsq = round(get_val(canopy_height_model$cv_metrics, "rsq"), 4),
    height_temp_rmse = round(
      get_val(canopy_height_model$temporal_metrics, "rmse"),
      3
    ),
    height_temp_rsq = round(
      get_val(canopy_height_model$temporal_metrics, "rsq"),
      4
    ),
    cond_ba_rsq_trad = round(get_val(ba_row, "mean_rsq_trad"), 4),
    total_ba_direct_rsq_trad = round(
      get_val(total_ba_model$cv_metrics, "rsq_trad"),
      4
    ),
    total_ba_rec_rsq_trad = round(
      get_val(community_eval$total_ba_metrics, "rsq_trad"),
      4
    ),
    total_ba_rec_bias = round(
      get_val(community_eval$total_ba_metrics, "bias"),
      3
    ),
    cover_tree_rsq_trad = round(
      get_val(cover_tree_model$cv_metrics, "rsq_trad"),
      4
    ),
    cover_tree_aim_rsq_trad = round(get_val(cov_aim, "rsq_trad"), 4),
    height_rsq_trad = round(
      get_val(canopy_height_model$cv_metrics, "rsq_trad"),
      4
    ),
    height_temp_rsq_trad = round(
      get_val(canopy_height_model$temporal_metrics, "rsq_trad"),
      4
    ),
    sr_n_plots_train = as.integer(get_val(
      community_eval$dominant_metrics_sr,
      "n"
    )),
    sr_pres_roc_auc = round(sr_pres_roc, 4),
    sr_pres_pr_auc = round(sr_pres_pr, 4),
    sr_dom_acc = round(
      get_val(community_eval$dominant_metrics_sr, "accuracy"),
      4
    ),
    sr_dom_macro_f1 = round(
      get_val(community_eval$dominant_metrics_sr, "macro_f1"),
      4
    ),
    sr_dom_bal_acc = round(
      get_val(community_eval$dominant_metrics_sr, "balanced_accuracy"),
      4
    ),
    sr_dom_exact_acc = round(get_val(dom_sr_exact, "accuracy"), 4),
    sr_dom_fuzzed_acc = round(get_val(dom_sr_fuzzed, "accuracy"), 4),
    sr_cover_tree_aim_rmse = round(get_val(cov_sr_aim, "rmse"), 3),
    sr_cover_tree_aim_rsq_trad = round(get_val(cov_sr_aim, "rsq_trad"), 4),
    sr_height_rmse = round(
      get_val(canopy_height_model$cv_metrics_sr, "rmse"),
      3
    ),
    sr_height_rsq_trad = round(
      get_val(canopy_height_model$cv_metrics_sr, "rsq_trad"),
      4
    ),
    sr_total_ba_rec_rmse = round(
      get_val(community_eval$total_ba_metrics_sr, "rmse"),
      3
    ),
    sr_total_ba_rec_rsq_trad = round(
      get_val(community_eval$total_ba_metrics_sr, "rsq_trad"),
      4
    ),
    sr_total_ba_rec_bias = round(
      get_val(community_eval$total_ba_metrics_sr, "bias"),
      3
    ),
    dom_temp_unseen_acc = round(
      if (!is.null(community_meta_model)) {
        get_val(community_meta_model$temporal_metrics_unseen, "accuracy")
      } else {
        NA_real_
      },
      4
    ),
    height_temp_unseen_rmse = round(
      get_val(canopy_height_model$temporal_metrics_unseen, "rmse"),
      3
    ),
    height_temp_unseen_rsq_trad = round(
      get_val(canopy_height_model$temporal_metrics_unseen, "rsq_trad"),
      4
    ),
    sr_shrub_rmse = round(
      get_val(functional_cover_models$cover_shrub_pct$cv_metrics_sr, "rmse"),
      3
    ),
    sr_shrub_rsq_trad = round(
      get_val(
        functional_cover_models$cover_shrub_pct$cv_metrics_sr,
        "rsq_trad"
      ),
      4
    ),
    sr_pgrass_rmse = round(
      get_val(
        functional_cover_models$cover_peren_grass_pct$cv_metrics_sr,
        "rmse"
      ),
      3
    ),
    sr_pgrass_rsq_trad = round(
      get_val(
        functional_cover_models$cover_peren_grass_pct$cv_metrics_sr,
        "rsq_trad"
      ),
      4
    ),
    sr_agrass_rmse = round(
      get_val(
        functional_cover_models$cover_ann_grass_pct$cv_metrics_sr,
        "rmse"
      ),
      3
    ),
    sr_agrass_rsq_trad = round(
      get_val(
        functional_cover_models$cover_ann_grass_pct$cv_metrics_sr,
        "rsq_trad"
      ),
      4
    ),
    sr_forb_rmse = round(
      get_val(functional_cover_models$cover_forb_pct$cv_metrics_sr, "rmse"),
      3
    ),
    sr_forb_rsq_trad = round(
      get_val(functional_cover_models$cover_forb_pct$cv_metrics_sr, "rsq_trad"),
      4
    ),
    sr_bare_rmse = round(
      get_val(
        functional_cover_models$cover_bare_soil_pct$cv_metrics_sr,
        "rmse"
      ),
      3
    ),
    sr_bare_rsq_trad = round(
      get_val(
        functional_cover_models$cover_bare_soil_pct$cv_metrics_sr,
        "rsq_trad"
      ),
      4
    ),
    sr_shrub_sp_roc_auc = if (
      !is.null(shrub_group_summary) &&
        "sr_roc_auc" %in% names(shrub_group_summary)
    ) {
      round(mean(shrub_group_summary$sr_roc_auc, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    sr_shrub_sp_pr_auc = if (
      !is.null(shrub_group_summary) &&
        "sr_pr_auc" %in% names(shrub_group_summary)
    ) {
      round(mean(shrub_group_summary$sr_pr_auc, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    sr_shrub_sp_rmse = if (
      !is.null(shrub_group_summary) &&
        "sr_rmse" %in% names(shrub_group_summary)
    ) {
      round(mean(shrub_group_summary$sr_rmse, na.rm = TRUE), 3)
    } else {
      NA_real_
    },
    sr_shrub_sp_rsq_trad = if (
      !is.null(shrub_group_summary) &&
        "sr_rsq_trad" %in% names(shrub_group_summary)
    ) {
      round(mean(shrub_group_summary$sr_rsq_trad, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    inv_sp_roc_auc = if (
      !is.null(invasive_group_summary) &&
        "roc_auc" %in% names(invasive_group_summary)
    ) {
      round(mean(invasive_group_summary$roc_auc, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    inv_sp_pr_auc = if (
      !is.null(invasive_group_summary) &&
        "pr_auc" %in% names(invasive_group_summary)
    ) {
      round(mean(invasive_group_summary$pr_auc, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    inv_sp_rmse = if (
      !is.null(invasive_group_summary) &&
        "rmse" %in% names(invasive_group_summary)
    ) {
      round(mean(invasive_group_summary$rmse, na.rm = TRUE), 3)
    } else {
      NA_real_
    },
    inv_sp_rsq_trad = if (
      !is.null(invasive_group_summary) &&
        "rsq_trad" %in% names(invasive_group_summary)
    ) {
      round(mean(invasive_group_summary$rsq_trad, na.rm = TRUE), 4)
    } else {
      NA_real_
    },
    cheatgrass_roc_auc = if (
      !is.null(invasive_group_summary) &&
        "cheatgrass" %in% invasive_group_summary$group_id
    ) {
      round(
        invasive_group_summary$roc_auc[
          invasive_group_summary$group_id == "cheatgrass"
        ][[1L]],
        4
      )
    } else {
      NA_real_
    },
    cheatgrass_rsq_trad = if (
      !is.null(invasive_group_summary) &&
        "cheatgrass" %in% invasive_group_summary$group_id
    ) {
      round(
        invasive_group_summary$rsq_trad[
          invasive_group_summary$group_id == "cheatgrass"
        ][[1L]],
        4
      )
    } else {
      NA_real_
    }
  )

  # Assemble privacy-safe portable model bundle (ready for predict_tree_species_tile)
  bundle <- list(
    group_models = purrr::map(group_models, strip_preds),
    total_ba_model = strip_preds(total_ba_model),
    cover_tree_model = strip_preds(cover_tree_model),
    canopy_height_model = strip_preds(canopy_height_model),
    community_meta_model = strip_preds(community_meta_model),
    forest_mask_model = strip_preds(forest_mask_model),
    lidar_height_model = strip_preds(lidar_height_model),
    functional_cover_models = if (!is.null(functional_cover_models)) {
      purrr::map(functional_cover_models, strip_preds)
    } else {
      NULL
    },
    shrub_group_models = if (!is.null(shrub_group_models)) {
      purrr::map(shrub_group_models, strip_preds)
    } else {
      NULL
    },
    shrub_group_summary = shrub_group_summary,
    invasive_group_models = if (!is.null(invasive_group_models)) {
      purrr::map(invasive_group_models, strip_preds)
    } else {
      NULL
    },
    invasive_group_summary = invasive_group_summary,
    community_summary = list(
      dominant_method = community_eval$dominant_method,
      dominant_metrics = community_eval$dominant_metrics,
      dominant_metrics_sr = community_eval$dominant_metrics_sr,
      dominant_metrics_by_precision = community_eval$dominant_metrics_by_precision,
      dominant_metrics_sr_by_precision = community_eval$dominant_metrics_sr_by_precision,
      total_ba_metrics = community_eval$total_ba_metrics,
      total_ba_metrics_sr = community_eval$total_ba_metrics_sr,
      per_group_summary = community_eval$per_group_summary,
      ensemble_summary = community_eval$ensemble_summary
    ),
    model_config = model_config,
    provenance = list(
      git_sha = git_sha,
      data_fingerprint = data_fingerprint,
      run_label = if (is.null(run_label) || !nzchar(run_label)) {
        NA_character_
      } else {
        as.character(run_label)
      },
      session_info = session_snap
    )
  )

  board <- open_model_board(board_path)
  pin_meta <- list(
    git_sha = git_sha,
    data_fingerprint = data_fingerprint,
    run_label = bundle$provenance$run_label,
    metrics = metrics_summary,
    r_version = paste0(R.version$major, ".", R.version$minor)
  )
  pins::pin_write(
    board = board,
    x = bundle,
    name = pin_name,
    type = "qs2",
    title = paste0(
      "vmap tree species & forest structure bundle (",
      pin_name,
      ")"
    ),
    description = if (is.na(bundle$provenance$run_label)) {
      paste("Git", git_sha)
    } else {
      paste(bundle$provenance$run_label, "| git", git_sha)
    },
    metadata = pin_meta,
    force_identical_write = FALSE
  )

  vers <- pins::pin_versions(board, pin_name)
  latest_version <- vers$version[[nrow(vers)]]

  if (!is.null(max_versions) && is.finite(max_versions) && max_versions > 0L) {
    pins::pin_versions_prune(board, pin_name, n = as.integer(max_versions))
  }

  run_ts <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  row_df <- tibble::tibble(
    run_timestamp = run_ts,
    run_label = if (is.na(bundle$provenance$run_label)) {
      pin_name
    } else {
      bundle$provenance$run_label
    },
    git_sha = git_sha,
    pin_name = pin_name,
    pin_version = latest_version,
    data_fingerprint = data_fingerprint,
    n_plots_train = metrics_summary$n_plots_train,
    n_predictors = metrics_summary$n_predictors,
    engines = paste(unlist(model_config$tree_species$engines), collapse = "+"),
    ba_transform = as.character(
      model_config$tree_species$ba_transform %||% "sqrt"
    ),
    prior_adjust_alpha = as.numeric(
      model_config$tree_species$community_prior_adjust_alpha %||% NA_real_
    ),
    pres_roc_auc = metrics_summary$pres_roc_auc,
    pres_pr_auc = metrics_summary$pres_pr_auc,
    pres_brier = metrics_summary$pres_brier,
    pres_log_loss = metrics_summary$pres_log_loss,
    cond_ba_rmse = metrics_summary$cond_ba_rmse,
    cond_ba_rsq = metrics_summary$cond_ba_rsq,
    total_ba_direct_rmse = metrics_summary$total_ba_direct_rmse,
    total_ba_direct_rsq = metrics_summary$total_ba_direct_rsq,
    total_ba_rec_rmse = metrics_summary$total_ba_rec_rmse,
    total_ba_rec_rsq = metrics_summary$total_ba_rec_rsq,
    dom_acc = metrics_summary$dom_acc,
    dom_macro_f1 = metrics_summary$dom_macro_f1,
    dom_bal_acc = metrics_summary$dom_bal_acc,
    dom_exact_acc = metrics_summary$dom_exact_acc,
    dom_fuzzed_acc = metrics_summary$dom_fuzzed_acc,
    dom_temp_acc = metrics_summary$dom_temp_acc,
    cover_tree_rmse = metrics_summary$cover_tree_rmse,
    cover_tree_rsq = metrics_summary$cover_tree_rsq,
    cover_tree_aim_rmse = metrics_summary$cover_tree_aim_rmse,
    cover_tree_aim_rsq = metrics_summary$cover_tree_aim_rsq,
    height_rmse = metrics_summary$height_rmse,
    height_rsq = metrics_summary$height_rsq,
    height_temp_rmse = metrics_summary$height_temp_rmse,
    height_temp_rsq = metrics_summary$height_temp_rsq,
    r_version = paste0(R.version$major, ".", R.version$minor),
    cond_ba_rsq_trad = metrics_summary$cond_ba_rsq_trad,
    total_ba_direct_rsq_trad = metrics_summary$total_ba_direct_rsq_trad,
    total_ba_rec_rsq_trad = metrics_summary$total_ba_rec_rsq_trad,
    total_ba_rec_bias = metrics_summary$total_ba_rec_bias,
    cover_tree_rsq_trad = metrics_summary$cover_tree_rsq_trad,
    cover_tree_aim_rsq_trad = metrics_summary$cover_tree_aim_rsq_trad,
    height_rsq_trad = metrics_summary$height_rsq_trad,
    height_temp_rsq_trad = metrics_summary$height_temp_rsq_trad,
    sr_n_plots_train = metrics_summary$sr_n_plots_train,
    sr_pres_roc_auc = metrics_summary$sr_pres_roc_auc,
    sr_pres_pr_auc = metrics_summary$sr_pres_pr_auc,
    sr_dom_acc = metrics_summary$sr_dom_acc,
    sr_dom_macro_f1 = metrics_summary$sr_dom_macro_f1,
    sr_dom_bal_acc = metrics_summary$sr_dom_bal_acc,
    sr_dom_exact_acc = metrics_summary$sr_dom_exact_acc,
    sr_dom_fuzzed_acc = metrics_summary$sr_dom_fuzzed_acc,
    sr_cover_tree_aim_rmse = metrics_summary$sr_cover_tree_aim_rmse,
    sr_cover_tree_aim_rsq_trad = metrics_summary$sr_cover_tree_aim_rsq_trad,
    sr_height_rmse = metrics_summary$sr_height_rmse,
    sr_height_rsq_trad = metrics_summary$sr_height_rsq_trad,
    sr_total_ba_rec_rmse = metrics_summary$sr_total_ba_rec_rmse,
    sr_total_ba_rec_rsq_trad = metrics_summary$sr_total_ba_rec_rsq_trad,
    sr_total_ba_rec_bias = metrics_summary$sr_total_ba_rec_bias,
    dom_temp_unseen_acc = metrics_summary$dom_temp_unseen_acc,
    height_temp_unseen_rmse = metrics_summary$height_temp_unseen_rmse,
    height_temp_unseen_rsq_trad = metrics_summary$height_temp_unseen_rsq_trad,
    sr_shrub_rmse = metrics_summary$sr_shrub_rmse,
    sr_shrub_rsq_trad = metrics_summary$sr_shrub_rsq_trad,
    sr_pgrass_rmse = metrics_summary$sr_pgrass_rmse,
    sr_pgrass_rsq_trad = metrics_summary$sr_pgrass_rsq_trad,
    sr_agrass_rmse = metrics_summary$sr_agrass_rmse,
    sr_agrass_rsq_trad = metrics_summary$sr_agrass_rsq_trad,
    sr_forb_rmse = metrics_summary$sr_forb_rmse,
    sr_forb_rsq_trad = metrics_summary$sr_forb_rsq_trad,
    sr_bare_rmse = metrics_summary$sr_bare_rmse,
    sr_bare_rsq_trad = metrics_summary$sr_bare_rsq_trad,
    sr_shrub_sp_roc_auc = metrics_summary$sr_shrub_sp_roc_auc,
    sr_shrub_sp_pr_auc = metrics_summary$sr_shrub_sp_pr_auc,
    sr_shrub_sp_rmse = metrics_summary$sr_shrub_sp_rmse,
    sr_shrub_sp_rsq_trad = metrics_summary$sr_shrub_sp_rsq_trad,
    inv_sp_roc_auc = metrics_summary$inv_sp_roc_auc,
    inv_sp_pr_auc = metrics_summary$inv_sp_pr_auc,
    inv_sp_rmse = metrics_summary$inv_sp_rmse,
    inv_sp_rsq_trad = metrics_summary$inv_sp_rsq_trad,
    cheatgrass_roc_auc = metrics_summary$cheatgrass_roc_auc,
    cheatgrass_rsq_trad = metrics_summary$cheatgrass_rsq_trad
  )

  # Append to CSV ledger cleanly (skipping duplicate pin_version)
  if (!is.null(ledger_path) && nzchar(ledger_path)) {
    dir.create(dirname(ledger_path), recursive = TRUE, showWarnings = FALSE)
    if (file.exists(ledger_path)) {
      prev <- utils::read.csv(
        ledger_path,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA")
      )
      already_logged <- "pin_version" %in%
        names(prev) &&
        !is.na(latest_version) &&
        any(prev$pin_version == latest_version, na.rm = TRUE)
      if (!already_logged) {
        combined <- dplyr::bind_rows(tibble::as_tibble(prev), row_df)
        utils::write.csv(combined, ledger_path, row.names = FALSE)
      }
    } else {
      utils::write.csv(row_df, ledger_path, row.names = FALSE)
    }
  }

  list(
    pin_name = pin_name,
    pin_version = latest_version,
    board_path = board_path,
    ledger_path = ledger_path,
    data_fingerprint = data_fingerprint,
    git_sha = git_sha,
    ledger_row = row_df
  )
}

#' Load a versioned `vmap` model bundle from the `pins` board
#'
#' Reads the latest or a specific `version` of `pin_name` from `board_path`,
#' returning all portable models ready for [predict_tree_species_tile()] along
#' with provenance and aggregate metrics.
#'
#' @param pin_name Character pin name (`"vmap_trees_sr"`).
#' @param version Optional character pin version ID (see [pins::pin_versions()]);
#'   `NULL` loads the latest version.
#' @param board_path Character `pins` board folder path.
#'
#' @return The stored model bundle list with `attr(out, "pin_meta")` attached.
load_model_bundle <- function(
  pin_name = "vmap_trees_sr",
  version = NULL,
  board_path = "outputs/model_board"
) {
  board <- open_model_board(board_path)
  bundle <- pins::pin_read(board, name = pin_name, version = version)
  attr(bundle, "pin_meta") <- pins::pin_meta(
    board,
    name = pin_name,
    version = version
  )
  bundle
}

#' Write prediction provenance metadata and update a `latest` symlink
#'
#' Writes `prediction_meta.json` inside `version_dir` recording the `pins`
#' version, run label, git SHA, data fingerprint, prediction year, and inference
#' flags, and optionally points `file.path(dirname(version_dir), "latest")` at
#' `basename(version_dir)` via a relative symlink.
#'
#' @param version_dir Character path to a versioned prediction directory
#'   (e.g. `"outputs/predictions/sr_2024/20261225T220541Z-e2acc"`).
#' @param pin_version Character `pins` version string.
#' @param meta Named list of provenance fields (e.g. `run_label`, `git_sha`,
#'   `data_fingerprint`, `year`, `options`).
#' @param update_latest Logical; if `TRUE`, create/replace the sibling `latest`
#'   symlink to point to `basename(version_dir)`. Defaults to `TRUE`.
#'
#' @return Character path to the written `prediction_meta.json` file.
write_prediction_metadata <- function(
  version_dir,
  pin_version,
  meta = list(),
  update_latest = TRUE
) {
  dir.create(version_dir, recursive = TRUE, showWarnings = FALSE)
  payload <- utils::modifyList(
    list(
      pin_version = as.character(pin_version),
      created_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    ),
    meta
  )
  meta_path <- file.path(version_dir, "prediction_meta.json")
  jsonlite::write_json(
    payload,
    path = meta_path,
    auto_unbox = TRUE,
    pretty = TRUE,
    null = "null"
  )

  if (isTRUE(update_latest)) {
    latest_link <- file.path(dirname(version_dir), "latest")
    existing_target <- Sys.readlink(latest_link)
    if (!is.na(existing_target) && nzchar(existing_target)) {
      unlink(latest_link)
    }
    if (!file.exists(latest_link)) {
      file.symlink(basename(version_dir), latest_link)
    }
  }
  meta_path
}

#' Predict a cached covariate tile from any versioned `pins` model bundle
#'
#' Loads the specified `version` (or latest when `NULL`) from `board_path`,
#' reproduces its exact historical post-processing defaults (`smooth_forest_probs`
#' and `water_barren_gate`) unless explicitly overridden, writes ZSTD COGs and
#' QGIS `.qml` symbology under `file.path(pred_root_dir, pin_version)` (or
#' `file.path(pred_root_dir, pin_version, tile_id)` when `tile_id` is supplied),
#' stamps `prediction_meta.json`, rebuilds `_mosaic/` VRTs for regional tiles,
#' and optionally updates the sibling `latest` symlink.
#'
#' @param version Optional character `pins` version ID; `NULL` uses latest.
#' @param cov_dir Character directory containing aligned `.tif` covariate COGs.
#' @param pred_root_dir Character base prediction directory (e.g.
#'   `"outputs/predictions/sr_2024"` or `"outputs/predictions/smoke_2024"`).
#' @param year Integer prediction year (e.g. `2024L`).
#' @param group_defs Tibble from [load_tree_species_groups()].
#' @param tile_id Optional character regional tile ID (e.g. `"r12_c09"`). When
#'   supplied, outputs are nested under `<pred_root_dir>/<pin_version>/<tile_id>/`
#'   and `<pred_root_dir>/<pin_version>/_mosaic/` VRTs are built.
#' @param aoi_mask Optional `sf` polygon masking pixels outside the study area.
#' @param pin_name Character pin name (`"vmap_trees_sr"`).
#' @param board_path Character `pins` board directory.
#' @param update_latest Logical; defaults to `is.null(version)` so backfilling
#'   older pins never overwrites the `latest` symlink.
#' @param compute_species_intervals Logical; defaults to `is.null(tile_id)`.
#' @param smooth_forest_probs Optional logical override; `NULL` reproduces the
#'   bundle's recorded config (`FALSE` for pre-smoothing historical pins).
#' @param water_barren_gate Optional logical override; `NULL` enables the gate
#'   when `bundle$forest_mask_model` is present (`FALSE` for pre-gate pins).
#' @param num_threads Integer CPU threads for inference.
#' @param block_nrows Integer rows per streaming chunk.
#'
#' @return A list with `pin_version`, `version_dir`, `out_dir`, `meta_path`,
#'   `outputs`, and optional `mosaics`.
predict_tile_from_pin <- function(
  version = NULL,
  cov_dir,
  pred_root_dir,
  year,
  group_defs,
  tile_id = NULL,
  aoi_mask = NULL,
  pin_name = "vmap_trees_sr",
  board_path = "outputs/model_board",
  update_latest = is.null(version),
  compute_species_intervals = is.null(tile_id),
  smooth_forest_probs = NULL,
  water_barren_gate = NULL,
  developed_gate = TRUE,
  num_threads = 8L,
  block_nrows = 250L
) {
  cov_files <- sort(list.files(cov_dir, pattern = "\\.tif$", full.names = TRUE))
  if (length(cov_files) == 0L) {
    stop("No covariate .tif files found in ", cov_dir, call. = FALSE)
  }

  bundle <- load_model_bundle(
    pin_name = pin_name,
    version = version,
    board_path = board_path
  )
  pin_meta <- attr(bundle, "pin_meta")
  pin_ver <- as.character(
    pin_meta$local$version %||% version %||% "unversioned"
  )

  has_forest_mask <- !is.null(bundle$forest_mask_model)
  use_smooth <- if (is.null(smooth_forest_probs)) {
    isTRUE(bundle$model_config$tree_species$smooth_forest_probs)
  } else {
    isTRUE(smooth_forest_probs)
  }
  use_water_gate <- if (is.null(water_barren_gate)) {
    has_forest_mask
  } else {
    isTRUE(water_barren_gate)
  }
  non_forest_thresh <- bundle$model_config$tree_species$non_forest_prob_thresh %||%
    0.25

  version_dir <- file.path(pred_root_dir, pin_ver)
  is_tiled <- !is.null(tile_id) && nzchar(tile_id)
  out_dir <- if (is_tiled) file.path(version_dir, tile_id) else version_dir
  short_ver <- sub("^.*-", "", pin_ver)
  loc_tag <- if (is_tiled) {
    as.character(tile_id)
  } else {
    sub(sprintf("_%d$", as.integer(year)), "", basename(cov_dir))
  }
  file_tag <- paste0(loc_tag, "_", short_ver)

  outputs <- predict_tree_species_tile(
    cov_stack = cov_files,
    group_models = bundle$group_models,
    group_defs = group_defs,
    year = as.integer(year),
    out_dir = out_dir,
    non_forest_prob_thresh = non_forest_thresh,
    total_ba_model = bundle$total_ba_model,
    cover_tree_model = bundle$cover_tree_model,
    canopy_height_model = bundle$canopy_height_model,
    community_meta_model = bundle$community_meta_model,
    forest_mask_model = bundle$forest_mask_model,
    lidar_height_model = bundle$lidar_height_model,
    functional_cover_models = bundle$functional_cover_models,
    shrub_group_models = bundle$shrub_group_models,
    invasive_group_models = bundle$invasive_group_models,
    smooth_forest_probs = use_smooth,
    water_barren_gate = use_water_gate,
    developed_gate = isTRUE(developed_gate),
    aoi_mask = aoi_mask,
    file_tag = file_tag,
    compute_species_intervals = isTRUE(compute_species_intervals),
    num_threads = num_threads,
    block_nrows = block_nrows
  )

  meta_path <- write_prediction_metadata(
    version_dir = version_dir,
    pin_version = pin_ver,
    meta = list(
      pin_name = pin_name,
      run_label = bundle$provenance$run_label %||% NA_character_,
      git_sha = bundle$provenance$git_sha %||% NA_character_,
      data_fingerprint = bundle$provenance$data_fingerprint %||% NA_character_,
      year = as.integer(year),
      options = list(
        has_forest_mask = has_forest_mask,
        smooth_forest_probs = use_smooth,
        water_barren_gate = use_water_gate,
        developed_gate = isTRUE(developed_gate),
        non_forest_prob_thresh = non_forest_thresh,
        compute_species_intervals = isTRUE(compute_species_intervals)
      )
    ),
    update_latest = isTRUE(update_latest)
  )

  mosaics <- if (is_tiled) {
    build_tile_mosaics(
      pred_root_dir = version_dir,
      year = as.integer(year),
      out_dir = file.path(version_dir, "_mosaic"),
      file_tag = short_ver
    )
  } else {
    character()
  }

  list(
    pin_version = pin_ver,
    version_dir = version_dir,
    out_dir = out_dir,
    meta_path = meta_path,
    outputs = outputs,
    mosaics = mosaics
  )
}
