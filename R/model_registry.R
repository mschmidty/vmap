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
  community_eval,
  model_config,
  data_files = character(),
  board_path = "outputs/model_board",
  pin_name = "vmap_trees_sr",
  ledger_path = "experiments/runs.csv",
  run_label = NULL,
  max_versions = 10L
) {
  strip_preds <- function(obj) {
    if (is.null(obj) || !is.list(obj)) {
      return(obj)
    }
    obj$cv_predictions <- NULL
    obj$temporal_predictions <- NULL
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
    )
  )

  # Assemble privacy-safe portable model bundle (ready for predict_tree_species_tile)
  bundle <- list(
    group_models = purrr::map(group_models, strip_preds),
    total_ba_model = strip_preds(total_ba_model),
    cover_tree_model = strip_preds(cover_tree_model),
    canopy_height_model = strip_preds(canopy_height_model),
    community_meta_model = strip_preds(community_meta_model),
    forest_mask_model = strip_preds(forest_mask_model),
    community_summary = list(
      dominant_method = community_eval$dominant_method,
      dominant_metrics = community_eval$dominant_metrics,
      dominant_metrics_by_precision = community_eval$dominant_metrics_by_precision,
      total_ba_metrics = community_eval$total_ba_metrics,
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
    r_version = paste0(R.version$major, ".", R.version$minor)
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
