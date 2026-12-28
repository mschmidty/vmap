#' Canonical Step 7 overlapping functional group cover targets
#'
#' @return Character vector of the 5 continuous `%` (`[0, 100]`) exact-GPS
#'   functional cover targets (independent overlapping cover, like BLM AIM / RAP).
functional_cover_targets <- function() {
  c(
    "cover_shrub_pct",
    "cover_peren_grass_pct",
    "cover_ann_grass_pct",
    "cover_forb_pct",
    "cover_bare_soil_pct"
  )
}

#' Fit exact-GPS two-stage hurdle ensembles for overlapping functional group cover
#'
#' Trains one 3-engine (`ranger`, `lightgbm`, `xgboost`) spatial-block-CV hurdle
#' ensemble per target in `target_cols` strictly on exact-coordinate field plots
#' (`coord_precision == "exact"`: BLM AIM TerrADat/LMF, BLM Riparian, NEON) with
#' repeat-visit weight normalization (`1 / n_visits_of_plot_id`).
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()] (optionally enriched with
#'   `pred_lidar_rh98_30m`).
#' @param target_cols Character vector of functional cover columns (defaults to
#'   [functional_cover_targets()]).
#' @param predictor_cols Character vector of sharp 30 m + trajectory predictors.
#' @param engines Character vector of base learners.
#' @param ensemble_method Character ensemble combiner (`"convex_stack"`).
#' @param hurdle Logical; use two-stage hurdle `P(Y > 0) * E[Y | Y > 0]`.
#' @param normalize_visits Logical; weight each visit by `1 / n_visits_of_plot_id`.
#' @param num_trees Integer trees / boosting rounds.
#' @param seed Integer random seed.
#' @param num_threads Integer CPU threads.
#'
#' @return Named list of fitted structural ensembles from
#'   [fit_structural_ensemble()], keyed by `target_cols`.
fit_functional_cover_models <- function(
  splits_obj,
  target_cols = functional_cover_targets(),
  predictor_cols,
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = "convex_stack",
  hurdle = TRUE,
  normalize_visits = TRUE,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 8L
) {
  mods <- purrr::imap(
    stats::setNames(target_cols, target_cols),
    function(tc, idx_nm) {
      tc_seed <- as.integer(seed) + match(tc, target_cols) * 17L
      fit_structural_ensemble(
        splits_obj = splits_obj,
        target_col = tc,
        predictor_cols = predictor_cols,
        engines = engines,
        ensemble_method = ensemble_method,
        lower_bound = 0,
        upper_bound = 100,
        exact_weight = 1.0,
        exact_only = TRUE,
        normalize_visits = isTRUE(normalize_visits),
        hurdle = isTRUE(hurdle),
        num_trees = as.integer(num_trees),
        seed = tc_seed,
        num_threads = as.integer(num_threads)
      )
    }
  )
  mods
}

#' Summarize CV and temporal evaluation metrics across functional cover models
#'
#' @param func_models Named list returned by [fit_functional_cover_models()].
#'
#' @return Tibble with one row per functional cover target reporting overall CV,
#'   strict-SR CV, and unseen-plot temporal holdout metrics.
summarize_functional_cover_metrics <- function(func_models) {
  get_m <- function(df, col) {
    if (
      is.null(df) || !is.data.frame(df) || nrow(df) == 0L || !col %in% names(df)
    ) {
      return(NA_real_)
    }
    as.numeric(df[[col]][[1L]])
  }
  purrr::imap(func_models, function(m, nm) {
    tibble::tibble(
      target = nm,
      n_cv = as.integer(get_m(m$cv_metrics, "n")),
      rmse = round(get_m(m$cv_metrics, "rmse"), 3),
      mae = round(get_m(m$cv_metrics, "mae"), 3),
      rsq_trad = round(get_m(m$cv_metrics, "rsq_trad"), 4),
      bias = round(get_m(m$cv_metrics, "bias"), 3),
      coverage = round(get_m(m$cv_metrics, "coverage"), 3),
      sr_n = as.integer(get_m(m$cv_metrics_sr, "n")),
      sr_rmse = round(get_m(m$cv_metrics_sr, "rmse"), 3),
      sr_rsq_trad = round(get_m(m$cv_metrics_sr, "rsq_trad"), 4),
      sr_bias = round(get_m(m$cv_metrics_sr, "bias"), 3),
      temp_unseen_n = as.integer(get_m(m$temporal_metrics_unseen, "n")),
      temp_unseen_rmse = round(get_m(m$temporal_metrics_unseen, "rmse"), 3),
      temp_unseen_rsq_trad = round(
        get_m(m$temporal_metrics_unseen, "rsq_trad"),
        4
      )
    )
  }) |>
    dplyr::bind_rows()
}

#' Attach strictly out-of-fold functional cover predictions onto a `splits_obj`
#'
#' Maps out-of-fold predictions (`pred_<target>`) from `func_models` onto
#' `splits_obj$train`, `splits_obj$temporal_test`, and each spatial resample
#' split's internal `data` frame so downstream models (e.g. `model_forest_mask`
#' or `model_cover_tree`) can consume shrub and bare-soil cover without leakage.
#'
#' @param splits_obj Shared splits object from [make_spatial_temporal_splits()].
#' @param func_models Named list returned by [fit_functional_cover_models()].
#' @param cols Character vector of target names in `func_models` to attach
#'   (defaults to `c("cover_shrub_pct", "cover_bare_soil_pct")`).
#' @param num_threads Integer CPU threads for temporal-test prediction.
#'
#' @return Updated `splits_obj` with `pred_<col>` columns attached.
attach_functional_cover_to_splits <- function(
  splits_obj,
  func_models,
  cols = c("cover_shrub_pct", "cover_bare_soil_pct"),
  num_threads = 8L
) {
  if (is.null(func_models) || length(func_models) == 0L) {
    return(splits_obj)
  }
  cols <- intersect(as.character(cols), names(func_models))
  if (length(cols) == 0L) {
    return(splits_obj)
  }

  tr_df <- sf::st_drop_geometry(splits_obj$train)
  te_df <- sf::st_drop_geometry(splits_obj$temporal_test)
  tr_key <- paste(tr_df$source, tr_df$source_plot_id, tr_df$obs_year, sep = "|")

  for (tc in cols) {
    m <- func_models[[tc]]
    out_col <- paste0("pred_", tc)
    cv_p <- m$cv_predictions
    cv_key <- paste(cv_p$source, cv_p$source_plot_id, cv_p$obs_year, sep = "|")
    idx <- match(tr_key, cv_key)
    tr_vec <- rep(NA_real_, nrow(tr_df))
    hit <- !is.na(idx)
    tr_vec[hit] <- as.numeric(cv_p$.pred[idx[hit]])

    splits_obj$train[[out_col]] <- tr_vec
    for (i in seq_along(splits_obj$resamples$splits)) {
      splits_obj$resamples$splits[[i]]$data[[out_col]] <- tr_vec
    }

    if (nrow(te_df) > 0L) {
      invisible(loadNamespace("ranger"))
      te_pred <- predict_structural_ensemble_df(
        m,
        te_df,
        num_threads = num_threads
      )
      splits_obj$temporal_test[[out_col]] <- as.numeric(te_pred$.pred)
    } else {
      splits_obj$temporal_test[[out_col]] <- numeric()
    }
  }

  splits_obj
}

#' Attach species-group foliar cover target columns onto a shared `splits_obj`
#'
#' Left-joins wide cover columns from [build_cover_species_targets()] onto
#' `splits_obj$train`, `splits_obj$temporal_test`, and every spatial CV split's
#' internal `data` frame without altering upstream tree splits.
#'
#' @param splits_obj Shared splits object from [make_spatial_temporal_splits()].
#' @param target_tbl Wide tibble keyed by `source`, `source_plot_id`, `obs_year`.
#'
#' @return Updated `splits_obj` with cover target columns attached.
attach_cover_species_targets_to_splits <- function(splits_obj, target_tbl) {
  keys <- c("source", "source_plot_id", "obs_year")
  new_cols <- setdiff(names(target_tbl), keys)
  if (length(new_cols) == 0L) {
    return(splits_obj)
  }
  tgt_dedup <- target_tbl |>
    dplyr::distinct(
      .data$source,
      .data$source_plot_id,
      .data$obs_year,
      .keep_all = TRUE
    )
  tgt_key <- paste(
    tgt_dedup$source,
    tgt_dedup$source_plot_id,
    tgt_dedup$obs_year,
    sep = "|"
  )

  attach_df <- function(df) {
    if (nrow(df) == 0L) {
      for (nc in new_cols) {
        df[[nc]] <- numeric()
      }
      return(df)
    }
    df_key <- paste(df$source, df$source_plot_id, df$obs_year, sep = "|")
    idx <- match(df_key, tgt_key)
    for (nc in new_cols) {
      df[[nc]] <- as.numeric(tgt_dedup[[nc]][idx])
    }
    df
  }

  splits_obj$train <- attach_df(splits_obj$train)
  splits_obj$temporal_test <- attach_df(splits_obj$temporal_test)
  for (i in seq_along(splits_obj$resamples$splits)) {
    splits_obj$resamples$splits[[i]]$data <- attach_df(
      splits_obj$resamples$splits[[i]]$data
    )
  }
  splits_obj
}

#' Fit an exact-GPS two-stage hurdle presence + foliar cover ensemble for one species group
#'
#' Wraps [fit_structural_ensemble()] with `exact_only = TRUE`, `hurdle = TRUE`,
#' `lower_bound = 0`, `upper_bound = 100`, and repeat-visit weight normalization,
#' attaching `group_id` and Stage 1 binary presence evaluation metrics (overall
#' and strict-SR).
#'
#' @param splits_obj Shared spatial/temporal splits enriched via
#'   [attach_cover_species_targets_to_splits()].
#' @param group_id Character species-group identifier.
#' @param target_col Character foliar cover target column name (e.g.
#'   `"shrub_cov_big_sagebrush"`).
#' @param predictor_cols Character vector of sharp 30 m + trajectory predictors.
#' @param engines Character vector of base learners.
#' @param ensemble_method Character ensemble combiner (`"convex_stack"`).
#' @param normalize_visits Logical; weight each visit by `1 / n_visits_of_plot_id`.
#' @param num_trees Integer trees / boosting rounds.
#' @param seed Integer random seed.
#' @param num_threads Integer CPU threads.
#'
#' @return Fitted hurdle ensemble list with `group_id`, `stage1_cv_metrics`, and
#'   `stage1_cv_metrics_sr` attached.
fit_cover_species_group <- function(
  splits_obj,
  group_id,
  target_col,
  predictor_cols,
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = "convex_stack",
  normalize_visits = TRUE,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 8L
) {
  gid_offset <- sum(utf8ToInt(as.character(group_id))) %% 997L
  mod <- fit_structural_ensemble(
    splits_obj = splits_obj,
    target_col = target_col,
    predictor_cols = predictor_cols,
    engines = engines,
    ensemble_method = ensemble_method,
    lower_bound = 0,
    upper_bound = 100,
    exact_weight = 1.0,
    exact_only = TRUE,
    normalize_visits = isTRUE(normalize_visits),
    hurdle = TRUE,
    num_trees = as.integer(num_trees),
    seed = as.integer(seed) + gid_offset,
    num_threads = as.integer(num_threads)
  )
  mod$group_id <- as.character(group_id)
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
  mod$final_recipe <- slim_rec(mod$final_recipe)
  mod$final_stage1_recipe <- slim_rec(mod$final_stage1_recipe)

  cv_p <- mod$cv_predictions
  if (!is.null(cv_p) && nrow(cv_p) > 0L && ".pred_prob" %in% names(cv_p)) {
    cv_bin <- cv_p
    cv_bin$.truth_bin <- as.integer(as.numeric(cv_bin[[target_col]]) > 0)
    mod$stage1_cv_metrics <- evaluate_presence_predictions(
      cv_bin,
      truth_col = ".truth_bin",
      prob_col = ".pred_prob"
    )
    if ("in_pilot_aoi" %in% names(cv_bin)) {
      sr_bin <- cv_bin[
        !is.na(cv_bin$in_pilot_aoi) & cv_bin$in_pilot_aoi,
        ,
        drop = FALSE
      ]
      mod$stage1_cv_metrics_sr <- if (nrow(sr_bin) > 0L) {
        evaluate_presence_predictions(
          sr_bin,
          truth_col = ".truth_bin",
          prob_col = ".pred_prob"
        )
      } else {
        NULL
      }
    }
  }
  mod
}

#' Summarize Stage 1 presence and hurdle cover CV metrics across species groups
#'
#' @param group_models List of fitted models from [fit_cover_species_group()].
#'
#' @return Tibble with one row per species group reporting overall and strict-SR
#'   presence ROC-AUC / PR-AUC, hurdle cover RMSE / `R²_trad`, and unseen-plot
#'   temporal holdout metrics.
summarize_cover_species_metrics <- function(group_models) {
  get_m <- function(df, col) {
    if (
      is.null(df) || !is.data.frame(df) || nrow(df) == 0L || !col %in% names(df)
    ) {
      return(NA_real_)
    }
    as.numeric(df[[col]][[1L]])
  }
  purrr::map(group_models, function(m) {
    tibble::tibble(
      group_id = as.character(m$group_id),
      n_cv = as.integer(get_m(m$cv_metrics, "n")),
      n_pos = as.integer(get_m(m$stage1_cv_metrics, "n_pos")),
      roc_auc = round(get_m(m$stage1_cv_metrics, "roc_auc"), 4),
      pr_auc = round(get_m(m$stage1_cv_metrics, "pr_auc"), 4),
      rmse = round(get_m(m$cv_metrics, "rmse"), 3),
      rsq_trad = round(get_m(m$cv_metrics, "rsq_trad"), 4),
      sr_n_pos = as.integer(get_m(m$stage1_cv_metrics_sr, "n_pos")),
      sr_roc_auc = round(get_m(m$stage1_cv_metrics_sr, "roc_auc"), 4),
      sr_pr_auc = round(get_m(m$stage1_cv_metrics_sr, "pr_auc"), 4),
      sr_rmse = round(get_m(m$cv_metrics_sr, "rmse"), 3),
      sr_rsq_trad = round(get_m(m$cv_metrics_sr, "rsq_trad"), 4),
      temp_unseen_rmse = round(get_m(m$temporal_metrics_unseen, "rmse"), 3),
      temp_unseen_rsq_trad = round(
        get_m(m$temporal_metrics_unseen, "rsq_trad"),
        4
      )
    )
  }) |>
    dplyr::bind_rows()
}
