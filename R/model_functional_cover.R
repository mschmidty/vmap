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
