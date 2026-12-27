#' Evaluate continuous vegetation predictions and uncertainty intervals
#'
#' Computes RMSE, MAE, R^2, bias (`mean(pred - truth)`), and—when `lower_col`
#' and `upper_col` are provided—empirical prediction interval coverage and mean
#' interval width.
#'
#' @param preds_df Data frame of predictions and observed truth.
#' @param truth_col Character observed target column name.
#' @param pred_col Character predicted value column name (`".pred"`).
#' @param lower_col Optional character lower interval bound column (`".pred_lower"`).
#' @param upper_col Optional character upper interval bound column (`".pred_upper"`).
#' @param group_cols Optional character vector of grouping columns (e.g.
#'   `"ecoregion_l3"` or `"source"`).
#'
#' @return A tibble of summary metrics.
evaluate_predictions <- function(
  preds_df,
  truth_col,
  pred_col = ".pred",
  lower_col = NULL,
  upper_col = NULL,
  group_cols = NULL
) {
  calc_one <- function(df) {
    truth <- as.numeric(df[[truth_col]])
    pred <- as.numeric(df[[pred_col]])
    ok <- !is.na(truth) & !is.na(pred)
    truth <- truth[ok]
    pred <- pred[ok]

    n <- length(truth)
    if (n == 0L) {
      out <- tibble::tibble(
        n = 0L,
        rmse = NA_real_,
        mae = NA_real_,
        rsq = NA_real_,
        rsq_trad = NA_real_,
        bias = NA_real_
      )
    } else {
      err <- pred - truth
      rsq_val <- if (n > 1L && stats::sd(truth) > 0 && stats::sd(pred) > 0) {
        stats::cor(truth, pred)^2
      } else {
        NA_real_
      }
      sst <- sum((truth - mean(truth))^2)
      rsq_trad_val <- if (n > 1L && sst > 0) {
        1 - sum(err^2) / sst
      } else {
        NA_real_
      }
      out <- tibble::tibble(
        n = n,
        rmse = sqrt(mean(err^2)),
        mae = mean(abs(err)),
        rsq = rsq_val,
        rsq_trad = rsq_trad_val,
        bias = mean(err)
      )
    }

    if (!is.null(lower_col) && !is.null(upper_col)) {
      lo <- as.numeric(df[[lower_col]])[ok]
      hi <- as.numeric(df[[upper_col]])[ok]
      ok_int <- !is.na(lo) & !is.na(hi)
      out$coverage <- if (any(ok_int)) {
        mean(truth[ok_int] >= lo[ok_int] & truth[ok_int] <= hi[ok_int])
      } else {
        NA_real_
      }
      out$mean_interval_width <- if (any(ok_int)) {
        mean(hi[ok_int] - lo[ok_int])
      } else {
        NA_real_
      }
    }

    out
  }

  if (is.null(group_cols) || length(group_cols) == 0L) {
    return(calc_one(preds_df))
  }

  preds_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ calc_one(.x)) |>
    dplyr::ungroup()
}

#' Fit and evaluate a baseline quantile random forest with spatial block CV
#'
#' Trains a leak-free `recipes` + `ranger` (`quantreg = TRUE`) baseline model
#' across `splits_obj$resamples` (spatial block CV grouped by `plot_id`) and
#' evaluates both point predictions and 90% prediction intervals (`0.05` /
#' `0.95` quantiles) on spatial CV folds and `splits_obj$temporal_test`.
#'
#' @param splits_obj List returned by [make_spatial_temporal_splits()].
#' @param target_col Character continuous target column name.
#' @param predictor_cols Character vector of numeric predictor column names.
#' @param lower_bound Optional numeric lower clamp for predictions (e.g. `0`).
#' @param upper_bound Optional numeric upper clamp (e.g. `100` for `%` cover).
#' @param num_trees Integer trees per forest. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads for `ranger`. Defaults to `4L`.
#'
#' @return A list with `target`, `block_size_m`, `cv_metrics`,
#'   `cv_metrics_by_source`, `temporal_metrics`, `cv_predictions`,
#'   `temporal_predictions`, `final_recipe`, `final_fit`, and
#'   `variable_importance`.
fit_baseline_rf <- function(
  splits_obj,
  target_col,
  predictor_cols,
  lower_bound = 0,
  upper_bound = NULL,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  avail_preds <- intersect(predictor_cols, names(splits_obj$train))
  if (length(avail_preds) == 0L) {
    stop("None of predictor_cols exist in splits_obj$train.", call. = FALSE)
  }

  clamp_vals <- function(x) {
    if (!is.null(lower_bound)) {
      x <- pmax(x, lower_bound)
    }
    if (!is.null(upper_bound)) {
      x <- pmin(x, upper_bound)
    }
    x
  }

  fit_and_predict_one <- function(train_df, test_df, fold_seed) {
    keep_cols <- c(target_col, avail_preds)
    rec <- recipes::recipe(
      stats::as.formula(paste(target_col, "~ .")),
      data = train_df[, keep_cols, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors())

    prepped <- recipes::prep(
      rec,
      training = train_df[, keep_cols, drop = FALSE]
    )
    x_train <- recipes::bake(prepped, new_data = NULL)
    x_test <- recipes::bake(
      prepped,
      new_data = test_df[, keep_cols, drop = FALSE]
    )

    rf <- ranger::ranger(
      formula = stats::as.formula(paste(target_col, "~ .")),
      data = x_train,
      num.trees = as.integer(num_trees),
      quantreg = TRUE,
      importance = "permutation",
      num.threads = as.integer(num_threads),
      seed = as.integer(fold_seed)
    )

    q_preds <- stats::predict(
      rf,
      data = x_test,
      type = "quantiles",
      quantiles = c(0.05, 0.5, 0.95)
    )$predictions

    mean_pred <- stats::predict(rf, data = x_test)$predictions

    list(
      recipe = prepped,
      fit = rf,
      preds = tibble::tibble(
        .pred = clamp_vals(as.numeric(mean_pred)),
        .pred_median = clamp_vals(as.numeric(q_preds[, 2])),
        .pred_lower = clamp_vals(as.numeric(q_preds[, 1])),
        .pred_upper = clamp_vals(as.numeric(q_preds[, 3]))
      )
    )
  }

  id_cols <- intersect(
    c(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_year",
      "ecoregion_l3",
      target_col
    ),
    names(splits_obj$train)
  )

  cv_preds <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    tr <- rsample::analysis(sp)
    te <- rsample::assessment(sp)
    res <- fit_and_predict_one(tr, te, seed + i)
    dplyr::bind_cols(
      tibble::tibble(fold = splits_obj$resamples$id[[i]]),
      te[, id_cols, drop = FALSE],
      res$preds
    )
  }) |>
    dplyr::bind_rows()

  cv_metrics <- evaluate_predictions(
    cv_preds,
    truth_col = target_col,
    pred_col = ".pred",
    lower_col = ".pred_lower",
    upper_col = ".pred_upper"
  )

  cv_metrics_by_source <- if ("source" %in% names(cv_preds)) {
    evaluate_predictions(
      cv_preds,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper",
      group_cols = "source"
    )
  } else {
    NULL
  }

  # Fit final model on all training data and evaluate temporal holdout
  train_df <- sf::st_drop_geometry(splits_obj$train)
  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)

  if (nrow(test_df) > 0L) {
    final_res <- fit_and_predict_one(train_df, test_df, seed)
    temp_cols <- intersect(c(id_cols, "unseen_plot"), names(test_df))
    temporal_preds <- dplyr::bind_cols(
      test_df[, temp_cols, drop = FALSE],
      final_res$preds
    )
    temporal_metrics <- evaluate_predictions(
      temporal_preds,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper"
    )
  } else {
    final_res <- fit_and_predict_one(
      train_df,
      train_df[1, , drop = FALSE],
      seed
    )
    temporal_preds <- tibble::tibble()
    temporal_metrics <- NULL
  }

  vi <- tibble::tibble(
    variable = names(final_res$fit$variable.importance),
    importance = unname(as.numeric(final_res$fit$variable.importance))
  ) |>
    dplyr::arrange(dplyr::desc(.data$importance))

  list(
    target = target_col,
    block_size_m = splits_obj$block_size_m,
    cv_metrics = cv_metrics,
    cv_metrics_by_source = cv_metrics_by_source,
    temporal_metrics = temporal_metrics,
    cv_predictions = cv_preds,
    temporal_predictions = temporal_preds,
    final_recipe = final_res$recipe,
    final_fit = final_res$fit,
    variable_importance = vi
  )
}
