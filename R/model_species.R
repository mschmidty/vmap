#' Evaluate binary species presence probability predictions
#'
#' Computes ROC-AUC, PR-AUC, Brier score, clipped log-loss, optimal TSS
#' threshold (when `threshold = NULL`), True Skill Statistic (`tss`),
#' sensitivity, specificity, and F1 score. Supports stratified evaluation via
#' `group_cols` (e.g. `"coord_precision"` or `"source"`).
#'
#' @param preds_df Data frame containing binary truth (`0`/`1`) and predicted
#'   probabilities (`[0, 1]`).
#' @param truth_col Character binary truth column name.
#' @param prob_col Character predicted probability column name (`".pred_prob"`).
#' @param threshold Optional numeric classification threshold in `(0, 1)`; when
#'   `NULL`, chosen to maximize TSS (`sensitivity + specificity - 1`).
#' @param group_cols Optional character vector of grouping columns.
#'
#' @return A tibble of binary classification and calibration metrics.
evaluate_presence_predictions <- function(
  preds_df,
  truth_col,
  prob_col = ".pred_prob",
  threshold = NULL,
  group_cols = NULL
) {
  calc_one <- function(df) {
    y <- as.integer(df[[truth_col]])
    p <- as.numeric(df[[prob_col]])
    ok <- !is.na(y) & !is.na(p)
    y <- y[ok]
    p <- pmin(pmax(p[ok], 0), 1)
    n <- length(y)
    n_pos <- sum(y == 1L)
    n_neg <- sum(y == 0L)

    if (n == 0L) {
      return(tibble::tibble(
        n = 0L,
        n_pos = 0L,
        prevalence = NA_real_,
        roc_auc = NA_real_,
        pr_auc = NA_real_,
        brier_score = NA_real_,
        log_loss = NA_real_,
        threshold = NA_real_,
        tss = NA_real_,
        sensitivity = NA_real_,
        specificity = NA_real_,
        f1 = NA_real_
      ))
    }

    p_clip <- pmin(pmax(p, 1e-6), 1 - 1e-6)
    brier <- mean((p - y)^2)
    logloss <- -mean(y * log(p_clip) + (1 - y) * log(1 - p_clip))

    if (n_pos == 0L || n_neg == 0L) {
      th <- if (is.null(threshold)) 0.5 else as.numeric(threshold)
      return(tibble::tibble(
        n = n,
        n_pos = n_pos,
        prevalence = n_pos / n,
        roc_auc = NA_real_,
        pr_auc = NA_real_,
        brier_score = brier,
        log_loss = logloss,
        threshold = th,
        tss = NA_real_,
        sensitivity = NA_real_,
        specificity = NA_real_,
        f1 = NA_real_
      ))
    }

    truth_fct <- factor(y, levels = c(1L, 0L))
    roc_val <- yardstick::roc_auc_vec(truth_fct, p, event_level = "first")
    pr_val <- yardstick::pr_auc_vec(truth_fct, p, event_level = "first")

    if (is.null(threshold)) {
      cands <- sort(unique(c(
        seq(0.05, 0.95, by = 0.025),
        as.numeric(stats::quantile(p, probs = seq(0.05, 0.95, by = 0.05)))
      )))
      tss_vals <- vapply(
        cands,
        function(th) {
          pred_pos <- p >= th
          sens <- sum(pred_pos & y == 1L) / n_pos
          spec <- sum(!pred_pos & y == 0L) / n_neg
          sens + spec - 1
        },
        numeric(1)
      )
      th <- cands[[which.max(tss_vals)]]
    } else {
      th <- as.numeric(threshold)
    }

    pred_pos <- p >= th
    tp <- sum(pred_pos & y == 1L)
    fp <- sum(pred_pos & y == 0L)
    tn <- sum(!pred_pos & y == 0L)
    fn <- sum(!pred_pos & y == 1L)
    sens <- tp / (tp + fn)
    spec <- tn / (tn + fp)
    prec <- if ((tp + fp) > 0L) tp / (tp + fp) else 0
    f1_val <- if ((prec + sens) > 0) 2 * prec * sens / (prec + sens) else 0

    tibble::tibble(
      n = n,
      n_pos = n_pos,
      prevalence = n_pos / n,
      roc_auc = as.numeric(roc_val),
      pr_auc = as.numeric(pr_val),
      brier_score = brier,
      log_loss = logloss,
      threshold = th,
      tss = sens + spec - 1,
      sensitivity = sens,
      specificity = spec,
      f1 = f1_val
    )
  }

  if (is.null(group_cols) || length(group_cols) == 0L) {
    return(calc_one(preds_df))
  }

  preds_df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::group_modify(~ calc_one(.x)) |>
    dplyr::ungroup()
}

#' Fit non-negative convex ensemble weights on out-of-fold predictions
#'
#' Optimizes simplex weights (`w >= 0`, `sum(w) == 1`) over columns of
#' `pred_matrix` using softmax-parameterized BFGS optimization, minimizing
#' binary log-loss (`task = "binary"`) or MSE (`task = "regression"`).
#'
#' @param pred_matrix Numeric matrix (`N x M`) of out-of-fold predictions.
#' @param truth Numeric vector of length `N`.
#' @param task Character, `"binary"` or `"regression"`.
#'
#' @return Named numeric vector of convex weights summing to `1`.
fit_convex_ensemble_weights <- function(
  pred_matrix,
  truth,
  task = c("binary", "regression")
) {
  task <- match.arg(task)
  mat <- as.matrix(pred_matrix)
  m <- ncol(mat)
  nms <- colnames(mat)
  if (is.null(nms)) {
    nms <- paste0("m", seq_len(m))
  }
  if (m == 1L) {
    return(stats::setNames(1.0, nms))
  }

  ok <- stats::complete.cases(mat) & !is.na(truth)
  mat <- mat[ok, , drop = FALSE]
  y <- as.numeric(truth[ok])
  if (nrow(mat) < 10L) {
    return(stats::setNames(rep(1 / m, m), nms))
  }

  softmax <- function(theta) {
    z <- theta - max(theta)
    ez <- exp(z)
    ez / sum(ez)
  }

  obj <- function(theta) {
    w <- softmax(theta)
    pred <- as.numeric(mat %*% w)
    reg <- 1e-4 * sum(theta^2)
    if (identical(task, "binary")) {
      p <- pmin(pmax(pred, 1e-6), 1 - 1e-6)
      -mean(y * log(p) + (1 - y) * log(1 - p)) + reg
    } else {
      mean((pred - y)^2) + reg
    }
  }

  opt <- tryCatch(
    stats::optim(rep(0, m), obj, method = "BFGS"),
    error = function(e) NULL
  )
  w <- if (is.null(opt)) rep(1 / m, m) else softmax(opt$par)
  stats::setNames(as.numeric(w), nms)
}

#' Fit non-negative convex simplex weights minimizing multiclass log-loss
#'
#' @param prob_list Named list of `N x K` class probability matrices.
#' @param truth_vec Character or factor vector of true class labels.
#' @param class_levels Character vector of column levels matching `prob_list`.
#'
#' @return Named numeric vector of convex weights summing to `1`.
#' @keywords internal
fit_convex_multiclass_weights <- function(prob_list, truth_vec, class_levels) {
  m <- length(prob_list)
  nms <- names(prob_list)
  if (is.null(nms)) {
    nms <- paste0("m", seq_len(m))
  }
  if (m == 1L) {
    return(stats::setNames(1.0, nms))
  }
  y_idx <- match(as.character(truth_vec), class_levels)
  ok <- !is.na(y_idx)
  if (sum(ok) < 10L) {
    return(stats::setNames(rep(1 / m, m), nms))
  }
  row_pos <- which(ok)
  col_pos <- y_idx[ok]
  p_true_mat <- vapply(
    prob_list,
    function(pm) as.numeric(pm[cbind(row_pos, col_pos)]),
    numeric(length(row_pos))
  )
  softmax <- function(theta) {
    z <- theta - max(theta)
    ez <- exp(z)
    ez / sum(ez)
  }
  obj <- function(theta) {
    w <- softmax(theta)
    p <- pmin(pmax(as.numeric(p_true_mat %*% w), 1e-6), 1 - 1e-6)
    -mean(log(p)) + 1e-4 * sum(theta^2)
  }
  opt <- tryCatch(
    stats::optim(rep(0, m), obj, method = "BFGS"),
    error = function(e) NULL
  )
  w <- if (is.null(opt)) rep(1 / m, m) else softmax(opt$par)
  stats::setNames(as.numeric(w), nms)
}

#' Map unique `plot_id` values to integer outer spatial fold IDs
#'
#' @keywords internal
extract_spatial_fold_map <- function(splits_obj) {
  if (
    is.null(splits_obj$resamples) ||
      length(splits_obj$resamples$splits) < 2L ||
      !"plot_id" %in% names(splits_obj$train)
  ) {
    return(NULL)
  }
  pairs <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    pids <- unique(as.character(rsample::assessment(sp)$plot_id))
    stats::setNames(rep(as.integer(i), length(pids)), pids)
  })
  out <- unlist(pairs, use.names = TRUE)
  out[!duplicated(names(out))]
}

#' Select leak-free spatially disjoint validation indices for GBDT early stopping
#'
#' When `val_groups` carries spatial fold IDs (`2..10` unique groups), holds out
#' one complete spatial fold deterministically. When `val_groups` carries
#' higher-cardinality group IDs (e.g. `plot_id`), holds out ~15% of unique
#' groups so no physical plot ever straddles train and validation.
#'
#' @keywords internal
select_spatial_es_val_idx <- function(
  n_obs,
  y_vec = NULL,
  task = c("regression", "binary", "multiclass"),
  val_groups = NULL,
  seed = 2026L
) {
  task <- match.arg(task)
  if (!is.null(val_groups) && length(val_groups) == n_obs) {
    vg <- as.character(val_groups)
    u_g <- sort(unique(vg[!is.na(vg)]))
    if (length(u_g) >= 2L) {
      if (length(u_g) <= 10L) {
        cands <- u_g
        if (identical(task, "binary") && !is.null(y_vec)) {
          valid_c <- vapply(
            cands,
            function(g) {
              v_i <- vg == g
              t_i <- !v_i
              any(y_vec[v_i] == 1) &&
                any(y_vec[v_i] == 0) &&
                any(y_vec[t_i] == 1) &&
                any(y_vec[t_i] == 0)
            },
            logical(1)
          )
          if (any(valid_c)) {
            cands <- cands[valid_c]
          }
        } else if (identical(task, "multiclass") && !is.null(y_vec)) {
          n_cls <- length(unique(y_vec))
          valid_c <- vapply(
            cands,
            function(g) {
              t_i <- vg != g
              length(unique(y_vec[t_i])) == n_cls && sum(vg == g) >= 10L
            },
            logical(1)
          )
          if (any(valid_c)) {
            cands <- cands[valid_c]
          }
        }
        chosen <- withr::with_seed(
          as.integer(seed) + 777L,
          sample(cands, 1L)
        )
        val_idx <- which(!is.na(vg) & vg == chosen)
        if (length(val_idx) >= 1L && length(val_idx) < n_obs) {
          return(val_idx)
        }
      } else {
        # Stratified plot_id-grouped 15% holdout: zero remeasurement leakage +
        # balanced class/target prevalence across train and validation.
        val_idx <- withr::with_seed(as.integer(seed) + 777L, {
          if (identical(task, "binary") && !is.null(y_vec)) {
            u_df <- tibble::tibble(g = vg, y = as.numeric(y_vec)) |>
              dplyr::filter(!is.na(.data$g)) |>
              dplyr::group_by(.data$g) |>
              dplyr::summarise(
                yg = max(.data$y, na.rm = TRUE),
                .groups = "drop"
              )
            g1 <- u_df$g[u_df$yg >= 1]
            g0 <- u_df$g[u_df$yg < 1]
            picked <- c(
              if (length(g1) > 0L) {
                sample(g1, max(1L, as.integer(round(length(g1) * 0.15))))
              },
              if (length(g0) > 0L) {
                sample(g0, max(1L, as.integer(round(length(g0) * 0.15))))
              }
            )
            which(!is.na(vg) & vg %in% picked)
          } else if (identical(task, "multiclass") && !is.null(y_vec)) {
            u_df <- tibble::tibble(g = vg, y = as.character(y_vec)) |>
              dplyr::filter(!is.na(.data$g)) |>
              dplyr::distinct(.data$g, .keep_all = TRUE)
            picked <- unlist(lapply(unique(u_df$y), function(cl) {
              gc <- u_df$g[u_df$y == cl]
              if (length(gc) <= 1L) {
                return(character())
              }
              sample(gc, max(1L, as.integer(round(length(gc) * 0.15))))
            }))
            which(!is.na(vg) & vg %in% picked)
          } else if (!is.null(y_vec) && length(u_g) >= 20L) {
            u_df <- tibble::tibble(g = vg, y = as.numeric(y_vec)) |>
              dplyr::filter(!is.na(.data$g)) |>
              dplyr::group_by(.data$g) |>
              dplyr::summarise(
                yg = mean(.data$y, na.rm = TRUE),
                .groups = "drop"
              )
            qs <- unique(stats::quantile(
              u_df$yg,
              probs = seq(0, 1, length.out = 6L),
              na.rm = TRUE
            ))
            bins <- if (length(qs) >= 3L) {
              cut(u_df$yg, breaks = qs, include.lowest = TRUE)
            } else {
              rep(1L, nrow(u_df))
            }
            picked <- unlist(lapply(unique(bins), function(b) {
              gb <- u_df$g[bins == b]
              sample(gb, max(1L, as.integer(round(length(gb) * 0.15))))
            }))
            which(!is.na(vg) & vg %in% picked)
          } else {
            n_pick <- max(1L, as.integer(round(length(u_g) * 0.15)))
            picked <- sample(u_g, n_pick)
            which(!is.na(vg) & vg %in% picked)
          }
        })
        if (length(val_idx) >= 1L && length(val_idx) < n_obs) {
          return(val_idx)
        }
      }
    }
  }

  withr::with_seed(as.integer(seed) + 777L, {
    if (identical(task, "binary") && !is.null(y_vec)) {
      i1 <- which(y_vec == 1)
      i0 <- which(y_vec == 0)
      c(
        sample(i1, max(1L, as.integer(round(length(i1) * 0.15)))),
        sample(i0, max(1L, as.integer(round(length(i0) * 0.15))))
      )
    } else if (identical(task, "multiclass") && !is.null(y_vec)) {
      lv <- unique(y_vec)
      unlist(lapply(lv, function(cl) {
        idx_c <- which(y_vec == cl)
        if (length(idx_c) <= 1L) {
          return(integer())
        }
        sample(idx_c, max(1L, as.integer(round(length(idx_c) * 0.15))))
      }))
    } else {
      sample(seq_len(n_obs), max(1L, as.integer(round(n_obs * 0.15))))
    }
  })
}

#' Fit a portable single base learner (`ranger`, `lightgbm`, or `xgboost`)
#'
#' Serializes C++ booster backends (`lightgbm` string, `xgboost` raw UBJ) so
#' returned objects are safe to persist across sessions via `{targets}` / `qs`.
#'
#' @param x_df Numeric predictor data frame (already baked via `recipes`).
#' @param y Numeric response vector (`0`/`1` for binary, numeric for regression).
#' @param task Character `"binary"` or `"regression"`.
#' @param engine Character `"ranger"`, `"lightgbm"`, or `"xgboost"`.
#' @param num_trees Integer number of trees / boosting rounds.
#' @param seed Integer random seed.
#' @param num_threads Integer CPU threads.
#'
#' @return Portable list representing the fitted base learner.
fit_base_engine <- function(
  x_df,
  y,
  task = c("binary", "regression"),
  engine = c("ranger", "lightgbm", "xgboost"),
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L,
  case_weights = NULL,
  val_groups = NULL
) {
  task <- match.arg(task)
  engine <- match.arg(engine)
  feat_names <- names(x_df)
  n_obs <- nrow(x_df)

  if (identical(engine, "ranger")) {
    fit <- if (identical(task, "binary")) {
      ranger::ranger(
        x = x_df,
        y = factor(as.integer(y), levels = c(0L, 1L)),
        probability = TRUE,
        case.weights = case_weights,
        num.trees = as.integer(num_trees),
        importance = "permutation",
        num.threads = as.integer(num_threads),
        seed = as.integer(seed)
      )
    } else {
      ranger::ranger(
        x = x_df,
        y = as.numeric(y),
        quantreg = TRUE,
        case.weights = case_weights,
        num.trees = as.integer(num_trees),
        min.node.size = 12L,
        importance = "permutation",
        num.threads = as.integer(num_threads),
        seed = as.integer(seed)
      )
    }
    return(list(
      engine = "ranger",
      task = task,
      feature_names = feat_names,
      fit = fit
    ))
  }

  x_mat <- as.matrix(x_df)
  storage.mode(x_mat) <- "double"
  is_reg <- identical(task, "regression")
  y_num <- as.numeric(y)

  # Deterministic stratified plot_id-grouped / spatial validation split for early stopping
  use_es <- n_obs >= 300L
  if (use_es) {
    val_idx <- select_spatial_es_val_idx(
      n_obs = n_obs,
      y_vec = y_num,
      task = task,
      val_groups = val_groups,
      seed = seed
    )
    tr_idx <- setdiff(seq_len(n_obs), val_idx)
    max_rounds <- if (n_obs >= 1500L) 600L else 400L
    es_rounds <- 40L
  } else {
    max_rounds <- min(as.integer(num_trees), if (is_reg) 150L else 250L)
  }

  is_large <- n_obs >= 1500L

  if (identical(engine, "lightgbm")) {
    min_leaf <- if (is_large) {
      if (is_reg) 15L else 20L
    } else if (is_reg) {
      max(5L, min(20L, as.integer(floor(n_obs * 0.06))))
    } else {
      max(3L, min(20L, as.integer(floor(n_obs * 0.04))))
    }
    n_leaves <- if (is_large) {
      if (is_reg) 31L else 31L
    } else if (is_reg) {
      min(15L, max(4L, as.integer(floor(n_obs / 10))))
    } else {
      max(7L, min(31L, as.integer(floor(n_obs / 4))))
    }
    params <- list(
      objective = if (identical(task, "binary")) "binary" else "regression",
      metric = if (identical(task, "binary")) "binary_logloss" else "rmse",
      learning_rate = if (use_es) {
        0.03
      } else if (is_reg) {
        0.03
      } else {
        0.05
      },
      num_leaves = n_leaves,
      max_depth = if (is_large) {
        6L
      } else if (is_reg) {
        4L
      } else {
        -1L
      },
      min_data_in_leaf = min_leaf,
      lambda_l2 = 3.0,
      feature_fraction = 0.6,
      bagging_fraction = 0.8,
      bagging_freq = 1L,
      num_threads = as.integer(num_threads),
      seed = as.integer(seed),
      verbose = -1L
    )
    nrounds_fit <- max_rounds
    if (use_es) {
      d_tr <- lightgbm::lgb.Dataset(
        data = x_mat[tr_idx, , drop = FALSE],
        label = y_num[tr_idx],
        weight = if (!is.null(case_weights)) case_weights[tr_idx] else NULL
      )
      d_val <- lightgbm::lgb.Dataset.create.valid(
        d_tr,
        data = x_mat[val_idx, , drop = FALSE],
        label = y_num[val_idx],
        weight = if (!is.null(case_weights)) case_weights[val_idx] else NULL
      )
      bst_es <- lightgbm::lgb.train(
        params = params,
        data = d_tr,
        nrounds = max_rounds,
        valids = list(val = d_val),
        early_stopping_rounds = es_rounds,
        verbose = -1L
      )
      best_it <- as.integer(bst_es$best_iter)
      nrounds_fit <- if (is.finite(best_it) && best_it > 10L) {
        min(max_rounds, as.integer(round(best_it * 1.15)))
      } else {
        min(max_rounds, 180L)
      }
    }
    dtrain <- lightgbm::lgb.Dataset(
      data = x_mat,
      label = y_num,
      weight = case_weights
    )
    bst <- lightgbm::lgb.train(
      params = params,
      data = dtrain,
      nrounds = nrounds_fit,
      verbose = -1L
    )
    return(list(
      engine = "lightgbm",
      task = task,
      feature_names = feat_names,
      model_str = bst$save_model_to_string()
    ))
  }

  # xgboost 3.x
  params <- list(
    objective = if (identical(task, "binary")) {
      "binary:logistic"
    } else {
      "reg:squarederror"
    },
    eval_metric = if (identical(task, "binary")) "logloss" else "rmse",
    eta = if (use_es) {
      0.03
    } else if (is_reg) {
      0.03
    } else {
      0.05
    },
    max_depth = if (is_large) {
      6L
    } else if (is_reg) {
      4L
    } else {
      5L
    },
    subsample = 0.8,
    colsample_bytree = 0.6,
    min_child_weight = if (is_large) {
      if (is_reg) 10 else 5
    } else if (is_reg) {
      max(3, min(12, floor(n_obs * 0.04)))
    } else {
      max(1, min(5, floor(n_obs * 0.02)))
    },
    reg_lambda = 3.0,
    nthread = as.integer(num_threads),
    seed = as.integer(seed)
  )
  mk_dmat <- function(idx) {
    if (!is.null(case_weights)) {
      xgboost::xgb.DMatrix(
        data = x_mat[idx, , drop = FALSE],
        label = y_num[idx],
        weight = as.numeric(case_weights[idx])
      )
    } else {
      xgboost::xgb.DMatrix(
        data = x_mat[idx, , drop = FALSE],
        label = y_num[idx]
      )
    }
  }
  nrounds_fit <- max_rounds
  if (use_es) {
    d_tr <- mk_dmat(tr_idx)
    d_val <- mk_dmat(val_idx)
    bst_es <- xgboost::xgb.train(
      params = params,
      data = d_tr,
      nrounds = max_rounds,
      evals = list(val = d_val),
      early_stopping_rounds = es_rounds,
      verbose = 0L
    )
    best_it <- as.integer(xgboost::xgb.attr(bst_es, "best_iteration"))
    if (is.na(best_it)) {
      best_it <- tryCatch(
        as.integer(bst_es$best_iteration),
        error = function(e) NA_integer_
      )
    }
    nrounds_fit <- if (is.finite(best_it) && best_it > 10L) {
      min(max_rounds, as.integer(round(best_it * 1.15)))
    } else {
      min(max_rounds, 180L)
    }
  }
  dtrain <- if (!is.null(case_weights)) {
    xgboost::xgb.DMatrix(
      data = x_mat,
      label = y_num,
      weight = as.numeric(case_weights)
    )
  } else {
    xgboost::xgb.DMatrix(data = x_mat, label = y_num)
  }
  bst <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = nrounds_fit,
    verbose = 0L
  )
  list(
    engine = "xgboost",
    task = task,
    feature_names = feat_names,
    raw_model = xgboost::xgb.save.raw(bst, raw_format = "ubj")
  )
}

#' Hydrate serialized C++ boosters once before repeated block predictions
#'
#' @param fit_obj Portable model object returned by [fit_base_engine()].
#'
#' @return Hydrated model object ready for fast repeated [predict_base_engine()]
#'   calls.
hydrate_base_engine <- function(fit_obj) {
  if (identical(fit_obj$engine, "lightgbm") && is.null(fit_obj$.booster)) {
    fit_obj$.booster <- lightgbm::lgb.load(model_str = fit_obj$model_str)
  } else if (
    identical(fit_obj$engine, "xgboost") && is.null(fit_obj$.booster)
  ) {
    fit_obj$.booster <- xgboost::xgb.load.raw(fit_obj$raw_model)
  }
  fit_obj
}

#' Predict from a portable or hydrated base engine
#'
#' @param fit_obj Model object from [fit_base_engine()] or
#'   [hydrate_base_engine()].
#' @param x_df Numeric predictor data frame containing `fit_obj$feature_names`.
#' @param quantiles Optional numeric vector of quantiles (used only when
#'   `fit_obj$engine == "ranger"` and `task == "regression"`).
#'
#' @return Numeric vector of predictions, or matrix of quantile columns when
#'   `quantiles` is provided.
predict_base_engine <- function(
  fit_obj,
  x_df,
  quantiles = NULL,
  num_threads = NULL
) {
  x_sub <- x_df[, fit_obj$feature_names, drop = FALSE]

  if (identical(fit_obj$engine, "ranger")) {
    nt <- if (!is.null(num_threads)) as.integer(num_threads) else NULL
    if (identical(fit_obj$task, "binary")) {
      pr <- stats::predict(
        fit_obj$fit,
        data = x_sub,
        num.threads = nt
      )$predictions
      col_one <- if ("1" %in% colnames(pr)) "1" else ncol(pr)
      return(pmin(pmax(as.numeric(pr[, col_one]), 0), 1))
    }
    if (!is.null(quantiles)) {
      return(
        stats::predict(
          fit_obj$fit,
          data = x_sub,
          type = "quantiles",
          quantiles = quantiles,
          num.threads = nt
        )$predictions
      )
    }
    return(as.numeric(
      stats::predict(fit_obj$fit, data = x_sub, num.threads = nt)$predictions
    ))
  }

  x_mat <- as.matrix(x_sub)
  storage.mode(x_mat) <- "double"

  if (identical(fit_obj$engine, "lightgbm")) {
    bst <- if (!is.null(fit_obj$.booster)) {
      fit_obj$.booster
    } else {
      lightgbm::lgb.load(model_str = fit_obj$model_str)
    }
    pr <- if (!is.null(num_threads)) {
      as.numeric(stats::predict(
        bst,
        x_mat,
        params = list(num_threads = as.integer(num_threads))
      ))
    } else {
      as.numeric(stats::predict(bst, x_mat))
    }
    return(if (identical(fit_obj$task, "binary")) pmin(pmax(pr, 0), 1) else pr)
  }

  bst <- if (!is.null(fit_obj$.booster)) {
    fit_obj$.booster
  } else {
    xgboost::xgb.load.raw(fit_obj$raw_model)
  }
  pr <- as.numeric(stats::predict(bst, x_mat))
  if (identical(fit_obj$task, "binary")) pmin(pmax(pr, 0), 1) else pr
}

#' Transform and bias-corrected back-transform helpers for basal area regression
#'
#' Supports `"sqrt"` (variance-stabilizing for basal area, exact second-order
#' back-transform `max(z, 0)^2 + sigma2_oof`), `"log1p"` (Duan smearing
#' `max(exp(z) * smear_oof - 1, 0)`), and `"raw"` (`max(z, 0)`).
ba_forward_transform <- function(y, transform = c("sqrt", "log1p", "raw")) {
  transform <- match.arg(transform)
  y <- pmax(as.numeric(y), 0)
  switch(transform, sqrt = sqrt(y), log1p = log1p(y), raw = y)
}

ba_bias_correction_factor <- function(
  y_raw,
  pred_tr,
  transform = c("sqrt", "log1p", "raw")
) {
  transform <- match.arg(transform)
  ok <- !is.na(y_raw) & !is.na(pred_tr)
  if (!any(ok)) {
    return(if (identical(transform, "log1p")) 1.0 else 0.0)
  }
  y_t <- ba_forward_transform(y_raw[ok], transform)
  resid <- y_t - pred_tr[ok]
  switch(
    transform,
    sqrt = mean(resid^2, na.rm = TRUE),
    log1p = mean(exp(resid), na.rm = TRUE),
    raw = 0.0
  )
}

ba_back_transform <- function(
  z,
  transform = c("sqrt", "log1p", "raw"),
  correction = NULL
) {
  transform <- match.arg(transform)
  if (is.null(correction)) {
    correction <- if (identical(transform, "log1p")) 1.0 else 0.0
  }
  switch(
    transform,
    sqrt = pmax(pmax(z, 0)^2 + correction, 0),
    log1p = pmax(exp(z) * correction - 1, 0),
    raw = pmax(z, 0)
  )
}

#' Fit a two-stage hurdle multi-model ensemble for one tree species group
#'
#' Trains a leak-free spatial-block-CV two-stage hurdle ensemble across
#' `engines` (`ranger`, `lightgbm`, `xgboost`) on a shared `splits_obj`:
#' - **Stage 1 (Presence):** Binary probability `pres_<group_id>` using all
#'   non-NA presence plots (public FIA + BLM AIM + NEON), combined via nested
#'   out-of-fold convex stacking (or equal blend).
#' - **Stage 2 (Conditional Basal Area):** Regularized regression on
#'   `ba_transform` (`"sqrt"` default, `"log1p"`, or `"raw"`) over positive
#'   BA-measured plots (public FIA + NEON), combined via nested OOF convex
#'   stacking with nested OOF back-transform bias correction and OOF-calibrated
#'   90% prediction intervals.
#' - **Combined Hurdle Output:** Expected basal area
#'   `E[BA] = P(present) * E[BA | present]` evaluated on all BA-measured plots.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param group_id Character tree species-group ID (e.g. `"douglas_fir"`).
#' @param predictor_cols Character vector of numeric predictor column names.
#' @param engines Character vector of base learners (`"ranger"`, `"lightgbm"`,
#'   `"xgboost"`).
#' @param ensemble_method Character `"convex_stack"` or `"equal_blend"`.
#' @param ba_transform Character Stage 2 target transform (`"sqrt"`, `"log1p"`,
#'   or `"raw"`). Defaults to `"sqrt"`.
#' @param exact_weight Numeric sample weight multiplier for
#'   `coord_precision == "exact"` plots in Stage 1 species presence training
#'   (`1.0` = unweighted). Defaults to `1.0`.
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return A list containing CV & temporal metrics, per-engine comparisons,
#'   learned simplex weights, out-of-fold predictions, variable importance,
#'   and portable final Stage 1 & Stage 2 ensemble fits.
fit_tree_hurdle_group <- function(
  splits_obj,
  group_id,
  predictor_cols,
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = c("convex_stack", "equal_blend"),
  ba_transform = c("sqrt", "log1p", "raw"),
  exact_weight = 1.0,
  ba_fallback_cols = NULL,
  fit_stage2 = TRUE,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  ensemble_method <- match.arg(ensemble_method)
  ba_transform <- match.arg(ba_transform)
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))

  pres_col <- paste0("pres_", group_id)
  ba_col <- paste0("ba_", group_id)
  avail_preds <- intersect(predictor_cols, names(splits_obj$train))

  if (length(avail_preds) == 0L) {
    stop("None of predictor_cols exist in splits_obj$train.", call. = FALSE)
  }
  if (
    !pres_col %in% names(splits_obj$train) ||
      !ba_col %in% names(splits_obj$train)
  ) {
    stop(
      "Missing target columns ",
      pres_col,
      " / ",
      ba_col,
      " in splits_obj$train.",
      call. = FALSE
    )
  }

  get_val_groups <- function(df) {
    if ("plot_id" %in% names(df)) as.character(df$plot_id) else NULL
  }

  prep_features <- function(train_df, test_df) {
    rec <- recipes::recipe(
      ~.,
      data = train_df[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors())
    prepped <- recipes::prep(
      rec,
      training = train_df[, avail_preds, drop = FALSE]
    )
    list(
      recipe = prepped,
      x_train = recipes::bake(prepped, new_data = NULL),
      x_test = recipes::bake(
        prepped,
        new_data = test_df[, avail_preds, drop = FALSE]
      ),
      x_train_raw = fast_bake_recipe(
        prepped,
        train_df[, avail_preds, drop = FALSE],
        impute = FALSE
      ),
      x_test_raw = fast_bake_recipe(
        prepped,
        test_df[, avail_preds, drop = FALSE],
        impute = FALSE
      )
    )
  }

  fb_cols <- if (!is.null(ba_fallback_cols)) {
    intersect(as.character(ba_fallback_cols), names(splits_obj$train))
  } else {
    character()
  }
  n_own_ba_pos <- sum(
    !is.na(splits_obj$train[[ba_col]]) & splits_obj$train[[ba_col]] > 0
  )
  use_ba_fallback <- length(fb_cols) > 0L && n_own_ba_pos < 30L
  get_s2_ba_vec <- function(df) {
    if (!use_ba_fallback) {
      return(as.numeric(df[[ba_col]]))
    }
    mat <- as.matrix(df[, fb_cols, drop = FALSE])
    all_na <- rowSums(!is.na(mat)) == 0L
    vals <- rowSums(mat, na.rm = TRUE)
    vals[all_na] <- NA_real_
    vals
  }

  id_cols <- intersect(
    c(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_year",
      "coord_precision",
      "ecoregion_l3",
      "in_pilot_aoi",
      "dominant_tree_group",
      "total_tree_ba_m2_ha",
      pres_col,
      ba_col
    ),
    names(splits_obj$train)
  )

  make_s1_weights <- function(df) {
    if (isTRUE(exact_weight != 1.0) && "coord_precision" %in% names(df)) {
      ifelse(df$coord_precision == "exact", as.numeric(exact_weight), 1.0)
    } else {
      NULL
    }
  }

  # --- Spatial Block CV across shared folds ---
  fold_results <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    tr_all <- rsample::analysis(sp)
    te_all <- rsample::assessment(sp)
    fold_name <- splits_obj$resamples$id[[i]]

    # Stage 1: Presence (all non-NA presence rows)
    tr_s1 <- tr_all[!is.na(tr_all[[pres_col]]), , drop = FALSE]
    s1_feat <- prep_features(tr_s1, te_all)
    y_s1 <- as.integer(tr_s1[[pres_col]])
    w_s1 <- make_s1_weights(tr_s1)
    vg_s1 <- get_val_groups(tr_s1)

    s1_preds <- purrr::map(engines, function(eng) {
      xtr_e <- if (identical(eng, "ranger")) {
        s1_feat$x_train
      } else {
        s1_feat$x_train_raw
      }
      xte_e <- if (identical(eng, "ranger")) {
        s1_feat$x_test
      } else {
        s1_feat$x_test_raw
      }
      fit_i <- fit_base_engine(
        x_df = xtr_e,
        y = y_s1,
        task = "binary",
        engine = eng,
        num_trees = num_trees,
        seed = seed + i * 10L,
        num_threads = num_threads,
        case_weights = w_s1,
        val_groups = vg_s1
      )
      predict_base_engine(fit_i, xte_e)
    })
    names(s1_preds) <- paste0("prob_", engines)

    # Stage 2: Conditional BA on positive BA rows (skipped when Stage 2 runs jointly via compositional shares)
    s2_preds <- list()
    te_s2_ba <- rep(NA_real_, nrow(te_all))
    q_lo_tr <- rep(NA_real_, nrow(te_all))
    q_hi_tr <- rep(NA_real_, nrow(te_all))

    if (isTRUE(fit_stage2)) {
      tr_s2_ba <- get_s2_ba_vec(tr_all)
      s2_keep <- !is.na(tr_s2_ba) & tr_s2_ba > 0
      tr_s2 <- tr_all[s2_keep, , drop = FALSE]
      s2_feat <- prep_features(tr_s2, te_all)
      y_s2 <- ba_forward_transform(tr_s2_ba[s2_keep], ba_transform)
      te_s2_ba <- get_s2_ba_vec(te_all)
      vg_s2 <- get_val_groups(tr_s2)

      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) {
          s2_feat$x_train
        } else {
          s2_feat$x_train_raw
        }
        xte_e <- if (identical(eng, "ranger")) {
          s2_feat$x_test
        } else {
          s2_feat$x_test_raw
        }
        fit_i <- fit_base_engine(
          x_df = xtr_e,
          y = y_s2,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L + 1L,
          num_threads = num_threads,
          val_groups = vg_s2
        )
        s2_preds[[paste0("trba_", eng)]] <- predict_base_engine(fit_i, xte_e)
        if (identical(eng, "ranger")) {
          qm <- predict_base_engine(
            fit_i,
            xte_e,
            quantiles = c(0.05, 0.95)
          )
          q_lo_tr <- as.numeric(qm[, 1])
          q_hi_tr <- as.numeric(qm[, 2])
        }
      }
    }

    dplyr::bind_cols(
      tibble::tibble(
        fold = fold_name,
        .is_water_barren = if (
          all(c("ls_ndvi", "ls_green", "ls_swir1") %in% names(te_all))
        ) {
          nd_v <- as.numeric(te_all$ls_ndvi)
          gr_v <- as.numeric(te_all$ls_green)
          sw_v <- as.numeric(te_all$ls_swir1)
          mndwi <- (gr_v - sw_v) / pmax(gr_v + sw_v, 1e-6)
          (!is.na(nd_v) & nd_v < 0.14) | (!is.na(mndwi) & mndwi > 0.05)
        } else {
          rep(FALSE, nrow(te_all))
        }
      ),
      te_all[, id_cols, drop = FALSE],
      tibble::as_tibble(s1_preds),
      if (isTRUE(fit_stage2)) tibble::as_tibble(s2_preds) else NULL,
      if (isTRUE(fit_stage2)) {
        tibble::tibble(
          .s2_cal_ba = te_s2_ba,
          .rf_trba_q05 = q_lo_tr,
          .rf_trba_q95 = q_hi_tr
        )
      } else {
        NULL
      }
    )
  })

  cv_df <- dplyr::bind_rows(fold_results)
  prob_cols <- paste0("prob_", engines)
  trba_cols <- paste0("trba_", engines)

  # --- Leak-free Nested OOF Ensemble Weighting & Bias Correction ---
  folds_vec <- unique(cv_df$fold)
  cv_df$.pred_prob_equal <- rowMeans(as.matrix(cv_df[,
    prob_cols,
    drop = FALSE
  ]))
  cv_df$.pred_prob_stack <- NA_real_
  if (isTRUE(fit_stage2)) {
    cv_df$.pred_trba_equal <- rowMeans(as.matrix(cv_df[,
      trba_cols,
      drop = FALSE
    ]))
    cv_df$.pred_trba_stack <- NA_real_
    cv_df$.pred_ba_cond <- NA_real_
    cv_df$.pred_ba_cond_lower <- NA_real_
    cv_df$.pred_ba_cond_upper <- NA_real_
  }

  for (f in folds_vec) {
    in_f <- cv_df$fold == f
    out_f <- !in_f

    # Stage 1 weights strictly from folds != f
    ok_s1 <- out_f & !is.na(cv_df[[pres_col]])
    w_s1_f <- fit_convex_ensemble_weights(
      cv_df[ok_s1, prob_cols, drop = FALSE],
      cv_df[[pres_col]][ok_s1],
      task = "binary"
    )
    cv_df$.pred_prob_stack[in_f] <- as.numeric(
      as.matrix(cv_df[in_f, prob_cols, drop = FALSE]) %*% w_s1_f
    )

    if (isTRUE(fit_stage2)) {
      # Stage 2 weights strictly from positive BA rows in folds != f (using fallback BA if sparse)
      ok_s2 <- out_f & !is.na(cv_df$.s2_cal_ba) & cv_df$.s2_cal_ba > 0
      y_out_tr <- ba_forward_transform(cv_df$.s2_cal_ba[ok_s2], ba_transform)
      w_s2_f <- fit_convex_ensemble_weights(
        cv_df[ok_s2, trba_cols, drop = FALSE],
        y_out_tr,
        task = "regression"
      )
      pred_tr_f <- as.numeric(
        as.matrix(cv_df[in_f, trba_cols, drop = FALSE]) %*% w_s2_f
      )
      cv_df$.pred_trba_stack[in_f] <- pred_tr_f

      # Nested OOF back-transform bias correction & 90% conditional BA interval
      pred_tr_out <- if (identical(ensemble_method, "convex_stack")) {
        as.numeric(as.matrix(cv_df[ok_s2, trba_cols, drop = FALSE]) %*% w_s2_f)
      } else {
        cv_df$.pred_trba_equal[ok_s2]
      }
      pred_center_f <- if (identical(ensemble_method, "convex_stack")) {
        pred_tr_f
      } else {
        cv_df$.pred_trba_equal[in_f]
      }

      corr_f <- ba_bias_correction_factor(
        cv_df$.s2_cal_ba[ok_s2],
        pred_tr_out,
        ba_transform
      )
      cv_df$.pred_ba_cond[in_f] <- ba_back_transform(
        pred_center_f,
        ba_transform,
        correction = corr_f
      )

      resid_abs <- abs(y_out_tr - pred_tr_out)
      has_rf_q <- all(
        !is.na(cv_df$.rf_trba_q05[ok_s2]) & !is.na(cv_df$.rf_trba_q95[ok_s2])
      )
      if (has_rf_q) {
        hw_out <- pmax(
          (cv_df$.rf_trba_q95[ok_s2] - cv_df$.rf_trba_q05[ok_s2]) / 2,
          0.05
        )
        scale_90 <- as.numeric(stats::quantile(
          resid_abs / hw_out,
          probs = 0.90,
          na.rm = TRUE
        ))
        hw_f <- pmax(
          (cv_df$.rf_trba_q95[in_f] - cv_df$.rf_trba_q05[in_f]) / 2,
          0.05
        ) *
          scale_90
      } else {
        hw_f <- rep(
          as.numeric(stats::quantile(resid_abs, probs = 0.90, na.rm = TRUE)),
          sum(in_f)
        )
      }
      cv_df$.pred_ba_cond_lower[in_f] <- ba_back_transform(
        pred_center_f - hw_f,
        ba_transform,
        correction = 0.0
      )
      cv_df$.pred_ba_cond_upper[in_f] <- ba_back_transform(
        pred_center_f + hw_f,
        ba_transform,
        correction = 0.0
      )
    }
  }

  cv_df$.pred_prob <- if (identical(ensemble_method, "convex_stack")) {
    pmin(pmax(cv_df$.pred_prob_stack, 0), 1)
  } else {
    pmin(pmax(cv_df$.pred_prob_equal, 0), 1)
  }
  if (isTRUE(fit_stage2)) {
    cv_df$.pred_ba_expected <- cv_df$.pred_prob * cv_df$.pred_ba_cond
    cv_df$.pred_ba_lower <- ifelse(
      cv_df$.pred_prob < 0.05,
      0,
      cv_df$.pred_prob * cv_df$.pred_ba_cond_lower
    )
    cv_df$.pred_ba_upper <- cv_df$.pred_prob * cv_df$.pred_ba_cond_upper
    cv_df$.pred_ba_width <- cv_df$.pred_ba_upper - cv_df$.pred_ba_lower
  }

  # --- Stage 1 & Stage 2 Engine Comparisons ---
  s1_eval_df <- cv_df[!is.na(cv_df[[pres_col]]), , drop = FALSE]
  s1_methods <- c(
    stats::setNames(prob_cols, engines),
    equal_blend = ".pred_prob_equal",
    convex_stack = ".pred_prob_stack"
  )
  stage1_comparison <- purrr::imap(s1_methods, function(col_nm, m_nm) {
    evaluate_presence_predictions(
      s1_eval_df,
      truth_col = pres_col,
      prob_col = col_nm
    ) |>
      dplyr::mutate(
        group_id = group_id,
        stage = "presence",
        model = m_nm,
        .before = 1L
      )
  }) |>
    dplyr::bind_rows()

  presence_cv_metrics <- evaluate_presence_predictions(
    s1_eval_df,
    truth_col = pres_col,
    prob_col = ".pred_prob"
  )
  opt_threshold <- presence_cv_metrics$threshold[[1]]

  presence_cv_metrics_sr <- if (
    "in_pilot_aoi" %in%
      names(s1_eval_df) &&
      any(
        isTRUE_vec <- !is.na(s1_eval_df$in_pilot_aoi) & s1_eval_df$in_pilot_aoi
      )
  ) {
    evaluate_presence_predictions(
      s1_eval_df[isTRUE_vec, , drop = FALSE],
      truth_col = pres_col,
      prob_col = ".pred_prob",
      threshold = opt_threshold
    )
  } else {
    NULL
  }

  presence_cv_by_precision <- if ("coord_precision" %in% names(s1_eval_df)) {
    evaluate_presence_predictions(
      s1_eval_df,
      truth_col = pres_col,
      prob_col = ".pred_prob",
      threshold = opt_threshold,
      group_cols = "coord_precision"
    )
  } else {
    NULL
  }

  presence_cv_by_source <- if ("source" %in% names(s1_eval_df)) {
    evaluate_presence_predictions(
      s1_eval_df,
      truth_col = pres_col,
      prob_col = ".pred_prob",
      threshold = opt_threshold,
      group_cols = "source"
    )
  } else {
    NULL
  }

  stage2_comparison <- NULL
  cond_ba_cv_metrics <- NULL
  cond_ba_cv_metrics_sr <- NULL
  hurdle_ba_cv_metrics <- NULL
  stage2_weights <- NULL
  ba_bias_corr <- 0.0
  ba_interval_cal <- NULL

  if (isTRUE(fit_stage2)) {
    s2_pos_df <- cv_df[
      !is.na(cv_df[[ba_col]]) & cv_df[[ba_col]] > 0,
      ,
      drop = FALSE
    ]
    s2_methods <- c(
      stats::setNames(trba_cols, engines),
      equal_blend = ".pred_trba_equal",
      convex_stack = ".pred_trba_stack"
    )
    stage2_comparison <- purrr::imap(s2_methods, function(col_nm, m_nm) {
      tmp <- s2_pos_df
      if (nrow(tmp) > 0L) {
        cal_src <- if (use_ba_fallback) {
          cv_df[!is.na(cv_df$.s2_cal_ba) & cv_df$.s2_cal_ba > 0, , drop = FALSE]
        } else {
          tmp
        }
        cal_col <- if (use_ba_fallback) ".s2_cal_ba" else ba_col
        pred_bt <- numeric(nrow(tmp))
        for (f in unique(tmp$fold)) {
          in_f <- tmp$fold == f
          out_c <- cal_src$fold != f
          cf <- ba_bias_correction_factor(
            cal_src[[cal_col]][out_c],
            cal_src[[col_nm]][out_c],
            ba_transform
          )
          pred_bt[in_f] <- ba_back_transform(
            tmp[[col_nm]][in_f],
            ba_transform,
            correction = cf
          )
        }
        tmp$.tmp_ba <- pred_bt
      } else {
        tmp$.tmp_ba <- numeric()
      }
      evaluate_predictions(tmp, truth_col = ba_col, pred_col = ".tmp_ba") |>
        dplyr::mutate(
          group_id = group_id,
          stage = "cond_ba",
          model = m_nm,
          .before = 1L
        )
    }) |>
      dplyr::bind_rows()

    cond_ba_cv_metrics <- evaluate_predictions(
      s2_pos_df,
      truth_col = ba_col,
      pred_col = ".pred_ba_cond",
      lower_col = ".pred_ba_cond_lower",
      upper_col = ".pred_ba_cond_upper"
    )

    cond_ba_cv_metrics_sr <- if (
      "in_pilot_aoi" %in%
        names(s2_pos_df) &&
        any(sr_s2 <- !is.na(s2_pos_df$in_pilot_aoi) & s2_pos_df$in_pilot_aoi)
    ) {
      evaluate_predictions(
        s2_pos_df[sr_s2, , drop = FALSE],
        truth_col = ba_col,
        pred_col = ".pred_ba_cond",
        lower_col = ".pred_ba_cond_lower",
        upper_col = ".pred_ba_cond_upper"
      )
    } else {
      NULL
    }

    hurdle_ba_df <- cv_df[!is.na(cv_df[[ba_col]]), , drop = FALSE]
    hurdle_ba_cv_metrics <- evaluate_predictions(
      hurdle_ba_df,
      truth_col = ba_col,
      pred_col = ".pred_ba_expected",
      lower_col = ".pred_ba_lower",
      upper_col = ".pred_ba_upper"
    )
  }

  # --- Final Ensemble Weights, Bias Correction, Interval Scale & Full-Train Fits ---
  stage1_weights <- if (identical(ensemble_method, "convex_stack")) {
    w <- fit_convex_ensemble_weights(
      s1_eval_df[, prob_cols, drop = FALSE],
      s1_eval_df[[pres_col]],
      task = "binary"
    )
    stats::setNames(as.numeric(w), engines)
  } else {
    stats::setNames(rep(1 / length(engines), length(engines)), engines)
  }

  if (isTRUE(fit_stage2)) {
    s2_cal_df <- cv_df[
      !is.na(cv_df$.s2_cal_ba) & cv_df$.s2_cal_ba > 0,
      ,
      drop = FALSE
    ]
    stage2_weights <- if (identical(ensemble_method, "convex_stack")) {
      w <- fit_convex_ensemble_weights(
        s2_cal_df[, trba_cols, drop = FALSE],
        ba_forward_transform(s2_cal_df$.s2_cal_ba, ba_transform),
        task = "regression"
      )
      stats::setNames(as.numeric(w), engines)
    } else {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    }

    pred_tr_oof_all <- if (identical(ensemble_method, "convex_stack")) {
      s2_cal_df$.pred_trba_stack
    } else {
      s2_cal_df$.pred_trba_equal
    }
    ba_bias_corr <- ba_bias_correction_factor(
      s2_cal_df$.s2_cal_ba,
      pred_tr_oof_all,
      ba_transform
    )

    resid_all <- abs(
      ba_forward_transform(s2_cal_df$.s2_cal_ba, ba_transform) - pred_tr_oof_all
    )
    has_rf_all <- all(
      !is.na(s2_cal_df$.rf_trba_q05) & !is.na(s2_cal_df$.rf_trba_q95)
    )
    ba_interval_cal <- if (has_rf_all && nrow(s2_cal_df) > 0L) {
      hw_all <- pmax(
        (s2_cal_df$.rf_trba_q95 - s2_cal_df$.rf_trba_q05) / 2,
        0.05
      )
      list(
        mode = "rf_scaled",
        value = as.numeric(stats::quantile(
          resid_all / hw_all,
          probs = 0.90,
          na.rm = TRUE
        ))
      )
    } else {
      list(
        mode = "const_tr",
        value = as.numeric(stats::quantile(
          resid_all,
          probs = 0.90,
          na.rm = TRUE
        ))
      )
    }
  }

  train_df <- sf::st_drop_geometry(splits_obj$train)
  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)

  tr_s1_full <- train_df[!is.na(train_df[[pres_col]]), , drop = FALSE]
  s1_rec <- recipes::recipe(
    ~.,
    data = tr_s1_full[, avail_preds, drop = FALSE]
  ) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(training = tr_s1_full[, avail_preds, drop = FALSE])
  x_s1_full <- recipes::bake(s1_rec, new_data = NULL)
  x_s1_full_raw <- fast_bake_recipe(
    s1_rec,
    tr_s1_full[, avail_preds, drop = FALSE],
    impute = FALSE
  )
  w_s1_full <- make_s1_weights(tr_s1_full)
  vg_s1_full <- get_val_groups(tr_s1_full)

  final_s1_fits <- purrr::map(engines, function(eng) {
    fit_base_engine(
      x_df = if (identical(eng, "ranger")) x_s1_full else x_s1_full_raw,
      y = as.integer(tr_s1_full[[pres_col]]),
      task = "binary",
      engine = eng,
      num_trees = num_trees,
      seed = seed,
      num_threads = num_threads,
      case_weights = w_s1_full,
      val_groups = vg_s1_full
    )
  })
  names(final_s1_fits) <- engines

  s2_rec <- NULL
  final_s2_fits <- NULL
  vi_s2 <- NULL
  if (isTRUE(fit_stage2)) {
    tr_s2_ba_full <- get_s2_ba_vec(train_df)
    s2_full_keep <- !is.na(tr_s2_ba_full) & tr_s2_ba_full > 0
    tr_s2_full <- train_df[s2_full_keep, , drop = FALSE]
    s2_rec <- recipes::recipe(
      ~.,
      data = tr_s2_full[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr_s2_full[, avail_preds, drop = FALSE])
    x_s2_full <- recipes::bake(s2_rec, new_data = NULL)
    x_s2_full_raw <- fast_bake_recipe(
      s2_rec,
      tr_s2_full[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    vg_s2_full <- get_val_groups(tr_s2_full)

    final_s2_fits <- purrr::map(engines, function(eng) {
      fit_base_engine(
        x_df = if (identical(eng, "ranger")) x_s2_full else x_s2_full_raw,
        y = ba_forward_transform(tr_s2_ba_full[s2_full_keep], ba_transform),
        task = "regression",
        engine = eng,
        num_trees = num_trees,
        seed = seed + 1L,
        num_threads = num_threads,
        val_groups = vg_s2_full
      )
    })
    names(final_s2_fits) <- engines

    vi_s2 <- if ("ranger" %in% engines) {
      tibble::tibble(
        variable = names(final_s2_fits$ranger$fit$variable.importance),
        importance = unname(as.numeric(
          final_s2_fits$ranger$fit$variable.importance
        ))
      ) |>
        dplyr::arrange(dplyr::desc(.data$importance))
    } else {
      NULL
    }
  }

  vi_s1 <- if ("ranger" %in% engines) {
    tibble::tibble(
      variable = names(final_s1_fits$ranger$fit$variable.importance),
      importance = unname(as.numeric(
        final_s1_fits$ranger$fit$variable.importance
      ))
    ) |>
      dplyr::arrange(dplyr::desc(.data$importance))
  } else {
    NULL
  }

  out <- list(
    group_id = group_id,
    predictor_cols = avail_preds,
    engines = engines,
    ensemble_method = ensemble_method,
    ba_transform = ba_transform,
    ba_bias_corr = ba_bias_corr,
    stage2_mode = if (isTRUE(fit_stage2)) "independent_ba" else "stage1_only",
    stage2_ba_fallback = use_ba_fallback,
    native_gbdt_na = TRUE,
    exact_weight = as.numeric(exact_weight),
    block_size_m = splits_obj$block_size_m,
    opt_threshold = opt_threshold,
    stage1_weights = stage1_weights,
    stage2_weights = stage2_weights,
    ba_interval_cal = ba_interval_cal,
    stage1_comparison = stage1_comparison,
    stage2_comparison = stage2_comparison,
    presence_cv_metrics = presence_cv_metrics,
    presence_cv_metrics_sr = presence_cv_metrics_sr,
    presence_cv_by_precision = presence_cv_by_precision,
    presence_cv_by_source = presence_cv_by_source,
    cond_ba_cv_metrics = cond_ba_cv_metrics,
    cond_ba_cv_metrics_sr = cond_ba_cv_metrics_sr,
    hurdle_ba_cv_metrics = hurdle_ba_cv_metrics,
    cv_predictions = cv_df,
    final_stage1_recipe = s1_rec,
    final_stage1_fits = final_s1_fits,
    final_stage2_recipe = s2_rec,
    final_stage2_fits = final_s2_fits,
    variable_importance_presence = vi_s1,
    variable_importance_ba = vi_s2,
    temporal_predictions = tibble::tibble(),
    temporal_presence_metrics = NULL,
    temporal_cond_ba_metrics = NULL,
    temporal_hurdle_ba_metrics = NULL
  )

  # --- Evaluate Temporal Holdout (>= temporal_holdout_year) ---
  if (nrow(test_df) > 0L) {
    temp_cols <- intersect(c(id_cols, "unseen_plot"), names(test_df))
    if (isTRUE(fit_stage2)) {
      t_preds <- predict_tree_hurdle_group_df(out, test_df)
      temp_df <- dplyr::bind_cols(test_df[, temp_cols, drop = FALSE], t_preds)
      out$temporal_predictions <- temp_df

      t_s1 <- temp_df[!is.na(temp_df[[pres_col]]), , drop = FALSE]
      if (nrow(t_s1) > 0L) {
        out$temporal_presence_metrics <- evaluate_presence_predictions(
          t_s1,
          truth_col = pres_col,
          prob_col = ".pred_prob",
          threshold = opt_threshold
        )
      }
      t_s2 <- temp_df[
        !is.na(temp_df[[ba_col]]) & temp_df[[ba_col]] > 0,
        ,
        drop = FALSE
      ]
      if (nrow(t_s2) > 0L) {
        out$temporal_cond_ba_metrics <- evaluate_predictions(
          t_s2,
          truth_col = ba_col,
          pred_col = ".pred_ba_cond",
          lower_col = ".pred_ba_cond_lower",
          upper_col = ".pred_ba_cond_upper"
        )
      }
      t_h <- temp_df[!is.na(temp_df[[ba_col]]), , drop = FALSE]
      if (nrow(t_h) > 0L) {
        out$temporal_hurdle_ba_metrics <- evaluate_predictions(
          t_h,
          truth_col = ba_col,
          pred_col = ".pred_ba_expected",
          lower_col = ".pred_ba_lower",
          upper_col = ".pred_ba_upper"
        )
      }
    } else {
      temp_df <- dplyr::bind_cols(
        test_df[, temp_cols, drop = FALSE],
        tibble::tibble(
          .pred_prob = predict_tree_presence_group_df(out, test_df)
        )
      )
      out$temporal_predictions <- temp_df
      t_s1 <- temp_df[!is.na(temp_df[[pres_col]]), , drop = FALSE]
      if (nrow(t_s1) > 0L) {
        out$temporal_presence_metrics <- evaluate_presence_predictions(
          t_s1,
          truth_col = pres_col,
          prob_col = ".pred_prob",
          threshold = opt_threshold
        )
      }
    }
  }

  out
}

#' Fast bit-for-bit equivalent of `recipes::bake()` for median-impute + zv recipes
#'
#' Avoids repeated `tibble`/`hardhat` coercion overhead during million-pixel
#' tiled raster inference while reproducing `recipes::bake()` identically.
#'
#' @keywords internal
fast_bake_recipe <- function(prepped_rec, new_df, impute = TRUE) {
  keep_cols <- prepped_rec$var_info$variable[
    prepped_rec$var_info$role == "predictor"
  ]
  meds <- NULL
  removed <- character()
  for (st in prepped_rec$steps) {
    if (inherits(st, "step_impute_median") && !is.null(st$medians)) {
      meds <- st$medians
    } else if (inherits(st, "step_zv") && !is.null(st$removals)) {
      removed <- c(removed, st$removals)
    }
  }
  out_cols <- setdiff(keep_cols, removed)
  res <- new_df[, out_cols, drop = FALSE]
  if (isTRUE(impute) && !is.null(meds)) {
    for (nm in intersect(out_cols, names(meds))) {
      v <- res[[nm]]
      na_idx <- is.na(v)
      if (any(na_idx)) {
        res[[nm]][na_idx] <- as.numeric(meds[[nm]])
      }
    }
  }
  res
}

#' Predict presence probability, conditional BA, and expected BA for new data
#'
#' Applies the trained Stage 1 and Stage 2 recipes and multi-model ensembles
#' from [fit_tree_hurdle_group()] to a predictor data frame (used for both
#' temporal holdout evaluation and tiled 30 m COG block prediction).
#'
#' @param group_model Fitted list returned by [fit_tree_hurdle_group()].
#' @param new_df Data frame containing `group_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list of `stage1` and `stage2` engine
#'   objects for fast repeated chunk calls.
#'
#' @return Tibble with `.pred_prob`, `.pred_ba_cond`, `.pred_ba_cond_lower`,
#'   `.pred_ba_cond_upper`, `.pred_ba_expected`, `.pred_ba_lower`,
#'   `.pred_ba_upper`, and `.pred_ba_width`.
predict_tree_hurdle_group_df <- function(
  group_model,
  new_df,
  hydrated = NULL,
  compute_intervals = TRUE,
  num_threads = NULL
) {
  preds_in <- new_df[, group_model$predictor_cols, drop = FALSE]
  native_na <- isTRUE(group_model$native_gbdt_na)

  x_s1 <- fast_bake_recipe(
    group_model$final_stage1_recipe,
    preds_in,
    impute = TRUE
  )
  x_s1_raw <- if (native_na) {
    fast_bake_recipe(group_model$final_stage1_recipe, preds_in, impute = FALSE)
  } else {
    x_s1
  }
  s1_fits <- if (!is.null(hydrated$stage1)) {
    hydrated$stage1
  } else {
    group_model$final_stage1_fits
  }
  w1 <- group_model$stage1_weights

  p_ens <- numeric(nrow(x_s1))
  for (eng in names(w1)) {
    if (w1[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_s1 else x_s1_raw
      p_ens <- p_ens +
        w1[[eng]] *
          predict_base_engine(s1_fits[[eng]], x_e, num_threads = num_threads)
    }
  }
  p_ens <- pmin(pmax(p_ens, 0), 1)

  x_s2 <- fast_bake_recipe(
    group_model$final_stage2_recipe,
    preds_in,
    impute = TRUE
  )
  x_s2_raw <- if (native_na) {
    fast_bake_recipe(group_model$final_stage2_recipe, preds_in, impute = FALSE)
  } else {
    x_s2
  }
  s2_fits <- if (!is.null(hydrated$stage2)) {
    hydrated$stage2
  } else {
    group_model$final_stage2_fits
  }
  w2 <- group_model$stage2_weights

  trba_ens <- numeric(nrow(x_s2))
  for (eng in names(w2)) {
    if (w2[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_s2 else x_s2_raw
      trba_ens <- trba_ens +
        w2[[eng]] *
          predict_base_engine(s2_fits[[eng]], x_e, num_threads = num_threads)
    }
  }

  tr_mode <- if (!is.null(group_model$ba_transform)) {
    group_model$ba_transform
  } else {
    "log1p"
  }
  b_corr <- if (!is.null(group_model$ba_bias_corr)) {
    group_model$ba_bias_corr
  } else if (identical(tr_mode, "log1p")) {
    1.0
  } else {
    0.0
  }

  ba_cond <- ba_back_transform(trba_ens, tr_mode, correction = b_corr)
  ba_exp <- p_ens * ba_cond

  if (isTRUE(compute_intervals)) {
    cal <- group_model$ba_interval_cal
    hw <- if (
      identical(cal$mode, "rf_scaled") && "ranger" %in% names(s2_fits)
    ) {
      qm <- predict_base_engine(
        s2_fits$ranger,
        x_s2,
        quantiles = c(0.05, 0.95),
        num_threads = num_threads
      )
      pmax((as.numeric(qm[, 2]) - as.numeric(qm[, 1])) / 2, 0.05) * cal$value
    } else {
      rep(cal$value, nrow(x_s2))
    }
    ba_cond_lo <- ba_back_transform(trba_ens - hw, tr_mode, correction = 0.0)
    ba_cond_hi <- ba_back_transform(trba_ens + hw, tr_mode, correction = 0.0)
    ba_lo <- ifelse(p_ens < 0.05, 0, p_ens * ba_cond_lo)
    ba_hi <- p_ens * ba_cond_hi
    ba_w <- ba_hi - ba_lo
  } else {
    na_v <- rep(NA_real_, nrow(x_s2))
    ba_cond_lo <- na_v
    ba_cond_hi <- na_v
    ba_lo <- na_v
    ba_hi <- na_v
    ba_w <- na_v
  }

  tibble::tibble(
    .pred_prob = p_ens,
    .pred_ba_cond = ba_cond,
    .pred_ba_cond_lower = ba_cond_lo,
    .pred_ba_cond_upper = ba_cond_hi,
    .pred_ba_expected = ba_exp,
    .pred_ba_lower = ba_lo,
    .pred_ba_upper = ba_hi,
    .pred_ba_width = ba_w
  )
}

#' Fit a direct total tree basal area multi-model ensemble on shared spatial folds
#'
#' Trains a leak-free 3-engine (`ranger`, `lightgbm`, `xgboost`) nested OOF
#' convex-stacking ensemble on `total_tree_ba_m2_ha` across all BA-measured
#' plots (including zero-BA plots) using the exact same `splits_obj` folds as
#' [fit_tree_hurdle_group()]. Used for proportional community BA reconciliation
#' so per-group expected BAs sum identically to the unbiased direct total BA.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param predictor_cols Character vector of numeric predictor column names.
#' @param target_col Character total BA column name (`"total_tree_ba_m2_ha"`).
#' @param engines Character vector of base learners.
#' @param ensemble_method Character `"convex_stack"` or `"equal_blend"`.
#' @param ba_transform Character transform (`"sqrt"`, `"log1p"`, or `"raw"`).
#'   Defaults to `"sqrt"`.
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return A list with `cv_metrics`, `engine_comparison`, `temporal_metrics`,
#'   `weights`, `ba_transform`, `ba_bias_corr`, `cv_predictions`,
#'   `final_recipe`, and `final_fits`.
fit_total_tree_ba <- function(
  splits_obj,
  predictor_cols,
  target_col = "total_tree_ba_m2_ha",
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = c("convex_stack", "equal_blend"),
  ba_transform = c("sqrt", "log1p", "raw"),
  hurdle = TRUE,
  exact_weight = 1.0,
  normalize_visits = FALSE,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  ensemble_method <- match.arg(ensemble_method)
  ba_transform <- match.arg(ba_transform)
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))
  avail_preds <- intersect(predictor_cols, names(splits_obj$train))

  id_cols <- intersect(
    c(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_year",
      "coord_precision",
      "ecoregion_l3",
      "in_pilot_aoi",
      target_col
    ),
    names(splits_obj$train)
  )

  y_all_tr <- as.numeric(splits_obj$train[[target_col]])
  y_all_tr <- y_all_tr[!is.na(y_all_tr)]
  use_hurdle <- isTRUE(hurdle) &&
    any(y_all_tr <= 0) &&
    sum(y_all_tr > 0) >= 20L
  get_val_groups <- function(df) {
    if ("plot_id" %in% names(df)) as.character(df$plot_id) else NULL
  }
  make_ba_weights <- function(df) {
    compute_plot_visit_weights(
      df,
      exact_weight = exact_weight,
      normalize_visits = normalize_visits
    )
  }

  fold_dfs <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    tr <- rsample::analysis(sp)
    te <- rsample::assessment(sp)
    tr <- tr[!is.na(tr[[target_col]]), , drop = FALSE]

    preds_i <- list()
    if (use_hurdle) {
      # Stage 1: P(total_ba > 0) across all BA-measured plots
      y_s1 <- as.integer(as.numeric(tr[[target_col]]) > 0)
      w_s1 <- make_ba_weights(tr)
      vg_s1 <- get_val_groups(tr)
      rec_s1 <- recipes::recipe(~., data = tr[, avail_preds, drop = FALSE]) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr[, avail_preds, drop = FALSE])
      xtr_s1 <- recipes::bake(rec_s1, new_data = NULL)
      xte_s1 <- recipes::bake(
        rec_s1,
        new_data = te[, avail_preds, drop = FALSE]
      )
      xtr_s1_raw <- fast_bake_recipe(
        rec_s1,
        tr[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_s1_raw <- fast_bake_recipe(
        rec_s1,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr_s1 else xtr_s1_raw
        xte_e <- if (identical(eng, "ranger")) xte_s1 else xte_s1_raw
        fit_s1 <- fit_base_engine(
          x_df = xtr_e,
          y = y_s1,
          task = "binary",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L,
          num_threads = num_threads,
          case_weights = w_s1,
          val_groups = vg_s1
        )
        preds_i[[paste0("s1_", eng)]] <- predict_base_engine(fit_s1, xte_e)
      }

      # Stage 2: E[total_ba | total_ba > 0] on positive BA plots
      tr_pos <- tr[as.numeric(tr[[target_col]]) > 0, , drop = FALSE]
      w_s2 <- make_ba_weights(tr_pos)
      vg_s2 <- get_val_groups(tr_pos)
      rec_s2 <- recipes::recipe(
        ~.,
        data = tr_pos[, avail_preds, drop = FALSE]
      ) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr_pos[, avail_preds, drop = FALSE])
      xtr_s2 <- recipes::bake(rec_s2, new_data = NULL)
      xte_s2 <- recipes::bake(
        rec_s2,
        new_data = te[, avail_preds, drop = FALSE]
      )
      xtr_s2_raw <- fast_bake_recipe(
        rec_s2,
        tr_pos[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_s2_raw <- fast_bake_recipe(
        rec_s2,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      y_tr <- ba_forward_transform(tr_pos[[target_col]], ba_transform)
      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr_s2 else xtr_s2_raw
        xte_e <- if (identical(eng, "ranger")) xte_s2 else xte_s2_raw
        fit_s2 <- fit_base_engine(
          x_df = xtr_e,
          y = y_tr,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L + 5L,
          num_threads = num_threads,
          case_weights = w_s2,
          val_groups = vg_s2
        )
        preds_i[[paste0("tr_", eng)]] <- predict_base_engine(fit_s2, xte_e)
      }
    } else {
      w_tr <- make_ba_weights(tr)
      vg_tr <- get_val_groups(tr)
      rec <- recipes::recipe(~., data = tr[, avail_preds, drop = FALSE]) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr[, avail_preds, drop = FALSE])
      xtr <- recipes::bake(rec, new_data = NULL)
      xte <- recipes::bake(rec, new_data = te[, avail_preds, drop = FALSE])
      xtr_raw <- fast_bake_recipe(
        rec,
        tr[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_raw <- fast_bake_recipe(
        rec,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      y_tr <- ba_forward_transform(tr[[target_col]], ba_transform)

      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr else xtr_raw
        xte_e <- if (identical(eng, "ranger")) xte else xte_raw
        fit_i <- fit_base_engine(
          x_df = xtr_e,
          y = y_tr,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L,
          num_threads = num_threads,
          case_weights = w_tr,
          val_groups = vg_tr
        )
        preds_i[[paste0("tr_", eng)]] <- predict_base_engine(fit_i, xte_e)
      }
    }

    dplyr::bind_cols(
      tibble::tibble(fold = splits_obj$resamples$id[[i]]),
      te[, id_cols, drop = FALSE],
      tibble::as_tibble(preds_i)
    )
  })

  cv_df <- dplyr::bind_rows(fold_dfs)
  tr_cols <- paste0("tr_", engines)
  s1_cols <- paste0("s1_", engines)
  cv_df$.pred_tr_equal <- rowMeans(as.matrix(cv_df[, tr_cols, drop = FALSE]))
  cv_df$.pred_tr_stack <- NA_real_
  cv_df$.pred_prob <- if (use_hurdle) NA_real_ else rep(1.0, nrow(cv_df))
  cv_df$.pred_total_ba_cond <- NA_real_
  cv_df$.pred_total_ba <- NA_real_

  for (f in unique(cv_df$fold)) {
    in_f <- cv_df$fold == f
    ok_all <- !in_f & !is.na(cv_df[[target_col]])
    ok_s2 <- if (use_hurdle) {
      ok_all & as.numeric(cv_df[[target_col]]) > 0
    } else {
      ok_all
    }

    if (use_hurdle) {
      w1_f <- if (identical(ensemble_method, "convex_stack")) {
        fit_convex_ensemble_weights(
          cv_df[ok_all, s1_cols, drop = FALSE],
          as.integer(as.numeric(cv_df[[target_col]][ok_all]) > 0),
          task = "binary"
        )
      } else {
        rep(1 / length(engines), length(engines))
      }
      p1_in <- pmin(
        pmax(
          as.numeric(as.matrix(cv_df[in_f, s1_cols, drop = FALSE]) %*% w1_f),
          0
        ),
        1
      )
      cv_df$.pred_prob[in_f] <- p1_in
    } else {
      p1_in <- rep(1.0, sum(in_f))
    }

    w_f <- fit_convex_ensemble_weights(
      cv_df[ok_s2, tr_cols, drop = FALSE],
      ba_forward_transform(cv_df[[target_col]][ok_s2], ba_transform),
      task = "regression"
    )
    tr_f <- as.numeric(as.matrix(cv_df[in_f, tr_cols, drop = FALSE]) %*% w_f)
    cv_df$.pred_tr_stack[in_f] <- tr_f

    tr_out <- if (identical(ensemble_method, "convex_stack")) {
      as.numeric(as.matrix(cv_df[ok_s2, tr_cols, drop = FALSE]) %*% w_f)
    } else {
      cv_df$.pred_tr_equal[ok_s2]
    }
    tr_in <- if (identical(ensemble_method, "convex_stack")) {
      tr_f
    } else {
      cv_df$.pred_tr_equal[in_f]
    }
    cf <- ba_bias_correction_factor(
      cv_df[[target_col]][ok_s2],
      tr_out,
      ba_transform
    )
    ba_cond_in <- ba_back_transform(
      tr_in,
      ba_transform,
      correction = cf
    )
    cv_df$.pred_total_ba_cond[in_f] <- ba_cond_in
    cv_df$.pred_total_ba[in_f] <- p1_in * ba_cond_in
  }

  eval_df <- cv_df[!is.na(cv_df[[target_col]]), , drop = FALSE]
  cv_metrics <- evaluate_predictions(eval_df, target_col, ".pred_total_ba")
  cv_metrics_sr <- if (
    "in_pilot_aoi" %in%
      names(eval_df) &&
      any(sr_idx <- !is.na(eval_df$in_pilot_aoi) & eval_df$in_pilot_aoi)
  ) {
    evaluate_predictions(
      eval_df[sr_idx, , drop = FALSE],
      target_col,
      ".pred_total_ba"
    )
  } else {
    NULL
  }

  methods <- c(
    stats::setNames(tr_cols, engines),
    equal_blend = ".pred_tr_equal",
    convex_stack = ".pred_tr_stack"
  )
  engine_comparison <- purrr::imap(methods, function(col_nm, m_nm) {
    tmp <- eval_df
    p_bt <- numeric(nrow(tmp))
    for (f in unique(tmp$fold)) {
      in_f <- tmp$fold == f
      out_s2 <- if (use_hurdle) {
        !in_f & as.numeric(tmp[[target_col]]) > 0
      } else {
        !in_f
      }
      cf <- ba_bias_correction_factor(
        tmp[[target_col]][out_s2],
        tmp[[col_nm]][out_s2],
        ba_transform
      )
      p1_m <- if (use_hurdle) {
        if (m_nm %in% engines) {
          tmp[[paste0("s1_", m_nm)]][in_f]
        } else if (identical(m_nm, "equal_blend")) {
          rowMeans(as.matrix(tmp[in_f, s1_cols, drop = FALSE]))
        } else {
          tmp$.pred_prob[in_f]
        }
      } else {
        1.0
      }
      p_bt[in_f] <- p1_m *
        ba_back_transform(
          tmp[[col_nm]][in_f],
          ba_transform,
          correction = cf
        )
    }
    tmp$.tmp <- p_bt
    evaluate_predictions(tmp, target_col, ".tmp") |>
      dplyr::mutate(model = m_nm, .before = 1L)
  }) |>
    dplyr::bind_rows()

  stage1_weights <- if (use_hurdle) {
    if (identical(ensemble_method, "convex_stack")) {
      w1 <- fit_convex_ensemble_weights(
        eval_df[, s1_cols, drop = FALSE],
        as.integer(as.numeric(eval_df[[target_col]]) > 0),
        task = "binary"
      )
      stats::setNames(as.numeric(w1), engines)
    } else {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    }
  } else {
    NULL
  }

  cal_s2_df <- if (use_hurdle) {
    eval_df[as.numeric(eval_df[[target_col]]) > 0, , drop = FALSE]
  } else {
    eval_df
  }
  weights <- if (identical(ensemble_method, "convex_stack")) {
    w <- fit_convex_ensemble_weights(
      cal_s2_df[, tr_cols, drop = FALSE],
      ba_forward_transform(cal_s2_df[[target_col]], ba_transform),
      task = "regression"
    )
    stats::setNames(as.numeric(w), engines)
  } else {
    stats::setNames(rep(1 / length(engines), length(engines)), engines)
  }

  tr_oof <- if (identical(ensemble_method, "convex_stack")) {
    cal_s2_df$.pred_tr_stack
  } else {
    cal_s2_df$.pred_tr_equal
  }
  ba_bias_corr <- ba_bias_correction_factor(
    cal_s2_df[[target_col]],
    tr_oof,
    ba_transform
  )

  train_df <- sf::st_drop_geometry(splits_obj$train)
  tr_full <- train_df[!is.na(train_df[[target_col]]), , drop = FALSE]

  final_stage1_recipe <- NULL
  final_stage1_fits <- NULL
  if (use_hurdle) {
    final_stage1_recipe <- recipes::recipe(
      ~.,
      data = tr_full[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr_full[, avail_preds, drop = FALSE])
    x_s1_full <- recipes::bake(final_stage1_recipe, new_data = NULL)
    x_s1_full_raw <- fast_bake_recipe(
      final_stage1_recipe,
      tr_full[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    y_s1_full <- as.integer(as.numeric(tr_full[[target_col]]) > 0)
    w_s1_full <- make_ba_weights(tr_full)
    vg_s1_full <- get_val_groups(tr_full)
    final_stage1_fits <- purrr::map(engines, function(eng) {
      fit_base_engine(
        x_df = if (identical(eng, "ranger")) x_s1_full else x_s1_full_raw,
        y = y_s1_full,
        task = "binary",
        engine = eng,
        num_trees = num_trees,
        seed = seed,
        num_threads = num_threads,
        case_weights = w_s1_full,
        val_groups = vg_s1_full
      )
    })
    names(final_stage1_fits) <- engines

    tr_s2_full <- tr_full[
      as.numeric(tr_full[[target_col]]) > 0,
      ,
      drop = FALSE
    ]
  } else {
    tr_s2_full <- tr_full
  }

  rec_full <- recipes::recipe(
    ~.,
    data = tr_s2_full[, avail_preds, drop = FALSE]
  ) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(training = tr_s2_full[, avail_preds, drop = FALSE])
  x_full <- recipes::bake(rec_full, new_data = NULL)
  x_full_raw <- fast_bake_recipe(
    rec_full,
    tr_s2_full[, avail_preds, drop = FALSE],
    impute = FALSE
  )
  y_full <- ba_forward_transform(tr_s2_full[[target_col]], ba_transform)
  w_s2_full <- make_ba_weights(tr_s2_full)
  vg_s2_full <- get_val_groups(tr_s2_full)

  final_fits <- purrr::map(engines, function(eng) {
    fit_base_engine(
      x_df = if (identical(eng, "ranger")) x_full else x_full_raw,
      y = y_full,
      task = "regression",
      engine = eng,
      num_trees = num_trees,
      seed = seed + 5L,
      num_threads = num_threads,
      case_weights = w_s2_full,
      val_groups = vg_s2_full
    )
  })
  names(final_fits) <- engines

  out <- list(
    target_col = target_col,
    predictor_cols = avail_preds,
    engines = engines,
    ensemble_method = ensemble_method,
    ba_transform = ba_transform,
    hurdle = use_hurdle,
    exact_weight = as.numeric(exact_weight),
    normalize_visits = isTRUE(normalize_visits),
    native_gbdt_na = TRUE,
    ba_bias_corr = ba_bias_corr,
    stage1_weights = stage1_weights,
    weights = weights,
    cv_metrics = cv_metrics,
    cv_metrics_sr = cv_metrics_sr,
    engine_comparison = engine_comparison,
    cv_predictions = cv_df,
    final_stage1_recipe = final_stage1_recipe,
    final_stage1_fits = final_stage1_fits,
    final_recipe = rec_full,
    final_fits = final_fits,
    temporal_metrics = NULL,
    temporal_metrics_unseen = NULL
  )

  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)
  t_eval <- test_df[!is.na(test_df[[target_col]]), , drop = FALSE]
  if (nrow(t_eval) > 0L) {
    t_eval$.pred_total_ba <- predict_total_tree_ba_df(out, t_eval)
    out$temporal_metrics <- evaluate_predictions(
      t_eval,
      target_col,
      ".pred_total_ba"
    )
    if (
      "unseen_plot" %in%
        names(t_eval) &&
        any(u_idx <- !is.na(t_eval$unseen_plot) & t_eval$unseen_plot)
    ) {
      out$temporal_metrics_unseen <- evaluate_predictions(
        t_eval[u_idx, , drop = FALSE],
        target_col,
        ".pred_total_ba"
      )
    }
  }

  out
}

#' Predict direct total tree basal area (`m^2/ha`) for new observations
#'
#' @param total_ba_model Fitted list from [fit_total_tree_ba()].
#' @param new_df Data frame containing `total_ba_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list of engine fits (or list with
#'   `stage1` and `stage2` when `hurdle = TRUE`).
#'
#' @return Numeric vector of predicted total tree basal area (`>= 0`, `m^2/ha`).
predict_total_tree_ba_df <- function(
  total_ba_model,
  new_df,
  hydrated = NULL,
  return_components = FALSE,
  num_threads = NULL
) {
  preds_in <- new_df[, total_ba_model$predictor_cols, drop = FALSE]
  native_na <- isTRUE(total_ba_model$native_gbdt_na)
  is_hurdle <- isTRUE(total_ba_model$hurdle) &&
    !is.null(total_ba_model$final_stage1_fits)

  p1_ens <- rep(1.0, nrow(preds_in))
  if (is_hurdle) {
    x_s1 <- fast_bake_recipe(
      total_ba_model$final_stage1_recipe,
      preds_in,
      impute = TRUE
    )
    x_s1_raw <- if (native_na) {
      fast_bake_recipe(
        total_ba_model$final_stage1_recipe,
        preds_in,
        impute = FALSE
      )
    } else {
      x_s1
    }
    s1_fits <- if (!is.null(hydrated$stage1)) {
      hydrated$stage1
    } else {
      total_ba_model$final_stage1_fits
    }
    w1 <- total_ba_model$stage1_weights
    p1_ens <- numeric(nrow(x_s1))
    for (eng in names(w1)) {
      if (w1[[eng]] > 0) {
        x_e <- if (identical(eng, "ranger")) x_s1 else x_s1_raw
        p1_ens <- p1_ens +
          w1[[eng]] *
            predict_base_engine(s1_fits[[eng]], x_e, num_threads = num_threads)
      }
    }
    p1_ens <- pmin(pmax(p1_ens, 0), 1)
  }

  x_new <- fast_bake_recipe(
    total_ba_model$final_recipe,
    preds_in,
    impute = TRUE
  )
  x_new_raw <- if (native_na) {
    fast_bake_recipe(total_ba_model$final_recipe, preds_in, impute = FALSE)
  } else {
    x_new
  }
  fits <- if (is_hurdle && !is.null(hydrated$stage2)) {
    hydrated$stage2
  } else if (!is_hurdle && !is.null(hydrated)) {
    hydrated
  } else {
    total_ba_model$final_fits
  }
  w <- total_ba_model$weights
  tr_pred <- numeric(nrow(x_new))
  for (eng in names(w)) {
    if (w[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_new else x_new_raw
      tr_pred <- tr_pred +
        w[[eng]] *
          predict_base_engine(fits[[eng]], x_e, num_threads = num_threads)
    }
  }
  ba_cond <- ba_back_transform(
    tr_pred,
    total_ba_model$ba_transform,
    correction = total_ba_model$ba_bias_corr
  )
  tot_ba <- p1_ens * ba_cond
  if (isTRUE(return_components)) {
    return(list(
      total_ba = tot_ba,
      total_ba_cond = ba_cond,
      prob_pos = p1_ens
    ))
  }
  tot_ba
}

#' Fit a multi-model structural regression ensemble on shared spatial folds
#'
#' Trains a leak-free 3-engine (`ranger`, `lightgbm`, `xgboost`) nested OOF
#' convex-stacking ensemble for continuous forest structure targets (such as
#' `cover_tree_pct` and `canopy_height_m`) on `splits_obj`, with OOF-calibrated
#' 90% prediction intervals and source/precision stratified evaluation.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param target_col Character continuous target column name.
#' @param predictor_cols Character vector of numeric predictor column names.
#' @param engines Character vector of base learners.
#' @param ensemble_method Character `"convex_stack"` or `"equal_blend"`.
#' @param lower_bound Optional numeric lower clamp (e.g. `0`).
#' @param upper_bound Optional numeric upper clamp (e.g. `100`).
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return A list with `target`, `predictor_cols`, `engines`, `weights`,
#'   `interval_cal`, `cv_metrics`, `cv_metrics_by_source`,
#'   `cv_metrics_by_precision`, `engine_comparison`, `temporal_metrics`,
#'   `cv_predictions`, `temporal_predictions`, `final_recipe`, `final_fits`,
#'   and `variable_importance`.
fit_structural_ensemble <- function(
  splits_obj,
  target_col,
  predictor_cols,
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = c("convex_stack", "equal_blend"),
  lower_bound = 0,
  upper_bound = NULL,
  exact_weight = 1.0,
  exact_only = FALSE,
  normalize_visits = FALSE,
  hurdle = FALSE,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  ensemble_method <- match.arg(ensemble_method)
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))
  avail_preds <- intersect(predictor_cols, names(splits_obj$train))

  has_exact <- "coord_precision" %in%
    names(splits_obj$train) &&
    any(splits_obj$train$coord_precision == "exact", na.rm = TRUE)
  use_exact_only <- isTRUE(exact_only) && has_exact

  make_weights <- function(df) {
    compute_plot_visit_weights(
      df,
      exact_weight = if (use_exact_only) 1.0 else exact_weight,
      normalize_visits = normalize_visits
    )
  }
  get_val_groups <- function(df) {
    if ("plot_id" %in% names(df)) as.character(df$plot_id) else NULL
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

  id_cols <- intersect(
    c(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_year",
      "coord_precision",
      "ecoregion_l3",
      "in_pilot_aoi",
      target_col
    ),
    names(splits_obj$train)
  )

  fold_dfs <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    tr <- rsample::analysis(sp)
    te <- rsample::assessment(sp)
    tr <- tr[!is.na(tr[[target_col]]), , drop = FALSE]
    if (use_exact_only) {
      tr <- tr[tr$coord_precision == "exact", , drop = FALSE]
    }

    preds_i <- list()
    q_lo <- rep(NA_real_, nrow(te))
    q_hi <- rep(NA_real_, nrow(te))

    if (isTRUE(hurdle)) {
      # Stage 1: binary presence P(target > 0)
      y_s1 <- as.integer(as.numeric(tr[[target_col]]) > 0)
      w_s1 <- make_weights(tr)
      vg_s1 <- get_val_groups(tr)
      rec_s1 <- recipes::recipe(~., data = tr[, avail_preds, drop = FALSE]) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr[, avail_preds, drop = FALSE])
      xtr_s1 <- recipes::bake(rec_s1, new_data = NULL)
      xte_s1 <- recipes::bake(
        rec_s1,
        new_data = te[, avail_preds, drop = FALSE]
      )
      xtr_s1_raw <- fast_bake_recipe(
        rec_s1,
        tr[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_s1_raw <- fast_bake_recipe(
        rec_s1,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )

      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr_s1 else xtr_s1_raw
        xte_e <- if (identical(eng, "ranger")) xte_s1 else xte_s1_raw
        fit_s1 <- fit_base_engine(
          x_df = xtr_e,
          y = y_s1,
          task = "binary",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L,
          num_threads = num_threads,
          case_weights = w_s1,
          val_groups = vg_s1
        )
        preds_i[[paste0("s1_", eng)]] <- predict_base_engine(fit_s1, xte_e)
      }

      # Stage 2: conditional regression E[target | target > 0]
      tr_pos <- tr[as.numeric(tr[[target_col]]) > 0, , drop = FALSE]
      y_s2 <- as.numeric(tr_pos[[target_col]])
      w_s2 <- make_weights(tr_pos)
      vg_s2 <- get_val_groups(tr_pos)
      rec_s2 <- recipes::recipe(
        ~.,
        data = tr_pos[, avail_preds, drop = FALSE]
      ) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr_pos[, avail_preds, drop = FALSE])
      xtr_s2 <- recipes::bake(rec_s2, new_data = NULL)
      xte_s2 <- recipes::bake(
        rec_s2,
        new_data = te[, avail_preds, drop = FALSE]
      )
      xtr_s2_raw <- fast_bake_recipe(
        rec_s2,
        tr_pos[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_s2_raw <- fast_bake_recipe(
        rec_s2,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )

      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr_s2 else xtr_s2_raw
        xte_e <- if (identical(eng, "ranger")) xte_s2 else xte_s2_raw
        fit_s2 <- fit_base_engine(
          x_df = xtr_e,
          y = y_s2,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L + 5L,
          num_threads = num_threads,
          case_weights = w_s2,
          val_groups = vg_s2
        )
        preds_i[[paste0("pred_", eng)]] <- predict_base_engine(fit_s2, xte_e)
        if (identical(eng, "ranger")) {
          qm <- predict_base_engine(fit_s2, xte_e, quantiles = c(0.05, 0.95))
          q_lo <- as.numeric(qm[, 1])
          q_hi <- as.numeric(qm[, 2])
        }
      }
    } else {
      vg_tr <- get_val_groups(tr)
      rec <- recipes::recipe(~., data = tr[, avail_preds, drop = FALSE]) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr[, avail_preds, drop = FALSE])
      xtr <- recipes::bake(rec, new_data = NULL)
      xte <- recipes::bake(rec, new_data = te[, avail_preds, drop = FALSE])
      xtr_raw <- fast_bake_recipe(
        rec,
        tr[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      xte_raw <- fast_bake_recipe(
        rec,
        te[, avail_preds, drop = FALSE],
        impute = FALSE
      )
      y_tr <- as.numeric(tr[[target_col]])
      w_tr <- make_weights(tr)

      for (eng in engines) {
        xtr_e <- if (identical(eng, "ranger")) xtr else xtr_raw
        xte_e <- if (identical(eng, "ranger")) xte else xte_raw
        fit_i <- fit_base_engine(
          x_df = xtr_e,
          y = y_tr,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + i * 10L,
          num_threads = num_threads,
          case_weights = w_tr,
          val_groups = vg_tr
        )
        preds_i[[paste0("pred_", eng)]] <- predict_base_engine(fit_i, xte_e)
        if (identical(eng, "ranger")) {
          qm <- predict_base_engine(fit_i, xte_e, quantiles = c(0.05, 0.95))
          q_lo <- as.numeric(qm[, 1])
          q_hi <- as.numeric(qm[, 2])
        }
      }
    }

    dplyr::bind_cols(
      tibble::tibble(fold = splits_obj$resamples$id[[i]]),
      te[, id_cols, drop = FALSE],
      tibble::as_tibble(preds_i),
      tibble::tibble(.rf_q05 = q_lo, .rf_q95 = q_hi)
    )
  })

  cv_df <- dplyr::bind_rows(fold_dfs)
  p_cols <- paste0("pred_", engines)
  s1_cols <- paste0("s1_", engines)
  is_cal_row <- if (use_exact_only) {
    !is.na(cv_df[[target_col]]) & cv_df$coord_precision == "exact"
  } else {
    !is.na(cv_df[[target_col]])
  }

  if (isTRUE(hurdle)) {
    cv_df$.pred_prob <- NA_real_
    cv_df$.pred_equal <- NA_real_
    cv_df$.pred_stack <- NA_real_
    cv_df$.pred <- NA_real_
    cv_df$.pred_lower <- NA_real_
    cv_df$.pred_upper <- NA_real_

    for (f in unique(cv_df$fold)) {
      in_f <- cv_df$fold == f
      ok_s1 <- !in_f & is_cal_row
      ok_s2 <- ok_s1 & as.numeric(cv_df[[target_col]]) > 0

      w1_f <- if (identical(ensemble_method, "convex_stack")) {
        fit_convex_ensemble_weights(
          cv_df[ok_s1, s1_cols, drop = FALSE],
          as.integer(as.numeric(cv_df[[target_col]][ok_s1]) > 0),
          task = "binary"
        )
      } else {
        rep(1 / length(engines), length(engines))
      }
      p1_in <- pmin(
        pmax(
          as.numeric(as.matrix(cv_df[in_f, s1_cols, drop = FALSE]) %*% w1_f),
          0
        ),
        1
      )
      p1_out <- pmin(
        pmax(
          as.numeric(as.matrix(cv_df[ok_s1, s1_cols, drop = FALSE]) %*% w1_f),
          0
        ),
        1
      )
      cv_df$.pred_prob[in_f] <- p1_in

      w2_f <- if (identical(ensemble_method, "convex_stack")) {
        fit_convex_ensemble_weights(
          cv_df[ok_s2, p_cols, drop = FALSE],
          as.numeric(cv_df[[target_col]][ok_s2]),
          task = "regression"
        )
      } else {
        rep(1 / length(engines), length(engines))
      }
      p2_in_eq <- clamp_vals(rowMeans(as.matrix(cv_df[
        in_f,
        p_cols,
        drop = FALSE
      ])))
      p2_in_st <- clamp_vals(as.numeric(
        as.matrix(cv_df[in_f, p_cols, drop = FALSE]) %*% w2_f
      ))
      p2_out_st <- clamp_vals(as.numeric(
        as.matrix(cv_df[ok_s1, p_cols, drop = FALSE]) %*% w2_f
      ))
      p1_eq_in <- pmin(
        pmax(rowMeans(as.matrix(cv_df[in_f, s1_cols, drop = FALSE])), 0),
        1
      )
      cv_df$.pred_equal[in_f] <- clamp_vals(p1_eq_in * p2_in_eq)
      cv_df$.pred_stack[in_f] <- clamp_vals(p1_in * p2_in_st)

      p_in <- if (identical(ensemble_method, "convex_stack")) {
        cv_df$.pred_stack[in_f]
      } else {
        cv_df$.pred_equal[in_f]
      }
      p_out <- if (identical(ensemble_method, "convex_stack")) {
        clamp_vals(p1_out * p2_out_st)
      } else {
        p1_eq_out <- pmin(
          pmax(rowMeans(as.matrix(cv_df[ok_s1, s1_cols, drop = FALSE])), 0),
          1
        )
        p2_eq_out <- clamp_vals(rowMeans(as.matrix(cv_df[
          ok_s1,
          p_cols,
          drop = FALSE
        ])))
        clamp_vals(p1_eq_out * p2_eq_out)
      }
      cv_df$.pred[in_f] <- p_in

      resid_abs <- abs(as.numeric(cv_df[[target_col]][ok_s1]) - p_out)
      has_rf_q <- all(
        !is.na(cv_df$.rf_q05[ok_s1]) & !is.na(cv_df$.rf_q95[ok_s1])
      )
      if (has_rf_q) {
        hw_out <- pmax(
          p1_out * (cv_df$.rf_q95[ok_s1] - cv_df$.rf_q05[ok_s1]) / 2,
          0.25
        )
        sc_90 <- as.numeric(stats::quantile(
          resid_abs / hw_out,
          probs = 0.90,
          na.rm = TRUE
        ))
        hw_f <- pmax(
          p1_in * (cv_df$.rf_q95[in_f] - cv_df$.rf_q05[in_f]) / 2,
          0.25
        ) *
          sc_90
      } else {
        hw_f <- rep(
          as.numeric(stats::quantile(resid_abs, probs = 0.90, na.rm = TRUE)),
          sum(in_f)
        )
      }
      cv_df$.pred_lower[in_f] <- ifelse(
        p1_in < 0.05,
        0,
        clamp_vals(p_in - hw_f)
      )
      cv_df$.pred_upper[in_f] <- clamp_vals(p_in + hw_f)
    }
    for (eng in engines) {
      cv_df[[paste0("pred_", eng)]] <- clamp_vals(
        cv_df[[paste0("s1_", eng)]] * cv_df[[paste0("pred_", eng)]]
      )
    }
  } else {
    cv_df$.pred_equal <- clamp_vals(rowMeans(as.matrix(cv_df[,
      p_cols,
      drop = FALSE
    ])))
    cv_df$.pred_stack <- NA_real_
    cv_df$.pred <- NA_real_
    cv_df$.pred_lower <- NA_real_
    cv_df$.pred_upper <- NA_real_

    for (f in unique(cv_df$fold)) {
      in_f <- cv_df$fold == f
      ok_out <- !in_f & is_cal_row
      w_f <- fit_convex_ensemble_weights(
        cv_df[ok_out, p_cols, drop = FALSE],
        cv_df[[target_col]][ok_out],
        task = "regression"
      )
      p_stack_f <- clamp_vals(as.numeric(
        as.matrix(cv_df[in_f, p_cols, drop = FALSE]) %*% w_f
      ))
      cv_df$.pred_stack[in_f] <- p_stack_f

      p_out <- if (identical(ensemble_method, "convex_stack")) {
        clamp_vals(as.numeric(
          as.matrix(cv_df[ok_out, p_cols, drop = FALSE]) %*% w_f
        ))
      } else {
        cv_df$.pred_equal[ok_out]
      }
      p_in <- if (identical(ensemble_method, "convex_stack")) {
        p_stack_f
      } else {
        cv_df$.pred_equal[in_f]
      }
      cv_df$.pred[in_f] <- p_in

      resid_abs <- abs(cv_df[[target_col]][ok_out] - p_out)
      has_rf_q <- all(
        !is.na(cv_df$.rf_q05[ok_out]) & !is.na(cv_df$.rf_q95[ok_out])
      )
      if (has_rf_q) {
        hw_out <- pmax(
          (cv_df$.rf_q95[ok_out] - cv_df$.rf_q05[ok_out]) / 2,
          0.25
        )
        sc_90 <- as.numeric(stats::quantile(
          resid_abs / hw_out,
          probs = 0.90,
          na.rm = TRUE
        ))
        hw_f <- pmax((cv_df$.rf_q95[in_f] - cv_df$.rf_q05[in_f]) / 2, 0.25) *
          sc_90
      } else {
        hw_f <- rep(
          as.numeric(stats::quantile(resid_abs, probs = 0.90, na.rm = TRUE)),
          sum(in_f)
        )
      }
      cv_df$.pred_lower[in_f] <- clamp_vals(p_in - hw_f)
      cv_df$.pred_upper[in_f] <- clamp_vals(p_in + hw_f)
    }
  }
  cv_df$.pred_width <- cv_df$.pred_upper - cv_df$.pred_lower

  eval_df <- cv_df[!is.na(cv_df[[target_col]]), , drop = FALSE]
  cal_df <- cv_df[is_cal_row, , drop = FALSE]
  cv_metrics <- evaluate_predictions(
    eval_df,
    truth_col = target_col,
    pred_col = ".pred",
    lower_col = ".pred_lower",
    upper_col = ".pred_upper"
  )
  cv_metrics_by_source <- if ("source" %in% names(eval_df)) {
    evaluate_predictions(
      eval_df,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper",
      group_cols = "source"
    )
  } else {
    NULL
  }
  cv_metrics_by_precision <- if ("coord_precision" %in% names(eval_df)) {
    evaluate_predictions(
      eval_df,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper",
      group_cols = "coord_precision"
    )
  } else {
    NULL
  }

  has_sr_eval <- "in_pilot_aoi" %in%
    names(eval_df) &&
    any(!is.na(eval_df$in_pilot_aoi) & eval_df$in_pilot_aoi)
  sr_eval_df <- if (has_sr_eval) {
    eval_df[!is.na(eval_df$in_pilot_aoi) & eval_df$in_pilot_aoi, , drop = FALSE]
  } else {
    NULL
  }
  cv_metrics_sr <- if (!is.null(sr_eval_df)) {
    evaluate_predictions(
      sr_eval_df,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper"
    )
  } else {
    NULL
  }
  cv_metrics_sr_by_source <- if (
    !is.null(sr_eval_df) && "source" %in% names(sr_eval_df)
  ) {
    evaluate_predictions(
      sr_eval_df,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper",
      group_cols = "source"
    )
  } else {
    NULL
  }

  methods <- c(
    stats::setNames(p_cols, engines),
    equal_blend = ".pred_equal",
    convex_stack = ".pred_stack"
  )
  engine_comparison <- purrr::imap(methods, function(col_nm, m_nm) {
    tmp <- cal_df
    tmp$.tmp <- clamp_vals(tmp[[col_nm]])
    evaluate_predictions(tmp, target_col, ".tmp") |>
      dplyr::mutate(model = m_nm, .before = 1L)
  }) |>
    dplyr::bind_rows()

  stage1_weights <- NULL
  if (isTRUE(hurdle)) {
    stage1_weights <- if (identical(ensemble_method, "convex_stack")) {
      w1 <- fit_convex_ensemble_weights(
        cal_df[, s1_cols, drop = FALSE],
        as.integer(as.numeric(cal_df[[target_col]]) > 0),
        task = "binary"
      )
      stats::setNames(as.numeric(w1), engines)
    } else {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    }
    pos_cal <- cal_df[as.numeric(cal_df[[target_col]]) > 0, , drop = FALSE]
    weights <- if (identical(ensemble_method, "convex_stack")) {
      # Recompute un-multiplied conditional predictions on positive rows
      pos_mat <- sapply(engines, function(eng) {
        s1_v <- pmax(pos_cal[[paste0("s1_", eng)]], 1e-6)
        pos_cal[[paste0("pred_", eng)]] / s1_v
      })
      w2 <- fit_convex_ensemble_weights(
        as.data.frame(pos_mat),
        as.numeric(pos_cal[[target_col]]),
        task = "regression"
      )
      stats::setNames(as.numeric(w2), engines)
    } else {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    }
  } else {
    weights <- if (identical(ensemble_method, "convex_stack")) {
      w <- fit_convex_ensemble_weights(
        cal_df[, p_cols, drop = FALSE],
        cal_df[[target_col]],
        task = "regression"
      )
      stats::setNames(as.numeric(w), engines)
    } else {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    }
  }

  resid_all <- abs(cal_df[[target_col]] - cal_df$.pred)
  has_rf_all <- all(!is.na(cal_df$.rf_q05) & !is.na(cal_df$.rf_q95))
  interval_cal <- if (has_rf_all && nrow(cal_df) > 0L) {
    hw_scale <- if (isTRUE(hurdle)) cal_df$.pred_prob else 1.0
    hw_all <- pmax(hw_scale * (cal_df$.rf_q95 - cal_df$.rf_q05) / 2, 0.25)
    list(
      mode = "rf_scaled",
      value = as.numeric(stats::quantile(
        resid_all / hw_all,
        probs = 0.90,
        na.rm = TRUE
      ))
    )
  } else {
    list(
      mode = "const",
      value = as.numeric(stats::quantile(resid_all, probs = 0.90, na.rm = TRUE))
    )
  }

  train_df <- sf::st_drop_geometry(splits_obj$train)
  tr_full <- train_df[!is.na(train_df[[target_col]]), , drop = FALSE]
  if (use_exact_only) {
    tr_full <- tr_full[tr_full$coord_precision == "exact", , drop = FALSE]
  }

  final_stage1_recipe <- NULL
  final_stage1_fits <- NULL
  if (isTRUE(hurdle)) {
    final_stage1_recipe <- recipes::recipe(
      ~.,
      data = tr_full[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr_full[, avail_preds, drop = FALSE])
    x_s1_full <- recipes::bake(final_stage1_recipe, new_data = NULL)
    x_s1_full_raw <- fast_bake_recipe(
      final_stage1_recipe,
      tr_full[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    y_s1_full <- as.integer(as.numeric(tr_full[[target_col]]) > 0)
    w_s1_full <- make_weights(tr_full)
    vg_s1_full <- get_val_groups(tr_full)
    final_stage1_fits <- purrr::map(engines, function(eng) {
      fit_base_engine(
        x_df = if (identical(eng, "ranger")) x_s1_full else x_s1_full_raw,
        y = y_s1_full,
        task = "binary",
        engine = eng,
        num_trees = num_trees,
        seed = seed,
        num_threads = num_threads,
        case_weights = w_s1_full,
        val_groups = vg_s1_full
      )
    })
    names(final_stage1_fits) <- engines

    tr_s2_full <- tr_full[
      as.numeric(tr_full[[target_col]]) > 0,
      ,
      drop = FALSE
    ]
    rec_full <- recipes::recipe(
      ~.,
      data = tr_s2_full[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr_s2_full[, avail_preds, drop = FALSE])
    x_full <- recipes::bake(rec_full, new_data = NULL)
    x_full_raw <- fast_bake_recipe(
      rec_full,
      tr_s2_full[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    y_full <- as.numeric(tr_s2_full[[target_col]])
    w_full <- make_weights(tr_s2_full)
    vg_full <- get_val_groups(tr_s2_full)
  } else {
    rec_full <- recipes::recipe(
      ~.,
      data = tr_full[, avail_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr_full[, avail_preds, drop = FALSE])
    x_full <- recipes::bake(rec_full, new_data = NULL)
    x_full_raw <- fast_bake_recipe(
      rec_full,
      tr_full[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    y_full <- as.numeric(tr_full[[target_col]])
    w_full <- make_weights(tr_full)
    vg_full <- get_val_groups(tr_full)
  }

  final_fits <- purrr::map(engines, function(eng) {
    fit_base_engine(
      x_df = if (identical(eng, "ranger")) x_full else x_full_raw,
      y = y_full,
      task = "regression",
      engine = eng,
      num_trees = num_trees,
      seed = seed + 5L,
      num_threads = num_threads,
      case_weights = w_full,
      val_groups = vg_full
    )
  })
  names(final_fits) <- engines

  vi <- if ("ranger" %in% engines) {
    tibble::tibble(
      variable = names(final_fits$ranger$fit$variable.importance),
      importance = unname(as.numeric(
        final_fits$ranger$fit$variable.importance
      ))
    ) |>
      dplyr::arrange(dplyr::desc(.data$importance))
  } else {
    NULL
  }

  out <- list(
    target = target_col,
    predictor_cols = avail_preds,
    engines = engines,
    ensemble_method = ensemble_method,
    exact_only = use_exact_only,
    hurdle = isTRUE(hurdle),
    native_gbdt_na = TRUE,
    lower_bound = lower_bound,
    upper_bound = upper_bound,
    block_size_m = splits_obj$block_size_m,
    stage1_weights = stage1_weights,
    weights = weights,
    interval_cal = interval_cal,
    cv_metrics = cv_metrics,
    cv_metrics_sr = cv_metrics_sr,
    cv_metrics_by_source = cv_metrics_by_source,
    cv_metrics_sr_by_source = cv_metrics_sr_by_source,
    cv_metrics_by_precision = cv_metrics_by_precision,
    engine_comparison = engine_comparison,
    cv_predictions = cv_df,
    temporal_predictions = tibble::tibble(),
    temporal_metrics = NULL,
    temporal_metrics_unseen = NULL,
    final_stage1_recipe = final_stage1_recipe,
    final_stage1_fits = final_stage1_fits,
    final_recipe = rec_full,
    final_fits = final_fits,
    variable_importance = vi
  )

  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)
  t_eval <- test_df[!is.na(test_df[[target_col]]), , drop = FALSE]
  if (nrow(t_eval) > 0L) {
    t_preds <- predict_structural_ensemble_df(out, t_eval)
    temp_cols <- intersect(c(id_cols, "unseen_plot"), names(t_eval))
    temp_df <- dplyr::bind_cols(t_eval[, temp_cols, drop = FALSE], t_preds)
    out$temporal_predictions <- temp_df
    out$temporal_metrics <- evaluate_predictions(
      temp_df,
      truth_col = target_col,
      pred_col = ".pred",
      lower_col = ".pred_lower",
      upper_col = ".pred_upper"
    )
    if (
      "unseen_plot" %in%
        names(temp_df) &&
        any(u_idx <- !is.na(temp_df$unseen_plot) & temp_df$unseen_plot)
    ) {
      out$temporal_metrics_unseen <- evaluate_predictions(
        temp_df[u_idx, , drop = FALSE],
        truth_col = target_col,
        pred_col = ".pred",
        lower_col = ".pred_lower",
        upper_col = ".pred_upper"
      )
    }
  }

  out
}

#' Predict structural target and calibrated 90% PI from a fitted structural ensemble
#'
#' @param struct_model Fitted list returned by [fit_structural_ensemble()].
#' @param new_df Data frame containing `struct_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list of engine fits.
#'
#' @return Tibble with `.pred`, `.pred_lower`, `.pred_upper`, and `.pred_width`.
predict_structural_ensemble_df <- function(
  struct_model,
  new_df,
  hydrated = NULL,
  compute_intervals = TRUE,
  return_prob = FALSE,
  num_threads = NULL
) {
  preds_in <- new_df[, struct_model$predictor_cols, drop = FALSE]
  native_na <- isTRUE(struct_model$native_gbdt_na)
  is_hurdle <- isTRUE(struct_model$hurdle) &&
    !is.null(struct_model$final_stage1_fits)

  clamp_vals <- function(x) {
    if (!is.null(struct_model$lower_bound)) {
      x <- pmax(x, struct_model$lower_bound)
    }
    if (!is.null(struct_model$upper_bound)) {
      x <- pmin(x, struct_model$upper_bound)
    }
    x
  }

  p1_ens <- NULL
  if (is_hurdle) {
    x_s1 <- fast_bake_recipe(
      struct_model$final_stage1_recipe,
      preds_in,
      impute = TRUE
    )
    x_s1_raw <- if (native_na) {
      fast_bake_recipe(
        struct_model$final_stage1_recipe,
        preds_in,
        impute = FALSE
      )
    } else {
      x_s1
    }
    s1_fits <- if (!is.null(hydrated$stage1)) {
      hydrated$stage1
    } else {
      struct_model$final_stage1_fits
    }
    w1 <- struct_model$stage1_weights
    p1_ens <- numeric(nrow(x_s1))
    for (eng in names(w1)) {
      if (w1[[eng]] > 0) {
        x_e <- if (identical(eng, "ranger")) x_s1 else x_s1_raw
        p1_ens <- p1_ens +
          w1[[eng]] *
            predict_base_engine(s1_fits[[eng]], x_e, num_threads = num_threads)
      }
    }
    p1_ens <- pmin(pmax(p1_ens, 0), 1)
  }

  x_new <- fast_bake_recipe(struct_model$final_recipe, preds_in, impute = TRUE)
  x_new_raw <- if (native_na) {
    fast_bake_recipe(struct_model$final_recipe, preds_in, impute = FALSE)
  } else {
    x_new
  }
  fits <- if (is_hurdle && !is.null(hydrated$stage2)) {
    hydrated$stage2
  } else if (!is_hurdle && !is.null(hydrated)) {
    hydrated
  } else {
    struct_model$final_fits
  }
  w <- struct_model$weights

  p_ens <- numeric(nrow(x_new))
  for (eng in names(w)) {
    if (w[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_new else x_new_raw
      p_ens <- p_ens +
        w[[eng]] *
          predict_base_engine(fits[[eng]], x_e, num_threads = num_threads)
    }
  }

  p_ens <- clamp_vals(p_ens)
  if (is_hurdle) {
    p_ens <- clamp_vals(p1_ens * p_ens)
  }

  if (isTRUE(compute_intervals)) {
    cal <- struct_model$interval_cal
    hw <- if (identical(cal$mode, "rf_scaled") && "ranger" %in% names(fits)) {
      qm <- predict_base_engine(
        fits$ranger,
        x_new,
        quantiles = c(0.05, 0.95),
        num_threads = num_threads
      )
      hw_sc <- if (is_hurdle) p1_ens else 1.0
      pmax(hw_sc * (as.numeric(qm[, 2]) - as.numeric(qm[, 1])) / 2, 0.25) *
        cal$value
    } else {
      rep(cal$value, nrow(x_new))
    }
    p_lo <- if (is_hurdle) {
      ifelse(p1_ens < 0.05, 0, clamp_vals(p_ens - hw))
    } else {
      clamp_vals(p_ens - hw)
    }
    p_hi <- clamp_vals(p_ens + hw)
    p_w <- p_hi - p_lo
  } else {
    na_v <- rep(NA_real_, nrow(x_new))
    p_lo <- na_v
    p_hi <- na_v
    p_w <- na_v
  }
  out_tbl <- tibble::tibble(
    .pred = p_ens,
    .pred_lower = p_lo,
    .pred_upper = p_hi,
    .pred_width = p_w
  )
  if (isTRUE(return_prob)) {
    out_tbl$.pred_prob <- if (is_hurdle) {
      p1_ens
    } else {
      rep(NA_real_, nrow(x_new))
    }
  }
  out_tbl
}

#' Fit a sharp 30 m binary Forest vs. Non-Forest mask ensemble
#'
#' Trains a 3-engine (`ranger`, `lightgbm`, `xgboost`) convex-stacking binary
#' classifier strictly on 30 m sharp predictors (excluding coarse 500 m focal /
#' GEDI layers) with optional exact-coordinate sample weighting so wall-to-wall
#' forest/non-forest edges remain crisp at 30 m without coarse-scale bleed.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param predictor_cols Character vector of sharp 30 m predictor names.
#' @param engines Character vector of binary base learners.
#' @param exact_weight Numeric sample weight multiplier for
#'   `coord_precision == "exact"` plots (`3.0` default).
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return Portable list with `predictor_cols`, `engines`, `weights`,
#'   `prob_threshold`, `cv_metrics`, `cv_metrics_by_precision`,
#'   `temporal_metrics`, `final_recipe`, and `final_fits`.
fit_forest_mask_ensemble <- function(
  splits_obj,
  predictor_cols,
  engines = c("ranger", "lightgbm", "xgboost"),
  exact_weight = 3.0,
  exact_only = FALSE,
  cover_threshold = 0,
  prob_threshold = NULL,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))
  avail_preds <- intersect(predictor_cols, names(splits_obj$train))

  has_exact <- "coord_precision" %in%
    names(splits_obj$train) &&
    any(splits_obj$train$coord_precision == "exact", na.rm = TRUE)
  use_exact_only <- isTRUE(exact_only) && has_exact
  use_cover_thresh <- isTRUE(as.numeric(cover_threshold) > 0) &&
    "cover_tree_pct" %in% names(splits_obj$train)

  extract_target <- function(df) {
    if (use_cover_thresh) {
      ok <- !is.na(df$cover_tree_pct)
      list(
        df = df[ok, , drop = FALSE],
        y = as.integer(
          as.numeric(df$cover_tree_pct[ok]) >= as.numeric(cover_threshold)
        )
      )
    } else {
      ok <- !is.na(df$dominant_tree_group)
      list(
        df = df[ok, , drop = FALSE],
        y = as.integer(df$dominant_tree_group[ok] != "non_forest")
      )
    }
  }

  make_weights <- function(df) {
    if (
      !use_exact_only &&
        isTRUE(exact_weight != 1.0) &&
        "coord_precision" %in% names(df)
    ) {
      ifelse(df$coord_precision == "exact", as.numeric(exact_weight), 1.0)
    } else {
      NULL
    }
  }
  get_val_groups <- function(df) {
    if ("plot_id" %in% names(df)) as.character(df$plot_id) else NULL
  }

  id_cols <- intersect(
    c(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_year",
      "coord_precision",
      "in_pilot_aoi"
    ),
    names(splits_obj$train)
  )

  fold_dfs <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    tr_raw <- extract_target(rsample::analysis(sp))
    te_all <- rsample::assessment(sp)
    tr <- tr_raw$df
    y_tr <- tr_raw$y
    if (use_exact_only) {
      keep_ex <- tr$coord_precision == "exact"
      tr <- tr[keep_ex, , drop = FALSE]
      y_tr <- y_tr[keep_ex]
    }
    y_te <- if (use_cover_thresh) {
      ifelse(
        is.na(te_all$cover_tree_pct),
        NA_integer_,
        as.integer(
          as.numeric(te_all$cover_tree_pct) >= as.numeric(cover_threshold)
        )
      )
    } else {
      ifelse(
        is.na(te_all$dominant_tree_group),
        NA_integer_,
        as.integer(te_all$dominant_tree_group != "non_forest")
      )
    }
    w_tr <- make_weights(tr)
    vg_tr <- get_val_groups(tr)

    rec <- recipes::recipe(~., data = tr[, avail_preds, drop = FALSE]) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr[, avail_preds, drop = FALSE])
    xtr <- recipes::bake(rec, new_data = NULL)
    xte <- recipes::bake(rec, new_data = te_all[, avail_preds, drop = FALSE])
    xtr_raw <- fast_bake_recipe(
      rec,
      tr[, avail_preds, drop = FALSE],
      impute = FALSE
    )
    xte_raw <- fast_bake_recipe(
      rec,
      te_all[, avail_preds, drop = FALSE],
      impute = FALSE
    )

    preds_i <- list()
    for (eng in engines) {
      xtr_e <- if (identical(eng, "ranger")) xtr else xtr_raw
      xte_e <- if (identical(eng, "ranger")) xte else xte_raw
      fit_i <- fit_base_engine(
        x_df = xtr_e,
        y = y_tr,
        task = "binary",
        engine = eng,
        num_trees = num_trees,
        seed = seed + i * 10L,
        num_threads = num_threads,
        case_weights = w_tr,
        val_groups = vg_tr
      )
      preds_i[[paste0("pred_", eng)]] <- predict_base_engine(fit_i, xte_e)
    }

    dplyr::bind_cols(
      tibble::tibble(fold = splits_obj$resamples$id[[i]], is_forest = y_te),
      te_all[, id_cols, drop = FALSE],
      tibble::as_tibble(preds_i)
    )
  })

  cv_df <- dplyr::bind_rows(fold_dfs)
  p_cols <- paste0("pred_", engines)
  cv_df$.pred_prob <- NA_real_
  is_cal_row <- !is.na(cv_df$is_forest) &
    if (use_exact_only) {
      cv_df$coord_precision == "exact"
    } else {
      rep(TRUE, nrow(cv_df))
    }

  for (f in unique(cv_df$fold)) {
    in_f <- cv_df$fold == f
    ok_out <- !in_f & is_cal_row
    w_f <- fit_convex_ensemble_weights(
      cv_df[ok_out, p_cols, drop = FALSE],
      cv_df$is_forest[ok_out],
      task = "binary"
    )
    cv_df$.pred_prob[in_f] <- pmin(
      pmax(as.numeric(as.matrix(cv_df[in_f, p_cols, drop = FALSE]) %*% w_f), 0),
      1
    )
  }

  weights <- stats::setNames(
    as.numeric(fit_convex_ensemble_weights(
      cv_df[is_cal_row, p_cols, drop = FALSE],
      cv_df$is_forest[is_cal_row],
      task = "binary"
    )),
    engines
  )

  # Choose threshold: explicit Bayes/fixed cutoff when supplied, else exact-coordinate TSS
  if (
    !is.null(prob_threshold) &&
      is.finite(as.numeric(prob_threshold)) &&
      as.numeric(prob_threshold) > 0 &&
      as.numeric(prob_threshold) < 1
  ) {
    prob_threshold <- as.numeric(prob_threshold)
  } else {
    th_df <- if (
      "coord_precision" %in%
        names(cv_df) &&
        any(cv_df$coord_precision == "exact")
    ) {
      cv_df[cv_df$coord_precision == "exact", , drop = FALSE]
    } else {
      cv_df
    }
    th_eval <- evaluate_presence_predictions(th_df, "is_forest", ".pred_prob")
    prob_threshold <- if (is.finite(th_eval$threshold[[1]])) {
      as.numeric(th_eval$threshold[[1]])
    } else {
      0.5
    }
  }

  cv_metrics <- evaluate_presence_predictions(
    cv_df,
    "is_forest",
    ".pred_prob",
    threshold = prob_threshold
  )
  cv_metrics_sr <- if (
    "in_pilot_aoi" %in%
      names(cv_df) &&
      any(sr_idx <- !is.na(cv_df$in_pilot_aoi) & cv_df$in_pilot_aoi)
  ) {
    evaluate_presence_predictions(
      cv_df[sr_idx, , drop = FALSE],
      "is_forest",
      ".pred_prob",
      threshold = prob_threshold
    )
  } else {
    NULL
  }
  cv_by_prec <- if ("coord_precision" %in% names(cv_df)) {
    evaluate_presence_predictions(
      cv_df,
      "is_forest",
      ".pred_prob",
      threshold = prob_threshold,
      group_cols = "coord_precision"
    )
  } else {
    NULL
  }

  train_df <- sf::st_drop_geometry(splits_obj$train)
  tr_full_raw <- extract_target(train_df)
  tr_full <- tr_full_raw$df
  y_full <- tr_full_raw$y
  if (use_exact_only) {
    keep_ex <- tr_full$coord_precision == "exact"
    tr_full <- tr_full[keep_ex, , drop = FALSE]
    y_full <- y_full[keep_ex]
  }
  w_full <- make_weights(tr_full)
  vg_full <- get_val_groups(tr_full)

  rec_full <- recipes::recipe(
    ~.,
    data = tr_full[, avail_preds, drop = FALSE]
  ) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(training = tr_full[, avail_preds, drop = FALSE])
  x_full <- recipes::bake(rec_full, new_data = NULL)
  x_full_raw <- fast_bake_recipe(
    rec_full,
    tr_full[, avail_preds, drop = FALSE],
    impute = FALSE
  )

  final_fits <- purrr::map(engines, function(eng) {
    fit_base_engine(
      x_df = if (identical(eng, "ranger")) x_full else x_full_raw,
      y = y_full,
      task = "binary",
      engine = eng,
      num_trees = num_trees,
      seed = seed,
      num_threads = num_threads,
      case_weights = w_full,
      val_groups = vg_full
    )
  })
  names(final_fits) <- engines

  out <- list(
    predictor_cols = avail_preds,
    engines = engines,
    exact_weight = exact_weight,
    exact_only = use_exact_only,
    native_gbdt_na = TRUE,
    cover_threshold = if (use_cover_thresh) as.numeric(cover_threshold) else 0,
    weights = weights,
    prob_threshold = prob_threshold,
    cv_metrics = cv_metrics,
    cv_metrics_sr = cv_metrics_sr,
    cv_metrics_by_precision = cv_by_prec,
    cv_predictions = cv_df,
    temporal_metrics = NULL,
    temporal_metrics_unseen = NULL,
    final_recipe = rec_full,
    final_fits = final_fits
  )

  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)
  t_raw <- extract_target(test_df)
  t_eval <- t_raw$df
  if (nrow(t_eval) > 0L) {
    t_eval$is_forest <- t_raw$y
    t_eval$.pred_prob <- predict_forest_mask_df(out, t_eval)
    out$temporal_metrics <- evaluate_presence_predictions(
      t_eval,
      "is_forest",
      ".pred_prob",
      threshold = prob_threshold
    )
    if (
      "unseen_plot" %in%
        names(t_eval) &&
        any(u_idx <- !is.na(t_eval$unseen_plot) & t_eval$unseen_plot)
    ) {
      out$temporal_metrics_unseen <- evaluate_presence_predictions(
        t_eval[u_idx, , drop = FALSE],
        "is_forest",
        ".pred_prob",
        threshold = prob_threshold
      )
    }
  }

  out
}

#' Predict sharp 30 m forest probability from a fitted forest mask ensemble
#'
#' @param mask_model Fitted list from [fit_forest_mask_ensemble()].
#' @param new_df Data frame containing `mask_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list of base engine fits.
#' @param num_threads Optional integer CPU threads for prediction.
#'
#' @return Numeric vector of forest probabilities in `[0, 1]`.
predict_forest_mask_df <- function(
  mask_model,
  new_df,
  hydrated = NULL,
  num_threads = NULL
) {
  preds_in <- new_df[, mask_model$predictor_cols, drop = FALSE]
  native_na <- isTRUE(mask_model$native_gbdt_na)
  x_new <- fast_bake_recipe(mask_model$final_recipe, preds_in, impute = TRUE)
  x_new_raw <- if (native_na) {
    fast_bake_recipe(mask_model$final_recipe, preds_in, impute = FALSE)
  } else {
    x_new
  }
  fits <- if (!is.null(hydrated)) hydrated else mask_model$final_fits
  w <- mask_model$weights
  p_ens <- numeric(nrow(x_new))
  for (eng in names(w)) {
    if (w[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_new else x_new_raw
      p_ens <- p_ens +
        w[[eng]] *
          predict_base_engine(fits[[eng]], x_e, num_threads = num_threads)
    }
  }
  pmin(pmax(p_ens, 0), 1)
}

#' Fit, hydrate, and predict portable multiclass base learners (`ranger`, `lightgbm`, `xgboost`)
#'
#' @keywords internal
fit_multiclass_engine <- function(
  x_df,
  y_fct,
  engine = c("ranger", "lightgbm", "xgboost"),
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L,
  case_weights = NULL,
  val_groups = NULL
) {
  engine <- match.arg(engine)
  feat_names <- names(x_df)
  lvls <- levels(y_fct)
  k <- length(lvls)
  n_obs <- nrow(x_df)

  if (identical(engine, "ranger")) {
    fit <- ranger::ranger(
      x = x_df,
      y = y_fct,
      probability = TRUE,
      case.weights = case_weights,
      num.trees = as.integer(num_trees),
      min.node.size = 10L,
      num.threads = as.integer(num_threads),
      seed = as.integer(seed)
    )
    return(list(
      engine = "ranger",
      feature_names = feat_names,
      class_levels = lvls,
      fit = fit
    ))
  }

  x_mat <- as.matrix(x_df)
  storage.mode(x_mat) <- "double"
  y_int <- as.integer(y_fct) - 1L
  cls_cnt <- tabulate(as.integer(y_fct), nbins = k)
  use_es <- n_obs >= 500L && sum(cls_cnt >= 10L) >= max(2L, k - 1L)
  max_rounds <- if (use_es) 400L else min(as.integer(num_trees), 180L)
  es_rounds <- 25L

  if (use_es) {
    val_idx <- select_spatial_es_val_idx(
      n_obs = n_obs,
      y_vec = as.integer(y_fct),
      task = "multiclass",
      val_groups = val_groups,
      seed = seed + 111L
    )
    tr_idx <- setdiff(seq_len(n_obs), val_idx)
  }

  if (identical(engine, "lightgbm")) {
    params <- list(
      objective = "multiclass",
      metric = "multi_logloss",
      num_class = k,
      learning_rate = 0.03,
      num_leaves = min(23L, max(7L, as.integer(floor(n_obs / 10)))),
      max_depth = 5L,
      min_data_in_leaf = max(5L, min(15L, as.integer(floor(n_obs * 0.02)))),
      lambda_l2 = 5.0,
      feature_fraction = 0.7,
      bagging_fraction = 0.8,
      bagging_freq = 1L,
      num_threads = as.integer(num_threads),
      seed = as.integer(seed),
      verbose = -1L
    )
    nrounds_fit <- max_rounds
    if (use_es) {
      d_tr <- lightgbm::lgb.Dataset(
        data = x_mat[tr_idx, , drop = FALSE],
        label = y_int[tr_idx],
        weight = if (!is.null(case_weights)) case_weights[tr_idx] else NULL
      )
      d_val <- lightgbm::lgb.Dataset.create.valid(
        d_tr,
        data = x_mat[val_idx, , drop = FALSE],
        label = y_int[val_idx],
        weight = if (!is.null(case_weights)) case_weights[val_idx] else NULL
      )
      bst_es <- lightgbm::lgb.train(
        params = params,
        data = d_tr,
        nrounds = max_rounds,
        valids = list(val = d_val),
        early_stopping_rounds = es_rounds,
        verbose = -1L
      )
      best_it <- as.integer(bst_es$best_iter)
      nrounds_fit <- if (is.finite(best_it) && best_it > 10L) {
        min(max_rounds, as.integer(round(best_it * 1.05)))
      } else {
        180L
      }
    }
    dtrain <- lightgbm::lgb.Dataset(
      data = x_mat,
      label = y_int,
      weight = case_weights
    )
    bst <- lightgbm::lgb.train(
      params = params,
      data = dtrain,
      nrounds = nrounds_fit,
      verbose = -1L
    )
    return(list(
      engine = "lightgbm",
      feature_names = feat_names,
      class_levels = lvls,
      model_str = bst$save_model_to_string()
    ))
  }

  params <- list(
    objective = "multi:softprob",
    eval_metric = "mlogloss",
    num_class = k,
    eta = 0.03,
    max_depth = 4L,
    subsample = 0.8,
    colsample_bytree = 0.7,
    reg_lambda = 5.0,
    nthread = as.integer(num_threads),
    seed = as.integer(seed)
  )
  mk_dmat <- function(idx) {
    if (!is.null(case_weights)) {
      xgboost::xgb.DMatrix(
        data = x_mat[idx, , drop = FALSE],
        label = y_int[idx],
        weight = as.numeric(case_weights[idx])
      )
    } else {
      xgboost::xgb.DMatrix(
        data = x_mat[idx, , drop = FALSE],
        label = y_int[idx]
      )
    }
  }
  nrounds_fit <- max_rounds
  if (use_es) {
    d_tr <- mk_dmat(tr_idx)
    d_val <- mk_dmat(val_idx)
    bst_es <- xgboost::xgb.train(
      params = params,
      data = d_tr,
      nrounds = max_rounds,
      evals = list(val = d_val),
      early_stopping_rounds = es_rounds,
      verbose = 0L
    )
    best_it <- as.integer(xgboost::xgb.attr(bst_es, "best_iteration"))
    if (is.na(best_it)) {
      best_it <- tryCatch(
        as.integer(bst_es$best_iteration),
        error = function(e) NA_integer_
      )
    }
    nrounds_fit <- if (is.finite(best_it) && best_it > 10L) {
      min(max_rounds, as.integer(round(best_it * 1.05)))
    } else {
      180L
    }
  }
  dtrain <- if (!is.null(case_weights)) {
    xgboost::xgb.DMatrix(
      data = x_mat,
      label = y_int,
      weight = as.numeric(case_weights)
    )
  } else {
    xgboost::xgb.DMatrix(data = x_mat, label = y_int)
  }
  bst <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = nrounds_fit,
    verbose = 0L
  )
  list(
    engine = "xgboost",
    feature_names = feat_names,
    class_levels = lvls,
    raw_model = xgboost::xgb.save.raw(bst, raw_format = "ubj")
  )
}

predict_multiclass_engine <- function(fit_obj, x_df, num_threads = NULL) {
  x_sub <- x_df[, fit_obj$feature_names, drop = FALSE]
  lvls <- fit_obj$class_levels
  k <- length(lvls)
  n <- nrow(x_sub)

  if (identical(fit_obj$engine, "ranger")) {
    nt <- if (!is.null(num_threads)) as.integer(num_threads) else NULL
    pr <- stats::predict(
      fit_obj$fit,
      data = x_sub,
      num.threads = nt
    )$predictions
    out <- matrix(0.0, nrow = n, ncol = k, dimnames = list(NULL, lvls))
    common <- intersect(colnames(pr), lvls)
    out[, common] <- pr[, common, drop = FALSE]
    return(out)
  }

  x_mat <- as.matrix(x_sub)
  storage.mode(x_mat) <- "double"

  bst <- if (identical(fit_obj$engine, "lightgbm")) {
    if (!is.null(fit_obj$.booster)) {
      fit_obj$.booster
    } else {
      lightgbm::lgb.load(model_str = fit_obj$model_str)
    }
  } else {
    if (!is.null(fit_obj$.booster)) {
      fit_obj$.booster
    } else {
      xgboost::xgb.load.raw(fit_obj$raw_model)
    }
  }

  pr <- if (identical(fit_obj$engine, "lightgbm") && !is.null(num_threads)) {
    stats::predict(
      bst,
      x_mat,
      params = list(num_threads = as.integer(num_threads))
    )
  } else {
    stats::predict(bst, x_mat)
  }
  if (!is.matrix(pr)) {
    pr <- matrix(pr, nrow = n, ncol = k, byrow = TRUE)
  }
  colnames(pr) <- lvls
  pr
}

#' Fit a leak-free community dominant-tree-group multiclass meta-classifier
#'
#' Stacks strictly out-of-fold predictions from all active tree hurdle models
#' (11 presence probabilities & expected BAs), direct total BA, 4-season
#' structural ensembles (`cover_tree_pct`, `canopy_height_m`), and key
#' environmental anchors into a 3-engine (`ranger`, `lightgbm`, `xgboost`)
#' multiclass ensemble across the shared spatial block CV folds. Applies
#' nested-OOF prior-exponent logit adjustment (`p_c / pi_c^prior_adjust_alpha`)
#' to preserve rare-species recall while keeping calibrated posterior class
#' probabilities.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param group_models List of fitted models from [fit_tree_hurdle_group()].
#' @param total_ba_model Optional fitted model from [fit_total_tree_ba()].
#' @param cover_tree_model Optional fitted model from [fit_structural_ensemble()].
#' @param canopy_height_model Optional fitted model from
#'   [fit_structural_ensemble()].
#' @param anchor_cols Character vector of environmental anchor columns to
#'   include alongside OOF meta-predictions.
#' @param engines Character vector of multiclass base learners.
#' @param prior_adjust_alpha Numeric prior adjustment exponent in `[0, 1]`
#'   (`0` = pure Bayes argmax for overall accuracy; `0.25–0.35` balances overall
#'   accuracy and macro-F1). Defaults to `0.30`.
#' @param exact_weight Numeric sample weight multiplier for
#'   `coord_precision == "exact"` plots (`1.0` = unweighted). Defaults to `1.0`.
#' @param forest_only Logical; when `TRUE`, trains strictly on forested plots
#'   (`dominant_tree_group != "non_forest"`) so the meta-classifier models
#'   conditional species identity `P(species | forest)` while `forest_mask_model`
#'   owns the sharp 30 m forest/non-forest boundary. Defaults to `FALSE`.
#' @param forest_mask_model Optional fitted object from
#'   [fit_forest_mask_ensemble()], used for decoupled 12-class temporal holdout
#'   evaluation when `forest_only = TRUE`.
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return Portable list with `class_levels`, `class_priors`,
#'   `prior_adjust_alpha`, `meta_cols`, `anchor_cols`, `group_ids`, `engines`,
#'   `cv_metrics`, `cv_metrics_by_precision`, `engine_comparison`,
#'   `cv_predictions`, `temporal_metrics`, `final_recipe`, and `final_fits`.
fit_community_meta_classifier <- function(
  splits_obj,
  group_models,
  total_ba_model = NULL,
  cover_tree_model = NULL,
  canopy_height_model = NULL,
  anchor_cols = c(
    "elev_m",
    "elev_lat_adj_m",
    "prism_ppt",
    "prism_vpdmax_summer",
    "climate_aridity",
    "prism800_cwd_mm",
    "prism800_tmin_jan",
    "prism800_ppt_winter_frac",
    "hli",
    "northness",
    "hand_250m",
    "valley_depth_1000m",
    "twi_30m",
    "naip_crown_contrast",
    "s2_cire",
    "ls_winter_ndvi",
    "ls_ndvi",
    "ls_d_ndvi_sum_fall",
    "ls_tc_wet",
    "ls_ndvi_f500",
    "s1_vh_db_f500",
    "ls_tc_wet_f500",
    "ls_traj_nbr_drop10",
    "ls_traj_nbr_slope5",
    "gedi_rh98_mean",
    "gedi_agbd_mean",
    "gedi_fhd_mean"
  ),
  engines = c("ranger", "lightgbm", "xgboost"),
  prior_adjust_alpha = 0.30,
  exact_weight = 1.0,
  forest_only = FALSE,
  forest_mask_model = NULL,
  num_trees = 300L,
  seed = 2026L,
  num_threads = 4L
) {
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))
  keys <- c("fold", "plot_id", "source", "source_plot_id", "obs_year")
  group_ids <- vapply(group_models, `[[`, character(1), "group_id")

  # Assemble strictly out-of-fold meta-features on shared spatial folds
  base_keep <- intersect(
    c(
      keys,
      "coord_precision",
      "ecoregion_l3",
      "in_pilot_aoi",
      "dominant_tree_group"
    ),
    names(group_models[[1]]$cv_predictions)
  )
  meta_df <- group_models[[1]]$cv_predictions[, base_keep, drop = FALSE]

  for (gm in group_models) {
    gid <- gm$group_id
    sub <- gm$cv_predictions[,
      c(keys, ".pred_prob", ".pred_ba_expected"),
      drop = FALSE
    ]
    names(sub)[(length(keys) + 1L):ncol(sub)] <- c(
      paste0("meta_prob_", gid),
      paste0("meta_ba_", gid)
    )
    meta_df <- dplyr::left_join(meta_df, sub, by = keys)
  }

  pr_cols <- paste0("meta_prob_", group_ids)
  ba_cols <- paste0("meta_ba_", group_ids)
  meta_df$meta_max_prob <- apply(
    as.matrix(meta_df[, pr_cols, drop = FALSE]),
    1L,
    max
  )
  meta_df$meta_sum_ba <- rowSums(as.matrix(meta_df[, ba_cols, drop = FALSE]))

  if (!is.null(total_ba_model)) {
    tba_sub <- total_ba_model$cv_predictions |>
      dplyr::select(dplyr::all_of(keys), meta_total_ba = ".pred_total_ba") |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    meta_df <- dplyr::left_join(meta_df, tba_sub, by = keys)
  }
  if (!is.null(cover_tree_model)) {
    cov_sub <- cover_tree_model$cv_predictions |>
      dplyr::select(dplyr::all_of(keys), meta_cover_tree = ".pred") |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    meta_df <- dplyr::left_join(meta_df, cov_sub, by = keys)
  }
  if (!is.null(canopy_height_model)) {
    hgt_sub <- canopy_height_model$cv_predictions |>
      dplyr::select(dplyr::all_of(keys), meta_canopy_height = ".pred") |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    meta_df <- dplyr::left_join(meta_df, hgt_sub, by = keys)
  }

  train_tbl <- sf::st_drop_geometry(splits_obj$train)
  avail_anchors <- intersect(anchor_cols, names(train_tbl))
  if (length(avail_anchors) > 0L) {
    env_keys <- c("plot_id", "source", "source_plot_id", "obs_year")
    env_sub <- train_tbl[, c(env_keys, avail_anchors), drop = FALSE] |>
      dplyr::distinct(dplyr::across(dplyr::all_of(env_keys)), .keep_all = TRUE)
    meta_df <- dplyr::left_join(meta_df, env_sub, by = env_keys)
  }

  meta_cols <- intersect(
    c(
      "meta_cover_tree",
      "meta_canopy_height",
      "meta_total_ba",
      "meta_max_prob",
      "meta_sum_ba",
      pr_cols,
      ba_cols,
      avail_anchors
    ),
    names(meta_df)
  )

  use_forest_only <- isTRUE(forest_only)
  dom_df <- if (use_forest_only) {
    meta_df[
      !is.na(meta_df$dominant_tree_group) &
        meta_df$dominant_tree_group != "non_forest",
      ,
      drop = FALSE
    ]
  } else {
    meta_df[!is.na(meta_df$dominant_tree_group), , drop = FALSE]
  }
  lvls <- sort(unique(dom_df$dominant_tree_group))
  k <- length(lvls)

  make_mc_weights <- function(df) {
    if (isTRUE(exact_weight != 1.0) && "coord_precision" %in% names(df)) {
      ifelse(df$coord_precision == "exact", as.numeric(exact_weight), 1.0)
    } else {
      NULL
    }
  }
  w_dom_all <- make_mc_weights(dom_df)

  calc_weighted_priors <- function(y_vec, w_vec = NULL) {
    yf <- factor(y_vec, levels = lvls)
    if (is.null(w_vec)) {
      cnt <- as.numeric(table(yf))
    } else {
      cnt <- as.numeric(tapply(w_vec, yf, sum))
      cnt[is.na(cnt)] <- 0.0
    }
    stats::setNames(pmax(cnt / sum(cnt), 1e-4), lvls)
  }

  # Predict strictly out-of-fold onto ALL meta_df rows when forest_only = TRUE
  # so downstream decoupled forest-mask gating has OOF species preds everywhere
  eval_oof_df <- if (use_forest_only) meta_df else dom_df
  eng_probs_all <- stats::setNames(
    lapply(engines, function(e) {
      matrix(
        0.0,
        nrow = nrow(eval_oof_df),
        ncol = k,
        dimnames = list(NULL, lvls)
      )
    }),
    engines
  )

  all_folds <- unique(dom_df$fold)
  for (f in all_folds) {
    in_tr <- dom_df$fold != f
    in_te <- eval_oof_df$fold == f
    tr <- dom_df[in_tr, , drop = FALSE]
    te <- eval_oof_df[in_te, , drop = FALSE]

    rec <- recipes::recipe(~., data = tr[, meta_cols, drop = FALSE]) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(training = tr[, meta_cols, drop = FALSE])
    xtr <- recipes::bake(rec, new_data = NULL)
    xte <- recipes::bake(rec, new_data = te[, meta_cols, drop = FALSE])
    xtr_raw <- fast_bake_recipe(
      rec,
      tr[, meta_cols, drop = FALSE],
      impute = FALSE
    )
    xte_raw <- fast_bake_recipe(
      rec,
      te[, meta_cols, drop = FALSE],
      impute = FALSE
    )
    y_fct <- factor(tr$dominant_tree_group, levels = lvls)
    w_tr <- if (!is.null(w_dom_all)) w_dom_all[in_tr] else NULL
    vg_tr <- tr$fold

    for (eng in engines) {
      xtr_e <- if (identical(eng, "ranger")) xtr else xtr_raw
      xte_e <- if (identical(eng, "ranger")) xte else xte_raw
      fit_i <- fit_multiclass_engine(
        x_df = xtr_e,
        y_fct = y_fct,
        engine = eng,
        num_trees = num_trees,
        seed = seed + match(f, all_folds) * 10L,
        num_threads = num_threads,
        case_weights = w_tr,
        val_groups = vg_tr
      )
      eng_probs_all[[eng]][in_te, ] <- predict_multiclass_engine(fit_i, xte_e)
    }
  }

  dom_mask_in_eval <- if (use_forest_only) {
    !is.na(eval_oof_df$dominant_tree_group) &
      eval_oof_df$dominant_tree_group != "non_forest"
  } else {
    rep(TRUE, nrow(eval_oof_df))
  }
  eng_probs <- lapply(eng_probs_all, function(m) {
    m[dom_mask_in_eval, , drop = FALSE]
  })

  # Nested-OOF multiclass log-loss convex simplex weights across engines
  prob_ens_all <- matrix(
    0.0,
    nrow = nrow(eval_oof_df),
    ncol = k,
    dimnames = list(NULL, lvls)
  )
  for (f in unique(eval_oof_df$fold)) {
    in_f <- eval_oof_df$fold == f
    out_dom <- dom_df$fold != f
    w_f <- fit_convex_multiclass_weights(
      lapply(eng_probs, function(m) m[out_dom, , drop = FALSE]),
      dom_df$dominant_tree_group[out_dom],
      lvls
    )
    blended_f <- matrix(
      0.0,
      nrow = sum(in_f),
      ncol = k,
      dimnames = list(NULL, lvls)
    )
    for (eng in engines) {
      if (w_f[[eng]] > 0) {
        blended_f <- blended_f +
          w_f[[eng]] * eng_probs_all[[eng]][in_f, , drop = FALSE]
      }
    }
    prob_ens_all[in_f, ] <- blended_f
  }
  prob_ens <- prob_ens_all[dom_mask_in_eval, , drop = FALSE]
  meta_weights <- fit_convex_multiclass_weights(
    eng_probs,
    dom_df$dominant_tree_group,
    lvls
  )

  # Compute class_priors strictly on in_pilot_aoi == TRUE when available so
  # +50 km buffer rangeland skew does not inflate priors inside the pilot AOI.
  sr_prior_mask <- if (
    "in_pilot_aoi" %in%
      names(dom_df) &&
      any(!is.na(dom_df$in_pilot_aoi) & dom_df$in_pilot_aoi)
  ) {
    !is.na(dom_df$in_pilot_aoi) & dom_df$in_pilot_aoi
  } else {
    rep(TRUE, nrow(dom_df))
  }

  apply_prior_rule <- function(
    pmat,
    fold_vec,
    truth_vec,
    alpha,
    ref_fold_vec = fold_vec
  ) {
    pred_cls <- character(nrow(pmat))
    for (f in unique(fold_vec)) {
      in_f <- fold_vec == f
      out_ref <- (ref_fold_vec != f) & sr_prior_mask
      if (!any(out_ref)) {
        out_ref <- ref_fold_vec != f
      }
      w_out <- if (!is.null(w_dom_all)) w_dom_all[out_ref] else NULL
      pi_f <- as.numeric(calc_weighted_priors(truth_vec[out_ref], w_out))
      scores <- if (alpha > 0) {
        sweep(pmat[in_f, , drop = FALSE], 2L, pi_f^alpha, "/")
      } else {
        pmat[in_f, , drop = FALSE]
      }
      pred_cls[in_f] <- lvls[max.col(scores, ties.method = "first")]
    }
    pred_cls
  }

  eval_mc <- function(truth_vec, pred_vec, pmat = NULL) {
    obs_lvls <- unique(truth_vec)
    per_cls <- purrr::map_dfr(obs_lvls, function(cl) {
      tp <- sum(truth_vec == cl & pred_vec == cl)
      fp <- sum(truth_vec != cl & pred_vec == cl)
      fn <- sum(truth_vec == cl & pred_vec != cl)
      tn <- sum(truth_vec != cl & pred_vec != cl)
      prec <- if ((tp + fp) > 0L) tp / (tp + fp) else 0
      rec <- if ((tp + fn) > 0L) tp / (tp + fn) else 0
      spec <- if ((tn + fp) > 0L) tn / (tn + fp) else NA_real_
      f1 <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0
      tibble::tibble(f1 = f1, bal_acc = mean(c(rec, spec), na.rm = TRUE))
    })
    ll <- if (!is.null(pmat)) {
      idx <- cbind(seq_along(truth_vec), match(truth_vec, colnames(pmat)))
      -mean(log(pmin(pmax(pmat[idx], 1e-6), 1 - 1e-6)))
    } else {
      NA_real_
    }
    tibble::tibble(
      n = length(truth_vec),
      accuracy = mean(truth_vec == pred_vec),
      macro_f1 = mean(per_cls$f1, na.rm = TRUE),
      balanced_accuracy = mean(per_cls$bal_acc, na.rm = TRUE),
      multiclass_log_loss = ll
    )
  }

  pred_ens_all_cls <- apply_prior_rule(
    prob_ens_all,
    eval_oof_df$fold,
    dom_df$dominant_tree_group,
    prior_adjust_alpha,
    ref_fold_vec = dom_df$fold
  )
  eval_oof_df$.pred_dom_meta <- pred_ens_all_cls
  eval_oof_df$.pred_dom_prob <- prob_ens_all[cbind(
    seq_len(nrow(eval_oof_df)),
    match(pred_ens_all_cls, lvls)
  )]
  pred_ens_cls <- pred_ens_all_cls[dom_mask_in_eval]
  dom_df$.pred_dom_meta <- pred_ens_cls
  dom_df$.pred_dom_prob <- eval_oof_df$.pred_dom_prob[dom_mask_in_eval]

  cv_metrics <- eval_mc(dom_df$dominant_tree_group, pred_ens_cls, prob_ens)
  cv_by_prec <- if ("coord_precision" %in% names(dom_df)) {
    purrr::map_dfr(unique(dom_df$coord_precision), function(pr) {
      idx <- dom_df$coord_precision == pr
      eval_mc(
        dom_df$dominant_tree_group[idx],
        pred_ens_cls[idx],
        prob_ens[idx, , drop = FALSE]
      ) |>
        dplyr::mutate(coord_precision = pr, .before = 1L)
    })
  } else {
    NULL
  }

  eng_comp_list <- c(eng_probs, list(ensemble = prob_ens))
  engine_comparison <- purrr::imap(eng_comp_list, function(pmat, nm) {
    pr_c <- apply_prior_rule(
      pmat,
      dom_df$fold,
      dom_df$dominant_tree_group,
      prior_adjust_alpha
    )
    eval_mc(dom_df$dominant_tree_group, pr_c, pmat) |>
      dplyr::mutate(model = nm, .before = 1L)
  }) |>
    dplyr::bind_rows()

  # Fit final portable meta-classifier on all OOF meta-features
  rec_full <- recipes::recipe(~., data = dom_df[, meta_cols, drop = FALSE]) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(training = dom_df[, meta_cols, drop = FALSE])
  x_full <- recipes::bake(rec_full, new_data = NULL)
  x_full_raw <- fast_bake_recipe(
    rec_full,
    dom_df[, meta_cols, drop = FALSE],
    impute = FALSE
  )
  y_full <- factor(dom_df$dominant_tree_group, levels = lvls)
  w_prior_sr <- if (!is.null(w_dom_all)) w_dom_all[sr_prior_mask] else NULL
  class_priors <- calc_weighted_priors(
    dom_df$dominant_tree_group[sr_prior_mask],
    w_prior_sr
  )

  final_fits <- purrr::map(engines, function(eng) {
    fit_multiclass_engine(
      x_df = if (identical(eng, "ranger")) x_full else x_full_raw,
      y_fct = y_full,
      engine = eng,
      num_trees = num_trees,
      seed = seed,
      num_threads = num_threads,
      case_weights = w_dom_all,
      val_groups = dom_df$fold
    )
  })
  names(final_fits) <- engines

  out <- list(
    class_levels = lvls,
    class_priors = class_priors,
    prior_adjust_alpha = prior_adjust_alpha,
    exact_weight = as.numeric(exact_weight),
    forest_only = use_forest_only,
    native_gbdt_na = TRUE,
    weights = meta_weights,
    meta_cols = meta_cols,
    anchor_cols = avail_anchors,
    group_ids = group_ids,
    engines = engines,
    cv_metrics = cv_metrics,
    cv_metrics_by_precision = cv_by_prec,
    engine_comparison = engine_comparison,
    cv_predictions = eval_oof_df[,
      intersect(
        c(
          keys,
          "coord_precision",
          "in_pilot_aoi",
          "dominant_tree_group",
          ".pred_dom_meta",
          ".pred_dom_prob"
        ),
        names(eval_oof_df)
      ),
      drop = FALSE
    ],
    temporal_metrics = NULL,
    temporal_metrics_unseen = NULL,
    temporal_metrics_forest_only = NULL,
    final_recipe = rec_full,
    final_fits = final_fits
  )

  # Evaluate temporal holdout when available
  test_tbl <- sf::st_drop_geometry(splits_obj$temporal_test)
  t_sub <- test_tbl[!is.na(test_tbl$dominant_tree_group), , drop = FALSE]
  if (nrow(t_sub) > 0L) {
    t_meta <- tibble::tibble(.row_id = seq_len(nrow(t_sub)))
    t_tot_res <- if (!is.null(total_ba_model)) {
      predict_total_tree_ba_df(
        total_ba_model,
        t_sub,
        return_components = TRUE
      )
    } else {
      NULL
    }
    t_cov_vec <- if (!is.null(cover_tree_model)) {
      predict_structural_ensemble_df(
        cover_tree_model,
        t_sub,
        compute_intervals = FALSE
      )$.pred
    } else {
      NULL
    }
    t_hgt_vec <- if (!is.null(canopy_height_model)) {
      predict_structural_ensemble_df(
        canopy_height_model,
        t_sub,
        compute_intervals = FALSE
      )$.pred
    } else {
      NULL
    }

    is_comp <- identical(group_models[[1]]$stage2_mode, "compositional_share")
    if (is_comp && !is.null(t_tot_res)) {
      t_pmat <- matrix(
        NA_real_,
        nrow = nrow(t_sub),
        ncol = length(group_models),
        dimnames = list(NULL, group_ids)
      )
      for (g in seq_along(group_models)) {
        t_pmat[, g] <- predict_tree_presence_group_df(group_models[[g]], t_sub)
      }
      t_comp <- predict_compositional_ba_shares_df(
        group_models = group_models,
        new_df = t_sub,
        prob_matrix = t_pmat,
        total_ba_vec = t_tot_res$total_ba,
        total_ba_cond_vec = t_tot_res$total_ba_cond,
        cover_tree_vec = t_cov_vec,
        canopy_height_vec = t_hgt_vec,
        compute_intervals = FALSE
      )
      for (g in seq_along(group_models)) {
        gid <- group_ids[[g]]
        t_meta[[paste0("meta_prob_", gid)]] <- as.numeric(t_pmat[, g])
        t_meta[[paste0("meta_ba_", gid)]] <- as.numeric(
          t_comp$ba_expected_mat[, g]
        )
      }
    } else {
      for (gm in group_models) {
        pr_g <- predict_tree_hurdle_group_df(gm, t_sub)
        t_meta[[paste0("meta_prob_", gm$group_id)]] <- pr_g$.pred_prob
        t_meta[[paste0("meta_ba_", gm$group_id)]] <- pr_g$.pred_ba_expected
      }
    }
    t_meta$meta_max_prob <- apply(
      as.matrix(t_meta[, pr_cols, drop = FALSE]),
      1L,
      max
    )
    t_meta$meta_sum_ba <- rowSums(as.matrix(t_meta[, ba_cols, drop = FALSE]))
    if (!is.null(t_tot_res)) {
      t_meta$meta_total_ba <- t_tot_res$total_ba
    }
    if (!is.null(t_cov_vec)) {
      t_meta$meta_cover_tree <- t_cov_vec
    }
    if (!is.null(t_hgt_vec)) {
      t_meta$meta_canopy_height <- t_hgt_vec
    }
    for (ac in avail_anchors) {
      t_meta[[ac]] <- t_sub[[ac]]
    }
    t_pred <- predict_community_meta_df(out, t_meta)
    in_lvls <- t_sub$dominant_tree_group %in% lvls
    u_mask <- if ("unseen_plot" %in% names(t_sub)) {
      !is.na(t_sub$unseen_plot) & t_sub$unseen_plot
    } else {
      rep(FALSE, nrow(t_sub))
    }
    if (use_forest_only && !is.null(forest_mask_model)) {
      p_for_t <- predict_forest_mask_df(forest_mask_model, t_sub)
      fth_t <- as.numeric(forest_mask_model$prob_threshold %||% 0.5)
      pred_full_t <- ifelse(
        p_for_t < fth_t,
        "non_forest",
        t_pred$pred_dominant_group
      )
      in_full <- t_sub$dominant_tree_group %in% c("non_forest", lvls)
      if (any(in_full)) {
        out$temporal_metrics <- eval_mc(
          t_sub$dominant_tree_group[in_full],
          pred_full_t[in_full],
          NULL
        )
      }
      if (any(in_full & u_mask)) {
        out$temporal_metrics_unseen <- eval_mc(
          t_sub$dominant_tree_group[in_full & u_mask],
          pred_full_t[in_full & u_mask],
          NULL
        )
      }
      if (any(in_lvls)) {
        out$temporal_metrics_forest_only <- eval_mc(
          t_sub$dominant_tree_group[in_lvls],
          t_pred$pred_dominant_group[in_lvls],
          t_pred$prob_matrix[in_lvls, , drop = FALSE]
        )
      }
    } else if (any(in_lvls)) {
      out$temporal_metrics <- eval_mc(
        t_sub$dominant_tree_group[in_lvls],
        t_pred$pred_dominant_group[in_lvls],
        t_pred$prob_matrix[in_lvls, , drop = FALSE]
      )
      if (any(in_lvls & u_mask)) {
        out$temporal_metrics_unseen <- eval_mc(
          t_sub$dominant_tree_group[in_lvls & u_mask],
          t_pred$pred_dominant_group[in_lvls & u_mask],
          t_pred$prob_matrix[in_lvls & u_mask, , drop = FALSE]
        )
      }
    }
  }

  out
}

#' Predict dominant tree group and calibrated probabilities from a community meta-classifier
#'
#' @param meta_model Fitted list returned by [fit_community_meta_classifier()].
#' @param meta_df Data frame containing `meta_model$meta_cols`.
#' @param hydrated Optional pre-hydrated list of multiclass engine fits.
#'
#' @return List with `pred_dominant_group` (character), `pred_dominant_prob`
#'   (calibrated posterior probability of the assigned class), and `prob_matrix`
#'   (`N x K` posterior class probability matrix).
predict_community_meta_df <- function(
  meta_model,
  meta_df,
  hydrated = NULL,
  num_threads = NULL
) {
  preds_in <- meta_df[, meta_model$meta_cols, drop = FALSE]
  native_na <- isTRUE(meta_model$native_gbdt_na)
  x_new <- fast_bake_recipe(meta_model$final_recipe, preds_in, impute = TRUE)
  x_new_raw <- if (native_na) {
    fast_bake_recipe(meta_model$final_recipe, preds_in, impute = FALSE)
  } else {
    x_new
  }
  fits <- if (!is.null(hydrated)) hydrated else meta_model$final_fits
  eng_names <- names(fits)
  prob_list <- purrr::map(eng_names, function(eng) {
    x_e <- if (identical(eng, "ranger")) x_new else x_new_raw
    predict_multiclass_engine(
      fits[[eng]],
      x_df = x_e,
      num_threads = num_threads
    )
  })
  names(prob_list) <- eng_names
  w <- meta_model$weights
  if (!is.null(w) && all(eng_names %in% names(w))) {
    prob_ens <- matrix(
      0.0,
      nrow = nrow(x_new),
      ncol = length(meta_model$class_levels),
      dimnames = list(NULL, meta_model$class_levels)
    )
    for (eng in eng_names) {
      if (w[[eng]] > 0) {
        prob_ens <- prob_ens + w[[eng]] * prob_list[[eng]]
      }
    }
  } else {
    prob_ens <- Reduce(`+`, prob_list) / length(prob_list)
  }

  lvls <- meta_model$class_levels
  alpha <- if (!is.null(meta_model$prior_adjust_alpha)) {
    meta_model$prior_adjust_alpha
  } else {
    0.0
  }
  scores <- if (alpha > 0 && !is.null(meta_model$class_priors)) {
    sweep(prob_ens, 2L, meta_model$class_priors[lvls]^alpha, "/")
  } else {
    prob_ens
  }
  top_idx <- max.col(scores, ties.method = "first")
  pred_cls <- lvls[top_idx]
  pred_prob <- prob_ens[cbind(seq_len(nrow(prob_ens)), top_idx)]

  list(
    pred_dominant_group = pred_cls,
    pred_dominant_prob = as.numeric(pred_prob),
    prob_matrix = prob_ens
  )
}

#' Derive community-level dominant tree group and total BA evaluation from hurdle models
#'
#' Combines out-of-fold spatial CV predictions across all active tree species
#' groups (evaluated on shared folds), derives `pred_total_ba_m2_ha`, relative
#' BA shares, and `pred_dominant_group` (gated to `"non_forest"` when max
#' presence probability falls below `non_forest_prob_thresh`). When
#' `total_ba_model` (from [fit_total_tree_ba()]) is supplied, reconciles
#' per-group expected BAs proportionally so species BAs sum identically to the
#' unbiased direct total-BA prediction while reporting both raw sum and
#' reconciled total-BA metrics.
#'
#' @param group_models List of fitted models from [fit_tree_hurdle_group()].
#' @param non_forest_prob_thresh Numeric probability gate below which a plot is
#'   classified as `"non_forest"` under the heuristic `argmax(BA)` rule.
#'   Defaults to `0.25`.
#' @param total_ba_model Optional fitted object from [fit_total_tree_ba()].
#' @param community_meta_model Optional fitted object from
#'   [fit_community_meta_classifier()]; when supplied, replaces the heuristic
#'   `argmax(BA)` dominant-group rule with the learned multiclass meta-ensemble
#'   while retaining heuristic metrics for side-by-side comparison.
#'
#' @return A list with `plot_community_preds`, `dominant_metrics`,
#'   `dominant_metrics_by_precision`, `dominant_metrics_heuristic`,
#'   `dominant_metrics_heuristic_by_precision`, `dominant_method`,
#'   `confusion_matrix`, `total_ba_metrics`, `total_ba_sum_metrics`,
#'   `per_group_summary`, and `ensemble_summary`.
derive_community_predictions <- function(
  group_models,
  non_forest_prob_thresh = 0.25,
  total_ba_model = NULL,
  community_meta_model = NULL,
  forest_mask_model = NULL
) {
  if (length(group_models) == 0L) {
    stop(
      "group_models must contain at least one fitted group model.",
      call. = FALSE
    )
  }

  keys <- c("fold", "plot_id", "source", "source_plot_id", "obs_year")

  long_preds <- purrr::map(group_models, function(gm) {
    keep <- intersect(
      c(
        keys,
        "coord_precision",
        "ecoregion_l3",
        "in_pilot_aoi",
        ".is_water_barren",
        "dominant_tree_group",
        "total_tree_ba_m2_ha",
        ".pred_prob",
        ".pred_ba_expected",
        ".pred_ba_width"
      ),
      names(gm$cv_predictions)
    )
    gm$cv_predictions[, keep, drop = FALSE] |>
      dplyr::mutate(group_id = gm$group_id)
  }) |>
    dplyr::bind_rows()

  meta_cols <- intersect(
    c(
      keys,
      "coord_precision",
      "ecoregion_l3",
      "in_pilot_aoi",
      ".is_water_barren",
      "dominant_tree_group",
      "total_tree_ba_m2_ha"
    ),
    names(long_preds)
  )

  # Community summary per plot-visit
  comm_df <- long_preds |>
    dplyr::group_by(dplyr::across(dplyr::all_of(meta_cols))) |>
    dplyr::summarise(
      pred_total_ba_sum_m2_ha = sum(.data$.pred_ba_expected, na.rm = TRUE),
      max_pres_prob = max(.data$.pred_prob, na.rm = TRUE),
      mean_ba_width = mean(.data$.pred_ba_width, na.rm = TRUE),
      top_group = .data$group_id[order(
        -.data$.pred_ba_expected,
        -.data$.pred_prob
      )[[1]]],
      .groups = "drop"
    ) |>
    dplyr::mutate(
      pred_dominant_group_heuristic = dplyr::if_else(
        .data$max_pres_prob < non_forest_prob_thresh,
        "non_forest",
        .data$top_group
      )
    ) |>
    dplyr::select(-"top_group")

  dom_method <- if (!is.null(community_meta_model)) {
    meta_sub <- community_meta_model$cv_predictions |>
      dplyr::select(
        dplyr::all_of(c(keys, ".pred_dom_meta", ".pred_dom_prob"))
      ) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    comm_df <- dplyr::left_join(comm_df, meta_sub, by = keys) |>
      dplyr::mutate(
        pred_dominant_group = dplyr::coalesce(
          .data$.pred_dom_meta,
          .data$pred_dominant_group_heuristic
        ),
        pred_dominant_prob = .data$.pred_dom_prob
      ) |>
      dplyr::select(-".pred_dom_meta", -".pred_dom_prob")
    if (
      isTRUE(community_meta_model$forest_only) && !is.null(forest_mask_model)
    ) {
      fth <- as.numeric(forest_mask_model$prob_threshold %||% 0.5)
      fmask_sub <- forest_mask_model$cv_predictions |>
        dplyr::select(dplyr::all_of(c(keys, ".pred_prob"))) |>
        dplyr::rename(.pred_fmask = ".pred_prob") |>
        dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
      comm_df <- dplyr::left_join(comm_df, fmask_sub, by = keys) |>
        dplyr::mutate(
          pred_dominant_group = dplyr::if_else(
            !is.na(.data$.pred_fmask) & .data$.pred_fmask < fth,
            "non_forest",
            .data$pred_dominant_group
          ),
          pred_dominant_prob = dplyr::if_else(
            !is.na(.data$.pred_fmask) & .data$.pred_fmask < fth,
            1 - .data$.pred_fmask,
            .data$pred_dominant_prob
          )
        ) |>
        dplyr::select(-".pred_fmask")
      "decoupled_forest_mask_meta"
    } else {
      "meta_classifier"
    }
  } else {
    comm_df <- comm_df |>
      dplyr::mutate(
        pred_dominant_group = .data$pred_dominant_group_heuristic
      )
    "heuristic_argmax_ba"
  }

  if (!".is_water_barren" %in% names(comm_df)) {
    comm_df$.is_water_barren <- FALSE
  }
  comm_df$.is_water_barren <- !is.na(comm_df$.is_water_barren) &
    comm_df$.is_water_barren

  # Continuous total BA is gated ONLY by the physical water/barren gate and its own
  # P(BA > 0) hurdle model (never zeroed by the >=10% categorical forest mask),
  # preserving nonzero basal area in sparse 1%-9% woodlands identically in CV & tiles.
  if (!is.null(total_ba_model)) {
    direct_df <- total_ba_model$cv_predictions |>
      dplyr::select(dplyr::all_of(c(keys, ".pred_total_ba"))) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    comm_df <- dplyr::left_join(comm_df, direct_df, by = keys) |>
      dplyr::mutate(
        pred_total_ba_m2_ha = dplyr::if_else(
          .data$.is_water_barren,
          0.0,
          dplyr::coalesce(.data$.pred_total_ba, .data$pred_total_ba_sum_m2_ha)
        )
      ) |>
      dplyr::select(-".pred_total_ba")
  } else {
    comm_df <- comm_df |>
      dplyr::mutate(
        pred_total_ba_m2_ha = dplyr::if_else(
          .data$.is_water_barren,
          0.0,
          .data$pred_total_ba_sum_m2_ha
        )
      )
  }

  # Wide relative BA shares (sum to 1 wherever continuous BA > 0, 0 on water/barren)
  rel_wide <- long_preds |>
    dplyr::select(dplyr::all_of(c(keys, "group_id", ".pred_ba_expected"))) |>
    dplyr::left_join(
      comm_df |>
        dplyr::select(dplyr::all_of(c(
          keys,
          "pred_total_ba_sum_m2_ha",
          ".is_water_barren"
        ))),
      by = keys
    ) |>
    dplyr::mutate(
      rel_share = dplyr::if_else(
        .data$.is_water_barren | .data$pred_total_ba_sum_m2_ha <= 0,
        0.0,
        .data$.pred_ba_expected / .data$pred_total_ba_sum_m2_ha
      )
    ) |>
    dplyr::select(dplyr::all_of(c(keys, "group_id", "rel_share"))) |>
    tidyr::pivot_wider(
      names_from = "group_id",
      values_from = "rel_share",
      names_prefix = "rel_ba_"
    )

  comm_df <- dplyr::left_join(comm_df, rel_wide, by = keys)

  calc_dom <- function(df, pred_col = "pred_dominant_group") {
    ok <- !is.na(df$dominant_tree_group) & !is.na(df[[pred_col]])
    sub <- df[ok, , drop = FALSE]
    if (nrow(sub) == 0L) {
      return(tibble::tibble(
        n = 0L,
        accuracy = NA_real_,
        macro_f1 = NA_real_,
        balanced_accuracy = NA_real_
      ))
    }
    lvls <- sort(unique(c(sub$dominant_tree_group, sub[[pred_col]])))
    tr <- factor(sub$dominant_tree_group, levels = lvls)
    pr <- factor(sub[[pred_col]], levels = lvls)

    # Macro-F1 & balanced accuracy across observed classes
    obs_lvls <- unique(sub$dominant_tree_group)
    per_cls <- purrr::map_dfr(obs_lvls, function(cl) {
      tp <- sum(tr == cl & pr == cl)
      fp <- sum(tr != cl & pr == cl)
      fn <- sum(tr == cl & pr != cl)
      tn <- sum(tr != cl & pr != cl)
      prec <- if ((tp + fp) > 0L) tp / (tp + fp) else 0
      rec <- if ((tp + fn) > 0L) tp / (tp + fn) else 0
      spec <- if ((tn + fp) > 0L) tn / (tn + fp) else NA_real_
      f1 <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0
      tibble::tibble(f1 = f1, bal_acc = mean(c(rec, spec), na.rm = TRUE))
    })

    tibble::tibble(
      n = nrow(sub),
      accuracy = mean(as.character(tr) == as.character(pr)),
      macro_f1 = mean(per_cls$f1, na.rm = TRUE),
      balanced_accuracy = mean(per_cls$bal_acc, na.rm = TRUE)
    )
  }

  dom_metrics <- calc_dom(comm_df, "pred_dominant_group")
  dom_by_prec <- if ("coord_precision" %in% names(comm_df)) {
    comm_df |>
      dplyr::group_by(.data$coord_precision) |>
      dplyr::group_modify(~ calc_dom(.x, "pred_dominant_group")) |>
      dplyr::ungroup()
  } else {
    NULL
  }

  has_sr_comm <- "in_pilot_aoi" %in%
    names(comm_df) &&
    any(!is.na(comm_df$in_pilot_aoi) & comm_df$in_pilot_aoi)
  comm_sr_df <- if (has_sr_comm) {
    comm_df[!is.na(comm_df$in_pilot_aoi) & comm_df$in_pilot_aoi, , drop = FALSE]
  } else {
    NULL
  }
  dom_metrics_sr <- if (!is.null(comm_sr_df)) {
    calc_dom(comm_sr_df, "pred_dominant_group")
  } else {
    NULL
  }
  dom_sr_by_prec <- if (
    !is.null(comm_sr_df) && "coord_precision" %in% names(comm_sr_df)
  ) {
    comm_sr_df |>
      dplyr::group_by(.data$coord_precision) |>
      dplyr::group_modify(~ calc_dom(.x, "pred_dominant_group")) |>
      dplyr::ungroup()
  } else {
    NULL
  }

  dom_metrics_heur <- calc_dom(comm_df, "pred_dominant_group_heuristic")
  dom_heur_by_prec <- if ("coord_precision" %in% names(comm_df)) {
    comm_df |>
      dplyr::group_by(.data$coord_precision) |>
      dplyr::group_modify(~ calc_dom(.x, "pred_dominant_group_heuristic")) |>
      dplyr::ungroup()
  } else {
    NULL
  }

  conf_mat <- comm_df |>
    dplyr::filter(
      !is.na(.data$dominant_tree_group),
      !is.na(.data$pred_dominant_group)
    ) |>
    dplyr::count(
      truth = .data$dominant_tree_group,
      predicted = .data$pred_dominant_group,
      name = "n"
    ) |>
    dplyr::arrange(dplyr::desc(.data$n))

  total_ba_metrics <- if ("total_tree_ba_m2_ha" %in% names(comm_df)) {
    evaluate_predictions(
      comm_df[!is.na(comm_df$total_tree_ba_m2_ha), , drop = FALSE],
      truth_col = "total_tree_ba_m2_ha",
      pred_col = "pred_total_ba_m2_ha"
    )
  } else {
    NULL
  }

  total_ba_metrics_sr <- if (
    !is.null(comm_sr_df) && "total_tree_ba_m2_ha" %in% names(comm_sr_df)
  ) {
    evaluate_predictions(
      comm_sr_df[!is.na(comm_sr_df$total_tree_ba_m2_ha), , drop = FALSE],
      truth_col = "total_tree_ba_m2_ha",
      pred_col = "pred_total_ba_m2_ha"
    )
  } else {
    NULL
  }

  total_ba_sum_metrics <- if ("total_tree_ba_m2_ha" %in% names(comm_df)) {
    evaluate_predictions(
      comm_df[!is.na(comm_df$total_tree_ba_m2_ha), , drop = FALSE],
      truth_col = "total_tree_ba_m2_ha",
      pred_col = "pred_total_ba_sum_m2_ha"
    )
  } else {
    NULL
  }

  per_group_summary <- purrr::map(group_models, function(gm) {
    sr_p <- gm$presence_cv_metrics_sr
    sr_b <- gm$cond_ba_cv_metrics_sr
    tibble::tibble(
      group_id = gm$group_id,
      n_pos = gm$presence_cv_metrics$n_pos[[1]],
      roc_auc = gm$presence_cv_metrics$roc_auc[[1]],
      pr_auc = gm$presence_cv_metrics$pr_auc[[1]],
      brier_score = gm$presence_cv_metrics$brier_score[[1]],
      tss = gm$presence_cv_metrics$tss[[1]],
      sr_roc_auc = if (!is.null(sr_p)) sr_p$roc_auc[[1]] else NA_real_,
      sr_pr_auc = if (!is.null(sr_p)) sr_p$pr_auc[[1]] else NA_real_,
      cond_ba_rmse = gm$cond_ba_cv_metrics$rmse[[1]],
      cond_ba_rsq = gm$cond_ba_cv_metrics$rsq[[1]],
      cond_ba_rsq_trad = if ("rsq_trad" %in% names(gm$cond_ba_cv_metrics)) {
        gm$cond_ba_cv_metrics$rsq_trad[[1]]
      } else {
        NA_real_
      },
      sr_cond_ba_rsq_trad = if (!is.null(sr_b) && "rsq_trad" %in% names(sr_b)) {
        sr_b$rsq_trad[[1]]
      } else {
        NA_real_
      },
      cond_ba_coverage = gm$cond_ba_cv_metrics$coverage[[1]],
      hurdle_ba_rmse = gm$hurdle_ba_cv_metrics$rmse[[1]],
      hurdle_ba_rsq = gm$hurdle_ba_cv_metrics$rsq[[1]],
      hurdle_ba_rsq_trad = if ("rsq_trad" %in% names(gm$hurdle_ba_cv_metrics)) {
        gm$hurdle_ba_cv_metrics$rsq_trad[[1]]
      } else {
        NA_real_
      }
    )
  }) |>
    dplyr::bind_rows()

  s1_all <- purrr::map(group_models, "stage1_comparison") |>
    dplyr::bind_rows() |>
    dplyr::group_by(.data$stage, .data$model) |>
    dplyr::summarise(
      mean_roc_auc = mean(.data$roc_auc, na.rm = TRUE),
      mean_pr_auc = mean(.data$pr_auc, na.rm = TRUE),
      mean_brier = mean(.data$brier_score, na.rm = TRUE),
      mean_log_loss = mean(.data$log_loss, na.rm = TRUE),
      .groups = "drop"
    )

  s2_df <- purrr::map(group_models, "stage2_comparison") |>
    dplyr::bind_rows()
  if (!"rsq_trad" %in% names(s2_df)) {
    s2_df$rsq_trad <- NA_real_
  }
  s2_all <- s2_df |>
    dplyr::group_by(.data$stage, .data$model) |>
    dplyr::summarise(
      mean_rmse = mean(.data$rmse, na.rm = TRUE),
      mean_mae = mean(.data$mae, na.rm = TRUE),
      mean_rsq = mean(.data$rsq, na.rm = TRUE),
      mean_rsq_trad = mean(.data$rsq_trad, na.rm = TRUE),
      .groups = "drop"
    )

  list(
    plot_community_preds = comm_df,
    dominant_method = dom_method,
    dominant_metrics = dom_metrics,
    dominant_metrics_sr = dom_metrics_sr,
    dominant_metrics_by_precision = dom_by_prec,
    dominant_metrics_sr_by_precision = dom_sr_by_prec,
    dominant_metrics_heuristic = dom_metrics_heur,
    dominant_metrics_heuristic_by_precision = dom_heur_by_prec,
    confusion_matrix = conf_mat,
    total_ba_metrics = total_ba_metrics,
    total_ba_metrics_sr = total_ba_metrics_sr,
    total_ba_sum_metrics = total_ba_sum_metrics,
    per_group_summary = per_group_summary,
    ensemble_summary = list(presence = s1_all, cond_ba = s2_all)
  )
}
