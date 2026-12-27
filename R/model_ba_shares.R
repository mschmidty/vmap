#' Compute repeat-visit-normalized sample weights with optional exact-plot upweighting
#'
#' Normalizes sample weights by the number of visits per unique `plot_id` so a
#' remeasured plot (e.g., 4 NEON visits) contributes the same total weight as a
#' single-visit plot of the same coordinate precision, while optionally
#' upweighting `coord_precision == "exact"` plots by `exact_weight`.
#'
#' @param df Data frame containing optional `plot_id` and `coord_precision`
#'   columns.
#' @param exact_weight Numeric multiplier for `coord_precision == "exact"` rows.
#'   Defaults to `1.0`.
#' @param normalize_visits Logical; if `TRUE`, divides each row's weight by the
#'   count of rows sharing its `plot_id` within `df`. Defaults to `TRUE`.
#'
#' @return Numeric vector of positive sample weights of length `nrow(df)`, or
#'   `NULL` when all weights equal `1.0`.
compute_plot_visit_weights <- function(
  df,
  exact_weight = 1.0,
  normalize_visits = TRUE
) {
  n <- nrow(df)
  if (n == 0L) {
    return(NULL)
  }
  w <- if (isTRUE(exact_weight != 1.0) && "coord_precision" %in% names(df)) {
    ifelse(
      !is.na(df$coord_precision) & df$coord_precision == "exact",
      as.numeric(exact_weight),
      1.0
    )
  } else {
    rep(1.0, n)
  }

  if (isTRUE(normalize_visits) && "plot_id" %in% names(df)) {
    pids <- as.character(df$plot_id)
    ok_pid <- !is.na(pids) & nzchar(pids)
    if (any(ok_pid)) {
      cnt <- table(pids[ok_pid])
      n_vis <- rep(1.0, n)
      n_vis[ok_pid] <- as.numeric(cnt[pids[ok_pid]])
      w <- w / pmax(n_vis, 1.0)
    }
  }

  if (all(abs(w - 1.0) < 1e-12)) {
    return(NULL)
  }
  as.numeric(w)
}

#' Select stand-scale environmental, focal, LiDAR, climate, soil, and disturbance predictors
#'
#' Filters a full predictor vector to stand-scale covariates suited to
#' coordinate-fuzzed FIA basal area modeling (250 m / 500 m focal windows,
#' GEDI 500 m LiDAR, PRISM & bioclimatic climate, MTBS fire history, 10-yr
#' Landsat disturbance trajectory, topography, coordinates, and SoilGrids),
#' excluding noisy single-pixel 30 m raw spectral/SAR/NAIP bands. Falls back to
#' `predictor_cols` when none match (e.g., compact synthetic unit tests).
#'
#' @param predictor_cols Character vector of candidate predictor column names.
#'
#' @return Character vector of stand-scale predictor names.
stand_scale_predictor_names <- function(predictor_cols) {
  pat <- paste(
    c(
      "_f250$",
      "_f500$",
      "^gedi_",
      "^prism",
      "^climate_",
      "^mtbs_",
      "^ls_traj_",
      "^elev_",
      "^slope_",
      "^northness$",
      "^eastness$",
      "^hli$",
      "^lat_deg$",
      "^lon_deg$",
      "^soil_"
    ),
    collapse = "|"
  )
  stand <- predictor_cols[grepl(pat, predictor_cols)]
  if (length(stand) == 0L) predictor_cols else stand
}

#' Predict Stage 1 presence probability only for one tree species group
#'
#' Fast Stage 1-only probability helper used when Stage 2 basal area is modeled
#' jointly via [fit_compositional_ba_shares()].
#'
#' @param group_model Fitted group list containing `predictor_cols`,
#'   `final_stage1_recipe`, `final_stage1_fits`, and `stage1_weights`.
#' @param new_df Data frame containing `group_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list with `stage1` engine fits.
#' @param num_threads Optional integer thread count override.
#'
#' @return Numeric vector of presence probabilities in `[0, 1]`.
predict_tree_presence_group_df <- function(
  group_model,
  new_df,
  hydrated = NULL,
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
  pmin(pmax(p_ens, 0), 1)
}

#' Build OOF/predicted community & structure context features for compositional BA shares
#'
#' @keywords internal
build_share_context_df <- function(
  prob_matrix,
  group_ids,
  total_ba_vec,
  total_ba_cond_vec,
  cover_tree_vec = NULL,
  canopy_height_vec = NULL
) {
  pmat <- as.matrix(prob_matrix)
  colnames(pmat) <- group_ids
  p_sum <- rowSums(pmat, na.rm = TRUE)
  p_max <- apply(pmat, 1L, max)
  denom <- pmax(p_sum, 1e-6)

  ctx <- list(
    oof_total_ba = pmax(as.numeric(total_ba_vec), 0),
    oof_total_ba_cond = pmax(as.numeric(total_ba_cond_vec), 0)
  )
  if (!is.null(cover_tree_vec)) {
    ctx$oof_cover_tree <- as.numeric(cover_tree_vec)
  }
  if (!is.null(canopy_height_vec)) {
    ctx$oof_canopy_height <- as.numeric(canopy_height_vec)
  }
  ctx$oof_prob_sum <- p_sum
  ctx$oof_prob_max <- p_max
  for (g in seq_along(group_ids)) {
    gid <- group_ids[[g]]
    ctx[[paste0("oof_prob_", gid)]] <- as.numeric(pmat[, g])
    ctx[[paste0("oof_prob_rel_", gid)]] <- as.numeric(pmat[, g]) / denom
  }
  tibble::as_tibble(ctx)
}

#' Fold-safe screening of top stand-scale predictors by absolute correlation with BA share
#'
#' @keywords internal
screen_top_stand_features <- function(x_df, y_vec, top_k = 45L) {
  cols <- names(x_df)
  if (length(cols) <= top_k) {
    return(cols)
  }
  scores <- vapply(
    cols,
    function(cn) {
      v <- as.numeric(x_df[[cn]])
      ok <- is.finite(v) & is.finite(y_vec)
      if (sum(ok) < 5L) {
        return(0.0)
      }
      if (stats::sd(v[ok]) <= 1e-12 || stats::sd(y_vec[ok]) <= 1e-12) {
        return(0.0)
      }
      abs(stats::cor(v[ok], y_vec[ok]))
    },
    numeric(1)
  )
  scores[!is.finite(scores)] <- 0.0
  ord <- order(scores, decreasing = TRUE)
  cols[ord[seq_len(min(as.integer(top_k), length(cols)))]]
}

#' Fit Stage 2 compositional basal area share models ("Total Pie x Percentage Slice")
#'
#' Replaces independent per-species conditional BA regressors with conditional
#' basal area share models `s_g = BA_g / BA_total in [0, 1]` trained on positive
#' `BA_g > 0` rows conditioned on strictly out-of-fold community presence
#' probabilities, direct total BA, structural predictions, and fold-screened
#' stand-scale predictors. Expected per-species basal area is normalized across
#' active groups via `u_g = P_g * s_hat_g`, `s_norm_g = u_g / sum_k(u_k)`, and
#' `BA_expected_g = BA_total_hurdle * s_norm_g`, guaranteeing exact additivity
#' `sum_g(BA_expected_g) == BA_total_hurdle` while improving conditional BA
#' accuracy on sparse/fuzzed FIA plots. Sparse species groups with fewer than
#' `min_pos_ba` positive BA plots use an empirical visit-weighted mean share.
#'
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param group_models List of Stage 1 fitted group models from
#'   [fit_tree_hurdle_group()].
#' @param total_ba_model Fitted direct total BA model from [fit_total_tree_ba()].
#' @param cover_tree_model Optional fitted structural model for `cover_tree_pct`.
#' @param canopy_height_model Optional fitted structural model for `tree_height_m`.
#' @param stand_predictor_cols Optional character vector of candidate stand-scale
#'   predictors. Defaults to [stand_scale_predictor_names()] applied to
#'   `group_models[[1]]$predictor_cols`.
#' @param top_k_stand Integer maximum number of fold-screened stand-scale
#'   predictors added alongside the OOF context features. Defaults to `45L`.
#' @param min_pos_ba Integer minimum positive BA rows required to fit GBDT/RF
#'   share regressors; groups below this threshold use a visit-weighted
#'   empirical mean share. Defaults to `25L`.
#' @param engines Character vector of base learners (`"ranger"`, `"lightgbm"`,
#'   `"xgboost"`).
#' @param ensemble_method Character `"convex_stack"` or `"equal_blend"`.
#' @param exact_weight Numeric weight multiplier for exact-coordinate plots
#'   (e.g., NEON). Defaults to `3.0`.
#' @param normalize_visits Logical; if `TRUE`, normalizes weights by visit count
#'   per `plot_id`. Defaults to `TRUE`.
#' @param num_trees Integer trees / boosting rounds. Defaults to `300L`.
#' @param seed Integer random seed. Defaults to `2026L`.
#' @param num_threads Integer CPU threads. Defaults to `4L`.
#'
#' @return Updated `group_models` list with compositional Stage 2 fits,
#'   calibrated 90% BA intervals, CV metrics, engine comparisons, and temporal
#'   holdout evaluations populated for every group.
fit_compositional_ba_shares <- function(
  splits_obj,
  group_models,
  total_ba_model,
  cover_tree_model = NULL,
  canopy_height_model = NULL,
  stand_predictor_cols = NULL,
  top_k_stand = 45L,
  min_pos_ba = 25L,
  engines = c("ranger", "lightgbm", "xgboost"),
  ensemble_method = c("convex_stack", "equal_blend"),
  exact_weight = 3.0,
  normalize_visits = TRUE,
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
  k <- length(group_models)
  if (k == 0L) {
    stop("group_models must contain at least one group.", call. = FALSE)
  }

  group_ids <- vapply(group_models, `[[`, character(1), "group_id")
  keys <- c("fold", "plot_id", "source", "source_plot_id", "obs_year")

  # Assemble master OOF assessment table preserving shared spatial folds
  oof_df <- purrr::imap(splits_obj$resamples$splits, function(sp, i) {
    te <- sf::st_drop_geometry(rsample::assessment(sp))
    dplyr::bind_cols(
      tibble::tibble(fold = splits_obj$resamples$id[[i]]),
      te
    )
  }) |>
    dplyr::bind_rows()

  cand_stand <- if (is.null(stand_predictor_cols)) {
    stand_scale_predictor_names(group_models[[1]]$predictor_cols)
  } else {
    as.character(stand_predictor_cols)
  }
  avail_stand <- intersect(cand_stand, names(oof_df))

  # Join strictly OOF Stage 1 presence probabilities for all K groups
  prob_mat <- matrix(NA_real_, nrow = nrow(oof_df), ncol = k)
  colnames(prob_mat) <- group_ids
  for (g in seq_len(k)) {
    gm <- group_models[[g]]
    sub_p <- gm$cv_predictions |>
      dplyr::select(dplyr::all_of(c(keys, ".pred_prob"))) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    joined <- dplyr::left_join(
      oof_df[, keys, drop = FALSE],
      sub_p,
      by = keys
    )
    prob_mat[, g] <- as.numeric(joined$.pred_prob)
  }

  # Join strictly OOF total BA (hurdle & conditional) and optional structure predictions
  tot_cv <- total_ba_model$cv_predictions
  if (!".pred_total_ba_cond" %in% names(tot_cv)) {
    p_pos <- if (".pred_prob" %in% names(tot_cv)) {
      pmax(as.numeric(tot_cv$.pred_prob), 1e-6)
    } else {
      rep(1.0, nrow(tot_cv))
    }
    tot_cv$.pred_total_ba_cond <- as.numeric(tot_cv$.pred_total_ba) / p_pos
  }
  tot_sub <- tot_cv |>
    dplyr::select(
      dplyr::all_of(c(keys, ".pred_total_ba", ".pred_total_ba_cond"))
    ) |>
    dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
  tot_j <- dplyr::left_join(oof_df[, keys, drop = FALSE], tot_sub, by = keys)

  cov_vec <- if (!is.null(cover_tree_model)) {
    cov_sub <- cover_tree_model$cv_predictions |>
      dplyr::select(dplyr::all_of(c(keys, ".pred"))) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    as.numeric(
      dplyr::left_join(oof_df[, keys, drop = FALSE], cov_sub, by = keys)$.pred
    )
  } else {
    NULL
  }

  hgt_vec <- if (!is.null(canopy_height_model)) {
    hgt_sub <- canopy_height_model$cv_predictions |>
      dplyr::select(dplyr::all_of(c(keys, ".pred"))) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
    as.numeric(
      dplyr::left_join(oof_df[, keys, drop = FALSE], hgt_sub, by = keys)$.pred
    )
  } else {
    NULL
  }

  ctx_df <- build_share_context_df(
    prob_matrix = prob_mat,
    group_ids = group_ids,
    total_ba_vec = tot_j$.pred_total_ba,
    total_ba_cond_vec = tot_j$.pred_total_ba_cond,
    cover_tree_vec = cov_vec,
    canopy_height_vec = hgt_vec
  )
  oof_ctx_cols <- names(ctx_df)
  oof_work <- dplyr::bind_cols(oof_df, ctx_df)
  folds_vec <- unique(oof_work$fold)
  n_oof <- nrow(oof_work)
  sh_cols <- paste0("sh_", engines)

  get_val_groups <- function(df) {
    if ("plot_id" %in% names(df)) as.character(df$plot_id) else NULL
  }

  # --- Pass 1: Fit per-group OOF conditional share ensembles across shared folds ---
  per_g_state <- vector("list", k)
  share_mat <- matrix(
    0.0,
    nrow = n_oof,
    ncol = k,
    dimnames = list(NULL, group_ids)
  )

  for (g in seq_len(k)) {
    gid <- group_ids[[g]]
    ba_col <- paste0("ba_", gid)
    ba_g <- as.numeric(oof_work[[ba_col]])
    tot_ba_obs <- as.numeric(oof_work$total_tree_ba_m2_ha)
    pos_all <- !is.na(ba_g) & ba_g > 0 & !is.na(tot_ba_obs) & tot_ba_obs > 0
    s_obs <- rep(NA_real_, n_oof)
    s_obs[pos_all] <- pmin(pmax(ba_g[pos_all] / tot_ba_obs[pos_all], 0), 1)
    use_const <- sum(pos_all) < as.integer(min_pos_ba)

    eng_mat <- matrix(
      NA_real_,
      nrow = n_oof,
      ncol = length(engines),
      dimnames = list(NULL, sh_cols)
    )
    rf_q05 <- rep(NA_real_, n_oof)
    rf_q95 <- rep(NA_real_, n_oof)

    for (fi in seq_along(folds_vec)) {
      f <- folds_vec[[fi]]
      in_f <- oof_work$fold == f
      tr_idx <- which(!in_f & pos_all)
      te_idx <- which(in_f)

      if (use_const || length(tr_idx) < as.integer(min_pos_ba)) {
        w_tr <- compute_plot_visit_weights(
          oof_work[tr_idx, , drop = FALSE],
          exact_weight = exact_weight,
          normalize_visits = normalize_visits
        )
        mu_f <- if (length(tr_idx) == 0L) {
          0.5
        } else if (!is.null(w_tr)) {
          stats::weighted.mean(s_obs[tr_idx], w_tr)
        } else {
          mean(s_obs[tr_idx])
        }
        mu_f <- pmin(pmax(mu_f, 0), 1)
        for (cn in sh_cols) {
          eng_mat[te_idx, cn] <- mu_f
        }
      } else {
        tr_g <- oof_work[tr_idx, , drop = FALSE]
        te_g <- oof_work[te_idx, , drop = FALSE]
        top_st <- screen_top_stand_features(
          tr_g[, avail_stand, drop = FALSE],
          s_obs[tr_idx],
          top_k = top_k_stand
        )
        feat_f <- c(oof_ctx_cols, top_st)
        rec_f <- recipes::recipe(~., data = tr_g[, feat_f, drop = FALSE]) |>
          recipes::step_impute_median(recipes::all_numeric_predictors()) |>
          recipes::step_zv(recipes::all_predictors()) |>
          recipes::prep(training = tr_g[, feat_f, drop = FALSE])
        xtr_imp <- recipes::bake(rec_f, new_data = NULL)
        xte_imp <- fast_bake_recipe(
          rec_f,
          te_g[, feat_f, drop = FALSE],
          impute = TRUE
        )
        xtr_raw <- fast_bake_recipe(
          rec_f,
          tr_g[, feat_f, drop = FALSE],
          impute = FALSE
        )
        xte_raw <- fast_bake_recipe(
          rec_f,
          te_g[, feat_f, drop = FALSE],
          impute = FALSE
        )
        w_tr <- compute_plot_visit_weights(
          tr_g,
          exact_weight = exact_weight,
          normalize_visits = normalize_visits
        )
        vg_tr <- get_val_groups(tr_g)

        for (eng in engines) {
          xtr_e <- if (identical(eng, "ranger")) xtr_imp else xtr_raw
          xte_e <- if (identical(eng, "ranger")) xte_imp else xte_raw
          fit_e <- fit_base_engine(
            x_df = xtr_e,
            y = s_obs[tr_idx],
            task = "regression",
            engine = eng,
            num_trees = num_trees,
            seed = seed + g * 100L + fi * 10L + 1L,
            num_threads = num_threads,
            case_weights = w_tr,
            val_groups = vg_tr
          )
          pr_e <- pmin(pmax(predict_base_engine(fit_e, xte_e), 0), 1)
          eng_mat[te_idx, paste0("sh_", eng)] <- pr_e
          if (identical(eng, "ranger")) {
            qm <- predict_base_engine(fit_e, xte_e, quantiles = c(0.05, 0.95))
            rf_q05[te_idx] <- pmin(pmax(as.numeric(qm[, 1]), 0), 1)
            rf_q95[te_idx] <- pmin(pmax(as.numeric(qm[, 2]), 0), 1)
          }
        }
      }
    }

    sh_equal <- rowMeans(eng_mat)
    sh_stack <- rep(NA_real_, n_oof)
    for (f in folds_vec) {
      in_f <- oof_work$fold == f
      ok_out <- !in_f & pos_all
      if (use_const || sum(ok_out) < 5L) {
        sh_stack[in_f] <- sh_equal[in_f]
      } else {
        w_f <- fit_convex_ensemble_weights(
          as.data.frame(eng_mat[ok_out, , drop = FALSE]),
          s_obs[ok_out],
          task = "regression"
        )
        sh_stack[in_f] <- pmin(
          pmax(as.numeric(eng_mat[in_f, , drop = FALSE] %*% w_f), 0),
          1
        )
      }
    }
    sh_ens <- if (identical(ensemble_method, "convex_stack")) {
      sh_stack
    } else {
      sh_equal
    }
    share_mat[, g] <- sh_ens

    s2_weights <- if (
      use_const || !identical(ensemble_method, "convex_stack")
    ) {
      stats::setNames(rep(1 / length(engines), length(engines)), engines)
    } else {
      w_all <- fit_convex_ensemble_weights(
        as.data.frame(eng_mat[pos_all, , drop = FALSE]),
        s_obs[pos_all],
        task = "regression"
      )
      stats::setNames(as.numeric(w_all), engines)
    }

    per_g_state[[g]] <- list(
      group_id = gid,
      ba_col = ba_col,
      pos_all = pos_all,
      s_obs = s_obs,
      use_const = use_const,
      eng_mat = eng_mat,
      sh_equal = sh_equal,
      sh_stack = sh_stack,
      sh_ens = sh_ens,
      rf_q05 = rf_q05,
      rf_q95 = rf_q95,
      stage2_weights = s2_weights
    )
  }

  # --- Pass 2: Cross-group normalization for exact additivity ---
  u_mat <- prob_mat * share_mat
  u_sum <- rowSums(u_mat)
  p_sum_all <- rowSums(prob_mat)
  share_norm_mat <- matrix(
    0.0,
    nrow = n_oof,
    ncol = k,
    dimnames = list(NULL, group_ids)
  )
  pos_u <- u_sum > 1e-6
  if (any(pos_u)) {
    share_norm_mat[pos_u, ] <- u_mat[pos_u, , drop = FALSE] / u_sum[pos_u]
  }
  fb_p <- !pos_u & p_sum_all > 1e-6
  if (any(fb_p)) {
    share_norm_mat[fb_p, ] <- prob_mat[fb_p, , drop = FALSE] / p_sum_all[fb_p]
  }

  # --- Pass 3: Calibrate 90% BA intervals, evaluate CV, fit full-train Stage 2 ---
  updated_models <- vector("list", k)
  for (g in seq_len(k)) {
    gm <- group_models[[g]]
    st <- per_g_state[[g]]
    gid <- st$group_id
    ba_col <- st$ba_col
    ba_g <- as.numeric(oof_work[[ba_col]])

    ba_cond_oof <- oof_work$oof_total_ba_cond * st$sh_ens
    ba_exp_oof <- oof_work$oof_total_ba * share_norm_mat[, g]

    # Nested OOF 90% conditional BA interval calibration
    ba_cond_lo <- rep(NA_real_, n_oof)
    ba_cond_hi <- rep(NA_real_, n_oof)
    for (f in folds_vec) {
      in_f <- oof_work$fold == f
      ok_out <- !in_f & st$pos_all
      resid_abs <- abs(ba_g[ok_out] - ba_cond_oof[ok_out])
      has_rf_q <- !st$use_const &&
        sum(ok_out) >= 5L &&
        all(!is.na(st$rf_q05[ok_out]) & !is.na(st$rf_q95[ok_out]))
      if (has_rf_q) {
        hw_out <- pmax(
          oof_work$oof_total_ba_cond[ok_out] *
            (st$rf_q95[ok_out] - st$rf_q05[ok_out]) /
            2,
          0.25
        )
        sc_90 <- as.numeric(stats::quantile(
          resid_abs / hw_out,
          probs = 0.90,
          na.rm = TRUE
        ))
        hw_f <- pmax(
          oof_work$oof_total_ba_cond[in_f] *
            (st$rf_q95[in_f] - st$rf_q05[in_f]) /
            2,
          0.25
        ) *
          sc_90
      } else {
        q_c <- if (length(resid_abs) > 0L) {
          as.numeric(stats::quantile(resid_abs, probs = 0.90, na.rm = TRUE))
        } else {
          0.0
        }
        hw_f <- rep(q_c, sum(in_f))
      }
      ba_cond_lo[in_f] <- pmax(ba_cond_oof[in_f] - hw_f, 0)
      ba_cond_hi[in_f] <- ba_cond_oof[in_f] + hw_f
    }

    p_g <- prob_mat[, g]
    ba_lo_oof <- ifelse(p_g < 0.05, 0, pmin(ba_exp_oof, p_g * ba_cond_lo))
    ba_hi_oof <- pmax(ba_exp_oof, p_g * ba_cond_hi)
    ba_w_oof <- ba_hi_oof - ba_lo_oof

    # Full-OOF interval calibration object for test/tile prediction
    resid_all <- abs(ba_g[st$pos_all] - ba_cond_oof[st$pos_all])
    has_rf_all <- !st$use_const &&
      sum(st$pos_all) >= 5L &&
      all(!is.na(st$rf_q05[st$pos_all]) & !is.na(st$rf_q95[st$pos_all]))
    ba_interval_cal <- if (has_rf_all) {
      hw_all <- pmax(
        oof_work$oof_total_ba_cond[st$pos_all] *
          (st$rf_q95[st$pos_all] - st$rf_q05[st$pos_all]) /
          2,
        0.25
      )
      list(
        mode = "rf_scaled_ba",
        value = as.numeric(stats::quantile(
          resid_all / hw_all,
          probs = 0.90,
          na.rm = TRUE
        ))
      )
    } else {
      list(
        mode = "const_ba",
        value = if (length(resid_all) > 0L) {
          as.numeric(stats::quantile(resid_all, probs = 0.90, na.rm = TRUE))
        } else {
          0.0
        }
      )
    }

    # Build updated cv_predictions aligned to gm$cv_predictions row order
    s2_join_tbl <- dplyr::bind_cols(
      oof_work[, keys, drop = FALSE],
      tibble::tibble(
        .pred_share = st$sh_ens,
        .pred_share_norm = share_norm_mat[, g],
        .pred_ba_cond = ba_cond_oof,
        .pred_ba_cond_lower = ba_cond_lo,
        .pred_ba_cond_upper = ba_cond_hi,
        .pred_ba_expected = ba_exp_oof,
        .pred_ba_lower = ba_lo_oof,
        .pred_ba_upper = ba_hi_oof,
        .pred_ba_width = ba_w_oof
      )
    ) |>
      dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)

    old_s2_cols <- intersect(
      c(
        ".pred_share",
        ".pred_share_norm",
        ".pred_ba_cond",
        ".pred_ba_cond_lower",
        ".pred_ba_cond_upper",
        ".pred_ba_expected",
        ".pred_ba_lower",
        ".pred_ba_upper",
        ".pred_ba_width"
      ),
      names(gm$cv_predictions)
    )
    cv_upd <- gm$cv_predictions |>
      dplyr::select(-dplyr::all_of(old_s2_cols)) |>
      dplyr::left_join(s2_join_tbl, by = keys)

    # Stage 2 engine comparison (evaluated in conditional BA m^2/ha on positive BA_g > 0)
    pos_df_eval <- oof_work[st$pos_all, , drop = FALSE]
    s2_methods <- c(
      stats::setNames(sh_cols, engines),
      equal_blend = "sh_equal",
      convex_stack = "sh_stack"
    )
    sh_eval_mat <- cbind(
      st$eng_mat,
      sh_equal = st$sh_equal,
      sh_stack = st$sh_stack
    )
    stage2_comparison <- purrr::imap(s2_methods, function(col_nm, m_nm) {
      tmp <- pos_df_eval
      tmp$.tmp_ba <- tmp$oof_total_ba_cond * sh_eval_mat[st$pos_all, col_nm]
      evaluate_predictions(tmp, truth_col = ba_col, pred_col = ".tmp_ba") |>
        dplyr::mutate(
          group_id = gid,
          stage = "cond_ba",
          model = m_nm,
          .before = 1L
        )
    }) |>
      dplyr::bind_rows()

    s2_pos_cv <- cv_upd[
      !is.na(cv_upd[[ba_col]]) & cv_upd[[ba_col]] > 0,
      ,
      drop = FALSE
    ]
    cond_ba_cv_metrics <- evaluate_predictions(
      s2_pos_cv,
      truth_col = ba_col,
      pred_col = ".pred_ba_cond",
      lower_col = ".pred_ba_cond_lower",
      upper_col = ".pred_ba_cond_upper"
    )
    cond_ba_cv_metrics_sr <- if (
      "in_pilot_aoi" %in%
        names(s2_pos_cv) &&
        any(sr_s2 <- !is.na(s2_pos_cv$in_pilot_aoi) & s2_pos_cv$in_pilot_aoi)
    ) {
      evaluate_predictions(
        s2_pos_cv[sr_s2, , drop = FALSE],
        truth_col = ba_col,
        pred_col = ".pred_ba_cond",
        lower_col = ".pred_ba_cond_lower",
        upper_col = ".pred_ba_cond_upper"
      )
    } else {
      NULL
    }
    hurdle_ba_df <- cv_upd[!is.na(cv_upd[[ba_col]]), , drop = FALSE]
    hurdle_ba_cv_metrics <- evaluate_predictions(
      hurdle_ba_df,
      truth_col = ba_col,
      pred_col = ".pred_ba_expected",
      lower_col = ".pred_ba_lower",
      upper_col = ".pred_ba_upper"
    )

    # Fit final full-train Stage 2 share models on strictly OOF context + top stand predictors
    tr_full_g <- oof_work[st$pos_all, , drop = FALSE]
    y_full_g <- st$s_obs[st$pos_all]
    w_full_g <- compute_plot_visit_weights(
      tr_full_g,
      exact_weight = exact_weight,
      normalize_visits = normalize_visits
    )

    if (st$use_const) {
      const_sh <- if (nrow(tr_full_g) == 0L) {
        0.5
      } else if (!is.null(w_full_g)) {
        stats::weighted.mean(y_full_g, w_full_g)
      } else {
        mean(y_full_g)
      }
      stage2_stand_cols <- character()
      stage2_share_cols <- oof_ctx_cols
      s2_rec <- NULL
      final_s2_fits <- NULL
      vi_s2 <- NULL
      stage2_constant_share <- pmin(pmax(const_sh, 0), 1)
    } else {
      stage2_stand_cols <- screen_top_stand_features(
        tr_full_g[, avail_stand, drop = FALSE],
        y_full_g,
        top_k = top_k_stand
      )
      stage2_share_cols <- c(oof_ctx_cols, stage2_stand_cols)
      s2_rec <- recipes::recipe(
        ~.,
        data = tr_full_g[, stage2_share_cols, drop = FALSE]
      ) |>
        recipes::step_impute_median(recipes::all_numeric_predictors()) |>
        recipes::step_zv(recipes::all_predictors()) |>
        recipes::prep(training = tr_full_g[, stage2_share_cols, drop = FALSE])
      x_full_imp <- recipes::bake(s2_rec, new_data = NULL)
      x_full_raw <- fast_bake_recipe(
        s2_rec,
        tr_full_g[, stage2_share_cols, drop = FALSE],
        impute = FALSE
      )
      vg_full <- get_val_groups(tr_full_g)

      final_s2_fits <- purrr::map(engines, function(eng) {
        fit_base_engine(
          x_df = if (identical(eng, "ranger")) x_full_imp else x_full_raw,
          y = y_full_g,
          task = "regression",
          engine = eng,
          num_trees = num_trees,
          seed = seed + g * 100L + 1L,
          num_threads = num_threads,
          case_weights = w_full_g,
          val_groups = vg_full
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
      stage2_constant_share <- NULL
    }

    gm$stage2_mode <- "compositional_share"
    gm$stage2_ba_fallback <- st$use_const
    gm$stage2_constant_share <- stage2_constant_share
    gm$stage2_oof_cols <- oof_ctx_cols
    gm$stage2_stand_cols <- stage2_stand_cols
    gm$stage2_share_cols <- stage2_share_cols
    gm$stage2_weights <- st$stage2_weights
    gm$ba_bias_corr <- 0.0
    gm$ba_interval_cal <- ba_interval_cal
    gm$stage2_comparison <- stage2_comparison
    gm$cond_ba_cv_metrics <- cond_ba_cv_metrics
    gm$cond_ba_cv_metrics_sr <- cond_ba_cv_metrics_sr
    gm$hurdle_ba_cv_metrics <- hurdle_ba_cv_metrics
    gm$cv_predictions <- cv_upd
    gm$final_stage2_recipe <- s2_rec
    gm$final_stage2_fits <- final_s2_fits
    gm$variable_importance_ba <- vi_s2

    updated_models[[g]] <- gm
  }

  # --- Pass 4: Evaluate Temporal Holdout (>= temporal_holdout_year) ---
  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)
  if (nrow(test_df) > 0L) {
    t_prob_mat <- matrix(
      NA_real_,
      nrow = nrow(test_df),
      ncol = k,
      dimnames = list(NULL, group_ids)
    )
    for (g in seq_len(k)) {
      t_prob_mat[, g] <- predict_tree_presence_group_df(
        updated_models[[g]],
        test_df,
        num_threads = num_threads
      )
    }
    t_tot <- predict_total_tree_ba_df(
      total_ba_model,
      test_df,
      return_components = TRUE,
      num_threads = num_threads
    )
    t_cov <- if (!is.null(cover_tree_model)) {
      predict_structural_ensemble_df(
        cover_tree_model,
        test_df,
        compute_intervals = FALSE,
        num_threads = num_threads
      )$.pred
    } else {
      NULL
    }
    t_hgt <- if (!is.null(canopy_height_model)) {
      predict_structural_ensemble_df(
        canopy_height_model,
        test_df,
        compute_intervals = FALSE,
        num_threads = num_threads
      )$.pred
    } else {
      NULL
    }

    t_comp <- predict_compositional_ba_shares_df(
      group_models = updated_models,
      new_df = test_df,
      prob_matrix = t_prob_mat,
      total_ba_vec = t_tot$total_ba,
      total_ba_cond_vec = t_tot$total_ba_cond,
      cover_tree_vec = t_cov,
      canopy_height_vec = t_hgt,
      compute_intervals = TRUE,
      num_threads = num_threads
    )

    for (g in seq_len(k)) {
      gm <- updated_models[[g]]
      gid <- gm$group_id
      pres_col <- paste0("pres_", gid)
      ba_col <- paste0("ba_", gid)
      id_cols <- intersect(
        c(
          "plot_id",
          "source",
          "source_plot_id",
          "obs_year",
          "coord_precision",
          "ecoregion_l3",
          "in_pilot_aoi",
          "unseen_plot",
          "dominant_tree_group",
          "total_tree_ba_m2_ha",
          pres_col,
          ba_col
        ),
        names(test_df)
      )
      t_df <- dplyr::bind_cols(
        test_df[, id_cols, drop = FALSE],
        tibble::tibble(
          .pred_prob = as.numeric(t_prob_mat[, g]),
          .pred_share = as.numeric(t_comp$share_mat[, g]),
          .pred_share_norm = as.numeric(t_comp$share_norm_mat[, g]),
          .pred_ba_cond = as.numeric(t_comp$ba_cond_mat[, g]),
          .pred_ba_cond_lower = as.numeric(t_comp$ba_cond_lower_mat[, g]),
          .pred_ba_cond_upper = as.numeric(t_comp$ba_cond_upper_mat[, g]),
          .pred_ba_expected = as.numeric(t_comp$ba_expected_mat[, g]),
          .pred_ba_lower = as.numeric(t_comp$ba_lower_mat[, g]),
          .pred_ba_upper = as.numeric(t_comp$ba_upper_mat[, g]),
          .pred_ba_width = as.numeric(t_comp$width_mat[, g])
        )
      )
      gm$temporal_predictions <- t_df

      t_s1 <- t_df[!is.na(t_df[[pres_col]]), , drop = FALSE]
      if (nrow(t_s1) > 0L) {
        gm$temporal_presence_metrics <- evaluate_presence_predictions(
          t_s1,
          truth_col = pres_col,
          prob_col = ".pred_prob",
          threshold = gm$opt_threshold
        )
      }
      t_s2 <- t_df[!is.na(t_df[[ba_col]]) & t_df[[ba_col]] > 0, , drop = FALSE]
      if (nrow(t_s2) > 0L) {
        gm$temporal_cond_ba_metrics <- evaluate_predictions(
          t_s2,
          truth_col = ba_col,
          pred_col = ".pred_ba_cond",
          lower_col = ".pred_ba_cond_lower",
          upper_col = ".pred_ba_cond_upper"
        )
      }
      t_h <- t_df[!is.na(t_df[[ba_col]]), , drop = FALSE]
      if (nrow(t_h) > 0L) {
        gm$temporal_hurdle_ba_metrics <- evaluate_predictions(
          t_h,
          truth_col = ba_col,
          pred_col = ".pred_ba_expected",
          lower_col = ".pred_ba_lower",
          upper_col = ".pred_ba_upper"
        )
      }
      updated_models[[g]] <- gm
    }
  }

  updated_models
}

#' Predict compositional per-species BA shares and additive expected BAs
#'
#' Applies fitted compositional Stage 2 share models from
#' [fit_compositional_ba_shares()] to new plots or raster blocks, guaranteeing
#' exact pixel/plot additivity `rowSums(ba_expected_mat) == total_ba_vec`
#' wherever any active species has positive predicted probability.
#'
#' @param group_models List of compositional group models from
#'   [fit_compositional_ba_shares()].
#' @param new_df Data frame containing the stand-scale predictors required by
#'   each group's Stage 2 share model.
#' @param prob_matrix `N x K` matrix of Stage 1 presence probabilities.
#' @param total_ba_vec Numeric vector of length `N` of hurdle total tree BA
#'   predictions (`m^2/ha`).
#' @param total_ba_cond_vec Numeric vector of length `N` of conditional total
#'   tree BA predictions (`E[BA_total | BA_total > 0]`, `m^2/ha`).
#' @param cover_tree_vec Optional numeric vector of predicted `cover_tree_pct`.
#' @param canopy_height_vec Optional numeric vector of predicted `tree_height_m`.
#' @param hydrated_list Optional pre-hydrated list of Stage 1/2 engines per group.
#' @param compute_intervals Logical; if `TRUE`, computes calibrated 90% BA
#'   prediction intervals and widths. Defaults to `TRUE`.
#' @param num_threads Optional integer thread count override.
#'
#' @return Named list with `N x K` matrices `share_mat`, `share_norm_mat`,
#'   `ba_cond_mat`, `ba_cond_lower_mat`, `ba_cond_upper_mat`, `ba_expected_mat`,
#'   `ba_lower_mat`, `ba_upper_mat`, and `width_mat`.
predict_compositional_ba_shares_df <- function(
  group_models,
  new_df,
  prob_matrix,
  total_ba_vec,
  total_ba_cond_vec,
  cover_tree_vec = NULL,
  canopy_height_vec = NULL,
  hydrated_list = NULL,
  compute_intervals = TRUE,
  num_threads = NULL
) {
  k <- length(group_models)
  n <- nrow(new_df)
  group_ids <- vapply(group_models, `[[`, character(1), "group_id")
  pmat <- as.matrix(prob_matrix)
  colnames(pmat) <- group_ids

  ctx_df <- build_share_context_df(
    prob_matrix = pmat,
    group_ids = group_ids,
    total_ba_vec = total_ba_vec,
    total_ba_cond_vec = total_ba_cond_vec,
    cover_tree_vec = cover_tree_vec,
    canopy_height_vec = canopy_height_vec
  )
  # Ensure all expected OOF context columns exist even if optional models were omitted
  req_oof <- group_models[[1]]$stage2_oof_cols
  for (cn in setdiff(req_oof, names(ctx_df))) {
    ctx_df[[cn]] <- NA_real_
  }

  share_mat <- matrix(0.0, nrow = n, ncol = k, dimnames = list(NULL, group_ids))
  hw_mat <- matrix(
    NA_real_,
    nrow = n,
    ncol = k,
    dimnames = list(NULL, group_ids)
  )
  tot_ba <- pmax(as.numeric(total_ba_vec), 0)
  tot_ba_cond <- pmax(as.numeric(total_ba_cond_vec), 0)

  for (g in seq_len(k)) {
    gm <- group_models[[g]]
    if (!is.null(gm$stage2_constant_share) || is.null(gm$final_stage2_fits)) {
      sh_g <- rep(as.numeric(gm$stage2_constant_share %||% 0.5), n)
      share_mat[, g] <- pmin(pmax(sh_g, 0), 1)
      if (isTRUE(compute_intervals)) {
        cal <- gm$ba_interval_cal
        hw_mat[, g] <- rep(as.numeric(cal$value %||% 0.0), n)
      }
      next
    }

    st_cols <- gm$stage2_stand_cols
    in_df <- if (length(st_cols) > 0L) {
      dplyr::bind_cols(
        ctx_df[, gm$stage2_oof_cols, drop = FALSE],
        new_df[, st_cols, drop = FALSE]
      )
    } else {
      ctx_df[, gm$stage2_oof_cols, drop = FALSE]
    }
    native_na <- isTRUE(gm$native_gbdt_na)
    x_imp <- fast_bake_recipe(gm$final_stage2_recipe, in_df, impute = TRUE)
    x_raw <- if (native_na) {
      fast_bake_recipe(gm$final_stage2_recipe, in_df, impute = FALSE)
    } else {
      x_imp
    }
    s2_fits <- if (
      !is.null(hydrated_list) && !is.null(hydrated_list[[g]]$stage2)
    ) {
      hydrated_list[[g]]$stage2
    } else {
      gm$final_stage2_fits
    }
    w2 <- gm$stage2_weights
    sh_g <- numeric(n)
    for (eng in names(w2)) {
      if (w2[[eng]] > 0) {
        x_e <- if (identical(eng, "ranger")) x_imp else x_raw
        sh_g <- sh_g +
          w2[[eng]] *
            predict_base_engine(s2_fits[[eng]], x_e, num_threads = num_threads)
      }
    }
    share_mat[, g] <- pmin(pmax(sh_g, 0), 1)

    if (isTRUE(compute_intervals)) {
      cal <- gm$ba_interval_cal
      if (identical(cal$mode, "rf_scaled_ba") && "ranger" %in% names(s2_fits)) {
        qm <- predict_base_engine(
          s2_fits$ranger,
          x_imp,
          quantiles = c(0.05, 0.95),
          num_threads = num_threads
        )
        q_lo <- pmin(pmax(as.numeric(qm[, 1]), 0), 1)
        q_hi <- pmin(pmax(as.numeric(qm[, 2]), 0), 1)
        hw_mat[, g] <- pmax(tot_ba_cond * (q_hi - q_lo) / 2, 0.25) * cal$value
      } else {
        hw_mat[, g] <- rep(as.numeric(cal$value %||% 0.0), n)
      }
    }
  }

  # Cross-group normalization for exact additivity
  u_mat <- pmat * share_mat
  u_sum <- rowSums(u_mat)
  p_sum <- rowSums(pmat)
  share_norm_mat <- matrix(
    0.0,
    nrow = n,
    ncol = k,
    dimnames = list(NULL, group_ids)
  )
  pos_u <- u_sum > 1e-6
  if (any(pos_u)) {
    share_norm_mat[pos_u, ] <- u_mat[pos_u, , drop = FALSE] / u_sum[pos_u]
  }
  fb_p <- !pos_u & p_sum > 1e-6
  if (any(fb_p)) {
    share_norm_mat[fb_p, ] <- pmat[fb_p, , drop = FALSE] / p_sum[fb_p]
  }

  ba_cond_mat <- share_mat * tot_ba_cond
  ba_expected_mat <- share_norm_mat * tot_ba

  if (isTRUE(compute_intervals)) {
    ba_cond_lo <- pmax(ba_cond_mat - hw_mat, 0)
    ba_cond_hi <- ba_cond_mat + hw_mat
    ba_lo <- ifelse(pmat < 0.05, 0, pmin(ba_expected_mat, pmat * ba_cond_lo))
    ba_hi <- pmax(ba_expected_mat, pmat * ba_cond_hi)
    width_mat <- ba_hi - ba_lo
  } else {
    na_m <- matrix(
      NA_real_,
      nrow = n,
      ncol = k,
      dimnames = list(NULL, group_ids)
    )
    ba_cond_lo <- na_m
    ba_cond_hi <- na_m
    ba_lo <- na_m
    ba_hi <- na_m
    width_mat <- na_m
  }

  list(
    share_mat = share_mat,
    share_norm_mat = share_norm_mat,
    ba_cond_mat = ba_cond_mat,
    ba_cond_lower_mat = ba_cond_lo,
    ba_cond_upper_mat = ba_cond_hi,
    ba_expected_mat = ba_expected_mat,
    ba_lower_mat = ba_lo,
    ba_upper_mat = ba_hi,
    width_mat = width_mat
  )
}
