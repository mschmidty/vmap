#' Build a staged high-fidelity 25 m NASA GEDI L2A footprint dataset with 30 m covariates
#'
#' Invokes `python/export_gedi_shots_gee.py` via `uv run python` to sample
#' nighttime (`solar_elevation < 0`), flat-terrain (`slope < 15 deg`),
#' high-sensitivity (`sensitivity >= 0.98`, `quality_flag == 1`, `degrade_flag == 0`)
#' 25 m GEDI L2A footprints across `aoi_sf` with exact shot-year 30 m Landsat
#' (4-season + 10-yr trajectory), Sentinel-2 (2-season), causal NAIP 1.5 m
#' crown-shadow texture, and 3DEP topography. Locally attaches 800 m PRISM
#' normals/CWD, causal MTBS fire history, Heat Load Index, phenology/S2 deltas,
#' and derived ecological features, screens out recently disturbed shots
#' (`mtbs_years_since_fire <= 4` or `ls_traj_nbr_drop10 > 0.20`), and saves a
#' compact `qs2` `sf` table (`EPSG:5070`).
#'
#' @param aoi_sf An `sf` polygon layer defining the acquisition AOI (e.g.
#'   `+50 km` buffered Southern Rockies).
#' @param mtbs_perims An `sf` polygon layer from [fetch_mtbs_perimeters()].
#' @param out_path Character destination `.qs2` file path.
#' @param years Integer vector of GEDI mission years (`2019:2022`).
#' @param shots_per_tile_year Integer target stratified shots per 45 km tile-year.
#' @param tile_size_m Numeric GEE sub-tile size in meters (`45000`).
#' @param workers Integer parallel GEE sampling threads (`12L`).
#' @param crs Character canonical CRS (`"EPSG:5070"`).
#' @param seed Integer random seed (`2026L`).
#' @param script_path Character path to `python/export_gedi_shots_gee.py`.
#'
#' @return Character `out_path` to the staged `qs2` file.
build_gedi_shots_dataset <- function(
  aoi_sf,
  mtbs_perims,
  out_path,
  years = 2019:2022,
  shots_per_tile_year = 120L,
  tile_size_m = 45000,
  workers = 12L,
  crs = "EPSG:5070",
  seed = 2026L,
  script_path = "python/export_gedi_shots_gee.py"
) {
  if (file.exists(out_path)) {
    return(out_path)
  }

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  aoi_proj <- sf::st_transform(aoi_sf, crs) |> sf::st_make_valid()
  sub_grid <- make_aoi_tile_grid(
    aoi_sf = aoi_proj,
    tile_size_m = tile_size_m,
    crs = crs,
    res = 30,
    origin = c(15, 15)
  )
  tiles_list <- purrr::map(seq_len(nrow(sub_grid)), function(i) {
    list(
      tile_id = sub_grid$tile_id[[i]],
      xmin = sub_grid$xmin[[i]],
      ymin = sub_grid$ymin[[i]],
      xmax = sub_grid$xmax[[i]],
      ymax = sub_grid$ymax[[i]]
    )
  })

  cache_dir <- file.path(dirname(out_path), "_gedi_shots_cache")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  tiles_json <- file.path(cache_dir, "tiles.json")
  raw_csv <- file.path(cache_dir, "gedi_shots_raw.csv.gz")
  jsonlite::write_json(tiles_list, tiles_json, auto_unbox = TRUE)

  args <- c(
    "run",
    "python",
    script_path,
    "--tiles-json",
    tiles_json,
    "--out-csv",
    raw_csv,
    "--cache-dir",
    cache_dir,
    "--years",
    as.character(as.integer(years)),
    "--shots-per-tile-year",
    as.character(as.integer(shots_per_tile_year)),
    "--workers",
    as.character(as.integer(workers)),
    "--seed",
    as.character(as.integer(seed))
  )
  status <- system2("uv", args = args)
  if (!identical(status, 0L) || !file.exists(raw_csv)) {
    stop("GEE GEDI shot export failed with exit code ", status, call. = FALSE)
  }

  raw_df <- utils::read.csv(gzfile(raw_csv), stringsAsFactors = FALSE) |>
    tibble::as_tibble()
  raw_df <- raw_df[
    is.finite(raw_df$gedi_shot_rh98) &
      is.finite(raw_df$x_5070) &
      is.finite(raw_df$y_5070),
    ,
    drop = FALSE
  ]

  shots_sf <- sf::st_as_sf(
    raw_df,
    coords = c("x_5070", "y_5070"),
    crs = crs,
    remove = FALSE
  ) |>
    sf::st_filter(aoi_proj)

  shots_sf$source <- "gedi_l2a"
  shots_sf$source_plot_id <- sprintf("gedi_%07d", seq_len(nrow(shots_sf)))
  shots_sf$obs_year <- as.integer(shots_sf$obs_year)

  # Compute exact Heat Load Index matching R/covariates_3dep.R
  if (
    all(c("lat_deg", "slope_deg", "northness", "eastness") %in% names(shots_sf))
  ) {
    asp_deg <- (atan2(shots_sf$eastness, shots_sf$northness) * 180 / pi) %% 360
    shots_sf$hli <- compute_heat_load_index(
      lat_deg = shots_sf$lat_deg,
      slope_deg = shots_sf$slope_deg,
      aspect_deg = asp_deg
    )
  }

  # Attach local 800 m PRISM normals/CWD and causal MTBS fire history
  keys <- c("source", "source_plot_id", "obs_year")
  p800 <- extract_prism800_at_plots(shots_sf) |>
    dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)
  mtbs_cov <- extract_mtbs_at_plots(shots_sf, mtbs_perims = mtbs_perims) |>
    dplyr::distinct(dplyr::across(dplyr::all_of(keys)), .keep_all = TRUE)

  shots_sf <- shots_sf |>
    dplyr::left_join(p800, by = keys) |>
    dplyr::left_join(mtbs_cov, by = keys)

  # Screen out disturbed shots before applying MTBS 100-yr unburned ceiling
  recent_fire <- !is.na(shots_sf$mtbs_years_since_fire) &
    shots_sf$mtbs_years_since_fire >= 0 &
    shots_sf$mtbs_years_since_fire <= 4
  recent_drop <- if ("ls_traj_nbr_drop10" %in% names(shots_sf)) {
    !is.na(shots_sf$ls_traj_nbr_drop10) & shots_sf$ls_traj_nbr_drop10 > 0.20
  } else {
    rep(FALSE, nrow(shots_sf))
  }
  shots_sf <- shots_sf[!(recent_fire | recent_drop), , drop = FALSE]

  shots_sf <- shots_sf |>
    compute_phenology_deltas() |>
    compute_sentinel_deltas() |>
    compute_ecological_features()

  stage_save(shots_sf, out_path)
  unlink(cache_dir, recursive = TRUE)
  out_path
}

#' Assign GEDI L2A shots to the exact spatial CV folds of `splits_obj`
#'
#' Maps each unique physical `plot_id` in `splits_obj$train` to its held-out
#' spatial CV fold and assigns every GEDI shot to the fold of its spatially
#' nearest training plot (`EPSG:5070`), ensuring zero spatial leakage across
#' 50 km spatial blocks when producing out-of-fold `pred_lidar_rh98_30m`.
#'
#' @param shots_sf An `sf` point object (`EPSG:5070`) of GEDI L2A shots.
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#'
#' @return Integer vector of fold indices (`1..V`) of length `nrow(shots_sf)`.
assign_shots_to_plot_folds <- function(shots_sf, splits_obj) {
  n_folds <- length(splits_obj$resamples$splits)
  train_sf <- splits_obj$train
  plot_fold <- integer(nrow(train_sf))
  for (fi in seq_len(n_folds)) {
    assess_idx <- rsample::complement(splits_obj$resamples$splits[[fi]])
    plot_fold[assess_idx] <- fi
  }

  keep_uniq <- !duplicated(as.character(train_sf$plot_id))
  uniq_sf <- train_sf[keep_uniq, , drop = FALSE]
  uniq_fold <- plot_fold[keep_uniq]

  shots_proj <- sf::st_transform(shots_sf, sf::st_crs(uniq_sf))
  nn_idx <- sf::st_nearest_feature(shots_proj, uniq_sf)
  as.integer(uniq_fold[nn_idx])
}

#' Fit a leak-free sharp 30 m LiDAR canopy height pre-model (`pred_lidar_rh98_30m`)
#'
#' Trains a spatial-block-CV ensemble (`lightgbm` + `xgboost` by default, with
#' native `NA` routing) predicting 25 m GEDI L2A `rh98` (`m`) strictly from
#' sharp 30 m + 10-yr trajectory predictors shared between `shots_sf` and
#' `splits_obj$train`. Fold memberships are spatially aligned to
#' `splits_obj$resamples` via [assign_shots_to_plot_folds()] so every plot in
#' `splits_obj$train` receives strictly out-of-fold `pred_lidar_rh98_30m`
#' predictions from a model that never saw any GEDI shot in that plot's spatial
#' fold.
#'
#' @param shots_sf Staged `sf` table of high-fidelity 25 m GEDI L2A shots from
#'   [build_gedi_shots_dataset()].
#' @param splits_obj Shared spatial/temporal splits from
#'   [make_spatial_temporal_splits()].
#' @param predictor_cols Character vector of sharp 30 m + trajectory candidate
#'   predictors (defaults to intersection of `shots_sf` and `splits_obj$train`
#'   excluding metadata/target/500 m GEDI/focal columns).
#' @param engines Character vector of base learners (`c("lightgbm", "xgboost")`).
#' @param num_trees Integer boosting rounds / trees (`500L`).
#' @param seed Integer random seed (`2026L`).
#' @param num_threads Integer CPU threads (`8L`).
#'
#' @return Portable fitted model list containing `predictor_cols`, `engines`,
#'   `weights`, `gedi_cv_metrics`, `plot_alignment_metrics`, `train_oof_preds`,
#'   `temporal_preds`, `final_recipe`, and `final_fits`.
fit_lidar_height_premodel <- function(
  shots_sf,
  splits_obj,
  predictor_cols = NULL,
  engines = c("lightgbm", "xgboost"),
  num_trees = 500L,
  seed = 2026L,
  num_threads = 8L
) {
  engines <- unique(match.arg(
    engines,
    choices = c("ranger", "lightgbm", "xgboost"),
    several.ok = TRUE
  ))

  shots_df <- sf::st_drop_geometry(shots_sf)
  train_df <- sf::st_drop_geometry(splits_obj$train)
  test_df <- sf::st_drop_geometry(splits_obj$temporal_test)

  exclude_cols <- c(
    "plot_id",
    "source",
    "source_plot_id",
    "obs_year",
    "tile_id",
    "h_bin",
    "x_5070",
    "y_5070",
    "gedi_shot_rh98",
    "gedi_shot_rh75",
    "gedi_shot_rh50",
    "gedi_shot_sens",
    "pred_lidar_rh98_30m"
  )
  cand_preds <- if (is.null(predictor_cols)) {
    setdiff(intersect(names(shots_df), names(train_df)), exclude_cols)
  } else {
    intersect(
      as.character(predictor_cols),
      intersect(names(shots_df), names(train_df))
    )
  }
  # Keep strictly numeric sharp predictors (never 500 m GEDI or focal layers)
  cand_preds <- cand_preds[
    !grepl("^gedi_|_f250$|_f500$|_sd500$|^tpi_500m$", cand_preds) &
      vapply(cand_preds, function(cn) is.numeric(shots_df[[cn]]), logical(1))
  ]
  if (length(cand_preds) == 0L) {
    stop(
      "No shared sharp numeric predictors between shots_sf and splits_obj$train.",
      call. = FALSE
    )
  }

  y_all <- pmin(pmax(as.numeric(shots_df$gedi_shot_rh98), 0), 60)
  n_shots <- nrow(shots_df)
  n_folds <- length(splits_obj$resamples$splits)
  shot_fold <- assign_shots_to_plot_folds(shots_sf, splits_obj)
  vg_all <- if (
    "tile_id" %in% names(shots_df) && length(unique(shots_df$tile_id)) >= 20L
  ) {
    as.character(shots_df$tile_id)
  } else {
    as.character(shot_fold)
  }

  p_cols <- paste0("pred_", engines)
  shot_oof_mat <- matrix(
    NA_real_,
    nrow = n_shots,
    ncol = length(engines),
    dimnames = list(NULL, p_cols)
  )
  train_oof_mat <- matrix(
    NA_real_,
    nrow = nrow(train_df),
    ncol = length(engines),
    dimnames = list(NULL, p_cols)
  )

  for (fi in seq_len(n_folds)) {
    tr_s <- which(shot_fold != fi)
    te_s <- which(shot_fold == fi)
    assess_idx <- rsample::complement(splits_obj$resamples$splits[[fi]])

    rec_f <- recipes::recipe(
      ~.,
      data = shots_df[tr_s[[1L]], cand_preds, drop = FALSE]
    ) |>
      recipes::step_impute_median(recipes::all_numeric_predictors()) |>
      recipes::step_zv(recipes::all_predictors()) |>
      recipes::prep(
        training = shots_df[tr_s, cand_preds, drop = FALSE],
        retain = FALSE
      )

    xtr_imp <- fast_bake_recipe(
      rec_f,
      shots_df[tr_s, cand_preds, drop = FALSE],
      impute = TRUE
    )
    xtr_raw <- fast_bake_recipe(
      rec_f,
      shots_df[tr_s, cand_preds, drop = FALSE],
      impute = FALSE
    )
    xte_s_imp <- if (length(te_s) > 0L) {
      fast_bake_recipe(
        rec_f,
        shots_df[te_s, cand_preds, drop = FALSE],
        impute = TRUE
      )
    } else {
      NULL
    }
    xte_s_raw <- if (length(te_s) > 0L) {
      fast_bake_recipe(
        rec_f,
        shots_df[te_s, cand_preds, drop = FALSE],
        impute = FALSE
      )
    } else {
      NULL
    }
    xte_p_imp <- fast_bake_recipe(
      rec_f,
      train_df[assess_idx, cand_preds, drop = FALSE],
      impute = TRUE
    )
    xte_p_raw <- fast_bake_recipe(
      rec_f,
      train_df[assess_idx, cand_preds, drop = FALSE],
      impute = FALSE
    )

    vg_tr <- vg_all[tr_s]
    for (eng in engines) {
      xtr_e <- if (identical(eng, "ranger")) xtr_imp else xtr_raw
      fit_e <- fit_base_engine(
        x_df = xtr_e,
        y = y_all[tr_s],
        task = "regression",
        engine = eng,
        num_trees = num_trees,
        seed = seed + fi * 10L,
        num_threads = num_threads,
        val_groups = vg_tr
      )
      col_e <- paste0("pred_", eng)
      if (length(te_s) > 0L) {
        xte_se <- if (identical(eng, "ranger")) xte_s_imp else xte_s_raw
        shot_oof_mat[te_s, col_e] <- pmin(
          pmax(predict_base_engine(fit_e, xte_se), 0),
          60
        )
      }
      xte_pe <- if (identical(eng, "ranger")) xte_p_imp else xte_p_raw
      train_oof_mat[assess_idx, col_e] <- pmin(
        pmax(predict_base_engine(fit_e, xte_pe), 0),
        60
      )
    }
  }

  # Nested-OOF convex stacking weights for shot OOF & plot OOF predictions
  shot_pred_oof <- rep(NA_real_, n_shots)
  train_pred_oof <- rep(NA_real_, nrow(train_df))
  for (fi in seq_len(n_folds)) {
    ok_out <- shot_fold != fi & !is.na(shot_oof_mat[, 1])
    w_f <- if (length(engines) > 1L && sum(ok_out) >= 20L) {
      fit_convex_ensemble_weights(
        as.data.frame(shot_oof_mat[ok_out, , drop = FALSE]),
        y_all[ok_out],
        task = "regression"
      )
    } else {
      rep(1 / length(engines), length(engines))
    }
    te_s <- which(shot_fold == fi)
    if (length(te_s) > 0L) {
      shot_pred_oof[te_s] <- pmin(
        pmax(as.numeric(shot_oof_mat[te_s, , drop = FALSE] %*% w_f), 0),
        60
      )
    }
    assess_idx <- rsample::complement(splits_obj$resamples$splits[[fi]])
    train_pred_oof[assess_idx] <- pmin(
      pmax(as.numeric(train_oof_mat[assess_idx, , drop = FALSE] %*% w_f), 0),
      60
    )
  }

  ok_all <- !is.na(shot_pred_oof)
  weights <- if (length(engines) > 1L && sum(ok_all) >= 20L) {
    w_all <- fit_convex_ensemble_weights(
      as.data.frame(shot_oof_mat[ok_all, , drop = FALSE]),
      y_all[ok_all],
      task = "regression"
    )
    stats::setNames(as.numeric(w_all), engines)
  } else {
    stats::setNames(rep(1 / length(engines), length(engines)), engines)
  }

  gedi_cv_metrics <- evaluate_predictions(
    tibble::tibble(truth = y_all[ok_all], pred = shot_pred_oof[ok_all]),
    truth_col = "truth",
    pred_col = "pred"
  )

  # Evaluate raw alignment of OOF pred_lidar_rh98_30m against field tree_height_m
  plot_alignment_metrics <- if ("tree_height_m" %in% names(train_df)) {
    al_df <- tibble::tibble(
      source = as.character(train_df$source),
      tree_height_m = as.numeric(train_df$tree_height_m),
      pred_lidar_rh98_30m = train_pred_oof
    )
    al_df <- al_df[
      !is.na(al_df$tree_height_m) & !is.na(al_df$pred_lidar_rh98_30m),
      ,
      drop = FALSE
    ]
    if (nrow(al_df) > 0L) {
      evaluate_predictions(
        al_df,
        truth_col = "tree_height_m",
        pred_col = "pred_lidar_rh98_30m",
        group_cols = "source"
      )
    } else {
      NULL
    }
  } else {
    NULL
  }

  # Fit final full-shot ensemble for temporal holdout & 30 m tile inference
  rec_full <- recipes::recipe(
    ~.,
    data = shots_df[1L, cand_preds, drop = FALSE]
  ) |>
    recipes::step_impute_median(recipes::all_numeric_predictors()) |>
    recipes::step_zv(recipes::all_predictors()) |>
    recipes::prep(
      training = shots_df[, cand_preds, drop = FALSE],
      retain = FALSE
    )
  x_full_imp <- fast_bake_recipe(
    rec_full,
    shots_df[, cand_preds, drop = FALSE],
    impute = TRUE
  )
  x_full_raw <- fast_bake_recipe(
    rec_full,
    shots_df[, cand_preds, drop = FALSE],
    impute = FALSE
  )

  final_fits <- purrr::map(engines, function(eng) {
    fit_base_engine(
      x_df = if (identical(eng, "ranger")) x_full_imp else x_full_raw,
      y = y_all,
      task = "regression",
      engine = eng,
      num_trees = num_trees,
      seed = seed + 99L,
      num_threads = num_threads,
      val_groups = vg_all
    )
  })
  names(final_fits) <- engines

  out <- list(
    target = "gedi_shot_rh98",
    predictor_cols = cand_preds,
    engines = engines,
    native_gbdt_na = TRUE,
    n_shots_train = n_shots,
    weights = weights,
    gedi_cv_metrics = gedi_cv_metrics,
    plot_alignment_metrics = plot_alignment_metrics,
    train_oof_preds = train_pred_oof,
    temporal_preds = numeric(),
    final_recipe = rec_full,
    final_fits = final_fits
  )

  if (nrow(test_df) > 0L) {
    out$temporal_preds <- predict_lidar_height_df(
      out,
      test_df,
      num_threads = num_threads
    )
  }

  out
}

#' Predict sharp 30 m LiDAR canopy height (`pred_lidar_rh98_30m`, m) for new data
#'
#' @param lidar_model Fitted model list returned by [fit_lidar_height_premodel()].
#' @param new_df Data frame containing `lidar_model$predictor_cols`.
#' @param hydrated Optional pre-hydrated list of engine fits.
#' @param num_threads Optional integer thread count override.
#'
#' @return Numeric vector of predicted 30 m canopy heights (`[0, 60]`, `m`).
predict_lidar_height_df <- function(
  lidar_model,
  new_df,
  hydrated = NULL,
  num_threads = NULL
) {
  preds_in <- new_df[, lidar_model$predictor_cols, drop = FALSE]
  native_na <- isTRUE(lidar_model$native_gbdt_na)
  x_imp <- fast_bake_recipe(lidar_model$final_recipe, preds_in, impute = TRUE)
  x_raw <- if (native_na) {
    fast_bake_recipe(lidar_model$final_recipe, preds_in, impute = FALSE)
  } else {
    x_imp
  }
  fits <- if (!is.null(hydrated)) hydrated else lidar_model$final_fits
  w <- lidar_model$weights

  pr <- numeric(nrow(x_imp))
  for (eng in names(w)) {
    if (w[[eng]] > 0) {
      x_e <- if (identical(eng, "ranger")) x_imp else x_raw
      pr <- pr +
        w[[eng]] *
          predict_base_engine(fits[[eng]], x_e, num_threads = num_threads)
    }
  }
  pmin(pmax(as.numeric(pr), 0), 60)
}

#' Attach strictly out-of-fold `pred_lidar_rh98_30m` onto a `splits_obj`
#'
#' Adds `pred_lidar_rh98_30m` to `splits_obj$train`, `splits_obj$temporal_test`,
#' and every resample split's internal `data` frame so downstream structural and
#' total-BA ensembles consume the sharp 30 m LiDAR height feature without
#' spatial leakage.
#'
#' @param splits_obj Shared splits list from [make_spatial_temporal_splits()].
#' @param lidar_model Fitted pre-model from [fit_lidar_height_premodel()].
#'
#' @return Updated `splits_obj` containing `pred_lidar_rh98_30m`.
attach_lidar_height_to_splits <- function(splits_obj, lidar_model) {
  if (is.null(lidar_model)) {
    return(splits_obj)
  }
  splits_obj$train$pred_lidar_rh98_30m <- as.numeric(
    lidar_model$train_oof_preds
  )
  if (nrow(splits_obj$temporal_test) > 0L) {
    splits_obj$temporal_test$pred_lidar_rh98_30m <- as.numeric(
      lidar_model$temporal_preds
    )
  } else {
    splits_obj$temporal_test$pred_lidar_rh98_30m <- numeric()
  }
  for (i in seq_along(splits_obj$resamples$splits)) {
    splits_obj$resamples$splits[[i]]$data$pred_lidar_rh98_30m <- as.numeric(
      lidar_model$train_oof_preds
    )
  }
  splits_obj
}
