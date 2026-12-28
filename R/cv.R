#' Estimate spatial block size empirically from target spatial autocorrelation
#'
#' Computes a binned empirical semivariogram on unique plot locations in
#' `EPSG:5070` (meters) and returns the first distance bin reaching 90% of the
#' global sample variance, clamped to `[min_block_m, max_block_m]`. Falls back
#' to `default_block_size_m` when `value_col` is `NULL` or sample size is small.
#'
#' @param plots_sf An `sf` point data frame in projected meters (`EPSG:5070`).
#' @param value_col Character target column name (or `NULL`).
#' @param default_block_size_m Numeric fallback block size in meters (`50000`).
#' @param min_block_m Numeric minimum allowed block size in meters (`10000`).
#' @param max_block_m Numeric maximum allowed block size in meters (`150000`).
#' @param max_sample Integer maximum unique points sampled for pairwise
#'   distances. Defaults to `1200L`.
#' @param seed Integer random seed for subsampling. Defaults to `2026L`.
#'
#' @return Numeric block size in meters.
estimate_block_size_m <- function(
  plots_sf,
  value_col = NULL,
  default_block_size_m = 50000,
  min_block_m = 10000,
  max_block_m = 150000,
  max_sample = 1200L,
  seed = 2026L
) {
  if (is.null(value_col) || !value_col %in% names(plots_sf)) {
    return(as.numeric(default_block_size_m))
  }

  y <- as.numeric(plots_sf[[value_col]])
  ok <- !is.na(y)
  if (sum(ok) < 30L) {
    return(as.numeric(default_block_size_m))
  }

  sub <- plots_sf[ok, ]
  y <- y[ok]
  if (nrow(sub) > max_sample) {
    set.seed(seed)
    idx <- sample.int(nrow(sub), max_sample)
    sub <- sub[idx, ]
    y <- y[idx]
  }

  sill <- stats::var(y)
  if (is.na(sill) || sill <= 0) {
    return(as.numeric(default_block_size_m))
  }

  coords <- sf::st_coordinates(sub)
  d_mat <- as.numeric(stats::dist(coords))
  sq_diff <- as.numeric(stats::dist(y))^2 / 2

  breaks <- seq(0, max_block_m, length.out = 16L)
  in_range <- d_mat > 0 & d_mat <= max_block_m
  if (!any(in_range)) {
    return(as.numeric(default_block_size_m))
  }

  bins <- cut(d_mat[in_range], breaks = breaks, include.lowest = TRUE)
  semivar <- tapply(sq_diff[in_range], bins, mean)
  counts <- tapply(sq_diff[in_range], bins, length)
  mids <- (breaks[-length(breaks)] + breaks[-1]) / 2

  valid <- !is.na(semivar) & counts >= 20L
  hit <- which(valid & semivar >= 0.9 * sill)
  if (length(hit) == 0L) {
    return(as.numeric(default_block_size_m))
  }

  est <- mids[[hit[[1]]]]
  as.numeric(pmin(pmax(est, min_block_m), max_block_m))
}

#' Build leak-proof plot_id-grouped spatial block CV and temporal holdout splits
#'
#' Separates an optional temporal holdout (`obs_year >= temporal_holdout_year`),
#' collapses training observations to unique physical `plot_id` locations so
#' remeasurements never leak across folds, assigns spatial blocks via
#' `spatialsample::spatial_block_cv()` (stratified by `ecoregion_l3` when
#' multiple ecoregions are present), and maps fold memberships back to all
#' plot-visit rows in an `rsample::manual_rset`.
#'
#' @param data_sf An `sf` point data frame in `EPSG:5070` (meters).
#' @param target_col Optional character target column; rows with `NA` target
#'   are removed before splitting.
#' @param v Integer number of spatial CV folds. Defaults to `5L`.
#' @param block_size_m Optional numeric block size in meters; when `NULL`,
#'   estimated empirically via [estimate_block_size_m()].
#' @param default_block_size_m Numeric fallback block size in meters (`50000`).
#' @param temporal_holdout_year Optional integer year; observations with
#'   `obs_year >= temporal_holdout_year` form `temporal_test`.
#' @param grouping_col Character physical plot grouping column (`"plot_id"`).
#' @param strata_col Character ecoregion strata column (`"ecoregion_l3"`).
#' @param seed Integer random seed. Defaults to `2026L`.
#'
#' @return A list with `train`, `temporal_test`, `resamples` (`manual_rset`),
#'   and `block_size_m`.
make_spatial_temporal_splits <- function(
  data_sf,
  target_col = NULL,
  v = 5L,
  block_size_m = NULL,
  default_block_size_m = 50000,
  temporal_holdout_year = 2024L,
  grouping_col = "plot_id",
  strata_col = "ecoregion_l3",
  seed = 2026L
) {
  if (!is.null(target_col)) {
    data_sf <- data_sf[!is.na(data_sf[[target_col]]), ]
  }
  if (nrow(data_sf) < v) {
    stop(
      "Not enough observations to construct ",
      v,
      " spatial folds.",
      call. = FALSE
    )
  }

  has_temporal <- !is.null(temporal_holdout_year) &&
    "obs_year" %in% names(data_sf) &&
    any(data_sf$obs_year >= temporal_holdout_year, na.rm = TRUE) &&
    any(data_sf$obs_year < temporal_holdout_year, na.rm = TRUE)

  if (has_temporal) {
    train <- data_sf[data_sf$obs_year < temporal_holdout_year, ]
    temporal_test <- data_sf[data_sf$obs_year >= temporal_holdout_year, ]
    temporal_test$unseen_plot <- !(temporal_test[[grouping_col]] %in%
      train[[grouping_col]])
  } else {
    train <- data_sf
    temporal_test <- data_sf[0, ]
    temporal_test$unseen_plot <- logical()
  }

  # Collapse to unique physical plot_id locations to guarantee zero remeasurement leakage
  uniq_plots <- train |>
    dplyr::distinct(
      dplyr::across(dplyr::all_of(grouping_col)),
      .keep_all = TRUE
    )

  if (is.null(block_size_m)) {
    block_size_m <- estimate_block_size_m(
      uniq_plots,
      value_col = target_col,
      default_block_size_m = default_block_size_m,
      seed = seed
    )
  }

  # Assign folds per ecoregion stratum (or globally when NULL / only 1 ecoregion)
  strata_vals <- if (
    !is.null(strata_col) &&
      length(strata_col) == 1L &&
      strata_col %in% names(uniq_plots)
  ) {
    unique(stats::na.omit(as.character(uniq_plots[[strata_col]])))
  } else {
    character()
  }

  assign_block_folds <- function(sf_subset, v_k, cellsize_m, seed_i) {
    set.seed(seed_i)
    n_sub <- nrow(sf_subset)
    if (n_sub <= as.integer(v_k)) {
      return(tibble::tibble(
        plot_key = as.character(sf_subset[[grouping_col]]),
        fold = sample.int(as.integer(v_k), n_sub, replace = FALSE)
      ))
    }
    n_k <- as.integer(v_k)
    cv <- tryCatch(
      spatialsample::spatial_block_cv(
        sf_subset,
        v = n_k,
        cellsize = cellsize_m
      ),
      error = function(e) {
        # Fallback if cellsize exceeds AOI extent: use spatial clustering
        spatialsample::spatial_clustering_cv(sf_subset, v = n_k)
      }
    )

    fold_id <- integer(nrow(sf_subset))
    for (i in seq_along(cv$splits)) {
      assess_idx <- rsample::complement(cv$splits[[i]])
      fold_id[assess_idx] <- i
    }
    tibble::tibble(
      plot_key = as.character(sf_subset[[grouping_col]]),
      fold = fold_id
    )
  }

  fold_map <- if (length(strata_vals) > 1L) {
    purrr::imap(strata_vals, function(st, idx) {
      sub <- uniq_plots[as.character(uniq_plots[[strata_col]]) == st, ]
      assign_block_folds(sub, v, block_size_m, seed + idx)
    }) |>
      dplyr::bind_rows()
  } else {
    assign_block_folds(uniq_plots, v, block_size_m, seed)
  }

  train_folds <- fold_map$fold[match(
    as.character(train[[grouping_col]]),
    fold_map$plot_key
  )]
  valid_folds <- sort(unique(stats::na.omit(train_folds)))

  train_df <- sf::st_drop_geometry(train)
  splits_list <- purrr::map(valid_folds, function(f) {
    assess_idx <- which(train_folds == f)
    analysis_idx <- which(train_folds != f)
    rsample::make_splits(
      list(analysis = analysis_idx, assessment = assess_idx),
      data = train_df
    )
  })

  resamples <- rsample::manual_rset(
    splits = splits_list,
    ids = sprintf("Fold%02d", seq_along(splits_list))
  )

  list(
    train = train,
    temporal_test = temporal_test,
    resamples = resamples,
    block_size_m = block_size_m
  )
}
