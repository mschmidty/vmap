#' Save a staged dataset to `data/processed/` via `qs2`
#'
#' Creates parent directories automatically and persists any R object (`sf`,
#' tibble, or list) using fast compressed `qs2` serialization.
#'
#' @param obj R object to persist.
#' @param path Character destination `.qs2` file path.
#'
#' @return Character `path` (for `{targets}` `format = "file"` compatibility).
stage_save <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(obj, path)
  path
}

#' Read a required staged `.qs2` dataset
#'
#' @param path Character path to a staged `.qs2` file in `data/processed/`.
#'
#' @return The deserialized R object.
stage_read <- function(path) {
  if (!file.exists(path)) {
    stop(
      "Required staged file not found: ",
      path,
      ". Run the data acquisition pipeline first: ",
      "targets::tar_make(script = \"_targets_data.R\", store = \"_targets_data\").",
      call. = FALSE
    )
  }
  qs2::qs_read(path)
}

#' Read an optional staged `.qs2` dataset if present on disk
#'
#' Returns `NULL` when `path` does not exist yet so modeling targets can run on
#' already-staged covariates and automatically incorporate newly staged seasons
#' once acquired.
#'
#' @param path Character path to an optional `.qs2` file.
#'
#' @return Deserialized R object, or `NULL` if `path` does not exist.
stage_read_optional <- function(path) {
  if (is.null(path) || !nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  qs2::qs_read(path)
}

#' Build and stage a `.qs2` file only if it does not already exist
#'
#' Avoids repeating slow remote downloads (e.g. AOI, AIM, MTBS) when the staged
#' file is already present in `data/processed/`, unless `force = TRUE`.
#'
#' @param path Character destination `.qs2` path.
#' @param build_fn Zero-argument function returning the object to save.
#' @param force Logical; if `TRUE`, always recompute and overwrite `path`.
#'
#' @return Character `path`.
stage_if_missing <- function(path, build_fn, force = FALSE) {
  if (file.exists(path) && !isTRUE(force)) {
    return(path)
  }
  obj <- build_fn()
  stage_save(obj, path)
}

#' Incrementally extract plot-year covariates into a staged `.qs2` table
#'
#' Checks `out_path` for already-extracted `(source, source_plot_id, obs_year)`
#' keys and invokes `extract_fn` **only** on plot visits missing from disk.
#' Merges new rows with existing rows, deduplicates by `keys`, saves back to
#' `out_path`, and returns `out_path`. When all requested plot visits are
#' already staged, returns immediately with zero remote calls.
#'
#' @param plots_sf An `sf` point data frame (`EPSG:5070`) containing `keys`.
#' @param out_path Character staged `.qs2` file path.
#' @param extract_fn Function accepting `plots_sf` as its first argument and
#'   returning a covariate tibble keyed by `keys`.
#' @param ... Additional arguments forwarded to `extract_fn`.
#' @param keys Character vector of plot-visit key columns. Defaults to
#'   `c("source", "source_plot_id", "obs_year")`.
#' @param force Logical; if `TRUE`, re-extract all rows and overwrite `out_path`.
#'
#' @return Character `out_path`.
extract_incremental_covariate <- function(
  plots_sf,
  out_path,
  extract_fn,
  ...,
  keys = c("source", "source_plot_id", "obs_year"),
  force = FALSE
) {
  existing <- if (file.exists(out_path) && !isTRUE(force)) {
    qs2::qs_read(out_path)
  } else {
    NULL
  }

  if (!is.null(existing) && nrow(existing) > 0L) {
    existing_keys <- existing |>
      dplyr::select(dplyr::all_of(keys)) |>
      dplyr::distinct()
    missing_plots <- dplyr::anti_join(plots_sf, existing_keys, by = keys)
  } else {
    missing_plots <- plots_sf
  }

  if (nrow(missing_plots) == 0L) {
    return(out_path)
  }

  new_cov <- extract_fn(missing_plots, ...)
  combined <- if (!is.null(existing) && nrow(existing) > 0L) {
    dplyr::bind_rows(existing, new_cov)
  } else {
    new_cov
  }

  combined <- dplyr::distinct(
    combined,
    dplyr::across(dplyr::all_of(keys)),
    .keep_all = TRUE
  )

  stage_save(combined, out_path)
}
