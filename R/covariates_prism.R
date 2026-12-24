#' Extract annual PRISM climate variables matched to plot observation year
#'
#' Downloads annual PRISM grids (~1.5 MB/file at 4 km) ephemerally into a
#' temporary directory for each unique `(var, obs_year)` present in `plots_sf`,
#' extracts bilinearly interpolated values at plot locations, and deletes the
#' temporary files immediately afterward.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param vars Character vector of PRISM variables (e.g. `c("ppt", "tmean",
#'   "tmin", "tmax", "vpdmax")`).
#' @param res Character PRISM resolution (`"4km"` or `"800m"`). Defaults to
#'   `"4km"`.
#' @param api_base Character PRISM web service base URL.
#' @param max_year Integer latest completed annual PRISM year available; plot
#'   years above `max_year` are clamped to `max_year`. Defaults to `2025L`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   columns `prism_<var>` (units: `ppt` in mm, `tmean`/`tmin`/`tmax` in deg C,
#'   `vpdmax` in hPa).
extract_prism_at_plots <- function(
  plots_sf,
  vars = c("ppt", "tmean", "tmin", "tmax", "vpdmax"),
  res = "4km",
  api_base = "https://services.nacse.org/prism/data/get/us",
  max_year = 2025L
) {
  if (nrow(plots_sf) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    ))
  }

  prism_years <- pmin(as.integer(plots_sf$obs_year), as.integer(max_year))
  unique_years <- sort(unique(stats::na.omit(prism_years)))

  per_year <- purrr::map(unique_years, function(yr) {
    idx <- which(prism_years == yr)
    sub_plots <- plots_sf[idx, ]

    var_cols <- purrr::map(vars, function(v) {
      tmp_dir <- tempfile(sprintf("prism_%s_%d_", v, yr))
      dir.create(tmp_dir, recursive = TRUE)
      on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

      zip_path <- file.path(tmp_dir, sprintf("prism_%s_%d.zip", v, yr))
      url <- sprintf("%s/%s/%s/%d", api_base, res, v, yr)

      httr2::request(url) |>
        httr2::req_retry(max_tries = 3) |>
        httr2::req_timeout(120) |>
        httr2::req_perform(path = zip_path)

      extracted <- utils::unzip(zip_path, exdir = tmp_dir)
      rast_file <- grep(
        "\\.(tif|bil)$",
        extracted,
        value = TRUE,
        ignore.case = TRUE
      )
      if (length(rast_file) == 0L) {
        stop(
          "No .tif/.bil raster found in PRISM archive for ",
          v,
          " ",
          yr,
          call. = FALSE
        )
      }

      r <- terra::rast(rast_file[[1]])
      pts_proj <- sub_plots |>
        sf::st_transform(terra::crs(r)) |>
        terra::vect()

      ex <- terra::extract(r, pts_proj, method = "bilinear", ID = FALSE)[[1]]
      stats::setNames(tibble::tibble(x = as.numeric(ex)), paste0("prism_", v))
    })

    dplyr::bind_cols(
      sub_plots |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      dplyr::bind_cols(var_cols)
    )
  })

  dplyr::bind_rows(per_year)
}
