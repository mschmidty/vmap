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

#' Download a single ephemeral PRISM raster zip and return its SpatRaster path
#'
#' Internal helper for annual and monthly PRISM downloads via NACSE web service.
#' Caller owns cleanup of `tmp_dir`.
fetch_prism_raster_file <- function(var, date_str, res, api_base, tmp_dir) {
  zip_path <- file.path(tmp_dir, sprintf("prism_%s_%s.zip", var, date_str))
  url <- sprintf("%s/%s/%s/%s", api_base, res, var, date_str)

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
      var,
      " ",
      date_str,
      call. = FALSE
    )
  }
  rast_file[[1]]
}

#' Extract seasonal PRISM bioclimatic predictors matched to plot observation year
#'
#' Downloads ephemeral monthly PRISM grids (`YYYYMM`, 4 km) needed to derive
#' Western US tree-species bioclimatic predictors: seasonal precipitation sums
#' (`prism_ppt_winter`, `prism_ppt_spring`, `prism_ppt_summer`,
#' `prism_ppt_fall`, `prism_ppt_winter_frac`), coldest/warmest month extremes
#' (`prism_tmin_jan`, `prism_tmax_jul`, `prism_temp_range`), and peak summer
#' vapor pressure deficit (`prism_vpdmax_summer`). Temporary files are deleted
#' immediately after extraction.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param res Character PRISM resolution (`"4km"` or `"800m"`). Defaults to
#'   `"4km"`.
#' @param api_base Character PRISM web service base URL.
#' @param max_year Integer latest completed PRISM year. Defaults to `2025L`.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   seasonal PRISM columns (`mm`, `deg C`, `hPa`, and dimensionless fraction).
extract_prism_seasonal_at_plots <- function(
  plots_sf,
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

    tmp_dir <- tempfile(sprintf("prism_seas_%d_", yr))
    dir.create(tmp_dir, recursive = TRUE)
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

    # 17 compact monthly rasters per year: 12 ppt + Jan tmin + Jul tmax + Jun-Aug vpdmax
    specs <- dplyr::bind_rows(
      tibble::tibble(
        key = sprintf("ppt_%02d", 1:12),
        var = "ppt",
        date_str = sprintf("%04d%02d", yr, 1:12)
      ),
      tibble::tibble(
        key = c("tmin_01", "tmax_07", "vpd_06", "vpd_07", "vpd_08"),
        var = c("tmin", "tmax", "vpdmax", "vpdmax", "vpdmax"),
        date_str = sprintf("%04d%02d", yr, c(1L, 7L, 6L, 7L, 8L))
      )
    )

    zip_paths <- file.path(tmp_dir, paste0(specs$key, ".zip"))
    reqs <- purrr::map2(specs$var, specs$date_str, function(v, d) {
      httr2::request(sprintf("%s/%s/%s/%s", api_base, res, v, d)) |>
        httr2::req_retry(max_tries = 3) |>
        httr2::req_timeout(120)
    })

    httr2::req_perform_parallel(
      reqs,
      paths = zip_paths,
      max_active = 4L,
      progress = FALSE
    )

    vals <- list()
    pts_proj <- NULL
    for (i in seq_len(nrow(specs))) {
      sub_dir <- file.path(tmp_dir, specs$key[[i]])
      dir.create(sub_dir, showWarnings = FALSE)
      extracted <- utils::unzip(zip_paths[[i]], exdir = sub_dir)
      rast_file <- grep(
        "\\.(tif|bil)$",
        extracted,
        value = TRUE,
        ignore.case = TRUE
      )
      r <- terra::rast(rast_file[[1]])
      if (is.null(pts_proj)) {
        pts_proj <- sub_plots |>
          sf::st_transform(terra::crs(r)) |>
          terra::vect()
      }
      vals[[specs$key[[i]]]] <- as.numeric(
        terra::extract(r, pts_proj, method = "bilinear", ID = FALSE)[[1]]
      )
    }

    ppt_winter <- vals$ppt_12 + vals$ppt_01 + vals$ppt_02
    ppt_spring <- vals$ppt_03 + vals$ppt_04 + vals$ppt_05
    ppt_summer <- vals$ppt_06 + vals$ppt_07 + vals$ppt_08
    ppt_fall <- vals$ppt_09 + vals$ppt_10 + vals$ppt_11
    ppt_ann <- ppt_winter + ppt_spring + ppt_summer + ppt_fall

    dplyr::bind_cols(
      sub_plots |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      tibble::tibble(
        prism_ppt_winter = ppt_winter,
        prism_ppt_spring = ppt_spring,
        prism_ppt_summer = ppt_summer,
        prism_ppt_fall = ppt_fall,
        prism_ppt_winter_frac = ppt_winter / pmax(ppt_ann, 1.0),
        prism_tmin_jan = vals$tmin_01,
        prism_tmax_jul = vals$tmax_07,
        prism_temp_range = vals$tmax_07 - vals$tmin_01,
        prism_vpdmax_summer = (vals$vpd_06 + vals$vpd_07 + vals$vpd_08) / 3.0
      )
    )
  })

  dplyr::bind_rows(per_year)
}

#' Build an aligned 30m COG of annual and seasonal PRISM covariates for a tile
#'
#' Downloads ephemeral PRISM grids for `year`, projects bilinearly onto
#' `template_grid` (`EPSG:5070`, 30 m), writes a ZSTD-compressed COG to
#' `out_path`, cleans up temporary files, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param year Integer target year.
#' @param out_path Character destination `.tif` path.
#' @param vars Character vector of annual PRISM variables.
#' @param seasonal Logical; if `TRUE`, also append seasonal PRISM layers.
#' @param res Character PRISM resolution (`"4km"` or `"800m"`).
#' @param api_base Character PRISM web service base URL.
#' @param max_year Integer latest completed PRISM year.
#'
#' @return Character `out_path` to the aligned PRISM COG.
build_prism_raster_stack <- function(
  template_grid,
  year,
  out_path,
  vars = c("ppt", "tmean", "tmin", "tmax", "vpdmax"),
  seasonal = TRUE,
  res = "4km",
  api_base = "https://services.nacse.org/prism/data/get/us",
  max_year = 2025L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  yr <- min(as.integer(year), as.integer(max_year))

  tmp_dir <- tempfile(sprintf("prism_tile_%d_", yr))
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  ann_layers <- purrr::map(vars, function(v) {
    sub_dir <- file.path(tmp_dir, paste0("ann_", v))
    dir.create(sub_dir, showWarnings = FALSE)
    rf <- fetch_prism_raster_file(
      v,
      sprintf("%04d", yr),
      res,
      api_base,
      sub_dir
    )
    r <- terra::project(terra::rast(rf), template_grid, method = "bilinear")
    names(r) <- paste0("prism_", v)
    r
  })
  out_r <- terra::rast(ann_layers)

  if (isTRUE(seasonal)) {
    read_proj <- function(v, mo) {
      sub_dir <- file.path(tmp_dir, sprintf("m_%s_%02d", v, mo))
      dir.create(sub_dir, showWarnings = FALSE)
      rf <- fetch_prism_raster_file(
        v,
        sprintf("%04d%02d", yr, mo),
        res,
        api_base,
        sub_dir
      )
      terra::project(terra::rast(rf), template_grid, method = "bilinear")
    }

    ppt_m <- purrr::map(1:12, ~ read_proj("ppt", .x))
    ppt_winter <- ppt_m[[12]] + ppt_m[[1]] + ppt_m[[2]]
    ppt_spring <- ppt_m[[3]] + ppt_m[[4]] + ppt_m[[5]]
    ppt_summer <- ppt_m[[6]] + ppt_m[[7]] + ppt_m[[8]]
    ppt_fall <- ppt_m[[9]] + ppt_m[[10]] + ppt_m[[11]]
    ppt_ann <- ppt_winter + ppt_spring + ppt_summer + ppt_fall
    ppt_wfrac <- ppt_winter / terra::clamp(ppt_ann, lower = 1.0, values = TRUE)

    tmin_jan <- read_proj("tmin", 1L)
    tmax_jul <- read_proj("tmax", 7L)
    temp_range <- tmax_jul - tmin_jan
    vpd_sum <- (read_proj("vpdmax", 6L) +
      read_proj("vpdmax", 7L) +
      read_proj("vpdmax", 8L)) /
      3.0

    seas_r <- c(
      ppt_winter,
      ppt_spring,
      ppt_summer,
      ppt_fall,
      ppt_wfrac,
      tmin_jan,
      tmax_jul,
      temp_range,
      vpd_sum
    )
    names(seas_r) <- c(
      "prism_ppt_winter",
      "prism_ppt_spring",
      "prism_ppt_summer",
      "prism_ppt_fall",
      "prism_ppt_winter_frac",
      "prism_tmin_jan",
      "prism_tmax_jul",
      "prism_temp_range",
      "prism_vpdmax_summer"
    )
    out_r <- c(out_r, seas_r)
  }

  terra::writeRaster(
    out_r,
    filename = out_path,
    filetype = "COG",
    datatype = "FLT4S",
    gdal = c("COMPRESS=ZSTD", "PREDICTOR=YES"),
    overwrite = TRUE
  )

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
