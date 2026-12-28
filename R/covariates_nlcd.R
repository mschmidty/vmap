#' Names of NLCD 30 m developed-screen raster layers
#'
#' @return Character vector `c("nlcd_landcover", "nlcd_impervious_pct")`.
nlcd_developed_feature_names <- function() {
  c("nlcd_landcover", "nlcd_impervious_pct")
}

#' Build an aligned 30 m COG of USGS NLCD Land Cover & Impervious Surface for a tile
#'
#' Downloads ephemeral 30 m native `EPSG:5070` NLCD Land Cover and Fractional
#' Impervious Surface subsets from the MRLC WCS 2.0.1 endpoint, aligns strictly
#' onto `template_grid` (`method = "near"` for categorical land cover,
#' `"bilinear"` for continuous impervious `%`), writes a ZSTD-compressed
#' Cloud-Optimized GeoTIFF, cleans up temporary files, and asserts exact grid
#' alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param out_path Character destination `.tif` path.
#' @param wcs_url Character MRLC WCS endpoint URL.
#' @param landcover_id Character WCS coverage ID for NLCD Land Cover.
#' @param impervious_id Character WCS coverage ID for NLCD Impervious Surface.
#'
#' @return Character `out_path` to the aligned 2-band NLCD COG.
build_nlcd_developed_tile <- function(
  template_grid,
  out_path,
  wcs_url = "https://www.mrlc.gov/geoserver/mrlc_download/wcs",
  landcover_id = "mrlc_download__NLCD_2021_Land_Cover_L48",
  impervious_id = "mrlc_download__NLCD_2021_Impervious_L48"
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  ext_v <- as.vector(terra::ext(template_grid))
  pad <- 90

  tmp_dir <- tempfile("nlcd_tile_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  cov_ids <- c(
    nlcd_landcover = landcover_id,
    nlcd_impervious_pct = impervious_id
  )
  tmp_paths <- file.path(tmp_dir, paste0(names(cov_ids), ".tif"))

  reqs <- purrr::map(unname(cov_ids), function(cid) {
    httr2::request(wcs_url) |>
      httr2::req_url_query(
        service = "WCS",
        version = "2.0.1",
        request = "GetCoverage",
        coverageId = cid,
        format = "image/tiff",
        subset = sprintf(
          "X(%.0f,%.0f)",
          ext_v[["xmin"]] - pad,
          ext_v[["xmax"]] + pad
        ),
        subset = sprintf(
          "Y(%.0f,%.0f)",
          ext_v[["ymin"]] - pad,
          ext_v[["ymax"]] + pad
        )
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_timeout(120)
  })

  httr2::req_perform_parallel(
    reqs,
    paths = tmp_paths,
    max_active = 2L,
    progress = FALSE
  )

  r_lc_raw <- terra::rast(tmp_paths[[1L]])
  r_imp_raw <- terra::rast(tmp_paths[[2L]])

  align_layer <- function(r, method) {
    if (terra::same.crs(r, template_grid)) {
      terra::resample(r, template_grid, method = method)
    } else {
      terra::project(r, template_grid, method = method)
    }
  }

  r_lc <- align_layer(r_lc_raw, method = "near")
  terra::coltab(r_lc) <- NULL
  levels(r_lc) <- NULL
  r_imp <- align_layer(r_imp_raw, method = "bilinear")
  terra::coltab(r_imp) <- NULL
  levels(r_imp) <- NULL
  r_imp <- terra::ifel(is.na(r_imp) | r_imp < 0 | r_imp > 100, 0, r_imp)

  out_r <- c(r_lc, r_imp)
  names(out_r) <- nlcd_developed_feature_names()

  write_zstd_cog(out_r, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Flag urban/developed pixels from NLCD Land Cover & Impervious Surface bands
#'
#' Screens cities, towns, subdivisions, commercial/industrial zones, and major
#' paved corridors where NLCD Land Cover falls in `classes` (default `22, 23, 24`:
#' Low, Medium, and High Intensity Developed) or impervious surface meets or
#' exceeds `min_impervious_pct` (default `20%`).
#'
#' @param df Data frame containing `nlcd_landcover` and/or `nlcd_impervious_pct`.
#' @param classes Integer vector of NLCD developed class codes to screen.
#'   Defaults to `c(22L, 23L, 24L)`.
#' @param min_impervious_pct Numeric impervious surface threshold (`%`, `[0, 100]`).
#'   Defaults to `20`. Set to `Inf` to disable the impervious threshold.
#'
#' @return Logical vector of length `nrow(df)` (`TRUE` = developed).
is_developed_pixel <- function(
  df,
  classes = c(22L, 23L, 24L),
  min_impervious_pct = 20
) {
  n <- nrow(df)
  if (n == 0L) {
    return(logical())
  }
  by_class <- if ("nlcd_landcover" %in% names(df) && length(classes) > 0L) {
    lc <- suppressWarnings(as.integer(round(as.numeric(df$nlcd_landcover))))
    !is.na(lc) & lc %in% as.integer(classes)
  } else {
    rep(FALSE, n)
  }
  by_imp <- if (
    "nlcd_impervious_pct" %in% names(df) && is.finite(min_impervious_pct)
  ) {
    imp <- as.numeric(df$nlcd_impervious_pct)
    !is.na(imp) & imp >= as.numeric(min_impervious_pct)
  } else {
    rep(FALSE, n)
  }
  by_class | by_imp
}
