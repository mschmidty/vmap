#' Build a template raster snapped to the canonical 30m CONUS Albers grid
#'
#' Snaps an extent outward so pixel edges align with the USGS Landsat ARD /
#' NLCD 30m grid (`origin + k * res`, default `15 mod 30` in `EPSG:5070`, so
#' pixel centers fall on exact multiples of 30 m).
#'
#' @param bbox Named numeric vector or list with `xmin`, `xmax`, `ymin`, `ymax`
#'   in projected units (meters for `EPSG:5070`), e.g. from `sf::st_bbox()` or
#'   `config/default.yml`.
#' @param crs Character CRS specification. Defaults to `"EPSG:5070"`.
#' @param res Numeric pixel size in CRS units (meters). Defaults to `30`.
#' @param origin Numeric length-2 grid origin `(x, y)` in CRS units (meters).
#'   Defaults to `c(15, 15)` for USGS Landsat ARD / NLCD 30m alignment.
#'
#' @return An empty `terra::SpatRaster` with the snapped extent, `res`, and
#'   `crs`.
make_template_grid <- function(
  bbox,
  crs = "EPSG:5070",
  res = 30,
  origin = c(15, 15)
) {
  b <- unlist(bbox)

  xmin <- floor((b[["xmin"]] - origin[[1]]) / res) * res + origin[[1]]
  xmax <- ceiling((b[["xmax"]] - origin[[1]]) / res) * res + origin[[1]]
  ymin <- floor((b[["ymin"]] - origin[[2]]) / res) * res + origin[[2]]
  ymax <- ceiling((b[["ymax"]] - origin[[2]]) / res) * res + origin[[2]]

  terra::rast(
    extent = terra::ext(xmin, xmax, ymin, ymax),
    resolution = res,
    crs = crs
  )
}

#' Assert that a raster aligns with the canonical project grid
#'
#' Verifies CRS equality, pixel resolution, and grid origin against `template`
#' (and exact extent/dimensions when `check_extent = TRUE`). Errors if any
#' geometry check fails.
#'
#' @param x A `terra::SpatRaster` to validate (expected CRS: `EPSG:5070`,
#'   units: meters).
#' @param template A reference `terra::SpatRaster` from [make_template_grid()].
#' @param check_extent Logical; if `TRUE`, also require identical extent and
#'   row/column dimensions (e.g. before raster stacking). Defaults to `FALSE`
#'   so aligned sub-tiles pass.
#'
#' @return Invisibly returns `TRUE` when `x` is aligned.
assert_grid_aligned <- function(x, template, check_extent = FALSE) {
  terra::compareGeom(
    x,
    template,
    crs = TRUE,
    ext = check_extent,
    rowcol = check_extent,
    res = TRUE,
    stopOnError = TRUE
  )

  res <- terra::res(template)
  rem <- abs(terra::origin(x) - terra::origin(template)) %% res
  if (any(pmin(rem, res - rem) > 1e-6)) {
    stop(
      sprintf(
        "Raster grid origin (%s) does not align with template origin (%s) at resolution (%s).",
        paste(terra::origin(x), collapse = ", "),
        paste(terra::origin(template), collapse = ", "),
        paste(res, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}
