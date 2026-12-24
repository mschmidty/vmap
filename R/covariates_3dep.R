#' Compute topographic derivatives from a DEM SpatRaster
#'
#' Derives elevation (`m`), slope (`degrees`), aspect `northness` (`cos(aspect)`)
#' and `eastness` (`sin(aspect)`), and topographic position index (`tpi_m`, `m`).
#' Works for both projected (`EPSG:5070`) and lon/lat DEMs via `terra::terrain()`.
#'
#' @param dem Single-layer `terra::SpatRaster` of elevation in meters.
#'
#' @return A 5-layer `terra::SpatRaster` named `elev_m`, `slope_deg`,
#'   `northness`, `eastness`, and `tpi_m`.
compute_topo_derivatives <- function(dem) {
  slope_deg <- terra::terrain(dem, v = "slope", unit = "degrees")
  aspect_rad <- terra::terrain(dem, v = "aspect", unit = "radians")
  northness <- cos(aspect_rad)
  eastness <- sin(aspect_rad)
  tpi_m <- terra::terrain(dem, v = "TPI")

  out <- c(dem, slope_deg, northness, eastness, tpi_m)
  names(out) <- c("elev_m", "slope_deg", "northness", "eastness", "tpi_m")
  out
}

#' Build an aligned 30m 3DEP DEM topography derivative COG via STAC
#'
#' Queries Microsoft Planetary Computer `3dep-seamless` (default `gsd = 30`),
#' streams elevation onto a buffered `template_grid` (`EPSG:5070`, 30 m) so
#' 3x3 terrain edges are artifact-free, computes [compute_topo_derivatives()],
#' crops to `template_grid`, writes a ZSTD COG to `out_path`, removes temporary
#' files, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` from [make_template_grid()] in
#'   `EPSG:5070` (30 m, meters).
#' @param out_path Character destination `.tif` path.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID. Defaults to `"3dep-seamless"`.
#' @param gsd Numeric nominal ground sample distance in meters (`30` or `10`).
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character path `out_path` to the aligned 5-band topography COG.
build_3dep_derivatives <- function(
  template_grid,
  out_path,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "3dep-seamless",
  gsd = 30,
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  ext_5070 <- terra::ext(template_grid)
  res_5070 <- terra::res(template_grid)
  pad <- 5 * res_5070[[1]]

  buf_grid <- make_template_grid(
    bbox = c(
      xmin = unname(ext_5070$xmin) - pad,
      xmax = unname(ext_5070$xmax) + pad,
      ymin = unname(ext_5070$ymin) - pad,
      ymax = unname(ext_5070$ymax) + pad
    ),
    crs = terra::crs(template_grid),
    res = res_5070[[1]],
    origin = terra::origin(template_grid)
  )
  buf_ext <- terra::ext(buf_grid)

  bbox_4326 <- sf::st_as_sfc(sf::st_bbox(
    as.vector(buf_ext)[c("xmin", "ymin", "xmax", "ymax")],
    crs = sf::st_crs(terra::crs(template_grid))
  )) |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(
        bbox_4326[["xmin"]],
        bbox_4326[["ymin"]],
        bbox_4326[["xmax"]],
        bbox_4326[["ymax"]]
      ),
      limit = 200
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  items$features <- purrr::keep(
    items$features,
    ~ isTRUE(all.equal(.x$properties$gsd, gsd))
  )
  if (length(items$features) == 0L) {
    stop("No 3DEP items found for gsd = ", gsd, call. = FALSE)
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())
  urls <- purrr::map_chr(
    signed$features,
    ~ paste0("/vsicurl/", .x$assets$data$href)
  )

  tmp_vrt <- tempfile(fileext = ".vrt")
  on.exit(unlink(tmp_vrt), add = TRUE)

  vrt_dem <- terra::vrt(urls, filename = tmp_vrt, overwrite = TRUE)
  dem_buf <- terra::project(vrt_dem, buf_grid, method = "bilinear")
  topo <- compute_topo_derivatives(dem_buf) |>
    terra::crop(template_grid)

  terra::writeRaster(
    topo,
    filename = out_path,
    filetype = "COG",
    datatype = "FLT4S",
    gdal = c("COMPRESS=ZSTD", "PREDICTOR=YES"),
    overwrite = TRUE
  )

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Extract 3DEP topographic derivatives directly at plot locations
#'
#' Queries Microsoft Planetary Computer `3dep-seamless` (`gsd = 30`) tiles
#' intersecting `plots_sf`, streams each intersecting tile over `/vsicurl/`,
#' computes `elev_m`, `slope_deg`, `northness`, `eastness`, and `tpi_m`, and
#' extracts values at plots without persisting raw DEM tiles locally.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` with columns
#'   `source`, `source_plot_id`, and `obs_year`.
#' @param stac_url Character Planetary Computer STAC endpoint.
#' @param collection Character STAC collection ID. Defaults to `"3dep-seamless"`.
#' @param gsd Numeric nominal ground sample distance (`30`).
#'
#' @return A tibble with `source`, `source_plot_id`, `obs_year`, `elev_m`,
#'   `slope_deg`, `northness`, `eastness`, and `tpi_m`.
extract_3dep_at_plots <- function(
  plots_sf,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "3dep-seamless",
  gsd = 30
) {
  plots_4326 <- sf::st_transform(plots_sf, 4326)
  bb <- sf::st_bbox(plots_4326)

  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(bb[["xmin"]], bb[["ymin"]], bb[["xmax"]], bb[["ymax"]]),
      limit = 200
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  items$features <- purrr::keep(
    items$features,
    ~ isTRUE(all.equal(.x$properties$gsd, gsd))
  )
  if (length(items$features) == 0L) {
    stop("No 3DEP items found intersecting plots.", call. = FALSE)
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())
  coords <- sf::st_coordinates(plots_4326)

  per_tile <- purrr::map(signed$features, function(ft) {
    tb <- ft$bbox
    idx <- which(
      coords[, 1] >= tb[[1]] &
        coords[, 1] <= tb[[3]] &
        coords[, 2] >= tb[[2]] &
        coords[, 2] <= tb[[4]]
    )
    if (length(idx) == 0L) {
      return(NULL)
    }

    tile_r <- terra::rast(paste0("/vsicurl/", ft$assets$data$href))
    sub_pts <- terra::vect(plots_4326[idx, ])

    # Crop a padded sub-window covering only plots in this tile before terrain()
    sub_ext <- terra::ext(sub_pts)
    pad_deg <- 0.005
    win <- terra::crop(
      tile_r,
      terra::ext(
        sub_ext$xmin - pad_deg,
        sub_ext$xmax + pad_deg,
        sub_ext$ymin - pad_deg,
        sub_ext$ymax + pad_deg
      )
    )
    topo <- compute_topo_derivatives(win)
    vals <- terra::extract(topo, sub_pts, method = "bilinear", ID = FALSE)

    dplyr::bind_cols(
      plots_sf[idx, ] |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      tibble::as_tibble(vals)
    )
  }) |>
    dplyr::bind_rows()

  per_tile |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE)
}
