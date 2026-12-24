#' Compute standard vegetation spectral indices from Landsat surface reflectance
#'
#' Appends `ndvi`, `nbr`, `ndmi`, and `evi` layers to a 6-band Landsat surface
#' reflectance `SpatRaster` (`blue`, `green`, `red`, `nir`, `swir1`, `swir2`,
#' scaled to `[0, 1]`). Preserves input CRS, resolution, and grid alignment.
#'
#' @param sr_rast A 6-layer `terra::SpatRaster` named `blue`, `green`, `red`,
#'   `nir`, `swir1`, `swir2` in reflectance units `[0, 1]`.
#'
#' @return A 10-layer `terra::SpatRaster` containing the 6 reflectance bands
#'   plus `ndvi`, `nbr`, `ndmi`, and `evi`.
compute_landsat_indices <- function(sr_rast) {
  blue <- sr_rast[["blue"]]
  red <- sr_rast[["red"]]
  nir <- sr_rast[["nir"]]
  swir1 <- sr_rast[["swir1"]]
  swir2 <- sr_rast[["swir2"]]

  ndvi <- (nir - red) / (nir + red)
  nbr <- (nir - swir2) / (nir + swir2)
  ndmi <- (nir - swir1) / (nir + swir1)
  evi <- 2.5 * (nir - red) / (nir + 6 * red - 7.5 * blue + 1)

  out <- c(sr_rast, ndvi, nbr, ndmi, evi)
  names(out) <- c(names(sr_rast), "ndvi", "nbr", "ndmi", "evi")
  out
}

#' Build a growing-season Landsat Collection 2 L2 composite COG via STAC
#'
#' Queries Microsoft Planetary Computer `landsat-c2-l2` via `rstac`, streams
#' cloud-masked observations through `gdalcubes` directly onto `template_grid`
#' (`EPSG:5070`, 30 m USGS ARD / NLCD grid), applies official Collection 2 L2
#' surface reflectance scaling (`DN * 0.0000275 - 0.2`), appends `ndvi`, `nbr`,
#' `ndmi`, and `evi`, writes a ZSTD-compressed Cloud-Optimized GeoTIFF to
#' `out_path`, removes temporary files, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` from [make_template_grid()] in
#'   `EPSG:5070` (30 m resolution, meters).
#' @param year Integer target growing-season year (e.g. `2024L`).
#' @param out_path Character destination `.tif` path for the output COG.
#' @param start_mmdd Character season start (`"MM-DD"`). Defaults to `"06-15"`.
#' @param end_mmdd Character season end (`"MM-DD"`). Defaults to `"09-15"`.
#' @param max_cloud_cover Numeric maximum scene cloud cover `%`. Defaults to `40`.
#' @param stac_url Character STAC API endpoint. Defaults to Planetary Computer.
#' @param collection Character STAC collection ID. Defaults to `"landsat-c2-l2"`.
#' @param threads Integer `gdalcubes` worker threads. Defaults to `4L`.
#'
#' @return Character path `out_path` to the aligned 10-band COG.
build_landsat_composite <- function(
  template_grid,
  year,
  out_path,
  start_mmdd = "06-15",
  end_mmdd = "09-15",
  max_cloud_cover = 40,
  stac_url = "https://planetarycomputer.microsoft.com/api/stac/v1",
  collection = "landsat-c2-l2",
  threads = 4L
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  ext_5070 <- terra::ext(template_grid)
  res_5070 <- terra::res(template_grid)
  bbox_4326 <- sf::st_as_sfc(sf::st_bbox(
    c(
      xmin = ext_5070$xmin,
      ymin = ext_5070$ymin,
      xmax = ext_5070$xmax,
      ymax = ext_5070$ymax
    ),
    crs = sf::st_crs(terra::crs(template_grid))
  )) |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  t0 <- sprintf("%04d-%s", as.integer(year), start_mmdd)
  t1 <- sprintf("%04d-%s", as.integer(year), end_mmdd)

  items <- rstac::stac(stac_url) |>
    rstac::stac_search(
      collections = collection,
      bbox = c(
        bbox_4326[["xmin"]],
        bbox_4326[["ymin"]],
        bbox_4326[["xmax"]],
        bbox_4326[["ymax"]]
      ),
      datetime = sprintf("%sT00:00:00Z/%sT23:59:59Z", t0, t1),
      limit = 500
    ) |>
    rstac::get_request() |>
    rstac::items_fetch()

  # Filter cloud cover and exclude Landsat 7 SLC-off when L8/L9 are available
  keep_idx <- purrr::map_lgl(items$features, function(ft) {
    cc <- ft$properties$`eo:cloud_cover`
    plat <- ft$properties$platform
    ok_cc <- is.null(cc) || cc <= max_cloud_cover
    ok_plat <- as.integer(year) < 2013L || !identical(plat, "landsat-7")
    ok_cc && ok_plat
  })
  items$features <- items$features[keep_idx]

  if (length(items$features) == 0L) {
    stop(
      sprintf(
        "No Landsat C2 L2 STAC items found for %s..%s with cloud cover <= %s%%.",
        t0,
        t1,
        max_cloud_cover
      ),
      call. = FALSE
    )
  }

  signed <- rstac::items_sign(items, rstac::sign_planetary_computer())

  assets <- c("blue", "green", "red", "nir08", "swir16", "swir22", "qa_pixel")
  ic <- gdalcubes::stac_image_collection(
    signed$features,
    asset_names = assets,
    url_fun = function(x) paste0("/vsicurl/", x)
  )

  # Mask pixels with any of bits 0..5 set (Fill, Dilated Cloud, Cirrus, Cloud, Cloud Shadow, Snow)
  qa_mask <- gdalcubes::image_mask(
    "qa_pixel",
    bits = 0:5,
    values = 0,
    invert = TRUE
  )

  view <- gdalcubes::cube_view(
    srs = "EPSG:5070",
    extent = list(
      left = as.numeric(ext_5070$xmin),
      right = as.numeric(ext_5070$xmax),
      bottom = as.numeric(ext_5070$ymin),
      top = as.numeric(ext_5070$ymax),
      t0 = t0,
      t1 = t1
    ),
    dx = res_5070[[1]],
    dy = res_5070[[2]],
    dt = "P1Y",
    aggregation = "median",
    resampling = "bilinear"
  )

  tmp_dir <- tempfile("landsat_cube_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gdalcubes::gdalcubes_options(parallel = as.integer(threads))

  cube <- gdalcubes::raster_cube(ic, view, mask = qa_mask) |>
    gdalcubes::select_bands(c(
      "blue",
      "green",
      "red",
      "nir08",
      "swir16",
      "swir22"
    )) |>
    gdalcubes::reduce_time(c(
      "median(blue)",
      "median(green)",
      "median(red)",
      "median(nir08)",
      "median(swir16)",
      "median(swir22)"
    ))

  raw_tif <- gdalcubes::write_tif(cube, dir = tmp_dir, prefix = "ls_")[[1]]

  # Scale Landsat C2 L2 surface reflectance DN -> [0, 1] and append indices
  r_dn <- terra::rast(raw_tif)
  names(r_dn) <- c("blue", "green", "red", "nir", "swir1", "swir2")
  r_sr <- terra::clamp(
    r_dn * 0.0000275 - 0.2,
    lower = 0,
    upper = 1,
    values = TRUE
  )
  r_out <- compute_landsat_indices(r_sr)

  terra::writeRaster(
    r_out,
    filename = out_path,
    filetype = "COG",
    datatype = "FLT4S",
    gdal = c("COMPRESS=ZSTD", "PREDICTOR=YES"),
    overwrite = TRUE
  )

  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}

#' Extract Landsat composite covariates matched to each plot's observation year
#'
#' Extracts mean surface reflectance and spectral index values within a
#' circular buffer around each plot (default 30 m radius in `EPSG:5070`,
#' matching Landsat 30 m / FIA & AIM plot footprints) using `exactextractr`, or
#' point values when `buffer_m = 0`.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` with columns
#'   `source`, `source_plot_id`, and `obs_year`.
#' @param composite_paths Named character vector of Landsat COG paths named by
#'   4-digit year (e.g. `c("2024" = "outputs/landsat_2024.tif")`).
#' @param buffer_m Numeric extraction buffer radius in meters. Defaults to `30`.
#'
#' @return A tibble with `source`, `source_plot_id`, `obs_year`, and extracted
#'   `ls_<band>` columns for plots whose `obs_year` is present in
#'   `composite_paths`.
extract_landsat_at_plots <- function(plots_sf, composite_paths, buffer_m = 30) {
  years_avail <- intersect(
    as.character(unique(plots_sf$obs_year)),
    names(composite_paths)
  )
  if (length(years_avail) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    ))
  }

  purrr::map(years_avail, function(yr) {
    r <- terra::rast(composite_paths[[yr]])
    sub_plots <- plots_sf[as.character(plots_sf$obs_year) == yr, ]

    if (!terra::same.crs(r, sf::st_crs(sub_plots)$wkt)) {
      stop("Plot CRS does not match Landsat composite CRS.", call. = FALSE)
    }

    vals <- if (buffer_m > 0) {
      polys <- sf::st_buffer(sub_plots, dist = buffer_m)
      exactextractr::exact_extract(
        r,
        polys,
        fun = "mean",
        progress = FALSE
      ) |>
        stats::setNames(paste0("ls_", names(r)))
    } else {
      ex <- terra::extract(r, terra::vect(sub_plots), ID = FALSE)
      stats::setNames(ex, paste0("ls_", names(r)))
    }

    dplyr::bind_cols(
      sub_plots |>
        sf::st_drop_geometry() |>
        dplyr::select("source", "source_plot_id", "obs_year"),
      tibble::as_tibble(vals)
    )
  }) |>
    dplyr::bind_rows()
}
