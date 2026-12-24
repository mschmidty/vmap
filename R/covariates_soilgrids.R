#' Convert native ISRIC SoilGrids integer units to standard physical units
#'
#' Applies official SoilGrids conversion factors: `clay`/`sand`/`silt` (`g/kg`
#' -> `%`, `/ 10`), `phh2o` (`pH*10` -> `pH`, `/ 10`), `soc` (`dg/kg` -> `g/kg`,
#' `/ 10`), `bdod` (`cg/cm^3` -> `g/cm^3`, `/ 100`), `nitrogen` (`cg/kg` ->
#' `g/kg`, `/ 100`).
#'
#' @param values Numeric vector of raw SoilGrids values.
#' @param prop Character SoilGrids property name.
#'
#' @return Numeric vector in standard physical units.
scale_soilgrids_prop <- function(values, prop) {
  scale_map <- c(
    clay = 0.1,
    sand = 0.1,
    silt = 0.1,
    phh2o = 0.1,
    soc = 0.1,
    bdod = 0.01,
    nitrogen = 0.01
  )
  factor <- if (prop %in% names(scale_map)) scale_map[[prop]] else 1
  as.numeric(values) * factor
}

#' Extract ISRIC SoilGrids 250m soil properties at plot locations via WCS
#'
#' Fetches cropped 250 m GeoTIFF subsets covering the bounding box of `plots_sf`
#' in parallel from the ISRIC SoilGrids WCS endpoint into temporary files,
#' extracts bilinearly interpolated values at plot locations, converts native
#' integer units to standard physical units, and deletes temporary files on
#' exit.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param props Character vector of SoilGrids properties.
#' @param depth Character depth interval (e.g. `"0-5cm"`).
#' @param wcs_url Character ISRIC SoilGrids WCS endpoint URL.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   scaled `soil_<prop>` columns.
extract_soilgrids_at_plots <- function(
  plots_sf,
  props = c("clay", "sand", "soc", "phh2o", "bdod"),
  depth = "0-5cm",
  wcs_url = "https://maps.isric.org/mapserv"
) {
  if (nrow(plots_sf) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    ))
  }

  bb <- plots_sf |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  pad <- 0.05
  lon_sub <- sprintf("long(%.4f,%.4f)", bb[["xmin"]] - pad, bb[["xmax"]] + pad)
  lat_sub <- sprintf("lat(%.4f,%.4f)", bb[["ymin"]] - pad, bb[["ymax"]] + pad)

  tmp_dir <- tempfile("soilgrids_wcs_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  tmp_paths <- file.path(tmp_dir, sprintf("%s_%s.tif", props, depth))

  reqs <- purrr::map(props, function(prop) {
    httr2::request(wcs_url) |>
      httr2::req_url_query(
        map = sprintf("/map/%s.map", prop),
        SERVICE = "WCS",
        VERSION = "2.0.1",
        REQUEST = "GetCoverage",
        COVERAGEID = sprintf("%s_%s_mean", prop, depth),
        FORMAT = "GEOTIFF_INT16",
        SUBSETTINGCRS = "http://www.opengis.net/def/crs/EPSG/0/4326",
        SUBSET = lon_sub,
        SUBSET = lat_sub
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_timeout(180)
  })

  httr2::req_perform_parallel(
    reqs,
    paths = tmp_paths,
    max_active = min(length(props), 5L),
    progress = FALSE
  )

  first_r <- terra::rast(tmp_paths[[1]])
  pts_proj <- plots_sf |>
    sf::st_transform(terra::crs(first_r)) |>
    terra::vect()

  prop_cols <- purrr::map2(props, tmp_paths, function(prop, path) {
    r <- terra::rast(path)
    raw_vals <- terra::extract(r, pts_proj, method = "bilinear", ID = FALSE)[[
      1
    ]]
    scaled <- scale_soilgrids_prop(raw_vals, prop)
    stats::setNames(tibble::tibble(x = scaled), paste0("soil_", prop))
  })

  dplyr::bind_cols(
    plots_sf |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year"),
    dplyr::bind_cols(prop_cols)
  )
}
