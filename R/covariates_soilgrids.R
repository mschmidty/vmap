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

#' Extract ISRIC SoilGrids 250m soil properties at plot locations via `/vsicurl/`
#'
#' Streams SoilGrids 250 m VRTs directly over HTTP with zero local downloads,
#' reprojects plot locations to the SoilGrids Homolosine CRS, extracts values
#' bilinearly, and converts to standard physical units.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param props Character vector of SoilGrids properties.
#' @param depth Character depth interval (e.g. `"0-5cm"`).
#' @param base_url Character `/vsicurl/` base URL for SoilGrids VRTs.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   scaled `soil_<prop>` columns.
extract_soilgrids_at_plots <- function(
  plots_sf,
  props = c("clay", "sand", "soc", "phh2o", "bdod"),
  depth = "0-5cm",
  base_url = "/vsicurl/https://files.isric.org/soilgrids/latest/data"
) {
  if (nrow(plots_sf) == 0L) {
    return(tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    ))
  }

  first_url <- sprintf(
    "%s/%s/%s_%s_mean.vrt",
    base_url,
    props[[1]],
    props[[1]],
    depth
  )
  first_r <- terra::rast(first_url)
  pts_proj <- plots_sf |>
    sf::st_transform(terra::crs(first_r)) |>
    terra::vect()

  prop_cols <- purrr::map(props, function(prop) {
    r <- if (prop == props[[1]]) {
      first_r
    } else {
      terra::rast(sprintf("%s/%s/%s_%s_mean.vrt", base_url, prop, prop, depth))
    }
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
