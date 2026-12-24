#' Fetch MTBS burned area perimeters intersecting an AOI
#'
#' Streams the national MTBS burned area perimeter shapefile via
#' `/vsizip/vsicurl/` filtered spatially to `aoi`'s bounding box, transforms to
#' `crs` (`EPSG:5070`, meters), and retains `event_id`, `fire_year`,
#' `incid_type`, and `burn_acres`.
#'
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param source_url Character GDAL-readable vector path or `/vsizip/vsicurl/`
#'   URL to `mtbs_perimeter_data.zip`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#'
#' @return An `sf` polygon data frame in `crs`.
fetch_mtbs_perimeters <- function(
  aoi,
  source_url = "/vsizip/vsicurl/https://edcintl.cr.usgs.gov/downloads/sciweb1/shared/MTBS_Fire/data/composite_data/burned_area_extent_shapefile/mtbs_perimeter_data.zip",
  crs = "EPSG:5070"
) {
  wkt_4269 <- aoi |>
    sf::st_transform(4269) |>
    sf::st_bbox() |>
    sf::st_as_sfc() |>
    sf::st_as_text()

  perims <- sf::st_read(source_url, wkt_filter = wkt_4269, quiet = TRUE)
  names(perims) <- tolower(names(perims))

  if (nrow(perims) == 0L) {
    return(sf::st_sf(
      event_id = character(),
      fire_year = integer(),
      incid_type = character(),
      burn_acres = numeric(),
      geometry = sf::st_sfc(crs = crs)
    ))
  }

  perims |>
    dplyr::transmute(
      event_id = as.character(.data$event_id),
      fire_year = as.integer(substr(as.character(.data$ig_date), 1, 4)),
      incid_type = as.character(.data$incid_type),
      burn_acres = as.numeric(.data$burnbndac)
    ) |>
    sf::st_transform(crs) |>
    sf::st_make_valid() |>
    sf::st_filter(aoi)
}

#' Derive temporally matched MTBS fire disturbance covariates at plot locations
#'
#' Joins plots to intersecting MTBS perimeters strictly with
#' `fire_year <= obs_year` to avoid leaking future fires into historical plot
#' training observations.
#'
#' @param plots_sf An `sf` point data frame in `EPSG:5070` with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param mtbs_perims An `sf` polygon data frame in `EPSG:5070` from
#'   [fetch_mtbs_perimeters()].
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with
#'   `mtbs_burned_ever`, `mtbs_burned_10yr`, `mtbs_n_fires_prior`, and
#'   `mtbs_years_since_fire`.
extract_mtbs_at_plots <- function(plots_sf, mtbs_perims) {
  if (sf::st_crs(plots_sf) != sf::st_crs(mtbs_perims)) {
    stop("plots_sf and mtbs_perims CRS must match.", call. = FALSE)
  }

  base <- plots_sf |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id", "obs_year")

  if (nrow(plots_sf) == 0L || nrow(mtbs_perims) == 0L) {
    return(
      base |>
        dplyr::mutate(
          mtbs_burned_ever = 0L,
          mtbs_burned_10yr = 0L,
          mtbs_n_fires_prior = 0L,
          mtbs_years_since_fire = NA_real_
        )
    )
  }

  joined <- sf::st_join(
    plots_sf |> dplyr::select("source", "source_plot_id", "obs_year"),
    mtbs_perims |> dplyr::select("event_id", "fire_year"),
    join = sf::st_intersects,
    left = FALSE
  ) |>
    sf::st_drop_geometry() |>
    dplyr::filter(!is.na(.data$fire_year), .data$fire_year <= .data$obs_year)

  fire_summary <- joined |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c("source", "source_plot_id", "obs_year")))
    ) |>
    dplyr::summarise(
      mtbs_n_fires_prior = dplyr::n_distinct(.data$event_id),
      last_fire_year = max(.data$fire_year, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      mtbs_years_since_fire = as.numeric(.data$obs_year - .data$last_fire_year),
      mtbs_burned_ever = 1L,
      mtbs_burned_10yr = as.integer(.data$mtbs_years_since_fire <= 10)
    ) |>
    dplyr::select(-"last_fire_year")

  base |>
    dplyr::left_join(
      fire_summary,
      by = c("source", "source_plot_id", "obs_year")
    ) |>
    dplyr::mutate(
      mtbs_burned_ever = dplyr::coalesce(.data$mtbs_burned_ever, 0L),
      mtbs_burned_10yr = dplyr::coalesce(.data$mtbs_burned_10yr, 0L),
      mtbs_n_fires_prior = dplyr::coalesce(.data$mtbs_n_fires_prior, 0L)
    )
}
