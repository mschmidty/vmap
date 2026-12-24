#' Fetch and dissolve EPA Level III ecoregion boundaries
#'
#' Streams EPA Level III ecoregion polygons (via GDAL `/vsizip/vsicurl/` by
#' default so no raw archive is stored locally), filters to the requested
#' `US_L3CODE` values, dissolves multi-part polygons by ecoregion, and
#' transforms to the canonical project CRS (`EPSG:5070`, meters).
#'
#' @param l3_codes Character vector of EPA Level III ecoregion codes
#'   (e.g. `"21"` for Southern Rockies).
#' @param source_url Character GDAL-readable vector path or `/vsizip/vsicurl/`
#'   URL containing `US_L3CODE` and `US_L3NAME` columns.
#' @param crs Character target CRS. Defaults to `"EPSG:5070"`.
#'
#' @return An `sf` data frame in `crs` with columns `ecoregion_l3_code`,
#'   `ecoregion_l3`, and dissolved valid `geometry`.
fetch_ecoregion_aoi <- function(
  l3_codes,
  source_url = "/vsizip/vsicurl/https://dmap-prod-oms-edc.s3.us-east-1.amazonaws.com/ORD/Ecoregions/us/us_eco_l3.zip/us_eco_l3.shp",
  crs = "EPSG:5070"
) {
  layer <- sf::st_layers(source_url)$name[[1]]
  codes_sql <- paste(sprintf("'%s'", as.character(l3_codes)), collapse = ", ")
  query <- sprintf(
    "SELECT * FROM \"%s\" WHERE US_L3CODE IN (%s)",
    layer,
    codes_sql
  )

  eco <- sf::st_read(source_url, query = query, quiet = TRUE) |>
    dplyr::select("US_L3CODE", "US_L3NAME") |>
    sf::st_transform(crs) |>
    sf::st_make_valid()

  if (nrow(eco) == 0L) {
    stop("No ecoregion polygons matched US_L3CODE: ", codes_sql, call. = FALSE)
  }

  eco |>
    dplyr::rename(
      ecoregion_l3_code = "US_L3CODE",
      ecoregion_l3 = "US_L3NAME"
    ) |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c("ecoregion_l3_code", "ecoregion_l3")))
    ) |>
    dplyr::summarise(.groups = "drop") |>
    sf::st_make_valid()
}
