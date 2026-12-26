#' Parse BLM AIM TerrADat attributes into standardized plot schema
#'
#' Converts BLM TerrADat cover indicators (percent, `[0, 100]`) and vegetation
#' heights (cm -> m) into the project's canonical plot columns.
#'
#' @param df Data frame of TerrADat feature attributes including `PrimaryKey`,
#'   `PlotKey`, `PlotID`, `DateVisited`, cover fields, and height fields (cm).
#'
#' @return A tibble with standardized plot-level columns (no geometry yet).
parse_aim_plots <- function(df) {
  if (nrow(df) == 0L) {
    return(tibble::tibble(
      plot_id = character(),
      source = character(),
      source_plot_id = character(),
      obs_date = as.Date(character()),
      obs_year = integer(),
      coord_precision = character(),
      canopy_cover_pct = numeric(),
      canopy_height_m = numeric(),
      cover_tree_pct = numeric(),
      cover_shrub_pct = numeric(),
      cover_peren_grass_pct = numeric(),
      cover_ann_grass_pct = numeric(),
      cover_forb_pct = numeric(),
      cover_bare_soil_pct = numeric()
    ))
  }

  obs_date <- as.Date(
    as.POSIXct(
      as.numeric(df$DateVisited) / 1000,
      origin = "1970-01-01",
      tz = "UTC"
    )
  )
  hgt_woody <- as.numeric(df$Hgt_Woody_Avg)
  hgt_herb <- as.numeric(df$Hgt_Herbaceous_Avg)
  canopy_hgt_cm <- ifelse(
    is.na(hgt_woody) & is.na(hgt_herb),
    NA_real_,
    pmax(hgt_woody, hgt_herb, na.rm = TRUE)
  )

  phys_id <- dplyr::coalesce(
    as.character(df$PlotKey),
    as.character(df$PlotID),
    as.character(df$PrimaryKey)
  )

  tibble::tibble(
    plot_id = paste0("blm_aim:", phys_id),
    source = "blm_aim",
    source_plot_id = as.character(df$PrimaryKey),
    obs_date = obs_date,
    obs_year = as.integer(format(obs_date, "%Y")),
    coord_precision = "exact",
    canopy_cover_pct = as.numeric(df$TotalFoliarCover),
    canopy_height_m = canopy_hgt_cm / 100,
    cover_tree_pct = as.numeric(df$FH_TreeCover),
    cover_shrub_pct = as.numeric(df$AH_ShrubCover),
    cover_peren_grass_pct = as.numeric(df$AH_PerenGrassCover),
    cover_ann_grass_pct = as.numeric(df$AH_AnnGrassCover),
    cover_forb_pct = as.numeric(df$AH_ForbCover),
    cover_bare_soil_pct = as.numeric(df$BareSoilCover)
  )
}

#' Fetch BLM AIM TerrADat plots within an AOI
#'
#' Queries the BLM National AIM TerrADat ArcGIS FeatureServer spatially using
#' the `aoi` bounding box with pagination, transforms coordinates to `crs`
#' (default `EPSG:5070`, meters), and clips strictly to `aoi`.
#'
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param terradat_url Character ArcGIS REST `/query` endpoint for TerrADat.
#' @param min_year Integer minimum observation year to retain. Defaults to `2010L`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#' @param page_size Integer features per paginated request. Defaults to `2000L`.
#'
#' @return An `sf` point tibble in `crs` with standardized plot columns.
fetch_aim_plots <- function(
  aoi,
  terradat_url = "https://services1.arcgis.com/KbxwQRRfWyEYLgp4/arcgis/rest/services/BLM_Natl_AIM_TerrADat_Hub/FeatureServer/0/query",
  min_year = 2010L,
  crs = "EPSG:5070",
  page_size = 2000L
) {
  bbox_4326 <- aoi |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  geom_param <- paste(
    bbox_4326[["xmin"]],
    bbox_4326[["ymin"]],
    bbox_4326[["xmax"]],
    bbox_4326[["ymax"]],
    sep = ","
  )

  fields <- paste(
    c(
      "PrimaryKey",
      "PlotKey",
      "PlotID",
      "DateVisited",
      "TotalFoliarCover",
      "BareSoilCover",
      "FH_TreeCover",
      "AH_ShrubCover",
      "AH_PerenGrassCover",
      "AH_AnnGrassCover",
      "AH_ForbCover",
      "Hgt_Woody_Avg",
      "Hgt_Herbaceous_Avg"
    ),
    collapse = ","
  )

  pages <- list()
  offset <- 0L

  repeat {
    resp <- httr2::request(terradat_url) |>
      httr2::req_url_query(
        where = "1=1",
        geometry = geom_param,
        geometryType = "esriGeometryEnvelope",
        inSR = 4326,
        spatialRel = "esriSpatialRelIntersects",
        outFields = fields,
        outSR = 4326,
        returnGeometry = "true",
        resultOffset = offset,
        resultRecordCount = page_size,
        f = "json"
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_perform() |>
      httr2::resp_body_json(simplifyVector = TRUE)

    feats <- resp$features
    if (is.null(feats) || length(feats) == 0L || nrow(feats$attributes) == 0L) {
      break
    }

    attrs <- feats$attributes
    attrs$.lon <- as.numeric(feats$geometry$x)
    attrs$.lat <- as.numeric(feats$geometry$y)
    pages[[length(pages) + 1L]] <- attrs

    exceeded <- isTRUE(resp$exceededTransferLimit)
    if (!exceeded && nrow(attrs) < page_size) {
      break
    }
    offset <- offset + nrow(attrs)
  }

  raw_df <- dplyr::bind_rows(pages)
  if (nrow(raw_df) == 0L) {
    return(sf::st_sf(parse_aim_plots(raw_df), geometry = sf::st_sfc(crs = crs)))
  }

  keep_coords <- !is.na(raw_df$.lon) & !is.na(raw_df$.lat)
  raw_df <- raw_df[keep_coords, , drop = FALSE]

  parsed <- parse_aim_plots(raw_df)
  parsed$.lon <- raw_df$.lon
  parsed$.lat <- raw_df$.lat

  parsed |>
    dplyr::filter(!is.na(.data$obs_year) & .data$obs_year >= min_year) |>
    sf::st_as_sf(coords = c(".lon", ".lat"), crs = 4326) |>
    sf::st_transform(crs) |>
    sf::st_filter(aoi)
}

#' Fetch BLM AIM Riparian & Wetland Indicators plots within an AOI
#'
#' Queries the BLM National AIM Riparian and Wetland Indicators Hub
#' FeatureServer spatially with pagination, standardizes cover and exact live
#' tree basal area (`WS_TreeBasalAreaPerHectareLive`, `m^2/ha`) into the
#' canonical plot schema (`source = "blm_riparian"`, `coord_precision = "exact"`),
#' transforms to `crs` (`EPSG:5070`), and clips strictly to `aoi`.
#'
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param riparian_url Character ArcGIS REST `/query` endpoint.
#' @param min_year Integer minimum observation year to retain. Defaults to `2010L`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#' @param page_size Integer records per paginated request. Defaults to `2000L`.
#'
#' @return An `sf` point tibble in `crs` with standardized plot columns plus
#'   `plot_total_tree_ba_m2_ha`.
fetch_aim_riparian_plots <- function(
  aoi,
  riparian_url = "https://services1.arcgis.com/KbxwQRRfWyEYLgp4/arcgis/rest/services/BLM_Natl_AIM_Riparian_and_Wetland_Indicators_Hub/FeatureServer/0/query",
  min_year = 2010L,
  crs = "EPSG:5070",
  page_size = 2000L
) {
  bbox_4326 <- aoi |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  geom_param <- paste(
    bbox_4326[["xmin"]],
    bbox_4326[["ymin"]],
    bbox_4326[["xmax"]],
    bbox_4326[["ymax"]],
    sep = ","
  )

  fields <- paste(
    c(
      "EvaluationID",
      "PlotID",
      "FieldEvalDate",
      "TotalFoliarCover",
      "BareSoilCover",
      "AH_TreeCover",
      "AH_ShrubCover",
      "AH_PerennialGraminoidCover",
      "AH_AnnualGraminoidCover",
      "AH_ForbCover",
      "WS_TreeBasalAreaPerHectareLive"
    ),
    collapse = ","
  )

  pages <- list()
  offset <- 0L

  repeat {
    resp <- httr2::request(riparian_url) |>
      httr2::req_url_query(
        where = "1=1",
        geometry = geom_param,
        geometryType = "esriGeometryEnvelope",
        inSR = 4326,
        spatialRel = "esriSpatialRelIntersects",
        outFields = fields,
        outSR = 4326,
        returnGeometry = "true",
        resultOffset = offset,
        resultRecordCount = page_size,
        f = "json"
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_perform() |>
      httr2::resp_body_json(simplifyVector = TRUE)

    feats <- resp$features
    if (is.null(feats) || length(feats) == 0L || nrow(feats$attributes) == 0L) {
      break
    }

    attrs <- feats$attributes
    attrs$.lon <- as.numeric(feats$geometry$x)
    attrs$.lat <- as.numeric(feats$geometry$y)
    pages[[length(pages) + 1L]] <- attrs

    exceeded <- isTRUE(resp$exceededTransferLimit)
    if (!exceeded && nrow(attrs) < page_size) {
      break
    }
    offset <- offset + nrow(attrs)
  }

  raw_df <- dplyr::bind_rows(pages)
  empty_sf <- sf::st_sf(
    dplyr::mutate(
      parse_aim_plots(data.frame()),
      plot_total_tree_ba_m2_ha = numeric()
    ),
    geometry = sf::st_sfc(crs = crs)
  )
  if (nrow(raw_df) == 0L) {
    return(empty_sf)
  }

  keep_coords <- !is.na(raw_df$.lon) & !is.na(raw_df$.lat)
  raw_df <- raw_df[keep_coords, , drop = FALSE]
  if (nrow(raw_df) == 0L) {
    return(empty_sf)
  }

  obs_date <- as.Date(
    as.POSIXct(
      as.numeric(raw_df$FieldEvalDate) / 1000,
      origin = "1970-01-01",
      tz = "UTC"
    )
  )
  phys_id <- dplyr::coalesce(
    as.character(raw_df$PlotID),
    as.character(raw_df$EvaluationID)
  )

  parsed <- tibble::tibble(
    plot_id = paste0("blm_riparian:", phys_id),
    source = "blm_riparian",
    source_plot_id = as.character(raw_df$EvaluationID),
    obs_date = obs_date,
    obs_year = as.integer(format(obs_date, "%Y")),
    coord_precision = "exact",
    canopy_cover_pct = as.numeric(raw_df$TotalFoliarCover),
    canopy_height_m = NA_real_,
    cover_tree_pct = as.numeric(raw_df$AH_TreeCover),
    cover_shrub_pct = as.numeric(raw_df$AH_ShrubCover),
    cover_peren_grass_pct = as.numeric(raw_df$AH_PerennialGraminoidCover),
    cover_ann_grass_pct = as.numeric(raw_df$AH_AnnualGraminoidCover),
    cover_forb_pct = as.numeric(raw_df$AH_ForbCover),
    cover_bare_soil_pct = as.numeric(raw_df$BareSoilCover),
    plot_total_tree_ba_m2_ha = as.numeric(
      raw_df$WS_TreeBasalAreaPerHectareLive
    ),
    .lon = raw_df$.lon,
    .lat = raw_df$.lat
  )

  parsed |>
    dplyr::filter(!is.na(.data$obs_year) & .data$obs_year >= min_year) |>
    sf::st_as_sf(coords = c(".lon", ".lat"), crs = 4326) |>
    sf::st_transform(crs) |>
    sf::st_filter(aoi)
}

#' Fetch BLM AIM per-species indicators for retained plots
#'
#' Queries the BLM AIM Terrestrial Species Indicators FeatureServer using the
#' layer's spatial index (`aoi` bounding box) with parallel `OBJECTID`-ordered
#' pagination, then filters locally to `primary_keys`. Formats species presence
#' and overlapping foliar cover (`%`, `[0, 100]`).
#'
#' @param primary_keys Character vector of TerrADat `PrimaryKey` values.
#' @param aoi An `sf` polygon AOI in `EPSG:5070` (or any valid CRS).
#' @param species_url Character ArcGIS REST `/query` endpoint for species layer.
#' @param min_year Integer minimum `DateVisited` year to query. Defaults to `2010L`.
#' @param page_size Integer records per page. Defaults to `2000L`.
#' @param max_active Integer concurrent HTTP requests. Defaults to `10L`.
#'
#' @return A tibble with columns `source`, `source_plot_id`, `species_code`,
#'   `scientific_name`, `presence`, `cover_pct`, and `basal_area_m2_ha`.
fetch_aim_species <- function(
  primary_keys,
  aoi,
  species_url = "https://services1.arcgis.com/KbxwQRRfWyEYLgp4/arcgis/rest/services/BLM_Natl_AIM_Terrestrial_Species_Indicators_Public/FeatureServer/6/query",
  min_year = 2010L,
  page_size = 2000L,
  max_active = 10L
) {
  keys <- unique(stats::na.omit(as.character(primary_keys)))
  empty_out <- tibble::tibble(
    source = character(),
    source_plot_id = character(),
    species_code = character(),
    scientific_name = character(),
    presence = integer(),
    cover_pct = numeric(),
    basal_area_m2_ha = numeric()
  )
  if (length(keys) == 0L) {
    return(empty_out)
  }

  bbox_4326 <- aoi |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  geom_param <- paste(
    bbox_4326[["xmin"]],
    bbox_4326[["ymin"]],
    bbox_4326[["xmax"]],
    bbox_4326[["ymax"]],
    sep = ","
  )
  where_sql <- sprintf(
    "DateVisited >= TIMESTAMP '%04d-01-01 00:00:00'",
    as.integer(min_year)
  )

  count_resp <- httr2::request(species_url) |>
    httr2::req_url_query(
      where = where_sql,
      geometry = geom_param,
      geometryType = "esriGeometryEnvelope",
      inSR = 4326,
      spatialRel = "esriSpatialRelIntersects",
      returnCountOnly = "true",
      f = "json"
    ) |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_perform() |>
    httr2::resp_body_json()

  total_n <- as.integer(count_resp$count)
  if (is.na(total_n) || total_n == 0L) {
    return(empty_out)
  }

  offsets <- seq(0L, total_n - 1L, by = as.integer(page_size))
  reqs <- purrr::map(offsets, function(off) {
    httr2::request(species_url) |>
      httr2::req_url_query(
        where = where_sql,
        geometry = geom_param,
        geometryType = "esriGeometryEnvelope",
        inSR = 4326,
        spatialRel = "esriSpatialRelIntersects",
        outFields = "PrimaryKey,Species,CurrentPLANTSCode,ScientificName,AH_SpeciesCover",
        returnGeometry = "false",
        orderByFields = "OBJECTID ASC",
        resultOffset = off,
        resultRecordCount = as.integer(page_size),
        f = "json"
      ) |>
      httr2::req_retry(max_tries = 3)
  })

  resps <- httr2::req_perform_parallel(
    reqs,
    max_active = as.integer(max_active),
    progress = FALSE
  )

  out <- purrr::map(resps, function(resp) {
    feats <- httr2::resp_body_json(resp, simplifyVector = TRUE)$features
    if (is.null(feats) || length(feats) == 0L || is.null(feats$attributes)) {
      return(NULL)
    }
    feats$attributes
  }) |>
    dplyr::bind_rows()

  if (nrow(out) == 0L) {
    return(empty_out)
  }

  out <- out[as.character(out$PrimaryKey) %in% keys, , drop = FALSE]
  if (nrow(out) == 0L) {
    return(empty_out)
  }

  cover <- as.numeric(out$AH_SpeciesCover)
  tibble::tibble(
    source = "blm_aim",
    source_plot_id = as.character(out$PrimaryKey),
    species_code = dplyr::coalesce(
      as.character(out$CurrentPLANTSCode),
      as.character(out$Species)
    ),
    scientific_name = as.character(out$ScientificName),
    presence = as.integer(!is.na(cover) & cover > 0),
    cover_pct = cover,
    basal_area_m2_ha = NA_real_
  )
}
