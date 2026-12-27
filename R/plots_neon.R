#' Summarize NEON woody plant vegetation structure to plot-year metrics
#'
#' Computes 95th-percentile live woody canopy height (m) and per-species basal
#' area (`m^2/ha`) from NEON `DP1.10098.001` tables (`vst_apparentindividual`,
#' `vst_mappingandtagging`, and `vst_perplotperyear`).
#'
#' @param apparent_ind Data frame from `vst_apparentindividual` containing
#'   `plotID`, `date`, `individualID`, `plantStatus`, `stemDiameter` (cm), and
#'   `height` (m).
#' @param per_plot Data frame from `vst_perplotperyear` containing `plotID`,
#'   `date`, `decimalLatitude`, `decimalLongitude`, and `totalSampledAreaTrees`
#'   (`m^2`).
#' @param mapping Optional data frame from `vst_mappingandtagging` containing
#'   `individualID`, `taxonID`, and `scientificName`.
#'
#' @return A list with `plots` (tibble with `.lon`, `.lat`, `obs_year`,
#'   `canopy_height_m`) and `species` (tibble with per-species `presence` and
#'   `basal_area_m2_ha`).
summarize_neon_woody <- function(apparent_ind, per_plot, mapping = NULL) {
  per_plot <- per_plot |>
    dplyr::mutate(
      obs_date = as.Date(substr(as.character(.data$date), 1, 10)),
      obs_year = as.integer(format(.data$obs_date, "%Y")),
      sampled_area_ha = as.numeric(.data$totalSampledAreaTrees) / 10000
    ) |>
    dplyr::filter(
      !is.na(.data$decimalLatitude),
      !is.na(.data$decimalLongitude),
      !is.na(.data$obs_year)
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("plotID", "obs_year")))) |>
    dplyr::summarise(
      obs_date = max(.data$obs_date, na.rm = TRUE),
      .lat = mean(as.numeric(.data$decimalLatitude), na.rm = TRUE),
      .lon = mean(as.numeric(.data$decimalLongitude), na.rm = TRUE),
      sampled_area_ha = if (any(!is.na(.data$sampled_area_ha))) {
        max(.data$sampled_area_ha, na.rm = TRUE)
      } else {
        NA_real_
      },
      .groups = "drop"
    ) |>
    dplyr::mutate(
      sampled_area_ha = ifelse(
        is.finite(.data$sampled_area_ha) & .data$sampled_area_ha > 0,
        .data$sampled_area_ha,
        NA_real_
      )
    )

  live <- apparent_ind |>
    dplyr::mutate(
      obs_year = as.integer(substr(as.character(.data$date), 1, 4)),
      height_m = as.numeric(.data$height),
      dbh_cm = as.numeric(.data$stemDiameter)
    ) |>
    dplyr::filter(grepl(
      "^Live",
      as.character(.data$plantStatus),
      ignore.case = TRUE
    ))

  if (!is.null(mapping) && nrow(mapping) > 0L) {
    taxon_lu <- mapping |>
      dplyr::select("individualID", "taxonID", "scientificName") |>
      dplyr::distinct(.data$individualID, .keep_all = TRUE)
    live <- dplyr::left_join(live, taxon_lu, by = "individualID")
  } else {
    if (!"taxonID" %in% names(live)) {
      live$taxonID <- NA_character_
    }
    if (!"scientificName" %in% names(live)) {
      live$scientificName <- NA_character_
    }
  }

  hgt_summary <- live |>
    dplyr::filter(
      !is.na(.data$height_m),
      !is.na(.data$dbh_cm),
      .data$dbh_cm > 0
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("plotID", "obs_year")))) |>
    dplyr::summarise(
      canopy_height_m = unname(stats::quantile(
        .data$height_m,
        0.95,
        na.rm = TRUE
      )),
      .groups = "drop"
    )

  plots <- per_plot |>
    dplyr::left_join(hgt_summary, by = c("plotID", "obs_year")) |>
    dplyr::mutate(
      source_plot_id = paste0(.data$plotID, "_", .data$obs_year),
      plot_id = paste0("neon:", .data$plotID),
      source = "neon",
      coord_precision = "exact",
      canopy_cover_pct = NA_real_,
      cover_tree_pct = NA_real_,
      cover_shrub_pct = NA_real_,
      cover_peren_grass_pct = NA_real_,
      cover_ann_grass_pct = NA_real_,
      cover_forb_pct = NA_real_,
      cover_bare_soil_pct = NA_real_
    )

  species <- live |>
    dplyr::filter(
      !is.na(.data$taxonID),
      !is.na(.data$dbh_cm),
      .data$dbh_cm > 0
    ) |>
    dplyr::mutate(stem_ba_m2 = pi * (.data$dbh_cm / 200)^2) |>
    dplyr::group_by(
      dplyr::across(dplyr::all_of(c(
        "plotID",
        "obs_year",
        "taxonID",
        "scientificName"
      )))
    ) |>
    dplyr::summarise(
      total_ba_m2 = sum(.data$stem_ba_m2, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::inner_join(
      per_plot |> dplyr::select("plotID", "obs_year", "sampled_area_ha"),
      by = c("plotID", "obs_year")
    ) |>
    dplyr::filter(!is.na(.data$sampled_area_ha)) |>
    dplyr::transmute(
      source = "neon",
      source_plot_id = paste0(.data$plotID, "_", .data$obs_year),
      species_code = as.character(.data$taxonID),
      scientific_name = as.character(.data$scientificName),
      presence = 1L,
      cover_pct = NA_real_,
      basal_area_m2_ha = .data$total_ba_m2 / .data$sampled_area_ha
    )

  list(plots = plots, species = species)
}

#' Fetch NEON woody vegetation structure plots for requested sites
#'
#' Queries the NEON REST API (`DP1.10098.001`) using `NEON_TOKEN` via the
#' `X-API-Token` header. When `token` is empty, returns empty schema-compatible
#' tables with an informative message instead of failing.
#'
#' @param sites Character vector of NEON 4-letter site codes (e.g. `"NIWO"`).
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param api_base Character NEON REST API base URL.
#' @param woody_product Character NEON product ID. Defaults to `"DP1.10098.001"`.
#' @param min_year Integer minimum observation year to retain. Defaults to `2010L`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#' @param token Character NEON API token. Defaults to `Sys.getenv("NEON_TOKEN")`.
#'
#' @return A list with `plots` (`sf` in `crs`) and `species` (tibble).
fetch_neon_plots <- function(
  sites,
  aoi,
  api_base = "https://data.neonscience.org/api/v0",
  woody_product = "DP1.10098.001",
  min_year = 2010L,
  crs = "EPSG:5070",
  token = Sys.getenv("NEON_TOKEN")
) {
  empty_plots <- sf::st_sf(
    parse_aim_plots(data.frame()),
    geometry = sf::st_sfc(crs = crs)
  )
  empty_species <- tibble::tibble(
    source = character(),
    source_plot_id = character(),
    species_code = character(),
    scientific_name = character(),
    presence = integer(),
    cover_pct = numeric(),
    basal_area_m2_ha = numeric()
  )

  if (is.null(token) || !nzchar(token)) {
    message(
      "NEON_TOKEN not set; skipping NEON API pull. ",
      "Set NEON_TOKEN in .Renviron to enable NEON ingestion."
    )
    return(list(plots = empty_plots, species = empty_species))
  }

  add_auth <- function(req) {
    httr2::req_headers(req, "X-API-Token" = token)
  }

  prod_resp <- httr2::request(sprintf(
    "%s/products/%s",
    api_base,
    woody_product
  )) |>
    add_auth() |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_perform() |>
    httr2::resp_body_json(simplifyVector = TRUE)

  site_rows <- prod_resp$data$siteCodes
  site_rows <- site_rows[site_rows$siteCode %in% sites, , drop = FALSE]
  if (nrow(site_rows) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  data_urls <- unlist(site_rows$availableDataUrls)
  read_neon_csv <- function(url) {
    txt <- httr2::request(url) |>
      add_auth() |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_perform() |>
      httr2::resp_body_string()
    utils::read.csv(
      text = txt,
      stringsAsFactors = FALSE,
      colClasses = "character"
    )
  }

  per_plot_list <- list()
  apparent_list <- list()
  mapping_list <- list()

  for (u in data_urls) {
    month_year <- as.integer(substr(basename(u), 1, 4))
    if (!is.na(month_year) && month_year < min_year) {
      next
    }

    j <- httr2::request(u) |>
      add_auth() |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_perform() |>
      httr2::resp_body_json(simplifyVector = TRUE)

    files <- j$data$files
    if (is.null(files) || nrow(files) == 0L) {
      next
    }

    for (i in seq_len(nrow(files))) {
      nm <- files$name[[i]]
      if (
        grepl("vst_perplotperyear.*\\.basic\\.", nm) && grepl("\\.csv$", nm)
      ) {
        per_plot_list[[length(per_plot_list) + 1L]] <- read_neon_csv(files$url[[
          i
        ]])
      } else if (
        grepl("vst_apparentindividual.*\\.basic\\.", nm) && grepl("\\.csv$", nm)
      ) {
        apparent_list[[length(apparent_list) + 1L]] <- read_neon_csv(files$url[[
          i
        ]])
      } else if (
        grepl("vst_mappingandtagging.*\\.basic\\.", nm) && grepl("\\.csv$", nm)
      ) {
        mapping_list[[length(mapping_list) + 1L]] <- read_neon_csv(files$url[[
          i
        ]])
      }
    }
  }

  if (length(per_plot_list) == 0L || length(apparent_list) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  res <- summarize_neon_woody(
    apparent_ind = dplyr::bind_rows(apparent_list),
    per_plot = dplyr::bind_rows(per_plot_list),
    mapping = dplyr::bind_rows(mapping_list)
  )

  plots_sf <- res$plots |>
    dplyr::filter(.data$obs_year >= min_year) |>
    sf::st_as_sf(coords = c(".lon", ".lat"), crs = 4326) |>
    sf::st_transform(crs) |>
    sf::st_filter(aoi) |>
    dplyr::select(
      "plot_id",
      "source",
      "source_plot_id",
      "obs_date",
      "obs_year",
      "coord_precision",
      "canopy_cover_pct",
      "canopy_height_m",
      "cover_tree_pct",
      "cover_shrub_pct",
      "cover_peren_grass_pct",
      "cover_ann_grass_pct",
      "cover_forb_pct",
      "cover_bare_soil_pct"
    )

  species_tbl <- res$species |>
    dplyr::filter(.data$source_plot_id %in% plots_sf$source_plot_id)

  list(plots = plots_sf, species = species_tbl)
}
