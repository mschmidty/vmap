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

#' Fetch distinct USDA PLANTS growth-habit & duration traits from BLM AIM Species Hub
#'
#' Queries unique `(CurrentPLANTSCode, Species, GrowthHabit, GrowthHabitSub, Duration)`
#' records so NEON `DP1.10058.001` `taxonID` codes map accurately to overlapping
#' functional groups (`shrub`, `peren_grass`, `ann_grass`, `forb`, `tree`).
#'
#' @param species_url Character ArcGIS REST `/query` endpoint for BLM AIM species.
#'
#' @return Tibble with uppercase `species_code`, `growth_habit_sub`, `duration`.
fetch_plant_trait_lookup <- function(
  species_url = "https://services1.arcgis.com/KbxwQRRfWyEYLgp4/arcgis/rest/services/BLM_Natl_AIM_Terrestrial_Species_Indicators_Public/FeatureServer/6/query"
) {
  resp <- tryCatch(
    httr2::request(species_url) |>
      httr2::req_url_query(
        where = "1=1",
        outFields = "CurrentPLANTSCode,Species,GrowthHabit,GrowthHabitSub,Duration",
        returnGeometry = "false",
        returnDistinctValues = "true",
        f = "json"
      ) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_timeout(60) |>
      httr2::req_perform() |>
      httr2::resp_body_json(simplifyVector = TRUE),
    error = function(e) NULL
  )
  empty_tbl <- tibble::tibble(
    species_code = character(),
    growth_habit_sub = character(),
    duration = character()
  )
  if (
    is.null(resp) || is.null(resp$features) || is.null(resp$features$attributes)
  ) {
    return(empty_tbl)
  }
  attrs <- resp$features$attributes
  if (nrow(attrs) == 0L) {
    return(empty_tbl)
  }
  code_vec <- dplyr::coalesce(
    as.character(attrs$CurrentPLANTSCode),
    as.character(attrs$Species)
  )
  tibble::tibble(
    species_code = toupper(trimws(code_vec)),
    growth_habit_sub = as.character(attrs$GrowthHabitSub),
    duration = as.character(attrs$Duration)
  ) |>
    dplyr::filter(!is.na(.data$species_code), nzchar(.data$species_code)) |>
    dplyr::distinct(.data$species_code, .keep_all = TRUE)
}

#' Classify plant taxa into overlapping functional groups
#'
#' Maps USDA PLANTS `taxonID` codes (with botanical family/genus fallback) into
#' `"shrub"`, `"peren_grass"`, `"ann_grass"`, `"forb"`, or `"tree"`.
#'
#' @param taxon_id Character vector of USDA PLANTS species codes.
#' @param family Character vector of plant family names.
#' @param scientific_name Character vector of scientific names.
#' @param trait_lookup Optional tibble from [fetch_plant_trait_lookup()].
#'
#' @return Character vector of functional group labels (`NA_character_` if unknown).
classify_plant_functional_group <- function(
  taxon_id,
  family = NULL,
  scientific_name = NULL,
  trait_lookup = NULL
) {
  n <- length(taxon_id)
  if (n == 0L) {
    return(character())
  }
  code <- toupper(trimws(as.character(taxon_id)))
  fam <- if (is.null(family)) {
    rep("", n)
  } else {
    tolower(trimws(as.character(family)))
  }
  fam[is.na(fam)] <- ""
  sci <- if (is.null(scientific_name)) {
    rep("", n)
  } else {
    trimws(as.character(scientific_name))
  }
  sci[is.na(sci)] <- ""
  genus <- sub("\\s+.*$", "", sci)

  out <- rep(NA_character_, n)

  if (!is.null(trait_lookup) && nrow(trait_lookup) > 0L) {
    idx <- match(code, toupper(trimws(trait_lookup$species_code)))
    hit <- !is.na(idx)
    if (any(hit)) {
      gh <- tolower(trimws(as.character(trait_lookup$growth_habit_sub[idx[
        hit
      ]])))
      du <- tolower(trimws(as.character(trait_lookup$duration[idx[hit]])))
      gh[is.na(gh)] <- ""
      du[is.na(du)] <- ""
      mapped <- dplyr::case_when(
        gh %in% c("shrub", "subshrub", "sub-shrub") ~ "shrub",
        gh == "graminoid" & grepl("annual", du) ~ "ann_grass",
        gh == "graminoid" ~ "peren_grass",
        gh %in% c("forb", "succulent") ~ "forb",
        gh == "tree" ~ "tree",
        TRUE ~ NA_character_
      )
      out[hit] <- mapped
    }
  }

  # Botanical fallback for alpine/montane taxa absent from rangeland lookup
  miss <- is.na(out)
  if (any(miss)) {
    ann_grass_codes <- c(
      "BRTE",
      "BRJA",
      "BRAR5",
      "BRDI3",
      "BRRU2",
      "BRMO2",
      "TACA8",
      "VEDU",
      "VUMI",
      "VUOC",
      "VUBR",
      "AVFA",
      "POAN",
      "SCAR7",
      "HOCA2",
      "HOMU",
      "ECIN",
      "SEVI4",
      "SEPU8",
      "PACA6",
      "ERCI",
      "CEPA8",
      "AROL"
    )
    tree_genera <- c(
      "Pinus",
      "Picea",
      "Abies",
      "Pseudotsuga",
      "Populus",
      "Juniperus",
      "Tsuga",
      "Larix",
      "Thuja",
      "Betula",
      "Alnus"
    )
    shrub_genera <- c(
      "Artemisia",
      "Salix",
      "Purshia",
      "Cercocarpus",
      "Amelanchier",
      "Symphoricarpos",
      "Ribes",
      "Rosa",
      "Rubus",
      "Vaccinium",
      "Arctostaphylos",
      "Ceanothus",
      "Chrysothamnus",
      "Ericameria",
      "Gutierrezia",
      "Atriplex",
      "Sarcobatus",
      "Krascheninnikovia",
      "Ephedra",
      "Mahonia",
      "Paxistima",
      "Shepherdia",
      "Dasiphora",
      "Pentaphylloides",
      "Prunus",
      "Rhus",
      "Sambucus",
      "Lonicera",
      "Holodiscus",
      "Jamesia",
      "Physocarpus",
      "Cornus",
      "Rhododendron",
      "Kalmia",
      "Gaultheria",
      "Dryas",
      "Yucca",
      "Opuntia",
      "Tetradymia"
    )
    shrub_codes <- c("JUCO6", "PRVI", "QUGA", "QUTU2", "QUPA4", "QUHA3")
    fb <- dplyr::case_when(
      code[miss] %in% shrub_codes ~ "shrub",
      code[miss] %in%
        ann_grass_codes |
        grepl(
          "^Bromus (tectorum|japonicus|diandrus|arvensis|rubens)|^Vulpia |^Taeniatherum |^Ventenata ",
          sci[miss],
          ignore.case = TRUE
        ) ~ "ann_grass",
      fam[miss] %in% c("poaceae", "cyperaceae", "juncaceae") ~ "peren_grass",
      genus[miss] %in% shrub_genera | fam[miss] %in% c("ericaceae") ~ "shrub",
      genus[miss] %in% tree_genera ~ "tree",
      nzchar(code[miss]) | nzchar(fam[miss]) ~ "forb",
      TRUE ~ NA_character_
    )
    out[miss] <- fb
  }

  out
}

#' Summarize NEON `DP1.10058.001` 1 m² plant presence and percent cover data
#'
#' Aggregates subplot-level `div_1m2Data` records (retaining the latest bout per
#' `plotID × obs_year × subplotID`) into plot-year overlapping functional cover
#' (`%`, `[0, 100]`): `cover_shrub_pct`, `cover_peren_grass_pct`,
#' `cover_ann_grass_pct`, `cover_forb_pct`, and `cover_bare_soil_pct`, plus
#' plot-year species cover records for downstream shrub & invasive modeling.
#'
#' @param div_1m2 Data frame from NEON `DP1.10058.001` `div_1m2Data` basic CSVs.
#' @param trait_lookup Optional tibble from [fetch_plant_trait_lookup()].
#'
#' @return A list with `plots` (tibble with `.lon`, `.lat`, `obs_year`, and 5
#'   functional cover columns) and `species` (standardized species tibble).
summarize_neon_cover <- function(div_1m2, trait_lookup = NULL) {
  empty_plots <- tibble::tibble(
    plot_id = character(),
    source = character(),
    source_plot_id = character(),
    obs_date = as.Date(character()),
    obs_year = integer(),
    coord_precision = character(),
    .lon = numeric(),
    .lat = numeric(),
    canopy_cover_pct = numeric(),
    canopy_height_m = numeric(),
    cover_tree_pct = numeric(),
    cover_shrub_pct = numeric(),
    cover_peren_grass_pct = numeric(),
    cover_ann_grass_pct = numeric(),
    cover_forb_pct = numeric(),
    cover_bare_soil_pct = numeric()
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
  if (is.null(div_1m2) || nrow(div_1m2) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  df <- div_1m2 |>
    dplyr::mutate(
      obs_date = as.Date(substr(as.character(.data$endDate), 1, 10)),
      obs_year = as.integer(format(.data$obs_date, "%Y")),
      bout_num = suppressWarnings(as.integer(.data$boutNumber)),
      pct = suppressWarnings(as.numeric(.data$percentCover)),
      .lat = suppressWarnings(as.numeric(.data$decimalLatitude)),
      .lon = suppressWarnings(as.numeric(.data$decimalLongitude))
    ) |>
    dplyr::filter(
      !is.na(.data$plotID),
      !is.na(.data$subplotID),
      !is.na(.data$obs_year),
      !is.na(.data$.lat),
      !is.na(.data$.lon)
    )
  if (nrow(df) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  # Keep peak / latest bout per plotID x obs_year x subplotID
  df$bout_num[is.na(df$bout_num)] <- 1L
  max_bout <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(
      "plotID",
      "obs_year",
      "subplotID"
    )))) |>
    dplyr::summarise(
      max_b = max(.data$bout_num, na.rm = TRUE),
      .groups = "drop"
    )
  df <- df |>
    dplyr::inner_join(max_bout, by = c("plotID", "obs_year", "subplotID")) |>
    dplyr::filter(.data$bout_num == .data$max_b) |>
    dplyr::select(-"max_b")

  plot_base <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("plotID", "obs_year")))) |>
    dplyr::summarise(
      obs_date = max(.data$obs_date, na.rm = TRUE),
      .lat = mean(.data$.lat, na.rm = TRUE),
      .lon = mean(.data$.lon, na.rm = TRUE),
      n_subp = dplyr::n_distinct(.data$subplotID),
      .groups = "drop"
    ) |>
    dplyr::filter(.data$n_subp > 0L)

  # Bare soil from otherVariables == "soil"
  soil_agg <- df |>
    dplyr::filter(
      tolower(as.character(.data$divDataType)) == "othervariables",
      tolower(trimws(as.character(.data$otherVariables))) == "soil",
      !is.na(.data$pct),
      .data$pct >= 0
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(
      "plotID",
      "obs_year",
      "subplotID"
    )))) |>
    dplyr::summarise(
      sub_soil = pmin(sum(.data$pct, na.rm = TRUE), 100),
      .groups = "drop"
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c("plotID", "obs_year")))) |>
    dplyr::summarise(
      sum_soil = sum(.data$sub_soil, na.rm = TRUE),
      .groups = "drop"
    )

  # Plant species functional cover & species-level cover
  sp_rows <- df |>
    dplyr::filter(
      tolower(as.character(.data$divDataType)) == "plantspecies",
      !is.na(.data$taxonID),
      nzchar(trimws(as.character(.data$taxonID))),
      !is.na(.data$pct),
      .data$pct > 0
    )

  if (nrow(sp_rows) > 0L) {
    sp_rows$func_group <- classify_plant_functional_group(
      taxon_id = sp_rows$taxonID,
      family = if ("family" %in% names(sp_rows)) sp_rows$family else NULL,
      scientific_name = if ("scientificName" %in% names(sp_rows)) {
        sp_rows$scientificName
      } else {
        NULL
      },
      trait_lookup = trait_lookup
    )
    fg_agg <- sp_rows |>
      dplyr::filter(
        .data$func_group %in% c("shrub", "peren_grass", "ann_grass", "forb")
      ) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(
        "plotID",
        "obs_year",
        "subplotID",
        "func_group"
      )))) |>
      dplyr::summarise(
        sub_cov = pmin(sum(.data$pct, na.rm = TRUE), 100),
        .groups = "drop"
      ) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(
        "plotID",
        "obs_year",
        "func_group"
      )))) |>
      dplyr::summarise(
        sum_cov = sum(.data$sub_cov, na.rm = TRUE),
        .groups = "drop"
      ) |>
      tidyr::pivot_wider(
        names_from = "func_group",
        values_from = "sum_cov",
        values_fill = 0
      )

    species_out <- sp_rows |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(
        "plotID",
        "obs_year",
        "taxonID",
        "scientificName"
      )))) |>
      dplyr::summarise(
        sum_sp = sum(.data$pct, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::inner_join(
        plot_base |> dplyr::select("plotID", "obs_year", "n_subp"),
        by = c("plotID", "obs_year")
      ) |>
      dplyr::transmute(
        source = "neon",
        source_plot_id = paste0(.data$plotID, "_", .data$obs_year),
        species_code = toupper(trimws(as.character(.data$taxonID))),
        scientific_name = as.character(.data$scientificName),
        presence = 1L,
        cover_pct = pmin(.data$sum_sp / .data$n_subp, 100),
        basal_area_m2_ha = NA_real_
      )
  } else {
    fg_agg <- tibble::tibble(plotID = character(), obs_year = integer())
    species_out <- empty_species
  }

  plots_out <- plot_base |>
    dplyr::left_join(soil_agg, by = c("plotID", "obs_year")) |>
    dplyr::left_join(fg_agg, by = c("plotID", "obs_year"))

  for (fg in c("shrub", "peren_grass", "ann_grass", "forb")) {
    if (!fg %in% names(plots_out)) {
      plots_out[[fg]] <- 0
    }
    plots_out[[fg]][is.na(plots_out[[fg]])] <- 0
  }
  plots_out$sum_soil[is.na(plots_out$sum_soil)] <- 0

  plots_out <- plots_out |>
    dplyr::transmute(
      plot_id = paste0("neon:", .data$plotID),
      source = "neon",
      source_plot_id = paste0(.data$plotID, "_", .data$obs_year),
      obs_date = .data$obs_date,
      obs_year = .data$obs_year,
      coord_precision = "exact",
      .lon = .data$.lon,
      .lat = .data$.lat,
      canopy_cover_pct = NA_real_,
      canopy_height_m = NA_real_,
      cover_tree_pct = NA_real_,
      cover_shrub_pct = pmin(.data$shrub / .data$n_subp, 100),
      cover_peren_grass_pct = pmin(.data$peren_grass / .data$n_subp, 100),
      cover_ann_grass_pct = pmin(.data$ann_grass / .data$n_subp, 100),
      cover_forb_pct = pmin(.data$forb / .data$n_subp, 100),
      cover_bare_soil_pct = pmin(.data$sum_soil / .data$n_subp, 100)
    )

  list(plots = plots_out, species = species_out)
}

#' Fetch NEON `DP1.10058.001` plant presence and percent cover plots for requested sites
#'
#' @param sites Character vector of NEON 4-letter site codes (e.g. `"NIWO"`).
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param api_base Character NEON REST API base URL.
#' @param cover_product Character NEON product ID. Defaults to `"DP1.10058.001"`.
#' @param min_year Integer minimum observation year to retain. Defaults to `2010L`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#' @param token Character NEON API token. Defaults to `Sys.getenv("NEON_TOKEN")`.
#' @param trait_lookup Optional tibble from [fetch_plant_trait_lookup()].
#'
#' @return A list with `plots` (`sf` in `crs`) and `species` (tibble).
fetch_neon_cover <- function(
  sites,
  aoi,
  api_base = "https://data.neonscience.org/api/v0",
  cover_product = "DP1.10058.001",
  min_year = 2010L,
  crs = "EPSG:5070",
  token = Sys.getenv("NEON_TOKEN"),
  trait_lookup = NULL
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
    message("NEON_TOKEN not set; skipping NEON DP1.10058.001 cover pull.")
    return(list(plots = empty_plots, species = empty_species))
  }

  add_auth <- function(req) {
    httr2::req_headers(req, "X-API-Token" = token)
  }

  prod_resp <- httr2::request(sprintf(
    "%s/products/%s",
    api_base,
    cover_product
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
  div_list <- list()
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
    idx_1m2 <- which(
      grepl("div_1m2Data.*\\.basic\\.", files$name) &
        grepl("\\.csv$", files$name)
    )
    for (i in idx_1m2) {
      txt <- httr2::request(files$url[[i]]) |>
        add_auth() |>
        httr2::req_retry(max_tries = 3) |>
        httr2::req_perform() |>
        httr2::resp_body_string()
      div_list[[length(div_list) + 1L]] <- utils::read.csv(
        text = txt,
        stringsAsFactors = FALSE,
        colClasses = "character"
      )
    }
  }
  if (length(div_list) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  if (is.null(trait_lookup)) {
    trait_lookup <- fetch_plant_trait_lookup()
  }

  res <- summarize_neon_cover(
    div_1m2 = dplyr::bind_rows(div_list),
    trait_lookup = trait_lookup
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

#' Merge NEON woody (`DP1.10098.001`) and understory cover (`DP1.10058.001`) data
#'
#' Fills functional group cover columns on overlapping `(source, source_plot_id)`
#' NEON woody plots, appends cover-only plot-years (e.g. treeless tundra or
#' grassland), and combines tree BA and understory species cover records.
#'
#' @param woody_res List returned by [fetch_neon_plots()].
#' @param cover_res List returned by [fetch_neon_cover()].
#'
#' @return Merged `list(plots = sf, species = tibble)`.
merge_neon_woody_and_cover <- function(woody_res, cover_res) {
  if (is.null(cover_res) || nrow(cover_res$plots) == 0L) {
    return(woody_res)
  }
  if (is.null(woody_res) || nrow(woody_res$plots) == 0L) {
    return(cover_res)
  }

  fg_cols <- c(
    "cover_shrub_pct",
    "cover_peren_grass_pct",
    "cover_ann_grass_pct",
    "cover_forb_pct",
    "cover_bare_soil_pct"
  )
  wp <- woody_res$plots
  cp <- cover_res$plots
  cp_df <- sf::st_drop_geometry(cp)

  idx <- match(wp$source_plot_id, cp_df$source_plot_id)
  matched <- !is.na(idx)
  for (cc in fg_cols) {
    wp[[cc]][matched] <- dplyr::coalesce(
      wp[[cc]][matched],
      cp_df[[cc]][idx[matched]]
    )
  }

  extra_cp <- cp[!(cp$source_plot_id %in% wp$source_plot_id), , drop = FALSE]
  if (nrow(extra_cp) > 0L) {
    extra_cp$source <- "neon_cover"
  }
  plots_all <- dplyr::bind_rows(wp, extra_cp)

  # Combine woody tree BA rows with understory species cover rows; tag
  # cover-only plot-years as source = "neon_cover" so they join cleanly
  ws <- woody_res$species
  cs <- cover_res$species
  if (nrow(cs) > 0L) {
    cs$source <- ifelse(
      cs$source_plot_id %in% wp$source_plot_id,
      "neon",
      "neon_cover"
    )
  }
  if (nrow(ws) > 0L && nrow(cs) > 0L) {
    key_w <- paste(ws$source, ws$source_plot_id, ws$species_code, sep = "|")
    key_c <- paste(cs$source, cs$source_plot_id, cs$species_code, sep = "|")
    m_sp <- match(key_w, key_c)
    ws$cover_pct <- dplyr::coalesce(ws$cover_pct, cs$cover_pct[m_sp])
    cs_new <- cs[!(key_c %in% key_w), , drop = FALSE]
    species_all <- dplyr::bind_rows(ws, cs_new)
  } else if (nrow(ws) > 0L) {
    species_all <- ws
  } else {
    species_all <- cs
  }

  list(plots = plots_all, species = species_all)
}
