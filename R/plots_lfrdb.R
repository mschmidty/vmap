#' Fetch undisturbed exact-coordinate NPS & USFS forest plots from LANDFIRE Public LFRDB
#'
#' Extracts exact-coordinate (`LocMeth` GPS/non-fuzzed) NPS and USFS forested
#' vegetation plots (`>= min_tree_cover`% tree cover) from the LANDFIRE 2025
#' Public LFRDB (`SW` Access database) via `python/extract_lfrdb.py`, clips
#' strictly to `aoi` (`EPSG:5070`), removes any plot burned in MTBS in or after
#' its survey year (`fire_year >= survey_year`), and prepares schema-compatible
#' plot & species tables for Stage 1 species presence and conditional tree-species
#' meta-classification.
#'
#' Historical undisturbed plots (`survey_year < 2015`) receive
#' `obs_year = extract_year_floor` (default `2022L`, strictly `< 2024` temporal
#' holdout) so modern Landsat/Sentinel/GEDI/NAIP covariates extract cleanly;
#' downstream Stage B filtering further drops any `lfrdb` plot with a 10-year
#' Landsat NBR disturbance drop (`ls_traj_nbr_drop10 > 0.20`) or low summer
#' greenness (`ls_ndvi < 0.20`) to exclude bark-beetle mortality, timber
#' harvest, or unmapped fires.
#'
#' `cover_tree_pct` and `canopy_height_m` are intentionally left `NA_real_` so
#' historical ocular cover/height estimates never contaminate modern BLM AIM LPI
#' cover, 30 m forest-mask, or FIA/NEON canopy-height models.
#'
#' @param aoi An `sf` polygon AOI in `crs` (e.g. Southern Rockies).
#' @param mtbs_perims An `sf` polygon layer of MTBS fire perimeters with
#'   `fire_year`.
#' @param group_defs Tibble from [load_tree_species_groups()] used to retain
#'   confirmed forested tree-species plots.
#' @param sw_url Character URL for `SW_Public_LFRDB_LF2025.zip`.
#' @param min_year Integer earliest survey year (`2000L` default).
#' @param max_year Integer latest survey year (`2025L` default).
#' @param min_tree_cover Numeric minimum tree cover `%` to retain as forested
#'   (`10` default, matching USFS `>=10%` forest definition).
#' @param extract_year_floor Integer minimum `obs_year` assigned for modern
#'   covariate extraction on verified-undisturbed stands (`2022L` default).
#' @param crs Character canonical CRS (`"EPSG:5070"`).
#' @param raw_dir Character cache directory (`"data/raw/lfrdb"`).
#' @param script_path Character path to `python/extract_lfrdb.py`.
#'
#' @return A list with `plots` (`sf` in `crs`) and `species` (tibble).
fetch_lfrdb_plots <- function(
  aoi,
  mtbs_perims,
  group_defs,
  sw_url = "https://www.landfire.gov/data-downloads/zip/LFRDBs_and_Photos/SW/SW_Public_LFRDB_LF2025.zip",
  min_year = 2000L,
  max_year = 2025L,
  min_tree_cover = 10,
  extract_year_floor = 2022L,
  crs = "EPSG:5070",
  raw_dir = "data/raw/lfrdb",
  script_path = "python/extract_lfrdb.py"
) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  plots_csv <- file.path(raw_dir, "sr_lfrdb_plots_raw.csv.gz")
  species_csv <- file.path(raw_dir, "sr_lfrdb_species_raw.csv.gz")

  if (!file.exists(plots_csv) || !file.exists(species_csv)) {
    accdb_files <- list.files(
      raw_dir,
      pattern = "SW_Public_LFRDB.*\\.accdb$",
      recursive = TRUE,
      full.names = TRUE
    )
    if (length(accdb_files) == 0L) {
      zip_path <- file.path(raw_dir, "SW_Public_LFRDB_LF2025.zip")
      if (!file.exists(zip_path)) {
        httr2::request(sw_url) |>
          httr2::req_retry(max_tries = 3) |>
          httr2::req_timeout(300) |>
          httr2::req_perform(path = zip_path)
      }
      utils::unzip(zip_path, exdir = file.path(raw_dir, "SW"))
      accdb_files <- list.files(
        raw_dir,
        pattern = "SW_Public_LFRDB.*\\.accdb$",
        recursive = TRUE,
        full.names = TRUE
      )
    }
    if (length(accdb_files) == 0L) {
      stop(
        "Could not locate SW Public LFRDB .accdb in ",
        raw_dir,
        call. = FALSE
      )
    }

    aoi_4326 <- sf::st_bbox(sf::st_transform(aoi, 4326))
    status <- system2(
      "uv",
      c(
        "run",
        "--with",
        "access-parser",
        "python3",
        script_path,
        "--accdb",
        accdb_files[[1]],
        "--out-plots",
        plots_csv,
        "--out-species",
        species_csv,
        "--xmin",
        sprintf("%.4f", aoi_4326[["xmin"]] - 0.1),
        "--xmax",
        sprintf("%.4f", aoi_4326[["xmax"]] + 0.1),
        "--ymin",
        sprintf("%.4f", aoi_4326[["ymin"]] - 0.1),
        "--ymax",
        sprintf("%.4f", aoi_4326[["ymax"]] + 0.1),
        "--min-year",
        as.character(as.integer(min_year)),
        "--max-year",
        as.character(as.integer(max_year))
      )
    )
    if (!identical(as.integer(status), 0L)) {
      stop("LFRDB Python extractor exited with status ", status, call. = FALSE)
    }
  }

  pl <- utils::read.csv(plots_csv, stringsAsFactors = FALSE)
  sp <- utils::read.csv(species_csv, stringsAsFactors = FALSE)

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
  if (nrow(pl) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  pts <- sf::st_as_sf(pl, coords = c("lon", "lat"), crs = 4326) |>
    sf::st_transform(crs) |>
    sf::st_filter(aoi)
  if (nrow(pts) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  # Strict MTBS post-observation burn filter (drop any plot burned in fire_year >= survey_year)
  if (!is.null(mtbs_perims) && nrow(mtbs_perims) > 0L) {
    mtbs_p <- sf::st_transform(mtbs_perims, crs)
    hits <- sf::st_intersects(pts, mtbs_p)
    burned_post <- vapply(
      seq_len(nrow(pts)),
      function(i) {
        h <- hits[[i]]
        if (length(h) == 0L) {
          return(FALSE)
        }
        any(mtbs_p$fire_year[h] >= as.integer(pts$obs_year[[i]]), na.rm = TRUE)
      },
      logical(1)
    )
    pts <- pts[!burned_post, , drop = FALSE]
  }
  if (nrow(pts) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  # Rescale access-parser 1e18 bug on sub-1% cover values (if reading older CSV)
  if ("cover_pct" %in% names(sp)) {
    sp$cover_pct <- as.numeric(sp$cover_pct)
    scaled_idx <- !is.na(sp$cover_pct) &
      sp$cover_pct >= 1e13 &
      sp$cover_pct < 1e18
    sp$cover_pct[scaled_idx] <- sp$cover_pct[scaled_idx] / 1e18
  }

  # Retain only complete multi-species releves (>= 2 total species rows) so
  # non-hits on forested plots represent true tree-species absences.
  sp_counts <- table(sp$event_id)
  releve_ids <- names(sp_counts)[sp_counts >= 2L]

  # Keep strictly true-tree records (lifeform == "T" or Gambel oak QUGA) and
  # exclude prostrate shrub Juniperus communis (JUCO6).
  lf_up <- toupper(trimws(as.character(sp$lifeform)))
  code_up <- toupper(trimws(as.character(sp$species_code)))
  sci_lo <- tolower(trimws(as.character(sp$scientific_name)))
  is_tree_rec <- (lf_up == "T" | code_up == "QUGA") &
    code_up != "JUCO6" &
    !grepl("^juniperus\\s+communis", sci_lo)

  # Keep strictly forested tree-species plots (>= min_tree_cover %)
  sp_sub <- sp[
    sp$event_id %in% pts$event_id & sp$event_id %in% releve_ids & is_tree_rec,
    ,
    drop = FALSE
  ] |>
    dplyr::mutate(presence = 1L) |>
    assign_tree_species_groups(group_defs)

  tree_cov_by_plot <- sp_sub |>
    dplyr::filter(
      !is.na(.data$group_id),
      !is.na(.data$cover_pct),
      .data$cover_pct > 0
    ) |>
    dplyr::group_by(.data$event_id) |>
    dplyr::summarise(
      sp_tree_cov_sum = pmin(
        sum(as.numeric(.data$cover_pct), na.rm = TRUE),
        100
      ),
      sp_tree_cov_max = max(as.numeric(.data$cover_pct), na.rm = TRUE),
      .groups = "drop"
    )

  pts <- pts |>
    dplyr::left_join(tree_cov_by_plot, by = "event_id") |>
    dplyr::mutate(
      eff_tree_cov = dplyr::coalesce(
        as.numeric(.data$cover_tree_pct),
        as.numeric(.data$sp_tree_cov_sum)
      )
    ) |>
    dplyr::filter(
      !is.na(.data$sp_tree_cov_max),
      !is.na(.data$eff_tree_cov),
      .data$eff_tree_cov >= as.numeric(min_tree_cover)
    )

  if (nrow(pts) == 0L) {
    return(list(plots = empty_plots, species = empty_species))
  }

  # Standardize schema: leave cover_tree_pct & canopy_height_m NA so LFRDB never
  # mixes ocular historical estimates into modern AIM LPI / FIA structure models.
  survey_yr <- as.integer(pts$obs_year)
  ext_yr <- ifelse(survey_yr < 2015L, as.integer(extract_year_floor), survey_yr)

  plots_out <- pts |>
    dplyr::transmute(
      plot_id = paste0("lfrdb:", as.character(.data$event_id)),
      source = "lfrdb",
      source_plot_id = as.character(.data$event_id),
      obs_date = as.Date(sprintf(
        "%04d-%02d-%02d",
        survey_yr,
        pmin(pmax(as.integer(.data$obs_month), 1L), 12L),
        pmin(pmax(as.integer(.data$obs_day), 1L), 28L)
      )),
      obs_year = as.integer(ext_yr),
      coord_precision = "exact",
      canopy_cover_pct = NA_real_,
      canopy_height_m = NA_real_,
      cover_tree_pct = NA_real_,
      cover_shrub_pct = NA_real_,
      cover_peren_grass_pct = NA_real_,
      cover_ann_grass_pct = NA_real_,
      cover_forb_pct = NA_real_,
      cover_bare_soil_pct = NA_real_
    )

  species_out <- sp_sub |>
    dplyr::filter(
      .data$event_id %in% plots_out$source_plot_id,
      !is.na(.data$group_id)
    ) |>
    dplyr::transmute(
      source = "lfrdb",
      source_plot_id = as.character(.data$event_id),
      species_code = as.character(.data$species_code),
      scientific_name = as.character(.data$scientific_name),
      presence = 1L,
      cover_pct = as.numeric(.data$cover_pct),
      basal_area_m2_ha = NA_real_
    )

  list(plots = plots_out, species = species_out)
}
