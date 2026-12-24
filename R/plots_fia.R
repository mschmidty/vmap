#' Download public USFS FIA DataMart state SQLite databases
#'
#' Downloads and extracts `SQLite_FIADB_<STATE>.db` into `raw_dir` (git-ignored)
#' for any requested state not already cached on disk. Removes the `.zip`
#' archive after extraction to avoid duplicating disk usage.
#'
#' @param states Character vector of 2-letter US state abbreviations
#'   (e.g. `c("CO", "WY", "NM")`).
#' @param raw_dir Character local directory for staged FIA `.db` files.
#'   Defaults to `"data/raw/fia"`.
#' @param datamart_base Character FIA DataMart Databases base URL.
#'
#' @return Named character vector of local SQLite `.db` file paths.
download_fia_sqlite <- function(
  states,
  raw_dir = "data/raw/fia",
  datamart_base = "https://apps.fs.usda.gov/fia/datamart/Databases"
) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  states <- toupper(unique(states))

  paths <- purrr::map_chr(states, function(st) {
    db_path <- file.path(raw_dir, sprintf("SQLite_FIADB_%s.db", st))
    if (file.exists(db_path)) {
      return(db_path)
    }

    zip_path <- file.path(raw_dir, sprintf("SQLite_FIADB_%s.zip", st))
    url <- sprintf("%s/SQLite_FIADB_%s.zip", datamart_base, st)

    on.exit(unlink(zip_path), add = TRUE)
    httr2::request(url) |>
      httr2::req_retry(max_tries = 3) |>
      httr2::req_timeout(600) |>
      httr2::req_perform(path = zip_path)

    extracted <- utils::unzip(zip_path, exdir = raw_dir)
    db_found <- grep("\\.db$", extracted, value = TRUE, ignore.case = TRUE)
    if (length(db_found) == 0L) {
      stop("No .db file found inside ", basename(zip_path), call. = FALSE)
    }
    if (
      normalizePath(db_found[[1]], mustWork = FALSE) !=
        normalizePath(db_path, mustWork = FALSE)
    ) {
      file.rename(db_found[[1]], db_path)
    }
    db_path
  })

  stats::setNames(paths, states)
}

#' Extract and standardize FIA plots and species basal area from SQLite DBs
#'
#' Queries `PLOT`, `COND`, `TREE`, and `REF_SPECIES` from public FIA SQLite
#' databases inside the `aoi` bounding box, converts heights (`ft -> m`,
#' `* 0.3048`) and live tree basal area (`ft^2/ac -> m^2/ha`, `* 0.229568`),
#' flags coordinates as `"fuzzed"`, transforms to `crs` (`EPSG:5070`, meters),
#' and clips strictly to `aoi`.
#'
#' @param db_paths Character vector of local FIA SQLite `.db` paths.
#' @param aoi An `sf` polygon AOI in `crs`.
#' @param min_year Integer minimum `MEASYEAR` to retain. Defaults to `2010L`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#' @param ft2_ac_to_m2_ha Numeric conversion factor from `ft^2/ac` to `m^2/ha`.
#'   Defaults to `0.229568`.
#'
#' @return A list with `plots` (`sf` in `crs`) and `species` (tibble with
#'   USDA PLANTS `species_code`, `presence`, and `basal_area_m2_ha`).
extract_fia_sqlite <- function(
  db_paths,
  aoi,
  min_year = 2010L,
  crs = "EPSG:5070",
  ft2_ac_to_m2_ha = 0.229568
) {
  bbox_4326 <- aoi |>
    sf::st_transform(4326) |>
    sf::st_bbox()

  per_db <- purrr::map(db_paths, function(db_path) {
    con <- DBI::dbConnect(
      RSQLite::SQLite(),
      db_path,
      flags = RSQLite::SQLITE_RO
    )
    on.exit(DBI::dbDisconnect(con), add = TRUE)

    plots_sql <- "
      SELECT
        CAST(CN AS TEXT) AS plt_cn,
        STATECD, UNITCD, COUNTYCD, PLOT,
        MEASYEAR, MEASMON, MEASDAY,
        PLOT_STATUS_CD,
        LAT, LON
      FROM PLOT
      WHERE PLOT_STATUS_CD IN (1, 2)
        AND MEASYEAR >= ?
        AND LAT BETWEEN ? AND ?
        AND LON BETWEEN ? AND ?
    "

    plots_raw <- DBI::dbGetQuery(
      con,
      plots_sql,
      params = list(
        as.integer(min_year),
        bbox_4326[["ymin"]],
        bbox_4326[["ymax"]],
        bbox_4326[["xmin"]],
        bbox_4326[["xmax"]]
      )
    )

    if (nrow(plots_raw) == 0L) {
      return(list(plots = NULL, species = NULL))
    }

    cond_sql <- "
      SELECT
        CAST(c.PLT_CN AS TEXT) AS plt_cn,
        CASE
          WHEN COUNT(c.LIVE_CANOPY_CVR_PCT) > 0
            THEN SUM(COALESCE(c.LIVE_CANOPY_CVR_PCT, 0.0) * c.CONDPROP_UNADJ) /
                 NULLIF(SUM(c.CONDPROP_UNADJ), 0.0)
          WHEN MAX(CASE WHEN c.COND_STATUS_CD = 1 THEN 1 ELSE 0 END) = 0
            THEN 0.0
          ELSE NULL
        END AS cover_tree_pct
      FROM COND c
      INNER JOIN PLOT p ON p.CN = c.PLT_CN
      WHERE p.PLOT_STATUS_CD IN (1, 2)
        AND p.MEASYEAR >= ?
        AND p.LAT BETWEEN ? AND ?
        AND p.LON BETWEEN ? AND ?
      GROUP BY c.PLT_CN
    "

    cond_df <- DBI::dbGetQuery(
      con,
      cond_sql,
      params = list(
        as.integer(min_year),
        bbox_4326[["ymin"]],
        bbox_4326[["ymax"]],
        bbox_4326[["xmin"]],
        bbox_4326[["xmax"]]
      )
    )

    tree_sql <- "
      SELECT
        CAST(t.PLT_CN AS TEXT) AS plt_cn,
        t.SPCD,
        t.HT,
        t.DIA,
        t.TPA_UNADJ
      FROM TREE t
      INNER JOIN PLOT p ON p.CN = t.PLT_CN
      WHERE p.PLOT_STATUS_CD IN (1, 2)
        AND p.MEASYEAR >= ?
        AND p.LAT BETWEEN ? AND ?
        AND p.LON BETWEEN ? AND ?
        AND t.STATUSCD = 1
        AND t.TPA_UNADJ > 0
    "

    tree_df <- DBI::dbGetQuery(
      con,
      tree_sql,
      params = list(
        as.integer(min_year),
        bbox_4326[["ymin"]],
        bbox_4326[["ymax"]],
        bbox_4326[["xmin"]],
        bbox_4326[["xmax"]]
      )
    )

    ref_sp <- if ("REF_SPECIES" %in% DBI::dbListTables(con)) {
      DBI::dbGetQuery(
        con,
        "SELECT SPCD, SPECIES_SYMBOL, GENUS, SPECIES FROM REF_SPECIES"
      )
    } else {
      data.frame(
        SPCD = integer(),
        SPECIES_SYMBOL = character(),
        GENUS = character(),
        SPECIES = character(),
        stringsAsFactors = FALSE
      )
    }

    # Plot-level 95th-percentile live tree canopy height (ft -> m)
    hgt_df <- tree_df |>
      dplyr::filter(!is.na(.data$HT), .data$HT > 0) |>
      dplyr::group_by(dplyr::across(dplyr::all_of("plt_cn"))) |>
      dplyr::summarise(
        canopy_height_m = unname(stats::quantile(
          .data$HT,
          0.95,
          na.rm = TRUE
        )) *
          0.3048,
        .groups = "drop"
      )

    # Per-species live basal area: 0.005454154 * DIA^2 * TPA_UNADJ (ft2/ac -> m2/ha)
    sp_df <- tree_df |>
      dplyr::filter(!is.na(.data$SPCD), !is.na(.data$DIA), .data$DIA > 0) |>
      dplyr::mutate(
        ba_m2_ha = 0.005454154 *
          (.data$DIA^2) *
          .data$TPA_UNADJ *
          ft2_ac_to_m2_ha
      ) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c("plt_cn", "SPCD")))) |>
      dplyr::summarise(
        basal_area_m2_ha = sum(.data$ba_m2_ha, na.rm = TRUE),
        .groups = "drop"
      ) |>
      dplyr::left_join(ref_sp, by = "SPCD") |>
      dplyr::transmute(
        source = "fia",
        source_plot_id = .data$plt_cn,
        species_code = dplyr::coalesce(
          as.character(.data$SPECIES_SYMBOL),
          paste0("FIA_", .data$SPCD)
        ),
        scientific_name = ifelse(
          !is.na(.data$GENUS) & !is.na(.data$SPECIES),
          paste(.data$GENUS, .data$SPECIES),
          NA_character_
        ),
        presence = 1L,
        cover_pct = NA_real_,
        basal_area_m2_ha = .data$basal_area_m2_ha
      )

    mon <- ifelse(is.na(plots_raw$MEASMON), 7L, as.integer(plots_raw$MEASMON))
    day <- ifelse(is.na(plots_raw$MEASDAY), 15L, as.integer(plots_raw$MEASDAY))
    obs_date <- as.Date(sprintf(
      "%04d-%02d-%02d",
      as.integer(plots_raw$MEASYEAR),
      mon,
      day
    ))

    plots_std <- plots_raw |>
      dplyr::left_join(cond_df, by = "plt_cn") |>
      dplyr::left_join(hgt_df, by = "plt_cn") |>
      dplyr::transmute(
        plot_id = paste(
          "fia",
          .data$STATECD,
          .data$UNITCD,
          .data$COUNTYCD,
          .data$PLOT,
          sep = ":"
        ),
        source = "fia",
        source_plot_id = .data$plt_cn,
        obs_date = obs_date,
        obs_year = as.integer(.data$MEASYEAR),
        coord_precision = "fuzzed",
        canopy_cover_pct = as.numeric(.data$cover_tree_pct),
        canopy_height_m = as.numeric(.data$canopy_height_m),
        cover_tree_pct = as.numeric(.data$cover_tree_pct),
        cover_shrub_pct = NA_real_,
        cover_peren_grass_pct = NA_real_,
        cover_ann_grass_pct = NA_real_,
        cover_forb_pct = NA_real_,
        cover_bare_soil_pct = NA_real_,
        .lon = as.numeric(.data$LON),
        .lat = as.numeric(.data$LAT)
      )

    list(plots = plots_std, species = sp_df)
  })

  all_plots <- purrr::map(per_db, "plots")
  all_species <- purrr::map(per_db, "species")

  plots_bound <- dplyr::bind_rows(all_plots)
  if (nrow(plots_bound) == 0L) {
    return(list(
      plots = sf::st_sf(
        parse_aim_plots(data.frame()),
        geometry = sf::st_sfc(crs = crs)
      ),
      species = tibble::tibble(
        source = character(),
        source_plot_id = character(),
        species_code = character(),
        scientific_name = character(),
        presence = integer(),
        cover_pct = numeric(),
        basal_area_m2_ha = numeric()
      )
    ))
  }

  plots_sf <- plots_bound |>
    sf::st_as_sf(coords = c(".lon", ".lat"), crs = 4326) |>
    sf::st_transform(crs) |>
    sf::st_filter(aoi)

  species_tbl <- dplyr::bind_rows(all_species) |>
    dplyr::filter(.data$source_plot_id %in% plots_sf$source_plot_id)

  list(plots = plots_sf, species = species_tbl)
}
