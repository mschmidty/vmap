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

    plot_fields <- DBI::dbListFields(con, "PLOT")
    cond_fields <- DBI::dbListFields(con, "COND")
    elev_expr <- if ("ELEV" %in% plot_fields) "ELEV" else "NULL AS ELEV"

    plots_sql <- sprintf(
      "
      SELECT
        CAST(CN AS TEXT) AS plt_cn,
        STATECD, UNITCD, COUNTYCD, PLOT,
        MEASYEAR, MEASMON, MEASDAY,
        PLOT_STATUS_CD,
        %s,
        LAT, LON
      FROM PLOT
      WHERE PLOT_STATUS_CD IN (1, 2)
        AND MEASYEAR >= ?
        AND LAT BETWEEN ? AND ?
        AND LON BETWEEN ? AND ?
      ",
      elev_expr
    )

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

    own_expr <- if ("OWNGRPCD" %in% cond_fields) {
      "c.OWNGRPCD"
    } else {
      "NULL AS OWNGRPCD"
    }
    slope_expr <- if ("SLOPE" %in% cond_fields) "c.SLOPE" else "NULL AS SLOPE"
    aspect_expr <- if ("ASPECT" %in% cond_fields) {
      "c.ASPECT"
    } else {
      "NULL AS ASPECT"
    }

    cond_sql <- sprintf(
      "
      SELECT
        CAST(c.PLT_CN AS TEXT) AS plt_cn,
        c.COND_STATUS_CD,
        c.CONDPROP_UNADJ,
        c.LIVE_CANOPY_CVR_PCT,
        %s,
        %s,
        %s
      FROM COND c
      INNER JOIN PLOT p ON p.CN = c.PLT_CN
      WHERE p.PLOT_STATUS_CD IN (1, 2)
        AND p.MEASYEAR >= ?
        AND p.LAT BETWEEN ? AND ?
        AND p.LON BETWEEN ? AND ?
      ",
      own_expr,
      slope_expr,
      aspect_expr
    )

    cond_raw <- DBI::dbGetQuery(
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

    cond_df <- if (nrow(cond_raw) > 0L) {
      cond_raw |>
        dplyr::mutate(
          w = dplyr::coalesce(as.numeric(.data$CONDPROP_UNADJ), 0.0),
          slope_deg_i = ifelse(
            !is.na(.data$SLOPE),
            atan(as.numeric(.data$SLOPE) / 100) * 180 / pi,
            NA_real_
          ),
          aspect_rad_i = as.numeric(.data$ASPECT) * pi / 180,
          north_i = dplyr::case_when(
            is.na(.data$SLOPE) | is.na(.data$ASPECT) ~ NA_real_,
            .data$SLOPE <= 0 | .data$ASPECT <= 0 ~ 0.0,
            TRUE ~ cos(.data$aspect_rad_i)
          ),
          east_i = dplyr::case_when(
            is.na(.data$SLOPE) | is.na(.data$ASPECT) ~ NA_real_,
            .data$SLOPE <= 0 | .data$ASPECT <= 0 ~ 0.0,
            TRUE ~ sin(.data$aspect_rad_i)
          )
        ) |>
        dplyr::group_by(dplyr::across(dplyr::all_of("plt_cn"))) |>
        dplyr::summarise(
          cover_tree_pct = if (any(!is.na(.data$LIVE_CANOPY_CVR_PCT))) {
            w_tot <- sum(.data$w, na.rm = TRUE)
            if (w_tot > 0) {
              sum(
                dplyr::coalesce(as.numeric(.data$LIVE_CANOPY_CVR_PCT), 0.0) *
                  .data$w,
                na.rm = TRUE
              ) /
                w_tot
            } else {
              NA_real_
            }
          } else if (!any(.data$COND_STATUS_CD == 1L, na.rm = TRUE)) {
            0.0
          } else {
            NA_real_
          },
          owngrpcd = {
            ord <- order(
              -(.data$w),
              -(as.integer(.data$COND_STATUS_CD == 1L)),
              na.last = TRUE
            )
            as.integer(.data$OWNGRPCD[ord[[1]]])
          },
          plot_slope_deg = {
            ok <- !is.na(.data$slope_deg_i) & .data$w > 0
            if (any(ok)) {
              stats::weighted.mean(.data$slope_deg_i[ok], .data$w[ok])
            } else {
              NA_real_
            }
          },
          plot_northness = {
            ok <- !is.na(.data$north_i) & .data$w > 0
            if (any(ok)) {
              stats::weighted.mean(.data$north_i[ok], .data$w[ok])
            } else {
              NA_real_
            }
          },
          plot_eastness = {
            ok <- !is.na(.data$east_i) & .data$w > 0
            if (any(ok)) {
              stats::weighted.mean(.data$east_i[ok], .data$w[ok])
            } else {
              NA_real_
            }
          },
          .groups = "drop"
        )
    } else {
      tibble::tibble(
        plt_cn = character(),
        cover_tree_pct = numeric(),
        owngrpcd = integer(),
        plot_slope_deg = numeric(),
        plot_northness = numeric(),
        plot_eastness = numeric()
      )
    }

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
      ref_fields <- DBI::dbListFields(con, "REF_SPECIES")
      wgrp_expr <- if ("W_SPGRPCD" %in% ref_fields) {
        "W_SPGRPCD"
      } else {
        "NULL AS W_SPGRPCD"
      }
      DBI::dbGetQuery(
        con,
        sprintf(
          "SELECT SPCD, SPECIES_SYMBOL, GENUS, SPECIES, %s FROM REF_SPECIES",
          wgrp_expr
        )
      )
    } else {
      data.frame(
        SPCD = integer(),
        SPECIES_SYMBOL = character(),
        GENUS = character(),
        SPECIES = character(),
        W_SPGRPCD = integer(),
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
        basal_area_m2_ha = .data$basal_area_m2_ha,
        fia_w_spgrpcd = as.integer(.data$W_SPGRPCD)
      )

    # Regenerating stands with LIVE_CANOPY_CVR_PCT >= 10% and zero live TREE BA:
    # populate presence and relative seedling stem share from SEEDLING so they
    # receive their regenerating dominant group instead of "non_forest".
    if ("SEEDLING" %in% DBI::dbListTables(con)) {
      regen_cns <- cond_df$plt_cn[
        !is.na(cond_df$cover_tree_pct) &
          cond_df$cover_tree_pct >= 10.0 &
          !(cond_df$plt_cn %in% unique(sp_df$source_plot_id))
      ]
      if (length(regen_cns) > 0L) {
        seed_sql <- "
          SELECT
            CAST(s.PLT_CN AS TEXT) AS plt_cn,
            s.SPCD,
            s.TPA_UNADJ
          FROM SEEDLING s
          INNER JOIN PLOT p ON p.CN = s.PLT_CN
          WHERE p.PLOT_STATUS_CD IN (1, 2)
            AND p.MEASYEAR >= ?
            AND p.LAT BETWEEN ? AND ?
            AND p.LON BETWEEN ? AND ?
            AND s.TPA_UNADJ > 0
        "
        seed_raw <- DBI::dbGetQuery(
          con,
          seed_sql,
          params = list(
            as.integer(min_year),
            bbox_4326[["ymin"]],
            bbox_4326[["ymax"]],
            bbox_4326[["xmin"]],
            bbox_4326[["xmax"]]
          )
        )
        seed_sub <- seed_raw[
          seed_raw$plt_cn %in% regen_cns & !is.na(seed_raw$SPCD),
          ,
          drop = FALSE
        ]
        if (nrow(seed_sub) > 0L) {
          seed_df <- seed_sub |>
            dplyr::group_by(dplyr::across(dplyr::all_of(c(
              "plt_cn",
              "SPCD"
            )))) |>
            dplyr::summarise(
              tpa_sum = sum(as.numeric(.data$TPA_UNADJ), na.rm = TRUE),
              .groups = "drop"
            ) |>
            dplyr::group_by(dplyr::across(dplyr::all_of("plt_cn"))) |>
            dplyr::mutate(
              rel_stem_pct = pmin(
                100.0,
                pmax(0.01, 100.0 * .data$tpa_sum / sum(.data$tpa_sum))
              )
            ) |>
            dplyr::ungroup() |>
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
              cover_pct = .data$rel_stem_pct,
              basal_area_m2_ha = 0.0,
              fia_w_spgrpcd = as.integer(.data$W_SPGRPCD)
            )
          sp_df <- dplyr::bind_rows(sp_df, seed_df)
        }
      }
    }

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
        owngrpcd = as.integer(.data$owngrpcd),
        plot_elev_m = as.numeric(.data$ELEV) * 0.3048,
        plot_slope_deg = as.numeric(.data$plot_slope_deg),
        plot_northness = as.numeric(.data$plot_northness),
        plot_eastness = as.numeric(.data$plot_eastness),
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
        basal_area_m2_ha = numeric(),
        fia_w_spgrpcd = integer()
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
