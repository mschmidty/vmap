#!/usr/bin/env Rscript
#' Offline Privacy-Safe FIA Raster Extraction Script for USFS FIA SDS (Pathway A)
#'
#' Designed to run 100% offline behind the USFS firewall using true FIA plot
#' coordinates (`EPSG:5070` or `EPSG:4326`) and aligned Milestone 2 + Step 6a
#' GeoTIFF predictor stacks supplied by the `vmap` team.
#'
#' Supported Static Rasters (`^static_.*\\.tif$` in `RASTER_DIR`):
#'   - `static_3dep_30m.tif`            (3DEP topo + HLI + 500 m focal)
#'   - `static_3dep_hydro_30m.tif`      (D8 TWI, HAND, valley depth, stream dist)
#'   - `static_prism800_30m.tif`        (800 m 30-yr normals + CWD/AET/PET)
#'   - `static_naip_texture_30m.tif`    (1.5 m NAIP crown-shadow texture)
#'   - `static_soilgrids_30m.tif`       (SoilGrids 0-5 cm)
#'   - `static_gedi_500m_on30m.tif`     (NASA GEDI L2A/L2B/L4B sens >= 0.95)
#'   - `static_pred_lidar_rh98_30m.tif` (Step 6a sharp 30 m LiDAR pre-model)
#'
#' Supported Annual Dynamic Rasters (matched strictly on `MEASYEAR`):
#'   - `landsat_4season_<YYYY>.tif`, `landsat_traj_<YYYY>.tif`,
#'     `sentinel1_<YYYY>.tif`, `sentinel2_<YYYY>.tif`,
#'     `prism_<YYYY>.tif`, `mtbs_<YYYY>.tif`,
#'     and optional `pred_lidar_rh98_<YYYY>.tif`
#'
#' Optional Behind-the-Firewall FIADB Summary Attachment:
#'   - If `VMAP_FIADB_SQLITE` is supplied (comma-separated SQLite paths for CO,
#'     NM, UT, WY) and `PLT_CN` is present in `FIA_INPUT_PATH`, this script
#'     automatically attaches `SEEDLING`, `P2VEG_SUBP_STRUCTURE`,
#'     `P2VEG_SUBPLOT_SPP`, and `INVASIVE_SUBPLOT_SPP` summaries keyed by
#'     `PLT_CN` before permanently stripping `PLT_CN` and all coordinates.
#'
#' Privacy & Disclosure-Avoidance Guarantees:
#' 1. Zero network / internet calls (strictly local disk reads).
#' 2. Drops all coordinates (`LAT`, `LON`, `ACTUAL_LAT`, `ACTUAL_LON`, `X`, `Y`,
#'    geometry) and all FIADB identifying keys (`PLT_CN`, `CN`, `PREV_PLT_CN`,
#'    `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`) before writing output.
#' 3. Replaces physical plot IDs and 50 km spatial CV blocks with randomly salted
#'    SHA-256 hashes (salt is generated in memory and never saved).
#' 4. Optionally rounds static topography (`elev_m` -> 10 m, `slope_deg` -> 1 deg,
#'    `hydro_hand_m` / `hydro_valley_depth_m` -> 1 m) to prevent DEM fingerprinting.
#'
#' Required R packages: sf, terra, dplyr, digest
#'   (plus arrow if writing .parquet; DBI + RSQLite only if attaching FIADB SQLite).
#'
#' Usage (edit paths below or pass via environment variables):
#'   Rscript sds_extract_template.R

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(digest)
})

# ==============================================================================
# 1. SDS ANALYST CONFIGURATION (edit paths for internal USFS environment)
# ==============================================================================

# Input FIA plot-visit table (one row per plot-visit, pre-aggregated with
# true coordinates + FIA response columns listed in technical_spec.md).
# Required columns:
#   STATECD, UNITCD, COUNTYCD, PLOT, MEASYEAR, ACTUAL_LON, ACTUAL_LAT
#   + FIA tree response columns (owngrpcd, ecoregion_l3, in_pilot_aoi,
#     canopy_cover_pct, canopy_height_m, total_tree_ba_m2_ha,
#     dominant_tree_group, pres_<10 alliances>, ba_<10 alliances>)
#   + Optional pre-aggregated SEEDLING / P2VEG / INVASIVE columns (or supply
#     VMAP_FIADB_SQLITE + PLT_CN below to aggregate them behind the firewall).
FIA_INPUT_PATH <- Sys.getenv("VMAP_FIA_INPUT", "fia_true_plots.csv")
FIA_INPUT_CRS <- 4326L # EPSG code of ACTUAL_LON / ACTUAL_LAT (4326 or 5070)

# Optional comma-separated paths to internal FIADB SQLite files (e.g. CO,NM,UT,WY)
# used solely to attach SEEDLING, P2VEG_SUBP_STRUCTURE, P2VEG_SUBPLOT_SPP, and
# INVASIVE_SUBPLOT_SPP summaries by PLT_CN before PLT_CN is dropped.
FIADB_SQLITE_PATHS <- trimws(strsplit(
  Sys.getenv("VMAP_FIADB_SQLITE", ""),
  ",",
  fixed = TRUE
)[[1]])
FIADB_SQLITE_PATHS <- FIADB_SQLITE_PATHS[nzchar(FIADB_SQLITE_PATHS)]

# Directory containing vmap-supplied aligned EPSG:5070 30 m GeoTIFF stacks
RASTER_DIR <- Sys.getenv("VMAP_RASTER_DIR", "vmap_rasters_5070")

# Output path for de-identified table (.parquet or .csv)
OUT_PATH <- Sys.getenv("VMAP_SDS_OUT", "vmap_fia_extracted.csv")

# Disclosure-avoidance settings (adjust per SDS disclosure review)
ROUND_TOPO <- TRUE # Round elev_m -> 10 m, slope_deg -> 1 deg, HAND -> 1 m
ROUND_SPECTRAL <- FALSE # Optional: round reflectance/index cols to 4 sig figs
DROP_LAT_LON <- TRUE # Never emit lat_deg / lon_deg
BLOCK_SIZE_M <- 50000 # 50 km spatial block size for anonymized CV blocking

# Merged 10-alliance Southern Rockies tree taxonomy (matches config/tree_species_groups.yml;
# prostrate shrubs JUCO6 / PRVI and chaparral shrub oaks explicitly excluded)
TREE_ALLIANCE_SPCD <- list(
  ponderosa_jeffrey_pine = c(122L, 116L, 112L, 135L),
  douglas_fir = c(202L, 201L),
  lodgepole_pine = c(108L),
  spruce_fir = c(93L, 96L, 92L, 19L),
  white_grand_fir = c(15L, 17L),
  high_elev_five_needle_pine = c(113L, 102L, 114L, 101L, 142L, 104L, 119L),
  pinyon_juniper = c(
    106L,
    133L,
    140L,
    134L,
    143L,
    66L,
    65L,
    69L,
    64L,
    63L,
    62L,
    59L,
    61L,
    58L
  ),
  aspen = c(746L),
  cottonwood_riparian = c(749L, 741L, 745L, 748L, 747L, 742L),
  western_oak = c(814L, 815L, 846L, 803L, 818L, 807L, 801L, 805L, 839L, 821L)
)

# Priority Western shrub groups (USDA PLANTS codes in P2VEG_SUBPLOT_SPP.VEG_SPCD)
SHRUB_GROUP_CODES <- list(
  artemisia = c(
    "ARTR2",
    "ARTRW8",
    "ARTRV",
    "ARTRT",
    "ARAR8",
    "ARNO4",
    "ARCA13",
    "ARFR4"
  ),
  quercus_shrub = c("QUGA", "QUTU2", "QUPA4", "QUHA3", "QUBE5", "QUTO2"),
  cercocarpus = c("CEMO2", "CELE3", "CEIN7"),
  purshia = c("PUTR2", "PUST", "PUMEM"),
  amelanchier = c("AMAL2", "AMUT"),
  prunus_virg = c("PRVI"),
  juniperus_comm = c("JUCO6"),
  salix = c("SALIX", "SADR", "SAEX", "SABE2", "SAMO2", "SASC", "SAWO", "SAPL2"),
  symphoricarpos = c("SYOR2", "SYAL", "SYRO"),
  ericameria_chryso = c("ERNA10", "CHVI8", "GUSA2")
)

# Priority Western noxious/invasive grasses & forbs (INVASIVE_SUBPLOT_SPP.VEG_SPCD)
INVASIVE_TARGET_CODES <- c(
  "BRTE",
  "TACA8",
  "CIAR4",
  "CRNU",
  "CIVU",
  "CEST8",
  "CEDI3",
  "EUES",
  "HAGL",
  "SAKA"
)

#' Aggregate FIADB SEEDLING, P2VEG, and INVASIVE summaries behind the firewall
#'
#' Joins strictly on internal `PLT_CN` across supplied FIADB SQLite databases.
#' Returned table is keyed by `PLT_CN` and immediately stripped before export.
summarize_fia_understory_and_seedlings <- function(db_paths, plt_cns) {
  if (
    !requireNamespace("DBI", quietly = TRUE) ||
      !requireNamespace("RSQLite", quietly = TRUE)
  ) {
    stop("DBI and RSQLite are required when VMAP_FIADB_SQLITE is set.")
  }
  cns_chr <- unique(as.character(plt_cns[!is.na(plt_cns)]))
  if (length(cns_chr) == 0L) {
    return(tibble::tibble(PLT_CN = character()))
  }

  seed_parts <- list()
  p2s_parts <- list()
  p2sp_parts <- list()
  inv_parts <- list()

  for (dbp in db_paths) {
    if (!file.exists(dbp)) {
      warning("Skipping missing FIADB SQLite file: ", dbp)
      next
    }
    con <- DBI::dbConnect(
      RSQLite::SQLite(),
      dbname = dbp,
      flags = RSQLite::SQLITE_RO
    )
    tbls <- DBI::dbListTables(con)
    cn_sql <- paste(sprintf("'%s'", gsub("'", "''", cns_chr)), collapse = ",")

    if ("SEEDLING" %in% tbls) {
      q <- sprintf(
        "SELECT CAST(PLT_CN AS TEXT) AS PLT_CN, SPCD, TPA_UNADJ FROM SEEDLING WHERE CAST(PLT_CN AS TEXT) IN (%s)",
        cn_sql
      )
      seed_parts[[dbp]] <- DBI::dbGetQuery(con, q)
    }
    if ("P2VEG_SUBP_STRUCTURE" %in% tbls) {
      q <- sprintf(
        "SELECT CAST(PLT_CN AS TEXT) AS PLT_CN, SUBP, GROWTH_HABIT_CD, LAYER, COVER_PCT FROM P2VEG_SUBP_STRUCTURE WHERE LAYER = 5 AND CAST(PLT_CN AS TEXT) IN (%s)",
        cn_sql
      )
      p2s_parts[[dbp]] <- DBI::dbGetQuery(con, q)
    }
    if ("P2VEG_SUBPLOT_SPP" %in% tbls) {
      q <- sprintf(
        "SELECT CAST(PLT_CN AS TEXT) AS PLT_CN, SUBP, VEG_SPCD, COVER_PCT FROM P2VEG_SUBPLOT_SPP WHERE CAST(PLT_CN AS TEXT) IN (%s)",
        cn_sql
      )
      p2sp_parts[[dbp]] <- DBI::dbGetQuery(con, q)
    }
    if ("INVASIVE_SUBPLOT_SPP" %in% tbls) {
      q <- sprintf(
        "SELECT CAST(PLT_CN AS TEXT) AS PLT_CN, SUBP, VEG_SPCD, COVER_PCT FROM INVASIVE_SUBPLOT_SPP WHERE CAST(PLT_CN AS TEXT) IN (%s)",
        cn_sql
      )
      inv_parts[[dbp]] <- DBI::dbGetQuery(con, q)
    }
    DBI::dbDisconnect(con)
  }

  out <- tibble::tibble(PLT_CN = cns_chr)

  # 1. SEEDLING regeneration TPA per active tree alliance
  seed_df <- dplyr::bind_rows(seed_parts)
  if (nrow(seed_df) > 0L) {
    seed_df$TPA_UNADJ <- suppressWarnings(as.numeric(seed_df$TPA_UNADJ))
    seed_df$TPA_UNADJ[is.na(seed_df$TPA_UNADJ)] <- 0
    tot_seed <- seed_df |>
      dplyr::group_by(.data$PLT_CN) |>
      dplyr::summarise(
        seedling_total_tpa = sum(.data$TPA_UNADJ, na.rm = TRUE),
        .groups = "drop"
      )
    out <- dplyr::left_join(out, tot_seed, by = "PLT_CN")
    out$seedling_total_tpa[is.na(out$seedling_total_tpa)] <- 0
    for (grp in names(TREE_ALLIANCE_SPCD)) {
      sub_s <- seed_df[
        seed_df$SPCD %in% TREE_ALLIANCE_SPCD[[grp]],
        ,
        drop = FALSE
      ]
      col_nm <- paste0("seedling_tpa_", grp)
      if (nrow(sub_s) > 0L) {
        agg <- sub_s |>
          dplyr::group_by(.data$PLT_CN) |>
          dplyr::summarise(
            val = sum(.data$TPA_UNADJ, na.rm = TRUE),
            .groups = "drop"
          )
        names(agg)[2L] <- col_nm
        out <- dplyr::left_join(out, agg, by = "PLT_CN")
      } else {
        out[[col_nm]] <- 0
      }
      out[[col_nm]][is.na(out[[col_nm]])] <- 0
    }
  }

  # 2. P2VEG_SUBP_STRUCTURE aerial functional group cover (LAYER == 5)
  p2s_df <- dplyr::bind_rows(p2s_parts)
  if (nrow(p2s_df) > 0L) {
    p2s_df$COVER_PCT <- suppressWarnings(as.numeric(p2s_df$COVER_PCT))
    n_subp <- p2s_df |>
      dplyr::distinct(.data$PLT_CN, .data$SUBP) |>
      dplyr::count(.data$PLT_CN, name = "n_subp_p2veg")
    out <- dplyr::left_join(out, n_subp, by = "PLT_CN")
    out$p2veg_sampled <- as.integer(
      !is.na(out$n_subp_p2veg) & out$n_subp_p2veg > 0L
    )

    habit_map <- list(
      p2veg_tree_cover_pct = c("TT", "NT"),
      p2veg_shrub_cover_pct = c("SH"),
      p2veg_forb_cover_pct = c("FB"),
      p2veg_graminoid_cover_pct = c("GR")
    )
    for (col_nm in names(habit_map)) {
      sub_h <- p2s_df[
        p2s_df$GROWTH_HABIT_CD %in% habit_map[[col_nm]],
        ,
        drop = FALSE
      ] |>
        dplyr::group_by(.data$PLT_CN, .data$SUBP) |>
        dplyr::summarise(
          sub_cov = pmin(sum(.data$COVER_PCT, na.rm = TRUE), 100),
          .groups = "drop"
        ) |>
        dplyr::group_by(.data$PLT_CN) |>
        dplyr::summarise(
          sum_cov = sum(.data$sub_cov, na.rm = TRUE),
          .groups = "drop"
        )
      out <- dplyr::left_join(out, sub_h, by = "PLT_CN")
      out[[col_nm]] <- ifelse(
        out$p2veg_sampled == 1L,
        ifelse(is.na(out$sum_cov), 0, out$sum_cov / out$n_subp_p2veg),
        NA_real_
      )
      out$sum_cov <- NULL
    }
    out$n_subp_p2veg <- NULL
  }

  # 3. P2VEG_SUBPLOT_SPP shrub-group foliar cover (%)
  p2sp_df <- dplyr::bind_rows(p2sp_parts)
  if (nrow(p2sp_df) > 0L) {
    p2sp_df$COVER_PCT <- suppressWarnings(as.numeric(p2sp_df$COVER_PCT))
    p2sp_df$VEG_SPCD <- toupper(trimws(as.character(p2sp_df$VEG_SPCD)))
    n_sp <- p2sp_df |>
      dplyr::distinct(.data$PLT_CN, .data$SUBP) |>
      dplyr::count(.data$PLT_CN, name = "n_subp_sp")
    out <- dplyr::left_join(out, n_sp, by = "PLT_CN")
    for (sg in names(SHRUB_GROUP_CODES)) {
      col_nm <- paste0("p2veg_shrub_cov_", sg)
      sub_sg <- p2sp_df[
        p2sp_df$VEG_SPCD %in% SHRUB_GROUP_CODES[[sg]],
        ,
        drop = FALSE
      ] |>
        dplyr::group_by(.data$PLT_CN, .data$SUBP) |>
        dplyr::summarise(
          sub_cov = pmin(sum(.data$COVER_PCT, na.rm = TRUE), 100),
          .groups = "drop"
        ) |>
        dplyr::group_by(.data$PLT_CN) |>
        dplyr::summarise(
          sum_cov = sum(.data$sub_cov, na.rm = TRUE),
          .groups = "drop"
        )
      out <- dplyr::left_join(out, sub_sg, by = "PLT_CN")
      out[[col_nm]] <- ifelse(
        !is.na(out$n_subp_sp) & out$n_subp_sp > 0L,
        ifelse(is.na(out$sum_cov), 0, out$sum_cov / out$n_subp_sp),
        NA_real_
      )
      out$sum_cov <- NULL
    }
    out$n_subp_sp <- NULL
  }

  # 4. INVASIVE_SUBPLOT_SPP priority noxious/invasive cover (%)
  inv_df <- dplyr::bind_rows(inv_parts)
  if (nrow(inv_df) > 0L) {
    inv_df$COVER_PCT <- suppressWarnings(as.numeric(inv_df$COVER_PCT))
    inv_df$VEG_SPCD <- toupper(trimws(as.character(inv_df$VEG_SPCD)))
    n_inv <- inv_df |>
      dplyr::distinct(.data$PLT_CN, .data$SUBP) |>
      dplyr::count(.data$PLT_CN, name = "n_subp_inv")
    out <- dplyr::left_join(out, n_inv, by = "PLT_CN")
    out$inv_sampled <- as.integer(!is.na(out$n_subp_inv) & out$n_subp_inv > 0L)

    tot_inv <- inv_df |>
      dplyr::group_by(.data$PLT_CN, .data$SUBP) |>
      dplyr::summarise(
        sub_cov = pmin(sum(.data$COVER_PCT, na.rm = TRUE), 100),
        .groups = "drop"
      ) |>
      dplyr::group_by(.data$PLT_CN) |>
      dplyr::summarise(
        sum_cov = sum(.data$sub_cov, na.rm = TRUE),
        .groups = "drop"
      )
    out <- dplyr::left_join(out, tot_inv, by = "PLT_CN")
    out$inv_total_cover_pct <- ifelse(
      out$inv_sampled == 1L,
      ifelse(is.na(out$sum_cov), 0, out$sum_cov / out$n_subp_inv),
      NA_real_
    )
    out$sum_cov <- NULL

    for (sp in INVASIVE_TARGET_CODES) {
      col_nm <- paste0("inv_cov_", tolower(sp))
      sub_i <- inv_df[inv_df$VEG_SPCD == sp, , drop = FALSE] |>
        dplyr::group_by(.data$PLT_CN) |>
        dplyr::summarise(
          sum_cov = sum(.data$COVER_PCT, na.rm = TRUE),
          .groups = "drop"
        )
      out <- dplyr::left_join(out, sub_i, by = "PLT_CN")
      out[[col_nm]] <- ifelse(
        out$inv_sampled == 1L,
        ifelse(is.na(out$sum_cov), 0, pmin(out$sum_cov / out$n_subp_inv, 100)),
        NA_real_
      )
      out$sum_cov <- NULL
    }
    out$n_subp_inv <- NULL
  }

  out
}

# ==============================================================================
# 2. LOAD TRUE FIA PLOTS & PROJECT TO CANONICAL EPSG:5070
# ==============================================================================

message("[1/5] Reading internal FIA plot-visit table: ", FIA_INPUT_PATH)
fia_raw <- utils::read.csv(FIA_INPUT_PATH, stringsAsFactors = FALSE)

req_cols <- c(
  "STATECD",
  "UNITCD",
  "COUNTYCD",
  "PLOT",
  "MEASYEAR",
  "ACTUAL_LON",
  "ACTUAL_LAT"
)
missing_req <- setdiff(req_cols, names(fia_raw))
if (length(missing_req) > 0L) {
  stop("Missing required columns: ", paste(missing_req, collapse = ", "))
}

if (length(FIADB_SQLITE_PATHS) > 0L && "PLT_CN" %in% names(fia_raw)) {
  message(
    "  -> Aggregating SEEDLING / P2VEG / INVASIVE summaries from FIADB SQLite..."
  )
  fia_raw$PLT_CN <- as.character(fia_raw$PLT_CN)
  extra_veg <- summarize_fia_understory_and_seedlings(
    db_paths = FIADB_SQLITE_PATHS,
    plt_cns = fia_raw$PLT_CN
  )
  new_cols <- setdiff(names(extra_veg), names(fia_raw))
  if (length(new_cols) > 0L) {
    fia_raw <- dplyr::left_join(
      fia_raw,
      extra_veg[, c("PLT_CN", new_cols), drop = FALSE],
      by = "PLT_CN"
    )
  }
}

fia_sf <- sf::st_as_sf(
  fia_raw,
  coords = c("ACTUAL_LON", "ACTUAL_LAT"),
  crs = FIA_INPUT_CRS,
  remove = TRUE
) |>
  sf::st_transform("EPSG:5070")

coords_5070 <- sf::st_coordinates(fia_sf)
fia_sf$.row_id <- seq_len(nrow(fia_sf))

# ==============================================================================
# 3. EXTRACT STATIC RASTERS (ALL PLOTS — MILESTONE 2 + STEP 6a)
# ==============================================================================

message("[2/5] Extracting static EPSG:5070 rasters from: ", RASTER_DIR)
static_files <- sort(list.files(
  RASTER_DIR,
  pattern = "^static_.*\\.tif$",
  full.names = TRUE
))

extracted_parts <- list()
pts_vect <- terra::vect(fia_sf)

for (sf_path in static_files) {
  message("  -> ", basename(sf_path))
  r <- terra::rast(sf_path)
  ex <- terra::extract(r, pts_vect, ID = FALSE)
  ex$.row_id <- fia_sf$.row_id
  extracted_parts[[basename(sf_path)]] <- ex
}

# ==============================================================================
# 4. EXTRACT ANNUAL DYNAMIC RASTERS (STRICTLY MATCHED TO MEASYEAR)
# ==============================================================================

message("[3/5] Extracting annual dynamic rasters matched strictly to MEASYEAR")
dynamic_prefixes <- c(
  "landsat_4season",
  "landsat_traj",
  "sentinel1",
  "sentinel2",
  "prism",
  "mtbs",
  "pred_lidar_rh98"
)
years <- sort(unique(as.integer(fia_sf$MEASYEAR)))

for (pref in dynamic_prefixes) {
  yr_dfs <- list()
  for (yr in years) {
    fpath <- file.path(RASTER_DIR, sprintf("%s_%04d.tif", pref, yr))
    if (!file.exists(fpath)) {
      next
    }
    idx <- which(as.integer(fia_sf$MEASYEAR) == yr)
    if (length(idx) == 0L) {
      next
    }
    message("  -> ", basename(fpath), " (n = ", length(idx), ")")
    r <- terra::rast(fpath)
    ex <- terra::extract(r, pts_vect[idx], ID = FALSE)
    ex$.row_id <- fia_sf$.row_id[idx]
    yr_dfs[[as.character(yr)]] <- ex
  }
  if (length(yr_dfs) > 0L) {
    # If both static_pred_lidar_rh98_30m.tif and annual pred_lidar_rh98_<YYYY>.tif
    # exist, prefer the causal observation-year dynamic raster.
    if (identical(pref, "pred_lidar_rh98")) {
      extracted_parts <- extracted_parts[
        !grepl("pred_lidar_rh98", names(extracted_parts), fixed = TRUE)
      ]
    }
    extracted_parts[[pref]] <- dplyr::bind_rows(yr_dfs)
  }
}

# ==============================================================================
# 5. ANONYMIZE, STRIP ALL IDENTIFIERS/COORDINATES, AND WRITE SAFE OUTPUT
# ==============================================================================

message(
  "[4/5] Anonymizing plot IDs & 50 km CV blocks and stripping all PII/coords"
)

# Ephemeral in-memory random salt (discarded when R exits)
session_salt <- paste0(
  sample(c(letters, LETTERS, 0:9), 32L, replace = TRUE),
  collapse = ""
)
hash_vec <- function(x) {
  vapply(
    paste0(session_salt, "|", x),
    function(s) {
      substr(digest::digest(s, algo = "sha256", serialize = FALSE), 1L, 16L)
    },
    character(1),
    USE.NAMES = FALSE
  )
}

phys_key <- paste(
  fia_sf$STATECD,
  fia_sf$UNITCD,
  fia_sf$COUNTYCD,
  fia_sf$PLOT,
  sep = "_"
)
block_key <- paste(
  floor(coords_5070[, 1] / BLOCK_SIZE_M),
  floor(coords_5070[, 2] / BLOCK_SIZE_M),
  sep = "_"
)

out_df <- sf::st_drop_geometry(fia_sf) |>
  dplyr::mutate(
    anon_plot_id = paste0("fia_", hash_vec(phys_key)),
    anon_block_50km = paste0("blk_", hash_vec(block_key)),
    obs_year = as.integer(.data$MEASYEAR)
  )

for (part in extracted_parts) {
  out_df <- dplyr::left_join(out_df, part, by = ".row_id")
}

# Disclosure-avoidance rounding on static DEM topography & hydrology (optional)
if (isTRUE(ROUND_TOPO)) {
  if ("elev_m" %in% names(out_df)) {
    out_df$elev_m <- round(out_df$elev_m / 10) * 10
  }
  if ("slope_deg" %in% names(out_df)) {
    out_df$slope_deg <- round(out_df$slope_deg, 0)
  }
  for (hc in c("hydro_hand_m", "hydro_valley_depth_m")) {
    if (hc %in% names(out_df)) {
      out_df[[hc]] <- round(out_df[[hc]], 0)
    }
  }
}

if (isTRUE(ROUND_SPECTRAL)) {
  spec_cols <- grep("^(ls_|s1_|s2_|naip_)", names(out_df), value = TRUE)
  for (sc in spec_cols) {
    if (is.numeric(out_df[[sc]])) {
      out_df[[sc]] <- signif(out_df[[sc]], 4L)
    }
  }
}

# Explicitly strip EVERY identifying or spatial column before export
drop_cols <- intersect(
  c(
    ".row_id",
    "PLT_CN",
    "CN",
    "PREV_PLT_CN",
    "STATECD",
    "UNITCD",
    "COUNTYCD",
    "PLOT",
    "MEASYEAR",
    "LAT",
    "LON",
    "ACTUAL_LAT",
    "ACTUAL_LON",
    "X",
    "Y",
    if (isTRUE(DROP_LAT_LON)) c("lat_deg", "lon_deg")
  ),
  names(out_df)
)
out_df <- out_df[, setdiff(names(out_df), drop_cols), drop = FALSE]

# Final safety assertion: zero coordinate or CN columns remain
forbidden <- grep(
  "(^|_)(lat|lon|coord|plt_cn|countycd|unitcd|plot$|statecd)($|_)",
  tolower(names(out_df)),
  value = TRUE
)
if (length(forbidden) > 0L) {
  stop(
    "Safety check failed! Potentially identifying columns present: ",
    paste(forbidden, collapse = ", ")
  )
}

message(
  "[5/5] Writing privacy-safe extracted table (",
  nrow(out_df),
  " rows x ",
  ncol(out_df),
  " cols) -> ",
  OUT_PATH
)

if (grepl("\\.parquet$", OUT_PATH, ignore.case = TRUE)) {
  arrow::write_parquet(out_df, OUT_PATH)
} else {
  utils::write.csv(out_df, OUT_PATH, row.names = FALSE)
}
message("Done. Ready for SDS disclosure review.")
