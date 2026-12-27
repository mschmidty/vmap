#!/usr/bin/env Rscript
#' Offline Privacy-Safe FIA Raster Extraction Script for USFS FIA SDS (Pathway A)
#'
#' Designed to run 100% offline behind the USFS firewall using true FIA plot
#' coordinates (`EPSG:5070` or `EPSG:4326`) and aligned GeoTIFF predictor stacks
#' supplied by the `vmap` team.
#'
#' Privacy & Disclosure-Avoidance Guarantees:
#' 1. Zero network / internet calls (strictly local disk reads).
#' 2. Drops all coordinates (`LAT`, `LON`, `X`, `Y`, geometry) and all FIADB
#'    identifying keys (`PLT_CN`, `CN`, `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`)
#'    before writing output.
#' 3. Replaces physical plot IDs and 50 km spatial CV blocks with randomly salted
#'    SHA-256 hashes (salt is generated in memory and never saved).
#' 4. Optionally rounds static topography (`elev_m` -> 10 m, `slope_deg` -> 1 deg)
#'    to prevent DEM fingerprinting.
#'
#' Required R packages: sf, terra, dplyr, digest (and arrow if writing .parquet).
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
# true coordinates + FIA vegetation response columns listed in technical_spec.md).
# Required columns:
#   STATECD, UNITCD, COUNTYCD, PLOT, MEASYEAR, ACTUAL_LON, ACTUAL_LAT
#   + FIA response columns (owngrpcd, canopy_cover_pct, canopy_height_m,
#     total_tree_ba_m2_ha, dominant_tree_group, pres_*, ba_*)
FIA_INPUT_PATH <- Sys.getenv("VMAP_FIA_INPUT", "fia_true_plots.csv")
FIA_INPUT_CRS <- 4326L # EPSG code of ACTUAL_LON / ACTUAL_LAT (4326 or 5070)

# Directory containing vmap-supplied aligned EPSG:5070 30 m GeoTIFF stacks
RASTER_DIR <- Sys.getenv("VMAP_RASTER_DIR", "vmap_rasters_5070")

# Output path for de-identified table (.parquet or .csv)
OUT_PATH <- Sys.getenv("VMAP_SDS_OUT", "vmap_fia_extracted.csv")

# Disclosure-avoidance settings (adjust per SDS disclosure review)
ROUND_TOPO <- TRUE # Round elev_m to nearest 10 m, slope_deg to nearest 1 deg
DROP_LAT_LON <- TRUE # Never emit lat_deg / lon_deg
BLOCK_SIZE_M <- 50000 # 50 km spatial block size for anonymized CV blocking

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
# 3. EXTRACT STATIC RASTERS (ALL PLOTS)
# ==============================================================================

message("[2/5] Extracting static EPSG:5070 rasters from: ", RASTER_DIR)
static_files <- list.files(
  RASTER_DIR,
  pattern = "^static_.*\\.tif$",
  full.names = TRUE
)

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
  "mtbs"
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

# Disclosure-avoidance rounding on static DEM topography (optional)
if (isTRUE(ROUND_TOPO)) {
  if ("elev_m" %in% names(out_df)) {
    out_df$elev_m <- round(out_df$elev_m / 10) * 10
  }
  if ("slope_deg" %in% names(out_df)) {
    out_df$slope_deg <- round(out_df$slope_deg, 0)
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
  "(^|_)(lat|lon|coord|plt_cn|countycd|plot$|statecd)($|_)",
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
