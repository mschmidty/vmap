# Technical Specification — USFS FIA SDS Pathway A Raster Extraction (`vmap`)

This document accompanies [study_plan_template.md](study_plan_template.md) and [sds_extract_template.R](sds_extract_template.R). It specifies the exact geospatial standards, raster inputs we supply to SDS, FIA response variables requested, and the de-identified return table schema.

---

## 1. Canonical Geospatial Grid Standard

Every raster layer supplied to SDS is pre-aligned and verified against a single canonical grid so zero reprojection or resampling is required during extraction:

- **Coordinate Reference System:** `EPSG:5070` (`NAD83 / Conus Albers`, units = meters) — embedded in GeoTIFF internal GeoKeys (`WKT2`).
- **Spatial Resolution:** `30 m × 30 m` (matched to USGS Landsat ARD / NLCD).
- **Grid Origin:** `(15, 15)` meters (`EPSG:5070`).
- **File Format:** Single- or multi-band Cloud-Optimized GeoTIFF (`.tif`), `DEFLATE` or `ZSTD` lossless compression, `Float32` (`FLT4S`), explicit `NaN` / `-9999` NoData tags embedded.
- **Extent:** EPA Level III Ecoregion 21 (Southern Rockies) bounding box padded by `1 km` (`~380 km × 740 km`).

---

## 2. Customer-Provided Raster Layers (Two Tiers to Keep Transfer Compact)

To minimize file transfer size and processing time behind the USFS firewall, layers are split into **static** rasters (1 file each, all years) and **annual dynamic** rasters (1 file per year, `2015–2025`, matched strictly on `MEASYEAR`):

### A. Static Environmental Rasters (1 stack total)
| File | Bands | Resolution / Origin | Notes |
| :--- | :--- | :--- | :--- |
| `static_3dep_30m.tif` | `elev_m`, `slope_deg`, `northness`, `eastness`, `tpi_m`, `hli`, `elev_f500`, `elev_sd500`, `tpi_f500`, `slope_f500`, `hli_f500` | 30 m (`EPSG:5070`) | USGS 3DEP seamless DEM + 500 m circular focal terrain context |
| `static_soilgrids_30m.tif` | `soil_clay`, `soil_sand`, `soil_soc`, `soil_phh2o`, `soil_bdod` | 30 m (resampled from 250 m) | ISRIC SoilGrids 2.0 (`0–5 cm`, standard SI units) |
| `static_gedi_500m_on30m.tif` | `gedi_rh98_mean`, `gedi_rh98_sd`, `gedi_rh75_mean`, `gedi_rh50_mean`, `gedi_cover_mean`, `gedi_pai_mean`, `gedi_fhd_mean`, `gedi_agbd_mean`, `gedi_n_shots` | 30 m (from 500 m GEE grid) | NASA GEDI L2A/L2B/L4B multi-year structural summary |

### B. Annual Dynamic Rasters (matched strictly to each plot's `MEASYEAR`, `2015–2025`)
| File Pattern | Bands | Notes |
| :--- | :--- | :--- |
| `landsat_4season_<YYYY>.tif` | 4-season (`summer`, `spring`, `fall`, `winter`) surface reflectance (`blue`, `green`, `red`, `nir`, `swir1`, `swir2`) + indices (`ndvi`, `nbr`, `ndmi`, `evi`, `tc_bright`, `tc_green`, `tc_wet`) + 250 m/500 m focal means & SDs | Landsat C2 L2 cloud-masked seasonal medians |
| `landsat_traj_<YYYY>.tif` | 11 causal 10-year disturbance trajectory features (`ls_traj_nbr_min10`, `ls_traj_nbr_drop10`, `ls_traj_yrs_since_min`, `ls_traj_nbr_slope5`, etc.) | Strictly causal (`<= YYYY`, no future imagery) |
| `sentinel1_<YYYY>.tif` | Summer & winter `vv_db`, `vh_db`, `vh_vv_db`, `rvi`, seasonal diffs, + 250 m/500 m focal means & SDs | Sentinel-1 RTC SAR (`2017–2025`; `NA` for `2015–2016`) |
| `sentinel2_<YYYY>.tif` | Summer & fall Red-Edge (`re1`, `re2`, `re3`, `nir_n`, `swir1`, `ndre1`, `ndre2`, `cire`, `ndmi_n`) + seasonal diffs | Sentinel-2 L2A (`2017–2025`; `NA` for `2015–2016`) |
| `prism_<YYYY>.tif` | Annual (`ppt`, `tmean`, `tmin`, `tmax`, `vpdmax`) + seasonal (`ppt_winter/spring/summer/fall`, `tmin_jan`, `tmax_jul`, `vpdmax_summer`) | PRISM 4 km resampled bilinearly to 30 m |
| `mtbs_<YYYY>.tif` | `mtbs_burned_ever`, `mtbs_burned_10yr`, `mtbs_n_fires_prior`, `mtbs_years_since_fire` | Strictly causal (`fire_year <= YYYY`) |

> **Optional Compact Pilot Tier:** If SDS prefers a smaller initial transfer (`< 2 GB`), we can first test with **static + summer/fall Landsat + PRISM + MTBS** (~75 core predictors) before adding full 4-season Sentinel/trajectory layers.

---

## 3. FIA Plot Attributes Requested (Aggregated Behind Firewall)

From FIADB (`PLOT`, `COND`, `TREE`, `REF_SPECIES`) filtered to `STATECD IN (8, 35, 56)`, `MEASYEAR >= 2015`, `PLOT_STATUS_CD IN (1, 2)`, `COND.OWNGRPCD IN (10, 20, 30)`, inside EPA L3 Southern Rockies:

| Column | Source / Definition | Units |
| :--- | :--- | :--- |
| `obs_year` | `PLOT.MEASYEAR` | Integer year (`2015–2025`) |
| `owngrpcd` | Dominant `COND.OWNGRPCD` (`10`, `20`, or `30`) | Integer code |
| `canopy_cover_pct` | Area-weighted `COND.LIVE_CANOPY_CVR_PCT` | `%` `[0, 100]` |
| `canopy_height_m` | 95th-percentile live tree height (`TREE.HT * 0.3048`, `STATUSCD == 1`) | `m` (`>= 0`) |
| `total_tree_ba_m2_ha` | Sum of live tree BA: `0.005454154 * DIA^2 * TPA_UNADJ * 0.229568` (`STATUSCD == 1`) | `m²/ha` (`>= 0`) |
| `ba_<group_id>` | Per-species-group live BA across our 11 Western tree species groups (mapped via `REF_SPECIES.SPCD` / `W_SPGRPCD`) | `m²/ha` (`>= 0`) |
| `pres_<group_id>` | Binary `{0, 1}` presence per species group (`1` if `ba_<group_id> > 0`, else `0`) | Integer `{0, 1}` |
| `dominant_tree_group` | Species group with max live BA (`"non_forest"` if `total_tree_ba_m2_ha == 0`) | Character |

---

## 4. Privacy-Safe De-Identified Return Schema (Disclosure-Avoidance Checklist)

Before any file leaves USFS, [sds_extract_template.R](sds_extract_template.R) enforces all of the following:

- **Explicitly DROPPED (never written to output):**
  - `LAT`, `LON`, `ACTUAL_LAT`, `ACTUAL_LON`, `X`, `Y`, `geometry`
  - `PLT_CN`, `CN`, `PREV_PLT_CN`, `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`
  - Exact `lat_deg` and `lon_deg` *(if coarse geographic trend is approved by SDS, only 0.5°-rounded or omitted entirely)*
- **Anonymized Grouping Keys (randomly salted per run, salt discarded immediately):**
  - `anon_plot_id`: Salted hash of physical plot (`STATECD|UNITCD|COUNTYCD|PLOT`) — prevents splitting remeasurements across train/test folds without identifying the plot.
  - `anon_block_50km`: Salted hash of the 50 km × 50 km Albers grid cell (`floor(x / 50000)`, `floor(y / 50000)`) — enables leak-free 50 km spatial block CV without returning coordinates.
- **Optional Disclosure-Safe Rounding (toggleable in script):**
  - `round_topo = TRUE` (default): rounds `elev_m` to nearest `10 m` and `slope_deg` to nearest `1°`, preventing unique elevation+slope fingerprinting against public 3DEP DEMs.
  - `round_spectral = TRUE` (optional): rounds continuous reflectance/index columns to `4` significant digits.
- **Output Format:** Single flat table (`vmap_fia_extracted.parquet` or `.csv`), ready for SDS disclosure inspection prior to release.
