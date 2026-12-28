# Technical Specification — USFS FIA SDS Pathway A Raster Extraction (`vmap`)

This document accompanies [study_plan_template.md](study_plan_template.md) and [sds_extract_template.R](sds_extract_template.R). It specifies the exact geospatial standards, Milestone 2 + Step 6a raster inputs we supply to SDS, FIA response variables requested (including `TREE`, `SEEDLING`, `P2VEG`, and `INVASIVE` summaries), and the de-identified return table schema.

---

## 1. Canonical Geospatial Grid Standard

Every raster layer supplied to SDS is pre-aligned and verified against a single canonical grid so zero reprojection or resampling is required during extraction:

- **Coordinate Reference System:** `EPSG:5070` (`NAD83 / Conus Albers`, units = meters) — embedded in GeoTIFF internal GeoKeys (`WKT2`).
- **Spatial Resolution:** `30 m × 30 m` (matched to USGS Landsat ARD / NLCD).
- **Grid Origin:** `(15, 15)` meters (`EPSG:5070`).
- **File Format:** Single- or multi-band Cloud-Optimized GeoTIFF (`.tif`), `DEFLATE` or `ZSTD` lossless compression, `Float32` (`FLT4S`), explicit `NaN` / `-9999` NoData tags embedded.
- **Extent:** EPA Level III Ecoregion 21 (Southern Rockies) `+50 km` outward buffer across Colorado (`STATECD = 08`), New Mexico (`STATECD = 35`), Utah (`STATECD = 49`), and Wyoming (`STATECD = 56`) (`~480 km × 840 km`).

---

## 2. Customer-Provided Raster Layers (Two Tiers to Keep Transfer Compact)

To minimize file transfer size and processing time behind the USFS firewall, layers are split into **static** rasters (1 file each, all years) and **annual dynamic** rasters (1 file per year, `2015–2025`, matched strictly on `MEASYEAR`):

### A. Static Environmental Rasters (1 stack total)
| File | Bands | Resolution / Origin | Notes |
| :--- | :--- | :--- | :--- |
| `static_3dep_30m.tif` | `elev_m`, `slope_deg`, `northness`, `eastness`, `tpi_m`, `hli`, `elev_f500`, `elev_sd500`, `tpi_f500`, `slope_f500`, `hli_f500` | 30 m (`EPSG:5070`) | USGS 3DEP seamless DEM + Heat Load Index + 500 m circular focal terrain context |
| `static_3dep_hydro_30m.tif` | `hydro_twi`, `hydro_hand_m`, `hydro_valley_depth_m`, `hydro_dist_stream_m`, `hydro_log_flow_acc`, `hydro_wetness_proxy` | 30 m (`EPSG:5070`) | Milestone 2 D8 hydrologic derivatives (TWI, HAND, valley depth, stream distance) separating riparian/mesic bottoms from xeric ridges |
| `static_prism800_30m.tif` | `prism800_ppt`, `prism800_tmean`, `prism800_tmin`, `prism800_tmax`, `prism800_vpdmax`, `prism800_ppt_winter`, `prism800_ppt_summer`, `prism800_ppt_winter_frac`, `prism800_tmin_jan`, `prism800_tmax_jul`, `prism800_vpdmax_summer`, `prism800_pet_mm`, `prism800_aet_mm`, `prism800_cwd_mm` | 30 m (bilinear from 800 m) | Milestone 2 PRISM 800 m 30-yr normals (`1991–2020`) + Thornthwaite Climatic Water Deficit (`CWD`), `AET`, `PET` |
| `static_naip_texture_30m.tif` | `naip_ndvi_mean`, `naip_ndvi_sd`, `naip_nir_sd`, `naip_bright_p10`, `naip_crown_contrast` | 30 m (aggregated from 1.5 m NAIP) | Milestone 2 high-resolution USDA NAIP 4-band crown-shadow texture & gap contrast |
| `static_soilgrids_30m.tif` | `soil_clay`, `soil_sand`, `soil_soc`, `soil_phh2o`, `soil_bdod` | 30 m (resampled from 250 m) | ISRIC SoilGrids 2.0 (`0–5 cm`, standard SI units) |
| `static_gedi_500m_on30m.tif` | `gedi_rh98_mean`, `gedi_rh98_p90`, `gedi_rh98_sd`, `gedi_rh75_mean`, `gedi_rh50_mean`, `gedi_cover_mean`, `gedi_pai_mean`, `gedi_fhd_mean`, `gedi_agbd_mean`, `gedi_n_shots` | 30 m (from 500 m GEE grid) | NASA GEDI L2A/L2B/L4B multi-year structural summary (`sensitivity >= 0.95`, `algorithmrun_flag == 1`, `+50 km` buffer) |
| `static_pred_lidar_rh98_30m.tif` | `pred_lidar_rh98_30m` | 30 m (`EPSG:5070`) | Step 6a open-data sharp 30 m LiDAR canopy height pre-model trained on `29,504` nighttime flat-terrain 25 m GEDI L2A footprints (`sensitivity >= 0.98`; optional annual `pred_lidar_rh98_<YYYY>.tif` can replace static if preferred) |

### B. Annual Dynamic Rasters (matched strictly to each plot's `MEASYEAR`, `2015–2025`)
| File Pattern | Bands | Notes |
| :--- | :--- | :--- |
| `landsat_4season_<YYYY>.tif` | 4-season (`summer`, `spring`, `fall`, `winter`) surface reflectance (`blue`, `green`, `red`, `nir`, `swir1`, `swir2`) + indices (`ndvi`, `nbr`, `ndmi`, `evi`, `tc_bright`, `tc_green`, `tc_wet`) + 250 m/500 m focal means & SDs | Landsat C2 L2 cloud-masked seasonal medians (snow-masked spring/summer/fall) |
| `landsat_traj_<YYYY>.tif` | 11 causal 10-year disturbance trajectory features (`ls_traj_nbr_min10`, `ls_traj_nbr_drop10`, `ls_traj_yrs_since_min_nbr`, `ls_traj_nbr_slope5`, `ls_traj_ndvi_min10`, etc.) | Strictly causal (`<= YYYY`, no future imagery) |
| `sentinel1_<YYYY>.tif` | Summer & winter `vv_db`, `vh_db`, `vh_vv_db`, `rvi`, seasonal diffs, + 250 m/500 m focal means & SDs | Sentinel-1 RTC SAR (`2017–2025`; `NA` for `2015–2016`) |
| `sentinel2_<YYYY>.tif` | Summer & fall Red-Edge (`re1`, `re2`, `re3`, `nir_n`, `swir1`, `ndre1`, `ndre2`, `cire`, `ndmi_n`) + seasonal diffs | Sentinel-2 L2A (`2017–2025`; `NA` for `2015–2016`) |
| `prism_<YYYY>.tif` | Annual (`ppt`, `tmean`, `tmin`, `tmax`, `vpdmax`) + seasonal (`ppt_winter/spring/summer/fall`, `tmin_jan`, `tmax_jul`, `vpdmax_summer`) | PRISM 4 km observation-year weather resampled bilinearly to 30 m (used for weather anomalies vs. `static_prism800_30m.tif`) |
| `mtbs_<YYYY>.tif` | `mtbs_burned_ever`, `mtbs_burned_10yr`, `mtbs_n_fires_prior`, `mtbs_years_since_fire` | Strictly causal (`fire_year <= YYYY`) |
| `pred_lidar_rh98_<YYYY>.tif` *(optional)* | `pred_lidar_rh98_30m` | Optional observation-year dynamic sharp 30 m LiDAR height prediction (captures post-fire height loss causally; falls back to `static_pred_lidar_rh98_30m.tif` when omitted) |

> **Optional Compact Pilot Tier:** If SDS prefers a smaller initial transfer (`< 3 GB`), we can first test with **static (`3dep`, `3dep_hydro`, `prism800`, `naip_texture`, `gedi`, `pred_lidar_rh98_30m`) + summer/fall Landsat + trajectory + PRISM + MTBS** before adding full 4-season Sentinel layers.

---

## 3. FIA Plot Attributes Requested (Aggregated Behind Firewall)

From FIADB (`PLOT`, `COND`, `TREE`, `SEEDLING`, `P2VEG_SUBP_STRUCTURE`, `P2VEG_SUBPLOT_SPP`, `INVASIVE_SUBPLOT_SPP`, `REF_SPECIES`) filtered to `STATECD IN (8, 35, 49, 56)`, `MEASYEAR >= 2015`, `PLOT_STATUS_CD IN (1, 2)`, `COND.OWNGRPCD IN (10, 20, 30)`, inside EPA L3 Southern Rockies `+50 km` buffer:

### A. Stand Structure & Merged 10-Alliance Tree Species Schema (`PLOT` + `COND` + `TREE` + `SEEDLING`)

Active Southern Rockies tree alliances (`10` alliances + `non_forest` = `11` classes, matching `config/tree_species_groups.yml`, with prostrate shrubs `JUCO6`/`PRVI` and chaparral shrub oaks excluded):
1. `ponderosa_jeffrey_pine` (`code = 1`)
2. `douglas_fir` (`code = 2`)
3. `lodgepole_pine` (`code = 3`)
4. `spruce_fir` (`code = 4`; merged Engelmann/blue spruce *Picea* + subalpine fir *Abies lasiocarpa*)
5. `white_grand_fir` (`code = 6`)
6. `high_elev_five_needle_pine` (`code = 8`)
7. `pinyon_juniper` (`code = 9`; merged pinyon pines + tree-form western junipers, excluding `JUCO6`)
8. `aspen` (`code = 16`)
9. `cottonwood_riparian` (`code = 17`; riparian *Populus*)
10. `western_oak` (`code = 18`; tree-form *Quercus*, excluding shrub oaks `QUTU2`/`QUPA4`/`QUHA3`/`QUBE5`/`QUTO2`)

| Column | Source / Definition | Units |
| :--- | :--- | :--- |
| `obs_year` | `PLOT.MEASYEAR` | Integer year (`2015–2025`) |
| `owngrpcd` | Dominant `COND.OWNGRPCD` (`10`, `20`, or `30`) | Integer code |
| `ecoregion_l3` | EPA Level III ecoregion code/name (spatial CV stratification) | Character |
| `in_pilot_aoi` | Logical flag: plot lies inside strict EPA L3 `US_L3CODE = 21` vs. `+50 km` buffer | Logical |
| `canopy_cover_pct` | Area-weighted `COND.LIVE_CANOPY_CVR_PCT` (with `< 10%` non-forest woodland plots set to `0` where `TREE` BA = 0 and `COND_STATUS_CD = 2`) | `%` `[0, 100]` |
| `canopy_height_m` | 95th-percentile live tree height (`TREE.HT * 0.3048`, `STATUSCD == 1`) | `m` (`>= 0`) |
| `total_tree_ba_m2_ha` | Sum of live tree BA: `0.005454154 * DIA^2 * TPA_UNADJ * 0.229568` (`STATUSCD == 1`) | `m²/ha` (`>= 0`) |
| `ba_<group_id>` | Per-alliance live BA across the 10 active Southern Rockies tree alliances | `m²/ha` (`>= 0`) |
| `pres_<group_id>` | Binary `{0, 1}` presence per alliance (`1` if `ba_<group_id> > 0` or `seedling_tpa_<group_id> > 0`, else `0`) | Integer `{0, 1}` |
| `dominant_tree_group` | Tree alliance with max live BA (`"non_forest"` if `total_tree_ba_m2_ha == 0` or `canopy_cover_pct < 10`) | Character |
| `seedling_tpa_<group_id>` | Live regeneration density summed from `SEEDLING.TPA_UNADJ` per tree alliance (`0` when absent) | Trees / acre (`>= 0`) |
| `seedling_total_tpa` | Total live seedling density across all tree alliances (`SEEDLING.TPA_UNADJ`) | Trees / acre (`>= 0`) |

### B. Understory Functional Cover, Shrub Species & Invasive Species (`P2VEG` + `INVASIVE`, where sampled)

Used to validate and calibrate closed-canopy National Forest understory predictions (Steps 7–9) where exact-GPS BLM AIM plots are sparse:

| Column | Source / Definition | Units |
| :--- | :--- | :--- |
| `p2veg_sampled` | Binary `{0, 1}` indicating plot has `P2VEG_SUBP_STRUCTURE` records (`PLOT.P2VEG_SAMPLING_STATUS_CD > 0`) | Integer `{0, 1}` |
| `p2veg_tree_cover_pct` | Mean subplot aerial cover (`LAYER == 5`, `GROWTH_HABIT_CD %in% c("TT", "NT")`) from `P2VEG_SUBP_STRUCTURE.COVER_PCT` | `%` `[0, 100]` |
| `p2veg_shrub_cover_pct` | Mean subplot aerial shrub cover (`LAYER == 5`, `GROWTH_HABIT_CD == "SH"`) from `P2VEG_SUBP_STRUCTURE.COVER_PCT` | `%` `[0, 100]` |
| `p2veg_forb_cover_pct` | Mean subplot aerial forb cover (`LAYER == 5`, `GROWTH_HABIT_CD == "FB"`) from `P2VEG_SUBP_STRUCTURE.COVER_PCT` | `%` `[0, 100]` |
| `p2veg_graminoid_cover_pct` | Mean subplot aerial graminoid cover (`LAYER == 5`, `GROWTH_HABIT_CD == "GR"`) from `P2VEG_SUBP_STRUCTURE.COVER_PCT` | `%` `[0, 100]` |
| `p2veg_shrub_cov_<shrub_group>` | Mean subplot foliar cover (`P2VEG_SUBPLOT_SPP.COVER_PCT`) aggregated to priority Western shrub groups (`artemisia`, `quercus_shrub`, `cercocarpus`, `purshia`, `amelanchier`, `prunus_virg`, `juniperus_comm`, `salix`, `symphoricarpos`, `ericameria_chryso`) | `%` `[0, 100]` |
| `inv_sampled` | Binary `{0, 1}` indicating plot has `INVASIVE_SUBPLOT_SPP` records (`PLOT.INVASIVE_SAMPLING_STATUS_CD > 0`) | Integer `{0, 1}` |
| `inv_total_cover_pct` | Mean subplot total cover of recorded invasive species from `INVASIVE_SUBPLOT_SPP.COVER_PCT` | `%` `[0, 100]` |
| `inv_cov_<spcd>` | Mean subplot cover (`INVASIVE_SUBPLOT_SPP.COVER_PCT`) for priority Western noxious/invasive grasses & forbs (`BRTE`, `TACA8`, `CIAR4`, `CRNU`, `CIVU`, `CEST8`, `CEDI3`, `EUES`, `HAGL`, `SAKA`) | `%` `[0, 100]` |

---

## 4. Privacy-Safe De-Identified Return Schema (Disclosure-Avoidance Checklist)

Before any file leaves USFS, [sds_extract_template.R](sds_extract_template.R) enforces all of the following:

- **Explicitly DROPPED (never written to output):**
  - `LAT`, `LON`, `ACTUAL_LAT`, `ACTUAL_LON`, `X`, `Y`, `geometry`
  - `PLT_CN`, `CN`, `PREV_PLT_CN`, `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`
  - Exact `lat_deg` and `lon_deg` *(omitted entirely when `DROP_LAT_LON = TRUE`, default)*
- **Anonymized Grouping Keys (randomly salted per run, salt discarded immediately):**
  - `anon_plot_id`: Salted SHA-256 hash of physical plot (`STATECD|UNITCD|COUNTYCD|PLOT`) — prevents splitting remeasurements across train/test folds without identifying the plot.
  - `anon_block_50km`: Salted SHA-256 hash of the 50 km × 50 km Albers grid cell (`floor(x / 50000)`, `floor(y / 50000)`) — enables leak-free 50 km spatial block CV without returning coordinates.
- **Optional Disclosure-Safe Rounding (toggleable in script):**
  - `ROUND_TOPO = TRUE` (default): rounds `elev_m` to nearest `10 m`, `slope_deg` to nearest `1°`, and `hydro_hand_m` / `hydro_valley_depth_m` to nearest `1 m`, preventing unique elevation+slope+hydro fingerprinting against public 3DEP DEMs.
  - `ROUND_SPECTRAL = FALSE` (toggleable): optionally rounds continuous reflectance/index columns to `4` significant digits.
- **Output Format:** Single flat table (`vmap_fia_extracted.parquet` or `.csv`), ready for SDS disclosure inspection prior to release.
