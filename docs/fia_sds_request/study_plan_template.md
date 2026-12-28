# USFS FIA Spatial Data Services (SDS) — Pathway A Study Plan Proposal

> **How to use this template:** Fill in every bracketed `[PLACEHOLDER]` below before submitting to the Rocky Mountain Research Station (RMRS) FIA Spatial Data Services team (`https://research.fs.usda.gov/programs/fia/sds`).
>
> **Operational check:** Before packaging rasters for upload, confirm on the SDS portal whether custom confidential spatial-intersect requests are currently open (requests are periodically paused based on federal staffing capacity) and reach out to an RMRS FIA scientist if a sponsoring cooperator is required.

---

## 1. Project Header & Contacts

- **Project Title:** `vmap`: Wall-to-Wall 30 m Tree Species Group, Basal Area, Forest Structure, and Understory Mapping Across the Southern Rockies (Pilot) and Western United States
- **Request Type:** **Pathway A — Internal SDS Raster Extraction / Spatial Intersect** *(No exact plot coordinates, `PLT_CN`, or landowner identifiers requested to leave USFS systems.)*
- **Principal Investigator:** `[YOUR FULL NAME]`
- **Title / Organization:** `[YOUR TITLE, INSTITUTION OR AGENCY]`
- **Email / Phone:** `[YOUR EMAIL]` | `[YOUR PHONE]`
- **Sponsoring USFS FIA Collaborator (if applicable):** `[NAME, RMRS FIA / UNIT, EMAIL]`
- **Requested FIA Unit:** Rocky Mountain Research Station (RMRS) — Interior West FIA (Pilot: CO, NM, UT, WY)

---

## 2. Executive Summary & Alignment with FIA Mission

Accurate 30 m wall-to-wall maps of tree species composition, live basal area (`m²/ha`), canopy cover (`%`), canopy height (`m`), and understory functional/invasive cover are foundational for forest health monitoring, wildfire fuel assessment, carbon accounting, and timber/wildlife habitat planning across the Western United States.

In an open-data pilot across the **Southern Rockies EPA Level III Ecoregion (`US_L3CODE = 21`) `+50 km` buffer**, we built an open-source, reproducible modeling pipeline (`vmap`) combining multi-season Landsat Collection 2, Sentinel-1 RTC SAR, Sentinel-2 Red-Edge, 10-year causal Landsat disturbance trajectories, 1.5 m USDA NAIP crown-shadow texture, NASA GEDI L2A/L2B/L4B LiDAR (both 500 m gridded summaries and a sharp 30 m LiDAR canopy-height pre-model `pred_lidar_rh98_30m` trained on `29,504` high-sensitivity 25 m GEDI footprints), 3DEP topography and D8 hydrology (`TWI`, `HAND`, valley depth), PRISM 800 m normals/CWD + 4 km weather anomalies, SoilGrids, and MTBS fire history with public field plots (`BLM AIM TerrADat/LMF`, `BLM Riparian AIM`, `NEON`, and public-land `USFS FIA`).

### Why Public Fuzzed FIA Coordinates Are Insufficient (Quantitative Pilot Evidence)

Before submitting this request, we exhausted all publicly available datasets (`FIADB DataMart`, `BLM AIM`, `NEON`, `GEDI L2A/L2B/L4B`, `NAIP`), merged co-occurring alliances (`spruce_fir`, `pinyon_juniper`), implemented two-stage hurdle models with compositional BA shares, and quantified the remaining degradation caused strictly by public FIA coordinate fuzzing (`~0.5–1.0 mile` perturbation) under strict 50 km spatial block cross-validation (`Step 6a`, pin `20261228T164521Z-86aa6`):

| Metric (50 km Spatial Block CV, `2015–2025`, Strict Southern Rockies `US_L3CODE = 21`) | Exact-Coordinate Plots (`BLM AIM / NEON`) | Public Fuzzed Plots (`USFS FIA`) | Fuzzing Gap |
| :--- | :---: | :---: | :---: |
| **11-Class Dominant Tree Community Accuracy** (`10` alliances + `non_forest`) | **83.1%** *(89.0% +50 km buf)* | **56.0%** *(66.2% +50 km buf)* | **−27.1 pts** *(−22.7 pts buf)* |
| **30 m Tree Canopy Cover (`R²_trad` / `RMSE`)** | **0.829 / 8.83%** *(BLM AIM)* | **0.078 / 22.5%** *(fuzzed FIA)* | **−0.751 R²** *(+13.7% RMSE)* |
| **Zero-Shot 25 m GEDI Pre-Model (`pred_lidar_rh98_30m`, `r²`)** *(trained purely on GEDI shots, zero field plots)* | **0.748** *(exact NEON)* | **0.497** *(fuzzed FIA)* | **−0.251 r²** |
| **30 m Canopy Height Ensemble (`r²` / `RMSE`)** | **0.799 / 3.19 m** *(exact NEON)* | **0.701 / 4.99 m** *(fuzzed FIA)* | **−0.098 r²** *(+1.80 m RMSE)* |

In mountainous Southern Rockies terrain, a 0.5–1.0 mile random offset routinely crosses sharp elevation, aspect, riparian valley, and burn-scar boundaries (e.g., shifting a subalpine spruce-fir stand onto a south-facing ponderosa slope or treeless meadow). Crucially, exact-coordinate public rangeland datasets (`BLM AIM`) rarely sample closed-canopy montane/subalpine conifers (`1,503` FIA-dominated `spruce_fir` BA plots, `794` `douglas_fir`, `608` `lodgepole_pine`, `239` `white_grand_fir`), creating a hard accuracy ceiling on species composition (`~56%` on fuzzed FIA vs. `83.1%` on exact plots) and per-species basal area (`cond_ba_rsq_trad = 0.071`) that cannot be overcome with public data alone.

**A Pathway A internal SDS raster extraction**—where SDS extracts our aligned Milestone 2 + Step 6a environmental covariates at true FIA plot locations behind the USFS firewall and returns **only an anonymized, de-identified tabular dataset**—directly closes this gap without ever exposing true plot locations outside USFS systems.

---

## 3. Study Area & Plot Inclusion Criteria

- **Pilot Study Area:** EPA Level III Ecoregion 21 — **Southern Rockies** `+50 km` outward buffer spanning portions of **Colorado (`STATECD = 08`)**, **New Mexico (`STATECD = 35`)**, **Utah (`STATECD = 49`)**, and **Wyoming (`STATECD = 56`)** (with an `in_pilot_aoi` boolean flag and `ecoregion_l3` stratum label so strict Ecoregion 21 validation remains exact).
- **Measurement Years:** `MEASYEAR >= 2015` through latest available annual inventory (`2025`).
- **Plot & Ownership Scope:**
  - `PLOT_STATUS_CD IN (1, 2)` (sampled forested and non-forest plots with valid condition data).
  - **Public lands only (`COND.OWNGRPCD IN (10, 20, 30)`)** for the initial pilot *(excluding private `OWNGRPCD = 40` to further minimize sensitivity and align with public-land management focus; expandable later only if mutually agreed)*.
  - Approximate pilot sample size: **`~6,300` public-land plot-visits** across the `+50 km` CO/NM/UT/WY buffer (`~3,700` inside strict EPA L3 Southern Rockies, `2015–2025`).

---

## 4. Requested SDS Service (Pathway A — Zero Coordinate Release)

We request **no geographic coordinates (`LAT`, `LON`), no public `PLT_CN`, and no county/plot numbers** in the returned output. Instead, we provide:

1. **Aligned, self-contained GeoTIFF predictor stacks** (documented in [technical_spec.md](technical_spec.md), canonical CRS `EPSG:5070`, 30 m USGS ARD/NLCD grid, embedded CRS & NoData tags), **AND**
2. **A short, zero-network, fully auditable R extraction script** ([sds_extract_template.R](sds_extract_template.R)) that SDS analysts can inspect line-by-line and run completely offline behind the USFS firewall.

### What the Script Does Behind the USFS Firewall
1. Reads true FIA plot coordinates (`EPSG:5070` or `EPSG:4326`) and pre-aggregated FIA plot-visit vegetation attributes (`MEASYEAR`, `OWNGRPCD`, `ecoregion_l3`, live BA `m²/ha` and presence across the **10 active Southern Rockies tree alliances**, total live tree BA, 95th-percentile tree height `m`, `LIVE_CANOPY_CVR_PCT`, `SEEDLING` regeneration TPA, and—where sampled—`P2VEG_SUBP_STRUCTURE`, `P2VEG_SUBPLOT_SPP`, and `INVASIVE_SUBPLOT_SPP` understory summaries).
2. Extracts covariate values from all provided static (`3dep`, `3dep_hydro`, `prism800`, `naip_texture`, `soilgrids`, `gedi_500m`, `pred_lidar_rh98_30m`) and annual dynamic (`landsat_4season`, `landsat_traj`, `sentinel1`, `sentinel2`, `prism`, `mtbs`) GeoTIFFs at each plot's true location, matching dynamic rasters strictly to each plot's `MEASYEAR` so zero temporal leakage occurs.
3. Computes **plot-visit anonymization & spatial blocking** *before* writing output:
   - Replaces `(STATECD, UNITCD, COUNTYCD, PLOT)` with a **randomly salted SHA-256 hash (`anon_plot_id`)** so remeasurements of the same physical plot stay grouped during cross-validation without revealing identity.
   - Assigns each plot to a **randomly salted 50 km × 50 km spatial CV block (`anon_block_50km`)** so spatial block cross-validation remains leak-free without returning coordinates.
   - **Drops all identifying and triangulatable fields:** `LAT`, `LON`, `ACTUAL_LAT`, `ACTUAL_LON`, `PLT_CN`, `CN`, `PREV_PLT_CN`, `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`, exact `lat_deg`, `lon_deg`, and optionally rounds static DEM topography (`elev_m` to nearest `10 m`, `slope_deg` to nearest `1°`, `hydro_hand_m` / `hydro_valley_depth_m` to nearest `1 m`) if requested by SDS disclosure review.
4. Writes a single privacy-safe tabular file (`vmap_fia_extracted.parquet` or `.csv`) for SDS disclosure review and return.

---

## 5. Modeling Methodology & Disclosure-Avoidance / Data Security Plan

- **Modeling Architecture:**
  - Two-stage hurdle multi-model ensembles (`ranger`, `lightgbm`, `xgboost`) with ecoregion-stratified 50 km spatial block cross-validation (`anon_plot_id`-grouped) and an unseen-plot `>= 2024` temporal holdout.
  - Compositional Stage 2 BA shares ("Total Pie × Percentage Slice") guaranteeing exact pixel-level additivity ($\sum_g \widehat{\text{BA}}_g = \widehat{\text{BA}}_{\text{total}}$) across all 10 active tree alliances, paired with a 19-anchor Stage 3 multiclass community meta-classifier and decoupled sharp 30 m forest/non-forest mask.
  - Outputs: 30 m Cloud-Optimized GeoTIFFs (COGs) for 10 Western tree alliances (presence probabilities & expected live basal area), dominant tree community, total live tree basal area, 30 m tree canopy cover, canopy height, understory functional/shrub/invasive cover, and calibrated 90% prediction interval widths.
- **Privacy & Disclosure Avoidance:**
  - **No exact coordinates ever leave USFS.**
  - **No `PLT_CN` linkage** to public FIADB tables (preventing triangulation of `fuzzed` vs. `exact` covariates).
  - **No plot-level data published or committed:** Only aggregated model weights (`pins` bundles stripped of plot-level predictions), regional accuracy metrics, and 30 m wall-to-wall raster predictions are retained or published.
  - **Local Storage Security:** Returned anonymized tables are stored on an encrypted, non-public workstation (`[DESCRIBE INSTITUTIONAL / WORKSTATION ENCRYPTION & ACCESS CONTROLS]`), excluded from version control (`.gitignore`), and destroyed upon project completion if required by an agreement.
- **Deliverables & Benefit to USFS FIA:**
  - Open-source reproducible R/`{targets}` pipeline and validation report comparing fuzzed vs. exact-extracted FIA performance across Western montane ecoregions.
  - Wall-to-wall 30 m Southern Rockies species, structure, and understory maps with calibrated pixel-level uncertainty layers, available for USFS/RMRS evaluation and comparison against TreeMap and BIGMAP.

---

## 6. Timeline & Next Steps

1. **Initial SDS Consultation:** Confirm request eligibility, RMRS FIA collaborator alignment (if required), and SDS disclosure-review preferences (e.g., whether `elev_m` / `slope_deg` / `hydro_hand_m` rounding or coordinate-free spectral extraction is preferred).
2. **Raster Package Transfer:** Upload the aligned `EPSG:5070` GeoTIFF layers (`~[ESTIMATED SIZE, e.g. 8–18 GB compressed]`) + [sds_extract_template.R](sds_extract_template.R) via SDS's approved transfer mechanism (e.g., Box / Pinyon / encrypted drive).
3. **SDS Extraction & Disclosure Review:** SDS runs offline extraction, verifies zero coordinates / zero `PLT_CN`, and returns `vmap_fia_extracted.parquet`.
4. **Validation & Sharing Back:** Retrain `vmap` on the exact-extracted table and share quantitative validation results and maps with RMRS FIA.
