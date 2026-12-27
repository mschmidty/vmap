# USFS FIA Spatial Data Services (SDS) — Pathway A Study Plan Proposal

> **How to use this template:** Fill in every bracketed `[PLACEHOLDER]` below before submitting to the Rocky Mountain Research Station (RMRS) FIA Spatial Data Services team (`https://research.fs.usda.gov/programs/fia/sds`).
>
> **Operational check:** Before packaging rasters for upload, confirm on the SDS portal whether custom confidential spatial-intersect requests are currently open (requests are periodically paused based on federal staffing capacity) and reach out to an RMRS FIA scientist if a sponsoring cooperator is required.

---

## 1. Project Header & Contacts

- **Project Title:** `vmap`: Wall-to-Wall 30 m Tree Species Group, Basal Area, and Forest Structure Mapping Across the Southern Rockies (Pilot) and Western United States
- **Request Type:** **Pathway A — Internal SDS Raster Extraction / Spatial Intersect** *(No exact plot coordinates, `PLT_CN`, or landowner identifiers requested to leave USFS systems.)*
- **Principal Investigator:** `[YOUR FULL NAME]`
- **Title / Organization:** `[YOUR TITLE, INSTITUTION OR AGENCY]`
- **Email / Phone:** `[YOUR EMAIL]` | `[YOUR PHONE]`
- **Sponsoring USFS FIA Collaborator (if applicable):** `[NAME, RMRS FIA / UNIT, EMAIL]`
- **Requested FIA Unit:** Rocky Mountain Research Station (RMRS) — Interior West FIA (Pilot: CO, NM, WY)

---

## 2. Executive Summary & Alignment with FIA Mission

Accurate 30 m wall-to-wall maps of tree species composition, live basal area (`m²/ha`), canopy cover (`%`), and canopy height (`m`) are foundational for forest health monitoring, wildfire fuel assessment, carbon accounting, and timber/wildlife habitat planning across the Western United States.

In an open-data pilot across the **Southern Rockies EPA Level III Ecoregion (`US_L3CODE = 21`)**, we built an open-source, reproducible modeling pipeline (`vmap`) combining multi-season Landsat Collection 2, Sentinel-1 RTC SAR, Sentinel-2 Red-Edge, 10-year Landsat disturbance trajectories, NASA GEDI 500 m LiDAR, 3DEP topography, PRISM climate, SoilGrids, and MTBS fire history with public field plots (`BLM AIM TerrADat/LMF`, `BLM Riparian AIM`, `NEON`, and public-land `USFS FIA`).

### Why Public Fuzzed FIA Coordinates Are Insufficient (Quantitative Pilot Evidence)

Before submitting this request, we exhausted all publicly available datasets (`FIADB DataMart`, `BLM AIM`, `NEON`) and quantified the exact degradation caused by public FIA coordinate fuzzing (`~0.5–1.0 mile` perturbation) under strict 50 km spatial block cross-validation:

| Metric (50 km Spatial Block CV, `2015–2025`) | Exact-Coordinate Plots (`BLM AIM`) | Public Fuzzed Plots (`USFS FIA`) | Fuzzing Gap |
| :--- | :---: | :---: | :---: |
| **12-Class Dominant Tree Community Accuracy** | **76.9%** *(72.8% strict SR)* | **51.8%** | **−25.1 pts** *(−21.0 pts SR)* |
| **Stage 1 Species Presence ROC-AUC / PR-AUC** | **0.979 / 0.833** | **0.919 / 0.691** | **−0.060 / −0.142** |
| **30 m Tree Canopy Cover (`R²` / `RMSE`)** | **0.81 / 9.4%** *(exact-only)* | *Degrades to `0.47` when pooled* | **−0.34 R²** |

In mountainous Southern Rockies terrain, a 0.5–1.0 mile random offset routinely crosses sharp elevation, aspect, and burn-scar boundaries (e.g., shifting a subalpine spruce-fir stand onto a south-facing ponderosa slope or treeless meadow). Crucially, exact-coordinate public rangeland datasets (`BLM AIM`) rarely sample closed-canopy montane/subalpine conifers (e.g., only `46` exact Engelmann spruce and `34` exact subalpine fir plots vs. `580` and `272` FIA plots).

**A Pathway A internal SDS raster extraction**—where SDS extracts our aligned environmental covariates at true FIA plot locations behind the USFS firewall and returns **only an anonymized, de-identified tabular dataset**—directly closes this gap without ever exposing true plot locations outside USFS systems.

---

## 3. Study Area & Plot Inclusion Criteria

- **Pilot Study Area:** EPA Level III Ecoregion 21 — **Southern Rockies** (portions of **Colorado (`STATECD = 08`)**, **New Mexico (`STATECD = 35`)**, and **Wyoming (`STATECD = 56`)**), optionally buffered by `+50 km` if approved.
- **Measurement Years:** `MEASYEAR >= 2015` through latest available annual inventory (`2025`).
- **Plot & Ownership Scope:**
  - `PLOT_STATUS_CD IN (1, 2)` (sampled forested and non-forest plots with valid condition data).
  - **Public lands only (`COND.OWNGRPCD IN (10, 20, 30)`)** for the initial pilot *(excluding private `OWNGRPCD = 40` to further minimize sensitivity and align with public-land management focus; expandable later only if mutually agreed)*.
  - Approximate pilot sample size: **`~3,700–4,200` plot-visits** across CO/NM/WY (`2015–2025`).

---

## 4. Requested SDS Service (Pathway A — Zero Coordinate Release)

We request **no geographic coordinates (`LAT`, `LON`), no public `PLT_CN`, and no county/plot numbers** in the returned output. Instead, we provide:

1. **Aligned, self-contained GeoTIFF predictor stacks** (documented in [technical_spec.md](technical_spec.md), canonical CRS `EPSG:5070`, 30 m USGS ARD/NLCD grid, embedded CRS & NoData tags), **AND**
2. **A short, zero-network, fully auditable R extraction script** ([sds_extract_template.R](sds_extract_template.R)) that SDS analysts can inspect line-by-line and run completely offline behind the USFS firewall.

### What the Script Does Behind the USFS Firewall
1. Reads true FIA plot coordinates (`EPSG:5070`) and pre-aggregated FIA plot-visit vegetation attributes (`MEASYEAR`, `OWNGRPCD`, per-species-group live basal area `m²/ha`, total live tree BA, 95th-percentile tree height `m`, `LIVE_CANOPY_CVR_PCT`).
2. Extracts covariate values from the provided GeoTIFFs at each plot's true location (matching dynamic annual rasters strictly to each plot's `MEASYEAR` so no temporal leakage occurs).
3. Computes **plot-visit anonymization & spatial blocking** *before* writing output:
   - Replaces `(STATECD, UNITCD, COUNTYCD, PLOT)` with a **randomly salted SHA-256 hash (`anon_plot_id`)** so remeasurements of the same physical plot stay grouped during cross-validation without revealing identity.
   - Assigns each plot to a **randomly salted 50 km × 50 km spatial CV block (`anon_block_50km`)** so spatial block cross-validation remains leak-free without returning coordinates.
   - **Drops all identifying and triangulatable fields:** `LAT`, `LON`, `PLT_CN`, `STATECD`, `UNITCD`, `COUNTYCD`, `PLOT`, exact `lat_deg`, `lon_deg`, and optionally rounds/bins static DEM topography (`elev_m` to nearest `10 m`, `slope_deg` to nearest `1°`) if requested by SDS disclosure review.
4. Writes a single privacy-safe tabular file (`vmap_fia_extracted.parquet` or `.csv`) for SDS disclosure review and return.

---

## 5. Modeling Methodology & Disclosure-Avoidance / Data Security Plan

- **Modeling Architecture:**
  - Two-stage hurdle multi-model ensembles (`ranger`, `lightgbm`, `xgboost`) with 50 km spatial block cross-validation (`anon_plot_id`-grouped) and a `>= 2024` temporal holdout.
  - Outputs: 30 m Cloud-Optimized GeoTIFFs (COGs) for 11 Western tree species groups (presence probabilities & expected live basal area), dominant tree community, total live tree basal area, 30 m tree canopy cover, canopy height, and calibrated 90% prediction interval widths.
- **Privacy & Disclosure Avoidance:**
  - **No exact coordinates ever leave USFS.**
  - **No `PLT_CN` linkage** to public FIADB tables (preventing triangulation of `fuzzed` vs. `exact` covariates).
  - **No plot-level data published or committed:** Only aggregated model weights (`pins` bundles stripped of plot-level predictions), regional accuracy metrics, and smoothed 30 m wall-to-wall raster predictions are retained or published.
  - **Local Storage Security:** Returned anonymized tables are stored on an encrypted, non-public workstation (`[DESCRIBE INSTITUTIONAL / WORKSTATION ENCRYPTION & ACCESS CONTROLS]`), excluded from version control (`.gitignore`), and destroyed upon project completion if required by an agreement.
- **Deliverables & Benefit to USFS FIA:**
  - Open-source reproducible R/`{targets}` pipeline and validation report comparing fuzzed vs. exact-extracted FIA performance across Western montane ecoregions.
  - Wall-to-wall 30 m Southern Rockies species & structure maps with calibrated pixel-level uncertainty layers, available for USFS/RMRS evaluation and comparison against TreeMap and BIGMAP.

---

## 6. Timeline & Next Steps

1. **Initial SDS Consultation:** Confirm request eligibility, RMRS FIA collaborator alignment (if required), and SDS disclosure-review preferences (e.g., whether `elev_m` / `slope_deg` rounding or coordinate-free spectral extraction is preferred).
2. **Raster Package Transfer:** Upload the aligned `EPSG:5070` GeoTIFF layers (`~[ESTIMATED SIZE, e.g. 5–15 GB compressed]`) + [sds_extract_template.R](sds_extract_template.R) via SDS's approved transfer mechanism (e.g., Box / Pinyon / encrypted drive).
3. **SDS Extraction & Disclosure Review:** SDS runs offline extraction, verifies zero coordinates / zero `PLT_CN`, and returns `vmap_fia_extracted.parquet`.
4. **Validation & Sharing Back:** Retrain `vmap` on the exact-extracted table and share quantitative validation results and maps with RMRS FIA.
