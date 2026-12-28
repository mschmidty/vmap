# AGENTS.md

Instructions and project context for AI coding agents working in `vmap`.

---

## 1. Project Overview

- **Goal:** Predict vegetation attributes across the Western United States.
  1. Predict Species or Species Group
     1. predict tree species
     1. predict shrub species
     1. Don't predict grass or forb species except noxious/invasive.
  1. Predict other vegetation attributes such as cover (%), bare ground (%), etc.
- **Study Area:** 11 Western CONUS states (WA, OR, CA, ID, NV, MT, WY, UT, CO, AZ, NM); prototype on a single EPA Level III ecoregion pilot AOI before scaling to full extent.
- **Target Vegetation Attributes:**
  - **Canopy cover:** `%`, `[0, 100]`, bounded continuous
  - **Canopy height:** `m`, `>= 0`, right-skewed continuous
  - **Functional group cover:** `%`, `[0, 100]`, independent overlapping continuous cover per functional group (like BLM AIM / RAP; layers do not need to sum to 100%)
  - **Species presence / basal area:** presence is binary `{0, 1}`; basal area is `m²/ha` (`>= 0`, zero-inflated continuous; convert FIA `ft²/ac` to `m²/ha` via `* 0.229568`)
- **Temporal Scope:** Match dynamic covariates (Landsat, PRISM, MTBS) to each plot's observation year for training; predict a single recent snapshot (e.g., 2024) for the first deliverable, structured to extend to an annual time series.
- **Primary Deliverables:** wall-to-wall GeoTIFFs/COGs, uncertainty rasters, model validation report, R targets pipeline

---

## 2. Geospatial & Modeling Standards

> Agents must follow these conventions strictly to avoid silent projection, alignment, or data-leakage bugs.

- **Canonical CRS:** EPSG:5070 (NAD83 / Conus Albers)
- **Target Spatial Grid:**
  - **Resolution:** 30m
  - **Template Raster / Grid Origin:** Snap all rasters to the USGS Landsat ARD / NLCD 30m EPSG:5070 grid
  - **Output Format & Encoding:** Cloud-Optimized GeoTIFF (COG)
- **Validation & Leakage Rules:**
  - **CV Strategy:** Spatial block CV with block size estimated empirically from spatial autocorrelation (default 50 km when fixed), stratified by EPA Level III ecoregion, plus temporal holdout; follow `tidysdm` and `tidymodels`/`spatialsample` best practices.
  - **Grouping Unit:** `plot_id` (unique physical plot/location across remeasurements and nested subplots/transects — never split correlated observations across train and test).
  - **Evaluation Metrics:** RMSE, MAE, R², bias, calibration/coverage for uncertainty intervals, broken down by ecoregion/land-cover class.
- **Reproducibility:** fixed random seeds in config, track model versions with `pins`/data versions, save sessionInfo/renv.lock

---

## 3. Data Sources & Storage

- **Response / Field Data:**
  - FIA (`TREE` + `SEEDLING`), BLM AIM (TerrADat, LMF, Riparian), NEON (`DP1.10098.001` woody + `DP1.10058.001` plant cover), USFS plots, LandPKS
  - **Location:** local path for now during experimentation
  - **Sensitivity / Privacy:** True FIA coordinates are restricted — NEVER commit, log, print, or upload raw coordinates or plot-level data
- **Predictors / Covariates:**
  - **Remote Sensing:** Landsat Collection 2 (4-season + 10-yr disturbance trajectory + 250 m/500 m focal), Sentinel-1 RTC SAR (summer + winter + focal), Sentinel-2 L2A Red-Edge (summer + fall), 1.2 m USDA NAIP crown-shadow texture, NASA GEDI L2A/L2B/L4B 500 m LiDAR + 25 m GEDI L2A → sharp 30 m height pre-model (`pred_lidar_rh98_30m`) via GEE
  - **Climate & Weather:** PRISM 4 km (annual + seasonal weather) & PRISM 800 m 30-yr normals + Thornthwaite/Hargreaves CWD
  - **Topography & Soils:** 3DEP DEM derivatives + D8 hydrology (`TWI`, `HAND`, multi-TPI, valley depth), SoilGrids
  - **Disturbance & Post-Prediction Screens:** MTBS (causal), 30 m USGS NLCD developed screen (`nlcd_developed_30m.tif`, `developed_gate = TRUE` on classes `22–24` or `impervious >= 20%`, post-prediction only)
- **Storage Policy:**
  - **API-first & ephemeral downloads:** Only acquire raw data as needed. For cloud-hosted datasets with a good API/STAC endpoint (e.g., Landsat C2, 3DEP, SoilGrids), stream/extract on demand and delete temporary local raw files after derived products are saved instead of mirroring cloud datasets locally.
  - **Local staging (current):** Keep needed raw downloads, large rasters, and model artifacts in `data/raw/` (git-ignored) for now.
  - **Scaling storage (future check-in):** Keep storage economical. If local storage grows significantly, check in before scaling to either set up the local 20 TB HDD (currently unconfigured) or configure AWS S3 via DVC.
  - Keep a small synthetic or clipped sample AOI in `tests/fixtures/` for fast testing.

---

## 4. Repository Structure

```text
vmap/
├── AGENTS.md           # Agent instructions (this file)
├── R/                  # Reusable R functions (modular, pure where possible)
├── python/             # uv-managed Python helpers (GEE 500 m GEDI & 25 m GEDI L2A shot export)
├── _targets_data.R     # Stage A {targets} pipeline: remote acquisition & incremental staging -> data/processed/
├── _targets.R          # Stage B {targets} pipeline: offline modeling (trees, structure, 5 functional cover, 15 shrub, 9 invasive) & 30 m COGs
├── config/             # Split configs: data.yml, model.yml, tree_species_groups.yml, shrub_species_groups.yml, invasive_species_groups.yml
├── experiments/        # Git-tracked append-only experiment ledger (runs.csv)
├── data/               # Git-ignored local data staging (data/raw/, data/processed/)
├── tests/              # Unit & integration tests (e.g., testthat)
├── docs/               # Astro Starlight website & Quarto sources (docs/quarto/ -> docs/src/content/docs/)
└── outputs/            # Git-ignored local artifacts, figures, predictions, pins model_board/
```

_(Update this tree as the project layout solidifies.)_

---

## 5. Tech Stack & Compute Environment

- **Languages:** R 4.6.1 (primary), Python 3.14 (for GEE/PyTorch/GDAL), bash
- **Dependency Management:** renv for R, uv for Python
- **Core Packages:**
  - **Spatial:** terra, sf, exactextractr, rstac, gdalcubes (avoid deprecated `raster`, `sp`, `rgdal`, `rgeos`)
  - **Modeling:** tidymodels, tidysdm, ranger, xgboost, lightgbm, spatialsample, torch
  - **Data / Pipeline:** targets, dplyr, arrow, duckdb, qs2
- **Hardware & Runtime Limits:**
  - **Machine:** local Linux workstation — 20 cores, 100 GB RAM, GPU: yes (NVIDIA 5070 Ti)
  - **Temp / Scratch Dir:** terraOptions(tempdir = "/scratch/...", memfrac = 0.6)

---

## 6. Common Commands

```bash
# Restore / sync R environment
Rscript -e 'renv::restore()'

# Run unit tests
Rscript -e 'testthat::test_local()'

# Run offline modeling & prediction pipeline (reads staged data/processed/)
Rscript -e 'targets::tar_make()'

# Run/refresh decoupled data acquisition & incremental covariate staging pipeline
Rscript -e 'targets::tar_make(script = "_targets_data.R", store = "_targets_data")'

# Format R code
air format .

# Render Quarto reports to Astro Markdown and build/preview docs website
(cd docs && npm run render:quarto && npm run build)
(cd docs && npm run dev)
```

---

## 7. Coding Conventions & Guardrails

- **Style:**
  - Use native pipe `|>` instead of `%>%`; `snake_case` for files, functions, and columns.
  - Prefer explicit namespace calls (`pkg::fn`) inside `R/` functions.
  - Document functions with roxygen2 comments, including expected CRS and units.
- **Geospatial Safety Checks:**
  - Always assert CRS equality, resolution, and grid alignment before raster stacking, masking, or extraction.
  - Never load full Western US rasters into memory at once—process tiled/chunked or via `terra` out-of-memory operations / VRTs.
  - Prototype and verify every spatial or modeling change on a small test AOI/sample before running full-extent jobs.
- **Git & Data Hygiene:**
  - Never commit credentials, API keys, raw sensitive plot coordinates, or large binary files.
  - Keep `.gitignore` updated for `outputs/`, `data/`, `.Rhistory`, `.RData`, and cache directories.

---

## 8. Agent Working Preferences

- **Before long or expensive runs:** Ask before starting large downloads, full-extent raster predictions, or multi-hour model training jobs.
- **Verification:** Run relevant tests or a small-AOI smoke test after code changes and report exact outputs/checks performed.
- **Design Decisions:** Ask when scientific or modeling choices are ambiguous (e.g., target transformations, spatial CV block size, covariate selection, handling missing data) rather than silently assuming.
- **Documentation & Explainers (`docs/`):**
  - Keep this `AGENTS.md` updated when core conventions, commands, or directory structures change.
  - When the user asks for an explanation of a method, modeling concept, or design decision, add a clear Markdown explainer page under `docs/src/content/docs/explainers/<slug>.md` (with Starlight frontmatter `title` and `description`) so it appears automatically on the Astro docs site.
  - When documenting data- or figure-backed experimental results, author a Quarto source in `docs/quarto/results/<slug>.qmd` (avoid `fig-`/`tbl-` chunk label prefixes so Quarto emits clean Markdown images & pipe tables) and render via `(cd docs && npm run render:quarto)` into `docs/src/content/docs/results/`.
- **Git** Break this work down into incremental commits on top of each other. We don't want anything too small, but we don't want one mega commit either. We want to prioritize each commit shipping incremental work that is reviewable.
- **Validation** Avoid overdefensive validations that are already asserted ahead of time or result in acceptable errors downstream. Avoid tests that are redundant or not valuable enough.
- **Random** Avoid overly generalized functions or small one-time-use helpers.
