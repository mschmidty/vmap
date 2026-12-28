---
title: Pipeline Architecture & Docs Workflow
description: Decoupled two-stage {targets} pipeline, canonical EPSG:5070 30 m grid, multi-smoke-tile verification harness, pins versioning, and Quarto-to-Astro publishing workflow.
sidebar:
  order: 1
---

`vmap` predicts vegetation attributes across the **11 Western CONUS states** (WA, OR, CA, ID, NV, MT, WY, UT, CO, AZ, NM) on the canonical **USGS Landsat ARD / NLCD 30 m `EPSG:5070` grid** (pixel origin `(15, 15)`), prototyping end-to-end on the **Southern Rockies EPA Level III ecoregion (`US_L3CODE = 21`)**.

## Decoupled Two-Stage `{targets}` Architecture

Slow cloud/API extractions are separated from rapid modeling iteration at `data/processed/`:

| Stage | Entry Point | Config | Store | Responsibility |
| :--- | :--- | :--- | :--- | :--- |
| **Stage A (Acquisition & Staging)** | `_targets_data.R` | `config/data.yml` | `_targets_data/` | EPA AOI (`+50 km` buffer), BLM AIM (TerrADat, LMF, Riparian), NEON (`DP1.10098.001` woody + `DP1.10058.001` plant cover), FIA SQLite extraction (CO/NM/UT/WY, incl. `SEEDLING` dominance), MTBS, SoilGrids, 3DEP + hydrologic TWI/HAND, 800 m/4 km PRISM, 4-season Landsat C2 L2 + 10-yr trajectories, 2-season Sentinel-1 SAR & Sentinel-2 Red-Edge, NASA GEDI 500 m LiDAR + 25 m GEDI L2A footprint shots, 1.2 m NAIP texture, 30 m NLCD developed screen, and 4 `9 × 9 km` smoke covariate COGs. Writes compact `.qs2` tables to `data/processed/`. |
| **Stage B (Offline Modeling & Prediction)** | `_targets.R` | `config/model.yml` + `config/{tree,shrub,invasive}_species_groups.yml` | `_targets/` | Reads staged `data/processed/*.qs2` via `format = "file"` hash tracking. Fits the leak-free 25 m GEDI → 30 m LiDAR pre-model (`model_lidar_rh98_30m`), 50 km `plot_id`-grouped spatial block CV + unseen-`plot_id` `2024+` holdout across `209` predictors: `10` tree alliances (presence + compositional BA shares + decoupled Stage 3 meta), hurdle Total BA/cover/height, `5` exact-GPS functional cover layers, `15` Western shrub alliances, `9` noxious/invasive herb groups, slim-recipe `pins` bundle (`~2s` write), and block-streamed 30 m smoke-tile COGs with water/barren & NLCD developed gates. |

### Incremental Extraction

Stage A wraps slow remote extractions in `extract_incremental_covariate()` (`R/staging.R`). When you expand the observation window or add new Western states (e.g., Utah FIA in Step 5), only missing `(source, source_plot_id, obs_year)` rows are fetched—previously staged plot-years are never re-downloaded.

## Handling FIA Public Coordinate Privacy

True FIA plot coordinates are federally protected under 7 U.S.C. § 2276. Rather than attempting coordinate recovery, `vmap` combines five privacy-compliant mitigations:

1. **Public-land FIA filter (`fia_ownership_groups: [10, 20, 30]`):** Excludes private-land FIA plots (`OWNGRPCD = 40`), eliminating within-county coordinate swapping while retaining **75.2%** of forested FIA visits in the Southern Rockies.
2. **Published FIA plot topography (`use_fia_plot_topo: true`):** Substitutes FIA's field-recorded `PLOT.ELEV`, `COND.SLOPE`, and `COND.ASPECT` (plus recomputed McCune & Keon Heat Load Index `hli`) during training, falling back to 3DEP where `NA`. Wall-to-wall 30 m prediction uses 3DEP in identical units.
3. **Stand-scale focal & LiDAR covariates:** `250 m`/`500 m` focal windows, NASA GEDI 500 m LiDAR, and top-45 fold-screened stand predictors in Stage 2 compositional BA shares absorb coordinate jitter cleanly.
4. **Precision-stratified & strict-SR validation:** Reports spatial CV metrics separately on `exact` (BLM AIM / NEON) vs. `fuzzed` (public FIA) plots, strictly inside `in_pilot_aoi == TRUE` alongside full `+50 km` buffer metrics.
5. **Privacy-stripped model bundles & SDS Pathway A package:** `register_model_run()` strips all plot-level prediction tables (`cv_predictions`, `temporal_predictions`) and slims stored recipes before writing `pins` bundles; for future true-coordinate FIA access behind the USFS firewall, `docs/fia_sds_request/` packages the refreshed Milestone 2 + Step 6a technical specification, study plan, and offline extraction script (`SEEDLING`, `P2VEG`, `INVASIVE` support with zero PII/coordinate release).

## Model Versioning (`pins`), Multi-Smoke-Tile Harness & Experiment Ledger

At the end of every Stage B run (`targets::tar_make()`):

1. **Versioned `pins` Model Board (`outputs/model_board/`, git-ignored):** Writes a `qs2`-compressed, privacy-safe bundle (all fitted recipes, portable `ranger`/`lightgbm`/`xgboost` models, compositional share calibration constants, `config/model.yml`, `sessionInfo()`, git SHA, and MD5 data fingerprint). Automatically prunes to `registry$max_versions` (`10` by default).
2. **Append-Only Experiment Ledger (`experiments/runs.csv`, git-tracked):** Appends one summary row per unique pin version recording **strict-SR**, **traditional $R^2$ (`1 - SSE/SST`)**, **unseen-`plot_id` `2024+` temporal holdout**, and legacy columns—feeding the live Quarto reports automatically.
3. **Multi-Smoke-Tile Verification (`tree_smoke_prediction_2024`):** Streams predictions onto all 4 staged `9 × 9 km` smoke tiles (`niwot_subalpine`, `cameron_peak_burn`, `arkansas_pj_cottonwood`, and `san_juan_oak_mixed_conifer`) to verify grid alignment, exact pixel BA additivity (`max error < 1e-5`), zero ghost-forests in 2020 severe burns, water/barren zeros, and sparse `1–9%` woodland continuity before any regional mapping job.

```r
# List saved model versions & load a specific bundle for prediction
b <- open_model_board("outputs/model_board")
pins::pin_versions(b, "vmap_trees_sr")
bundle <- load_model_bundle("vmap_trees_sr", version = NULL)
```

## Common Commands

```bash
# Run unit tests (496 assertions)
Rscript -e 'testthat::test_local()'

# Format R code
air format .

# Run Stage B offline modeling & 4-smoke-tile prediction (cached incremental runs)
Rscript -e 'targets::tar_make()'

# Run/refresh Stage A incremental remote acquisition
Rscript -e 'targets::tar_make(script = "_targets_data.R", store = "_targets_data")'
```

## Authoring Docs & Quarto Reports

This site is built with **Astro Starlight** (`docs/`) and supports two authoring paths:

1. **Conceptual Explainers (plain Markdown / MDX):** Add a `.md` file directly under `docs/src/content/docs/explainers/`. It automatically appears in the sidebar and Pagefind search index.
2. **Data- & Plot-Backed Reports (Quarto → Astro Markdown):** Add a `.qmd` file under `docs/quarto/results/` (avoid `fig-`/`tbl-` chunk label prefixes so Quarto emits pure Markdown images and pipe tables that Astro optimizes natively), then render:

```bash
cd docs
npm run render:quarto   # Renders docs/quarto/**/*.qmd -> docs/src/content/docs/
npm run dev             # Local preview server
npm run build           # Production static build -> docs/dist/
```

Pushing `docs/` changes to `main` triggers `.github/workflows/deploy-docs.yml` to build and publish directly to **GitHub Pages**.
