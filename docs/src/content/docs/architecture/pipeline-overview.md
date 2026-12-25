---
title: Pipeline Architecture & Docs Workflow
description: Decoupled two-stage {targets} pipeline, canonical EPSG:5070 30 m grid, and Quarto-to-Astro publishing workflow.
sidebar:
  order: 1
---

`vmap` predicts vegetation attributes across the **11 Western CONUS states** (WA, OR, CA, ID, NV, MT, WY, UT, CO, AZ, NM) on the canonical **USGS Landsat ARD / NLCD 30 m `EPSG:5070` grid** (pixel origin `(15, 15)`), prototyping end-to-end on the **Southern Rockies EPA Level III ecoregion (`US_L3CODE = 21`)**.

## Decoupled Two-Stage `{targets}` Architecture

Slow cloud/API extractions are separated from rapid modeling iteration at `data/processed/`:

| Stage | Entry Point | Config | Store | Responsibility |
| :--- | :--- | :--- | :--- | :--- |
| **Stage A (Acquisition & Staging)** | `_targets_data.R` | `config/data.yml` | `_targets_data/` | EPA AOI, BLM AIM, NEON, FIA SQLite extraction, MTBS, SoilGrids, 3DEP + HLI, PRISM (annual & seasonal), 4-season Landsat C2 L2, 2-season Sentinel-1 RTC SAR, 2-season Sentinel-2 L2A Red-Edge, and smoke-tile covariate COGs. Writes compact `.qs2` tables to `data/processed/`. |
| **Stage B (Offline Modeling & Prediction)** | `_targets.R` | `config/model.yml` + `config/tree_species_groups.yml` | `_targets/` | Reads staged `data/processed/*.qs2` via `format = "file"` hash tracking. Runs taxonomy rollup, `plot_id`-grouped spatial block CV, 3-engine hurdle ensembles (`ranger` + `lightgbm` + `xgboost`), community evaluation, and block-streamed 30 m COG prediction in **~34 seconds** offline. |

### Incremental Extraction

Stage A wraps slow remote extractions in `extract_incremental_covariate()` (`R/staging.R`). When you expand the observation window (e.g., lowering `landsat_extract_min_year` from `2022` to `2018`) or add new Western states, only missing `(source, source_plot_id, obs_year)` rows are fetched—previously staged plot-years are never re-downloaded.

## Handling FIA Public Coordinate Privacy

True FIA plot coordinates are federally protected under 7 U.S.C. § 2276. Rather than attempting coordinate recovery, `vmap` combines four privacy-compliant mitigations:

1. **Public-land FIA filter (`fia_ownership_groups: [10, 20, 30]`):** Excludes private-land FIA plots (`OWNGRPCD = 40`), eliminating within-county coordinate swapping while retaining **75.2%** of forested FIA visits in the Southern Rockies.
2. **Published FIA plot topography (`use_fia_plot_topo: true`):** Substitutes FIA's field-recorded `PLOT.ELEV`, `COND.SLOPE`, and `COND.ASPECT` (plus recomputed McCune & Keon Heat Load Index `hli`) during training, falling back to 3DEP where `NA`. Wall-to-wall 30 m prediction uses 3DEP in identical units.
3. **Configurable focal Landsat buffer (`fuzzed_landsat_buffer_m`):** Enables testing 30 m point vs. focal neighborhood spectral summaries for fuzzed plots in CV.
4. **Precision-stratified validation:** Reports spatial CV metrics separately on `exact` (BLM AIM / NEON) vs. `fuzzed` (public FIA) plots.

## Model Versioning (`pins`) & Experiment Ledger

At the end of every Stage B run (`targets::tar_make()`), the `tree_model_registry` target calls `register_model_run()` (`R/model_registry.R`) to maintain two complementary tracking layers:

1. **Versioned `pins` Model Board (`outputs/model_board/`, git-ignored):** Writes a `qs2`-compressed, privacy-safe bundle (all fitted recipes, portable `ranger`/`lightgbm`/`xgboost` models, calibration constants, `config/model.yml`, `sessionInfo()`, git SHA, and MD5 data fingerprint—with all plot-level prediction tables stripped). Old versions are automatically pruned to `registry$max_versions` (`10` by default).
2. **Append-Only Experiment Ledger (`experiments/runs.csv`, git-tracked):** Appends one summary row per unique pin version (skipping duplicates if model hashes did not change), which feeds the live Pilot Iteration Progression table in the Southern Rockies report automatically.

```r
# List saved model versions & load a specific bundle for prediction
b <- open_model_board("outputs/model_board")
pins::pin_versions(b, "vmap_trees_sr")
bundle <- load_model_bundle("vmap_trees_sr", version = NULL)
```

## Common Commands

```bash
# Run unit tests
Rscript -e 'testthat::test_local()'

# Run Stage B offline modeling & prediction (~35 s)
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

Pushing `docs/` changes to `main` triggers `.github/workflows/deploy-docs.yml` to build and publish directly to **GitHub Pages** (enable once under **Settings → Pages → Source: GitHub Actions**).
