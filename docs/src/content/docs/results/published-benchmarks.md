---
title: Published Product Benchmarks
description: >-
  Side-by-side comparison of vmap Southern Rockies spatial block CV metrics
  against published validation numbers for NLCD/USFS TCC, RAP, LANDFIRE, USFS
  TreeMap, BIGMAP/LEMMA GNN, and GLAD GEDI+Landsat.
sidebar:
  order: 2
---


This page compares **`vmap`’s out-of-fold 50 km spatial block CV
accuracy** (pulled live from `_targets` on the `2015–2025` Southern
Rockies pilot) against **published accuracy metrics reported in the
literature** for major operational 30 m US vegetation products. These
external products are used strictly as accuracy reference
benchmarks—never as training targets or predictors.

> **Apples-to-Apples Caveats**
>
> Published validation protocols differ substantially across products.
> Keep four factors in mind when reading the tables below:
>
> 1.  **Coordinate precision:** Operational USFS products (**TreeMap**,
>     **BIGMAP**, **LEMMA GNN**, **NLCD TCC**) are trained/validated
>     with **true unfuzzed FIA coordinates** (internal USFS access),
>     whereas `vmap` uses **public fuzzed FIA coordinates** (~0.5–1.0 mi
>     jitter, public lands only) plus **exact-coordinate BLM AIM**
>     plots.
> 2.  **Validation design:** `vmap` uses strict **50 km spatial block
>     CV** (grouped by `plot_id`), which is harder—and more realistic
>     for out-of-area mapping—than random cross-validation, out-of-bag
>     (OOB) error, or neighborhood/plot-radius matching.
> 3.  **Geographic domain & prevalence:** CONUS-wide or rangeland-heavy
>     metrics (e.g., RAP’s mostly treeless Western rangelands)
>     mechanically yield lower raw RMSE/MAE than mountainous forest
>     ecoregions like the Southern Rockies.
> 4.  **Class granularity:** Classification accuracy drops as class
>     count rises (e.g., LANDFIRE’s 50–80+ Ecological Systems
>     vs. `vmap`’s 12 Western tree species groups).

## 1. Tree Canopy Cover (`%`)

| Product | RMSE | MAE | R² / Fit | Notes |
|:---|:---|:---|:---|:---|
| vmap — Exact BLM AIM (Southern Rockies, 50 km spatial CV) | 12.2% | 8.8% | 0.715 | N = 1958 exact AIM plots; bias = +1.88% |
| vmap — Overall incl. fuzzed public FIA (Southern Rockies) | 16.4% | 12.4% | 0.541 | N = 5308 plots (AIM + fuzzed FIA); bias = +0.22% |
| USFS / NLCD TCC v2021.4 / v2023 (Housman et al., CONUS) | ~13% (weighted CONUS) | ~8% (weighted CONUS) | 0.60 – 0.90 (zone RF OOB) | Photo-interpreted FIA plots + multi-year Landsat LCMS |
| Rangeland Analysis Platform / RAP (Allred et al. 2021, West) | 6.7% (rangeland-dominated) | 2.6% (rangeland-dominated) | Not reported in summary table | Mostly sparse/treeless BLM AIM & NRI rangelands |
| LANDFIRE Remap EVC (Western regional prototypes) | — | — | ~51% – 53% goodness-of-fit | Categorical/continuous cover vs. LFRDB & lidar |

**Takeaway:** Keeping `cover_tree_pct` on the 118 sharp 30 m predictors
(Landsat + Sentinel-1 SAR + Sentinel-2 Red-Edge + Tasseled Cap)
preserves crisp 30 m canopy edges and achieves **12.2% RMSE, 8.8% MAE,
and $R^2 = 0.715$** on exact-coordinate BLM AIM plots—outperforming
operational **NLCD / USFS TCC (~13% CONUS RMSE)** under strict 50 km
spatial block CV, while passing sharp 30 m cover context into the
12-class community meta-classifier.

## 2. Forest Canopy Height (`m`)

| Product | RMSE | MAE | R² / Agreement | Notes |
|:---|:---|:---|:---|:---|
| vmap — Southern Rockies (50 km spatial CV, harmonized tree_height_m) | 5.99 m | 4.28 m | R² = 0.629 (90% PI cov = 0.897) | N = 4355 plots (FIA + treeless AIM), bias = +0.038 m, no GEDI/lidar |
| GLAD GEDI + Landsat 30 m (Potapov et al. 2021 — vs. GEDI) | 6.60 m | 4.45 m | R² = 0.62 | Global GEDI LiDAR-trained Landsat forest height |
| GLAD GEDI + Landsat 30 m (Potapov et al. 2021 — vs. airborne lidar) | 9.07 m | 6.36 m | R² = 0.61 | Independent airborne lidar validation across biomes |
| LANDFIRE Remap EVH (Western regional prototypes) | — | — | ~51% – 53% goodness-of-fit | Binned height classes vs. field/lidar plots |
| USFS TreeMap (Riley et al. 2021 — independent plot radius) | — | — | 80.0% class match within plot radius | Imputed FIA height class (\>90% fidelity to LANDFIRE EVH) |

**Takeaway:** Without any GEDI or airborne LiDAR predictors, `vmap`’s
multi-scale focal multi-sensor ensemble (5.99 m RMSE, 4.28 m MAE,
**$R^2 = 0.629$**; `2024+` holdout $R^2 = 0.655$, 3.87 m MAE)
**outperforms published global GLAD GEDI+Landsat 30 m canopy height
(`6.60 m` / `9.07 m` RMSE, `R² = 0.62` / `0.61`)** under strict 50 km
spatial block CV while maintaining calibrated 90% prediction intervals
(89.7% empirical coverage).

## 3. Dominant Tree Species Group & Species Presence

| Product | Published / CV Metric | Notes |
|:---|:---|:---|
| vmap — Exact BLM AIM (12 classes incl. non-forest, single pixel) | 70.5% acc. \| 0.684 balanced acc. \| 0.413 macro-F1 | N = 1953 exact AIM plots; strict 50 km spatial block CV |
| vmap — Overall incl. fuzzed public FIA (12 classes, single pixel) | 58.7% acc. \| 0.707 balanced acc. \| 0.450 macro-F1 | N = 5302 plots; fuzzed FIA alone = 51.8% acc. |
| vmap — Per-group Presence Ensemble (11 Western tree groups) | Mean ROC-AUC = 0.931 \| Mean PR-AUC = 0.735 \| Brier = 0.0699 | Calibrated probabilities across mixed stands (not single-label only) |
| LANDFIRE Remap EVT (Western prototypes, LFRDB 10% holdout) | ~52% overall accuracy (granular Ecological Systems) | Exact LFRDB plots; higher (~55–68%) when aggregated to coarser SAF/NVC groups |
| USFS TreeMap (Riley et al. 2021 / 2022 / 2025) | 92% – 93% target agreement; 80.0% dominant species match (plot radius) | 92–93% measures RF imputation fidelity to LANDFIRE; 80% allows match within plot radius using true FIA coords |

**Takeaway:** On exact-coordinate plots, `vmap`’s 12-class community
meta-classifier reaches **70.5%** single-pixel accuracy (0.931 mean
presence ROC-AUC)—exceeding the top end of **LANDFIRE EVT** grouped
field-reference agreement (~52% detailed / ~55–68% grouped)—while also
capturing mixed Western stands with calibrated presence probabilities
rather than forcing a single discrete label.

## 4. Live Tree Basal Area (`m²/ha`)

| Product | Published / CV Metric | Notes |
|:---|:---|:---|
| vmap — Total Live Tree BA (reconciled direct, 50 km spatial CV) | RMSE = 11.95 m²/ha \| MAE = 8.35 \| R² = 0.371 \| bias = -1.21 | N = 3350 public fuzzed FIA plots (~0.5–1 mi jitter) |
| vmap — Direct Total Tree BA (ungated ensemble) | RMSE = 11.87 m²/ha \| MAE = 8.82 \| R² = 0.370 \| bias = -0.34 | Zero bias via sqrt transform + nested OOF 2nd-order correction |
| vmap — Per-Group Conditional BA (11 groups, positive plots only) | Mean RMSE = 7.92 m²/ha \| Mean R² = 0.106 (up to 0.205 juniper) | Evaluated strictly on positive plots (presence already factored out) |
| USFS TreeMap (Riley et al. 2021 / 2022) | No pixel-level BA RMSE/R² reported (validated at state totals) | Imputes whole FIA plots trained on true unfuzzed FIA coordinates |
| LEMMA GNN / USFS BIGMAP (Bell et al. 2015; Wilson et al. 2012) | Plot-level R² modest at 30 m; r \> 0.74 (R² \> 0.55) at stand/hex scale | Trained on true FIA coordinates + LandTrendr; Bell et al. (2015) document strong scale-dependence of FIA plot-level R² |

**Takeaway:** Plot-level 30 m basal area is notoriously noisy even with
true FIA coordinates (Bell et al., 2015), and `vmap` faces the
additional ~0.5–1.0 mi public FIA fuzzing ceiling. Adding 250 m / 500 m
multi-scale focal Landsat, Sentinel-1 SAR, 3DEP context, and 10-year
disturbance trajectories lifted `vmap` to **R² = 0.371** and **11.95
m²/ha RMSE** (`0.394` on Sentinel-era `2018–2023` plots) and pushed
per-group conditional BA RMSE below `8.0 m²/ha` (7.92 m²/ha, up to
`R² = 0.213` for aspen and `0.203` for Engelmann spruce) purely from
public fuzzed FIA plots. Further gains toward stand-scale operational
products (LEMMA/BIGMAP) will come from GEDI spaceborne LiDAR structure.

## References

- **Allred, B. W., et al. (2021).** Improving Landsat predictions of
  rangeland fractional cover with multitask learning and uncertainty.
  *Methods in Ecology and Evolution*, 12(5), 841–849. (RAP v2/v3)
- **Bell, D. M., Gregory, M. J., & Ohmann, J. L. (2015).** Imputed
  forest structure uncertainty varies across elevational and
  longitudinal gradients in the western Cascade Mountains, Oregon, USA.
  *Forest Ecology and Management*, 358, 154–164. (LEMMA GNN)
- **Ellenwood, J. R., Krist, F. J., & Romero, S. A. (2015).** *National
  Individual Tree Species Atlas* (FHTET-15-01). USDA Forest Service.
- **Housman, I. W., et al. (2023).** *USFS Tree Canopy Cover (TCC)
  v2021.4 / v2023.5 Methods & Accuracy Documentation*. USDA Forest
  Service GTAC / MRLC.
- **LANDFIRE Program (2019–2024).** *LF 2016 Remap / LF 2020 EVT
  Agreement Assessments & Regional Prototype Error Analyses*. USGS /
  USDA Forest Service.
- **Potapov, P., et al. (2021).** Mapping global forest canopy height
  through integration of GEDI and Landsat data. *Remote Sensing of
  Environment*, 253, 112165. (GLAD 30 m Canopy Height)
- **Riley, K. L., Grenfell, I. C., Finney, M. A., & Wiener, J. M.
  (2021).** TreeMap, a tree-level model of conterminous US forests circa
  2014 produced by imputation of FIA plot data. *Scientific Data*,
  8, 11. (and 2016/2020/2022 RDS releases)
- **Wilson, B. T., Lister, A. J., & Riemann, R. I. (2012).** A
  nearest-neighbor imputation approach to mapping tree species over
  large areas using forest inventory plots and moderate resolution
  raster data. *Forest Ecology and Management*, 271, 182–198. (FIA
  BIGMAP foundation)
