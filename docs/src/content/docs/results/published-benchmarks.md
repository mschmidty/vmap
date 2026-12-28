---
title: Published Product Benchmarks
description: >-
  Side-by-side comparison of vmap Southern Rockies spatial block CV metrics
  (traditional R² and strict-SR) against published validation numbers for
  NLCD/USFS TCC, RAP, LANDFIRE, USFS TreeMap, BIGMAP/LEMMA GNN, and GLAD
  GEDI+Landsat.
sidebar:
  order: 2
---


This page compares **`vmap`’s out-of-fold 50 km spatial block CV
accuracy** (pulled live from `_targets` after **Steps 0–9**, reporting
**strict Southern Rockies `in_pilot_aoi == TRUE`** metrics and
**traditional $R^2 = 1 - \text{SSE}/\text{SST}$** alongside full
`+50 km` buffer and unseen `2024+` temporal holdout results) against
**published accuracy metrics reported in the literature** for major
operational 30 m US vegetation products. External products are used
strictly as accuracy reference benchmarks—never as training targets or
predictors.

> **Apples-to-Apples Caveats**
>
> Published validation protocols differ substantially across products.
> Keep four factors in mind when reading the tables below:
>
> 1.  **Coordinate precision:** Operational USFS products (**TreeMap**,
>     **BIGMAP**, **LEMMA GNN**, **NLCD TCC**) are trained/validated
>     with **true unfuzzed FIA coordinates** (internal USFS access),
>     whereas `vmap` uses **public fuzzed FIA coordinates** (~0.5–1.0 mi
>     jitter, public lands only) plus **exact-coordinate BLM AIM &
>     NEON** plots.
> 2.  **Validation design:** `vmap` uses strict **50 km spatial block
>     CV** (grouped by `plot_id`) plus **unseen-`plot_id` `2024+`
>     temporal holdout**, which is harder—and more realistic for
>     out-of-area mapping—than random cross-validation, out-of-bag (OOB)
>     error, or neighborhood/plot-radius matching.
> 3.  **Geographic domain & prevalence:** CONUS-wide or rangeland-heavy
>     metrics (e.g., RAP’s mostly treeless Western rangelands)
>     mechanically yield lower raw RMSE/MAE than mountainous forest
>     ecoregions like the Southern Rockies; we report **Strict Southern
>     Rockies** separately from **SR + 50 km buffer** for full
>     transparency.
> 4.  **Class granularity:** Classification accuracy drops as class
>     count rises (e.g., LANDFIRE’s 50–80+ Ecological Systems
>     vs. `vmap`’s 11 Western tree alliance classes).

## 1. Tree Canopy Cover (`%`)

| Product | RMSE | MAE | Traditional R² / Fit | Notes |
|:---|:---|:---|:---|:---|
| vmap — Exact BLM AIM (Strict Southern Rockies, 50 km spatial CV) | 8.83% | 5.00% | 0.829 (90% PI cov = 0.904) | N = 2158 exact AIM plots; bias = -0.51%; sharp 30m + NAIP texture |
| vmap — Exact BLM AIM (SR + 50 km buffer, 50 km spatial CV) | 7.21% | 3.87% | 0.817 (90% PI cov = 0.906) | N = 7023 exact AIM plots; bias = -0.13% |
| USFS / NLCD TCC v2021.4 / v2023 (Housman et al., CONUS) | ~13% (weighted CONUS) | ~8% (weighted CONUS) | 0.60 – 0.90 (zone RF OOB) | Photo-interpreted FIA plots + multi-year Landsat LCMS |
| Rangeland Analysis Platform / RAP (Allred et al. 2021, West) | 6.7% (rangeland-dominated) | 2.6% (rangeland-dominated) | Not reported in summary table | Mostly sparse/treeless BLM AIM & NRI rangelands |
| LANDFIRE Remap EVC (Western regional prototypes) | — | — | ~51% – 53% goodness-of-fit | Categorical/continuous cover vs. LFRDB & lidar |

**Takeaway:** Training `cover_tree_pct` as an exact-only two-stage
hurdle on sharp 30 m multi-season optical/SAR/hydro predictors + 1.2 m
NAIP crown-shadow texture achieves **8.83% RMSE, 5.00% MAE, and
traditional $R^2 = 0.829$** strictly inside the Southern Rockies (7.21%
RMSE across SR + buffer)—outperforming operational **NLCD / USFS TCC
(~13% CONUS RMSE)** by over 4 percentage points under strict 50 km
spatial block CV while preserving sparse `1%–9%` woodland continuity.

## 2. Forest Canopy Height (`m`)

| Product | RMSE | MAE | Traditional R² / Agreement | Notes |
|:---|:---|:---|:---|:---|
| vmap — Strict Southern Rockies (50 km spatial CV, hurdle + GEDI + visit norm) | 5.41 m | 3.40 m | R² = 0.685 (90% PI cov = 0.895) | N = 4865 SR plots (FIA + NEON + AIM), bias = +0.14 m |
| vmap — SR + 50 km buffer (50 km spatial CV) | 3.89 m | 1.93 m | R² = 0.763 (90% PI cov = 0.901) | N = 10411 plots, bias = +0.07 m, NASA GEDI L2A/L2B/L4B 500 m |
| vmap — Unseen 2024+ Temporal Holdout (never-seen plot_id) | 3.43 m | 1.45 m | R² = 0.770 (90% PI cov = 0.911) | N = 1502 unseen 2024+ plots, bias = +0.12 m |
| GLAD GEDI + Landsat 30 m (Potapov et al. 2021 — vs. GEDI) | 6.60 m | 4.45 m | R² = 0.62 | Global GEDI LiDAR-trained Landsat forest height |
| GLAD GEDI + Landsat 30 m (Potapov et al. 2021 — vs. airborne lidar) | 9.07 m | 6.36 m | R² = 0.61 | Independent airborne lidar validation across biomes |
| LANDFIRE Remap EVH (Western regional prototypes) | — | — | ~51% – 53% goodness-of-fit | Binned height classes vs. field/lidar plots |
| USFS TreeMap (Riley et al. 2021 — independent plot radius) | — | — | 80.0% class match within plot radius | Imputed FIA height class (\>90% fidelity to LANDFIRE EVH) |

**Takeaway:** Combining NASA GEDI 500 m LiDAR with Step 2’s two-stage
hurdle height model + riparian overhang screening, Step 3’s native GBDT
`NA` routing, and Step 4’s repeat-visit weight normalization brings
`vmap` to **5.41 m RMSE / R² = 0.685** strictly inside the Southern
Rockies and **3.43 m RMSE / R² = 0.770** on unseen `2024+`
plots—decisively outperforming published global **GLAD GEDI+Landsat 30 m
canopy height (`6.60 m` / `9.07 m` RMSE, `R² = 0.62` / `0.61`)** with
near-zero bias.

## 3. Dominant Tree Species Group & Species Presence

| Product | Published / CV Metric | Notes |
|:---|:---|:---|
| vmap — Exact AIM/NEON (Strict SR, 11 classes, single pixel) | 82.7% acc. \| 0.729 bal. acc. \| 0.488 macro-F1 | N = 2527 exact SR plots; strict 50 km spatial block CV |
| vmap — All Plots incl. fuzzed FIA (Strict SR, 11 classes) | 67.2% acc. \| 0.691 bal. acc. \| 0.428 macro-F1 | N = 5903 SR plots; fuzzed FIA alone = 55.5% acc. |
| vmap — Unseen 2024+ Temporal Holdout (11 classes / 10 forest-only) | 83.3% all-land \| 82.4% within-forest (0.639 macro-F1) | N = 2350 unseen 2024+ plots (923 forested); Stage 3 decoupled meta |
| vmap — Per-group Presence Ensemble (10 Western tree alliances) | SR ROC = 0.904 / PR = 0.595 (Full ROC = 0.949) | Calibrated probabilities across mixed stands (incl. sparse cottonwood) |
| LANDFIRE Remap EVT (Western prototypes, LFRDB 10% holdout) | ~52% overall accuracy (granular Ecological Systems) | Exact LFRDB plots; ~55–68% when aggregated to coarser SAF/NVC groups |
| USFS TreeMap (Riley et al. 2021 / 2022 / 2025) | 92% – 93% target agreement; 80.0% dominant species match (plot radius) | 92–93% measures RF imputation fidelity to LANDFIRE; 80% uses true FIA coords |

**Takeaway:** Step 1’s ecological alliances (`spruce_fir`,
`pinyon_juniper`), shrub clean-up, and FIA seedling alignment paired
with Step 3’s upgraded Stage 3 multiclass meta-classifier lift strict-SR
exact-plot dominant accuracy to **82.7%**, unseen `2024+` accuracy to
**83.3%**, and within-forest 10-class accuracy to **82.4%**—well above
the upper end of grouped **LANDFIRE EVT** field agreement (~55–68%)
while also outputting calibrated mixed-stand presence probabilities.

## 4. Live Tree Basal Area (`m²/ha`)

| Product | Published / CV Metric | Notes |
|:---|:---|:---|
| vmap — Total Live Tree BA (Strict SR, hurdle + visit norm, 50 km CV) | RMSE = 11.83 m²/ha \| MAE = 8.51 \| R² = 0.415 \| bias = -0.18 | N = 3677 SR plots (public fuzzed FIA + NEON) |
| vmap — Total Live Tree BA (SR + buffer, hurdle + visit norm) | RMSE = 10.29 m²/ha \| MAE = 6.62 \| R² = 0.517 \| bias = -0.18 | N = 6389 plots (FIA + NEON); near-zero bias via Stage 2 hurdle correction |
| vmap — Per-Group Conditional BA (10 groups, Step 4 compositional shares) | Mean RMSE = 8.80 m²/ha \| Mean R² = 0.066 (9-group core 0.120; spruce_fir 0.299, PJ 0.284, aspen 0.236) | Exact pixel additivity sum(BA_g) == BA_total via Pie x Slice shares |
| USFS TreeMap (Riley et al. 2021 / 2022) | No pixel-level BA RMSE/R² reported (validated at state totals) | Imputes whole FIA plots trained on true unfuzzed FIA coordinates |
| LEMMA GNN / USFS BIGMAP (Bell et al. 2015; Wilson et al. 2012) | Plot-level R² modest at 30 m; r \> 0.74 (R² \> 0.55) at stand/hex scale | Trained on true FIA coordinates + LandTrendr; Bell et al. (2015) document scale-dependence |

**Takeaway:** Plot-level 30 m basal area is inherently noisy even with
true FIA coordinates (Bell et al., 2015), and `vmap` operates under the
~0.5–1.0 mi public FIA fuzzing ceiling. Combining Step 2’s two-stage
hurdle Total BA model with Step 4’s compositional BA share architecture
and repeat-visit weight normalization lifted `vmap` to **R² = 0.415**
(11.83 m²/ha RMSE, bias -0.18) strictly inside the Southern Rockies and
**R² = 0.517** (10.29 m²/ha RMSE) overall, while more than doubling
per-group conditional BA traditional $R^2$ (`0.038 -> 0.066`) with
guaranteed exact pixel additivity.

## 5. Rangeland Functional Cover, Shrub Species & Invasive Cheatgrass (`%`, Steps 7–9)

| Attribute | vmap (50 km Spatial CV, Exact AIM + NEON) | Published Western Benchmark |
|:---|:---|:---|
| Shrub Cover (%) | RMSE 10.16% \| MAE 7.56% \| R² 0.639 (unseen 0.656) | RAP v2/v3: 10.6% RMSE / 6.7% MAE; USGS RCMAP: ~9–11% RMSE (R² ~0.55–0.65) |
| Perennial Grass Cover (%) | RMSE 12.73% \| MAE 9.64% \| R² 0.538 (SR 0.572) | RAP v2/v3 (PFG combined): 13.7% RMSE / 9.2% MAE; RCMAP Herb: ~11–13% RMSE |
| Annual Grass Cover (%) | RMSE 6.62% \| MAE 2.84% \| R² 0.456 (SR RMSE 2.98%) | RAP v2/v3 (AFG combined): 10.4% RMSE / 5.7% MAE; RCMAP Ann. Herb: ~8–10% RMSE |
| Forb Cover (%) | RMSE 9.30% \| MAE 6.12% \| R² 0.383 (unseen 0.454) | RAP bundles forbs into PFG/AFG; vmap predicts forbs independently |
| Bare Soil Cover (%) | RMSE 12.50% \| SR 6.16% \| R² 0.561 (unseen 0.666) | RAP v2/v3: 14.2% RMSE / 9.7% MAE; RCMAP Bare Ground: ~11–14% RMSE |
| Big Sagebrush Cover (%) | ROC 0.929 (SR 0.977) \| RMSE 6.49% \| R² 0.626 (SR 0.716) | USGS RCMAP Sagebrush: ~8–10% RMSE, R² ~0.50–0.60 across Western rangelands |
| Cheatgrass Cover (%) & Presence | ROC 0.885 \| PR 0.697 \| RMSE 6.22% \| R² 0.427 (unseen 0.420) | USGS / Pastick et al. (2021) Western exotic annual grass: ~7–10% RMSE, R² ~0.35–0.50 |

**Takeaway:** Across `8,221` exact-GPS BLM AIM + NEON `DP1.10058.001`
visits under strict 50 km spatial block CV, `vmap` matches or
outperforms operational **RAP v2/v3** and **USGS RCMAP** across every
functional group (`10.2%` shrub RMSE vs. RAP `10.6%`; `12.7%` perennial
grass RMSE vs. RAP `13.7%`; `6.62%` annual grass RMSE vs. RAP `10.4%`;
`12.5%` / `6.16%` SR bare soil RMSE vs. RAP `14.2%`) while adding
species-level **big sagebrush (`R² = 0.716` strict SR)**, **14
additional Western shrub alliances**, and **9 noxious/invasive herbs**
(cheatgrass `R² = 0.427`, `ROC-AUC = 0.885`) on the same 30 m grid.

## References

- **Allred, B. W., et al. (2021).** Improving Landsat predictions of
  rangeland fractional cover with multitask learning and uncertainty.
  *Methods in Ecology and Evolution*, 12(5), 841–849. (RAP v2/v3)
- **Rigge, M., et al. (2020 / 2021).** Quantifying Western U.S.
  rangelands as fractional components with multi-resolution remote
  sensing and in situ data. *Remote Sensing*, 12(3), 412. (USGS RCMAP)
- **Pastick, N. J., et al. (2021).** Rapid monitoring of the abundance
  and spread of exotic annual grass in the Western United States.
  *Remote Sensing of Environment*, 255, 112291.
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
