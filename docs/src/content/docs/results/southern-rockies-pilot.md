---
title: Southern Rockies Pilot Results
description: >-
  Spatial block CV validation for the 11-group tree species hurdle ensemble,
  multi-model stacking comparison, and harmonized tree canopy cover baseline.
sidebar:
  order: 1
---


This report is rendered directly from the `vmap` `{targets}` store via
Quarto (`docs/quarto/results/southern-rockies-pilot.qmd`) into Astro
Markdown. All validation metrics use **50 km `plot_id`-grouped spatial
block cross-validation** (zero remeasurement leakage) on the **Southern
Rockies EPA Level III ecoregion (`US_L3CODE = 21`)** using `2022–2025`
public-land FIA (`OWNGRPCD` 10/20/30) and exact-coordinate BLM AIM plots
(`N = 2,092` visits for tree species; `2,571` visits for structural
baselines) with **4-season Landsat C2 L2 phenology** (`spring`,
`summer`, `fall`, `winter` + 4 seasonal delta indices), 3DEP + HLI (with
FIA published topography override on FIA training rows), **annual &
seasonal PRISM bioclimatics**, SoilGrids, and MTBS fire history.

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| equal_blend  |        0.896 |       0.636 |     0.0791 |         0.259 |
| convex_stack |        0.893 |       0.625 |     0.0794 |         0.260 |
| xgboost      |        0.897 |       0.623 |     0.0821 |         0.272 |
| ranger       |        0.882 |       0.604 |     0.0834 |         0.273 |
| lightgbm     |        0.902 |       0.634 |     0.0870 |         0.377 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.260`, `Brier = 0.0794`) and
`equal_blend` (`log-loss = 0.259`, `PR-AUC = 0.636`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 175 | 0.963 | 0.835 | 0.0521 | 0.813 | 6.43 | 0.883 |
| Western oak | 148 | 0.928 | 0.638 | 0.0700 | 0.692 | 7.46 | 0.881 |
| Ponderosa / Jeffrey pine | 141 | 0.918 | 0.610 | 0.0724 | 0.695 | 8.95 | 0.898 |
| Engelmann / blue spruce | 277 | 0.918 | 0.749 | 0.1011 | 0.693 | 11.55 | 0.902 |
| Subalpine fir | 223 | 0.913 | 0.740 | 0.0930 | 0.659 | 7.69 | 0.894 |
| Lodgepole pine | 146 | 0.891 | 0.606 | 0.0791 | 0.620 | 10.48 | 0.897 |
| Douglas-fir | 180 | 0.882 | 0.608 | 0.0937 | 0.620 | 6.90 | 0.874 |
| Quaking aspen | 270 | 0.878 | 0.692 | 0.1149 | 0.622 | 10.50 | 0.880 |
| Western juniper | 264 | 0.867 | 0.708 | 0.1054 | 0.590 | 8.87 | 0.886 |
| White / grand fir | 52 | 0.841 | 0.370 | 0.0386 | 0.567 | 8.16 | 0.891 |
| High-elevation five-needle pines | 70 | 0.821 | 0.320 | 0.0529 | 0.491 | 7.28 | 0.889 |

### Community Dominant Tree Group & Coordinate Precision Diagnostics

Deriving the 12-class dominant tree group
($\arg\max_g \widehat{\text{BA}}_g$, gated to `non_forest` when
$\max_g \hat{p}_g < 0.25$) illustrates the measurable impact of FIA
coordinate fuzzing:

| Stratum                  |    N | Accuracy | Macro-F1 | Balanced Accuracy |
|:-------------------------|-----:|---------:|---------:|------------------:|
| Overall                  | 1304 |    0.517 |     0.36 |             0.665 |
| coord_precision = exact  |  546 |    0.619 |     0.40 |             0.687 |
| coord_precision = fuzzed |  758 |    0.443 |     0.32 |             0.644 |

Exact-coordinate BLM AIM plots achieve **61.9%** 12-class accuracy
(0.687 balanced accuracy) compared to **44.3%** on fuzzed public FIA
plots.

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.57 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **12.39
m²/ha** ($R^2 = 0.331$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 759 | 12.63 | 9.87 | 0.308 | 1.213 |
| Reconciled direct total BA (non-forest gated) | 759 | 12.39 | 9.08 | 0.331 | -0.885 |
| Direct total BA ensemble (ungated) | 759 | 12.34 | 9.51 | 0.327 | -0.007 |

## 3. Structural Baselines & Cross-Protocol Harmonization Fix

Separating harmonized tree canopy cover (`cover_tree_pct`: BLM AIM
`FH_TreeCover` + FIA `LIVE_CANOPY_CVR_PCT`) from unharmonized
`canopy_cover_pct` (which previously mixed AIM total foliar cover with
FIA tree-only cover) eliminated the severe cross-protocol source bias:

| Target                          | Source  |    N |  RMSE |    R² |   Bias | 90% Coverage |
|:--------------------------------|:--------|-----:|------:|------:|-------:|-------------:|
| canopy_cover_pct (unharmonized) | blm_aim |  548 | 29.07 | 0.124 | -23.79 |        0.858 |
| canopy_cover_pct (unharmonized) | fia     | 1123 | 23.75 | 0.239 |  10.90 |        0.981 |
| cover_tree_pct (harmonized)     | blm_aim |  548 | 13.69 | 0.607 |   0.97 |        0.982 |
| cover_tree_pct (harmonized)     | fia     | 1123 | 19.48 | 0.351 |   0.09 |        0.938 |
| canopy_height_m                 | blm_aim |  529 |  5.83 | 0.431 |   4.30 |        0.900 |
| canopy_height_m                 | fia     |  721 |  6.27 | 0.347 |  -2.61 |        0.921 |

![](southern-rockies-pilot_files/figure-commonmark/cover-harmonization-1.png)

## 4. Wall-to-Wall 30 m Smoke-Tile Prediction (Niwot Ridge, CO)

The 9 km × 9 km smoke tile near Niwot Ridge, CO (`300 × 300 = 90,000`
aligned `EPSG:5070` 30 m pixels) was streamed through all 11 fitted
3-engine hurdle ensembles to produce Cloud-Optimized GeoTIFFs
(`tree_presence_prob_2024.tif`, `tree_expected_ba_2024.tif`,
`tree_community_2024.tif`).

![](southern-rockies-pilot_files/figure-commonmark/niwot-smoke-map-1.png)

| Predicted Group                     | Pixels (30 m) | Area (%) |
|:------------------------------------|--------------:|---------:|
| Engelmann / blue spruce             |         68565 |     76.2 |
| Non-forest / no dominant tree group |         15520 |     17.2 |
| Quaking aspen                       |          2452 |      2.7 |
| Lodgepole pine                      |          1511 |      1.7 |
| Subalpine fir                       |          1460 |      1.6 |
| Douglas-fir                         |           367 |      0.4 |
| Ponderosa / Jeffrey pine            |           122 |      0.1 |
| High-elevation five-needle pines    |             3 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

## Key Takeaways & Next Experiments

1.  **4-Season Phenology + Seasonal PRISM Impact:** Adding `spring`,
    `fall`, and `winter` Landsat + seasonal PRISM lifted
    exact-coordinate 12-class dominant-group accuracy from **56.2% →
    61.9%** and mean presence PR-AUC from **0.600 → 0.636**
    (`pinyon_pine` `0.835`, `juniper` `0.708`, `western_oak` `0.638`).
2.  **Stage 2 BA Tuning Impact:** Regularized `sqrt(BA)` + nested OOF
    second-order bias correction + direct total-BA compositional
    reconciliation cut mean conditional BA RMSE (`8.89 → 8.57 m²/ha`),
    cut Total BA RMSE (`13.6 → 12.4 m²/ha`), raised Total BA $R^2$
    (`0.296 → 0.331`), and eliminated the `-4.7 m²/ha` systematic
    downward bias (`-0.007 m²/ha` ungated / `-0.89 m²/ha` gated).
3.  **Next high-leverage steps:**
    - Incrementally backfill `2018–2021` plot-years via
      `_targets_data.R` (2.3× more unique public FIA plots:
      `1,099 → 2,560`) to strengthen per-species conditional BA sample
      sizes.
    - Replicate the same `config/*_species_groups.yml` + hurdle ensemble
      pipeline for **Western US shrub species groups** (leveraging
      exact-coordinate BLM AIM foliar cover).
