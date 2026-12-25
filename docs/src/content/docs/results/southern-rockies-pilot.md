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
Rockies EPA Level III ecoregion (`US_L3CODE = 21`)** using
**`2018–2025`** public-land FIA (`OWNGRPCD` 10/20/30) and
exact-coordinate BLM AIM plots (`N = 5,718` total plot visits; `3,755`
training visits with `2024+` temporal holdout) with **4-season Landsat
C2 L2 phenology** (`spring`, `summer`, `fall`, `winter` + 4 seasonal
delta indices), 3DEP + HLI (with FIA published topography override on
FIA training rows), **annual & seasonal PRISM bioclimatics**, SoilGrids,
and MTBS fire history.

### Pilot Iteration Progression (Spatial Block CV)

| Iteration | Presence ROC-AUC | Presence PR-AUC | Cond. BA RMSE | Total BA RMSE | 12-Class Dominant Acc. (Exact AIM) |
|:---|:--:|:--:|:--:|:--:|:--:|
| 1\. Summer-only (`2022–2025`, `log1p`) | 0.891 | 0.595 | 8.87 m²/ha | 13.6 m²/ha | 48.6% (56.2%) |
| 2\. + 4-Season Landsat & Seasonal PRISM | 0.893 | 0.625 | 8.89 m²/ha | 13.6 m²/ha | 51.2% (61.2%) |
| 3\. + Stage 2 `sqrt` + Reg. + Total-BA Reconcile | 0.893 | 0.625 | 8.57 m²/ha | 12.4 m²/ha | 51.7% (61.9%) |
| 4\. **+ `2018–2021` Backfill (`5,718` plots)** | **0.915** | **0.676** | **8.27 m²/ha** | **12.5 m²/ha** | **54.6% (64.2%)** |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.915 |       0.676 |     0.0752 |         0.244 |
| equal_blend  |        0.915 |       0.680 |     0.0754 |         0.245 |
| xgboost      |        0.916 |       0.674 |     0.0762 |         0.249 |
| ranger       |        0.902 |       0.651 |     0.0807 |         0.263 |
| lightgbm     |        0.918 |       0.679 |     0.0823 |         0.318 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.244`, `Brier = 0.0752`) and
`equal_blend` (`log-loss = 0.245`, `PR-AUC = 0.680`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 530 | 0.964 | 0.849 | 0.0508 | 0.802 | 6.83 | 0.886 |
| Western oak | 434 | 0.941 | 0.719 | 0.0631 | 0.737 | 5.55 | 0.894 |
| Subalpine fir | 683 | 0.931 | 0.772 | 0.0874 | 0.718 | 7.45 | 0.899 |
| Ponderosa / Jeffrey pine | 435 | 0.930 | 0.681 | 0.0683 | 0.734 | 7.65 | 0.898 |
| Engelmann / blue spruce | 845 | 0.929 | 0.799 | 0.0958 | 0.727 | 11.06 | 0.894 |
| Lodgepole pine | 445 | 0.924 | 0.667 | 0.0739 | 0.700 | 10.65 | 0.889 |
| Western juniper | 728 | 0.897 | 0.756 | 0.0927 | 0.638 | 9.46 | 0.882 |
| Quaking aspen | 827 | 0.897 | 0.721 | 0.1121 | 0.647 | 9.86 | 0.892 |
| Douglas-fir | 561 | 0.897 | 0.679 | 0.0908 | 0.653 | 7.61 | 0.892 |
| White / grand fir | 148 | 0.895 | 0.387 | 0.0364 | 0.671 | 8.14 | 0.876 |
| High-elevation five-needle pines | 232 | 0.860 | 0.404 | 0.0562 | 0.580 | 6.73 | 0.877 |

### Community Dominant Tree Group & Coordinate Precision Diagnostics

Deriving the 12-class dominant tree group
($\arg\max_g \widehat{\text{BA}}_g$, gated to `non_forest` when
$\max_g \hat{p}_g < 0.25$) illustrates the measurable impact of FIA
coordinate fuzzing:

| Stratum                  |    N | Accuracy | Macro-F1 | Balanced Accuracy |
|:-------------------------|-----:|---------:|---------:|------------------:|
| Overall                  | 3755 |    0.546 |    0.406 |             0.686 |
| coord_precision = exact  | 1536 |    0.642 |    0.395 |             0.685 |
| coord_precision = fuzzed | 2219 |    0.479 |    0.389 |             0.675 |

Exact-coordinate BLM AIM plots achieve **64.2%** 12-class accuracy
(0.685 balanced accuracy) compared to **47.9%** on fuzzed public FIA
plots.

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.27 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **12.51
m²/ha** ($R^2 = 0.311$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 2220 | 12.56 | 9.54 | 0.304 | 0.754 |
| Reconciled direct total BA (non-forest gated) | 2220 | 12.51 | 9.05 | 0.311 | -0.991 |
| Direct total BA ensemble (ungated) | 2220 | 12.49 | 9.49 | 0.306 | -0.252 |

## 3. Structural Baselines & Cross-Protocol Harmonization Fix

Separating harmonized tree canopy cover (`cover_tree_pct`: BLM AIM
`FH_TreeCover` + FIA `LIVE_CANOPY_CVR_PCT`) from unharmonized
`canopy_cover_pct` (which previously mixed AIM total foliar cover with
FIA tree-only cover) eliminated the severe cross-protocol source bias:

| Target                          | Source  |    N |  RMSE |    R² |   Bias | 90% Coverage |
|:--------------------------------|:--------|-----:|------:|------:|-------:|-------------:|
| canopy_cover_pct (unharmonized) | blm_aim | 1540 | 27.54 | 0.132 | -22.10 |        0.878 |
| canopy_cover_pct (unharmonized) | fia     | 3278 | 23.08 | 0.247 |  10.07 |        0.979 |
| cover_tree_pct (harmonized)     | blm_aim | 1540 | 13.75 | 0.642 |   1.25 |        0.973 |
| cover_tree_pct (harmonized)     | fia     | 3278 | 18.77 | 0.385 |  -0.08 |        0.945 |
| canopy_height_m                 | blm_aim | 1521 |  5.72 | 0.478 |   4.25 |        0.891 |
| canopy_height_m                 | fia     | 2173 |  6.06 | 0.356 |  -2.31 |        0.920 |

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
| Engelmann / blue spruce             |         62438 |     69.4 |
| Non-forest / no dominant tree group |         13696 |     15.2 |
| Lodgepole pine                      |          7903 |      8.8 |
| Subalpine fir                       |          3370 |      3.7 |
| Quaking aspen                       |          2442 |      2.7 |
| Douglas-fir                         |           148 |      0.2 |
| High-elevation five-needle pines    |             2 |      0.0 |
| Ponderosa / Jeffrey pine            |             1 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

## Key Takeaways & Next Experiments

1.  **4-Season Phenology + Seasonal PRISM + `2018–2021` Backfill:**
    Combining 4-season Landsat, seasonal PRISM, Stage 2 `sqrt`
    regularization + total-BA reconciliation, and the `2018–2021`
    incremental backfill (`5,718` total plots) lifted mean presence
    ROC-AUC to **0.915**, mean PR-AUC to **0.676**, exact-coordinate
    12-class dominant accuracy to **64.2%** (overall **54.6%**, macro-F1
    **0.406**), and dropped mean conditional BA RMSE to **8.27 m²/ha**
    (mean $R^2$ nearly doubled to `0.068–0.074`).
2.  **Structural baselines also strengthened:** `model_cover_tree`
    reached $R^2 = 0.486$ (`blm_aim` $R^2 = 0.642$) and
    `model_canopy_height` reached $R^2 = 0.554$ (`RMSE = 5.92 m`,
    `90.8%` PI coverage).
3.  **Next high-leverage steps:**
    - Replicate the same `config/*_species_groups.yml` + hurdle ensemble
      pipeline for **Western US shrub species groups** (leveraging
      exact-coordinate BLM AIM foliar cover).
    - Add an ingestion module for public exact-coordinate forest plots
      (e.g., **LANDFIRE Reference Database / LFRDB**) or test
      `fuzzed_landsat_buffer_m = 250/500` when scaling across all 11
      Western states.
