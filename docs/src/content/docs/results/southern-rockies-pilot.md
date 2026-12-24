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
| Pinyon pine | 175 | 0.963 | 0.835 | 0.0521 | 0.813 | 6.74 | 0.867 |
| Western oak | 148 | 0.928 | 0.638 | 0.0700 | 0.692 | 7.54 | 0.864 |
| Ponderosa / Jeffrey pine | 141 | 0.918 | 0.610 | 0.0724 | 0.695 | 9.31 | 0.880 |
| Engelmann / blue spruce | 277 | 0.918 | 0.749 | 0.1011 | 0.693 | 12.31 | 0.893 |
| Subalpine fir | 223 | 0.913 | 0.740 | 0.0930 | 0.659 | 7.97 | 0.899 |
| Lodgepole pine | 146 | 0.891 | 0.606 | 0.0791 | 0.620 | 11.07 | 0.897 |
| Douglas-fir | 180 | 0.882 | 0.608 | 0.0937 | 0.620 | 6.99 | 0.889 |
| Quaking aspen | 270 | 0.878 | 0.692 | 0.1149 | 0.622 | 11.07 | 0.896 |
| Western juniper | 264 | 0.867 | 0.708 | 0.1054 | 0.590 | 9.02 | 0.899 |
| White / grand fir | 52 | 0.841 | 0.370 | 0.0386 | 0.567 | 8.35 | 0.891 |
| High-elevation five-needle pines | 70 | 0.821 | 0.320 | 0.0529 | 0.491 | 7.49 | 0.889 |

### Community Dominant Tree Group & Coordinate Precision Diagnostics

Deriving the 12-class dominant tree group
($\arg\max_g \widehat{\text{BA}}_g$, gated to `non_forest` when
$\max_g \hat{p}_g < 0.25$) illustrates the measurable impact of FIA
coordinate fuzzing:

| Stratum                  |    N | Accuracy | Macro-F1 | Balanced Accuracy |
|:-------------------------|-----:|---------:|---------:|------------------:|
| Overall                  | 1304 |    0.512 |    0.360 |             0.663 |
| coord_precision = exact  |  546 |    0.612 |    0.392 |             0.682 |
| coord_precision = fuzzed |  758 |    0.439 |    0.329 |             0.648 |

Exact-coordinate BLM AIM plots achieve **61.2%** 12-class accuracy
(0.682 balanced accuracy) compared to **43.9%** on fuzzed public FIA
plots.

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
| Engelmann / blue spruce             |         64484 |     71.6 |
| Non-forest / no dominant tree group |         15520 |     17.2 |
| Subalpine fir                       |          4052 |      4.5 |
| Quaking aspen                       |          2840 |      3.2 |
| Lodgepole pine                      |          2072 |      2.3 |
| Douglas-fir                         |           924 |      1.0 |
| Ponderosa / Jeffrey pine            |           108 |      0.1 |

## Key Takeaways & Next Experiments

1.  **4-Season Phenology + Seasonal PRISM Impact:** Adding `spring`,
    `fall`, and `winter` Landsat + seasonal PRISM lifted
    exact-coordinate 12-class dominant-group accuracy from **56.2% →
    61.2%**, mean presence PR-AUC from **0.600 → 0.636** (`pinyon_pine`
    `0.835`, `juniper` `0.708`, `western_oak` `0.638`), and total tree
    BA $R^2$ from **0.249 → 0.296**.
2.  **Stage 2 conditional BA bias & sample size:** Expected total BA
    still shows mild downward bias (`-4.7 m²/ha`) from `expm1()` on
    right-skewed `log1p(BA)` plus limited `2022–2023` positive sample
    sizes (`52–277` plots/group). Adding a Duan smearing correction and
    incrementally backfilling `2018–2021` plot-years via
    `_targets_data.R` are the highest-leverage next steps for BA.
3.  **Next taxonomic layer:** Replicate the same
    `config/*_species_groups.yml` + hurdle ensemble pipeline for
    **Western US shrub species groups** (leveraging exact-coordinate BLM
    AIM foliar cover).
