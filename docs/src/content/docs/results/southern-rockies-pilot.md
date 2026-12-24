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
baselines) with cached summer Landsat C2 L2, 3DEP + HLI (with FIA
published topography override on FIA training rows), annual PRISM,
SoilGrids, and MTBS fire history.

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.891 |       0.595 |     0.0827 |         0.268 |
| equal_blend  |        0.893 |       0.600 |     0.0836 |         0.270 |
| ranger       |        0.884 |       0.580 |     0.0850 |         0.275 |
| xgboost      |        0.892 |       0.593 |     0.0857 |         0.280 |
| lightgbm     |        0.895 |       0.596 |     0.0939 |         0.388 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.268`, `Brier = 0.0827`) and
`equal_blend` (`0.270`) beat every individual learner on probability
calibration—substantially correcting `lightgbm`’s overconfident tail
probabilities (`log-loss = 0.388`) while preserving strong ranking
(`ROC-AUC = 0.891–0.893`).

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 175 | 0.951 | 0.730 | 0.0624 | 0.781 | 6.80 | 0.850 |
| Western oak | 148 | 0.921 | 0.597 | 0.0721 | 0.691 | 7.62 | 0.881 |
| Engelmann / blue spruce | 277 | 0.914 | 0.763 | 0.1027 | 0.690 | 12.46 | 0.898 |
| Subalpine fir | 223 | 0.910 | 0.711 | 0.0965 | 0.662 | 8.02 | 0.884 |
| Lodgepole pine | 146 | 0.899 | 0.572 | 0.0786 | 0.643 | 11.28 | 0.879 |
| Ponderosa / Jeffrey pine | 141 | 0.897 | 0.606 | 0.0746 | 0.635 | 9.32 | 0.898 |
| White / grand fir | 52 | 0.874 | 0.323 | 0.0394 | 0.619 | 8.14 | 0.870 |
| Quaking aspen | 270 | 0.873 | 0.692 | 0.1160 | 0.622 | 11.07 | 0.891 |
| Douglas-fir | 180 | 0.868 | 0.586 | 0.0982 | 0.580 | 7.11 | 0.874 |
| Western juniper | 264 | 0.849 | 0.628 | 0.1169 | 0.535 | 9.01 | 0.886 |
| High-elevation five-needle pines | 70 | 0.842 | 0.338 | 0.0528 | 0.498 | 7.54 | 0.889 |

### Community Dominant Tree Group & Coordinate Precision Diagnostics

Deriving the 12-class dominant tree group
($\arg\max_g \widehat{\text{BA}}_g$, gated to `non_forest` when
$\max_g \hat{p}_g < 0.25$) illustrates the measurable impact of FIA
coordinate fuzzing:

| Stratum                  |    N | Accuracy | Macro-F1 | Balanced Accuracy |
|:-------------------------|-----:|---------:|---------:|------------------:|
| Overall                  | 1304 |    0.486 |    0.351 |             0.662 |
| coord_precision = exact  |  546 |    0.562 |    0.379 |             0.673 |
| coord_precision = fuzzed |  758 |    0.431 |    0.317 |             0.646 |

Exact-coordinate BLM AIM plots achieve **56.2%** 12-class accuracy
(0.673 balanced accuracy) compared to **43.1%** on fuzzed public FIA
plots.

## 3. Structural Baselines & Cross-Protocol Harmonization Fix

Separating harmonized tree canopy cover (`cover_tree_pct`: BLM AIM
`FH_TreeCover` + FIA `LIVE_CANOPY_CVR_PCT`) from unharmonized
`canopy_cover_pct` (which previously mixed AIM total foliar cover with
FIA tree-only cover) eliminated the severe cross-protocol source bias:

| Target                          | Source  |    N |  RMSE |    R² |   Bias | 90% Coverage |
|:--------------------------------|:--------|-----:|------:|------:|-------:|-------------:|
| canopy_cover_pct (unharmonized) | blm_aim |  548 | 29.16 | 0.122 | -23.87 |        0.861 |
| canopy_cover_pct (unharmonized) | fia     | 1123 | 23.73 | 0.240 |  10.89 |        0.985 |
| cover_tree_pct (harmonized)     | blm_aim |  548 | 13.77 | 0.601 |   0.89 |        0.978 |
| cover_tree_pct (harmonized)     | fia     | 1123 | 19.51 | 0.349 |   0.00 |        0.934 |
| canopy_height_m                 | blm_aim |  529 |  5.85 | 0.428 |   4.31 |        0.894 |
| canopy_height_m                 | fia     |  721 |  6.27 | 0.346 |  -2.60 |        0.926 |

![](southern-rockies-pilot_files/figure-commonmark/cover-harmonization-1.png)

## Key Takeaways & Next Experiments

1.  **Seasonal phenology & bioclimatics next:** These baseline numbers
    use summer-only Landsat + annual PRISM. Staging
    `cov_landsat_spring/fall/winter` and `cov_prism_seasonal` via
    `_targets_data.R` should particularly sharpen deciduous groups
    (`aspen`, `western_oak`) and moisture-limited conifers.
2.  **Stage 2 conditional BA bias & sample size:** Expected total BA
    currently shows mild downward bias (`-4.4 m²/ha`) from `expm1()` on
    right-skewed `log1p(BA)` plus limited 2022–2023 positive sample
    sizes (`52–277` plots/group). Adding Duan smearing and backfilling
    `2018–2021` plot-years incrementally are the highest-leverage
    improvements for BA.
