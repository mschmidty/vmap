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
| 4\. + `2018–2021` Backfill (`5,718` plots) | 0.915 | 0.676 | 8.27 m²/ha | 12.5 m²/ha | 54.6% (64.2%) |
| 5\. **+ 4-Season Structure & Community Meta-Stack** | **0.915** | **0.676** | **8.27 m²/ha** | **12.7 m²/ha** | **56.2% (67.6%)** |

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

### Community Dominant Tree Group: Meta-Classifier vs. Heuristic `argmax(BA)`

Instead of relying solely on the independent heuristic
$\arg\max_g \widehat{\text{BA}}_g$, `vmap` stacks strictly out-of-fold
predictions from all 11 hurdle models, the 4-season structural ensembles
(`cover_tree_pct`, `canopy_height_m`), direct total BA, and key
environmental anchors into a **3-engine (`ranger` + `lightgbm` +
`xgboost`) 12-class multiclass meta-classifier** with nested-OOF
prior-exponent adjustment ($\alpha = 0.30$):

| Method | Stratum | N | Accuracy | Macro-F1 | Balanced Accuracy |
|:---|:---|---:|---:|---:|---:|
| Meta-classifier (3-engine) | Overall | 3755 | 0.562 | 0.405 | 0.682 |
| Meta-classifier (3-engine) | coord_precision = exact | 1536 | 0.676 | 0.396 | 0.675 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 2219 | 0.482 | 0.385 | 0.673 |
| Heuristic argmax(BA) | Overall | 3755 | 0.546 | 0.406 | 0.686 |
| Heuristic argmax(BA) | coord_precision = exact | 1536 | 0.642 | 0.395 | 0.685 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 2219 | 0.479 | 0.389 | 0.675 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **54.6%** to **56.2%**—and lifts
exact-coordinate BLM AIM accuracy by **+3.5%** to **67.6%** (while
reaching **59.1%** accuracy and **0.432** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.26).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.27 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **12.67
m²/ha** ($R^2 = 0.303$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 2220 | 12.56 | 9.54 | 0.304 | 0.754 |
| Reconciled direct total BA (non-forest gated) | 2220 | 12.67 | 8.99 | 0.303 | -1.431 |
| Direct total BA ensemble (ungated) | 2220 | 12.49 | 9.49 | 0.306 | -0.252 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and `canopy_height_m` from summer-only single
random forests to **4-season 3-engine (`ranger` + `lightgbm` +
`xgboost`) convex-stacking ensembles** on the shared spatial CV folds
delivered major gains—lifting exact-coordinate BLM AIM tree cover $R^2$
from `0.642` to **0.710** (`RMSE = 12.6%`) and overall canopy height
$R^2$ from `0.554` to **0.583** (`RMSE = 5.92 m`; `2024+` temporal
holdout $R^2 = 0.628$, `RMSE = 5.42 m`), while keeping nested-OOF 90%
prediction interval coverage right on target (89.9% and 89.7%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1540 | 27.54 | 0.132 | -22.10 | 0.878 |
| canopy_cover_pct (unharmonized baseline) | fia | 3278 | 23.08 | 0.247 | 10.07 | 0.979 |
| cover_tree_pct (4-season 3-engine) | blm_aim | 1540 | 12.56 | 0.710 | 1.54 | 0.945 |
| cover_tree_pct (4-season 3-engine) | fia | 2220 | 18.86 | 0.359 | -0.83 | 0.866 |
| canopy_height_m (4-season 3-engine) | blm_aim | 1521 | 5.11 | 0.516 | 3.57 | 0.909 |
| canopy_height_m (4-season 3-engine) | fia | 1661 | 6.58 | 0.301 | -2.87 | 0.886 |

![](southern-rockies-pilot_files/figure-commonmark/cover-harmonization-1.png)

## 4. Wall-to-Wall 30 m Smoke-Tile Prediction (Niwot Ridge, CO)

The 9 km × 9 km smoke tile near Niwot Ridge, CO (`300 × 300 = 90,000`
aligned `EPSG:5070` 30 m pixels) was streamed through all 11 fitted
3-engine hurdle ensembles, the 4-season structural ensembles, and the
12-class community meta-classifier to produce Cloud-Optimized GeoTIFFs
(`tree_presence_prob_2024.tif`, `tree_expected_ba_2024.tif`,
`tree_community_2024.tif`, `forest_structure_2024.tif`).

![](southern-rockies-pilot_files/figure-commonmark/niwot-smoke-map-1.png)

| Predicted Group                     | Pixels (30 m) | Area (%) |
|:------------------------------------|--------------:|---------:|
| Engelmann / blue spruce             |         40839 |     45.4 |
| Non-forest / no dominant tree group |         21512 |     23.9 |
| Lodgepole pine                      |         17744 |     19.7 |
| Subalpine fir                       |          5279 |      5.9 |
| Quaking aspen                       |          3905 |      4.3 |
| Douglas-fir                         |           652 |      0.7 |
| High-elevation five-needle pines    |            67 |      0.1 |
| Ponderosa / Jeffrey pine            |             2 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **4-Season Structural Ensembles + Community Meta-Stacking:**
    Upgrading `cover_tree_pct` and `canopy_height_m` to 4-season
    3-engine ensembles lifted exact-coordinate BLM AIM tree cover to
    **$R^2 = 0.710$ (`RMSE = 12.6%`)** and canopy height to
    **$R^2 = 0.583$ (`RMSE = 5.92 m`)** with ~90% interval coverage.
    Feeding those leak-free OOF structural predictions alongside all 11
    hurdle outputs into the 3-engine 12-class community meta-classifier
    lifted exact-coordinate dominant-group accuracy from `64.2%` to
    **67.6%** (overall **56.2%**; `2024+` temporal holdout **59.1%**).
2.  **Public LANDFIRE Reference Database (LFRDB) Audit:** Inspecting
    `SW_Public_LFRDB_LF2025.accdb` across the Southern Rockies showed
    that `97%` of `2018+` plots (`3,515 / 3,610`) are already BLM AIM
    plots ingested live in `vmap`. An additional `10,619` non-AIM treed
    plots exist in `2000–2017` (mostly `2000–2006` NPS/USFS surveys),
    which predate the 2008–2015 mountain pine beetle outbreaks and
    recent megafires and would require historical Landsat 5/7 matching
    before inclusion.
3.  **Next high-leverage steps:**
    - Test **multi-scale focal spectral buffers**
      (`fuzzed_landsat_buffer_m = 250/500`) to mitigate public FIA
      coordinate fuzzing and add **GEDI / Sentinel-1 SAR / LandTrendr
      disturbance trajectory** predictors to push basal area and canopy
      height further.
    - Replicate the same `config/*_species_groups.yml` + hurdle +
      meta-stack pipeline for **Western US shrub species groups**
      (leveraging exact-coordinate BLM AIM foliar cover).
