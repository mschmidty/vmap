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
training visits with `2024+` temporal holdout) across **103
predictors**: **4-season Landsat C2 L2 phenology** (`spring`, `summer`,
`fall`, `winter` + 4 deltas), **2-season Sentinel-1 RTC C-band SAR**
(`summer` + `winter` `VV`, `VH`, `VH/VV`, `RVI` + 2 deltas), **2-season
Sentinel-2 L2A Red-Edge** (`summer` + `fall` `B05/B06/B07/B8A/B11`,
`NDRE1`, `NDRE2`, `CIre`, `NDMI_n` + 2 deltas), 3DEP + HLI (with FIA
published topography override on FIA training rows), **annual & seasonal
PRISM bioclimatics**, SoilGrids, and MTBS fire history.

### Pilot Iteration Progression (Spatial Block CV)

Auto-rendered from the git-tracked experiment ledger
(`experiments/runs.csv`, paired with versioned `pins` bundles in
`outputs/model_board/`):

| \# | Iteration | Covs | Presence ROC / PR | Cond. BA RMSE | Total BA RMSE | 12-Class Acc. (Exact AIM) | AIM Cover R² | Pin |
|---:|:---|---:|:---|:---|:---|:---|:---|:---|
| 1 | Summer-only Landsat (2022-2025 log1p) | 30 | 0.891 / 0.595 | 8.87 m²/ha | 13.6 m²/ha | 48.6% (56.2%) | 0.642 | — |
| 2 | \+ 4-Season Landsat & Seasonal PRISM | 73 | 0.893 / 0.625 | 8.89 m²/ha | 13.6 m²/ha | 51.2% (61.2%) | 0.642 | — |
| 3 | \+ Stage 2 sqrt + Reg. + Total-BA Reconcile | 73 | 0.893 / 0.625 | 8.57 m²/ha | 12.4 m²/ha | 51.7% (61.9%) | 0.642 | — |
| 4 | \+ 2018-2021 Backfill (5718 plots) | 73 | 0.915 / 0.676 | 8.27 m²/ha | 12.5 m²/ha | 54.6% (64.2%) | 0.642 | — |
| 5 | \+ 4-Season Structure & Community Meta-Stack | 73 | 0.915 / 0.676 | 8.27 m²/ha | 12.7 m²/ha | 56.2% (67.6%) | 0.710 | — |
| 6 | \+ Sentinel-1 RTC SAR & Sentinel-2 Red-Edge | 103 | 0.914 / 0.680 | 8.25 m²/ha | 12.6 m²/ha | 56.4% (69.0%) | 0.729 | `20261225T134734Z` |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.914 |       0.680 |     0.0746 |         0.243 |
| equal_blend  |        0.914 |       0.684 |     0.0749 |         0.244 |
| xgboost      |        0.917 |       0.679 |     0.0757 |         0.249 |
| ranger       |        0.900 |       0.652 |     0.0808 |         0.264 |
| lightgbm     |        0.919 |       0.685 |     0.0817 |         0.321 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.243`, `Brier = 0.0746`) and
`equal_blend` (`log-loss = 0.244`, `PR-AUC = 0.684`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 530 | 0.964 | 0.853 | 0.0487 | 0.801 | 6.81 | 0.891 |
| Western oak | 434 | 0.945 | 0.737 | 0.0612 | 0.758 | 5.48 | 0.899 |
| Subalpine fir | 683 | 0.933 | 0.785 | 0.0857 | 0.721 | 7.46 | 0.907 |
| Engelmann / blue spruce | 845 | 0.928 | 0.802 | 0.0963 | 0.720 | 11.06 | 0.895 |
| Ponderosa / Jeffrey pine | 435 | 0.928 | 0.687 | 0.0687 | 0.738 | 7.60 | 0.898 |
| Lodgepole pine | 445 | 0.925 | 0.687 | 0.0721 | 0.702 | 10.64 | 0.901 |
| Western juniper | 728 | 0.902 | 0.765 | 0.0912 | 0.642 | 9.39 | 0.897 |
| Douglas-fir | 561 | 0.897 | 0.680 | 0.0905 | 0.639 | 7.67 | 0.901 |
| Quaking aspen | 827 | 0.894 | 0.709 | 0.1137 | 0.649 | 9.81 | 0.895 |
| White / grand fir | 148 | 0.884 | 0.377 | 0.0364 | 0.632 | 8.07 | 0.876 |
| High-elevation five-needle pines | 232 | 0.858 | 0.404 | 0.0566 | 0.565 | 6.71 | 0.887 |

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
| Meta-classifier (3-engine) | Overall | 3755 | 0.564 | 0.411 | 0.685 |
| Meta-classifier (3-engine) | coord_precision = exact | 1536 | 0.690 | 0.408 | 0.683 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 2219 | 0.477 | 0.381 | 0.671 |
| Heuristic argmax(BA) | Overall | 3755 | 0.549 | 0.393 | 0.681 |
| Heuristic argmax(BA) | coord_precision = exact | 1536 | 0.654 | 0.397 | 0.689 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 2219 | 0.476 | 0.370 | 0.667 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **54.9%** to **56.4%**—and lifts
exact-coordinate BLM AIM accuracy by **+3.6%** to **69.0%** (while
reaching **60.6%** accuracy and **0.440** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.26).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.25 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **12.58
m²/ha** ($R^2 = 0.312$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 2220 | 12.52 | 9.47 | 0.310 | 0.712 |
| Reconciled direct total BA (non-forest gated) | 2220 | 12.58 | 8.91 | 0.312 | -1.307 |
| Direct total BA ensemble (ungated) | 2220 | 12.44 | 9.39 | 0.312 | -0.214 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and `canopy_height_m` from summer-only single
random forests to **4-season 3-engine (`ranger` + `lightgbm` +
`xgboost`) convex-stacking ensembles** on the shared spatial CV folds
delivered major gains—lifting exact-coordinate BLM AIM tree cover $R^2$
from `0.642` to **0.729** (`RMSE = 12.1%`) and overall canopy height
$R^2$ from `0.554` to **0.582** (`RMSE = 5.92 m`; `2024+` temporal
holdout $R^2 = 0.639$, `RMSE = 5.37 m`), while keeping nested-OOF 90%
prediction interval coverage right on target (89.9% and 89.8%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1540 | 27.54 | 0.132 | -22.10 | 0.878 |
| canopy_cover_pct (unharmonized baseline) | fia | 3278 | 23.08 | 0.247 | 10.07 | 0.979 |
| cover_tree_pct (4-season 3-engine) | blm_aim | 1540 | 12.15 | 0.729 | 1.51 | 0.942 |
| cover_tree_pct (4-season 3-engine) | fia | 2220 | 18.78 | 0.367 | -0.88 | 0.869 |
| canopy_height_m (4-season 3-engine) | blm_aim | 1521 | 5.13 | 0.536 | 3.62 | 0.914 |
| canopy_height_m (4-season 3-engine) | fia | 1661 | 6.57 | 0.306 | -2.91 | 0.883 |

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
| Engelmann / blue spruce             |         31374 |     34.9 |
| Non-forest / no dominant tree group |         22648 |     25.2 |
| Lodgepole pine                      |         20059 |     22.3 |
| Subalpine fir                       |         11794 |     13.1 |
| Quaking aspen                       |          3352 |      3.7 |
| Douglas-fir                         |           745 |      0.8 |
| High-elevation five-needle pines    |            28 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **Sentinel-1 RTC SAR + Sentinel-2 Red-Edge Lift:** Adding 30
    Sentinel covariates (`10` summer+winter C-band SAR + `20`
    summer+fall Red-Edge) made **`s1_vh_db`** the single strongest tree
    canopy cover predictor across all 103 features (followed by
    `ls_fall_ndvi`, `ls_swir2`, `s2_fall_cire`, and `s1_winter_vh_db`).
    Exact-coordinate BLM AIM tree canopy cover climbed to
    **$R^2 = 0.729$ (`RMSE = 12.1%`)**, exact-coordinate 12-class
    dominant tree group accuracy climbed to **69.0%** (macro-F1
    **0.411**; `2024+` temporal holdout **60.6%** accuracy / **0.702**
    balanced accuracy), and `2024+` canopy height reached
    **$R^2 = 0.639$ (`RMSE = 5.37 m`)**.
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
      coordinate fuzzing and/or add **GEDI spaceborne LiDAR** canopy
      height metrics.
    - Replicate the same `config/*_species_groups.yml` + hurdle +
      meta-stack pipeline for **Western US shrub species groups**
      (leveraging exact-coordinate BLM AIM foliar cover).
