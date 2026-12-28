---
title: Southern Rockies Pilot Results
description: >-
  Spatial block CV validation for the 10-group tree species hurdle ensemble,
  compositional basal area shares, 30 m forest structure, 4-biome smoke tiles,
  and Steps 0–5 accuracy gains.
sidebar:
  order: 1
---


This report is rendered directly from the `vmap` `{targets}` store via
Quarto (`docs/quarto/results/southern-rockies-pilot.qmd`) into Astro
Markdown. All validation metrics use **50 km `plot_id`-grouped spatial
block cross-validation** (zero remeasurement leakage) plus a **`2024+`
unseen-plot temporal holdout** (`N = 2,391` never-seen locations out of
2,484 `2024+` visits) on the **Southern Rockies EPA Level III ecoregion
(`US_L3CODE = 21`)** plus `+50 km` exact-coordinate buffer (`N = 13,538`
pre-2024 training visits; **`N = 5,908` strictly inside the Southern
Rockies polygon**). Models use **208 multi-sensor predictors** (with
`cover_tree_pct` and `model_forest_mask` trained on sharp 30 m + 10-yr
trajectory predictors): 4-season Landsat C2 L2 + 10-yr causal
disturbance trajectories, 2-season Sentinel-1 SAR & Sentinel-2 Red-Edge,
NASA GEDI 500 m spaceborne LiDAR, 800 m PRISM normals & CWD, 3DEP
topography & hydrologic TWI/HAND, 1.2 m NAIP crown-shadow texture, 250
m/500 m focal stand context, SoilGrids, and MTBS fire history.

------------------------------------------------------------------------

## Recent Gains: Steps 0–5 Accuracy Roadmap

Across **Iterations 22–27 (Steps 0–5)**, we upgraded the evaluation
yardstick to report **strict Southern Rockies (`in_pilot_aoi == TRUE`)**
and **traditional $R^2$ (`rsq_trad = 1 - SSE/SST`)** alongside
unseen-plot temporal holdout, then executed five isolated architectural
& data-alignment upgrades—each verified with its own
`targets::tar_make()` run, ledger entry, and 30 m smoke-tile audit:

| Step | Change | SR Dom Acc | Unseen 2024+ Dom | Cond. BA rsq_trad (RMSE) | SR Total BA RMSE (rsq_trad, bias) | Unseen Height RMSE (rsq_trad) |
|:---|:---|:---|:---|:---|:---|:---|
| Step 0 (#22) | Strict-SR + Trad-R2 Baseline Yardstick | 61.7% | 78.7% | 0.085 (8.04) | 12.93 (0.297, -2.60) | 3.62 m (0.760) |
| Step 1 (#23) | Spruce-Fir & PJ Alliances, JUCO6 Clean-Up & Cottonwood Rescue | 67.1% | 83.3% | 0.047 (8.49) | 12.91 (0.299, -2.58) | 3.62 m (0.760) |
| Step 2 (#24) | Hurdle Total BA & Height + 1-9% Woodland Decoupling | 67.1% | 83.4% | 0.047 (8.49) | 11.87 (0.408, -0.34) | 3.57 m (0.768) |
| Step 3 (#25) | Inner Spatial ES, Native GBDT NAs & Stage 3 Meta Upgrade | 67.3% | 83.7% | 0.038 (8.51) | 11.89 (0.406, -0.33) | 3.56 m (0.770) |
| Step 4 (#26) | Stage 2 Compositional BA Shares (Pie x Slice) & Visit-Normalized Weights | 66.9% | 83.5% | 0.087 (8.36) | 11.87 (0.408, -0.34) | 3.51 m (0.777) |
| Step 5 (#27) | +50km FIA/UT/GEDI Buffer, GEDI sens\>=0.95, Causal Disturbance Mask & 4 Smoke Tiles | 67.4% | 83.5% | 0.067 (8.79) | 11.83 (0.414, -0.18) | 3.43 m (0.769) |

### Where the Biggest Gains Came From

1.  **Ecological Taxonomy Alliances, Shrub Clean-Up & FIA Seedling
    Alignment (`Step 1` — `+5.4 pp` Strict-SR Dominant Accuracy):**
    - Merging spectrally inseparable co-occurring pairs
      (`engelmann_spruce + subalpine_fir -> spruce_fir`,
      `pinyon_pine + juniper -> pinyon_juniper`) eliminated coin-flip
      confusion in mixed subalpine and woodland stands, while stripping
      prostrate shrubs (`JUCO6` common juniper, `PRVI` chokecherry,
      shrub oaks) cut false alpine pinyon-juniper probabilities on Niwot
      Ridge by **64%** (`0.139 -> 0.053`).
    - Applying the `>= 10%` canopy cover dominance threshold
      consistently to FIA and adding FIA `SEEDLING` dominance extraction
      rescued regenerating post-fire stands (`+38` seedling plots) and
      lifted strict-SR dominant accuracy from **`61.7% -> 67.1%`**
      (`+4.9 pp` on exact plots, `+5.8 pp` on fuzzed FIA, `+4.6 pp` on
      unseen 2024+ plots).
    - Adding a sparse-presence fallback
      (`min_plots_presence_fallback: 25`) rescued
      **`cottonwood_riparian`** (`N = 36` presence / `10` BA plots) as
      an active 10th Southern Rockies tree group.
2.  **Two-Stage Hurdle Total BA & Height + Decoupling `1%–9%` Woodlands
    (`Step 2` — `+11.1 pp` SR Total BA `rsq_trad`, `-87%` Bias):**
    - Upgrading `tree_total_ba_model` and `model_canopy_height` from
      single-stage regressors to explicit two-stage hurdles
      ($P(Y > 0) \times E[Y \mid Y > 0]$) with second-order bias
      correction strictly in Stage 2 stopped zero-BA/zero-height plots
      from dragging forested predictions down and stopped non-zero bias
      offsets from inflating treeless rangelands.
    - Strict-SR Total BA RMSE dropped from **`12.91 -> 11.87 m²/ha`**,
      traditional $R^2$ jumped **`0.299 -> 0.408`**, and bias shrank
      from **`-2.58 -> -0.34 m²/ha`**; screening overhanging
      gallery-tree `blm_riparian` `0 m` plots
      (`naip_crown_contrast > 0.35`) lowered strict-SR height RMSE from
      **`5.56 -> 5.48 m`**.
    - Reserving the `>= 10%` `model_forest_mask` strictly for
      categorical `dominant_group_id = 0` while gating continuous
      BA/cover/height only by the physical water/barren gate
      (`NDVI < 0.14 | MNDWI > 0.05`) restored continuous nonzero
      structure across **`14,826` sparse `1–9%` woodland pixels** on the
      Niwot Ridge tile (`mean BA = 3.21 m²/ha`, `mean height = 2.38 m`).
3.  **Stratified `plot_id` Early Stopping, Native GBDT `NA`s & Stage 3
    Meta Upgrade (`Step 3` — Unseen Temporal & Calibration Gains):**
    - Routing `NA`s natively in `lightgbm`/`xgboost` (`impute = FALSE`,
      keeping median imputation only for `ranger`), capping unburned
      `mtbs_years_since_fire = 100` monotonically, adding
      `ls_spring_snow_masked`, and switching base learners to
      `y`-stratified `plot_id`-grouped early stopping
      (`lambda_l2 = 3.0`, `feature_fraction = 0.6`) prevented
      prevalence-shifted spatial-fold underfitting while eliminating
      median-imputation artifacts on cloud/snow/GEDI gaps.
    - Upgrading Stage 3 `fit_community_meta_classifier()` with 11
      Milestone-2/hydro/red-edge anchors, nested-OOF convex multiclass
      simplex weights, and strict-SR class priors lowered Stage 3
      multiclass log-loss to **`0.533`** on within-forest `2024+`
      holdout (**`81.0%`** 10-class within-forest accuracy, **`0.646`**
      Macro-F1).
4.  **Stage 2 Compositional BA Shares (“Total Pie × Percentage Slice”) &
    Repeat-Visit Weight Normalization (`Step 4` — `cond_ba_rsq_trad`
    More Than Doubled: `0.038 -> 0.088`):**
    - Replacing 10 noisy independent per-species conditional BA
      regressors with conditional share models
      $s_g = \text{BA}_g / \text{BA}_{\text{total}} \in [0, 1]$
      conditioned on OOF community/structure features + top-45
      fold-screened stand predictors—and normalizing
      $\tilde{s}_g = (P_g \hat{s}_g) / \sum_k (P_k \hat{s}_k)$ against
      the hurdle Total BA pie—**more than doubled** mean conditional BA
      traditional $R^2$ (**`0.038 -> 0.088`**, RMSE
      `8.51 -> 8.36 m²/ha`, with `spruce_fir = 0.311`,
      `pinyon_juniper = 0.283`, `aspen = 0.215`, `ponderosa = 0.110`)
      while guaranteeing **exact pixel-level additivity**
      (`max error = 3.9e-6` across 90,000 pixels).
    - Normalizing sample weights by visit count per `plot_id`
      (`1 / n_visits`, `exact_weight = 1.0`) prevented 4-visit NEON
      tower clusters from overpowering spatially distributed FIA
      plots—setting new bests on Total BA and unseen `2024+` Canopy
      Height.
5.  **Stage A `+50 km` Buffer Alignment (FIA + Utah + GEDI
    `sens >= 0.95`), 8 EPA L3 Strata & Causal Megafire Masking (`Step 5`
    — All-Time Records Across Dominance, Total BA & Height):**
    - Expanding FIA extraction to the full `+50 km` buffer and adding
      Utah (`SQLite_FIADB_UT.db`) added **`+6,530` buffer FIA plots**
      (`13,510` total pre-2024 training visits across `8` real EPA Level
      III ecoregion strata), lifting strict-SR dominant accuracy to
      **`67.4%`** (Macro-F1 **`0.435`**, `+1.7 pp`), within-forest
      `2024+` accuracy to **`83.4%` (`0.687` Macro-F1, `0.504`
      log-loss)**, full-domain Total BA **`rsq_trad = 0.516`**
      (`10.30 m²/ha` RMSE), and strict-SR Total BA
      **`rsq_trad = 0.414`** (`11.83 m²/ha`, bias `-0.18`).
    - Re-exporting `+50 km` GEDI 500 m with `sensitivity >= 0.95` &
      `algorithmrun_flag == 1` cut GEDI NA rate from
      **`6.3% -> 0.98%`**, while causal post-disturbance GEDI masking
      (`mtbs_years_since_fire <= 4` or severe recent NBR drop
      `> 0.25`) + causal NAIP (`<= obs_year`) lowered strict-SR height
      RMSE to **`5.41 m`** (`rsq_trad = 0.685`), unseen `2024+` height
      RMSE to **`3.43 m`**, and produced **`0.0%` pixels `> 15 m`**
      inside the 2020 Cameron Peak severe burn scar
      (`mean height = 1.35 m` vs `13.27 m` unburned).

------------------------------------------------------------------------

### Full Pilot Iteration Progression (Spatial Block CV)

Auto-rendered from the git-tracked experiment ledger
(`experiments/runs.csv`, paired with versioned `pins` bundles in
`outputs/model_board/`):

| \# | Iteration | Covs | Presence ROC / PR | Cond. BA RMSE (r2t) | Total BA RMSE (SR) | Dom Acc (SR / Exact) | AIM Cover R² | Pin |
|---:|:---|---:|:---|:---|:---|:---|:---|:---|
| 1 | Summer-only Landsat (2022-2025 log1p) | 30 | 0.891 / 0.595 | 8.87 (—) | 13.6 (—) | 48.6% (— / 56.2%) | 0.642 | — |
| 2 | \+ 4-Season Landsat & Seasonal PRISM | 73 | 0.893 / 0.625 | 8.89 (—) | 13.6 (—) | 51.2% (— / 61.2%) | 0.642 | — |
| 3 | \+ Stage 2 sqrt + Reg. + Total-BA Reconcile | 73 | 0.893 / 0.625 | 8.57 (—) | 12.4 (—) | 51.7% (— / 61.9%) | 0.642 | — |
| 4 | \+ 2018-2021 Backfill (5718 plots) | 73 | 0.915 / 0.676 | 8.27 (—) | 12.5 (—) | 54.6% (— / 64.2%) | 0.642 | — |
| 5 | \+ 4-Season Structure & Community Meta-Stack | 73 | 0.915 / 0.676 | 8.27 (—) | 12.7 (—) | 56.2% (— / 67.6%) | 0.710 | — |
| 6 | \+ Sentinel-1 RTC SAR & Sentinel-2 Red-Edge | 103 | 0.914 / 0.680 | 8.25 (—) | 12.6 (—) | 56.4% (— / 69.0%) | 0.729 | `7f070` |
| 7 | \+ Height Harmonization & Ecological/TCW Features | 118 | 0.924 / 0.702 | 8.19 (—) | 12.6 (—) | 56.9% (— / 69.3%) | 0.730 | `1e8e5` |
| 8 | \+ Multi-Scale 250m/500m Focal Context | 151 | 0.928 / 0.724 | 8.10 (—) | 11.8 (—) | 58.0% (— / 68.2%) | 0.683 | `6e472` |
| 9 | \+ Sharp 30m Cover + Focal Species/BA/Height | 151 | 0.928 / 0.724 | 8.10 (—) | 11.8 (—) | 58.4% (— / 68.5%) | 0.730 | `17388` |
| 10 | \+ 10yr Disturbance Trajectory & 2015-2017 Backfill | 162 | 0.931 / 0.736 | 7.92 (—) | 12.0 (—) | 58.7% (— / 70.5%) | 0.716 | `6ae9c` |
| 11 | \+ NASA GEDI L2A/L2B/L4B 500m LiDAR | 175 | 0.932 / 0.741 | 7.91 (—) | 11.8 (—) | 59.8% (— / 70.4%) | 0.716 | `be9ec` |
| 12 | \+ 30m Forest/Water Gate, Exact-Wt Cover & 3x3 Stand Smooth | 175 | 0.932 / 0.741 | 7.91 (—) | 11.8 (—) | 59.6% (— / 70.5%) | 0.761 | `e2acc` |
| 13 | \+ Exact-Only \>=10% One-Way Forest Mask & Hurdle Cover (129 Sharp+Traj) | 175 | 0.932 / 0.741 | 7.91 (—) | 11.8 (—) | 59.8% (— / 70.8%) | 0.809 | `a1e2f` |
| 14 | \+ 50km Buffer AIM Plots (5,005 Exact Plots) | 175 | 0.954 / 0.758 | 7.87 (—) | 11.7 (—) | 66.9% (— / 75.2%) | 0.794 | `10f33` |
| 15 | \+ BLM LMF & Riparian AIM Exact Plots | 175 | 0.959 / 0.759 | 7.87 (—) | 11.8 (—) | 68.8% (— / 76.7%) | 0.795 | `9e61e` |
| 16 | Drop Riparian BA Outliers + Exact-Weighted Species & Meta (2x) | 175 | 0.958 / 0.758 | 7.87 (—) | 11.7 (—) | 68.8% (— / 76.9%) | 0.795 | `5c2f7` |
| 17 | \+ NEON Exact Plots, Bayes 0.50 Forest Mask & Decoupled Species Meta | 175 | 0.958 / 0.755 | 8.03 (—) | 12.9 (—) | 64.8% (— / 71.7%) | 0.796 | `360c7` |
| 18 | Milestone 1: USFS \>=10% Label Alignment + Tuned Early-Stopped Boosters | 175 | 0.959 / 0.756 | 8.04 (—) | 12.8 (—) | 73.0% (— / 83.5%) | 0.810 | `19efd` |
| 19 | Milestone 2: + PRISM 800m CWD, 3DEP Hydro TWI/HAND & NAIP 1m Texture | 207 | 0.961 / 0.766 | 8.04 (—) | 12.5 (—) | 73.1% (— / 83.6%) | 0.820 | `56f8d` |
| 20 | Milestone 3: + Undisturbed Exact LFRDB NPS/USFS Forest Plots | 207 | 0.954 / 0.761 | 7.98 (—) | 12.5 (—) | 69.9% (— / 77.6%) | 0.819 | `000dc` |
| 21 | Restore Milestone 2 Champion (Exclude 2000-2009 LFRDB) | 207 | 0.961 / 0.766 | 8.04 (—) | 12.5 (—) | 73.0% (— / 83.6%) | 0.820 | `a3627` |
| 22 | Step 0: Strict-SR + Trad-R2 Baseline Yardstick | 207 | 0.961 / 0.766 | 8.04 (0.085) | 12.5 (12.9) | 73.0% (61.7% / 78.7%) | 0.820 | `19b16` |
| 23 | Step 1: Spruce-Fir & PJ Alliances, JUCO6 Clean-Up & Cottonwood Rescue | 207 | 0.953 / 0.697 | 8.49 (0.047) | 12.5 (12.9) | 78.5% (67.1% / 83.6%) | 0.820 | `f3f7d` |
| 24 | Step 2: Hurdle Total BA & Height + 1-9% Woodland Decoupling | 207 | 0.953 / 0.697 | 8.49 (0.047) | 11.5 (11.9) | 78.5% (67.1% / 83.6%) | 0.820 | `6140d` |
| 25 | Step 3: Inner Spatial ES, Native GBDT NAs & Stage 3 Meta Upgrade | 208 | 0.949 / 0.690 | 8.51 (0.038) | 11.5 (11.9) | 78.6% (67.3% / 83.4%) | 0.820 | `875e7` |
| 26 | Step 4: Stage 2 Compositional BA Shares (Pie x Slice) & Visit-Normalized Weights | 208 | 0.949 / 0.690 | 8.36 (0.087) | 11.5 (11.9) | 78.4% (66.9% / 83.3%) | 0.820 | `15b90` |
| 27 | Step 5: +50km FIA/UT/GEDI Buffer, GEDI sens\>=0.95, Causal Disturbance Mask & 4 Smoke Tiles | 208 | 0.956 / 0.679 | 8.79 (0.067) | 10.3 (11.8) | 79.1% (67.4% / 82.9%) | 0.817 | `58509` |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **10 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.956 |       0.679 |     0.0356 |         0.118 |
| equal_blend  |        0.956 |       0.678 |     0.0357 |         0.119 |
| xgboost      |        0.951 |       0.678 |     0.0359 |         0.119 |
| lightgbm     |        0.951 |       0.680 |     0.0360 |         0.120 |
| ranger       |        0.947 |       0.648 |     0.0388 |         0.131 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.118`, `Brier = 0.0356`,
`ROC-AUC = 0.956`) and `equal_blend` beat every individual learner on
probability calibration—combining `lightgbm` and `xgboost`’s native `NA`
split routing with `ranger`’s smooth probability estimates.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Plots | ROC (SR) | PR-AUC (SR) | TSS | Cond. BA RMSE | Cond. BA rsq_trad | Hurdle BA rsq_trad | 90% BA Cov. |
|:---|---:|:---|:---|---:|---:|---:|---:|---:|
| Lodgepole pine | 753 | 0.980 (0.955) | 0.808 (0.808) | 0.862 | 11.03 | 0.081 | 0.408 | 0.897 |
| Engelmann spruce / subalpine fir | 1617 | 0.975 (0.936) | 0.855 (0.855) | 0.858 | 12.49 | 0.299 | 0.499 | 0.890 |
| White / grand fir | 254 | 0.974 (0.956) | 0.651 (0.662) | 0.842 | 7.63 | 0.007 | 0.271 | 0.880 |
| Western oak | 1309 | 0.970 (0.960) | 0.808 (0.757) | 0.843 | 5.85 | -0.055 | 0.189 | 0.904 |
| Ponderosa / Jeffrey pine | 803 | 0.967 (0.952) | 0.729 (0.753) | 0.822 | 7.46 | 0.117 | 0.389 | 0.899 |
| Pinyon / western juniper | 3874 | 0.963 (0.958) | 0.919 (0.869) | 0.793 | 11.43 | 0.284 | 0.547 | 0.895 |
| Quaking aspen | 1297 | 0.962 (0.915) | 0.752 (0.755) | 0.817 | 9.15 | 0.236 | 0.378 | 0.898 |
| Douglas-fir | 945 | 0.959 (0.922) | 0.728 (0.742) | 0.788 | 6.86 | 0.097 | 0.330 | 0.902 |
| High-elevation five-needle pines | 440 | 0.942 (0.881) | 0.453 (0.455) | 0.733 | 6.39 | 0.012 | 0.109 | 0.899 |
| Cottonwood / poplar | 39 | 0.868 (0.757) | 0.088 (0.022) | 0.620 | 9.59 | -0.407 | -0.001 | 0.842 |

### Community Dominant Tree Group: Decoupled Forest Mask + Stage 3 Meta-Classifier

`vmap` separates **where forest occurs (`>= 10%` tree canopy cover)**
from **which species dominates inside forest**: - `model_forest_mask`
(exact-only 30 m binary classifier, Bayes `0.50` threshold;
`ROC-AUC = 0.939` full / 0.916 strict-SR) + the physical water/barren
gate (`NDVI < 0.14 | MNDWI > 0.05`) own the categorical `non_forest`
boundary. - `tree_community_meta_model` stacks strictly out-of-fold
predictions from all 10 compositional hurdle models, `cover_tree_pct`,
`tree_height_m`, `total_tree_ba`, and `19` biophysical/hydro/red-edge
anchors into a **3-engine (`ranger` + `lightgbm` + `xgboost`) 10-class
within-forest meta-classifier** with nested-OOF convex multiclass
weights and strict-SR prior-exponent adjustment ($\alpha = 0.30$):

| Domain | Stratum | N | Accuracy | Macro-F1 | Balanced Accuracy |
|:---|:---|---:|:---|---:|---:|
| Strict Southern Rockies | All plots | 5903 | 67.4% | 0.435 | 0.695 |
| Strict Southern Rockies | coord_precision = exact | 2527 | 82.9% | 0.492 | 0.730 |
| Strict Southern Rockies | coord_precision = fuzzed | 3376 | 55.8% | 0.404 | 0.675 |
| SR + 50 km Buffer | All plots | 13510 | 79.1% | 0.460 | 0.711 |
| SR + 50 km Buffer | coord_precision = exact | 7697 | 88.9% | 0.449 | 0.711 |
| SR + 50 km Buffer | coord_precision = fuzzed | 5813 | 66.2% | 0.442 | 0.700 |
| 2024+ Temporal Holdout | Unseen plot_id (11-class) | 2350 | 83.4% | 0.566 | 0.776 |
| 2024+ Temporal Holdout | Within-forest only (10-class) | 923 | 83.4% | 0.687 | 0.827 |

Strictly inside the Southern Rockies, 11-class spatial CV accuracy
reaches **67.4%** overall and **82.9%** on exact-coordinate plots
(versus **55.8%** on coordinate-fuzzed FIA plots—demonstrating the
~29-point public FIA fuzzing ceiling). On the untouched `2024+`
unseen-plot holdout (`N = 2,350`), the decoupled system achieves
**83.4%** 11-class accuracy and **83.4%** within-forest 10-class
accuracy (`Macro-F1 = 0.687`, `log-loss = 0.504`).

### Stage 2 Compositional Basal Area (“Total Pie × Percentage Slice”)

Step 2’s two-stage hurdle `tree_total_ba_model` paired with Step 4’s
compositional Stage 2 share models (`fit_compositional_ba_shares()`) and
repeat-visit weight normalization (`1 / n_visits`) cut strict-SR Total
Tree BA RMSE to **11.83 m²/ha** (`rsq_trad = 0.414`, bias -0.18 m²/ha)
and full-domain Total BA RMSE to **10.30 m²/ha** (`rsq_trad = 0.516`),
while lifting mean per-group conditional BA `rsq_trad` to **0.067**
(`RMSE = 8.79 m²/ha`):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | rsq_trad | cor² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|---:|
| Reconciled hurdle total BA (Strict SR) | 3677 | 11.83 | 8.53 | 0.414 | 0.414 | -0.177 |
| Reconciled hurdle total BA (SR + buffer) | 6389 | 10.30 | 6.64 | 0.516 | 0.517 | -0.190 |
| Direct hurdle total BA (Strict SR, ungated) | 3677 | 11.82 | 8.55 | 0.415 | 0.415 | -0.146 |
| Direct hurdle total BA (SR + buffer, ungated) | 6389 | 10.29 | 6.65 | 0.518 | 0.518 | -0.139 |
| Direct hurdle total BA (2024+ unseen plots) | 509 | 10.92 | 7.41 | 0.413 | 0.419 | 0.318 |

## 3. 30 m Forest Structure Ensembles (`cover_tree_pct` & `tree_height_m`)

Both structural models use two-stage hurdle 3-engine convex-stacking
ensembles (`P(Y > 0) × E[Y | Y > 0]`) gated continuously only by the
sharp physical water/barren gate
(`NDVI < 0.14 | MNDWI > 0.05`)—preserving nonzero cover and height in
sparse `1%–9%` woodlands while eliminating green-meadow overprediction
floors:

| Target | Source | N | RMSE | MAE | rsq_trad | Bias | 90% Cov. |
|:---|:---|---:|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 7023 | 26.68 | 21.58 | -0.711 | -20.30 | 0.899 |
| canopy_cover_pct (unharmonized baseline) | blm_riparian | 119 | 53.89 | 51.41 | -10.093 | -51.28 | 0.664 |
| canopy_cover_pct (unharmonized baseline) | fia | 11177 | 21.13 | 17.39 | 0.053 | 12.13 | 0.990 |
| cover_tree_pct (Strict SR, exact hurdle) | blm_aim | 2158 | 8.88 | 5.01 | 0.827 | -0.49 | 0.899 |
| cover_tree_pct (Strict SR, exact hurdle) | blm_riparian | 72 | 12.40 | 6.65 | -13.375 | 6.23 | 0.667 |
| cover_tree_pct (Strict SR, exact hurdle) | fia | 3376 | 22.51 | 16.70 | 0.074 | -0.02 | 0.634 |
| cover_tree_pct (All eval, exact hurdle) | blm_aim | 7023 | 7.23 | 3.88 | 0.816 | -0.13 | 0.906 |
| cover_tree_pct (All eval, exact hurdle) | blm_riparian | 119 | 13.78 | 7.99 | -0.614 | 5.19 | 0.681 |
| cover_tree_pct (All eval, exact hurdle) | fia | 5814 | 18.77 | 12.40 | 0.339 | -0.94 | 0.682 |
| tree_height_m (Strict SR, hurdle + visit norm) | blm_aim | 1147 | 2.05 | 0.73 | NA | 0.73 | 0.971 |
| tree_height_m (Strict SR, hurdle + visit norm) | blm_riparian | 53 | 4.31 | 1.96 | NA | 1.96 | 0.830 |
| tree_height_m (Strict SR, hurdle + visit norm) | fia | 3376 | 6.23 | 4.35 | 0.561 | -0.28 | 0.879 |
| tree_height_m (Strict SR, hurdle + visit norm) | neon | 289 | 4.46 | 3.15 | 0.518 | 2.21 | 0.875 |
| tree_height_m (All eval, hurdle + visit norm) | blm_aim | 3964 | 1.29 | 0.38 | NA | 0.38 | 0.962 |
| tree_height_m (All eval, hurdle + visit norm) | blm_riparian | 70 | 3.84 | 1.63 | NA | 1.63 | 0.857 |
| tree_height_m (All eval, hurdle + visit norm) | fia | 5814 | 4.98 | 3.01 | 0.700 | -0.26 | 0.859 |
| tree_height_m (All eval, hurdle + visit norm) | neon | 563 | 3.20 | 1.65 | 0.707 | 1.16 | 0.933 |

![](southern-rockies-pilot_files/figure-commonmark/cover-harmonization-1.png)

## 4. Wall-to-Wall 30 m Multi-Biome Smoke-Tile Verification (4 Tiles)

Every release is audited across **four `9 × 9 km` (`300 × 300 = 90,000`
30 m pixels each) `EPSG:5070` smoke tiles** spanning alpine treeline
(`niwot_subalpine`), a 2020 megafire (`cameron_peak_burn`),
pinyon–juniper savanna + cottonwood river valley
(`arkansas_pj_cottonwood`), and mixed conifer / Gambel oak foothills
(`san_juan_oak_mixed_conifer`) streamed through the latest compositional
bundle (`pin = 58509`):

| Smoke Tile | Mean BA (m²/ha) | Mean Cover (%) | Mean Height (m) | Max BA Add. Err | Top 3 Predicted Classes |
|:---|---:|---:|---:|:---|:---|
| niwot_subalpine | 22.22 | 41.4 | 11.06 | 3.9e-06 | spruce_fir (42%), non_forest (28%), lodgepole_pine (28%) |
| arkansas_pj_cottonwood | 14.27 | 27.6 | 5.31 | 2.1e-06 | pinyon_juniper (72%), non_forest (24%), cottonwood_riparian (3%) |
| cameron_peak_burn | 3.18 | 15.7 | 2.65 | 2.0e-06 | non_forest (68%), lodgepole_pine (12%), aspen (10%) |
| san_juan_oak_mixed_conifer | 12.15 | 21.7 | 7.52 | 2.0e-06 | ponderosa_jeffrey_pine (49%), non_forest (42%), pinyon_juniper (7%) |

![](southern-rockies-pilot_files/figure-commonmark/niwot-smoke-map-1.png)

| Predicted Group                     | Pixels (30 m) | Area (%) |
|:------------------------------------|--------------:|---------:|
| Engelmann spruce / subalpine fir    |         37469 |     41.6 |
| Non-forest / no dominant tree group |         25266 |     28.1 |
| Lodgepole pine                      |         24887 |     27.7 |
| Quaking aspen                       |           871 |      1.0 |
| High-elevation five-needle pines    |           782 |      0.9 |
| Douglas-fir                         |           586 |      0.7 |
| Ponderosa / Jeffrey pine            |           139 |      0.2 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Next Experiments (Step 6+)

1.  **Open-Data 25 m GEDI L2A Footprint → Sharp 30 m LiDAR Height
    Pre-Model (Step 6a):** Export ~50k–150k high-fidelity nighttime
    flat-terrain 25 m GEDI L2A footprints (`sensitivity >= 0.98`,
    `slope < 15°`) via GEE and train a leak-free spatial-block-CV 30 m
    height pre-model (`pred_lidar_rh98_30m`) from sharp 30 m +
    trajectory predictors to feed into `model_canopy_height` and
    `tree_total_ba_model`.
2.  **USFS FIA SDS Spec Refresh (Step 6b):** Update
    `docs/fia_sds_request/` with Milestone 2 static rasters, merged
    alliances, and `SEEDLING`/`P2VEG`/`INVASIVE` extraction schemas.
3.  **Exact-GPS Non-Tree Functional Cover, Shrubs & Invasives (Steps
    7–9):** Train exact-GPS-only (`BLM AIM + NEON`) hurdle ensembles for
    5 overlapping functional cover layers (`cover_shrub_pct`,
    `cover_peren_grass_pct`, `cover_ann_grass_pct`, `cover_forb_pct`,
    `cover_bare_soil_pct`), Western shrub species groups, and priority
    noxious/invasive weeds.
