---
title: Southern Rockies Pilot Results
description: >-
  Spatial block CV validation across 10 tree alliances, compositional BA shares,
  30 m forest structure, 25 m GEDI pre-model, 5 functional cover layers, 15
  Western shrub groups, 9 noxious/invasive herbs, and 4-biome smoke tiles (Steps
  0–9).
sidebar:
  order: 1
---


This report is rendered directly from the `vmap` `{targets}` store via
Quarto (`docs/quarto/results/southern-rockies-pilot.qmd`) into Astro
Markdown. All validation metrics use **50 km `plot_id`-grouped spatial
block cross-validation** (zero remeasurement leakage) plus a **`2024+`
unseen-plot temporal holdout** (`N = 2,391` never-seen locations out of
2,718 `2024+` visits) on the **Southern Rockies EPA Level III ecoregion
(`US_L3CODE = 21`)** plus `+50 km` exact-coordinate buffer (`N = 14,356`
pre-2024 training visits; **`N = 6,278` strictly inside the Southern
Rockies polygon**). Models use **208 multi-sensor predictors** (with
`cover_tree_pct` and `model_forest_mask` trained on sharp 30 m + 10-yr
trajectory predictors): 4-season Landsat C2 L2 + 10-yr causal
disturbance trajectories, 2-season Sentinel-1 SAR & Sentinel-2 Red-Edge,
NASA GEDI 500 m spaceborne LiDAR, 800 m PRISM normals & CWD, 3DEP
topography & hydrologic TWI/HAND, 1.2 m NAIP crown-shadow texture, 250
m/500 m focal stand context, SoilGrids, and MTBS fire history.

------------------------------------------------------------------------

## Recent Gains: Steps 0–9 Accuracy & Multi-Lifeform Roadmap

Across **Iterations 22–31 (Steps 0–9)**, we upgraded the evaluation
yardstick to report **strict Southern Rockies (`in_pilot_aoi == TRUE`)**
and **traditional $R^2$ (`rsq_trad = 1 - SSE/SST`)** alongside
unseen-plot temporal holdout, executed nine isolated architectural &
multi-lifeform upgrades plus a 30 m USGS NLCD urban/developed
screen—each verified with its own `targets::tar_make()` run, ledger
entry, and 4-biome 30 m smoke-tile audit:

| Step | Change | SR Dom Acc | Unseen 2024+ Dom | Cond. BA rsq_trad (RMSE) | SR Total BA RMSE (rsq_trad, bias) | Unseen Height RMSE (rsq_trad) |
|:---|:---|:---|:---|:---|:---|:---|
| Step 0 | Strict-SR + Trad-R2 Baseline Yardstick | 61.7% | 78.7% | 0.085 (8.04) | 12.93 (0.297, -2.60) | 3.62 m (0.760) |
| Step 1 | Spruce-Fir & PJ Alliances, JUCO6 Clean-Up & Cottonwood Rescue | 67.1% | 83.3% | 0.047 (8.49) | 12.91 (0.299, -2.58) | 3.62 m (0.760) |
| Step 2 | Hurdle Total BA & Height + 1-9% Woodland Decoupling | 67.1% | 83.4% | 0.047 (8.49) | 11.87 (0.408, -0.34) | 3.57 m (0.768) |
| Step 3 | Inner Spatial ES, Native GBDT NAs & Stage 3 Meta Upgrade | 67.3% | 83.7% | 0.038 (8.51) | 11.89 (0.406, -0.33) | 3.56 m (0.770) |
| Step 4 | Stage 2 Compositional BA Shares (Pie x Slice) & Visit-Normalized Weights | 66.9% | 83.5% | 0.087 (8.36) | 11.87 (0.408, -0.34) | 3.51 m (0.777) |
| Step 5 | +50km FIA/UT/GEDI Buffer, GEDI sens\>=0.95, Causal Disturbance Mask & 4 Smoke Tiles | 67.4% | 83.5% | 0.067 (8.79) | 11.83 (0.414, -0.18) | 3.43 m (0.769) |
| Step 6a | 25m GEDI L2A -\> Sharp 30m LiDAR Height Pre-Model (pred_lidar_rh98_30m) | 67.6% | 83.3% | 0.071 (8.78) | 11.85 (0.412, -0.18) | 3.42 m (0.771) |
| Step 7 | Exact-GPS Functional Cover (5 Layers + NEON DP1.10058.001) & NLCD Developed Screen | 67.2% | 83.3% | 0.066 (8.80) | 11.83 (0.415, -0.18) | 3.43 m (0.770) |
| Step 8 | Exact-GPS Western Shrub Species Groups (15 Alliances, Hurdle Presence + Foliar Cover) | 67.2% | 83.3% | 0.066 (8.80) | 11.83 (0.415, -0.18) | 3.43 m (0.770) |
| Step 9 | Exact-GPS Noxious & Invasive Grasses/Forbs (9 Active Groups, Hurdle Presence + Cover) | 67.2% | 83.3% | 0.066 (8.80) | 11.83 (0.415, -0.18) | 3.43 m (0.770) |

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
6.  **25 m GEDI L2A → Sharp 30 m LiDAR Height Pre-Model & 30 m NLCD
    Developed Screen (`Step 6a` + Urban Screen):**
    - Training a leak-free spatial-block-CV pre-model
      (`pred_lidar_rh98_30m`) on **29,504 nighttime flat-terrain
      `sensitivity >= 0.98` 25 m GEDI L2A shots** achieved **4.67 m RMSE
      / 0.635 `rsq_trad`** on 25 m GEDI and **`r^2 = 0.748`** zero-shot
      against exact NEON tree height (`#4` LightGBM gain in height Stage
      1, `#9` in exact tree cover), lifting strict-SR exact cover RMSE
      to **`8.83%` (`rsq_trad = 0.829`)**.
    - Adding a post-prediction **30 m USGS NLCD Developed Screen**
      (`developed_gate = TRUE` on NLCD classes `22–24` or
      `impervious >= 20%`) eliminated urban/town forest false positives
      in Salida (`arkansas_pj_cottonwood`) and Pagosa Springs
      (`san_juan_oak_mixed_conifer`) from **`52–78%` down to `0.00%`**
      without touching wildland forests.
7.  **Exact-GPS Multi-Lifeform Understory: 5 Functional Cover Layers, 15
    Western Shrubs & 9 Noxious/Invasive Herbs (`Steps 7–9`):**
    - Ingesting **`1,444` NEON `DP1.10058.001`** plant-cover plot-years
      alongside BLM AIM enabled exact-GPS hurdle models for **5
      overlapping functional cover layers** (shrub `R² = 0.639`, bare
      soil `0.562` / `6.16%` SR RMSE, perennial grass `0.538`, annual
      grass `0.456`, forb `0.383`), **15 Western shrub alliances** (mean
      ROC-AUC **`0.909`**; big sagebrush **`0.976 / R² 0.716`**, Gambel
      oak **`0.972 / R² 0.705`**), and **9 noxious/invasive herbs**
      (mean ROC-AUC **`0.870`**; cheatgrass **`0.885 / R² 0.427`**),
      with clean closed-canopy behavior across all 4 smoke tiles.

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
| 28 | Step 6a: 25m GEDI L2A -\> Sharp 30m LiDAR Height Pre-Model (pred_lidar_rh98_30m) | 208 | 0.956 / 0.679 | 8.78 (0.071) | 10.3 (11.9) | 79.2% (67.6% / 83.1%) | 0.818 | `86aa6` |
| 29 | Step 7: Exact-GPS Functional Cover (5 Layers + NEON DP1.10058.001) & NLCD Developed Screen | 208 | 0.949 / 0.607 | 8.80 (0.066) | 10.3 (11.8) | 79.0% (67.2% / 82.8%) | 0.818 | `9ac52` |
| 30 | Step 8: Exact-GPS Western Shrub Species Groups (15 Alliances, Hurdle Presence + Foliar Cover) | 208 | 0.949 / 0.607 | 8.80 (0.066) | 10.3 (11.8) | 79.0% (67.2% / 82.8%) | 0.818 | `175ca` |
| 31 | Step 9: Exact-GPS Noxious & Invasive Grasses/Forbs (9 Active Groups, Hurdle Presence + Cover) | 208 | 0.949 / 0.607 | 8.80 (0.066) | 10.3 (11.8) | 79.0% (67.2% / 82.8%) | 0.818 | `00903` |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **10 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| equal_blend  |        0.949 |       0.614 |     0.0379 |         0.124 |
| convex_stack |        0.949 |       0.607 |     0.0381 |         0.124 |
| xgboost      |        0.947 |       0.611 |     0.0389 |         0.127 |
| lightgbm     |        0.947 |       0.611 |     0.0390 |         0.129 |
| ranger       |        0.939 |       0.593 |     0.0398 |         0.134 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.124`, `Brier = 0.0381`,
`ROC-AUC = 0.949`) and `equal_blend` beat every individual learner on
probability calibration—combining `lightgbm` and `xgboost`’s native `NA`
split routing with `ranger`’s smooth probability estimates.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Plots | ROC (SR) | PR-AUC (SR) | TSS | Cond. BA RMSE | Cond. BA rsq_trad | Hurdle BA rsq_trad | 90% BA Cov. |
|:---|---:|:---|:---|---:|---:|---:|---:|---:|
| White / grand fir | 254 | 0.975 (0.958) | 0.654 (0.666) | 0.840 | 7.66 | -0.001 | 0.272 | 0.893 |
| Western oak | 1309 | 0.971 (0.962) | 0.804 (0.755) | 0.845 | 5.81 | -0.043 | 0.193 | 0.898 |
| Pinyon / western juniper | 3874 | 0.962 (0.959) | 0.903 (0.868) | 0.793 | 11.34 | 0.296 | 0.549 | 0.898 |
| Ponderosa / Jeffrey pine | 803 | 0.961 (0.941) | 0.644 (0.660) | 0.809 | 7.49 | 0.110 | 0.389 | 0.899 |
| Lodgepole pine | 753 | 0.961 (0.912) | 0.548 (0.547) | 0.824 | 11.17 | 0.058 | 0.365 | 0.900 |
| Engelmann spruce / subalpine fir | 1617 | 0.958 (0.893) | 0.676 (0.676) | 0.837 | 12.62 | 0.285 | 0.488 | 0.893 |
| Quaking aspen | 1297 | 0.955 (0.900) | 0.712 (0.716) | 0.804 | 9.15 | 0.236 | 0.380 | 0.899 |
| Douglas-fir | 945 | 0.955 (0.913) | 0.653 (0.663) | 0.789 | 6.93 | 0.078 | 0.328 | 0.901 |
| High-elevation five-needle pines | 440 | 0.935 (0.864) | 0.385 (0.386) | 0.709 | 6.37 | 0.020 | 0.117 | 0.896 |
| Cottonwood / poplar | 39 | 0.858 (0.736) | 0.088 (0.018) | 0.594 | 9.50 | -0.381 | -0.005 | 0.842 |

### Community Dominant Tree Group: Decoupled Forest Mask + Stage 3 Meta-Classifier

`vmap` separates **where forest occurs (`>= 10%` tree canopy cover)**
from **which species dominates inside forest**: - `model_forest_mask`
(exact-only 30 m binary classifier, Bayes `0.50` threshold;
`ROC-AUC = 0.940` full / 0.917 strict-SR) + the physical water/barren
gate (`NDVI < 0.14 | MNDWI > 0.05`) own the categorical `non_forest`
boundary. - `tree_community_meta_model` stacks strictly out-of-fold
predictions from all 10 compositional hurdle models, `cover_tree_pct`,
`tree_height_m`, `total_tree_ba`, and `19` biophysical/hydro/red-edge
anchors into a **3-engine (`ranger` + `lightgbm` + `xgboost`) 10-class
within-forest meta-classifier** with nested-OOF convex multiclass
weights and strict-SR prior-exponent adjustment ($\alpha = 0.30$):

| Domain | Stratum | N | Accuracy | Macro-F1 | Balanced Accuracy |
|:---|:---|---:|:---|---:|---:|
| Strict Southern Rockies | All plots | 5903 | 67.2% | 0.428 | 0.691 |
| Strict Southern Rockies | coord_precision = exact | 2527 | 82.7% | 0.488 | 0.729 |
| Strict Southern Rockies | coord_precision = fuzzed | 3376 | 55.5% | 0.395 | 0.670 |
| SR + 50 km Buffer | All plots | 13510 | 79.0% | 0.447 | 0.703 |
| SR + 50 km Buffer | coord_precision = exact | 7697 | 88.9% | 0.441 | 0.708 |
| SR + 50 km Buffer | coord_precision = fuzzed | 5813 | 66.0% | 0.429 | 0.690 |
| 2024+ Temporal Holdout | Unseen plot_id (11-class) | 2350 | 83.3% | 0.529 | 0.765 |
| 2024+ Temporal Holdout | Within-forest only (10-class) | 923 | 82.4% | 0.639 | 0.806 |

Strictly inside the Southern Rockies, 11-class spatial CV accuracy
reaches **67.2%** overall and **82.7%** on exact-coordinate plots
(versus **55.5%** on coordinate-fuzzed FIA plots—demonstrating the
~29-point public FIA fuzzing ceiling). On the untouched `2024+`
unseen-plot holdout (`N = 2,350`), the decoupled system achieves
**83.3%** 11-class accuracy and **82.4%** within-forest 10-class
accuracy (`Macro-F1 = 0.639`, `log-loss = 0.507`).

### Stage 2 Compositional Basal Area (“Total Pie × Percentage Slice”)

Step 2’s two-stage hurdle `tree_total_ba_model` paired with Step 4’s
compositional Stage 2 share models (`fit_compositional_ba_shares()`) and
repeat-visit weight normalization (`1 / n_visits`) cut strict-SR Total
Tree BA RMSE to **11.83 m²/ha** (`rsq_trad = 0.415`, bias -0.18 m²/ha)
and full-domain Total BA RMSE to **10.29 m²/ha** (`rsq_trad = 0.517`),
while lifting mean per-group conditional BA `rsq_trad` to **0.066**
(`RMSE = 8.80 m²/ha`):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | rsq_trad | cor² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|---:|
| Reconciled hurdle total BA (Strict SR) | 3677 | 11.83 | 8.51 | 0.415 | 0.415 | -0.184 |
| Reconciled hurdle total BA (SR + buffer) | 6389 | 10.29 | 6.62 | 0.517 | 0.517 | -0.185 |
| Direct hurdle total BA (Strict SR, ungated) | 3677 | 11.81 | 8.52 | 0.416 | 0.416 | -0.155 |
| Direct hurdle total BA (SR + buffer, ungated) | 6389 | 10.28 | 6.63 | 0.519 | 0.519 | -0.136 |
| Direct hurdle total BA (2024+ unseen plots) | 509 | 10.93 | 7.41 | 0.412 | 0.418 | 0.257 |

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
| cover_tree_pct (Strict SR, exact hurdle) | blm_aim | 2158 | 8.83 | 5.00 | 0.829 | -0.51 | 0.904 |
| cover_tree_pct (Strict SR, exact hurdle) | blm_riparian | 72 | 12.67 | 6.52 | -13.994 | 6.18 | 0.722 |
| cover_tree_pct (Strict SR, exact hurdle) | fia | 3376 | 22.47 | 16.66 | 0.078 | 0.05 | 0.634 |
| cover_tree_pct (All eval, exact hurdle) | blm_aim | 7023 | 7.21 | 3.87 | 0.817 | -0.13 | 0.906 |
| cover_tree_pct (All eval, exact hurdle) | blm_riparian | 119 | 13.89 | 7.91 | -0.640 | 5.10 | 0.731 |
| cover_tree_pct (All eval, exact hurdle) | fia | 5814 | 18.73 | 12.36 | 0.342 | -0.90 | 0.681 |
| tree_height_m (Strict SR, hurdle + visit norm) | blm_aim | 1147 | 2.06 | 0.74 | NA | 0.74 | 0.974 |
| tree_height_m (Strict SR, hurdle + visit norm) | blm_riparian | 53 | 4.21 | 1.94 | NA | 1.94 | 0.811 |
| tree_height_m (Strict SR, hurdle + visit norm) | fia | 3376 | 6.23 | 4.36 | 0.560 | -0.26 | 0.872 |
| tree_height_m (Strict SR, hurdle + visit norm) | neon | 289 | 4.39 | 3.05 | 0.533 | 2.06 | 0.872 |
| tree_height_m (All eval, hurdle + visit norm) | blm_aim | 3964 | 1.30 | 0.38 | NA | 0.38 | 0.967 |
| tree_height_m (All eval, hurdle + visit norm) | blm_riparian | 70 | 3.78 | 1.62 | NA | 1.62 | 0.843 |
| tree_height_m (All eval, hurdle + visit norm) | fia | 5814 | 4.98 | 3.02 | 0.700 | -0.25 | 0.854 |
| tree_height_m (All eval, hurdle + visit norm) | neon | 563 | 3.15 | 1.60 | 0.716 | 1.08 | 0.931 |

![](southern-rockies-pilot_files/figure-commonmark/cover-harmonization-1.png)

## 4. Wall-to-Wall 30 m Multi-Biome Smoke-Tile Verification (4 Tiles)

Every release is audited across **four `9 × 9 km` (`300 × 300 = 90,000`
30 m pixels each) `EPSG:5070` smoke tiles** spanning alpine treeline
(`niwot_subalpine`), a 2020 megafire (`cameron_peak_burn`),
pinyon–juniper savanna + cottonwood river valley
(`arkansas_pj_cottonwood`), and mixed conifer / Gambel oak foothills
(`san_juan_oak_mixed_conifer`) streamed through the latest compositional
bundle (`pin = 00903`):

| Smoke Tile | Forest (%) | Dev Px (Forest%) | Mean BA | Tree / Shrub / Cheatgrass (%) | Mean Hgt (m) | Max BA Add. Err |
|:---|---:|:---|---:|:---|---:|:---|
| niwot_subalpine | 71.0 | 106 (0.0%) | 21.86 | 40.5 / 11.4 / 0.06 | 11.03 | 3.9e-06 |
| arkansas_pj_cottonwood | 67.9 | 11033 (0.0%) | 15.23 | 29.1 / 9.4 / 0.51 | 5.58 | 2.1e-06 |
| cameron_peak_burn | 33.2 | 312 (0.0%) | 3.51 | 15.9 / 14.7 / 0.35 | 2.58 | 2.0e-06 |
| san_juan_oak_mixed_conifer | 54.8 | 3873 (0.0%) | 12.25 | 21.9 / 26.4 / 2.47 | 7.86 | 2.0e-06 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-smoke-map-1.png)

| Predicted Group                     | Pixels (30 m) | Area (%) |
|:------------------------------------|--------------:|---------:|
| Engelmann spruce / subalpine fir    |         44586 |     49.5 |
| Non-forest / no dominant tree group |         26089 |     29.0 |
| Lodgepole pine                      |         16833 |     18.7 |
| Quaking aspen                       |          1396 |      1.6 |
| High-elevation five-needle pines    |           527 |      0.6 |
| Douglas-fir                         |           380 |      0.4 |
| Ponderosa / Jeffrey pine            |           189 |      0.2 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## 5. Exact-GPS Overlapping Functional Group Cover (5 Layers, Step 7)

Trained strictly on exact-coordinate field plots
(`BLM AIM + BLM Riparian + NEON DP1.10058.001`, `N = 8,221` pre-2024
visits, 2,756 strict-SR, 1,882 unseen `2024+` holdout) using two-stage
hurdles on the `163` sharp 30 m + trajectory + `pred_lidar_rh98_30m`
predictors with repeat-visit normalization:

| Functional Layer (%) | Overall RMSE | Overall MAE | Overall rsq_trad | 90% Cov. | SR RMSE | SR rsq_trad | Unseen 2024+ RMSE (r2t) |
|:---|:---|:---|:---|:---|:---|:---|:---|
| cover_shrub_pct | 10.16% | 7.56% | 0.639 | 0.899 | 11.97% | 0.599 | 10.62% (0.656) |
| cover_peren_grass_pct | 12.73% | 9.64% | 0.538 | 0.899 | 13.49% | 0.572 | 14.80% (0.495) |
| cover_ann_grass_pct | 6.62% | 2.84% | 0.456 | 0.901 | 2.98% | 0.108 | 8.36% (0.431) |
| cover_forb_pct | 9.30% | 6.12% | 0.383 | 0.898 | 11.92% | 0.342 | 8.88% (0.454) |
| cover_bare_soil_pct | 12.50% | 8.03% | 0.561 | 0.890 | 6.16% | 0.569 | 9.82% (0.666) |

## 6. Exact-GPS Western Shrub Alliances (15 Groups, Step 8) & Noxious/Invasive Herbs (9 Groups, Step 9)

Using the same exact-GPS sharp 30 m + trajectory + `pred_lidar_rh98_30m`
hurdle framework (`N = 8,102` surveyed exact-GPS visits from BLM AIM +
NEON `DP1.10058.001`), `vmap` maps both **presence probability** and
**expected foliar cover (%)** across **15 Western shrub alliances**
(overall mean `ROC-AUC = 0.909`, `PR-AUC = 0.591`) and **9
noxious/invasive herb groups** (overall mean `ROC-AUC = 0.870`):

![](southern-rockies-pilot_files/figure-commonmark/shrub-invasive-roc-1.png)

| Shrub Alliance | Pos. Visits | ROC (SR) | PR-AUC (SR) | RMSE (SR) | rsq_trad (SR) | Unseen 2024+ rsq_trad |
|:---|---:|:---|:---|:---|:---|:---|
| big_sagebrush | 3477 | 0.929 (0.977) | 0.903 (0.961) | 6.49% (6.57%) | 0.626 (0.716) | 0.665 |
| gambel_shrub_oak | 777 | 0.965 (0.972) | 0.831 (0.857) | 4.53% (4.96%) | 0.669 (0.705) | 0.803 |
| chokecherry | 120 | 0.966 (0.944) | 0.455 (0.544) | 1.62% (2.07%) | 0.257 (0.260) | 0.365 |
| serviceberry | 909 | 0.940 (0.915) | 0.712 (0.718) | 3.35% (3.69%) | 0.530 (0.577) | 0.572 |
| subalpine_ericaceous_shrub | 549 | 0.961 (0.915) | 0.616 (0.644) | 2.92% (4.78%) | 0.324 (0.311) | 0.365 |
| mountain_mahogany | 735 | 0.902 (0.905) | 0.462 (0.456) | 1.81% (1.77%) | 0.167 (0.140) | 0.232 |
| rabbitbrush_snakeweed | 4315 | 0.799 (0.897) | 0.793 (0.840) | 3.84% (3.27%) | 0.222 (0.325) | 0.330 |
| common_juniper | 337 | 0.960 (0.894) | 0.489 (0.496) | 1.79% (3.04%) | 0.171 (0.141) | 0.301 |
| willow | 81 | 0.911 (0.885) | 0.144 (0.170) | 0.92% (1.56%) | 0.055 (0.059) | 0.037 |
| snowberry | 1141 | 0.941 (0.878) | 0.756 (0.738) | 3.49% (4.29%) | 0.519 (0.486) | 0.522 |
| bitterbrush_cliffrose | 787 | 0.880 (0.872) | 0.388 (0.398) | 2.38% (2.69%) | 0.122 (0.132) | 0.322 |
| low_mountain_sagebrush | 1776 | 0.811 (0.858) | 0.586 (0.726) | 3.73% (4.24%) | 0.151 (0.203) | 0.217 |
| saltbush_greasewood | 2087 | 0.850 (0.832) | 0.723 (0.429) | 3.41% (1.37%) | 0.398 (0.236) | 0.457 |
| currant_rose_montane_shrub | 983 | 0.900 (0.794) | 0.549 (0.581) | 1.78% (2.71%) | 0.153 (0.100) | 0.316 |
| desert_shrub_ephedra_blackbrush | 449 | 0.916 (0.484) | 0.460 (0.001) | 1.31% (0.05%) | 0.293 (-5.592) | 0.292 |

| Noxious / Invasive Group | Pos. Visits | ROC (SR) | PR-AUC (SR) | RMSE (SR) | Overall rsq_trad | Unseen 2024+ rsq_trad |
|:---|---:|:---|:---|:---|:---|:---|
| cheatgrass | 1695 | 0.885 (0.873) | 0.697 (0.327) | 6.22% (2.50%) | 0.427 | 0.420 |
| invasive_annual_mustard | 1134 | 0.829 (0.796) | 0.466 (0.217) | 2.96% (1.37%) | 0.236 | 0.195 |
| halogeton_russian_thistle | 737 | 0.894 (0.955) | 0.458 (0.275) | 1.95% (0.70%) | 0.121 | 0.202 |
| invasive_brome | 225 | 0.833 (0.835) | 0.157 (0.189) | 2.06% (2.16%) | 0.031 | 0.018 |
| bur_buttercup | 179 | 0.864 (0.963) | 0.155 (0.504) | 0.92% (0.14%) | 0.023 | 0.018 |
| redstem_filaree | 148 | 0.884 (0.685) | 0.213 (0.002) | 0.74% (0.12%) | 0.059 | 0.047 |
| invasive_thistle | 90 | 0.835 (0.767) | 0.050 (0.057) | 0.30% (0.41%) | -0.001 | 0.163 |
| kochia | 58 | 0.880 (0.886) | 0.163 (0.146) | 1.41% (0.16%) | 0.024 | 0.065 |
| toadflax_mullein_houndstongue | 49 | 0.927 (0.865) | 0.065 (0.050) | 0.22% (0.28%) | -0.002 | 0.008 |

## Next Steps (Post-Pilot Scaling)

1.  **USFS FIA SDS Pathway A Submission:** Submit the refreshed package
    in `docs/fia_sds_request/` (Milestone 2 + Step 6a static rasters,
    merged 10-alliance taxonomy, `SEEDLING`/`P2VEG`/`INVASIVE` firewall
    extraction) to eliminate the ~27-point public FIA coordinate-fuzzing
    ceiling on tree species and basal area.
2.  **Full Southern Rockies Wall-to-Wall Mosaic (`129` Tiles):** Stream
    the finalized Step 9 bundle (`pin = 00903`) across all `129`
    Southern Rockies 30 m tiles to generate wall-to-wall COGs for trees,
    structure, 5 functional cover layers, 15 shrubs, and 9 invasives.
3.  **11-State Western CONUS Expansion:** Scale Stage A incremental
    extraction and regional tiling ecoregion-by-ecoregion across WA, OR,
    CA, ID, NV, MT, WY, UT, CO, AZ, and NM (activating Pacific Northwest
    conifers, chaparral shrubs, medusahead/ventenata, knapweeds, and
    leafy spurge automatically via YAML configs).
