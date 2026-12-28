---
title: What Drove Accuracy Gains
description: >-
  Quantitative attribution of the highest-leverage accuracy gains across 31 vmap
  iterations, covariate-family importance across 12 production models, engine
  stacking lift, and negative ablations.
sidebar:
  order: 2
---


Across **31 logged spatial-CV iterations** (1,671 → 13,510 training
visits; 30 → 208 covariates; plus `pred_lidar_rh98_30m` and the 30 m
NLCD urban screen), `vmap` reduced exact-GPS tree canopy cover RMSE from
**13.7% → 8.83%** (7.21% full domain), reduced reconciled Total BA RMSE
from **13.6 → 10.29 m²/ha** (cutting strict-SR bias by **93%**), lowered
canopy height RMSE from **5.92 → 3.89 m** (3.43 m on unseen `2024+`
plots), and lifted dominant community accuracy from **48.6% → 79.0%**
(88.9% on exact-GPS plots).

This page dissects **what actually moved the needle**—quantifying
same-domain marginal gains across every iteration, mapping which sensor
families drive each vegetation model, comparing algorithm stacking
against feature/target design, and documenting the ablations that
**failed or were reverted**.

------------------------------------------------------------------------

## Executive Findings: Five High-Leverage Principles

1.  **Target architecture and label fidelity beat hyperparameter tuning
    by roughly 10×.** Consistent `>= 10%` canopy-cover label alignment
    (`Iter 18`, `+8.1 pp` dom. acc.), ecological alliance grouping
    (`Iter 23`, `+5.4 pp` strict-SR dom. acc.), two-stage hurdle models
    (`Iter 13`, `-1.54%` cover RMSE; `Iter 24`, `-1.04 m²/ha` strict-SR
    BA RMSE & `-87%` bias), and compositional Stage 2 BA shares
    (`Iter 26`, `2.3×` conditional BA `rsq_trad`) produced far larger
    leaps than switching or tuning tree-ensemble engines (`~0.01–0.02`
    RMSE stacking gain).
2.  **Coordinate precision dictates which spatial scale of covariates
    helps—and which hurts.** Exact-GPS 30 m models (`model_forest_mask`,
    `model_cover_tree`, understory cover/species) gain sharply from
    sub-pixel **1.2 m NAIP crown-shadow texture** (**53% of all LightGBM
    gain** in `model_forest_mask`!) and sharp 30 m optical/SAR
    features—and actively **degrade** (`+0.74%` RMSE in `Iter 8`) if fed
    `250 m / 500 m` focal blur. Conversely, fuzzed-coordinate FIA models
    (`tree_total_ba_model`, `model_canopy_height`) rely heavily on
    `250 m / 500 m` focal context and 500 m GEDI LiDAR to bridge
    ~0.5–1.0 mi FIA coordinate jitter (`-0.84 m²/ha` BA RMSE, `-0.38 m`
    height RMSE in `Iter 8`).
3.  **Phenology and disturbance physics carry distinct signatures per
    lifeform.**
    - **Evergreen tree cover & forest mask:** 1.2 m NAIP crown-shadow
      contrast + winter Landsat EVI/NDVI + Sentinel-1 VH × TCW + 30 m
      LiDAR pre-model.
    - **Shrub & perennial grass cover:** 800 m PRISM climate water
      deficit (`prism800_cwd_mm`), summer precip/VPD, and 4-season
      Landsat.
    - **Annual grass & cheatgrass (`BRTE`):** Early-spring NDVI/EVI
      green-up (`ls_spring_ndvi`, `ls_spring_evi`), summer-minus-spring
      senescence drop (`ls_d_ndvi_sum_spr`), and 10-yr post-fire NBR
      recovery.
    - **Bare soil:** Shortwave-infrared / brightness reflectance
      (`ls_swir2`, `ls_red`, `ls_tc_bright` = `52%` from 4-season
      Landsat alone).
4.  **Causal disturbance and urban screening fix real-world map
    artifacts that plot CV hides.** Plot networks rarely sample downtown
    Salida or 1-year-old severe wildfire scars. Masking stale pre-fire
    GEDI (`Step 5`) dropped false `>15 m` trees in the 2020 Cameron Peak
    burn from double digits to **`0.0%`**, and the 30 m USGS NLCD
    developed screen cut urban forest false positives from **`52–78%` →
    `0.00%`** with zero wildland penalty.
5.  **Public FIA coordinate fuzzing is now the single largest accuracy
    ceiling on trees.** Across identical predictors, exact-GPS plots
    outscore fuzzed FIA plots by **+27.2 pp** on strict-SR dominant
    accuracy (82.8% vs. 55.5%) and **`+0.251 r²`** on zero-shot 30 m
    LiDAR canopy height (`0.748` NEON vs. `0.497` FIA).

------------------------------------------------------------------------

## 1. Attribution of Top Single-Iteration Gains

> **Important methodological distinction (Same-Domain Gain vs. Domain
> Expansion):** Two iterations expanded the geographic evaluation pool
> outward into the `+50 km` buffer (`Iter 14`: `+5,005` low-cover
> rangeland BLM AIM plots; `Iter 27 / Step 5`: `+6,530` buffer FIA/UT
> plots). Expanding into treeless rangelands mechanically lowers
> full-domain cover/height RMSE because `0%`-tree plots are easier to
> predict than closed forests. To avoid over-crediting evaluation-mix
> shifts, the analysis below **explicitly separates pure same-domain
> leaps** from buffer-expansion steps and uses **strict-SR
> (`in_pilot_aoi == TRUE`)** metrics from Step 0 (`#22`) onward.

![](accuracy-drivers_files/figure-commonmark/driver-top-gains-1.png)

### Summary of the Top Verified Breakthroughs

| Rank | Upgrade (Iteration) | Primary Pillar | Verified Same-Domain Jump | Why It Worked |
|:--:|:---|:---|:---|:---|
| **1** | **Exact-only hurdle tree cover + `>=10%` mask** (`Iter 13`) | Target Architecture | Exact cover RMSE **`11.15% -> 9.61%` (`-1.54%`)**, `R² +4.8 pp` | Removed fuzzed FIA noise from cover training and stopped single-stage regression from smearing `2–5%` canopy floors onto treeless meadows. |
| **2** | **USFS `>=10%` label alignment + tuned early-stopped GBDTs** (`Iter 18`) | Data & Labels | Dom. acc. **`64.8% -> 73.0%` (`+8.1 pp`)**, exact acc. **`+11.8 pp`** | Aligned FIA and BLM/NEON forest definitions to the same `>=10%` canopy cover cutoff, eliminating contradictory `non_forest` labels on open stands. |
| **3** | **Two-stage hurdle Total BA & Height** (`Iter 24 / Step 2`) | Target Architecture | Strict-SR BA RMSE **`12.91 -> 11.87 m²/ha`**, `rsq_trad +10.9 pp`, **bias `-87%`** | Split presence (`P(BA > 0)`) from positive-plot magnitude with Stage 2-only bias correction, stopping treeless zeros from dragging forest BA down. |
| **4** | **Ecological alliances + shrub clean-up + FIA seedlings** (`Iter 23 / Step 1`) | Target Architecture | Strict-SR dom. acc. **`61.7% -> 67.1%` (`+5.4 pp`)**, unseen `2024+` **`+4.6 pp`** | Merged spectrally inseparable `spruce_fir` and `pinyon_juniper` pairs, stripped prostrate shrubs (`JUCO6`, `PRVI`), and captured post-fire seedling stands. |
| **5** | **`sqrt` BA transform + Total-BA reconciliation** (`Iter 3`) & **Compositional Stage 2 BA shares** (`Iter 26 / Step 4`) | Target Architecture | Total BA **`13.6 -> 12.4 m²/ha`** (`Iter 3`); Cond. BA **`rsq_trad 0.038 -> 0.088` (`2.3×`)** (`Iter 26`) | Decoupled total stand density (“the pie”) from species composition (“percentage slices”), doubling per-species conditional BA skill with exact additivity. |
| **6** | **4-season Landsat + PRISM phenology** (`Iters 2 & 5`) | Remote Sensing | Exact cover RMSE **`-1.10%`** (`R² +6.8 pp`); dom. acc. **`+2.6 pp`** | Winter/spring/fall imagery separated evergreen conifers from deciduous aspen, snowpack, and senescent grass. |
| **7** | **250 m/500 m focal context (`Iter 8`) + Dual-scale 30 m split (`Iter 9`)** | Remote Sensing + Arch. | Total BA **`-0.84 m²/ha`**, Height **`-0.38 m`** (`Iter 8`); Exact cover **`-0.74%`** (`Iter 9`) | Matched predictor resolution to label precision: coarse focal context absorbed FIA fuzzing on BA/Height while sharp 30 m predictors preserved exact cover edges. |
| **8** | **Milestone 2 biophysical stack: 1.2 m NAIP, 800 m PRISM CWD, 3DEP TWI/HAND** (`Iter 19`) | Remote Sensing | Total BA **`-0.34 m²/ha`**, Cover **`-0.20%`**, `2024+` dom. **`+1.7 pp`** | Sub-pixel NAIP crown-shadow texture became the `#1` forest-mask signal (`>52%` gain) while 800 m CWD anchored shrub/grass/conifer moisture niches. |
| **9** | **NASA GEDI 500 m (`Iter 11`) + causal fire mask (`Iter 27`) + 25 m GEDI → 30 m LiDAR (`Iter 28`)** | Remote Sensing | Height **`-0.24 m`** (`Iter 11`) + **`-0.07 m` SR** (`Iter 27`); Exact cover **`8.88% -> 8.83%`** (`Iter 28`) | Direct canopy height physics (`r² = 0.748` zero-shot on exact NEON) plus zero false `>15 m` canopy in the 2020 Cameron Peak severe burn scar. |

------------------------------------------------------------------------

## 2. Which Covariate Families Actually Carry the Signal?

Extracting normalized variable importance directly from the live
`_targets` production ensembles reveals **why** no single sensor
suffices across Western US vegetation: every lifeform and structural
attribute draws from a markedly different part of the multi-sensor
stack.

![](accuracy-drivers_files/figure-commonmark/covariate-family-heatmap-1.png)

### Top 5 Individual Predictors by Model

| Model | Top 5 Predictors |
|:---|:---|
| 30m Forest Mask (Exact GPS) | `naip_crown_contrast`, `naip_shadow_frac`, `naip_ndvi_sd`, `ls_winter_evi`, `naip_nir_sd` |
| Tree Canopy Cover (Exact GPS) | `ls_swir1`, `s1_vh_x_tcw`, `naip_crown_contrast`, `s2_swir1`, `ls_winter_evi` |
| 30m LiDAR Pre-Model (25m GEDI) | `ls_green`, `s2_re1`, `s2_swir1`, `naip_bright_p10`, `ls_swir1` |
| Total Basal Area (Fuzzed FIA+NEON) | `ls_d_ndvi_sum_fall_f500`, `ls_swir2_f500`, `s1_vh_db_f500`, `gedi_rh98_x_cover`, `ls_winter_evi` |
| Canopy Height (FIA+AIM+NEON) | `soil_phh2o`, `gedi_fhd_mean`, `prism800_vpdmax_summer`, `gedi_rh98_mean`, `prism800_tmax_jul` |
| Shrub Cover (Exact GPS) | `prism800_cwd_mm`, `prism800_ppt_summer`, `ls_ndvi`, `elev_lat_adj_m`, `ls_evi` |
| Perennial Grass (Exact GPS) | `prism800_tmean`, `prism800_vpdmax`, `prism800_tmax`, `prism_vpdmax`, `s1_vv_db` |
| Annual Grass (Exact GPS) | `ls_spring_ndvi`, `elev_m`, `ls_d_ndvi_sum_spr`, `ls_spring_evi`, `prism800_tmax_jul` |
| Forb Cover (Exact GPS) | `s1_vh_x_ndvi`, `ls_d_ndvi_sum_win`, `ls_tc_green`, `ls_evi`, `ls_nbr` |
| Bare Soil (Exact GPS) | `ls_swir2`, `ls_red`, `ls_tc_bright`, `ls_spring_swir2`, `ls_green` |
| Big Sagebrush (Shrub Alliance) | `ls_fall_ndmi`, `ls_nir`, `prism800_tmean`, `ls_fall_nbr`, `prism800_pet_mm` |
| Cheatgrass (Invasive Herb) | `ls_spring_ndvi`, `ls_spring_evi`, `elev_m`, `ls_d_ndvi_sum_spr`, `prism800_tmax_jul` |

### Key Signal Insights From the Heatmap

- **1.2 m NAIP sub-pixel texture dominates exact-GPS tree detection:**
  `naip_crown_contrast` (`25.9%`), `naip_shadow_frac` (`12.4%`),
  `naip_ndvi_sd` (`9.1%`), and `naip_nir_sd` (`3.3%`) together
  contribute **\>52% of all LightGBM split gain** in
  `model_forest_mask`—because at 30 m optical resolution a dense
  irrigated pasture and a young conifer stand can share similar NDVI,
  whereas 1.2 m crown-and-shadow variance separates them cleanly.
- **Exact-GPS tree cover requires genuine multi-sensor fusion:** No
  single family exceeds 35% in `model_cover_tree`—top predictors span
  Landsat SWIR1 (`#1`), Sentinel-1 VH × TCW (`#2`), 1.2 m NAIP crown
  contrast (`#3`), Sentinel-2 SWIR1 & fall CIre (`#4`, `#9`), winter
  Landsat EVI (`#5`), and the Step 6a 30 m LiDAR pre-model
  (`pred_lidar_rh98_30m`, `#15` overall / `#4` LightGBM gain in
  canopy-height Stage 1).
- **Fuzzed FIA Total BA & Canopy Height lean on 500 m stand context +
  GEDI LiDAR:** Because public FIA plots are fuzzed ~0.5–1.0 mi,
  `tree_total_ba_model` puts `ls_d_ndvi_sum_fall_f500`, `ls_swir2_f500`,
  `s1_vh_db_f500`, and `gedi_rh98_x_cover` in its top 4 splits.
- **Understory cover & invasive weeds separate by phenology and water
  balance:**
  - **Shrub cover & Big Sagebrush:** Driven heavily by 800 m PRISM
    climatic water deficit (`prism800_cwd_mm`, `prism800_pet_mm`, summer
    precip) and fall/summer Landsat.
  - **Annual grass & Cheatgrass (`BRTE`):** Driven by spring green-up
    (`ls_spring_ndvi`, `ls_spring_evi`), spring-to-summer senescence
    (`ls_d_ndvi_sum_spr`), elevation/summer heat, and 10-yr post-fire
    NBR disturbance recovery (`ls_traj_nbr_recovery`).
  - **Bare soil:** Over half (`52%`) comes directly from 4-season
    Landsat soil-brightness & SWIR2 physics (`ls_swir2`, `ls_red`,
    `ls_tc_bright`).

------------------------------------------------------------------------

## 3. Model Engine Choice vs. Data & Architecture Engineering

How much accuracy came from ensembling `ranger` + `lightgbm` + `xgboost`
via nested OOF convex stacking compared to feature engineering and
target formulation?

| Target                   | Model        |     N | RMSE   | MAE   | rsq_trad | Bias   |
|:-------------------------|:-------------|------:|:-------|:------|:---------|:-------|
| Exact Tree Cover (%)     | ranger       |  7142 | 7.863  | 4.477 | 0.781    | -0.092 |
| Exact Tree Cover (%)     | lightgbm     |  7142 | 7.367  | 3.908 | 0.808    | -0.030 |
| Exact Tree Cover (%)     | xgboost      |  7142 | 7.405  | 3.935 | 0.806    | +0.009 |
| Exact Tree Cover (%)     | equal_blend  |  7142 | 7.424  | 4.042 | 0.805    | -0.052 |
| Exact Tree Cover (%)     | convex_stack |  7142 | 7.374  | 3.942 | 0.808    | -0.044 |
| Canopy Height (m)        | ranger       | 10411 | 4.109  | 2.307 | 0.736    | +0.073 |
| Canopy Height (m)        | lightgbm     | 10411 | 3.899  | 1.922 | 0.762    | +0.080 |
| Canopy Height (m)        | xgboost      | 10411 | 3.903  | 1.921 | 0.762    | +0.063 |
| Canopy Height (m)        | equal_blend  | 10411 | 3.914  | 2.026 | 0.760    | +0.070 |
| Canopy Height (m)        | convex_stack | 10411 | 3.892  | 1.927 | 0.763    | +0.075 |
| Total Basal Area (m²/ha) | ranger       |  6389 | 10.561 | 7.036 | 0.492    | -0.464 |
| Total Basal Area (m²/ha) | lightgbm     |  6389 | 10.318 | 6.633 | 0.515    | -0.060 |
| Total Basal Area (m²/ha) | xgboost      |  6389 | 10.288 | 6.622 | 0.518    | -0.063 |
| Total Basal Area (m²/ha) | equal_blend  |  6389 | 10.305 | 6.712 | 0.516    | -0.234 |
| Total Basal Area (m²/ha) | convex_stack |  6389 | 10.280 | 6.635 | 0.519    | -0.132 |

- **Gradient boosting (`lightgbm` / `xgboost`) beats Random Forest
  (`ranger`) cleanly across every continuous target:** `-0.49%` exact
  cover RMSE (`7.86% -> 7.37%`), `-0.21 m` canopy height RMSE
  (`4.11 -> 3.90 m`), and `-0.3 m²/ha` Total BA RMSE
  (`10.6 -> 10.3 m²/ha`), with **`lightgbm + xgboost` earning
  `78%–99.6%` of the convex-stack weight** (`model_cover_tree`:
  `65% lgb / 28% xgb / 7% rf`; `model_canopy_height`:
  `26% lgb / 74% xgb / 0.4% rf`; `tree_total_ba_model`:
  `29% lgb / 49% xgb / 22% rf`; `model_forest_mask`:
  `43% lgb / 42% xgb / 15% rf`).
- **Convex stacking provides reliable polish (`0.01–0.02` RMSE + lower
  variance across spatial folds), not miracles:** Total BA RMSE improved
  by **`-3.3 m²/ha`** across the 31-iteration roadmap
  (`13.6 -> 10.3 m²/ha`), whereas stacking over the best single booster
  accounts for **`~0.01–0.02 m²/ha`**. The lesson is clear: **getting
  the right labels, hurdle/compositional targets, and multi-sensor
  covariates mattered an order of magnitude more than squeezing the last
  0.1% out of tree hyperparameters.**

------------------------------------------------------------------------

## 4. The Single Largest Remaining Bottleneck: FIA Coordinate Fuzzing

Every experiment in `vmap` points to the same hard ceiling on tree
species and basal area accuracy: **public FIA ~0.5–1.0 mi coordinate
fuzzing & swapping**.

| Evaluation Test | Exact-GPS Plots (BLM AIM / NEON) | Fuzzed Public FIA Plots | Observed Fuzzing Penalty |
|:---|---:|---:|---:|
| **Strict-SR 11-Class Dominant Accuracy** | **82.8%** | 55.5% | **-27.2 pp** |
| **Full-Domain 11-Class Dominant Accuracy** | **88.9%** | 66.0% | **-22.9 pp** |
| **Zero-Shot 30 m LiDAR Height (`pred_lidar_rh98_30m`)** | **`r² = 0.748`** (exact NEON) | `r² = 0.497` (fuzzed FIA) | **`-0.251 r²`** |
| **Exact AIM vs. All-Source Tree Canopy Cover RMSE** | **8.83%** (SR AIM) | 13.69% (all incl. FIA) | **`+4.86%` RMSE** |

Because exact-GPS models already reach **88.9%** dominant accuracy
(82.8% strict SR) and **0.829 `rsq_trad`** on tree cover with our
current 30 m covariate stack, unlocking true-coordinate FIA extractions
behind the USFS firewall via our refreshed **FIA Spatial Data Services
(SDS) Pathway A package** (`docs/fia_sds_request/`) is by far the
highest-ROI remaining lever for Western tree species and basal area
mapping.

------------------------------------------------------------------------

## 5. What Did *Not* Help: Negative & Neutral Ablations

Knowing what to revert or leave out proved just as valuable as knowing
what to add:

| Ablation Tested | Iteration / Step | Empirical Outcome | Decision & Lesson |
|:---|:--:|:---|:---|
| **Adding `2000–2009` historical LFRDB NPS/USFS forest plots** | `Iter 20` | Overall dom. acc. **`-3.24 pp`** (`73.1% -> 69.9%`), exact acc. **`-6.05 pp`**, presence log-loss **`0.151 -> 0.176`** | **Reverted in `Iter 21`.** Pre-mountain-pine-beetle plots paired with modern imagery injected severe temporal label drift. |
| **Adding `250 m / 500 m` focal covariates to exact-GPS 30 m tree cover** | `Iter 8` | Exact AIM cover RMSE worsened **`+0.74%`** (`12.14% -> 12.88%`, `R² 0.730 -> 0.683`) | **Fixed in `Iter 9` via dual-scale split.** Never feed coarse focal blur to exact-GPS 30 m models; keep focal context exclusively for fuzzed-FIA targets. |
| **Feeding OOF shrub & bare-soil functional cover back into `model_forest_mask` / `model_cover_tree`** | `Step 7` | Forest-mask log-loss worsened **`0.418 -> 0.424`**; SR tree cover `rsq_trad` slipped **`0.425 -> 0.422`** | **Kept `feedback_into_tree_mask = false`.** Downstream models already access the raw 30 m multi-sensor stack directly; stacking noisy OOF understory predictions added variance without new signal. |
| **Single-stage continuous regression on zero-inflated targets** | `Iters 1–12` (cover), `1–23` (BA/height) | `-2.58 m²/ha` strict-SR BA bias; false `2–5%` canopy floors in treeless meadows | **Replaced with two-stage hurdles** (`Iters 13 & 24`), cutting BA bias by **93%** and cover RMSE by **`-1.54%`**. |
| **Gating continuous structure by the `>=10%` categorical forest mask** | `Iters 13–23` | Zeroed out `14,826` sparse `1–9%` woodland pixels on Niwot Ridge | **Decoupled in `Step 2` (`Iter 24`).** Reserve `>=10%` mask strictly for `dominant_group_id = 0`; let continuous BA/cover/height taper smoothly to zero via the hurdle probability and physical water/barren/urban gates. |
| **Unscreened multi-year GEDI 500 m over recent megafires** | `Iters 11–26` | Imputed pre-fire `>15 m` canopy height inside the 2020 Cameron Peak burn scar | **Fixed in `Step 5` (`Iter 27`).** Causal disturbance masking (`mtbs_years_since_fire <= 4` or severe NBR drop `> 0.25`) cut severe-burn `>15 m` predictions to **`0.0%`**. |
| **Fuzzed FIA `P2VEG` understory as fallback for closed-canopy weeds** | `Step 9` audit | Smoke tiles already showed realistic closed-canopy behavior (`cheatgrass <= 0.09%`, `forb 2.4–11.2%`, `shrub 6.3–14.7%` under `>=40%` tree canopy) | **Skipped fuzzed FIA understory.** Exact-GPS AIM + NEON `DP1.10058.001` (`N = 8,221`) generalized cleanly without introducing FIA fuzzing noise into understory maps. |
