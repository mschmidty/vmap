---
title: Metric Progression & Evaluation Guide
description: >-
  Visual progression of every spatial CV validation metric across all 31 vmap
  pilot iterations (Steps 0–9), multi-lifeform gains, and plain-English
  evaluation explainers.
sidebar:
  order: 3
---


Every `vmap` modeling experiment is logged automatically in
`experiments/runs.csv` using **50 km `plot_id`-grouped spatial block
cross-validation** (plus a `2024+` unseen-plot temporal holdout) so no
remeasurement or nearby plot ever leaks between training and validation.

This page plots how every accuracy, calibration, and uncertainty metric
evolved across **all 31 pilot iterations**, highlights our **most
important recent gains (Iterations 22–31 / Steps 0–9)** and where they
came from, and provides a plain-English guide to every evaluation
metric.

------------------------------------------------------------------------

## Recent Gains: What Drove Iterations 22–31 (Steps 0–9)

Starting at **Iteration 22 (Step 0)**, we upgraded the experiment ledger
so every run records **strict Southern Rockies
(`in_pilot_aoi == TRUE`)** metrics, **traditional $R^2$
(`rsq_trad = 1 - SSE/SST`)**, and **strictly unseen `2024+` `plot_id`
temporal holdout** metrics. Nine isolated upgrades then drove record
tree/structure accuracy and expanded `vmap` to full multi-lifeform
Western vegetation mapping:

| Metric | Step 0 (`#22`) | Latest (`#31` / Step 9) | Net Gain / Milestone | Primary Driver |
|:---|---:|---:|:---|:---|
| **Strict-SR Dominant Accuracy** | 61.7% | **67.2%** | **+5.46 pp** | Step 1 alliances + FIA `<10%`/`SEEDLING` + Step 5 `+6,530` buffer FIA + Step 6a 30 m LiDAR (`83.1%` exact SR) |
| **Strict-SR Total BA RMSE (`rsq_trad`)** | 12.93 (0.297) | **11.83 (0.415)** | **-1.11 m²/ha (+11.8 pp)** | Step 2 hurdle Total BA + Step 4 visit normalization + Step 5 `+50 km` FIA/GEDI (Full `rsq_trad = 0.517`) |
| **Strict-SR Total BA Bias** | -2.60 m²/ha | **-0.18 m²/ha** | **93% bias reduction** | Step 2 Stage 2-only bias correction + decoupling `1–9%` woodlands |
| **Strict-SR Exact Tree Cover (`rsq_trad`)** | 8.85% (0.828) | **8.83% (0.829)** | **-0.02% (+0.09 pp)** | Step 6a sharp 30 m `pred_lidar_rh98_30m` + NLCD developed screen (`0.00%` town false forest) |
| **Strict-SR Height RMSE (`rsq_trad`)** | 5.56 m (0.667) | **5.41 m (0.685)** | **-0.15 m (+1.74 pp)** | Step 2 hurdle + Step 5 causal GEDI fire mask + Step 6a `pred_lidar_rh98_30m` (`3.43 m` unseen) |
| **Step 7 · 5 Functional Cover Layers** | *New in `#29`* | **Shrub `0.639` · Bare `0.562` · PGrass `0.538`** | **`N = 8,221` exact GPS** | BLM AIM + `1,444` NEON `DP1.10058.001` cover plots on `163` sharp 30 m + LiDAR predictors |
| **Step 8 · 15 Western Shrub Alliances** | *New in `#30`* | **Mean ROC `0.909` · Big Sage `0.976` (`R² 0.716`)** | **15 active alliances** | Exact-GPS hurdle presence + foliar cover (`Gambel oak 0.972 / R² 0.705`) |
| **Step 9 · 9 Noxious / Invasive Herbs** | *New in `#31`* | **Mean ROC `0.870` · Cheatgrass `0.885` (`R² 0.427`)** | **9 active weed groups** | Exact-GPS hurdle presence + foliar cover (clean `<= 0.09%` closed-canopy behavior) |

> **Why earlier iterations (`14–21`) matter too:** Iterations `1–13`
> evaluated strictly inside the Southern Rockies polygon
> (`N = 1,671 -> 5,302`). Iterations `14–19` added `+50 km`
> exact-coordinate BLM TerrADat/LMF/Riparian AIM and NEON plots,
> decoupled the Bayes `0.50` `>= 10%` exact-only 30 m forest mask from
> within-forest species classification, and added **32 Milestone-2
> biophysical covariates** (800 m PRISM CWD, 3DEP TWI/HAND, 1.2 m NAIP
> crown-shadow texture), pushing strict-SR exact AIM cover RMSE below
> `9%` (**`8.85%`**). Iteration `20` ablated historical `2000–2009`
> LFRDB plots (reverted in Iter `21` due to pre-beetle-epidemic drift).
> Vertical dashed lines in the plots below mark **Iter 14** (`+50 km`
> buffer) and **Iter 22** (Steps 0–4 roadmap).

### Iteration Index

| Iter | Milestone | Train Plots | Predictors | Pin |
|---:|:---|:---|---:|:---|
| 1 | Summer-only Landsat (2022-2025 log1p) | 1,671 | 30 | — |
| 2 | \+ 4-Season Landsat & Seasonal PRISM | 1,671 | 73 | — |
| 3 | \+ Stage 2 sqrt + Reg. + Total-BA Reconcile | 1,671 | 73 | — |
| 4 | \+ 2018-2021 Backfill (5718 plots) | 3,755 | 73 | — |
| 5 | \+ 4-Season Structure & Community Meta-Stack | 3,755 | 73 | — |
| 6 | \+ Sentinel-1 RTC SAR & Sentinel-2 Red-Edge | 3,755 | 103 | `7f070` |
| 7 | \+ Height Harmonization & Ecological/TCW Features | 3,755 | 118 | `1e8e5` |
| 8 | \+ Multi-Scale 250m/500m Focal Context | 3,755 | 151 | `6e472` |
| 9 | \+ Sharp 30m Cover + Focal Species/BA/Height | 3,755 | 151 | `17388` |
| 10 | \+ 10yr Disturbance Trajectory & 2015-2017 Backfill | 5,302 | 162 | `6ae9c` |
| 11 | \+ NASA GEDI L2A/L2B/L4B 500m LiDAR | 5,302 | 175 | `be9ec` |
| 12 | \+ 30m Forest/Water Gate, Exact-Wt Cover & 3x3 Stand Smooth | 5,302 | 175 | `e2acc` |
| 13 | \+ Exact-Only \>=10% One-Way Forest Mask & Hurdle Cover (129 Sharp+Traj) | 5,302 | 175 | `a1e2f` |
| 14 | \+ 50km Buffer AIM Plots (5,005 Exact Plots) | 9,319 | 175 | `10f33` |
| 15 | \+ BLM LMF & Riparian AIM Exact Plots | 10,448 | 175 | `9e61e` |
| 16 | Drop Riparian BA Outliers + Exact-Weighted Species & Meta (2x) | 10,448 | 175 | `5c2f7` |
| 17 | \+ NEON Exact Plots, Bayes 0.50 Forest Mask & Decoupled Species Meta | 11,023 | 175 | `360c7` |
| 18 | Milestone 1: USFS \>=10% Label Alignment + Tuned Early-Stopped Boosters | 11,044 | 175 | `19efd` |
| 19 | Milestone 2: + PRISM 800m CWD, 3DEP Hydro TWI/HAND & NAIP 1m Texture | 11,044 | 207 | `56f8d` |
| 20 | Milestone 3: + Undisturbed Exact LFRDB NPS/USFS Forest Plots | 12,392 | 207 | `000dc` |
| 21 | Restore Milestone 2 Champion (Exclude 2000-2009 LFRDB) | 11,044 | 207 | `a3627` |
| 22 | Step 0: Strict-SR + Trad-R2 Baseline Yardstick | 11,044 | 207 | `19b16` |
| 23 | Step 1: Spruce-Fir & PJ Alliances, JUCO6 Clean-Up & Cottonwood Rescue | 11,047 | 207 | `f3f7d` |
| 24 | Step 2: Hurdle Total BA & Height + 1-9% Woodland Decoupling | 11,047 | 207 | `6140d` |
| 25 | Step 3: Inner Spatial ES, Native GBDT NAs & Stage 3 Meta Upgrade | 11,047 | 208 | `875e7` |
| 26 | Step 4: Stage 2 Compositional BA Shares (Pie x Slice) & Visit-Normalized Weights | 11,047 | 208 | `15b90` |
| 27 | Step 5: +50km FIA/UT/GEDI Buffer, GEDI sens\>=0.95, Causal Disturbance Mask & 4 Smoke Tiles | 13,510 | 208 | `58509` |
| 28 | Step 6a: 25m GEDI L2A -\> Sharp 30m LiDAR Height Pre-Model (pred_lidar_rh98_30m) | 13,510 | 208 | `86aa6` |
| 29 | Step 7: Exact-GPS Functional Cover (5 Layers + NEON DP1.10058.001) & NLCD Developed Screen | 13,510 | 208 | `9ac52` |
| 30 | Step 8: Exact-GPS Western Shrub Species Groups (15 Alliances, Hurdle Presence + Foliar Cover) | 13,510 | 208 | `175ca` |
| 31 | Step 9: Exact-GPS Noxious & Invasive Grasses/Forbs (9 Active Groups, Hurdle Presence + Cover) | 13,510 | 208 | `00903` |

------------------------------------------------------------------------

## 1. Stage 1 Species Presence Metrics (Binary Classification)

Stage 1 predicts the probability
$\hat{p}_g(x) = P(\text{species group } g \text{ present} \mid x)$
independently for each active tree species group (`11` groups in Iters
`1–22`; `10` refined alliances incl. rescued `cottonwood_riparian` in
Iters `23–26`). Each point below is the mean across active groups from
the 3-engine (`ranger` + `lightgbm` + `xgboost`) nested out-of-fold
convex stack.

![](metric-progression_files/figure-commonmark/presence-progression-1.png)

### What Each Presence Metric Measures

- **ROC-AUC (`0.5` random -\> `1.0` perfect):** Probability that a plot
  *with* species $g$ scores higher than a plot *without* species $g$.
  Reached **0.949** full-domain (0.904 strict-SR).
- **PR-AUC (Precision–Recall AUC):** Directly rewards sharp positive
  discrimination on rare/zero-inflated species. *Why the mean PR-AUC
  line steps down at Iter 23:* Rescuing ultra-rare `cottonwood_riparian`
  (`30` positive train plots, `PR-AUC = 0.151`) lowers the unweighted
  10-group average mechanically—while the merged `spruce_fir` (`0.854`)
  and `pinyon_juniper` (`0.939` / `0.872` SR) alliances jumped sharply.
- **Brier Score & Binary Log-Loss (lower is better):** Measure
  probability calibration. Nested OOF convex stacking (`ranger` +
  `lightgbm` + `xgboost`) plus Step 3’s native GBDT `NA` routing lowered
  mean log-loss to **0.124** and Brier to **0.0381**.

------------------------------------------------------------------------

## 2. Dominant Tree Community Metrics

These metrics evaluate the single-label dominant tree community map
(`non_forest` + active tree species groups; `12` classes through Iter
`22`, `11` refined alliance classes in Iters `23–26`).

![](metric-progression_files/figure-commonmark/community-progression-1.png)

### What Each Community Metric Measures

- **Exact vs. Fuzzed Accuracy:** Strictly inside the Southern Rockies,
  Step 1’s alliances + seedling alignment lifted exact-coordinate
  accuracy from `78.7% -> 83.3%` (`+4.6 pp`) and fuzzed FIA accuracy
  from `48.9% -> 54.5%` (`+5.6 pp`). The persistent ~29-point gap
  between exact and fuzzed plots quantifies public FIA ~0.5–1.0 mi
  coordinate jitter directly.
- **Unseen `2024+` Temporal Holdout:** Filtering strictly to never-seen
  `plot_id` locations (`N = 2,181`) prevents repeat-visit inflation and
  reaches **83.3%** `11`-class accuracy (and **`81.0%`** `10`-class
  within-forest accuracy).
- **Macro-F1 & Balanced Accuracy:** Unweighted across all classes, so
  adding ultra-rare `cottonwood_riparian` (`8` dominant train plots)
  keeps overall Macro-F1 conservative (`0.430` CV, `0.646` within-forest
  `2024+`) while preserving rare riparian mapping.

------------------------------------------------------------------------

## 3. Basal Area Metrics (Hurdle Total BA & Compositional Stage 2 Shares)

Basal area (`m²/ha`, live stems) is measured on public FIA and
exact-coordinate NEON forest plots. Notice the two dramatic inflections
in **Step 2 (#24)** (two-stage hurdle Total BA) and **Step 4 (#26)**
(compositional Stage 2 BA shares + repeat-visit weight normalization):

![](metric-progression_files/figure-commonmark/ba-progression-1.png)

### Why Traditional $R^2$ (`rsq_trad = 1 - SSE/SST`) Matters for Basal Area

- Earlier iterations logged `yardstick::rsq()` (squared Pearson
  correlation $\text{cor}(y, \hat{y})^2$), which ignores systematic bias
  and slope shrinkage. Starting at Step 0 (#22), `vmap` tracks
  **`rsq_trad = 1 - SSE/SST`** alongside `cor²`:
  - **Step 2 (Hurdle Total BA):** Cut strict-SR Total BA RMSE from
    **`12.91 -> 11.87 m²/ha`**, jumped **`rsq_trad` from
    `0.299 -> 0.408`** (`+10.9 pp`), and slashed bias by **87%**
    (`-2.58 -> -0.34 m²/ha`).
  - **Step 4 (Compositional BA Shares + Visit Normalization):** Replaced
    10 noisy independent conditional BA models with
    $s_g = \text{BA}_g / \text{BA}_{\text{total}}$ share models, **more
    than doubling** mean conditional BA `rsq_trad` from **`0.038`
    (Step 3) -\> `0.088` (Step 4)** (with `spruce_fir = 0.311`,
    `pinyon_juniper = 0.283`, `aspen = 0.215`, `ponderosa = 0.110`),
    while pushing reconciled Total BA to new records (`11.87 m²/ha` SR /
    `11.45 m²/ha` full, `rsq_trad = 0.408` / `0.449`).

------------------------------------------------------------------------

## 4. 30 m Forest Structure Metrics (Tree Canopy Cover & Height)

Tree canopy cover (`cover_tree_pct`, `[0, 100]%`) and harmonized tree
height (`tree_height_m`, `m`) use exact-coordinate / hurdle ensembles
decoupled from the `>= 10%` categorical forest mask so sparse `1%–9%`
woodlands remain continuous.

![](metric-progression_files/figure-commonmark/structure-progression-1.png)

### What Drove the Forest Structure Gains

- **Exact AIM Tree Canopy Cover (`8.83%` RMSE / `rsq_trad = 0.829`
  strict SR; `7.21%` RMSE full):**
  1.  **4-season Landsat + Sentinel-1/2 (`Iters 5–6`)** separated
      evergreen canopy from snow and herbaceous understory.
  2.  **Dual-scale predictor split (`Iter 9`)** kept cover on sharp 30 m
      predictors (undoing `Iter 8`’s 500 m focal blur).
  3.  **Exact-only two-stage hurdle + 10-yr trajectory (`Iter 13`)**
      eliminated fuzzed-FIA noise and green-meadow overprediction
      floors.
  4.  **Milestone 2 biophysical covariates (`Iter 19`)** — 800 m PRISM
      CWD, 3DEP TWI/HAND, and **1.2 m NAIP crown-shadow texture** — plus
      **Step 6a (`#28`) sharp 30 m `pred_lidar_rh98_30m`** pushed
      strict-SR exact cover RMSE to **`8.83%`** (`rsq_trad = 0.829`),
      while the **30 m NLCD developed screen** eliminated urban/town
      forest false positives (`0.00%`).
- **Harmonized Canopy Height (`5.41 m` RMSE / `rsq_trad = 0.685` strict
  SR; `3.43 m` RMSE / `rsq_trad = 0.770` unseen `2024+`):**
  1.  **250 m / 500 m focal context (`Iter 8`) + NASA GEDI 500 m LiDAR
      (`Iter 11`)** anchored canopy structure across elevation bands.
  2.  **Step 2 (`#24`) hurdle height + riparian overhang screening**
      (`naip_crown_contrast > 0.35` on `blm_riparian` `0 m` plots) cut
      strict-SR RMSE from `5.56 -> 5.48 m`.
  3.  **Step 5 (`#27`) `+50 km` buffer GEDI (`sens >= 0.95`) & causal
      megafire masking + Step 6a (`#28`) `pred_lidar_rh98_30m`** lowered
      strict-SR height RMSE to **`5.41 m`** (`rsq_trad = 0.685`) and
      unseen `2024+` RMSE to **`3.43 m`** with `0.0%` false `>15 m`
      trees in the 2020 Cameron Peak severe burn scar.

For a deeper attribution of every single-iteration leap,
covariate-family importance heatmaps across all 12 models, engine
stacking lift, and reverted ablations, see **[What Drove Accuracy
Gains](../accuracy-drivers/)**.
