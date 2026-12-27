---
title: Metric Progression & Evaluation Guide
description: >-
  Visual progression of every spatial CV validation metric across all vmap pilot
  iterations, paired with plain-English explainers of what each metric measures
  and what drove each improvement.
sidebar:
  order: 3
---


Every `vmap` modeling experiment is logged automatically in
`experiments/runs.csv` using **50 km `plot_id`-grouped spatial block
cross-validation** (plus a `2024+` temporal holdout) so no remeasurement
or nearby plot ever leaks between training and validation.

This page plots how every accuracy, calibration, and uncertainty metric
evolved across **all 21 pilot iterations**, paired with a plain-English
guide to what each metric measures, how to interpret it, and which
modeling changes moved the needle most.

> **Note on Iterations 14–21 (`+50 km Buffer`, `NEON`, and
> `Milestones 1–3`):** Iterations 1–13 evaluate strictly on plots inside
> the Southern Rockies polygon (`N = 1,671` → `5,302`). Iterations 14–17
> add exact-coordinate BLM TerrADat, LMF, Riparian AIM, and NEON woody
> plots (`N = 11,044` pre-2024 train plots) and switch to a **Bayes
> `0.50` USFS `≥10%` exact-only 30 m forest mask + decoupled 11-class
> conditional species meta-classifier**. **Iteration 18 (Milestone 1)**
> aligns sparse `1–9%` AIM dominant labels to USFS `≥10%` and adds
> adaptive early-stopped `lightgbm`/`xgboost` tuning, jumping 12-class
> temporal holdout accuracy to `76.7%`. **Iteration 19 (Milestone 2)**
> adds 32 biophysical predictors (800 m PRISM CWD, 3DEP hydrologic
> TWI/HAND, and 1.2 m NAIP crown-shadow texture), driving strict
> Southern Rockies exact cover RMSE below `9%` (`8.99%`), forest mask
> ROC-AUC to `0.9807`, 12-class temporal accuracy to **`78.4%`**, and
> 11-class within-forest temporal accuracy to **`66.9%` (`0.576`
> Macro-F1)**. **Iteration 20 (Milestone 3 ablation)** tested ingesting
> `1,386` historical (`2000–2009`) NPS/USFS LFRDB plots, which degraded
> untouched `>=2024` temporal holdout accuracy (`78.4% → 77.7%`;
> forest-only `66.9% → 65.3%`) because `79%` clustered in two National
> Parks (`RMNP` + `Curecanti`) surveyed before Colorado’s `2005–2011`
> bark-beetle epidemic; **Iteration 21** cleanly disables historical
> LFRDB (`include_lfrdb: false`) to restore the Milestone 2 champion.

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

------------------------------------------------------------------------

## 1. Stage 1 Species Presence Metrics (Binary Classification)

Stage 1 predicts the probability
$\hat{p}_g(x) = P(\text{species group } g \text{ present} \mid x)$
independently for each of the 11 active tree species groups. Each point
below is the **mean across all 11 groups** from the 3-engine (`ranger` +
`lightgbm` + `xgboost`) nested out-of-fold convex stack.

![](metric-progression_files/figure-commonmark/presence-progression-1.png)

### What Each Presence Metric Measures

- **ROC-AUC (Area Under the Receiver Operating Characteristic Curve,
  `0.5` random → `1.0` perfect):** The probability that a randomly
  chosen plot *with* species $g$ receives a higher predicted probability
  than a randomly chosen plot *without* species $g$.
  - *Why be careful with ROC-AUC alone:* For a rare species present on
    only 5% of plots, getting 95% of true absences right yields a high
    ROC-AUC (`> 0.90`) even if half the positive predictions are false
    alarms.
- **PR-AUC (Precision–Recall Area Under Curve, prevalence baseline →
  `1.0` perfect):** Integrates precision (when we predict species $g$,
  how often is it really there?) against recall (of all plots containing
  species $g$, how many did we find?).
  - *Why it is our primary species-presence metric:* Because Western
    tree species are zero-inflated (often 5–25% prevalence), PR-AUC
    directly rewards sharp positive discrimination. Our largest
    strict-SR PR-AUC jumps came from **4-season phenology** (`+0.030`,
    Iter 2), **2018–2021 plot backfill** (`+0.051`, Iter 4),
    **bioclimatic/TCW features** (`+0.022`, Iter 7), **250 m/500 m focal
    context** (`+0.022`, Iter 8), and **10-yr trajectory + GEDI**
    (`+0.017`, Iters 10–11), climbing from **`0.595` → `0.741`** inside
    the Southern Rockies.
- **Brier Score ($\frac{1}{N}\sum (\hat{p}_i - y_i)^2$, `0.0`
  perfect):** Mean squared error of predicted probabilities. Measures
  **probability calibration**—whether pixels predicted at `0.70`
  actually contain the species 70% of the time, which is essential
  because Stage 1 probabilities multiply Stage 2 basal area in the
  hurdle formula.
- **Binary Log-Loss
  ($-\frac{1}{N}\sum [y_i \log \hat{p}_i + (1-y_i)\log(1-\hat{p}_i)]$,
  `0.0` perfect):** Heavily penalizes *confident wrong* predictions
  (e.g., predicting `0.99` on an absence). Nested out-of-fold convex
  stacking minimizes log-loss directly, tempering tree-boosting
  overconfidence.
- **True Skill Statistic
  ($\text{TSS} = \text{sensitivity} + \text{specificity} - 1$, `-1` →
  `+1`):** Prevalence-independent binary accuracy metric used to select
  the optimal probability cutoff for presence/absence maps and our 30 m
  forest mask (which reached **`ROC = 0.974`, `TSS = 0.835`** strictly
  on Southern Rockies exact plots in Iter 14).

------------------------------------------------------------------------

## 2. 12-Class Dominant Tree Community Metrics

These metrics evaluate the single-label dominant tree community map
(`non_forest` + 11 active species groups), comparing our predicted
winning class at each plot against field inventory dominance.

![](metric-progression_files/figure-commonmark/community-progression-1.png)

### What Each Community Metric Measures

- **Overall Accuracy:** Share of all plots where the predicted dominant
  tree group (or `non_forest`) matches the observed dominant group.
  Inside the Southern Rockies, overall accuracy climbed from **`48.6%` →
  `59.8%` (`+11.2%`)** by Iter 13.
- **Exact AIM Accuracy vs. Fuzzed FIA Accuracy:** Splitting accuracy by
  coordinate precision separates true model error from **public FIA
  coordinate fuzzing** (~0.5–1.0 mile random jitter):
  - On **exact-coordinate BLM AIM plots**, accuracy climbed from
    **`56.2%` → `70.8%`** strictly inside the Southern Rockies (`75.2%`
    with the `+50 km` buffer).
  - On **fuzzed FIA plots**, accuracy caps near **`53.4%`** because the
    true stand can sit up to a mile away across an aspect or elevation
    change—making the ~17-point gap a direct measure of FIA fuzzing
    noise rather than map error.
- **Balanced Accuracy:** Average of per-class recall and specificity
  across all 12 classes. Ensures the model cannot game overall accuracy
  by only predicting common classes (`non_forest`, spruce, aspen);
  climbed from **`64.2%` → `71.7%`** inside the Southern Rockies.
- **Macro-F1:** Unweighted mean of per-class
  $F_1 = \frac{2 \cdot \text{precision} \cdot \text{recall}}{\text{precision} + \text{recall}}$
  across all 12 classes. The toughest metric for rare species
  (`white_grand_fir`, `high_elev_five_needle_pine`,
  `pinyon_pine`)—climbing **`+0.127`** (`0.341 → 0.468` SR) thanks to
  the multiclass meta-classifier with prior-exponent adjustment
  ($\alpha = 0.30$), focal stand context, and GEDI LiDAR.
- **Temporal Holdout Accuracy (`>= 2024`):** Evaluated strictly on
  future field visits (`2024–2025`) never seen during training or
  hyperparameter selection. Staying higher than spatial block CV
  (**`65.6%`** SR / **`72.1%`** +buf) confirms the model generalizes
  forward in time without overfitting historical weather years.

------------------------------------------------------------------------

## 3. Basal Area Metrics (Conditional & Total Live Tree BA)

Basal area (`m²/ha`, live stems) is measured strictly on public FIA and
exact-coordinate NEON forest plots (`NIWO`, `RMNP`, `CPER`, `MOAB` added
in Iter 17). Adding exact-coordinate NEON plots (`R² = 0.642`,
`MAE = 8.02 m²/ha` on NEON alone) lifted overall Direct Total BA **`R²`
to `0.424`**.

![](metric-progression_files/figure-commonmark/ba-progression-1.png)

### What Each Basal Area Metric Measures

- **RMSE (Root Mean Squared Error,
  $\sqrt{\frac{1}{N}\sum(\hat{y}_i - y_i)^2}$, in `m²/ha`):** Typical
  prediction error in physical basal-area units, weighting large misses
  more heavily than small ones.
  - **Total Live Tree BA RMSE** fell from **`13.6` → `11.7 m²/ha`**
    (`-14%`), with the biggest jumps from **`sqrt` target transform +
    direct total-BA reconciliation** (Iter 3: `13.6 → 12.4`), **250
    m/500 m focal stand context** (Iter 8: `12.6 → 11.8`), and **NASA
    GEDI 500 m LiDAR** (Iter 11).
  - **Conditional BA RMSE** (evaluated strictly on plots where species
    $g$ is present, after Stage 1 presence is factored out) improved
    steadily from **`8.87` → `7.87 m²/ha`**.
- **R² (Coefficient of Determination,
  $1 - \frac{\sum(\hat{y}_i - y_i)^2}{\sum(y_i - \bar{y})^2}$):**
  Fraction of plot-to-plot variance explained compared to simply
  predicting the regional mean.
  - **Total Live Tree BA R²** nearly doubled from **`0.220` → `0.390`**
    purely from fuzzed public FIA coordinates (recall that Bell et
    al. 2015 showed 30 m plot-level BA R² is modest even with *unfuzzed*
    FIA coordinates and scales above `0.55` when aggregated to stand/hex
    scale).
  - **Why Conditional BA R² (`0.114`) is much lower than Total BA R²
    (`0.390`):** Once Stage 1 removes all `0 m²/ha` plots, predicting
    *how dense* a stand of a single species is (`8` vs. `22 m²/ha`) from
    fuzzed coordinates has much higher within-stand noise than
    distinguishing forest from non-forest. Even there, focal context +
    trajectory + GEDI lifted Conditional BA R² more than **3.5×**
    (`0.032 → 0.114`).

------------------------------------------------------------------------

## 4. 30 m Forest Structure Metrics (Tree Canopy Cover & Height)

Tree canopy cover (`cover_tree_pct`, `[0, 100]%`) and harmonized tree
height (`tree_height_m`, `m`) drive both stand structure maps and the
forest/non-forest mask.

![](metric-progression_files/figure-commonmark/structure-progression-1.png)

### What Each Forest Structure Metric Measures

- **Exact AIM Tree Canopy Cover (`R²` and `RMSE %`):** Evaluated on
  exact-coordinate BLM AIM line-point intercept plots (`0–100%` tree
  canopy cover) so 30 m edge accuracy is measured without FIA coordinate
  fuzzing.
  - **What drove the jump from `R² = 0.642` / `13.7%` RMSE →
    `R² = 0.817` / `9.42%` RMSE (strict SR):**
    1.  **4-season Landsat + Sentinel-1/2 (`Iters 5–6`):**
        `0.642 → 0.729` (winter/fall phenology + radar volume separate
        evergreen canopy from bright snow & herbaceous understory).
    2.  **Dual-scale split (`Iter 9`):** Notice the dip at `Iter 8`
        (`0.683`) when 500 m focal buffers were fed into canopy
        cover—blurring 30 m edges! Reverting cover to sharp 30 m
        predictors (`Iter 9`) immediately restored `0.730`.
    3.  **Exact-only two-stage hurdle + 10-yr trajectory (`Iter 13`):**
        Dropping fuzzed FIA plots from 30 m cover training and modeling
        `P(cover > 0) × E[cover | cover > 0]` eliminated the 12–20%
        green-meadow overprediction floor and vaulted exact AIM **`R²`
        to `0.809` (`9.61%` RMSE)**.
    4.  **Adding `5,005` `+50 km` buffer AIM plots (`Iter 14`) + `1,649`
        BLM LMF & Riparian AIM exact plots (`Iter 15`):** Pushed strict
        Southern Rockies terrestrial AIM (`blm_aim`) to **`9.36%` RMSE /
        `5.62%` MAE** (and `7.70%` RMSE across all SR + buffer exact
        plots), while adding lush wet-meadow riparian plots
        (`NDVI 0.55–0.84` with `0%` trees) to suppress wet-valley-bottom
        overprediction.
- **Canopy Height (`R²` and `RMSE m`):** Measures harmonized live tree
  canopy height (`0 m` on treeless plots; FIA/NEON 95th-percentile tree
  height on forested plots).
  - **Why `Iter 7` RMSE ticked up slightly (`5.92 → 6.28 m`) while `R²`
    rose (`0.582 → 0.594`):** In `Iter 7`, we fixed a harmonization bug
    where BLM AIM shrub heights (`0.5–1.5 m`) had been mixed into treed
    canopy height; removing shrub-biased AIM heights raised the true
    target variance slightly while making height physically accurate.
  - **Biggest height gains:** **250 m/500 m focal context** (`Iter 8`:
    `R² 0.594 → 0.642`) and **NASA GEDI L2A/L2B/L4B 500 m LiDAR**
    (`Iter 11`: `R² 0.629 → 0.657`, temporal holdout **`R² = 0.682`,
    `5.52 m` RMSE** inside SR, **`R² = 0.763`, `3.95 m` RMSE** across
    SR + buffer).
- **Additional Structural Diagnostics Tracked Per Run (not plotted
  above):**
  - **MAE (Mean Absolute Error):** Median-like average error less
    dominated by extreme stands (e.g., `5.83%` cover MAE and `4.03 m`
    height MAE strictly inside SR).
  - **Bias ($\text{mean}(\hat{y} - y)$):** Checks for systematic over-
    or under-prediction; our exact-only hurdle cover holds near-zero
    bias (`-0.25%` strictly inside SR).
  - **90% Prediction Interval Coverage & Width:** Every structural
    raster ships a calibrated 90% uncertainty band (`*_width_*`). Across
    held-out spatial blocks, ~**`89–90%`** of field plots fall inside
    our predicted 90% interval (e.g., `88.9%` coverage at `19.1%` mean
    width for exact SR tree cover).
