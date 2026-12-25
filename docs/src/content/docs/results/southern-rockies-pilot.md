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
**`2015–2025`** public-land FIA (`OWNGRPCD` 10/20/30) and
exact-coordinate BLM AIM plots (`N = 7,852` total plot visits; `5,302`
public-land training visits with `2024+` temporal holdout `N = 782`)
across **162 predictors** (with `cover_tree_pct` trained on the `118`
sharp 30 m predictors): **4-season Landsat C2 L2 phenology** (`spring`,
`summer`, `fall`, `winter` + 4 deltas), **10-year causal Landsat
disturbance & recovery trajectories** (`[obs_year - 9, obs_year]`
NBR/NDVI/NDMI troughs, pre-trough disturbance drops, post-trough
recovery, years since trough, and 5-yr / 10-yr OLS slopes across
`2006–2025`), **2-season Sentinel-1 RTC C-band SAR** (`summer` +
`winter` `VV`, `VH`, `VH/VV`, `RVI` + 2 deltas), **2-season Sentinel-2
L2A Red-Edge** (`summer` + `fall` `B05/B06/B07/B8A/B11`, `NDRE1`,
`NDRE2`, `CIre`, `NDMI_n` + 2 deltas), **15 derived ecological,
bioclimatic, Tasseled Cap & SAR-optical features**, **33 multi-scale 250
m / 500 m focal stand-context features** (circular neighborhood means &
500 m spatial SDs across summer & fall Landsat, summer Sentinel-1 SAR,
and 3DEP topography + macro `tpi_500m` and 3 focal interactions), 3DEP +
HLI (with FIA published topography override on FIA training rows),
**annual & seasonal PRISM bioclimatics**, SoilGrids, and MTBS fire
history.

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
| 7 | \+ Height Harmonization & Ecological/TCW Features | 118 | 0.924 / 0.702 | 8.19 m²/ha | 12.6 m²/ha | 56.9% (69.3%) | 0.730 | `20261225T152821Z` |
| 8 | \+ Multi-Scale 250m/500m Focal Context | 151 | 0.928 / 0.724 | 8.10 m²/ha | 11.8 m²/ha | 58.0% (68.2%) | 0.683 | `20261225T164313Z` |
| 9 | \+ Sharp 30m Cover + Focal Species/BA/Height | 151 | 0.928 / 0.724 | 8.10 m²/ha | 11.8 m²/ha | 58.4% (68.5%) | 0.730 | `20261225T165420Z` |
| 10 | \+ 10yr Disturbance Trajectory & 2015-2017 Backfill | 162 | 0.931 / 0.736 | 7.92 m²/ha | 12.0 m²/ha | 58.7% (70.5%) | 0.716 | `20261225T191823Z` |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.931 |       0.735 |     0.0699 |         0.227 |
| equal_blend  |        0.931 |       0.738 |     0.0700 |         0.228 |
| xgboost      |        0.932 |       0.732 |     0.0708 |         0.231 |
| ranger       |        0.918 |       0.709 |     0.0764 |         0.251 |
| lightgbm     |        0.933 |       0.736 |     0.0753 |         0.281 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.227`, `Brier = 0.0699`) and
`equal_blend` (`log-loss = 0.228`, `PR-AUC = 0.738`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 721 | 0.973 | 0.881 | 0.0441 | 0.835 | 6.83 | 0.895 |
| Lodgepole pine | 633 | 0.955 | 0.807 | 0.0551 | 0.787 | 10.14 | 0.889 |
| White / grand fir | 244 | 0.951 | 0.652 | 0.0292 | 0.783 | 7.40 | 0.896 |
| Western oak | 603 | 0.949 | 0.735 | 0.0599 | 0.766 | 5.51 | 0.887 |
| Ponderosa / Jeffrey pine | 652 | 0.941 | 0.724 | 0.0650 | 0.745 | 7.60 | 0.892 |
| Subalpine fir | 993 | 0.941 | 0.799 | 0.0816 | 0.742 | 6.95 | 0.893 |
| Engelmann / blue spruce | 1227 | 0.932 | 0.824 | 0.0932 | 0.726 | 10.72 | 0.897 |
| Douglas-fir | 839 | 0.912 | 0.717 | 0.0873 | 0.666 | 7.28 | 0.898 |
| Quaking aspen | 1182 | 0.909 | 0.756 | 0.1054 | 0.672 | 9.37 | 0.895 |
| Western juniper | 974 | 0.897 | 0.745 | 0.0901 | 0.635 | 8.88 | 0.907 |
| High-elevation five-needle pines | 360 | 0.878 | 0.450 | 0.0578 | 0.593 | 6.41 | 0.893 |

### Community Dominant Tree Group: Meta-Classifier vs. Heuristic `argmax(BA)`

Instead of relying solely on the independent heuristic
$\arg\max_g \widehat{\text{BA}}_g$, `vmap` stacks strictly out-of-fold
predictions from all 11 hurdle models, the 4-season structural ensembles
(`cover_tree_pct`, harmonized `tree_height_m`), direct total BA, and key
environmental anchors (`elev_m`, `elev_lat_adj_m`, `climate_aridity`,
`ls_tc_wet`, `prism_ppt`, `prism_tmean`, `hli`, `mtbs_years_since_fire`)
into a **3-engine (`ranger` + `lightgbm` + `xgboost`) 12-class
multiclass meta-classifier** with nested-OOF prior-exponent adjustment
($\alpha = 0.30$):

| Method | Stratum | N | Accuracy | Macro-F1 | Balanced Accuracy |
|:---|:---|---:|---:|---:|---:|
| Meta-classifier (3-engine) | Overall | 5302 | 0.587 | 0.450 | 0.707 |
| Meta-classifier (3-engine) | coord_precision = exact | 1953 | 0.705 | 0.413 | 0.684 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 3349 | 0.518 | 0.429 | 0.698 |
| Heuristic argmax(BA) | Overall | 5302 | 0.578 | 0.443 | 0.704 |
| Heuristic argmax(BA) | coord_precision = exact | 1953 | 0.669 | 0.416 | 0.694 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 3349 | 0.526 | 0.427 | 0.694 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **57.8%** to **58.7%**—and lifts
exact-coordinate BLM AIM accuracy by **+3.6%** to **70.5%** (while
reaching **63.9%** accuracy and **0.508** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.16).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **7.92 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **11.95
m²/ha** ($R^2 = 0.371$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 3350 | 12.02 | 8.89 | 0.355 | 0.149 |
| Reconciled direct total BA (non-forest gated) | 3350 | 11.95 | 8.35 | 0.371 | -1.205 |
| Direct total BA ensemble (ungated) | 3350 | 11.87 | 8.82 | 0.370 | -0.343 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and harmonizing `tree_height_m` (setting
treeless AIM/FIA plots to `0 m` while dropping shrub-contaminated
`Hgt_Woody_Avg` on treed AIM plots so forest height reflects true
FIA/NEON 95th-percentile tree canopies) with **4-season multi-sensor
3-engine (`ranger` + `lightgbm` + `xgboost`) convex-stacking ensembles**
delivered major cross-protocol gains—lifting exact-coordinate BLM AIM
tree cover $R^2$ from `0.642` to **0.715** (`RMSE = 12.2%`), boosting
FIA tree height $R^2$ from `0.306` to **0.507** (cutting FIA height bias
from `-2.91 m` to **-0.51 m** and overall height bias to **+0.038 m**,
overall $R^2 = 0.629$; `2024+` temporal holdout $R^2 = 0.655$,
`MAE = 3.87 m`), while keeping nested-OOF 90% prediction interval
coverage right on target (90.1% and 89.7%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1958 | 28.64 | 0.097 | -23.01 | 0.866 |
| canopy_cover_pct (unharmonized baseline) | fia | 4994 | 22.28 | 0.263 | 8.71 | 0.978 |
| cover_tree_pct (harmonized 3-engine) | blm_aim | 1958 | 12.22 | 0.715 | 1.88 | 0.944 |
| cover_tree_pct (harmonized 3-engine) | fia | 3350 | 18.42 | 0.379 | -0.75 | 0.875 |
| tree_height_m (harmonized 3-engine) | blm_aim | 1005 | 3.11 | NA | 1.85 | 0.807 |
| tree_height_m (harmonized 3-engine) | fia | 3350 | 6.62 | 0.507 | -0.51 | 0.924 |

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
| Engelmann / blue spruce             |         26617 |     29.6 |
| Lodgepole pine                      |         22814 |     25.3 |
| Non-forest / no dominant tree group |         21025 |     23.4 |
| Subalpine fir                       |         17566 |     19.5 |
| Quaking aspen                       |          1601 |      1.8 |
| Douglas-fir                         |           341 |      0.4 |
| Ponderosa / Jeffrey pine            |            36 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **10-Year Landsat Disturbance Trajectory + `2015–2017` Backfill
    (Iteration 10):** Adding 11 causal 10-year (`[t - 9, t]`) Landsat
    NBR/NDVI/NDMI disturbance & recovery trajectory metrics (`162`
    predictors total) and backfilling `1,548` brand-new `2015–2017`
    public-land `plot_id`s (`5,302` training plots) pushed species
    modeling and `2024+` temporal generalization to new all-time highs:
    - **Species Presence (11 groups):** Mean **ROC-AUC crossed `0.93`**
      to **0.931** and **PR-AUC climbed to 0.735**, led by
      **`white_grand_fir` (`PR-AUC 0.526 → 0.652`, ROC `0.951`)**,
      **`lodgepole_pine` (`PR-AUC 0.776 → 0.807`, ROC `0.955`)**, and
      **`pinyon_pine` (`ROC 0.973`, `PR-AUC 0.881`)**.
    - **Conditional Basal Area:** Mean positive-plot RMSE dropped below
      `8.0` for the first time to **7.92 m²/ha** (mean $R^2 = 0.106$),
      with `aspen` conditional BA $R^2$ jumping from `0.125 → 0.213`
      (`+70%`) and `subalpine_fir` jumping from `0.081 → 0.136`
      (`+68%`).
    - **12-Class Dominant Community Meta-Classifier:** Exact-coordinate
      BLM AIM accuracy crossed `70%` to **70.5%** (overall **58.7%**,
      fuzzed FIA **51.8%**), while apples-to-apples **`2024+` temporal
      holdout** (`N = 782`) jumped `+2.1%` to **63.9% accuracy**,
      **0.508 macro-F1** (crossing `0.50`), and **0.734 balanced
      accuracy**!
    - **Structural Ensembles & `2015–2016` Sentinel Availability Note:**
      `ls_traj_ndvi_min10` jumped into the Top 7 canopy height
      predictors, holding `2024+` modern-era canopy height rock-solid at
      **R² = 0.655 (`MAE = 3.87 m`)** with tighter 90% PI width
      (`16.9 m`), while `2024+` tree canopy cover reached **R² = 0.606
      (`14.8%` RMSE, `89.9%` PI coverage)**. On pooled `2015–2023` CV,
      `2015–2016` plots lack Sentinel-2 L2A (and predate Sentinel-1B),
      explaining the minor pooled CV dip on Total BA (`0.394 → 0.371`)
      and height (`0.642 → 0.629`) even as `2024+` modern-era accuracy
      climbed sharply.
2.  **Public LANDFIRE Reference Database (LFRDB) Audit:** Inspecting
    `SW_Public_LFRDB_LF2025.accdb` across the Southern Rockies showed
    that `97%` of `2018+` plots (`3,515 / 3,610`) are already BLM AIM
    plots ingested live in `vmap`. An additional `10,619` non-AIM treed
    plots exist in `2000–2017` (mostly `2000–2006` NPS/USFS surveys),
    which predate the 2008–2015 mountain pine beetle outbreaks and
    recent megafires and would require historical Landsat 5/7 matching
    before inclusion.
3.  **Next high-leverage steps:**
    - **Phase 2 Regional Mapping:** Launch resumable 30 m tiled
      prediction across the full Southern Rockies ecoregion (`129` 45×45
      km tiles, `145,702 km²`) using the Iteration 10 `vmap_trees_sr`
      bundle (`20261225T191823Z-6ae9c`).
    - **Shrub & Functional Group Expansion:** Replicate the same
      `config/*_species_groups.yml` + hurdle + meta-stack pipeline for
      **Western US shrub species groups** and overlapping functional
      group cover (`cover_shrub_pct`, `cover_peren_grass_pct`,
      `cover_ann_grass_pct`, `cover_bare_soil_pct`).
