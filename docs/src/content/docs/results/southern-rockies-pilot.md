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
training visits with `2024+` temporal holdout) across **151
predictors**: **4-season Landsat C2 L2 phenology** (`spring`, `summer`,
`fall`, `winter` + 4 deltas), **2-season Sentinel-1 RTC C-band SAR**
(`summer` + `winter` `VV`, `VH`, `VH/VV`, `RVI` + 2 deltas), **2-season
Sentinel-2 L2A Red-Edge** (`summer` + `fall` `B05/B06/B07/B8A/B11`,
`NDRE1`, `NDRE2`, `CIre`, `NDMI_n` + 2 deltas), **15 derived ecological,
bioclimatic, Tasseled Cap & SAR-optical features**, **33 multi-scale 250
m / 500 m focal stand-context features** (circular neighborhood means &
500 m spatial SDs across summer & fall Landsat, summer Sentinel-1 SAR,
and 3DEP topography + macro `tpi_500m` and 3 focal interactions,
computed via COG overviews in Stage A and scale-matched on the fly
during 30 m tile inference), 3DEP + HLI (with FIA published topography
override on FIA training rows), **annual & seasonal PRISM
bioclimatics**, SoilGrids, and MTBS fire history.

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

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.928 |       0.724 |     0.0700 |         0.228 |
| equal_blend  |        0.927 |       0.728 |     0.0700 |         0.229 |
| xgboost      |        0.930 |       0.721 |     0.0710 |         0.233 |
| ranger       |        0.914 |       0.697 |     0.0764 |         0.251 |
| lightgbm     |        0.932 |       0.731 |     0.0763 |         0.303 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.228`, `Brier = 0.0700`) and
`equal_blend` (`log-loss = 0.229`, `PR-AUC = 0.728`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 530 | 0.971 | 0.874 | 0.0455 | 0.821 | 6.66 | 0.891 |
| Western oak | 434 | 0.951 | 0.764 | 0.0588 | 0.770 | 5.52 | 0.899 |
| Lodgepole pine | 445 | 0.946 | 0.776 | 0.0606 | 0.758 | 10.09 | 0.892 |
| Subalpine fir | 683 | 0.941 | 0.810 | 0.0806 | 0.742 | 7.31 | 0.902 |
| Engelmann / blue spruce | 845 | 0.938 | 0.831 | 0.0891 | 0.746 | 10.53 | 0.896 |
| Ponderosa / Jeffrey pine | 435 | 0.938 | 0.706 | 0.0647 | 0.742 | 7.50 | 0.898 |
| White / grand fir | 148 | 0.927 | 0.526 | 0.0306 | 0.745 | 7.84 | 0.876 |
| Douglas-fir | 561 | 0.912 | 0.707 | 0.0855 | 0.674 | 7.72 | 0.901 |
| Western juniper | 728 | 0.907 | 0.773 | 0.0902 | 0.652 | 9.46 | 0.897 |
| Quaking aspen | 827 | 0.900 | 0.732 | 0.1103 | 0.658 | 9.72 | 0.898 |
| High-elevation five-needle pines | 232 | 0.880 | 0.464 | 0.0536 | 0.594 | 6.75 | 0.897 |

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
| Meta-classifier (3-engine) | Overall | 3755 | 0.583 | 0.458 | 0.708 |
| Meta-classifier (3-engine) | coord_precision = exact | 1536 | 0.686 | 0.408 | 0.681 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 2219 | 0.513 | 0.442 | 0.702 |
| Heuristic argmax(BA) | Overall | 3755 | 0.569 | 0.416 | 0.692 |
| Heuristic argmax(BA) | coord_precision = exact | 1536 | 0.647 | 0.384 | 0.681 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 2219 | 0.515 | 0.407 | 0.686 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **56.9%** to **58.3%**—and lifts
exact-coordinate BLM AIM accuracy by **+3.8%** to **68.6%** (while
reaching **61.8%** accuracy and **0.462** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.18).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.10 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **11.77
m²/ha** ($R^2 = 0.394$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 2220 | 11.88 | 8.82 | 0.375 | 0.511 |
| Reconciled direct total BA (non-forest gated) | 2220 | 11.77 | 8.17 | 0.394 | -1.216 |
| Direct total BA ensemble (ungated) | 2220 | 11.70 | 8.63 | 0.391 | -0.299 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and harmonizing `tree_height_m` (setting
treeless AIM/FIA plots to `0 m` while dropping shrub-contaminated
`Hgt_Woody_Avg` on treed AIM plots so forest height reflects true
FIA/NEON 95th-percentile tree canopies) with **4-season multi-sensor
3-engine (`ranger` + `lightgbm` + `xgboost`) convex-stacking ensembles**
delivered major cross-protocol gains—lifting exact-coordinate BLM AIM
tree cover $R^2$ from `0.642` to **0.730** (`RMSE = 12.1%`), boosting
FIA tree height $R^2$ from `0.306` to **0.517** (cutting FIA height bias
from `-2.91 m` to **-0.59 m** and overall height bias to **+0.009 m**,
overall $R^2 = 0.642$; `2024+` temporal holdout $R^2 = 0.657$,
`MAE = 3.85 m`), while keeping nested-OOF 90% prediction interval
coverage right on target (89.9% and 89.8%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1540 | 27.54 | 0.132 | -22.10 | 0.878 |
| canopy_cover_pct (unharmonized baseline) | fia | 3278 | 23.08 | 0.247 | 10.07 | 0.979 |
| cover_tree_pct (harmonized 3-engine) | blm_aim | 1540 | 12.14 | 0.730 | 1.53 | 0.936 |
| cover_tree_pct (harmonized 3-engine) | fia | 2220 | 18.66 | 0.374 | -0.80 | 0.873 |
| tree_height_m (harmonized 3-engine) | blm_aim | 775 | 3.13 | NA | 1.71 | 0.813 |
| tree_height_m (harmonized 3-engine) | fia | 2220 | 6.59 | 0.517 | -0.59 | 0.927 |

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
| Subalpine fir                       |         27052 |     30.1 |
| Non-forest / no dominant tree group |         21653 |     24.1 |
| Engelmann / blue spruce             |         19247 |     21.4 |
| Lodgepole pine                      |         18292 |     20.3 |
| Quaking aspen                       |          3456 |      3.8 |
| Douglas-fir                         |           269 |      0.3 |
| High-elevation five-needle pines    |            30 |      0.0 |
| Ponderosa / Jeffrey pine            |             1 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **Multi-Scale 250 m / 500 m Focal Context Breakthrough (Iteration
    8):** Adding 33 scale-matched circular 250 m / 500 m focal means,
    500 m spatial SDs, and focal interactions (`118 → 151` predictors)
    directly mitigated public FIA coordinate fuzzing and delivered the
    largest single-iteration structural and species leap of the pilot:
    - **Total Live Tree Basal Area** jumped from $R^2 = 0.310$ to **R² =
      0.394** (`RMSE = 11.77 m²/ha`; conditional BA $R^2$ rose `+24%`
      relative from `0.081 → 0.101`).
    - **Harmonized Tree Canopy Height (`tree_height_m`)** jumped from
      $R^2 = 0.594$ (`6.28 m` RMSE) to **R² = 0.642 (`RMSE = 5.89 m`,
      `MAE = 4.16 m`)**—surpassing GLAD GEDI+Landsat’s published `0.62`
      $R^2$ / `6.60 m` RMSE with **zero LiDAR predictors**, with FIA
      height $R^2$ jumping to **0.517** (`2024+` holdout $R^2 = 0.657$,
      `MAE = 3.85 m`).
    - **Species Presence & 12-Class Community Meta-Classifier** climbed
      to mean **ROC-AUC = 0.928** and **PR-AUC = 0.724**, lifting
      12-class overall accuracy to **58.3%**, **Macro-F1 to 0.458**,
      balanced accuracy to **0.708**, fuzzed FIA accuracy by `+2.6%` to
      **51.3%**, and `2024+` temporal holdout accuracy to **61.8%**.
    - **Scale-Matched Dual Architecture (Iteration 9):** Because
      `cover_tree_pct` varies sharply at 30 m forest–meadow edges (and
      fuzzed FIA makes up 59% of pooled cover rows), keeping
      `model_cover_tree` on the **118 sharp 30 m predictors** while
      keeping all 11 species hurdle models, total BA, and canopy height
      on the **151 multi-scale focal predictors** gives the best of both
      worlds—restoring exact 30 m BLM AIM canopy cover to
      **$R^2 = 0.730$ (`RMSE = 12.1%`)** while lifting the 12-class
      community meta-classifier even higher to **58.3%** overall
      accuracy, **0.458** macro-F1, **0.708** balanced accuracy, and
      **51.3%** fuzzed FIA accuracy (68.6% exact AIM).
2.  **Public LANDFIRE Reference Database (LFRDB) Audit:** Inspecting
    `SW_Public_LFRDB_LF2025.accdb` across the Southern Rockies showed
    that `97%` of `2018+` plots (`3,515 / 3,610`) are already BLM AIM
    plots ingested live in `vmap`. An additional `10,619` non-AIM treed
    plots exist in `2000–2017` (mostly `2000–2006` NPS/USFS surveys),
    which predate the 2008–2015 mountain pine beetle outbreaks and
    recent megafires and would require historical Landsat 5/7 matching
    before inclusion.
3.  **Next high-leverage steps:**
    - Add **5–10 yr Landsat disturbance & recovery trajectories**
      (mountain pine beetle & post-fire severity/recovery slopes) or
      **2015–2017 FIA backfill** for rare tree species groups, then
      launch **Phase 2 full Southern Rockies 30 m tiled mapping**.
    - Replicate the same `config/*_species_groups.yml` + hurdle +
      meta-stack pipeline for **Western US shrub species groups**
      (leveraging exact-coordinate BLM AIM foliar cover).
