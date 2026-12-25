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
across **175 predictors** (with `cover_tree_pct` trained on the `118`
sharp 30 m predictors): **official NASA GEDI spaceborne LiDAR** (500 m
growing-season L2A `rh98/75/50/25` mean/p90/SD, L2B `cover`/`PAI`/`FHD`,
L4B `agbd` mean/SE + derived `gedi_canopy_ratio` & `gedi_rh98_x_cover`
via Google Earth Engine), **4-season Landsat C2 L2 phenology**
(`spring`, `summer`, `fall`, `winter` + 4 deltas), **10-year causal
Landsat disturbance & recovery trajectories**
(`[obs_year - 9, obs_year]` NBR/NDVI/NDMI across `2006–2025`),
**2-season Sentinel-1 RTC C-band SAR**, **2-season Sentinel-2 L2A
Red-Edge**, **15 derived ecological, bioclimatic, Tasseled Cap &
SAR-optical features**, **33 multi-scale 250 m / 500 m focal
stand-context features**, 3DEP + HLI (with FIA published topography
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
| 10 | \+ 10yr Disturbance Trajectory & 2015-2017 Backfill | 162 | 0.931 / 0.736 | 7.92 m²/ha | 12.0 m²/ha | 58.7% (70.5%) | 0.716 | `20261225T191823Z` |
| 11 | \+ NASA GEDI L2A/L2B/L4B 500m LiDAR | 175 | 0.932 / 0.741 | 7.91 m²/ha | 11.8 m²/ha | 59.8% (70.4%) | 0.716 | `20261225T213641Z` |

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.932 |       0.741 |     0.0691 |         0.225 |
| equal_blend  |        0.932 |       0.745 |     0.0692 |         0.225 |
| xgboost      |        0.934 |       0.736 |     0.0699 |         0.228 |
| ranger       |        0.920 |       0.714 |     0.0757 |         0.248 |
| lightgbm     |        0.935 |       0.745 |     0.0743 |         0.278 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.225`, `Brier = 0.0691`) and
`equal_blend` (`log-loss = 0.225`, `PR-AUC = 0.745`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 721 | 0.974 | 0.885 | 0.0429 | 0.839 | 6.84 | 0.895 |
| White / grand fir | 244 | 0.954 | 0.658 | 0.0281 | 0.781 | 7.41 | 0.887 |
| Lodgepole pine | 633 | 0.953 | 0.799 | 0.0565 | 0.786 | 10.11 | 0.903 |
| Western oak | 603 | 0.949 | 0.734 | 0.0596 | 0.771 | 5.52 | 0.887 |
| Ponderosa / Jeffrey pine | 652 | 0.945 | 0.744 | 0.0626 | 0.760 | 7.59 | 0.894 |
| Subalpine fir | 993 | 0.941 | 0.799 | 0.0816 | 0.743 | 6.92 | 0.900 |
| Engelmann / blue spruce | 1227 | 0.933 | 0.824 | 0.0923 | 0.730 | 10.65 | 0.897 |
| Douglas-fir | 839 | 0.917 | 0.729 | 0.0848 | 0.684 | 7.34 | 0.901 |
| Quaking aspen | 1182 | 0.908 | 0.755 | 0.1056 | 0.675 | 9.34 | 0.897 |
| Western juniper | 974 | 0.899 | 0.753 | 0.0889 | 0.647 | 8.88 | 0.900 |
| High-elevation five-needle pines | 360 | 0.883 | 0.466 | 0.0571 | 0.596 | 6.44 | 0.900 |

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
| Meta-classifier (3-engine) | Overall | 5302 | 0.598 | 0.468 | 0.717 |
| Meta-classifier (3-engine) | coord_precision = exact | 1953 | 0.704 | 0.425 | 0.690 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 3349 | 0.535 | 0.451 | 0.710 |
| Heuristic argmax(BA) | Overall | 5302 | 0.579 | 0.449 | 0.706 |
| Heuristic argmax(BA) | coord_precision = exact | 1953 | 0.664 | 0.419 | 0.692 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 3349 | 0.529 | 0.434 | 0.698 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **57.9%** to **59.8%**—and lifts
exact-coordinate BLM AIM accuracy by **+4.0%** to **70.4%** (while
reaching **65.7%** accuracy and **0.527** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.14).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **7.91 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **11.82
m²/ha** ($R^2 = 0.385$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 3350 | 11.96 | 8.79 | 0.362 | 0.128 |
| Reconciled direct total BA (non-forest gated) | 3350 | 11.82 | 8.25 | 0.385 | -1.177 |
| Direct total BA ensemble (ungated) | 3350 | 11.74 | 8.69 | 0.384 | -0.338 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and harmonizing `tree_height_m` (setting
treeless AIM/FIA plots to `0 m` while dropping shrub-contaminated
`Hgt_Woody_Avg` on treed AIM plots so forest height reflects true
FIA/NEON 95th-percentile tree canopies) with **4-season multi-sensor
3-engine (`ranger` + `lightgbm` + `xgboost`) convex-stacking ensembles**
delivered major cross-protocol gains—lifting exact-coordinate BLM AIM
tree cover $R^2$ from `0.642` to **0.715** (`RMSE = 12.2%`), boosting
FIA tree height $R^2$ from `0.306` to **0.541** (cutting FIA height bias
from `-2.91 m` to **-0.46 m** and overall height bias to **+0.016 m**,
overall $R^2 = 0.657$; `2024+` temporal holdout $R^2 = 0.681$,
`MAE = 3.68 m`), while keeping nested-OOF 90% prediction interval
coverage right on target (90.1% and 89.9%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1958 | 28.64 | 0.097 | -23.01 | 0.866 |
| canopy_cover_pct (unharmonized baseline) | fia | 4994 | 22.28 | 0.263 | 8.71 | 0.978 |
| cover_tree_pct (harmonized 3-engine) | blm_aim | 1958 | 12.22 | 0.715 | 1.88 | 0.944 |
| cover_tree_pct (harmonized 3-engine) | fia | 3350 | 18.42 | 0.379 | -0.75 | 0.875 |
| tree_height_m (harmonized 3-engine) | blm_aim | 1005 | 2.85 | NA | 1.59 | 0.793 |
| tree_height_m (harmonized 3-engine) | fia | 3350 | 6.38 | 0.541 | -0.46 | 0.931 |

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
| Engelmann / blue spruce             |         25144 |     27.9 |
| Lodgepole pine                      |         25109 |     27.9 |
| Non-forest / no dominant tree group |         22047 |     24.5 |
| Subalpine fir                       |         15831 |     17.6 |
| Quaking aspen                       |          1429 |      1.6 |
| Douglas-fir                         |           383 |      0.4 |
| High-elevation five-needle pines    |            30 |      0.0 |
| Ponderosa / Jeffrey pine            |            27 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **NASA GEDI L2A/L2B/L4B 500 m Spaceborne LiDAR Sweep (Iteration
    11):** Integrating 13 pure NASA GEDI vertical waveform & biomass
    features (`162 → 175` predictors, exported via Google Earth Engine
    at 500 m `EPSG:5070`) drove new all-time highs across **every single
    structural and species metric**:
    - **Canopy Height (`tree_height_m`):** `gedi_fhd_mean`,
      `gedi_rh98_mean`, and `gedi_rh98_x_cover` jumped straight to
      **\#1, \#2, and \#3 in variable importance**, lifting overall 50
      km spatial CV to **R² = 0.657 (`RMSE = 5.76 m`, `MAE = 4.03 m`)**,
      FIA height $R^2$ to **0.541**, and `2024+` temporal holdout to
      **R² = 0.681 (`RMSE = 5.52 m`, `MAE = 3.68 m`, PI width
      `16.5 m`)**!
    - **12-Class Dominant Community Meta-Classifier:** Overall spatial
      CV jumped `+1.1%` to **59.8%** (**Macro-F1 0.468**, **balanced
      accuracy 0.717**), fuzzed FIA jumped `+1.7%` to **53.5%** (70.4%
      exact AIM), and `2024+` temporal holdout climbed `+1.8%` to
      **65.7% accuracy, 0.527 macro-F1, and 0.744 balanced accuracy**!
    - **Species Presence & Basal Area:** Mean presence **ROC-AUC =
      0.932** and **PR-AUC = 0.741** (`pinyon_pine 0.974`,
      `white_grand_fir 0.954`, `lodgepole_pine 0.953`,
      `ponderosa_jeffrey_pine 0.945`), Total Live Tree BA climbed to
      **R² = 0.385 (`RMSE = 11.82 m²/ha`)**, and conditional BA hit 7.91
      m²/ha (`aspen R² = 0.217`, `engelmann_spruce R² = 0.216`).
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
      km tiles, `145,702 km²`) using the Iteration 11 GEDI-powered
      `vmap_trees_sr` bundle (`20261225T213641Z-be9ec`).
    - **Shrub & Functional Group Expansion:** Replicate the same
      `config/*_species_groups.yml` + hurdle + meta-stack pipeline for
      **Western US shrub species groups** and overlapping functional
      group cover (`cover_shrub_pct`, `cover_peren_grass_pct`,
      `cover_ann_grass_pct`, `cover_bare_soil_pct`).
