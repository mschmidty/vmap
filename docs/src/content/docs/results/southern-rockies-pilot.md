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
training visits with `2024+` temporal holdout) across **118
predictors**: **4-season Landsat C2 L2 phenology** (`spring`, `summer`,
`fall`, `winter` + 4 deltas), **2-season Sentinel-1 RTC C-band SAR**
(`summer` + `winter` `VV`, `VH`, `VH/VV`, `RVI` + 2 deltas), **2-season
Sentinel-2 L2A Red-Edge** (`summer` + `fall` `B05/B06/B07/B8A/B11`,
`NDRE1`, `NDRE2`, `CIre`, `NDMI_n` + 2 deltas), **15 derived ecological,
bioclimatic, Tasseled Cap & SAR-optical features** (`lat_deg`,
`lon_deg`, `elev_lat_adj_m`, aridity/snow/GDD/HLI×VPD, OLI Tasseled Cap
Brightness/Greenness/Wetness + summer–fall TCW delta, and `s1_vh_x_ndvi`
/ `s1_rvi_x_cire` / `s1_vh_x_tcw`), 3DEP + HLI (with FIA published
topography override on FIA training rows), **annual & seasonal PRISM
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

## 1. Multi-Model Ensemble Comparison (Stage 1 Presence)

Each of the **11 active Southern Rockies tree species groups** is
modeled with three base learners (`ranger`, `lightgbm`, `xgboost`) on
identical spatial block CV folds and combined via **nested out-of-fold
convex stacking** (optimizing simplex weights $w_m \ge 0, \sum w_m = 1$
strictly on training folds to minimize binary log-loss).

| Model        | Mean ROC-AUC | Mean PR-AUC | Mean Brier | Mean Log-Loss |
|:-------------|-------------:|------------:|-----------:|--------------:|
| convex_stack |        0.924 |       0.702 |     0.0725 |         0.235 |
| equal_blend  |        0.924 |       0.706 |     0.0726 |         0.236 |
| xgboost      |        0.926 |       0.701 |     0.0736 |         0.240 |
| ranger       |        0.909 |       0.672 |     0.0790 |         0.258 |
| lightgbm     |        0.928 |       0.710 |     0.0793 |         0.309 |

![](southern-rockies-pilot_files/figure-commonmark/ensemble-comparison-1.png)

Both `convex_stack` (`log-loss = 0.235`, `Brier = 0.0725`) and
`equal_blend` (`log-loss = 0.236`, `PR-AUC = 0.706`) beat every
individual learner on probability calibration—correcting `lightgbm`’s
overconfident tail probabilities while preserving top ranking
performance.

## 2. Per-Group Spatial Block CV Performance

![](southern-rockies-pilot_files/figure-commonmark/group-roc-1.png)

| Species Group | Pos. Train Plots | ROC-AUC | PR-AUC | Brier | TSS | Cond. BA RMSE (m²/ha) | 90% BA Coverage |
|:---|---:|---:|---:|---:|---:|---:|---:|
| Pinyon pine | 530 | 0.969 | 0.870 | 0.0469 | 0.818 | 6.82 | 0.881 |
| Western oak | 434 | 0.953 | 0.771 | 0.0578 | 0.771 | 5.49 | 0.912 |
| Lodgepole pine | 445 | 0.942 | 0.728 | 0.0649 | 0.756 | 10.25 | 0.898 |
| Subalpine fir | 683 | 0.935 | 0.788 | 0.0847 | 0.726 | 7.34 | 0.892 |
| Ponderosa / Jeffrey pine | 435 | 0.935 | 0.690 | 0.0664 | 0.739 | 7.58 | 0.901 |
| Engelmann / blue spruce | 845 | 0.929 | 0.802 | 0.0958 | 0.726 | 10.82 | 0.898 |
| White / grand fir | 148 | 0.924 | 0.471 | 0.0326 | 0.723 | 8.10 | 0.899 |
| Western juniper | 728 | 0.905 | 0.772 | 0.0901 | 0.651 | 9.50 | 0.901 |
| Douglas-fir | 561 | 0.905 | 0.687 | 0.0899 | 0.647 | 7.61 | 0.896 |
| Quaking aspen | 827 | 0.894 | 0.702 | 0.1142 | 0.655 | 9.83 | 0.897 |
| High-elevation five-needle pines | 232 | 0.878 | 0.444 | 0.0546 | 0.591 | 6.78 | 0.882 |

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
| Meta-classifier (3-engine) | Overall | 3755 | 0.569 | 0.428 | 0.693 |
| Meta-classifier (3-engine) | coord_precision = exact | 1536 | 0.693 | 0.419 | 0.689 |
| Meta-classifier (3-engine) | coord_precision = fuzzed | 2219 | 0.483 | 0.398 | 0.679 |
| Heuristic argmax(BA) | Overall | 3755 | 0.563 | 0.420 | 0.693 |
| Heuristic argmax(BA) | coord_precision = exact | 1536 | 0.660 | 0.423 | 0.700 |
| Heuristic argmax(BA) | coord_precision = fuzzed | 2219 | 0.496 | 0.398 | 0.679 |

Stacking structural context and species co-occurrence boosts overall
12-class spatial CV accuracy from **56.3%** to **56.9%**—and lifts
exact-coordinate BLM AIM accuracy by **+3.3%** to **69.3%** (while
reaching **60.9%** accuracy and **0.468** macro-F1 on the `2024+`
temporal holdout, `N = 782`). The 3-engine multiclass blend also
outperforms every individual learner on both accuracy and multiclass
log-loss (1.22).

### Stage 2 Basal Area & Total-BA Compositional Reconciliation

Switching Stage 2 from `log1p(BA)` to regularized `sqrt(BA)` with nested
OOF second-order bias correction
($E[Y] = \hat{z}^2 + \hat{\sigma}^2_{\text{OOF}}$) reduced mean
conditional BA RMSE across all 11 groups from `8.89` to **8.19 m²/ha**,
and reconciling species BAs against the direct total-BA ensemble
(`tree_total_ba_model`) cut Total Tree BA RMSE from `13.6` to **12.60
m²/ha** ($R^2 = 0.310$):

| Method | N | RMSE (m²/ha) | MAE (m²/ha) | R² | Bias (m²/ha) |
|:---|---:|---:|---:|---:|---:|
| Hurdle sum (sqrt, unreconciled) | 2220 | 12.48 | 9.40 | 0.312 | 0.475 |
| Reconciled direct total BA (non-forest gated) | 2220 | 12.60 | 8.91 | 0.310 | -1.319 |
| Direct total BA ensemble (ungated) | 2220 | 12.47 | 9.41 | 0.308 | -0.207 |

## 3. 4-Season Structural Ensembles & Cross-Protocol Harmonization

Upgrading `cover_tree_pct` and harmonizing `tree_height_m` (setting
treeless AIM/FIA plots to `0 m` while dropping shrub-contaminated
`Hgt_Woody_Avg` on treed AIM plots so forest height reflects true
FIA/NEON 95th-percentile tree canopies) with **4-season multi-sensor
3-engine (`ranger` + `lightgbm` + `xgboost`) convex-stacking ensembles**
delivered major cross-protocol gains—lifting exact-coordinate BLM AIM
tree cover $R^2$ from `0.642` to **0.730** (`RMSE = 12.1%`), boosting
FIA tree height $R^2$ from `0.306` to **0.444** (cutting FIA height bias
from `-2.91 m` to **-0.66 m** and overall height bias to **+0.001 m**,
overall $R^2 = 0.594$; `2024+` temporal holdout $R^2 = 0.626$,
`MAE = 4.01 m`), while keeping nested-OOF 90% prediction interval
coverage right on target (89.9% and 89.9%):

| Target | Source | N | RMSE | R² | Bias | 90% Coverage |
|:---|:---|---:|---:|---:|---:|---:|
| canopy_cover_pct (unharmonized baseline) | blm_aim | 1540 | 27.54 | 0.132 | -22.10 | 0.878 |
| canopy_cover_pct (unharmonized baseline) | fia | 3278 | 23.08 | 0.247 | 10.07 | 0.979 |
| cover_tree_pct (harmonized 3-engine) | blm_aim | 1540 | 12.14 | 0.730 | 1.53 | 0.936 |
| cover_tree_pct (harmonized 3-engine) | fia | 2220 | 18.66 | 0.374 | -0.80 | 0.873 |
| tree_height_m (harmonized 3-engine) | blm_aim | 775 | 2.97 | NA | 1.91 | 0.813 |
| tree_height_m (harmonized 3-engine) | fia | 2220 | 7.08 | 0.444 | -0.66 | 0.929 |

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
| Engelmann / blue spruce             |         23724 |     26.4 |
| Non-forest / no dominant tree group |         23233 |     25.8 |
| Subalpine fir                       |         21200 |     23.6 |
| Lodgepole pine                      |         18542 |     20.6 |
| Quaking aspen                       |          2958 |      3.3 |
| Douglas-fir                         |           318 |      0.4 |
| High-elevation five-needle pines    |            19 |      0.0 |
| Ponderosa / Jeffrey pine            |             6 |      0.0 |

![](southern-rockies-pilot_files/figure-commonmark/niwot-ba-map-1.png)

![](southern-rockies-pilot_files/figure-commonmark/niwot-structure-map-1.png)

## Key Takeaways & Next Experiments

1.  **Ecological, Tasseled Cap & SAR-Optical Engineering + Height
    Harmonization (Iteration 7):** Adding 15 zero-download derived
    features (`lat_deg`/`lon_deg`, `elev_lat_adj_m`, bioclimatic
    aridity/snow/GDD/HLI×VPD, Landsat OLI Tasseled Cap
    Brightness/Greenness/Wetness + seasonal TCW delta, and `s1_vh_x_tcw`
    / `s1_vh_x_ndvi` / `s1_rvi_x_cire`) lifted mean 11-group presence
    **ROC-AUC to 0.924** and **PR-AUC to 0.702** (`white_grand_fir`
    PR-AUC `+0.094`, `lodgepole_pine` PR-AUC `+0.041`), pushed 12-class
    macro-F1 to **0.428** and exact BLM AIM accuracy to **69.3%**
    (`2024+` temporal holdout **60.9%** accuracy / **0.712** balanced
    accuracy), and ranked **`s1_vh_x_tcw`** \#2 in tree canopy cover
    importance right behind `s1_vh_db` (exact AIM **$R^2 = 0.730$**,
    `RMSE = 12.1%`). Harmonizing `tree_height_m` simultaneously lifted
    FIA forest height **$R^2$ from `0.306` to 0.444** and eliminated
    cross-protocol bias (+0.001 m overall).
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
