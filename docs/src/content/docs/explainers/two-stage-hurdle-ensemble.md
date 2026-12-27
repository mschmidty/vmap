---
title: Two-Stage Hurdle & Compositional Basal Area Architecture
description: How vmap combines Stage 1 species presence, hurdle Total BA & Height, Stage 2 compositional BA shares ("Total Pie x Percentage Slice"), native GBDT NA routing, and decoupled Stage 3 meta-stacking.
sidebar:
  order: 1
---

Mapping tree species and stand structure across the Western United States has three ecological and statistical realities that break simple single-stage models:

1. **Mixed stands are the rule, not the exception:** Engelmann spruce co-occurs with subalpine fir, ponderosa pine mixes with Douglas-fir, aspen mixes with conifers, and pinyon mixes with juniper. Single-label forest-type classification collapses these communities into one winning label and loses secondary species.
2. **Severe zero-inflation and right-skew in basal area and height:** Across any Western ecoregion, 40–95% of plots have `0 m²/ha` for a given species (or `0 m` tree height on rangelands), while forested stands span a wide right-skewed range (`0.2` to `60+ m²/ha`).
3. **Public FIA coordinate fuzzing + multi-visit exact plots:** Public FIA plots carry ~0.5–1.0 mi coordinate jitter, while exact-coordinate NEON plots are often remeasured 4× at the same physical `plot_id`—requiring stand-scale covariates for basal area and repeat-visit weight normalization so repeated visits do not overpower spatially distributed plots.

## 1. Stage 1: Species Group Presence ($\hat{p}_g$)

For each active tree species group $g$ (10 refined alliances in the Southern Rockies, defined in `config/tree_species_groups.yml`), `fit_tree_hurdle_group()` predicts $\hat{p}_g(x) = P(\text{group } g \text{ present} \mid x)$ on **shared `plot_id`-grouped 50 km spatial block CV folds**:

- **Data sources:** Combines **public-land FIA** (`OWNGRPCD` 10/20/30, including FIA `SEEDLING` regeneration), **exact-coordinate BLM AIM** (TerrADat, LMF, Riparian), and **NEON** (`exact_weight = 2.0`).
- **Avoiding AIM vs. FIA cross-protocol bias (`aim_treed_nonhit_as_na: true`):** On BLM AIM line-point intercept (LPI) plots, a species hit is coded `1`, a treeless plot (`cover_tree_pct == 0`) is coded `0` for all tree groups, and a non-hit on a *treed* AIM plot is coded `NA` so sparse overstory trees missed by LPI pins are not injected as false absences.
- **Native GBDT `NA` routing & stratified `plot_id` early stopping (Step 3):** `lightgbm` and `xgboost` receive un-imputed predictor matrices (`fast_bake_recipe(..., impute = FALSE)`) so missing GEDI footprints, spring snow masks, and cloud gaps route natively down learned tree branches (median imputation is kept only for `ranger`). Base learners use `y`-stratified `plot_id`-grouped 15% early stopping (`es_rounds = 40`, `best_it * 1.15`, `lambda_l2 = 3.0`, `feature_fraction = 0.6`), preventing both remeasurement leakage and single-spatial-fold prevalence-shift underfitting.
- **Nested OOF convex stacking:** For each held-out spatial fold $f$, simplex weights $w_m^{(-f)} \ge 0,\ \sum_m w_m^{(-f)} = 1$ are optimized strictly on the other $V - 1$ folds to minimize binary log-loss across `ranger`, `lightgbm`, and `xgboost`.

## 2. Two-Stage Hurdle Total BA & Canopy Height (Step 2)

Single-stage regression on zero-inflated targets drags forested predictions downward and adds positive bias floors onto treeless rangelands. Both `tree_total_ba_model` (`fit_total_tree_ba()`) and `model_canopy_height` (`fit_structural_ensemble(..., hurdle = TRUE)`) use explicit two-stage hurdles:

$$\widehat{Y}(x) = \underbrace{\hat{P}(Y > 0 \mid x)}_{\text{Stage 1 binary}} \times \underbrace{\widehat{E}[Y \mid Y > 0, x]}_{\text{Stage 2 positive-only}}$$

- **Second-order bias correction strictly in Stage 2 (Total BA):** Modeling $\sqrt{\text{BA}_{\text{total}}}$ on positive stands (`BA > 0`) and applying $\widehat{\text{BA}}_{\text{total} \mid >0}(x) = \max(\hat{z}(x), 0)^2 + \hat{\sigma}^2_{\text{OOF}}$ *before* multiplying by $\hat{P}(\text{BA} > 0 \mid x)$ slashed strict-SR Total BA bias by **87%** (`-2.58 -> -0.34 m²/ha`) and lifted traditional $R^2$ by **`+11.1 pp`** (`0.297 -> 0.408`).
- **Decoupling `1%–9%` sparse woodlands from the `≥ 10%` categorical forest mask:** The `≥ 10%` `model_forest_mask` is reserved strictly for categorical `dominant_group_id = 0` (`non_forest`). Continuous Total BA, species BA, canopy cover, and canopy height are gated *only* by the physical spectral water/barren gate (`ls_ndvi < 0.14 | MNDWI > 0.05`) and their own $P(Y > 0)$ hurdles—preserving continuous nonzero structure across sparse juniper/oak woodlands and subalpine treeline (`14,826` pixels on Niwot Ridge).
- **Repeat-visit weight normalization (Step 4):** `compute_plot_visit_weights()` divides each observation's weight by the count of visits sharing its `plot_id` (`w = 1 / n_visits` with `exact_weight = 1.0`), ensuring a 4-visit NEON tower plot has the same total weight as a single-visit FIA plot—which improved **both** FIA and NEON Total BA and set a new unseen `2024+` height record (`3.51 m` RMSE, `rsq_trad = 0.777`).

## 3. Stage 2 Compositional BA Shares ("Total Pie × Percentage Slice", Step 4)

Training 10 independent conditional basal area regressors $\widehat{\text{BA}}_{g \mid >0}$ on small, fuzzed FIA subsets suffered from high variance (`mean cond_ba_rsq_trad = 0.038`) and required post-hoc rescaling to match Total BA. In **Step 4**, `fit_compositional_ba_shares()` (`R/model_ba_shares.R`) replaces independent Stage 2 models with a coherent **Pie × Slice** decomposition:

1. **Conditional BA share target:** On positive $\text{BA}_g > 0$ rows, train a 3-engine (`ranger` + `lightgbm` + `xgboost`) regression ensemble for the bounded stand share:
   $$s_g = \frac{\text{BA}_g}{\text{BA}_{\text{total}}} \in [0, 1]$$
   conditioned on **strictly out-of-fold community/structure context** (`oof_total_ba`, `oof_total_ba_cond`, `oof_cover_tree`, `oof_canopy_height`, all 10 `oof_prob_<g>`, relative probabilities `oof_prob_rel_<g>`) plus **top-45 fold-screened stand-scale predictors** (250 m/500 m focal windows, GEDI 500 m, PRISM, topography, SoilGrids, MTBS, 10-yr trajectory—excluding noisy 30 m raw spectral pixels on fuzzed FIA).
2. **Sparse-group fallback:** Groups with fewer than `min_pos_ba = 25` positive BA plots (e.g., `cottonwood_riparian`, `N = 10` BA plots) use a visit-weighted empirical mean share instead of overfitting trees.
3. **Exact cross-group normalization:** Combine Stage 1 presence and predicted shares via
   $$u_g(x) = \hat{p}_g(x) \cdot \hat{s}_g(x), \qquad \tilde{s}_g(x) = \frac{u_g(x)}{\sum_k u_k(x)}$$
   and allocate the hurdle Total BA pie identically across active groups:
   $$\widehat{\text{BA}}_g^{\text{expected}}(x) = \widehat{\text{BA}}_{\text{total}}^{\text{hurdle}}(x) \cdot \tilde{s}_g(x), \qquad \widehat{\text{BA}}_g^{\text{cond}}(x) = \widehat{\text{BA}}_{\text{total}}^{\text{cond}}(x) \cdot \hat{s}_g(x)$$
4. **Impact:** More than **doubled** mean conditional BA traditional $R^2$ (`0.038 -> 0.088`; `spruce_fir = 0.311`, `pinyon_juniper = 0.283`, `aspen = 0.215`, `ponderosa = 0.110`), held 90% prediction interval coverage at `88.5%–91.0%` across all 10 groups, and guaranteed **exact pixel additivity** $\sum_g \widehat{\text{BA}}_g^{\text{expected}} \equiv \widehat{\text{BA}}_{\text{total}}^{\text{hurdle}}$ (`max error = 3.9e-6` on Niwot Ridge).

## 4. Decoupled Stage 3 Community Meta-Classifier (Step 3)

Dominant tree community mapping decouples two distinct questions:

1. **Forest vs. non-forest (`≥ 10%` tree canopy cover):** Owned by `model_forest_mask` (exact-only 30 m classifier at Bayes threshold `0.50`) + the sharp physical water/barren gate.
2. **Within-forest dominant species (`10` tree alliances):** Owned by `fit_community_meta_classifier()`, a leak-free 3-engine (`ranger` + `lightgbm` + `xgboost`) multiclass stack trained strictly on forested OOF predictions ($\hat{p}_g$, $\widehat{\text{BA}}_g^{\text{expected}}$, total BA, cover, height) plus **19 biophysical/hydro/red-edge anchors** (`elev_m`, `elev_lat_adj_m`, `climate_aridity`, `ls_tc_wet`, `prism_ppt`, `prism_tmean`, `hli`, `mtbs_years_since_fire`, `prism800_cwd`, `prism800_ppt_winter`, `prism800_tmean_summer`, `topo_twi`, `topo_hand`, `topo_valley_bottom`, `naip_crown_contrast`, `naip_texture_sd`, `s2_ndre1`, `s2_d_ndre1_sum_fall`, `s1_vh_db`).
   - Engine weights are optimized via **nested-OOF convex multiclass simplex stacking** (`fit_convex_multiclass_weights()`) directly minimizing multiclass log-loss.
   - Final class assignment uses **strict-SR (`in_pilot_aoi == TRUE`) class priors** with prior-exponent adjustment ($\arg\max_c \hat{P}(Y=c \mid x) / \pi_c^{0.30}$) so `+50 km` buffer rangelands never distort Southern Rockies species priors.
   - On 30 m tiles, `3×3` Gaussian probability smoothing runs strictly inside the sharp 30 m forest mask to suppress pixel speckle while keeping forest edges razor-sharp.

## 5. Why `2000–2009` Historical LFRDB Plots Were Reverted

An Iteration 20 ablation tested ingesting `1,386` historical (`2000–2009`) NPS/USFS LFRDB plots, which degraded untouched `2024+` temporal holdout accuracy (`78.4% -> 77.7%`; within-forest `66.9% -> 65.3%`) because `79%` clustered in two National Parks (`RMNP` + `Curecanti`) surveyed before Colorado's `2005–2011` mountain pine beetle epidemic. `include_lfrdb: false` keeps historical pre-disturbance plots disabled.
