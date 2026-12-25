---
title: Two-Stage Hurdle Multi-Model Ensemble
description: Why vmap predicts Western US tree species groups with a two-stage presence + conditional basal area hurdle and nested out-of-fold convex stacking.
sidebar:
  order: 1
---

Mapping tree species across the Western United States has two ecological realities that break simple single-stage models:

1. **Mixed stands are the rule, not the exception:** Engelmann spruce co-occurs with subalpine fir, ponderosa pine mixes with Douglas-fir, aspen mixes with conifers, and pinyon mixes with juniper. Single-label forest-type classification collapses these communities into one winning label and loses secondary species.
2. **Severe zero-inflation and right-skew in basal area:** For any given tree species group, 75–95% of plots across a Western ecoregion have `0 m²/ha`, while positive plots span a right-skewed range from `0.2` to `60+ m²/ha`.

## The Two-Stage Hurdle Decomposition

For each active tree species group $g$ (defined in `config/tree_species_groups.yml`, with rare species rolled up into `other_western_conifer` / `other_western_hardwood`), `vmap` decomposes expected basal area into two clean models trained on **shared `plot_id`-grouped spatial block CV folds**:

$$\widehat{\text{BA}}_g(x) = \underbrace{\hat{p}_g(x)}_{\text{Stage 1: } P(Y_g > 0 \mid x)} \times \underbrace{\widehat{\text{BA}}_{g \mid >0}(x)}_{\text{Stage 2: } E[\text{BA}_g \mid Y_g > 0, x]}$$

### Stage 1: Species Group Presence ($\hat{p}_g$)

- **Data sources:** Combines **public-land FIA** (`OWNGRPCD` 10/20/30), **exact-coordinate BLM AIM**, and **NEON**, including true non-forest / zero-tree plots.
- **Avoiding AIM vs. FIA cross-protocol bias (`aim_treed_nonhit_as_na: true`):** BLM AIM uses a 50 m line-point intercept (LPI) transect, whereas FIA inventories every tree stem across four nested subplots. On AIM plots:
  - A species hit (`AH_SpeciesCover > 0`) is coded **`1`** (exact-coordinate presence).
  - A treeless rangeland plot (`cover_tree_pct == 0`) is coded **`0`** for all tree groups (exact-coordinate true absence).
  - A non-hit species on a *treed* AIM plot (`cover_tree_pct > 0`) is coded **`NA`** so sparse overstory trees missed by the LPI pin are not injected as false absences.
- **Thresholding:** Out-of-fold probabilities pick an optimal presence threshold maximizing the **True Skill Statistic** ($\text{TSS} = \text{sensitivity} + \text{specificity} - 1$).

### Stage 2: Conditional Basal Area ($\widehat{\text{BA}}_{g \mid >0}$)

- **Data sources:** Trained strictly on positive occurrences from basal-area-measured inventories (**public FIA + NEON**; BLM AIM has `NA` basal area and never enters Stage 2).
- **Transform, regularization & bias correction:** Because basal area scales with $\text{DBH}^2$, modeling on the square-root scale ($\sqrt{\text{BA}_g} \propto \text{DBH}$) stabilizes right-skew without `log1p`'s exponential blow-up on large stems. Small positive sample sizes (`50–250` plots/group) use stronger Stage 2 regularization (shallow boosted trees `max_depth = 3`, `num_leaves = 7`, L2 penalty `5.0`, and `ranger` `min.node.size = 12`). To eliminate Jensen's inequality downward bias cleanly without leakage, out-of-fold predictions apply the exact second-order correction:
  $$\widehat{\text{BA}}_{g \mid >0}(x) = \max(\hat{z}_g(x), 0)^2 + \widehat{\sigma}^2_{\text{OOF}, g}$$
  where $\widehat{\sigma}^2_{\text{OOF}, g}$ is estimated strictly on training folds. Prediction intervals (90%) are calibrated on out-of-fold spatial CV residuals by scaling `ranger`'s local quantile half-width.

## Leak-Free Multi-Model Stacking (`ranger` + `lightgbm` + `xgboost`)

Different tree learners have complementary strengths:
- **`ranger`** (random forest) gives smooth, well-calibrated probabilities and native quantile intervals, even on smaller sample sizes (~60–150 positive plots).
- **`lightgbm` & `xgboost`** (gradient boosted trees) capture sharper nonlinear environmental thresholds (elevation × aspect × climate interactions) and often achieve slightly higher ROC-AUC, though boosted probabilities can become overconfident in the tails.

To combine them **without meta-learner leakage**, `fit_tree_hurdle_group()` (`R/model_species.R`) uses **nested out-of-fold convex stacking**:

1. Every base learner is fit on the exact same spatial block CV folds (with leak-free `recipes` median imputation and zero-variance filtering fit inside each fold).
2. For each held-out spatial fold $f$, convex simplex weights $w^{(-f)}_m \ge 0,\ \sum_m w^{(-f)}_m = 1$ are optimized via BFGS strictly on the **other $V - 1$ folds' out-of-fold predictions** (minimizing binary log-loss for Stage 1 and MSE in `sqrt` space for Stage 2).
3. Restricting weights to the convex simplex guarantees valid `[0, 1]` ensemble probabilities, avoids overfitting small groups, and keeps 30 m raster block prediction fast (`p_ens = w_rf * p_rf + w_lgb * p_lgb + w_xgb * p_xgb`).

## Derived Community Products & Total-BA Reconciliation

Because every species group shares the exact same spatial CV folds (and the same 30 m pixel grid at prediction time), we derive full community outputs directly from the per-group hurdle predictions and reconcile stand stocking against a **direct total-BA ensemble** (`fit_total_tree_ba()`) trained on all BA-measured plots:

- **Direct total tree BA ($\widehat{\text{BA}}_{\text{total}}^{\text{direct}}$):** Trained across all FIA/NEON plots (including zero-BA plots) using the same regularized `sqrt` 3-engine ensemble, leveraging 4×–15× more plots than any single species group.
- **Relative BA share per group:** $s_g(x) = \widehat{\text{BA}}_g^{\text{raw}}(x) / \sum_k \widehat{\text{BA}}_k^{\text{raw}}(x)$ (sums to 1 on forested pixels; 0 on non-forest).
- **Reconciled species-group BA:** $\widehat{\text{BA}}_g^{\text{rec}}(x) = \widehat{\text{BA}}_{\text{total}}^{\text{direct}}(x) \cdot s_g(x)$ on forested pixels (`0` on non-forest), guaranteeing exact pixel-level coherence $\sum_g \widehat{\text{BA}}_g^{\text{rec}} = \widehat{\text{BA}}_{\text{total}}^{\text{direct}}$.
- **Dominant tree group (Stage 3 Community Meta-Classifier):** Rather than assigning dominance independently via heuristic $\arg\max_g \widehat{\text{BA}}_g$, `fit_community_meta_classifier()` trains a leak-free 3-engine (`ranger` + `lightgbm` + `xgboost`) multiclass ensemble on strictly out-of-fold predictions from all 11 hurdle models ($\hat{p}_g, \widehat{\text{BA}}_g$), the 4-season structural ensembles (`cover_tree_pct`, `canopy_height_m`), direct total BA, and key environmental anchors (`elev_m`, `prism_ppt`, `prism_vpdmax_summer`, `ls_ndvi`, `ls_d_ndvi_sum_fall`). Because class frequencies are imbalanced (`non_forest` is ~30× more common than rare conifers), final class assignment applies nested-OOF prior-exponent adjustment ($\arg\max_c \hat{P}(Y=c \mid x) / \pi_c^{\alpha}$, $\alpha = 0.30$) while preserving calibrated posterior class probabilities (`dominant_group_prob`).
- **Uncertainty:** Per-pixel calibrated posterior confidence (`dominant_group_prob`), mean 90% BA interval width (`ba_uncertainty_width_m2_ha`), and calibrated 90% interval widths for 4-season tree cover and canopy height (`forest_structure_<year>.tif`).

## Why `2000–2006` LFRDB Plots Were Deferred

We audited the public **LANDFIRE Reference Database** (`SW_Public_LFRDB_LF2025.accdb`) as a potential source of additional exact-coordinate forest plots in the Southern Rockies:
- In **`2018–2025`**, `97%` of public LFRDB plots (`3,515 / 3,610`) are **BLM AIM** plots already ingested live in `vmap`, with only `95` non-AIM plots (`NEON`, lacking tree height).
- In **`2000–2017`**, `10,619` non-AIM treed plots exist (NPS Rocky Mountain NP, USFS SW Region, state surveys), overwhelmingly concentrated in **`2000–2006`**—predating the 2008–2015 mountain pine beetle outbreaks and major recent wildfires. Mixing them cleanly requires historical Landsat 5/7 extraction rather than matching against 2018+ imagery, so they are deferred for a dedicated historical multi-sensor phase.
