---
title: "Why 11 Tree Species Groups in the Southern Rockies?"
description: "How vmap defines 21 Western US tree species groups in YAML and automatically activates the 11 ecologically dominant groups meeting spatial CV sample-size thresholds in the Southern Rockies pilot."
sidebar:
  order: 2
---

`vmap` does **not** hardcode 11 tree species. Instead, it uses a **data-driven, West-wide taxonomy** defined in `config/tree_species_groups.yml` (**21 Western US tree groups** spanning all 11 Western CONUS states) that automatically activates only the groups with enough field observations to model and validate reliably inside the active study region.

## 1. The 21-Group West-Wide Taxonomy vs. Automatic Regional Filtering

In `build_tree_group_targets()` (`R/species_groups.R`), every configured group in `config/tree_species_groups.yml` is evaluated against two sample-size gates from `config/model.yml`:

- **`min_plots_presence: 40`** — at least 40 positive plots so 5-fold, 50 km spatial block cross-validation has enough held-out positive blocks per fold to estimate ROC-AUC, PR-AUC, and calibration reliably.
- **`min_plots_ba: 30`** — at least 30 FIA plots with live basal area (`> 0 m²/ha`) so Stage 2 conditional basal area ensembles do not overfit rare species.

When applied to the **Southern Rockies EPA Level III ecoregion (`US_L3CODE = 21`, `2015–2025`)**, the 21 Western groups split cleanly into three buckets:

### Active in the Southern Rockies (`11` groups — `>99%` of live tree BA)

| Canonical ID | Group ID | Label | Positive Plots (`2015–2025`) | Live BA Plots (FIA) | Dominant Southern Rockies Species (`USDA`) |
| :---: | :--- | :--- | :---: | :---: | :--- |
| `4` | `engelmann_spruce` | Engelmann / blue spruce | 1,391 | 1,270 | `PIEN` (1,288), `PIPU` (217) |
| `16` | `aspen` | Quaking aspen | 1,348 | 1,027 | `POTR5` (1,472) |
| `5` | `subalpine_fir` | Subalpine fir | 1,121 | 1,011 | `ABLA` (843), `ABLAA` (273), `ABLAL` (79) |
| `10` | `juniper` | Western juniper | 1,131 | 438 | `JUSC2` (828), `JUMO` (334), `JUCO6` (278), `JUOS` (209) |
| `2` | `douglas_fir` | Douglas-fir | 970 | 735 | `PSME` (1,049), `PSMEG` (24) |
| `9` | `pinyon_pine` | Pinyon pine | 844 | 317 | `PIED` (1,045) |
| `1` | `ponderosa_jeffrey_pine` | Ponderosa / Jeffrey pine | 737 | 558 | `PIPO` (838) |
| `3` | `lodgepole_pine` | Lodgepole pine | 726 | 570 | `PICO` (660), `PICOL` (103) |
| `18` | `western_oak` | Western oak | 703 | 400 | `QUGA` Gambel oak (793) |
| `8` | `high_elev_five_needle_pine` | High-elevation five-needle pines | 400 | 342 | `PIFL2` limber (325), `PIAR` bristlecone (146) |
| `6` | `white_grand_fir` | White / grand fir | 272 | 234 | `ABCO` white fir (305) |

### Present in Southern Rockies Below Threshold (`3` groups — rolled up or excluded)

- **`cottonwood_riparian` (`29` plot visits, mostly narrowleaf cottonwood `POAN3`):** Falls below both `min_plots_presence = 40` and `min_plots_ba = 30` in upland FIA/AIM sampling (riparian stringers are narrow and sparsely sampled), so it rolls up automatically into `other_western_hardwood`.
- **`other_western_hardwood` (`200` visits, mostly chokecherry `PRVI` `162` & Rocky Mountain maple `ACGL` `46`):** Predominantly shrub-form BLM AIM records with fewer than `30` FIA live-tree basal area plots; these belong in the upcoming shrub/woody species pipeline rather than tree basal area models.
- **`western_larch` (`1` plot visit):** Outside its native Northern Rockies range.

### Absent in Southern Rockies (`7` Pacific / Coastal / Northern Groups — Auto-Activate West-Wide)

`pacific_true_fir`, `western_hemlock`, `western_redcedar`, `sitka_spruce`, `redwood`, `red_alder`, and `other_western_conifer` have `0` plots in the Southern Rockies. Because they already carry fixed canonical IDs (`7`, `11`, `12`, `14`, `15`, `19`, `20`) and hex colors in `config/tree_species_groups.yml`, they will activate automatically with zero code changes when `vmap` scales across WA, OR, CA, ID, MT, NV, UT, AZ, and NM.

## 2. Why Species Groups Instead of ~50 Individual Species?

1. **Remote-sensing separability:** At 30 m Landsat / Sentinel / GEDI resolution, closely related congeners and subspecies (`JUSC2` / `JUMO` / `JUOS` junipers, `PIEN` / `PIPU` spruces, `ABLA` / `ABLAA` subalpine firs, `PIFL2` / `PIAR` five-needle pines) have nearly identical spectral, phenological, and structural signatures. Grouping them avoids arbitrary coin-flip confusion while preserving ecological utility.
2. **Cross-protocol harmonization:** FIA records exact tree species (`SPCD` / `W_SPGRPCD`) while BLM AIM records USDA PLANTS codes (including varieties and subspecies). Grouping harmonizes both protocols cleanly.
3. **Single-species fidelity where it matters:** In the Southern Rockies, 6 of the 11 groups (`aspen`, `douglas_fir`, `lodgepole_pine`, `ponderosa_jeffrey_pine`, `pinyon_pine`, `white_grand_fir`, plus `western_oak` = Gambel oak) already correspond almost 1-to-1 to a single dominant species.

## 3. Easy Customization

Because the taxonomy is purely YAML-driven (`config/tree_species_groups.yml`) with fixed canonical integer codes, you can customize the taxonomic granularity without touching R modeling code—for example:

- **Coarser ecological forest types** (e.g., combining `engelmann_spruce` + `subalpine_fir` into **Spruce–Fir**, or `pinyon_pine` + `juniper` into **Pinyon–Juniper**) to increase dominant-type map accuracy in mixed stands.
- **Finer splits** (e.g., splitting `PIFL2` limber pine from `PIAR` bristlecone pine, or lowering `min_plots_presence` once more riparian/USFS plots are added to activate `cottonwood_riparian`).
