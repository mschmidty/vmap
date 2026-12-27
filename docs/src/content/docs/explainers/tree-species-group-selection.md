---
title: "Why 10 Tree Species Alliances in the Southern Rockies?"
description: "How vmap's YAML-driven Western US taxonomy activates 10 ecologically coherent tree alliances in the Southern Rockies—merging spruce–fir and pinyon–juniper, excluding prostrate shrubs, rescuing cottonwood riparian stands, and aligning FIA seedlings."
sidebar:
  order: 2
---

`vmap` does **not** hardcode a fixed regional species list. Instead, it uses a **data-driven, West-wide taxonomy** defined in `config/tree_species_groups.yml` spanning all 11 Western CONUS states that automatically activates only the groups meeting sample-size gates in the active study region.

In **Step 1 (Iteration 23)**, we refined this taxonomy based on our spatial CV confusion-matrix and smoke-tile audit—boosting strict-SR dominant species accuracy by **`+5.4 pp`** (`61.7% -> 67.1%`) and slashing false alpine pinyon–juniper probabilities on Niwot Ridge by **64%** (`0.139 -> 0.053`).

## 1. Key Step 1 Taxonomy & Dominance Refinements

1. **Ecological alliances for spectrally inseparable co-occurring pairs:**
   - **Spruce–Fir (`spruce_fir`, code `4`):** Merged `engelmann_spruce` (`PIEN`, `PIPU`) + `subalpine_fir` (`ABLA`, `ABLAA`, `ABLAL`), which co-occur intimately in subalpine stands and accounted for the single largest block of off-diagonal confusion.
   - **Pinyon–Juniper (`pinyon_juniper`, code `9`):** Merged `pinyon_pine` (`PIED`) + arborescent Western junipers (`JUSC2`, `JUMO`, `JUOS`, `JUOC`, `JUDE2`, `JUCA7`)—reaching **`0.939` PR-AUC** (`0.872` strict-SR) and **`0.283` conditional BA `rsq_trad`**.
2. **Prostrate & shrub-form species excluded from tree groups:**
   - Removed prostrate common juniper (`JUCO6` and subspecies `JUCOD`, `JUCOM`, `JUCOS2`, `JUHO2`), chokecherry (`PRVI`), and shrub oaks (`QUTU2`, `QUPA4`, `QUHA3`, `QUHAT`, `QUBE5`, `QUTO2`) from tree-species mapping (and cleared blanket `genera: [Juniperus, Quercus]` wildcards in favor of explicit arborescent USDA codes + `QUGAG` Gambel oak). These species belong in the upcoming shrub pipeline; previously, subalpine `JUCO6` plots tricked the juniper model into predicting woodland conifers near alpine treeline.
3. **Rescuing `cottonwood_riparian` (`code 17`) via sparse-presence fallback:**
   - Adding `min_plots_presence_fallback: 25` alongside Step 4's visit-weighted empirical share fallback (`min_pos_ba = 25`) activated **`cottonwood_riparian`** (`36` presence plots, `10` FIA BA plots) instead of silently dropping riparian gallery forests.
4. **FIA `< 10%` canopy cover & `SEEDLING` dominance alignment:**
   - Applied the same `dominant_cover_threshold: 10%` rule to FIA as to BLM AIM so sparse `1%–9%` woodland plots are labeled consistently across protocols, and added FIA `SEEDLING` table dominance extraction (`R/plots_fia.R`), rescuing **`+38` regenerating post-fire FIA plots** that had zero mature live stems (`BA = 0`) but abundant post-fire conifer/aspen regeneration.

## 2. Active Southern Rockies Alliances (`10` Groups, Step 4)

Evaluated across `2015–2025` public-land FIA (`OWNGRPCD` 10/20/30), exact-coordinate BLM AIM (TerrADat, LMF, Riparian), and NEON plots:

| Canonical ID | Group ID | Label | Unique Presence Plots | Unique BA Plots | Stage 2 Mode | Key Southern Rockies USDA Codes |
| :---: | :--- | :--- | :---: | :---: | :--- | :--- |
| `4` | `spruce_fir` | Engelmann spruce / subalpine fir | 1,692 | 1,488 | Compositional share | `PIEN`, `PIPU`, `ABLA`, `ABLAA`, `ABLAL` |
| `16` | `aspen` | Quaking aspen | 1,411 | 1,041 | Compositional share | `POTR5` |
| `2` | `douglas_fir` | Douglas-fir | 1,029 | 749 | Compositional share | `PSME`, `PSMEG` |
| `3` | `lodgepole_pine` | Lodgepole pine | 767 | 605 | Compositional share | `PICO`, `PICOL` |
| `1` | `ponderosa_jeffrey_pine` | Ponderosa / Jeffrey pine | 845 | 574 | Compositional share | `PIPO`, `PIPOS` |
| `9` | `pinyon_juniper` | Pinyon / western juniper | 3,733 | 504 | Compositional share | `PIED`, `JUSC2`, `JUMO`, `JUOS` (excludes `JUCO6`) |
| `18` | `western_oak` | Western oak | 1,394 | 400 | Compositional share | `QUGA`, `QUGAG` (excludes shrub oaks) |
| `8` | `high_elev_five_needle_pine` | High-elevation five-needle pines | 439 | 365 | Compositional share | `PIFL2` limber, `PIAR` bristlecone |
| `6` | `white_grand_fir` | White / grand fir | 279 | 234 | Compositional share | `ABCO` white fir |
| `17` | `cottonwood_riparian` | Cottonwood / poplar | 36 | 10 | Constant share fallback | `POAN3`, `PODE3`, `POBA2`, `POTR15` |

### West-Wide Groups That Auto-Activate Outside the Southern Rockies

`pacific_true_fir`, `western_hemlock`, `western_redcedar`, `sitka_spruce`, `redwood`, `red_alder`, `western_larch`, and `other_western_conifer` already carry fixed canonical integer codes and QGIS `.qml` hex colors in `config/tree_species_groups.yml`. They stay inactive in the Southern Rockies (`< min_plots_presence`) and will auto-activate with zero code changes when `vmap` scales across the 11 Western CONUS states.
