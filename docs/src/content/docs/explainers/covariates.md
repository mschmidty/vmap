---
title: "Covariates & Feature Engineering"
description: "Complete reference to the 209 remote sensing, NAIP texture, 500 m & 25 m GEDI LiDAR, 800 m PRISM water balance, hydrologic topography, soil, disturbance, and derived ecological predictors used in vmap—plus the 30 m NLCD developed screen."
sidebar:
  order: 3
---

`vmap` predicts vegetation attributes from **209 predictors** spanning optical phenology, 1.2 m NAIP crown-shadow texture, C-band radar, spaceborne LiDAR (both 500 m gridded summaries and a sharp 30 m LiDAR height pre-model trained on 25 m GEDI L2A footprints), 10-year disturbance trajectories, hydrologic topography, 800 m climate/water balance, soils, and ecological interactions. Crucially, **no competing vegetation map products** (such as NLCD Tree Canopy Cover, TreeMap, LANDFIRE, RAP, or GLAD) are ever used as model predictors—every predictor comes from physical Earth observation or environmental data, and every dynamic predictor is strictly matched to each plot's observation year (`obs_year`) to prevent temporal leakage. (USGS NLCD Land Cover & Impervious Surface are used *strictly post-prediction* as an urban/developed land-use screen.)

## Summary of Covariate Groups

| # | Covariate Group | Source / API | Native Scale | Temporal Scope | Predictors | In Sharp 30 m Set? | Completeness |
| :-: | :--- | :--- | :---: | :--- | :---: | :---: | :---: |
| 1 | **Landsat C2 L2 (4 Seasons + Deltas)** | Planetary Computer STAC | 30 m | Plot `obs_year` | 44 | Yes | 70–97% |
| 2 | **Sentinel-1 RTC SAR (Summer + Winter)** | Planetary Computer STAC | 10–20 m → 30 m | Plot `obs_year` | 10 | Yes | 90–94% |
| 3 | **Sentinel-2 L2A Red-Edge (Summer + Fall)** | AWS Earth Search STAC | 20 m → 30 m | Plot `obs_year` | 20 | Yes | 68–80% |
| 4 | **NAIP 1.2 m Crown-Shadow Texture** | Planetary Computer STAC (`naip`) | 1.2 m → 30 m | Causal `<= obs_year` (`2015–2025`) | 8 | Yes | 98.6% |
| 5 | **3DEP Topography & Heat Load** | Planetary Computer STAC (`3dep-seamless`) | 30 m | Static (FIA true topo in train) | 6 | Yes | 100.0% |
| 6 | **3DEP Hydrologic Topography (TWI, HAND, Multi-TPI)** | Planetary Computer STAC (`3dep-seamless`) | 30 m | Static | 6 | Yes | 100.0% |
| 7 | **PRISM Weather (Annual + Seasonal)** | NACSE PRISM Web Service | 4 km | Plot `obs_year` | 14 | Yes | 100.0% |
| 8 | **PRISM 800 m 30-Yr Normals & Water Balance** | NACSE PRISM 800 m (`1991–2020`) | 800 m | 30-yr climatology | 14 | Yes | 100.0% |
| 9 | **SoilGrids Topsoil (0–5 cm)** | ISRIC SoilGrids WCS | 250 m | Static | 5 | Yes | 100.0% |
| 10 | **MTBS Fire History** | USGS MTBS (`/vsizip/vsicurl/`) | Vector → 30 m | Causal (`fire_year <= obs_year`) | 4 | Yes | 100.0% |
| 11 | **Derived Ecological, Tasseled Cap, Snow Flag & Interactions** | Deterministic (`R/extract_covariates.R`) | 30 m | Plot `obs_year` | 20 | Yes | 80–100% |
| 12 | **10-Year Landsat Disturbance Trajectory** | Planetary Computer STAC (`R/covariates_trajectory.R`) | 120 m → 30 m | Causal `[obs_year - 9, obs_year]` | 11 | Sharp+Traj (`162`) | 100.0% |
| 13 | **Multi-Scale Focal Stand Context (250 m / 500 m)** | Landsat, S1, 3DEP (`R/covariates_focal.R`) | 250 m & 500 m | Plot `obs_year` / static | 33 | No | 93–100% |
| 14 | **NASA GEDI LiDAR Structure (L2A / L2B / L4B)** | Google Earth Engine (`python/export_gedi_gee.py`) | 500 m | `+50 km` archive, causal fire mask | 13 | No | 99.0% |
| 15 | **Sharp 30 m GEDI L2A Height Pre-Model (`pred_lidar_rh98_30m`)** | GEE 25 m shots (`python/export_gedi_shots_gee.py` + `R/model_lidar_height.R`) | 25 m → 30 m | Leak-free spatial-fold OOF (`29,504` shots) | 1 | Sharp+Traj+LiDAR (`163`) | 100.0% |
| | **Total Model Predictors** | | | | **209** | **151 sharp / 163 sharp+traj+lidar** | |
| *Post* | **USGS NLCD Developed Screen (`nlcd_developed_30m.tif`)** | MRLC WCS (`R/covariates_nlcd.R`) | 30 m (`EPSG:5070`) | Post-prediction urban gate only (never a predictor) | 2 *(mask)* | Post-prediction gate | 100.0% |

---

## Dual-Scale Architecture: 163 Sharp+Traj+LiDAR 30 m vs. 209 Full Predictors

One of the key design lessons from our Southern Rockies pilot is that **canopy edges, understory cover, and stand-scale species niches operate at different spatial scales**:

- **Sharp 30 m + Causal Trajectory + 30 m LiDAR predictor set (`163` predictors = `151` sharp 30 m + `11` 10-yr trajectory + `pred_lidar_rh98_30m`):** Used by `model_cover_tree`, `model_forest_mask`, `model_functional_cover` (5 overlapping functional cover layers), `shrub_group_models` (15 Western shrub alliances), and `invasive_group_models` (9 noxious/invasive herbs). Combining 30 m optical/SAR/hydrology/800 m water balance with **1.2 m NAIP crown-shadow texture** and **sharp 30 m `pred_lidar_rh98_30m`** keeps clearcuts, meadows, alpine treeline, shrub-to-forest transitions, rivers, and recent wildfires crisp at true 30 m resolution without 500 m halo blurring (`8.83%` exact SR tree cover RMSE, trad. `R² = 0.829`).
- **Full stand-scale predictor set (`209` predictors = `208` base + `pred_lidar_rh98_30m`):** Used by Stage 1 tree species presence, Stage 2 compositional BA shares, hurdle total live tree basal area, 10-alliance conditional forest species meta-classification, and hurdle canopy height (`tree_height_m`). Adding 250 m / 500 m focal neighborhoods and 500 m GEDI 3D structure captures stand-level texture, compensates for FIA public coordinate fuzzing (~1 mile), and drives strict-SR canopy height (**`5.41 m` RMSE**, trad. `R² = 0.685`; **`3.43 m`** unseen `2024+`) and strict-SR total BA (**`11.83 m²/ha` RMSE**, trad. `R² = 0.415`; **`10.31 m²/ha` / `R² = 0.517`** full).

---

## Detailed Predictor Reference

### 1. Landsat Collection 2 Level-2 Optical Phenology (`44` predictors)

- **Source:** Microsoft Planetary Computer `landsat-c2-l2` (Landsat 8/9 OLI; Landsat 7 excluded for `obs_year >= 2013` to avoid SLC-off striping), streamed via `/vsicurl/` in `R/extract_covariates.R` and `R/covariates_landsat.R`.
- **Preprocessing:** Official surface reflectance scaling ($\text{DN} \times 0.0000275 - 0.2$). Clouds, cloud shadows, cirrus, and dilated clouds are masked with `QA_PIXEL` (`bits 0:5` when snow is masked; `bits 0:4` in winter so snow-covered conifer canopies remain observable). Clear observations are reduced to per-season medians.
- **Four seasonal windows** (each yielding 6 reflectance bands `blue`, `green`, `red`, `nir`, `swir1`, `swir2` + 4 indices `ndvi`, `nbr`, `ndmi`, `evi` = 10 features/season):
  - **Summer** (`ls_*`, `06-15` to `09-15`, max 40% cloud, snow masked): peak greenness and canopy moisture.
  - **Spring** (`ls_spring_*`, `04-01` to `06-14`, max 50% cloud, snow masked): leaf-out timing and snowmelt transition.
  - **Fall** (`ls_fall_*`, `09-16` to `11-15`, max 50% cloud, snow masked): critical for separating deciduous quaking aspen (`POTR5`) and Gambel oak (`QUGA`) senescence from evergreen conifers.
  - **Winter** (`ls_winter_*`, `11-16` to `03-31`, max 60% cloud, snow retained): separates dense dark evergreen conifer canopies from bright snow-covered meadows, aspen stands, and deciduous shrublands.
- **Phenology deltas (`4`):**
  - `ls_d_ndvi_sum_fall` ($\text{NDVI}_{\text{sum}} - \text{NDVI}_{\text{fall}}$)
  - `ls_d_ndvi_sum_spr` ($\text{NDVI}_{\text{sum}} - \text{NDVI}_{\text{spr}}$)
  - `ls_d_ndmi_sum_fall` ($\text{NDMI}_{\text{sum}} - \text{NDMI}_{\text{fall}}$)
  - `ls_d_ndvi_sum_win` ($\text{NDVI}_{\text{sum}} - \text{NDVI}_{\text{win}}$)

### 2. Sentinel-1 RTC C-Band SAR (`10` predictors)

- **Source:** Microsoft Planetary Computer `sentinel-1-rtc` (radiometrically terrain-corrected $\gamma^0$ backscatter, `R/covariates_sentinel1.R`).
- **Preprocessing:** Temporal medians are computed in **linear power units** before converting to decibels (`dB`) so radar speckle averages cleanly without logarithmic bias.
- **Features per season** — Summer (`s1_*`, `06-15` to `09-15`) and Winter (`s1_winter_*`, `11-16` to `03-31`):
  - `vv_db` ($10\log_{10}\gamma^0_{\text{VV}}$) and `vh_db` ($10\log_{10}\gamma^0_{\text{VH}}$): volume scattering from woody branches and foliage (less sensitive to clouds and optical saturation in dense stands).
  - `vh_vv_db` ($\text{VH}_{\text{dB}} - \text{VV}_{\text{dB}}$): cross-to-co-pol ratio sensitive to canopy structural complexity.
  - `rvi` ($4\gamma^0_{\text{VH}} / (\gamma^0_{\text{VV}} + \gamma^0_{\text{VH}})$): Dual-Pol Radar Vegetation Index.
- **Seasonal SAR deltas (`2`):** `s1_d_vh_sum_win` and `s1_d_vh_vv_sum_win` (capture leaf-off deciduous drop vs. evergreen volume retention).

### 3. Sentinel-2 L2A Red-Edge Optical (`20` predictors)

- **Source:** Element 84 AWS Earth Search `sentinel-2-l2a` COGs (`R/covariates_sentinel2.R`, 20 m red-edge/SWIR bands resampled cleanly onto the 30 m grid; Processing Baseline $\ge 04.00$ offset handled automatically).
- **Why Sentinel-2 in addition to Landsat?** Landsat lacks the three narrow **red-edge bands** (`B05` 705 nm, `B06` 740 nm, `B07` 783 nm), which respond strongly to foliar chlorophyll concentration and conifer needle structure—helping separate spruce, subalpine fir, lodgepole pine, and Douglas-fir.
- **Features per season** — Summer (`s2_*`, `06-15` to `09-15`) and Fall (`s2_fall_*`, `09-16` to `11-15`):
  - **Bands (`5`):** `re1` (`B05`), `re2` (`B06`), `re3` (`B07`), `nir_n` (`B8A`, narrow NIR), `swir1` (`B11`).
  - **Indices (`4`):**
    - `ndre1` $= (B_{8A} - B_{05}) / (B_{8A} + B_{05})$
    - `ndre2` $= (B_{8A} - B_{06}) / (B_{8A} + B_{06})$
    - `cire` $= B_{07} / \max(B_{05}, 0.005) - 1$ (Chlorophyll Index Red-Edge)
    - `ndmi_n` $= (B_{8A} - B_{11}) / (B_{8A} + B_{11})$
- **Red-edge phenology deltas (`2`):** `s2_d_ndre1_sum_fall` and `s2_d_cire_sum_fall`.

### 4. USGS 3DEP 30 m Topography (`6` predictors)

- **Source:** Planetary Computer `3dep-seamless` 30 m DEM (`R/covariates_3dep.R`).
- **Predictors:**
  - `elev_m`: elevation (`m`).
  - `slope_deg`: terrain slope (`degrees`).
  - `northness` ($\cos\text{aspect}$) and `eastness` ($\sin\text{aspect}$): continuous circular aspect decomposition (`[-1, 1]`).
  - `tpi_m`: local Topographic Position Index (`m`; ridge vs. valley).
  - `hli`: McCune & Keon (2002) Eq. 2 **Heat Load Index** (dimensionless potential direct incident solar radiation, highest on SW-facing slopes at 225° and lowest on NE-facing slopes at 45°).
- **FIA true-plot topography correction (`use_fia_plot_topo: true`):** Because public FIA coordinates are fuzzed up to ~1 mile, reading a 30 m DEM at the fuzzed coordinate injects elevation and aspect noise in steep mountain terrain. During training, `assemble_training_table()` substitutes FIA's field-recorded true-location `elev_m`, `slope_deg`, `northness`, `eastness`, and recomputed `hli` on FIA plots while predicting wall-to-wall on exact 30 m 3DEP grids.

### 5. PRISM Climate & Weather (`14` predictors)

- **Source:** NACSE PRISM 4 km annual and monthly grids (`R/covariates_prism.R`), bilinearly interpolated to plots/30 m pixels and matched to each plot's `obs_year`. Downloaded grids are cached locally under `data/raw/prism/` to respect NACSE's 2-downloads/day rate limit.
- **Annual (`5`):** `prism_ppt` (`mm`), `prism_tmean`, `prism_tmin`, `prism_tmax` (`°C`), `prism_vpdmax` (`hPa`).
- **Seasonal & bioclimatic (`9`):**
  - Seasonal precipitation sums (`mm`): `prism_ppt_winter` (Dec–Feb), `prism_ppt_spring` (Mar–May), `prism_ppt_summer` (Jun–Aug), `prism_ppt_fall` (Sep–Nov).
  - `prism_ppt_winter_frac`: winter fraction of annual precipitation (separates snowpack-dominated subalpine zones from summer-monsoon foothills).
  - Thermal & moisture extremes: `prism_tmin_jan` (`°C`, cold-hardiness limit), `prism_tmax_jul` (`°C`), `prism_temp_range` (`tmax_jul - tmin_jan`, continentality), and `prism_vpdmax_summer` (`hPa`, Jun–Aug mean peak atmospheric aridity).

### 6. ISRIC SoilGrids Topsoil Properties (`5` predictors)

- **Source:** ISRIC SoilGrids v2.0 250 m WCS (`0–5 cm` mean depth, `R/covariates_soilgrids.R`), bilinearly extracted and converted from native integer storage units to physical units:
  - `soil_clay` (`%`), `soil_sand` (`%`), `soil_soc` (soil organic carbon, `g/kg`), `soil_phh2o` (`pH`), and `soil_bdod` (bulk density, `g/cm³`).

### 7. MTBS Fire Disturbance History (`4` predictors)

- **Source:** USGS Monitoring Trends in Burn Severity (MTBS) national burned-area perimeters (`1984–present`), streamed directly over `/vsizip/vsicurl/` (`R/covariates_mtbs.R`).
- **Strict causal join:** Perimeters are filtered strictly to `fire_year <= obs_year` so a plot measured in 2018 never sees a 2020 wildfire.
- **Predictors:** `mtbs_burned_ever` (`0/1`), `mtbs_burned_10yr` (`0/1`, burned within 10 years prior to `obs_year`), `mtbs_n_fires_prior` (integer reburn count), and `mtbs_years_since_fire` (`years`, capped monotonically at `100` for unburned stands so tree splits separate recent burns from unburned forest cleanly without median-imputation distortion).

### 8. Derived Ecological, Tasseled Cap, Climate Anomaly, Snow Flag & Crown Interactions (`20` predictors)

Computed identically during training and 30 m tile prediction by `compute_ecological_features()` (`R/extract_covariates.R`):

- **Biogeography (`3`):** `lat_deg`, `lon_deg`, and `elev_lat_adj_m` $= \text{elev\_m} + 100 \times (\text{lat\_deg} - 39)$ (treeline-equivalent elevation compensating for the ~100 m per degree latitude drop in Western US life zones).
- **Bioclimatic interactions (`4`):**
  - `climate_aridity` $= \text{prism\_ppt} / \max(\text{prism\_vpdmax\_summer}, 1)$
  - `climate_hli_vpd` $= \text{hli} \times \text{prism\_vpdmax\_summer}$ (topographic × atmospheric drought stress)
  - `climate_snow_proxy` $= \text{prism\_ppt\_winter} \times \max(-\text{prism\_tmin\_jan}, 0)$
  - `climate_gdd_proxy` $= \max(\text{prism\_tmean}, 0) \times (1 - \text{prism\_ppt\_winter\_frac})$
- **Landsat OLI Tasseled Cap (`5`, Baig et al. 2014 coefficients):** `ls_tc_bright` (soil/rock brightness), `ls_tc_green` (foliar greenness), `ls_tc_wet` (summer canopy/moisture wetness—a classic Pacific Northwest / Rocky Mountain conifer biomass discriminator), `ls_fall_tc_wet`, and `ls_d_tc_wet_sum_fall`.
- **SAR × Optical structural interactions (`3`):** `s1_vh_x_ndvi`, `s1_rvi_x_cire`, and `s1_vh_x_tcw` (combine radar woody volume with optical canopy density and chlorophyll).
- **Observation-year weather anomalies vs. 800 m 30-yr normals (`3`):** `prism_ppt_anom`, `prism_tmean_anom`, and `prism_vpdmax_anom` (separates wet/dry observation-year greenness fluctuations from long-term site climatology).
- **NAIP crown × greenness interaction (`1`):** `naip_crown_x_ndvi` $= \text{naip\_crown\_contrast} \times \text{naip\_ndvi\_mean}$ (isolates shadowed, dark-green woody tree crowns from bright rock/talus shadows and smooth irrigated meadows).
- **Spring snow-mask indicator (`1`):** `ls_spring_snow_masked` (`0/1` flag when `ls_spring_ndvi` is `NA` due to persistent spring snowpack—a strong subalpine spruce-fir / alpine treeline indicator).

### 8b. PRISM 800 m 30-Year Normals & Water Balance (`14` predictors, sharp 30 m set)

- **Source:** Official NACSE PRISM 800 m `1991–2020` monthly & annual 30-year normals (`R/covariates_prism800.R`), clipped once to the 11 Western CONUS states under `data/raw/prism_800m/` (56 compact ZSTD GeoTIFFs).
- **Why 800 m normals in addition to 4 km annual PRISM?** In mountainous Western terrain, 4 km cells smear valley bottoms and alpine ridges together; 800 m normals resolve canyon-scale cold-air drainage, rain shadows, and elevation lapse rates, enabling monthly **Hargreaves-Samani** water-balance modeling.
- **Predictors (`14`):**
  - **Canyon-scale climatology (`8`):** `prism800_ppt`, `prism800_tmean`, `prism800_tmin`, `prism800_tmax`, `prism800_vpdmax`, `prism800_tdmean`, `prism800_ppt_summer` (Jun–Aug), `prism800_ppt_winter` (Dec–Feb).
  - **Monthly Hargreaves-Samani energy/water balance (`6`):** `prism800_pet` (annual potential evapotranspiration, `mm`), `prism800_aet` (actual evapotranspiration via bucket water balance, `mm`), `prism800_cwd` (annual Climatic Water Deficit $\text{PET} - \text{AET}$, `mm`—the primary ecophysiological control on Western conifer drought limits), `prism800_cwd_summer` (Jun–Sep CWD), `prism800_gdd5` (Growing Degree Days $> 5^\circ\text{C}$), and `prism800_snow_ppt` (precipitation falling in months with $T_{\text{mean}} < 0^\circ\text{C}$).

### 8c. 3DEP Hydrologic Topography (`6` predictors, sharp 30 m set)

- **Source:** Computed on-the-fly from Planetary Computer `3dep-seamless` 30 m DEMs (`R/covariates_hydro.R`) over buffered local windows (plots) and buffered 30 m tiles (`+1.5 km` edge buffer to eliminate tile-seam edge artifacts).
- **Predictors (`6`):**
  - `tpi_150m` and `tpi_1500m`: multi-scale Topographic Position Index at 150 m (local bench/gully) and 1,500 m (macro ridge vs. valley floor).
  - `hand_250m` and `hand_1000m`: Height Above Nearest Drainage (`m`, elevation above local minimum within 250 m / 1,000 m; isolates riparian corridors and wet meadows).
  - `valley_depth_1000m`: depth below local 1,000 m ridgeline (`m`; captures cold-air pooling and sheltered moisture).
  - `twi_30m`: Topographic Wetness Index $\ln(\text{SCA} / \max(\tan\beta, 0.01))$ computed via `terra::flowAccumulation()`.

### 8d. NAIP 1.2 m Crown-Shadow Texture (`8` predictors, sharp 30 m set)

- **Source:** Microsoft Planetary Computer `naip` 4-band RGB+NIR aerial imagery (`2015–2025`, `R/covariates_naip.R`), streamed at `OVERVIEW_LEVEL = 1` (~1.2 m GSD, ~25×25 = 625 sub-pixels per 30 m Landsat pixel) with **causal flight selection** (preferring flights `<= obs_year` so pre-fire field observations are never matched to post-fire aerial imagery).
- **Why NAIP texture transformed 30 m tree cover & forest masking:** At 30 m resolution, a dense green willow/oak/sagebrush patch can share the exact same Landsat NDVI as a 35% canopy ponderosa or aspen stand. At 1.2 m resolution, individual tree crowns cast crisp dark shadows (`p10`) next to sunlit crowns (`p90`), whereas shrubs and meadows remain texturally smooth. `naip_crown_contrast` immediately became the **#2 most important predictor overall** for tree canopy cover, pushing strict Southern Rockies exact cover RMSE below `9%` (`8.99%`) and exact forest mask ROC-AUC to **`0.9807`** (cutting dense-shrub false positives to **`4.1%`**).
- **Predictors (`8`):** `naip_ndvi_mean`, `naip_ndvi_sd`, `naip_nir_sd`, `naip_bright_sd`, `naip_bright_p10`, `naip_bright_p90`, `naip_crown_contrast` $= (\text{bright}_{p90} - \text{bright}_{p10}) / \max(\text{bright}_{p50}, 1)$, and `naip_shadow_frac` (fraction of dark shadowed sub-pixels).

### 9. Multi-Scale Focal Stand Context (`33` predictors, full set only)

Computed at **250 m** and **500 m** circular neighborhoods (`R/covariates_focal.R`)—from 60 m Landsat COG overviews (`OVERVIEW_LEVEL=0`), 80 m Sentinel-1 overviews (`OVERVIEW_LEVEL=2`), and seamless 3DEP DEM for plots, and via exact circular focal kernels (`compute_tile_focal_rasters()`) during 30 m tile prediction:

- **Summer Landsat (`16`):** 250 m & 500 m means of `ndvi`, `nbr`, `ndmi`, `tc_wet`, `swir2`, `red` (`12`) + 500 m spatial standard deviation (stand heterogeneity / canopy texture) of `ndvi`, `nbr`, `tc_wet`, `swir2` (`4`).
- **Fall Landsat (`3`):** `ls_fall_ndvi_f250`, `ls_fall_ndvi_f500`, `ls_fall_tc_wet_f500`.
- **Summer Sentinel-1 (`6`):** `s1_vh_db_f250`, `s1_vv_db_f250`, `s1_vh_db_f500`, `s1_vv_db_f500`, `s1_rvi_f500`, `s1_vh_db_sd500`.
- **3DEP 500 m Macro-Topography (`5`):** `elev_f500`, `elev_sd500` (terrain ruggedness), `tpi_500m` (macro-valley vs. mountain ridge), `slope_f500`, `hli_f500`.
- **500 m Focal Interactions (`3`):** `ls_d_ndvi_sum_fall_f500`, `ls_d_tc_wet_sum_fall_f500`, `s1_vh_x_tcw_f500`.

### 10. 10-Year Causal Landsat Disturbance & Recovery Trajectory (`11` predictors, full set only)

While MTBS only maps large wildfires ($\ge 1,000$ acres in the West), Western forests are heavily shaped by **mountain pine beetle, spruce beetle, timber harvest, windthrow, and smaller fires**. `R/covariates_trajectory.R` builds an annual growing-season (`06-15` to `09-15`) Landsat time series strictly over **`[obs_year - 9, obs_year]`** (via fast 120 m `OVERVIEW_LEVEL=1` COGs, `2006–2025` for plots and `2015–2024` for 2024 prediction tiles) and computes 11 causal trajectory metrics:

- **NBR disturbance & recovery (`7`):** `ls_traj_nbr_min10`, `ls_traj_nbr_max10`, `ls_traj_nbr_drop10` (pre-trough peak minus trough), `ls_traj_nbr_recovery` (`obs_year` minus trough), `ls_traj_yrs_since_min_nbr`, `ls_traj_nbr_slope5` (5-yr OLS trend), `ls_traj_nbr_slope10` (10-yr OLS trend).
- **NDVI & NDMI mortality/greening trends (`4`):** `ls_traj_ndvi_min10`, `ls_traj_ndvi_drop10`, `ls_traj_ndvi_slope5`, `ls_traj_ndmi_slope5`.

### 11. NASA GEDI Spaceborne LiDAR Structure (`13` predictors, full set only)

- **Source:** Official NASA GEDI Level 2A, 2B, and 4B archives exported from Google Earth Engine (`LARSE/GEDI/GEDI02_A_002_MONTHLY`, `GEDI02_B_002_MONTHLY`, `GEDI04_B_002`) via `python/export_gedi_gee.py` and `R/covariates_gedi.R` onto a 500 m `EPSG:5070` regional raster covering the full `+50 km` buffered AOI (`outputs/covariates/sr_2024/_regional/gedi_regional_500m_buf50km_sens95.tif`).
- **Filtering, gap-filling & causal megafire masking (Step 5):** Growing-season footprints (May–Oct) strictly filtered to `quality_flag == 1`, `degrade_flag == 0`, and `sensitivity >= 0.95` (L2A) / `algorithmrun_flag == 1` (L2B). Sparse inter-track gaps are filled cleanly with a local `5×5` focal mean (`na.policy = "only"`), achieving **`99.0%`** completeness (`0.98%` NA rate across all 23,276 plot visits). To prevent static pre-fire GEDI height from hallucinating ghost forests inside recent megafires, `compute_ecological_features()` masks all `gedi_*` predictors to `NA` wherever `mtbs_years_since_fire <= 4` or `ls_traj_nbr_drop10 > 0.25 & ls_traj_yrs_since_min_nbr <= 4`—so native-NA GBDTs route seamlessly via current optical, SAR, NAIP, and trajectory bands (`0.0%` pixels `> 15 m` inside the 2020 Cameron Peak severe burn scar).
- **Predictors (`11` base + `2` derived):**
  - **L2A vertical canopy height profile (`6`):** `gedi_rh98_mean`, `gedi_rh98_p90`, `gedi_rh98_sd` (top-of-canopy height mean, 90th percentile, and structural variability, `m`), plus `gedi_rh75_mean`, `gedi_rh50_mean`, `gedi_rh25_mean` (`m`).
  - **L2B canopy cover & vertical complexity (`3`):** `gedi_cover_mean` (fractional canopy cover), `gedi_pai_mean` (Plant Area Index), `gedi_fhd_mean` (Foliage Height Diversity—the #1 predictor of tree height in our models).
  - **L4B biomass (`2`):** `gedi_agbd_mean` and `gedi_agbd_se` (aboveground biomass density and standard error, `Mg/ha`).
  - **Derived structural interactions (`2`):** `gedi_canopy_ratio` (`gedi_rh50_mean / max(gedi_rh98_mean, 1)`, crown vertical shape) and `gedi_rh98_x_cover` (`gedi_rh98_mean * gedi_cover_mean`, volumetric height × cover proxy).

### 12. Sharp 30 m GEDI L2A Canopy Height Pre-Model (`pred_lidar_rh98_30m`, Step 6a)

- **Motivation:** 500 m GEDI composites blur narrow clearcuts, roads, and riparian galleries, and cannot be fed into sharp 30 m exact-GPS cover, forest-mask, shrub, or invasive models without introducing 500 m halo artifacts.
- **Training Data (`python/export_gedi_shots_gee.py`):** Samples **`29,504`** disturbance-screened (`mtbs_years_since_fire > 4`, `ls_traj_nbr_drop10 <= 0.20`), nighttime (`solar_elevation < 0`), flat-terrain (`slope < 15°`), high-sensitivity (`sensitivity >= 0.98`, `quality_flag == 1`, `degrade_flag == 0`) **25 m GEDI L2A footprints** (`2019–2022`) stratified across 4 height bins (`< 3.5`, `3.5–9`, `9–18`, `>= 18 m`) over the `+50 km` Southern Rockies buffer, paired with `117` bit-identical sharp 30 m + trajectory + NAIP + 800 m PRISM predictors.
- **Leak-Free Spatial Fold Alignment (`R/model_lidar_height.R`):** Every GEDI shot is assigned via `assign_shots_to_plot_folds()` to the exact held-out spatial block fold of `tree_shared_splits`, so every training plot receives strictly out-of-fold `pred_lidar_rh98_30m` predictions (`lightgbm` + `xgboost` convex stack: **`RMSE = 4.67 m`**, **`R²_trad = 0.635`**, bias `+0.015 m` on 25 m GEDI spatial-block CV).
- **Zero-Shot Field Signal & Downstream Impact:** Without ever seeing a field plot, `pred_lidar_rh98_30m` correlates at **`r² = 0.748`** against exact-GPS NEON tree heights (`N = 563`) versus `r² = 0.497` on fuzzed FIA (`N = 5,814`)—directly isolating the `−0.251 r²` FIA coordinate-fuzzing penalty. It enters **`#4` in LightGBM gain (`6.1%`)** in `model_canopy_height` Stage 1 and **`#9`** in exact-GPS `model_cover_tree`, lifting strict-SR exact tree cover to `8.83%` RMSE (`R²_trad = 0.829`). During tiled inference, `pred_lidar_rh98_30m` is computed dynamically per streaming block in `predict_tree_species_tile()`.

### 13. Post-Prediction Physical & Land-Use Screens (Water/Barren + 30 m NLCD Developed)

Two deterministic 30 m post-prediction screens are applied during tiled COG generation in `predict_tree_species_tile()` (never used as model predictors):

1. **Physical Water / Barren / Snow Gate (`water_barren_gate = TRUE`):** Flags open water (`MNDWI > 0.05`) and bare rock/snow (`ls_ndvi < 0.14`).
2. **30 m USGS NLCD Developed Screen (`developed_gate = TRUE`, `R/covariates_nlcd.R`):** Streams native `EPSG:5070` 30 m NLCD Land Cover & Fractional Impervious Surface from MRLC WCS (`nlcd_developed_30m.tif`) and flags cities, towns, subdivisions, commercial zones, and major paved corridors where `nlcd_landcover %in% c(22, 23, 24)` or `nlcd_impervious_pct >= 20%`. Because lawns, street trees, and building shadows mimic open-woodland `NDVI`, NAIP texture, and Sentinel-1 double-bounce backscatter, unscreened towns in Salida (`arkansas_pj_cottonwood`) and Pagosa Springs (`san_juan_oak_mixed_conifer`) were previously mapped as `52–78%` forested; `developed_gate` drops urban forest false positives and urban wildland-cover predictions strictly to **`0.00%`** while leaving wildland forests and rural `< 20%` impervious corridors untouched.

---

## Missing Data, Scaling & Storage Policy

- **Leak-free missing-data routing (`recipes` + native GBDT `NA`s):** `lightgbm` and `xgboost` receive raw `NA`s directly (`impute = FALSE`) so trees learn optimal split directions for missing spring snowpack, pre-2016 Sentinel-2 records, or sparse GEDI gaps without artificial median spikes, while `ranger` uses strictly fold-internal `recipes::step_impute_median()`. Unburned `mtbs_years_since_fire` is capped monotonically at `100` years.
- **Decoupled staging (`_targets_data.R` → `_targets.R`):** Stage A (`_targets_data.R`) extracts each covariate family incrementally to compact `qs2` tables in `data/processed/pilot/` (keeping raw downloads ephemeral except cached PRISM grids, FIA SQLite DBs, and regional 250 m/500 m SoilGrids/GEDI COGs). Stage B (`_targets.R`) reads those staged files completely offline.
