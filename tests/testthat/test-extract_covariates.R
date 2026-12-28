test_that("summarize_landsat_obs aggregates clear scenes and derives indices", {
  obs <- tibble::tibble(
    source = c("blm_aim", "blm_aim", "blm_aim"),
    source_plot_id = c("P1", "P1", "P1"),
    obs_year = c(2024L, 2024L, 2024L),
    blue = c(0.04, 0.05, 0.06),
    green = c(0.07, 0.08, 0.09),
    red = c(0.09, 0.10, 0.11),
    nir = c(0.38, 0.40, 0.42),
    swir1 = c(0.18, 0.20, 0.22),
    swir2 = c(0.10, 0.12, 0.14)
  )

  out <- summarize_landsat_obs(obs)

  expect_equal(nrow(out), 1L)
  expect_equal(out$ls_n_obs, 3L)
  expect_equal(out$ls_nir, 0.40)
  expect_equal(out$ls_ndvi, (0.40 - 0.10) / (0.40 + 0.10), tolerance = 1e-6)
  expect_equal(out$ls_nbr, (0.40 - 0.12) / (0.40 + 0.12), tolerance = 1e-6)
  expect_equal(out$ls_ndmi, (0.40 - 0.20) / (0.40 + 0.20), tolerance = 1e-6)
  expect_equal(
    out$ls_evi,
    2.5 * (0.40 - 0.10) / (0.40 + 6 * 0.10 - 7.5 * 0.05 + 1),
    tolerance = 1e-6
  )
})

test_that("assemble_training_table joins multiple covariates without duplicating rows", {
  plots <- sf::st_sf(
    plot_id = c("blm_aim:A", "blm_aim:B"),
    source = c("blm_aim", "blm_aim"),
    source_plot_id = c("PK1", "PK2"),
    obs_year = c(2024L, 2023L),
    canopy_cover_pct = c(40, 60),
    geometry = sf::st_sfc(
      sf::st_point(c(-810000, 1929000)),
      sf::st_point(c(-811000, 1930000)),
      crs = "EPSG:5070"
    )
  )

  cov1 <- tibble::tibble(
    source = c("blm_aim", "blm_aim"),
    source_plot_id = c("PK1", "PK1"), # duplicate key should be safely deduped
    obs_year = c(2024L, 2024L),
    elev_m = c(2500, 2500)
  )
  cov2 <- tibble::tibble(
    source = c("blm_aim", "blm_aim"),
    source_plot_id = c("PK1", "PK2"),
    obs_year = c(2024L, 2023L),
    prism_ppt = c(520, 480)
  )

  joined <- assemble_training_table(plots, list(cov1, cov2))

  expect_s3_class(joined, "sf")
  expect_equal(nrow(joined), 2L)
  expect_equal(joined$elev_m, c(2500, NA_real_))
  expect_equal(joined$prism_ppt, c(520, 480))
})

test_that("compute_phenology_deltas and FIA plot topo override work cleanly", {
  # Prefixed seasonal summary
  obs <- tibble::tibble(
    source = "fia",
    source_plot_id = "F1",
    obs_year = 2023L,
    blue = 0.05,
    green = 0.08,
    red = 0.10,
    nir = 0.30,
    swir1 = 0.20,
    swir2 = 0.12
  )
  fall_sum <- summarize_landsat_obs(obs, prefix = "ls_fall_")
  expect_true("ls_fall_ndvi" %in% names(fall_sum))

  plots <- sf::st_sf(
    plot_id = c("fia:1", "fia:2", "blm_aim:1"),
    source = c("fia", "fia", "blm_aim"),
    source_plot_id = c("F1", "F2", "A1"),
    obs_year = c(2023L, 2023L, 2023L),
    plot_elev_m = c(3100, 2900, NA_real_),
    plot_slope_deg = c(20, NA_real_, NA_real_),
    plot_northness = c(-1, NA_real_, NA_real_),
    plot_eastness = c(0, NA_real_, NA_real_),
    geometry = sf::st_sfc(
      sf::st_point(c(-810000, 1929000)),
      sf::st_point(c(-811000, 1930000)),
      sf::st_point(c(-812000, 1931000)),
      crs = "EPSG:5070"
    )
  )

  cov_ls_sum <- tibble::tibble(
    source = c("fia", "fia", "blm_aim"),
    source_plot_id = c("F1", "F2", "A1"),
    obs_year = 2023L,
    ls_ndvi = c(0.7, 0.5, 0.3),
    ls_ndmi = c(0.4, 0.2, 0.0)
  )
  cov_ls_fall <- tibble::tibble(
    source = c("fia", "fia", "blm_aim"),
    source_plot_id = c("F1", "F2", "A1"),
    obs_year = 2023L,
    ls_fall_ndvi = c(0.3, 0.45, 0.25),
    ls_fall_ndmi = c(0.2, 0.15, -0.05)
  )
  cov_topo <- tibble::tibble(
    source = c("fia", "fia", "blm_aim"),
    source_plot_id = c("F1", "F2", "A1"),
    obs_year = 2023L,
    elev_m = c(2600, 2700, 2400),
    slope_deg = c(5, 12, 8),
    northness = c(1, 0.5, 0.2),
    eastness = c(0, 0.5, -0.2),
    hli = c(0.5, 0.6, 0.7)
  )

  tbl <- assemble_training_table(
    plots,
    list(cov_ls_sum, cov_ls_fall, cov_topo),
    use_fia_plot_topo = TRUE
  )

  expect_equal(tbl$ls_d_ndvi_sum_fall, c(0.4, 0.05, 0.05), tolerance = 1e-6)
  expect_equal(tbl$ls_d_ndmi_sum_fall, c(0.2, 0.05, 0.05), tolerance = 1e-6)
  # F1 uses FIA published elev/slope/aspect/HLI; F2 uses FIA elev & falls back to 3DEP slope/HLI; A1 uses 3DEP
  expect_equal(tbl$elev_m, c(3100, 2900, 2400))
  expect_equal(tbl$slope_deg, c(20, 12, 8))
  expect_equal(tbl$northness, c(-1, 0.5, 0.2))
  expect_gt(tbl$hli[[1]], 0.5)
  expect_equal(tbl$hli[[2]], 0.6)
  expect_equal(tbl$hli[[3]], 0.7)

  # SpatRaster phenology deltas
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814455,
    ymin = 1924515,
    ymax = 1924575
  ))
  r1 <- tpl
  terra::values(r1) <- 0.7
  names(r1) <- "ls_ndvi"
  r2 <- tpl
  terra::values(r2) <- 0.3
  names(r2) <- "ls_fall_ndvi"
  r_out <- compute_phenology_deltas(c(r1, r2))
  expect_true("ls_d_ndvi_sum_fall" %in% names(r_out))
  expect_equal(
    unique(as.numeric(terra::values(r_out[["ls_d_ndvi_sum_fall"]]))),
    0.4,
    tolerance = 1e-6
  )
})

test_that("assemble_training_table harmonizes tree_height_m and computes all 15 ecological features", {
  plots <- sf::st_sf(
    plot_id = c("fia:1", "fia:2", "aim:1", "aim:2", "neon:1"),
    source = c("fia", "fia", "blm_aim", "blm_aim", "neon"),
    source_plot_id = c("F1", "F2", "A1", "A2", "N1"),
    obs_year = 2023L,
    cover_tree_pct = c(65, 0, 0, 25, 55),
    canopy_height_m = c(18.5, NA_real_, 0.8, 4.2, 22.0),
    total_tree_ba_m2_ha = c(28.0, 0.0, 0.0, 5.0, 30.0),
    geometry = sf::st_sfc(
      sf::st_point(c(-814500, 1924500)),
      sf::st_point(c(-814400, 1924500)),
      sf::st_point(c(-814300, 1924500)),
      sf::st_point(c(-814200, 1924500)),
      sf::st_point(c(-814100, 1924500)),
      crs = "EPSG:5070"
    )
  )
  covs <- tibble::tibble(
    source = plots$source,
    source_plot_id = plots$source_plot_id,
    obs_year = 2023L,
    elev_m = 3000,
    hli = 0.7,
    prism_ppt = 600,
    prism_vpdmax_summer = 20,
    prism_ppt_winter = 150,
    prism_tmin_jan = -12,
    prism_tmean = 4,
    prism_ppt_winter_frac = 0.25,
    ls_blue = 0.04,
    ls_green = 0.06,
    ls_red = 0.05,
    ls_nir = 0.30,
    ls_swir1 = 0.16,
    ls_swir2 = 0.08,
    ls_ndvi = 0.71,
    ls_fall_blue = 0.05,
    ls_fall_green = 0.07,
    ls_fall_red = 0.08,
    ls_fall_nir = 0.22,
    ls_fall_swir1 = 0.20,
    ls_fall_swir2 = 0.12,
    s1_vh_db = -14.0,
    s1_rvi = 0.45,
    s2_cire = 1.6,
    ls_ndvi_f500 = 0.65,
    ls_fall_ndvi_f500 = 0.40,
    ls_tc_wet_f500 = -0.05,
    ls_fall_tc_wet_f500 = -0.09,
    s1_vh_db_f500 = -13.5,
    gedi_rh50_mean = 10.0,
    gedi_rh98_mean = 20.0,
    gedi_cover_mean = 0.65,
    prism_vpdmax = 18.0,
    prism800_ppt = 550.0,
    prism800_tmean = 3.5,
    prism800_vpdmax = 16.5,
    naip_crown_contrast = 1.2,
    naip_ndvi_mean = 0.55,
    ls_spring_ndvi = c(NA_real_, 0.25, 0.30, NA_real_, 0.40),
    mtbs_years_since_fire = c(NA_real_, 4.0, NA_real_, 12.0, NA_real_)
  )

  tbl <- assemble_training_table(plots, list(covs), use_fia_plot_topo = FALSE)

  # Harmonized tree_height_m: treed FIA & NEON preserved, treeless FIA/AIM = 0, treed AIM = NA
  expect_equal(tbl$tree_height_m, c(18.5, 0.0, 0.0, NA_real_, 22.0))
  # Unburned MTBS NA becomes monotonic ceiling 100; spring snow-masked flag tracks NA
  expect_equal(tbl$mtbs_years_since_fire, c(100.0, 4.0, 100.0, 12.0, 100.0))
  expect_equal(tbl$ls_spring_snow_masked, c(1, 0, 0, 1, 0))
  # Causal post-disturbance mask nulls static GEDI on <= 4 yr burn (row 2) only
  expect_true(
    is.na(tbl$gedi_rh98_mean[[2]]) && is.na(tbl$gedi_rh98_x_cover[[2]])
  )
  expect_equal(tbl$gedi_rh98_mean[[1]], 20.0)
  expect_equal(tbl$gedi_rh98_mean[[4]], 20.0)

  # All 15 derived ecological features present and finite
  expect_true(all(ecological_feature_names() %in% names(tbl)))
  expect_equal(
    tbl$elev_lat_adj_m[[1]],
    3000 + 100 * (tbl$lat_deg[[1]] - 39.0),
    tolerance = 1e-6
  )
  expect_equal(tbl$climate_aridity[[1]], 30.0, tolerance = 1e-6)
  expect_equal(tbl$climate_hli_vpd[[1]], 14.0, tolerance = 1e-6)
  expect_equal(tbl$climate_snow_proxy[[1]], 1800.0, tolerance = 1e-6)
  expect_equal(tbl$climate_gdd_proxy[[1]], 3.0, tolerance = 1e-6)
  expect_equal(
    tbl$ls_d_tc_wet_sum_fall[[1]],
    tbl$ls_tc_wet[[1]] - tbl$ls_fall_tc_wet[[1]],
    tolerance = 1e-6
  )
  expect_equal(
    tbl$s1_vh_x_tcw[[1]],
    -14.0 * tbl$ls_tc_wet[[1]],
    tolerance = 1e-6
  )
})
