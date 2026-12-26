test_that("assign_tree_species_groups maps codes, varieties, genera, FIA groups, and excludes non-trees", {
  defs <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "tree_species_groups.yml")
  )

  sp <- tibble::tibble(
    plot_id = paste0("p:", 1:7),
    source = c("fia", "fia", "blm_aim", "blm_aim", "fia", "fia", "blm_aim"),
    source_plot_id = paste0("sp:", 1:7),
    obs_year = 2023L,
    species_code = c(
      "ABLA",
      "ABLAA",
      "PIED",
      "ARTR2",
      "UNKN1",
      "UNKN2",
      "BRTE"
    ),
    scientific_name = c(
      "Abies lasiocarpa",
      "Abies lasiocarpa",
      "Pinus edulis",
      "Artemisia tridentata",
      "Juniperus mystery",
      "Mystery hardwood",
      "Bromus tectorum"
    ),
    presence = 1L,
    cover_pct = c(NA, NA, 15, 30, NA, NA, 20),
    basal_area_m2_ha = c(5, 4, NA, NA, 3, 2, NA),
    fia_w_spgrpcd = c(
      12L,
      12L,
      NA_integer_,
      NA_integer_,
      NA_integer_,
      47L,
      NA_integer_
    )
  )

  out <- assign_tree_species_groups(sp, defs)

  expect_equal(out$group_id[1:2], c("subalpine_fir", "subalpine_fir"))
  expect_equal(out$group_id[[3]], "pinyon_pine")
  expect_true(is.na(out$group_id[[4]]))
  expect_equal(out$group_id[[5]], "juniper")
  expect_equal(out$group_id[[6]], "other_western_hardwood")
  expect_true(is.na(out$group_id[[7]]))
})

test_that("build_tree_group_targets handles AIM LPI non-hits, zero-tree plots, and rare rollup", {
  defs <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "tree_species_groups.yml")
  )

  # 4 FIA plots (2 PIEN, 1 rare PICO + PIEN, 1 treeless) + 2 AIM plots (1 treed with PIED, 1 treeless)
  plots_sf <- tibble::tibble(
    plot_id = c("fia:1", "fia:2", "fia:3", "fia:4", "aim:1", "aim:2"),
    source = c("fia", "fia", "fia", "fia", "blm_aim", "blm_aim"),
    source_plot_id = c("f1", "f2", "f3", "f4", "a1", "a2"),
    obs_year = 2023L,
    owngrpcd = c(10L, 20L, 30L, 40L, NA_integer_, NA_integer_),
    cover_tree_pct = c(55, 40, 35, 0, 20, 0),
    x = seq(-814000, -809000, length.out = 6),
    y = rep(1928000, 6)
  ) |>
    sf::st_as_sf(coords = c("x", "y"), crs = "EPSG:5070")

  # Ownership filter excludes private FIA (fia:4, owngrpcd = 40) while retaining AIM
  pub_plots <- filter_fia_ownership(plots_sf, c(10L, 20L, 30L))
  expect_equal(nrow(pub_plots), 5L)
  expect_false("fia:4" %in% pub_plots$plot_id)

  sp <- tibble::tibble(
    plot_id = c("fia:1", "fia:2", "fia:3", "fia:3", "aim:1", "aim:2"),
    source = c("fia", "fia", "fia", "fia", "blm_aim", "blm_aim"),
    source_plot_id = c("f1", "f2", "f3", "f3", "a1", "a2"),
    obs_year = 2023L,
    species_code = c("PIEN", "PIEN", "PIEN", "PICO", "PIED", "ARTR2"),
    scientific_name = c(
      "Picea engelmannii",
      "Picea engelmannii",
      "Picea engelmannii",
      "Pinus contorta",
      "Pinus edulis",
      "Artemisia tridentata"
    ),
    presence = 1L,
    cover_pct = c(NA, NA, NA, NA, 15, 35),
    basal_area_m2_ha = c(12.0, 8.0, 6.0, 2.0, NA_real_, NA_real_),
    fia_w_spgrpcd = c(18L, 18L, 18L, 21L, NA_integer_, NA_integer_)
  )

  # Require >= 2 presence & >= 2 BA plots -> engelmann_spruce survives, lodgepole_pine rolls up
  res <- build_tree_group_targets(
    plots_sf,
    sp,
    defs,
    min_plots_presence = 2L,
    min_plots_ba = 2L,
    aim_treed_nonhit_as_na = TRUE
  )

  expect_equal(res$active_groups$group_id, "engelmann_spruce")
  expect_true("lodgepole_pine" %in% res$rolled_up_groups)

  pt <- res$plot_targets
  # FIA zero-tree plot f4 has pres = 0, ba = 0, dominant = non_forest
  f4 <- pt[pt$source_plot_id == "f4", ]
  expect_equal(f4$pres_engelmann_spruce, 0L)
  expect_equal(f4$ba_engelmann_spruce, 0.0)
  expect_equal(f4$dominant_tree_group, "non_forest")

  # Treed AIM plot a1 (non-hit for engelmann_spruce) has NA presence & NA BA
  a1 <- pt[pt$source_plot_id == "a1", ]
  expect_true(is.na(a1$pres_engelmann_spruce))
  expect_true(is.na(a1$ba_engelmann_spruce))

  # Treeless AIM plot a2 has 0 presence, NA BA, dominant = non_forest
  a2 <- pt[pt$source_plot_id == "a2", ]
  expect_equal(a2$pres_engelmann_spruce, 0L)
  expect_true(is.na(a2$ba_engelmann_spruce))
  expect_equal(a2$dominant_tree_group, "non_forest")

  # Riparian AIM excludes narrow-belt BA spikes from total_tree_ba_m2_ha
  # while retaining treeless riparian meadows as non_forest / 0 presence
  rip_sf <- tibble::tibble(
    plot_id = c("rip:1", "rip:2"),
    source = c("blm_riparian", "blm_riparian"),
    source_plot_id = c("r1", "r2"),
    obs_year = 2023L,
    owngrpcd = c(NA_integer_, NA_integer_),
    cover_tree_pct = c(25, 0),
    plot_total_tree_ba_m2_ha = c(85.0, 0.0),
    x = c(-808000, -807000),
    y = c(1928000, 1928000)
  ) |>
    sf::st_as_sf(coords = c("x", "y"), crs = "EPSG:5070")

  res_rip <- build_tree_group_targets(
    dplyr::bind_rows(plots_sf, rip_sf),
    sp,
    defs,
    min_plots_presence = 2L,
    min_plots_ba = 2L,
    aim_treed_nonhit_as_na = TRUE
  )
  pt_r <- res_rip$plot_targets
  r1 <- pt_r[pt_r$source_plot_id == "r1", ]
  r2 <- pt_r[pt_r$source_plot_id == "r2", ]
  expect_true(is.na(r1$total_tree_ba_m2_ha))
  expect_true(is.na(r1$pres_engelmann_spruce))
  expect_true(is.na(r2$total_tree_ba_m2_ha))
  expect_equal(r2$pres_engelmann_spruce, 0L)
  expect_equal(r2$dominant_tree_group, "non_forest")
})

test_that("extract_fia_sqlite extracts owngrpcd, published topography, and W_SPGRPCD", {
  db_path <- tempfile(fileext = ".db")
  on.exit(unlink(db_path), add = TRUE)

  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  DBI::dbWriteTable(
    con,
    "PLOT",
    data.frame(
      CN = c("201"),
      STATECD = 8L,
      UNITCD = 1L,
      COUNTYCD = 13L,
      PLOT = 900L,
      MEASYEAR = 2023L,
      MEASMON = 7L,
      MEASDAY = 15L,
      PLOT_STATUS_CD = 1L,
      ELEV = 10000.0, # ft -> 3048 m
      LAT = 40.05,
      LON = -105.58,
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "COND",
    data.frame(
      PLT_CN = "201",
      COND_STATUS_CD = 1L,
      CONDPROP_UNADJ = 1.0,
      LIVE_CANOPY_CVR_PCT = 60.0,
      OWNGRPCD = 10L,
      SLOPE = 100.0, # 100% slope = 45 degrees
      ASPECT = 180.0, # due south: northness = -1, eastness = 0
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "TREE",
    data.frame(
      PLT_CN = "201",
      SPCD = 93L,
      STATUSCD = 1L,
      HT = 50.0,
      DIA = 10.0,
      TPA_UNADJ = 6.018046,
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "REF_SPECIES",
    data.frame(
      SPCD = 93L,
      SPECIES_SYMBOL = "PIEN",
      GENUS = "Picea",
      SPECIES = "engelmannii",
      W_SPGRPCD = 18L,
      stringsAsFactors = FALSE
    )
  )
  DBI::dbDisconnect(con)

  aoi <- sf::st_sf(
    ecoregion_l3_code = "21",
    ecoregion_l3 = "Southern Rockies",
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(
        c(-106.0, 39.5),
        c(-105.0, 39.5),
        c(-105.0, 40.5),
        c(-106.0, 40.5),
        c(-106.0, 39.5)
      ))),
      crs = 4326
    )
  ) |>
    sf::st_transform("EPSG:5070")

  res <- extract_fia_sqlite(db_path, aoi, min_year = 2010L)

  expect_equal(res$plots$owngrpcd, 10L)
  expect_equal(res$plots$plot_elev_m, 3048.0, tolerance = 1e-6)
  expect_equal(res$plots$plot_slope_deg, 45.0, tolerance = 1e-6)
  expect_equal(res$plots$plot_northness, -1.0, tolerance = 1e-6)
  expect_equal(res$plots$plot_eastness, 0.0, tolerance = 1e-6)
  expect_equal(res$species$fia_w_spgrpcd, 18L)
})
