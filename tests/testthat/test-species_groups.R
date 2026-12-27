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

test_that("assign_tree_species_groups matches binomial scientific names and fetch_lfrdb_plots filters cleanly", {
  defs <- load_tree_species_groups(
    testthat::test_path("..", "..", "config", "tree_species_groups.yml")
  )

  # Tier 1.5 binomial matching (e.g. LFRDB codes that differ from USDA PLANTS)
  sp_sci <- tibble::tibble(
    species_code = c("0122", "0093"),
    scientific_name = c("PINUS PONDEROSA VAR. SCOPULORUM", "Picea engelmannii"),
    presence = 1L,
    cover_pct = c(40, 25),
    basal_area_m2_ha = NA_real_
  )
  mapped <- assign_tree_species_groups(sp_sci, defs)
  expect_equal(mapped$group_id, c("ponderosa_jeffrey_pine", "engelmann_spruce"))

  # Synthetic LFRDB CSV fixture testing 1e18 rescaling, MTBS burn filter, and JUCO6 exclusion
  tmp_dir <- tempfile("lfrdb_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  pl_df <- data.frame(
    event_id = c("E1", "E2"),
    obs_year = c(2004L, 2004L),
    obs_month = c(7L, 7L),
    obs_day = c(15L, 15L),
    agency = c("NPS", "USFS"),
    lat = c(40.05, 40.06),
    lon = c(-105.58, -105.59),
    cover_tree_pct = c(45, 50),
    stringsAsFactors = FALSE
  )
  sp_df <- data.frame(
    event_id = c("E1", "E1", "E1", "E2", "E2"),
    species_code = c("0093", "JUCO6", "ARTR2", "0122", "ARTR2"),
    scientific_name = c(
      "Picea engelmannii",
      "Juniperus communis",
      "Artemisia tridentata",
      "Pinus ponderosa",
      "Artemisia tridentata"
    ),
    lifeform = c("T", "S", "S", "T", "S"),
    cover_pct = c(40, 5e17, 10, 50, 15),
    stringsAsFactors = FALSE
  )
  gz1 <- gzfile(file.path(tmp_dir, "sr_lfrdb_plots_raw.csv.gz"), "wt")
  utils::write.csv(pl_df, gz1, row.names = FALSE)
  close(gz1)
  gz2 <- gzfile(file.path(tmp_dir, "sr_lfrdb_species_raw.csv.gz"), "wt")
  utils::write.csv(sp_df, gz2, row.names = FALSE)
  close(gz2)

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

  # Burn polygon covers E2 in 2018 (> 2004 survey), leaves E1 unburned
  mtbs <- sf::st_sf(
    fire_year = 2018L,
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(
        c(-105.60, 40.055),
        c(-105.585, 40.055),
        c(-105.585, 40.065),
        c(-105.60, 40.065),
        c(-105.60, 40.055)
      ))),
      crs = 4326
    )
  ) |>
    sf::st_transform("EPSG:5070")

  res <- fetch_lfrdb_plots(
    aoi = aoi,
    mtbs_perims = mtbs,
    group_defs = defs,
    raw_dir = tmp_dir
  )
  expect_equal(nrow(res$plots), 1L)
  expect_equal(res$plots$source_plot_id, "E1")
  expect_equal(res$plots$obs_year, 2022L)
  expect_true(is.na(res$plots$cover_tree_pct))
  expect_true(is.na(res$plots$canopy_height_m))
  expect_equal(nrow(res$species), 1L)
  expect_equal(res$species$scientific_name, "Picea engelmannii")
})
