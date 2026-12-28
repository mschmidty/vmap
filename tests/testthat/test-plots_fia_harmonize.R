test_that("extract_fia_sqlite converts heights and basal area accurately", {
  db_path <- tempfile(fileext = ".db")
  on.exit(unlink(db_path), add = TRUE)

  con <- DBI::dbConnect(RSQLite::SQLite(), db_path)
  DBI::dbWriteTable(
    con,
    "PLOT",
    data.frame(
      CN = c("101", "102", "103"),
      STATECD = c(8L, 8L, 8L),
      UNITCD = c(1L, 1L, 1L),
      COUNTYCD = c(13L, 13L, 13L),
      PLOT = c(500L, 501L, 502L),
      MEASYEAR = c(2022L, 2022L, 2022L),
      MEASMON = c(7L, 8L, 7L),
      MEASDAY = c(10L, 12L, 14L),
      PLOT_STATUS_CD = c(1L, 2L, 1L),
      LAT = c(40.05, 40.06, 40.04),
      LON = c(-105.58, -105.57, -105.56),
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "COND",
    data.frame(
      PLT_CN = c("101", "101", "102", "103"),
      COND_STATUS_CD = c(1L, 2L, 2L, 1L),
      CONDPROP_UNADJ = c(0.6, 0.4, 1.0, 1.0),
      LIVE_CANOPY_CVR_PCT = c(50.0, NA_real_, NA_real_, 20.0),
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "TREE",
    data.frame(
      PLT_CN = c("101", "101", "101"),
      SPCD = c(93L, 93L, 19L),
      STATUSCD = c(1L, 2L, 1L), # STATUSCD 2 is dead -> excluded
      HT = c(60.0, 90.0, 50.0), # feet
      DIA = c(10.0, 12.0, 8.0), # inches
      TPA_UNADJ = c(6.018046, 6.018046, 6.018046),
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "SEEDLING",
    data.frame(
      PLT_CN = c("103", "103"),
      SPCD = c(19L, 93L),
      TPA_UNADJ = c(300.0, 100.0),
      stringsAsFactors = FALSE
    )
  )
  DBI::dbWriteTable(
    con,
    "REF_SPECIES",
    data.frame(
      SPCD = c(93L, 19L),
      SPECIES_SYMBOL = c("PIEN", "ABLA"),
      GENUS = c("Picea", "Abies"),
      SPECIES = c("engelmannii", "lasiocarpa"),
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

  expect_equal(nrow(res$plots), 3L)
  expect_equal(sf::st_crs(res$plots), sf::st_crs("EPSG:5070"))
  expect_true(all(res$plots$coord_precision == "fuzzed"))

  p1 <- res$plots[res$plots$source_plot_id == "101", ]
  p2 <- res$plots[res$plots$source_plot_id == "102", ]

  # Condition-weighted canopy cover: (50*0.6 + 0*0.4) / 1.0 = 30%
  expect_equal(p1$cover_tree_pct, 30.0)
  expect_equal(p2$cover_tree_pct, 0.0)

  # Height 95th percentile of live trees (50 ft, 60 ft) = 59.5 ft -> m
  expect_equal(p1$canopy_height_m, 59.5 * 0.3048, tolerance = 1e-6)
  expect_true(is.na(p2$canopy_height_m))

  # Basal area ft2/ac -> m2/ha for live PIEN (SPCD 93, DIA 10, TPA 6.018046)
  pien <- res$species[
    res$species$source_plot_id == "101" & res$species$species_code == "PIEN",
  ]
  expected_ba <- 0.005454154 * (10^2) * 6.018046 * 0.229568
  expect_equal(pien$basal_area_m2_ha, expected_ba, tolerance = 1e-6)
  expect_equal(pien$scientific_name, "Picea engelmannii")

  # Regenerating plot 103 (>=10% cover, 0 TREE BA) gets SEEDLING rows with BA=0 and relative stem %
  s103 <- res$species[res$species$source_plot_id == "103", ]
  expect_equal(nrow(s103), 2L)
  expect_true(all(s103$basal_area_m2_ha == 0.0))
  expect_equal(s103$cover_pct[s103$species_code == "ABLA"], 75.0)
  expect_equal(s103$cover_pct[s103$species_code == "PIEN"], 25.0)
})

test_that("harmonize_plots joins ecoregion strata and links species tables", {
  aoi <- sf::st_sf(
    ecoregion_l3_code = "21",
    ecoregion_l3 = "Southern Rockies",
    geometry = sf::st_sfc(
      sf::st_polygon(list(rbind(
        c(-814515, 1924515),
        c(-805515, 1924515),
        c(-805515, 1933515),
        c(-814515, 1933515),
        c(-814515, 1924515)
      ))),
      crs = "EPSG:5070"
    )
  )

  p_aim <- sf::st_sf(
    plot_id = "blm_aim:P1",
    source = "blm_aim",
    source_plot_id = "PK1",
    obs_date = as.Date("2024-07-01"),
    obs_year = 2024L,
    coord_precision = "exact",
    canopy_cover_pct = 101.2,
    canopy_height_m = 1.5,
    cover_tree_pct = 5.0,
    cover_shrub_pct = 40.0,
    cover_peren_grass_pct = 20.0,
    cover_ann_grass_pct = 0.0,
    cover_forb_pct = 10.0,
    cover_bare_soil_pct = 15.0,
    geometry = sf::st_sfc(sf::st_point(c(-810000, 1929000)), crs = "EPSG:5070")
  )

  sp_aim <- tibble::tibble(
    source = c("blm_aim", "blm_aim"),
    source_plot_id = c("PK1", "ORPHAN"),
    species_code = c("ARTR2", "BRTE"),
    scientific_name = c("Artemisia tridentata", "Bromus tectorum"),
    presence = c(1L, 1L),
    cover_pct = c(35.0, 5.0),
    basal_area_m2_ha = c(NA_real_, NA_real_)
  )

  h <- harmonize_plots(list(p_aim), list(sp_aim), aoi)

  expect_equal(nrow(h$plots), 1L)
  expect_equal(h$plots$ecoregion_l3, "Southern Rockies")
  expect_true(h$plots$in_pilot_aoi[[1]])
  expect_equal(h$plots$canopy_cover_pct, 100.0)
  expect_equal(nrow(h$species), 1L)
  expect_equal(h$species$plot_id, "blm_aim:P1")
  expect_equal(h$species$obs_year, 2024L)

  # Buffer plot outside pilot AOI gets real EPA L3 stratum from ecoregions_sf while in_pilot_aoi == FALSE
  buf_eco <- sf::st_sf(
    ecoregion_l3_code = c("21", "20"),
    ecoregion_l3 = c("Southern Rockies", "Colorado Plateaus"),
    geometry = sf::st_sfc(
      sf::st_geometry(aoi)[[1]],
      sf::st_polygon(list(rbind(
        c(-825000, 1924515),
        c(-814515, 1924515),
        c(-814515, 1933515),
        c(-825000, 1933515),
        c(-825000, 1924515)
      ))),
      crs = "EPSG:5070"
    )
  )
  p_buf <- p_aim
  p_buf$plot_id <- "blm_aim:P2"
  p_buf$source_plot_id <- "PK2"
  sf::st_geometry(p_buf) <- sf::st_sfc(
    sf::st_point(c(-820000, 1929000)),
    crs = "EPSG:5070"
  )
  h2 <- harmonize_plots(
    list(dplyr::bind_rows(p_aim, p_buf)),
    list(sp_aim),
    aoi,
    ecoregions_sf = buf_eco
  )
  expect_equal(h2$plots$in_pilot_aoi, c(TRUE, FALSE))
  expect_equal(
    h2$plots$ecoregion_l3,
    c("Southern Rockies", "Colorado Plateaus")
  )
})
