test_that("parse_aim_plots converts TerrADat units and builds plot_id", {
  raw <- data.frame(
    PrimaryKey = c("PK1", "PK2"),
    PlotKey = c("PLOT_A", NA_character_),
    PlotID = c("A", "PLOT_B"),
    DateVisited = c(1727352000000, 1690848000000),
    TotalFoliarCover = c(55.5, 22.0),
    BareSoilCover = c(10.0, 45.0),
    FH_TreeCover = c(20.0, 0.0),
    AH_ShrubCover = c(30.0, 15.0),
    AH_PerenGrassCover = c(12.5, 8.0),
    AH_AnnGrassCover = c(2.0, 5.0),
    AH_ForbCover = c(7.0, 3.0),
    Hgt_Woody_Avg = c(240.0, NA_real_),
    Hgt_Herbaceous_Avg = c(25.0, 30.0),
    stringsAsFactors = FALSE
  )

  out <- parse_aim_plots(raw)

  expect_equal(out$plot_id, c("blm_aim:PLOT_A", "blm_aim:PLOT_B"))
  expect_equal(out$obs_year, c(2024L, 2023L))
  expect_equal(out$coord_precision, c("exact", "exact"))
  expect_equal(out$canopy_cover_pct, c(55.5, 22.0))
  # cm -> m conversion; falls back to herbaceous height when woody is NA
  expect_equal(out$canopy_height_m, c(2.4, 0.3))
  expect_equal(out$cover_tree_pct, c(20.0, 0.0))
  expect_equal(out$cover_shrub_pct, c(30.0, 15.0))
})

test_that("summarize_neon_woody computes height and species basal area in m2/ha", {
  per_plot <- data.frame(
    plotID = "NIWO_001",
    date = "2023-08-15",
    decimalLatitude = 40.05,
    decimalLongitude = -105.58,
    totalSampledAreaTrees = 400, # 0.04 ha
    stringsAsFactors = FALSE
  )

  # Two live trees of DBH 20 cm (each ba = pi * 0.1^2) + one dead tree (ignored)
  apparent <- data.frame(
    plotID = c("NIWO_001", "NIWO_001", "NIWO_001"),
    date = c("2023-08-15", "2023-08-15", "2023-08-15"),
    individualID = c("IND1", "IND2", "IND3"),
    plantStatus = c("Live", "Live, disease damaged", "Standing dead"),
    stemDiameter = c(20.0, 20.0, 30.0),
    height = c(10.0, 20.0, 25.0),
    stringsAsFactors = FALSE
  )

  mapping <- data.frame(
    individualID = c("IND1", "IND2", "IND3"),
    taxonID = c("PIEN", "PIEN", "ABLA"),
    scientificName = c(
      "Picea engelmannii",
      "Picea engelmannii",
      "Abies lasiocarpa"
    ),
    stringsAsFactors = FALSE
  )

  res <- summarize_neon_woody(apparent, per_plot, mapping)

  expect_equal(nrow(res$plots), 1L)
  expect_equal(res$plots$plot_id, "neon:NIWO_001")
  expect_equal(res$plots$obs_year, 2023L)
  expect_equal(res$plots$canopy_height_m, 19.5)

  expected_ba <- (2 * pi * (20 / 200)^2) / 0.04
  expect_equal(nrow(res$species), 1L)
  expect_equal(res$species$species_code, "PIEN")
  expect_equal(res$species$basal_area_m2_ha, expected_ba, tolerance = 1e-6)
})

test_that("fetch_neon_plots returns empty schema gracefully when NEON_TOKEN unset", {
  aoi <- sf::st_sf(
    ecoregion_l3_code = "21",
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

  expect_message(
    res <- fetch_neon_plots("NIWO", aoi, token = ""),
    "NEON_TOKEN not set"
  )
  expect_equal(nrow(res$plots), 0L)
  expect_equal(nrow(res$species), 0L)
  expect_equal(sf::st_crs(res$plots), sf::st_crs("EPSG:5070"))
})

test_that("summarize_neon_cover aggregates functional groups, bare soil, and merges with woody", {
  div <- data.frame(
    plotID = rep("NIWO_001", 6L),
    subplotID = c("31_1_1", "31_1_1", "31_1_1", "31_1_1", "32_1_1", "32_1_1"),
    endDate = rep("2023-08-15", 6L),
    boutNumber = rep(1L, 6L),
    decimalLatitude = rep(40.05, 6L),
    decimalLongitude = rep(-105.58, 6L),
    divDataType = c(
      "plantSpecies",
      "plantSpecies",
      "plantSpecies",
      "otherVariables",
      "plantSpecies",
      "otherVariables"
    ),
    taxonID = c("ARTR2", "BRTE", "FEID", "", "ACHIL", ""),
    scientificName = c(
      "Artemisia tridentata",
      "Bromus tectorum",
      "Festuca idahoensis",
      "",
      "Achillea millefolium",
      ""
    ),
    family = c("Asteraceae", "Poaceae", "Poaceae", "", "Asteraceae", ""),
    otherVariables = c("", "", "", "soil", "", "soil"),
    percentCover = c(30, 10, 20, 15, 25, 5),
    stringsAsFactors = FALSE
  )
  traits <- tibble::tibble(
    species_code = c("ARTR2", "BRTE", "FEID", "ACHIL"),
    growth_habit_sub = c("Shrub", "Graminoid", "Graminoid", "Forb"),
    duration = c("Perennial", "Annual", "Perennial", "Perennial")
  )
  res <- summarize_neon_cover(div, trait_lookup = traits)
  expect_equal(nrow(res$plots), 1L)
  expect_equal(res$plots$plot_id, "neon:NIWO_001")
  expect_equal(res$plots$cover_shrub_pct, 15)
  expect_equal(res$plots$cover_ann_grass_pct, 5)
  expect_equal(res$plots$cover_peren_grass_pct, 10)
  expect_equal(res$plots$cover_forb_pct, 12.5)
  expect_equal(res$plots$cover_bare_soil_pct, 10)
  expect_equal(nrow(res$species), 4L)

  cov_sf <- sf::st_as_sf(res$plots, coords = c(".lon", ".lat"), crs = 4326) |>
    sf::st_transform("EPSG:5070")
  woody_sf <- cov_sf
  woody_sf$canopy_height_m <- 14.5
  woody_sf$cover_shrub_pct <- NA_real_
  woody_sf$cover_peren_grass_pct <- NA_real_
  woody_sf$cover_ann_grass_pct <- NA_real_
  woody_sf$cover_forb_pct <- NA_real_
  woody_sf$cover_bare_soil_pct <- NA_real_

  merged <- merge_neon_woody_and_cover(
    list(
      plots = woody_sf,
      species = tibble::tibble(
        source = "neon",
        source_plot_id = "NIWO_001_2023",
        species_code = "PIEN",
        scientific_name = "Picea engelmannii",
        presence = 1L,
        cover_pct = NA_real_,
        basal_area_m2_ha = 22.0
      )
    ),
    list(plots = cov_sf, species = res$species)
  )
  expect_equal(nrow(merged$plots), 1L)
  expect_equal(merged$plots$canopy_height_m, 14.5)
  expect_equal(merged$plots$cover_shrub_pct, 15)
  expect_equal(nrow(merged$species), 5L)
})
