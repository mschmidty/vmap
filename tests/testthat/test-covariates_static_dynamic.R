test_that("compute_topo_derivatives produces expected slope, aspect, and TPI", {
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))

  # Plane sloping upward strictly toward the south (faces north -> northness = +1)
  coords <- terra::crds(tpl, df = TRUE)
  dem <- tpl
  terra::values(dem) <- 2000 - (coords$y - min(coords$y)) * 0.1

  topo <- compute_topo_derivatives(dem)
  expect_equal(
    names(topo),
    c("elev_m", "slope_deg", "northness", "eastness", "tpi_m", "hli")
  )
  expect_true(assert_grid_aligned(topo, tpl, check_extent = TRUE))

  center_vals <- terra::values(topo)[terra::cellFromRowCol(topo, 5, 5), ]
  expected_slope <- atan(0.1) * 180 / pi
  expect_equal(
    unname(center_vals["slope_deg"]),
    expected_slope,
    tolerance = 1e-3
  )
  expect_equal(unname(center_vals["northness"]), 1.0, tolerance = 1e-3)
  expect_equal(unname(center_vals["eastness"]), 0.0, tolerance = 1e-3)
  expect_equal(unname(center_vals["tpi_m"]), 0.0, tolerance = 1e-3)
  expect_gt(unname(center_vals["hli"]), 0.1)
  expect_lt(unname(center_vals["hli"]), 1.5)
})

test_that("compute_heat_load_index ranks S/SW slopes warmest and N/NE coolest", {
  hli_sw <- compute_heat_load_index(40, 25, 225)
  hli_s <- compute_heat_load_index(40, 25, 180)
  hli_flat <- compute_heat_load_index(40, 0, 0)
  hli_n <- compute_heat_load_index(40, 25, 0)
  hli_ne <- compute_heat_load_index(40, 25, 45)

  expect_gt(hli_sw, hli_flat)
  expect_gt(hli_s, hli_flat)
  expect_gt(hli_flat, hli_n)
  expect_gt(hli_n, hli_ne)
  # 0 deg and 360 deg wrap smoothly
  expect_equal(
    compute_heat_load_index(40, 25, 0),
    compute_heat_load_index(40, 25, 360),
    tolerance = 1e-10
  )
})

test_that("scale_soilgrids_prop converts native SoilGrids integer units accurately", {
  expect_equal(scale_soilgrids_prop(c(250, 400), "clay"), c(25, 40))
  expect_equal(scale_soilgrids_prop(68, "phh2o"), 6.8)
  expect_equal(scale_soilgrids_prop(135, "bdod"), 1.35)
  expect_equal(scale_soilgrids_prop(120, "soc"), 12.0)
})

test_that("extract_mtbs_at_plots prevents future-fire leakage and computes years since fire", {
  poly <- sf::st_polygon(list(rbind(
    c(-814515, 1924515),
    c(-810015, 1924515),
    c(-810015, 1929015),
    c(-814515, 1929015),
    c(-814515, 1924515)
  )))

  perims <- sf::st_sf(
    event_id = c("FIRE_2012", "FIRE_2023"),
    fire_year = c(2012L, 2023L),
    incid_type = c("Wildfire", "Wildfire"),
    burn_acres = c(5000, 8000),
    geometry = sf::st_sfc(poly, poly, crs = "EPSG:5070")
  )

  # P1 visited in 2020 (sees only 2012 fire, NOT 2023!); P2 in 2024 (sees both); P3 outside
  plots <- sf::st_sf(
    source = c("blm_aim", "blm_aim", "blm_aim"),
    source_plot_id = c("P1", "P2", "P3"),
    obs_year = c(2020L, 2024L, 2024L),
    geometry = sf::st_sfc(
      sf::st_point(c(-812000, 1926000)),
      sf::st_point(c(-812000, 1926000)),
      sf::st_point(c(-806000, 1932000)),
      crs = "EPSG:5070"
    )
  )

  out <- extract_mtbs_at_plots(plots, perims)

  p1 <- out[out$source_plot_id == "P1", ]
  p2 <- out[out$source_plot_id == "P2", ]
  p3 <- out[out$source_plot_id == "P3", ]

  expect_equal(p1$mtbs_n_fires_prior, 1L)
  expect_equal(p1$mtbs_years_since_fire, 8)
  expect_equal(p1$mtbs_burned_10yr, 1L)

  expect_equal(p2$mtbs_n_fires_prior, 2L)
  expect_equal(p2$mtbs_years_since_fire, 1)
  expect_equal(p2$mtbs_burned_10yr, 1L)

  expect_equal(p3$mtbs_burned_ever, 0L)
  expect_equal(p3$mtbs_n_fires_prior, 0L)
  expect_true(is.na(p3$mtbs_years_since_fire))
})
