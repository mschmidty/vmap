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
