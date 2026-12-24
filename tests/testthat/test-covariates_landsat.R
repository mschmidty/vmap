test_that("compute_landsat_indices calculates NDVI, NBR, NDMI, and EVI accurately", {
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814365,
    ymin = 1924515,
    ymax = 1924665
  ))

  vals <- list(
    blue = 0.05,
    green = 0.08,
    red = 0.10,
    nir = 0.40,
    swir1 = 0.20,
    swir2 = 0.12
  )
  layers <- purrr::imap(vals, function(v, nm) {
    r <- terra::init(tpl, v)
    names(r) <- nm
    r
  })
  sr <- terra::rast(layers)

  out <- compute_landsat_indices(sr)

  expect_equal(
    names(out),
    c(
      "blue",
      "green",
      "red",
      "nir",
      "swir1",
      "swir2",
      "ndvi",
      "nbr",
      "ndmi",
      "evi"
    )
  )
  expect_true(assert_grid_aligned(out, tpl, check_extent = TRUE))

  v <- terra::values(out)[1, ]
  expect_equal(
    unname(v["ndvi"]),
    (0.40 - 0.10) / (0.40 + 0.10),
    tolerance = 1e-6
  )
  expect_equal(
    unname(v["nbr"]),
    (0.40 - 0.12) / (0.40 + 0.12),
    tolerance = 1e-6
  )
  expect_equal(
    unname(v["ndmi"]),
    (0.40 - 0.20) / (0.40 + 0.20),
    tolerance = 1e-6
  )
  expect_equal(
    unname(v["evi"]),
    2.5 * (0.40 - 0.10) / (0.40 + 6 * 0.10 - 7.5 * 0.05 + 1),
    tolerance = 1e-6
  )
})

test_that("extract_landsat_at_plots matches plot observation years with buffer", {
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  r_2024 <- c(terra::init(tpl, 0.2), terra::init(tpl, 0.6))
  names(r_2024) <- c("red", "nir")

  tif_path <- tempfile(fileext = ".tif")
  on.exit(unlink(tif_path), add = TRUE)
  terra::writeRaster(r_2024, tif_path, overwrite = TRUE)

  plots <- sf::st_sf(
    source = c("blm_aim", "blm_aim"),
    source_plot_id = c("PK1", "PK2"),
    obs_year = c(2024L, 2022L),
    geometry = sf::st_sfc(
      sf::st_point(c(-814365, 1924665)),
      sf::st_point(c(-814365, 1924665)),
      crs = "EPSG:5070"
    )
  )

  ex <- extract_landsat_at_plots(
    plots,
    composite_paths = c("2024" = tif_path),
    buffer_m = 30
  )

  expect_equal(nrow(ex), 1L)
  expect_equal(ex$source_plot_id, "PK1")
  expect_equal(ex$ls_red, 0.2, tolerance = 1e-6)
  expect_equal(ex$ls_nir, 0.6, tolerance = 1e-6)
})
