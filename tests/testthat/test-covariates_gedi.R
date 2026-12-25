test_that("extract_gedi_at_plots and build_gedi_tile_raster align and extract all 11 bands", {
  tmp_dir <- tempfile("vmap_gedi_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  # Build synthetic 11-band 500 m EPSG:5070 regional GEDI COG
  r_reg <- terra::rast(
    xmin = -816000,
    xmax = -804000,
    ymin = 1923000,
    ymax = 1935000,
    resolution = 500,
    crs = "EPSG:5070",
    nlyrs = length(gedi_feature_names())
  )
  names(r_reg) <- gedi_feature_names()
  vals <- matrix(
    rep(
      c(18, 24, 4, 14, 9, 4, 0.6, 2.2, 2.5, 110, 12),
      each = terra::ncell(r_reg)
    ),
    ncol = length(gedi_feature_names())
  )
  terra::values(r_reg) <- vals
  reg_path <- file.path(tmp_dir, "gedi_reg.tif")
  write_zstd_cog(r_reg, reg_path)

  plots <- sf::st_sf(
    source = c("fia", "blm_aim"),
    source_plot_id = c("F1", "A1"),
    obs_year = c(2023L, 2024L),
    geometry = sf::st_sfc(
      sf::st_point(c(-810000, 1929000)),
      sf::st_point(c(-808000, 1928000)),
      crs = "EPSG:5070"
    )
  )

  ex <- extract_gedi_at_plots(plots, reg_path)
  expect_equal(nrow(ex), 2L)
  expect_true(all(gedi_feature_names() %in% names(ex)))
  expect_equal(ex$gedi_rh98_mean, c(18, 18), tolerance = 1e-4)
  expect_equal(ex$gedi_agbd_mean, c(110, 110), tolerance = 1e-4)

  # Warp onto aligned 30 m tile template
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -813915,
    ymin = 1924515,
    ymax = 1925115
  ))
  tile_path <- build_gedi_tile_raster(
    tpl,
    reg_path,
    file.path(tmp_dir, "gedi_tile.tif")
  )
  r_tile <- terra::rast(tile_path)
  expect_true(assert_grid_aligned(r_tile, tpl, check_extent = TRUE))
  expect_equal(names(r_tile), gedi_feature_names())
  expect_equal(
    mean(terra::values(r_tile[["gedi_rh98_p90"]]), na.rm = TRUE),
    24,
    tolerance = 1e-3
  )
})
