test_that("compute_tile_focal_rasters produces all 30 aligned focal layers matching circular buffers", {
  # 60 x 60 px at 30 m = 1.8 km x 1.8 km (fits full 500 m circular focal kernel)
  tpl <- make_template_grid(c(
    xmin = -814515,
    xmax = -812715,
    ymin = 1924515,
    ymax = 1926315
  ))
  coords <- terra::crds(tpl, df = TRUE)
  nx <- (coords$x - min(coords$x)) / diff(range(coords$x))
  ny <- (coords$y - min(coords$y)) / diff(range(coords$y))

  mk <- function(vals, nm) {
    r <- terra::rast(tpl)
    terra::values(r) <- vals
    names(r) <- nm
    r
  }

  r_stack <- c(
    mk(rep(0.04, length(nx)), "ls_blue"),
    mk(rep(0.06, length(nx)), "ls_green"),
    mk(0.05 + 0.04 * nx, "ls_red"),
    mk(0.25 + 0.20 * ny, "ls_nir"),
    mk(rep(0.16, length(nx)), "ls_swir1"),
    mk(0.08 + 0.04 * nx, "ls_swir2"),
    mk(0.2 + 0.6 * ny, "ls_ndvi"),
    mk(0.1 + 0.5 * ny, "ls_nbr"),
    mk(0.05 + 0.3 * ny, "ls_ndmi"),
    mk(rep(0.05, length(nx)), "ls_fall_blue"),
    mk(rep(0.07, length(nx)), "ls_fall_green"),
    mk(rep(0.08, length(nx)), "ls_fall_red"),
    mk(0.18 + 0.12 * ny, "ls_fall_nir"),
    mk(rep(0.20, length(nx)), "ls_fall_swir1"),
    mk(rep(0.12, length(nx)), "ls_fall_swir2"),
    mk(0.15 + 0.35 * ny, "ls_fall_ndvi"),
    mk(-16 + 4 * ny, "s1_vh_db"),
    mk(-10 + 3 * ny, "s1_vv_db"),
    mk(0.3 + 0.2 * ny, "s1_rvi"),
    mk(2500 + 400 * nx + 200 * ny, "elev_m"),
    mk(5 + 15 * nx, "slope_deg"),
    mk(0.5 + 0.3 * ny, "hli")
  )

  r_foc <- compute_tile_focal_rasters(r_stack)
  expect_true(inherits(r_foc, "SpatRaster"))
  expect_true(assert_grid_aligned(r_foc, tpl, check_extent = TRUE))
  expect_setequal(names(r_foc), focal_feature_names())

  # Center pixel: compare 500 m circular focal mean/SD against exactextractr at 60 m
  ctr <- sf::st_sfc(
    sf::st_point(c(mean(range(coords$x)), mean(range(coords$y)))),
    crs = "EPSG:5070"
  )
  buf500 <- sf::st_buffer(ctr, dist = 500)
  ndvi_60 <- terra::aggregate(r_stack[["ls_ndvi"]], fact = 2L, fun = "mean")
  ref <- exactextractr::exact_extract(
    ndvi_60,
    buf500,
    fun = c("mean", "stdev"),
    progress = FALSE
  )
  got_mean <- terra::extract(
    r_foc[["ls_ndvi_f500"]],
    terra::vect(ctr),
    ID = FALSE
  )[[1]]
  got_sd <- terra::extract(
    r_foc[["ls_ndvi_sd500"]],
    terra::vect(ctr),
    ID = FALSE
  )[[1]]
  expect_equal(got_mean, ref$mean, tolerance = 0.02)
  expect_equal(got_sd, ref$stdev, tolerance = 0.02)

  # On a linear elevation ramp, center macro TPI (elev_m - elev_f500) should be near 0
  got_tpi <- terra::extract(r_foc[["tpi_500m"]], terra::vect(ctr), ID = FALSE)[[
    1
  ]]
  expect_lt(abs(got_tpi), 5.0)
})
