test_that("compute_hargreaves_water_balance yields realistic dry vs wet Western CWD", {
  # Dry desert vs cool wet subalpine monthly normals
  ppt_dry <- c(18, 16, 18, 15, 14, 10, 22, 24, 20, 20, 16, 17)
  ppt_wet <- c(85, 80, 90, 75, 65, 45, 65, 60, 55, 60, 75, 85)
  tm_dry <- c(-1, 2, 7, 12, 17, 23, 26, 25, 20, 13, 5, 0)
  tm_wet <- c(-9, -8, -5, -1, 4, 10, 13, 12, 8, 2, -4, -8)

  wb <- compute_hargreaves_water_balance(
    ppt_mat = rbind(ppt_dry, ppt_wet),
    tmean_mat = rbind(tm_dry, tm_wet),
    tmin_mat = rbind(tm_dry - 8, tm_wet - 6),
    tmax_mat = rbind(tm_dry + 8, tm_wet + 6),
    lat_deg = c(37.5, 40.0)
  )

  expect_equal(nrow(wb), 2L)
  expect_true(all(
    c("prism800_pet_mm", "prism800_aet_mm", "prism800_cwd_mm") %in% names(wb)
  ))
  expect_gt(wb$prism800_pet_mm[[1]], wb$prism800_pet_mm[[2]])
  expect_gt(wb$prism800_cwd_mm[[1]], wb$prism800_cwd_mm[[2]])
  expect_true(all(wb$prism800_cwd_mm >= 0))
  expect_true(all(wb$prism800_aet_mm <= wb$prism800_pet_mm + 1e-6))
})

test_that("compute_hydro_derivatives produces all 6 layers aligned with valley vs ridge sign", {
  dem <- terra::rast(
    nrows = 120,
    ncols = 120,
    xmin = 0,
    xmax = 3600,
    ymin = 0,
    ymax = 3600,
    crs = "EPSG:5070"
  )
  xy <- terra::crds(dem)
  # V-shaped valley along x = 1800 m sloping gently down in y
  terra::values(dem) <- 2400 + 0.25 * abs(xy[, 1] - 1800) + 0.02 * xy[, 2]

  h <- compute_hydro_derivatives(dem)
  expect_equal(names(h), hydro_feature_names())
  expect_equal(terra::nlyr(h), 6L)

  # Valley bottom (x = 1800) should have lower HAND and higher TWI than ridge (x = 600)
  val_pt <- terra::vect(cbind(1800, 1800), type = "points", crs = "EPSG:5070")
  rdg_pt <- terra::vect(cbind(600, 1800), type = "points", crs = "EPSG:5070")
  ev_val <- terra::extract(h, val_pt, ID = FALSE)
  ev_rdg <- terra::extract(h, rdg_pt, ID = FALSE)

  expect_lt(ev_val$hand_250m, ev_rdg$hand_250m)
  expect_lt(ev_val$hand_1000m, ev_rdg$hand_1000m)
  expect_gt(ev_val$twi_30m, ev_rdg$twi_30m)
  expect_lt(ev_val$tpi_150m, ev_rdg$tpi_150m)
  expect_lt(ev_val$tpi_1500m, ev_rdg$tpi_1500m)
})

test_that("summarize_naip_window separates smooth meadow from shadowed tree crowns", {
  set.seed(42)
  # Smooth uniform green meadow (low SD, no dark shadows)
  meadow <- cbind(
    r = rnorm(400, 75, 4),
    g = rnorm(400, 95, 4),
    b = rnorm(400, 60, 4),
    nir = rnorm(400, 165, 6)
  )
  # Forest canopy: mix of dark cast shadows + sunlit conifer crowns
  is_sh <- rbinom(400, 1, 0.35) == 1
  forest <- cbind(
    r = ifelse(is_sh, rnorm(400, 22, 5), rnorm(400, 65, 10)),
    g = ifelse(is_sh, rnorm(400, 28, 5), rnorm(400, 85, 12)),
    b = ifelse(is_sh, rnorm(400, 20, 4), rnorm(400, 50, 8)),
    nir = ifelse(is_sh, rnorm(400, 35, 8), rnorm(400, 165, 18))
  )

  m_stat <- summarize_naip_window(meadow)
  f_stat <- summarize_naip_window(forest)

  expect_equal(names(m_stat), naip_feature_names())
  expect_gt(f_stat[["naip_nir_sd"]], m_stat[["naip_nir_sd"]] * 3)
  expect_gt(
    f_stat[["naip_crown_contrast"]],
    m_stat[["naip_crown_contrast"]] * 3
  )
  expect_gt(f_stat[["naip_shadow_frac"]], m_stat[["naip_shadow_frac"]] + 0.15)
  expect_lt(f_stat[["naip_bright_p10"]], m_stat[["naip_bright_p10"]] - 40)
})
