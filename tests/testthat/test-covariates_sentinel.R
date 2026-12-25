test_that("compute_s1_indices and summarize_s1_obs aggregate linear gamma0 before dB transform", {
  obs <- tibble::tibble(
    source = c("fia", "fia", "fia", "blm_aim"),
    source_plot_id = c("p1", "p1", "p1", "a1"),
    obs_year = c(2024L, 2024L, 2024L, 2024L),
    vv = c(0.10, 0.20, 0.0, 0.05),
    vh = c(0.02, 0.04, 0.01, 0.01)
  )

  # Non-positive vv=0 row should be excluded; median linear vv=0.15, vh=0.03
  res <- summarize_s1_obs(obs, prefix = "s1_")
  p1 <- res[res$source_plot_id == "p1", ]
  expect_equal(p1$s1_n_obs, 2L)
  expect_equal(p1$s1_vv_db, 10 * log10(0.15), tolerance = 1e-6)
  expect_equal(p1$s1_vh_db, 10 * log10(0.03), tolerance = 1e-6)
  expect_equal(
    p1$s1_vh_vv_db,
    10 * log10(0.03) - 10 * log10(0.15),
    tolerance = 1e-6
  )
  expect_equal(p1$s1_rvi, 4 * 0.03 / (0.15 + 0.03), tolerance = 1e-6)

  # SpatRaster method matches numeric formula
  r <- terra::rast(
    nrows = 2,
    ncols = 2,
    xmin = 0,
    xmax = 60,
    ymin = 0,
    ymax = 60,
    crs = "EPSG:5070"
  )
  r_vv <- r
  terra::values(r_vv) <- c(0.10, 0.20, 0.0, 0.05)
  names(r_vv) <- "vv"
  r_vh <- r
  terra::values(r_vh) <- c(0.02, 0.04, 0.01, 0.01)
  names(r_vh) <- "vh"
  out_r <- compute_s1_indices(c(r_vv, r_vh))
  expect_equal(names(out_r), c("vv_db", "vh_db", "vh_vv_db", "rvi"))
  expect_true(is.na(terra::values(out_r[["vv_db"]])[3]))
  expect_equal(
    as.numeric(terra::values(out_r[["rvi"]])[1]),
    4 * 0.02 / 0.12,
    tolerance = 1e-5
  )
})

test_that("scale_s2_reflectance handles ESA Processing Baseline 04.00+ offset accurately", {
  # PB < 4.0: no offset; PB >= 4.0: subtract 1000 on PC raw DNs, no offset on Element 84 COGs
  expect_equal(scale_s2_reflectance(c(500, 2500), "03.01"), c(0.05, 0.25))
  expect_equal(scale_s2_reflectance(c(1500, 3500), "04.00"), c(0.05, 0.25))
  expect_equal(
    scale_s2_reflectance(c(500, 2500), "05.11", apply_pb4_offset = FALSE),
    c(0.05, 0.25)
  )
  expect_equal(scale_s2_reflectance(c(900, 12000), "05.11"), c(0.0, 1.0))

  r <- terra::rast(
    nrows = 1,
    ncols = 2,
    xmin = 0,
    xmax = 60,
    ymin = 0,
    ymax = 30,
    crs = "EPSG:5070"
  )
  terra::values(r) <- c(1500, 3500)
  expect_equal(
    as.numeric(terra::values(scale_s2_reflectance(r, "05.11"))),
    c(0.05, 0.25),
    tolerance = 1e-6
  )
})

test_that("summarize_s2_obs and compute_sentinel_deltas compute Red-Edge indices and seasonal contrasts", {
  obs <- tibble::tibble(
    source = c("fia", "fia"),
    source_plot_id = c("p1", "p1"),
    obs_year = c(2024L, 2024L),
    re1 = c(0.08, 0.12),
    re2 = c(0.20, 0.24),
    re3 = c(0.26, 0.30),
    nir_n = c(0.32, 0.36),
    swir1 = c(0.14, 0.18)
  )
  s2_sum <- summarize_s2_obs(obs, prefix = "s2_")
  expect_equal(s2_sum$s2_n_obs, 2L)
  expect_equal(s2_sum$s2_ndre1, (0.34 - 0.10) / (0.34 + 0.10), tolerance = 1e-6)
  expect_equal(s2_sum$s2_cire, 0.28 / 0.10 - 1, tolerance = 1e-6)

  df <- tibble::tibble(
    s1_vh_db = -14.0,
    s1_winter_vh_db = -16.5,
    s1_vh_vv_db = -6.0,
    s1_winter_vh_vv_db = -7.5,
    s2_ndre1 = 0.55,
    s2_fall_ndre1 = 0.25,
    s2_cire = 1.80,
    s2_fall_cire = 0.70
  )
  out <- compute_sentinel_deltas(df)
  expect_equal(out$s1_d_vh_sum_win, 2.5)
  expect_equal(out$s1_d_vh_vv_sum_win, 1.5)
  expect_equal(out$s2_d_ndre1_sum_fall, 0.30)
  expect_equal(out$s2_d_cire_sum_fall, 1.10)
})
