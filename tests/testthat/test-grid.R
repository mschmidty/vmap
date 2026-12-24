test_that("make_template_grid snaps extents outward to USGS ARD/NLCD 30m grid", {
  # Unaligned bbox should snap outward to 15 (mod 30) edges
  r <- make_template_grid(c(
    xmin = -1377000,
    xmax = -1376900,
    ymin = 2775000,
    ymax = 2775100
  ))

  ext <- terra::ext(r)
  expect_equal(terra::res(r), c(30, 30))
  expect_true(terra::same.crs(r, "EPSG:5070"))

  # Edges at 15 mod 30 => (edge - 15) %% 30 == 0
  edges <- unname(c(ext$xmin, ext$xmax, ext$ymin, ext$ymax))
  expect_equal((edges - 15) %% 30, c(0, 0, 0, 0))

  # Outward snap covers original bbox
  expect_lte(ext$xmin, -1377000)
  expect_gte(ext$xmax, -1376900)
  expect_lte(ext$ymin, 2775000)
  expect_gte(ext$ymax, 2775100)

  # Exact NLCD CONUS corner stays unchanged
  nlcd <- make_template_grid(c(
    xmin = -2493045,
    xmax = -2492745,
    ymin = 177285,
    ymax = 177585
  ))
  expect_equal(
    as.vector(terra::ext(nlcd)),
    c(
      xmin = -2493045,
      xmax = -2492745,
      ymin = 177285,
      ymax = 177585
    )
  )
})

test_that("assert_grid_aligned accepts aligned tiles and rejects misalignments", {
  template <- make_template_grid(c(
    xmin = -1377015,
    xmax = -1374015,
    ymin = 2775015,
    ymax = 2778015
  ))

  # Aligned sub-tile passes when check_extent = FALSE, fails when TRUE
  sub_tile <- make_template_grid(c(
    xmin = -1376715,
    xmax = -1375215,
    ymin = 2775315,
    ymax = 2776815
  ))
  expect_true(assert_grid_aligned(sub_tile, template, check_extent = FALSE))
  expect_error(assert_grid_aligned(sub_tile, template, check_extent = TRUE))
  expect_true(assert_grid_aligned(template, template, check_extent = TRUE))

  # Half-pixel (15m) shifted origin fails
  shifted <- make_template_grid(
    c(xmin = -1377000, xmax = -1374000, ymin = 2775000, ymax = 2778000),
    origin = c(0, 0)
  )
  expect_error(assert_grid_aligned(shifted, template))

  # Wrong resolution fails
  coarse <- make_template_grid(
    c(xmin = -1377015, xmax = -1374015, ymin = 2775015, ymax = 2778015),
    res = 60
  )
  expect_error(assert_grid_aligned(coarse, template))

  # Wrong CRS fails
  wrong_crs <- terra::rast(
    extent = terra::ext(template),
    resolution = 30,
    crs = "EPSG:3857"
  )
  expect_error(assert_grid_aligned(wrong_crs, template))
})
