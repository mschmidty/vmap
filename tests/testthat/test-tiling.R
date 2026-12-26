test_that("make_aoi_tile_grid snaps tiles strictly to EPSG:5070 30m (15, 15) grid", {
  # Synthetic polygon spanning ~65 km x 55 km in Southern Rockies EPSG:5070
  poly <- sf::st_polygon(list(rbind(
    c(-830000, 1910000),
    c(-765000, 1910000),
    c(-765000, 1965000),
    c(-830000, 1965000),
    c(-830000, 1910000)
  )))
  aoi <- sf::st_sf(id = 1L, geometry = sf::st_sfc(poly, crs = "EPSG:5070"))

  tiles <- make_aoi_tile_grid(
    aoi,
    tile_size_m = 45000,
    res = 30,
    origin = c(15, 15)
  )
  expect_true(nrow(tiles) >= 4L)
  expect_true(all(tiles$aoi_frac > 0 & tiles$aoi_frac <= 1))

  # Every tile grid must align strictly to canonical 30m (15, 15) origin & 1500x1500 dims
  for (i in seq_len(nrow(tiles))) {
    tpl <- make_template_grid(
      bbox = c(
        xmin = tiles$xmin[[i]],
        xmax = tiles$xmax[[i]],
        ymin = tiles$ymin[[i]],
        ymax = tiles$ymax[[i]]
      ),
      crs = "EPSG:5070",
      res = 30,
      origin = c(15, 15)
    )
    expect_equal(terra::nrow(tpl), 1500L)
    expect_equal(terra::ncol(tpl), 1500L)
    expect_equal(terra::origin(tpl), c(15, 15), tolerance = 1e-6)
  }
})

test_that("build_tile_mosaics creates seamless multi-band VRT preserving band names", {
  tmp_dir <- tempfile("vmap_mosaic_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  # Two adjacent 300m x 300m aligned tiles sharing exact edge at x = -814215
  t1 <- make_template_grid(c(
    xmin = -814515,
    xmax = -814215,
    ymin = 1924515,
    ymax = 1924815
  ))
  t2 <- make_template_grid(c(
    xmin = -814215,
    xmax = -813915,
    ymin = 1924515,
    ymax = 1924815
  ))

  make_tile <- function(tpl, val1, val2, sub_dir) {
    r <- c(tpl, tpl)
    terra::values(r[[1]]) <- val1
    terra::values(r[[2]]) <- val2
    names(r) <- c("cover_tree_pct", "canopy_height_m")
    write_zstd_cog(
      r,
      file.path(
        tmp_dir,
        sub_dir,
        sprintf("forest_structure_2024_%s_a1e2f.tif", sub_dir)
      )
    )
  }

  make_tile(t1, 40, 12, "r01_c01")
  make_tile(t2, 70, 22, "r01_c02")

  mosaics <- build_tile_mosaics(
    tmp_dir,
    year = 2024L,
    out_dir = file.path(tmp_dir, "mosaic"),
    file_tag = "a1e2f"
  )
  expect_true("structure" %in% names(mosaics))
  expect_equal(
    basename(mosaics[["structure"]]),
    "forest_structure_2024_a1e2f.vrt"
  )
  r_vrt <- terra::rast(mosaics[["structure"]])
  expect_equal(names(r_vrt), c("cover_tree_pct", "canopy_height_m"))
  expect_equal(terra::ncol(r_vrt), 20L)
  expect_equal(terra::nrow(r_vrt), 10L)
  expect_equal(terra::origin(r_vrt), c(15, 15), tolerance = 1e-6)
  expect_equal(
    mean(terra::values(r_vrt[["cover_tree_pct"]])),
    55,
    tolerance = 1e-4
  )
})
