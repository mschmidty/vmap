test_that("fetch_ecoregion_aoi filters, dissolves, and reprojects to EPSG:5070", {
  p1 <- sf::st_polygon(list(rbind(
    c(-106.0, 40.0),
    c(-105.5, 40.0),
    c(-105.5, 40.5),
    c(-106.0, 40.5),
    c(-106.0, 40.0)
  )))
  p2 <- sf::st_polygon(list(rbind(
    c(-105.5, 40.0),
    c(-105.0, 40.0),
    c(-105.0, 40.5),
    c(-105.5, 40.5),
    c(-105.5, 40.0)
  )))
  p3 <- sf::st_polygon(list(rbind(
    c(-104.0, 40.0),
    c(-103.5, 40.0),
    c(-103.5, 40.5),
    c(-104.0, 40.5),
    c(-104.0, 40.0)
  )))

  src <- sf::st_sf(
    US_L3CODE = c("21", "21", "25"),
    US_L3NAME = c("Southern Rockies", "Southern Rockies", "High Plains"),
    geometry = sf::st_sfc(p1, p2, p3, crs = 4326)
  )

  tmp_gpkg <- tempfile(fileext = ".gpkg")
  on.exit(unlink(tmp_gpkg), add = TRUE)
  sf::st_write(src, tmp_gpkg, quiet = TRUE)

  aoi <- fetch_ecoregion_aoi("21", source_url = tmp_gpkg, crs = "EPSG:5070")

  expect_s3_class(aoi, "sf")
  expect_equal(nrow(aoi), 1L)
  expect_equal(aoi$ecoregion_l3_code, "21")
  expect_equal(aoi$ecoregion_l3, "Southern Rockies")
  expect_equal(sf::st_crs(aoi), sf::st_crs("EPSG:5070"))
  expect_true(all(sf::st_is_valid(aoi)))
})
