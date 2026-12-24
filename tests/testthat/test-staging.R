test_that("stage_if_missing reuses existing staged files unless force = TRUE", {
  tmp_path <- tempfile(fileext = ".qs2")
  on.exit(unlink(tmp_path), add = TRUE)

  calls <- 0L
  fn <- function() {
    calls <<- calls + 1L
    tibble::tibble(x = calls)
  }

  p1 <- stage_if_missing(tmp_path, fn)
  expect_equal(p1, tmp_path)
  expect_equal(calls, 1L)
  expect_equal(stage_read(tmp_path)$x, 1L)

  # Second call skips build_fn
  stage_if_missing(tmp_path, fn)
  expect_equal(calls, 1L)

  # force = TRUE rebuilds
  stage_if_missing(tmp_path, fn, force = TRUE)
  expect_equal(calls, 2L)
  expect_equal(stage_read(tmp_path)$x, 2L)
  expect_null(stage_read_optional(tempfile(fileext = ".qs2")))
})

test_that("extract_incremental_covariate only extracts missing plot-year keys", {
  tmp_path <- tempfile(fileext = ".qs2")
  on.exit(unlink(tmp_path), add = TRUE)

  plots_v1 <- sf::st_sf(
    source = c("fia", "fia"),
    source_plot_id = c("P1", "P2"),
    obs_year = c(2022L, 2022L),
    geometry = sf::st_sfc(
      sf::st_point(c(-810000, 1929000)),
      sf::st_point(c(-811000, 1930000)),
      crs = "EPSG:5070"
    )
  )

  extracted_ids <- character()
  mock_extract <- function(pts, mult = 1) {
    extracted_ids <<- c(extracted_ids, pts$source_plot_id)
    pts |>
      sf::st_drop_geometry() |>
      dplyr::mutate(val = seq_len(dplyr::n()) * mult)
  }

  # First call extracts P1 and P2
  extract_incremental_covariate(plots_v1, tmp_path, mock_extract, mult = 10)
  expect_equal(extracted_ids, c("P1", "P2"))
  expect_equal(nrow(stage_read(tmp_path)), 2L)

  # Re-running with same plots makes zero calls
  extracted_ids <- character()
  extract_incremental_covariate(plots_v1, tmp_path, mock_extract, mult = 10)
  expect_length(extracted_ids, 0L)

  # Adding P3 extracts ONLY P3 and preserves P1/P2
  plots_v2 <- sf::st_sf(
    source = c("fia", "fia", "blm_aim"),
    source_plot_id = c("P1", "P2", "P3"),
    obs_year = c(2022L, 2022L, 2023L),
    geometry = sf::st_sfc(
      sf::st_point(c(-810000, 1929000)),
      sf::st_point(c(-811000, 1930000)),
      sf::st_point(c(-812000, 1931000)),
      crs = "EPSG:5070"
    )
  )
  extract_incremental_covariate(plots_v2, tmp_path, mock_extract, mult = 5)
  expect_equal(extracted_ids, "P3")
  res <- stage_read(tmp_path)
  expect_equal(nrow(res), 3L)
  expect_equal(res$val[res$source_plot_id == "P1"], 10)
  expect_equal(res$val[res$source_plot_id == "P3"], 5)
})
