#' Names of base NASA GEDI L2A + L2B + L4B LiDAR structure predictors
#'
#' Lists the 11 base GEDI LiDAR layers exported from Google Earth Engine
#' (`LARSE/GEDI/GEDI02_A_002_MONTHLY`, `GEDI02_B_002_MONTHLY`, `GEDI04_B_002`)
#' at 500 m `EPSG:5070`. Two derived GEDI structural interactions
#' (`gedi_canopy_ratio`, `gedi_rh98_x_cover`) are computed identically during
#' training and prediction by [compute_ecological_features()].
#'
#' @return Character vector of 11 base GEDI predictor names.
gedi_feature_names <- function() {
  c(
    "gedi_rh98_mean",
    "gedi_rh98_p90",
    "gedi_rh98_sd",
    "gedi_rh75_mean",
    "gedi_rh50_mean",
    "gedi_rh25_mean",
    "gedi_cover_mean",
    "gedi_pai_mean",
    "gedi_fhd_mean",
    "gedi_agbd_mean",
    "gedi_agbd_se"
  )
}

#' Build a regional NASA GEDI 500 m LiDAR structure COG via Google Earth Engine
#'
#' Calls `python/export_gedi_gee.py` through `uv run python` to composite
#' growing-season (May-Oct), quality-filtered NASA GEDI L2A (`rh98/75/50/25`),
#' L2B (`cover`, `pai`, `fhd_normal`), and L4B (`agbd` mean & SE) layers over
#' the buffered `aoi_sf` extent in `EPSG:5070`, stitches downloaded sub-tiles
#' cleanly onto a regular `scale` m grid, writes a ZSTD-compressed COG to
#' `out_path`, and removes temporary sub-tiles.
#'
#' @param aoi_sf An `sf` polygon layer (transformed to `crs` if needed).
#' @param out_path Character destination `.tif` path.
#' @param scale Numeric grid resolution in meters (`500`).
#' @param pad_m Numeric outward buffer in meters around `aoi_sf`. Defaults to
#'   `10000`.
#' @param crs Character canonical CRS (`"EPSG:5070"`).
#' @param workers Integer parallel GEE download threads. Defaults to `4L`.
#' @param script_path Character path to `python/export_gedi_gee.py`.
#'
#' @return Character `out_path` to the 11-band regional GEDI ZSTD COG.
build_gedi_regional_raster <- function(
  aoi_sf,
  out_path,
  scale = 500,
  pad_m = 10000,
  tile_size_m = 45000,
  crs = "EPSG:5070",
  workers = 6L,
  script_path = "python/export_gedi_gee.py"
) {
  if (
    file.exists(out_path) &&
      all(gedi_feature_names() %in% names(terra::rast(out_path)))
  ) {
    return(out_path)
  }

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  aoi_proj <- sf::st_transform(aoi_sf, crs) |> sf::st_make_valid()
  aoi_buf <- sf::st_buffer(aoi_proj, dist = pad_m)
  bb <- sf::st_bbox(aoi_buf)

  # Snap buffered bbox outward to clean multiples of `scale`
  xmin <- floor(bb[["xmin"]] / scale) * scale
  ymin <- floor(bb[["ymin"]] / scale) * scale
  xmax <- ceiling(bb[["xmax"]] / scale) * scale
  ymax <- ceiling(bb[["ymax"]] / scale) * scale

  # Build lean AOI-intersecting sub-tile list so empty bbox corners are skipped
  sub_grid <- make_aoi_tile_grid(
    aoi_sf = aoi_buf,
    tile_size_m = tile_size_m,
    crs = crs,
    res = scale,
    origin = c(0, 0)
  )
  tiles_list <- purrr::map(seq_len(nrow(sub_grid)), function(i) {
    list(
      tile_id = sub_grid$tile_id[[i]],
      xmin = sub_grid$xmin[[i]],
      ymin = sub_grid$ymin[[i]],
      xmax = sub_grid$xmax[[i]],
      ymax = sub_grid$ymax[[i]]
    )
  })

  # Resumable sub-tile cache directory (cleaned up only after final COG succeeds)
  tmp_dir <- file.path(dirname(out_path), "_gedi_subtiles")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)

  tiles_json <- file.path(tmp_dir, "tiles.json")
  jsonlite::write_json(tiles_list, tiles_json, auto_unbox = TRUE)

  args <- c(
    "run",
    "python",
    script_path,
    "--tiles-json",
    tiles_json,
    "--bbox",
    sprintf("%.0f", xmin),
    sprintf("%.0f", ymin),
    sprintf("%.0f", xmax),
    sprintf("%.0f", ymax),
    "--scale",
    as.character(as.integer(scale)),
    "--workers",
    as.character(as.integer(workers)),
    "--out-dir",
    tmp_dir
  )
  status <- system2("uv", args = args)
  if (!identical(status, 0L)) {
    stop("GEE GEDI export failed with exit code ", status, call. = FALSE)
  }

  l2am_tifs <- sort(list.files(
    tmp_dir,
    pattern = "^l2am_.*\\.tif$",
    full.names = TRUE
  ))
  l2as_tifs <- sort(list.files(
    tmp_dir,
    pattern = "^l2as_.*\\.tif$",
    full.names = TRUE
  ))
  l2b_tifs <- sort(list.files(
    tmp_dir,
    pattern = "^l2b_.*\\.tif$",
    full.names = TRUE
  ))
  l4b_tif <- file.path(tmp_dir, "l4b_1km.tif")
  if (
    length(l2am_tifs) == 0L ||
      length(l2as_tifs) == 0L ||
      length(l2b_tifs) == 0L ||
      !file.exists(l4b_tif)
  ) {
    stop(
      "Missing expected GEDI L2A/L2B/L4B GeoTIFFs from export_gedi_gee.py.",
      call. = FALSE
    )
  }

  tpl <- terra::rast(
    xmin = xmin,
    xmax = xmax,
    ymin = ymin,
    ymax = ymax,
    resolution = scale,
    crs = crs
  )

  mosaic_to_tpl <- function(paths, band_names) {
    rs <- lapply(paths, terra::rast)
    mos <- if (length(rs) == 1L) {
      rs[[1]]
    } else {
      do.call(terra::mosaic, c(rs, list(fun = "mean")))
    }
    out <- terra::resample(mos, tpl, method = "bilinear")
    for (i in seq_len(terra::nlyr(out))) {
      out[[i]] <- terra::focal(
        out[[i]],
        w = 5L,
        fun = "mean",
        na.rm = TRUE,
        na.policy = "only"
      )
    }
    names(out) <- band_names
    out
  }

  r_l2am <- mosaic_to_tpl(
    l2am_tifs,
    c("gedi_rh98_mean", "gedi_rh75_mean", "gedi_rh50_mean", "gedi_rh25_mean")
  )
  r_l2as <- mosaic_to_tpl(
    l2as_tifs,
    c("gedi_rh98_p90", "gedi_rh98_sd")
  )
  r_l2b <- mosaic_to_tpl(
    l2b_tifs,
    c("gedi_cover_mean", "gedi_pai_mean", "gedi_fhd_mean")
  )
  r_l4b <- mosaic_to_tpl(
    l4b_tif,
    c("gedi_agbd_mean", "gedi_agbd_se")
  )

  r_all <- c(
    r_l2am[["gedi_rh98_mean"]],
    r_l2as,
    r_l2am[[c("gedi_rh75_mean", "gedi_rh50_mean", "gedi_rh25_mean")]],
    r_l2b,
    r_l4b
  )
  names(r_all) <- gedi_feature_names()

  write_zstd_cog(r_all, out_path)
  unlink(tmp_dir, recursive = TRUE)
  out_path
}

#' Extract NASA GEDI 500 m LiDAR structure predictors at plot locations
#'
#' Bilinearly extracts all 11 bands of a regional `EPSG:5070` GEDI COG from
#' [build_gedi_regional_raster()] at plot locations. Because GEDI is a static
#' multi-year structural composite, unique plot coordinates are extracted once
#' and joined to every `(source, source_plot_id, obs_year)`.
#'
#' @param plots_sf An `sf` point data frame (`EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param gedi_raster_path Character path to the 11-band regional GEDI COG.
#'
#' @return A tibble keyed by `source`, `source_plot_id`, `obs_year` with the 11
#'   columns in [gedi_feature_names()].
extract_gedi_at_plots <- function(plots_sf, gedi_raster_path) {
  cols <- gedi_feature_names()
  if (nrow(plots_sf) == 0L) {
    empty_vals <- stats::setNames(rep(list(numeric()), length(cols)), cols)
    return(dplyr::bind_cols(
      tibble::tibble(
        source = character(),
        source_plot_id = character(),
        obs_year = integer()
      ),
      tibble::as_tibble(empty_vals)
    ))
  }

  r_gedi <- terra::rast(gedi_raster_path)
  if (!all(cols %in% names(r_gedi))) {
    stop("Regional GEDI raster is missing expected bands.", call. = FALSE)
  }
  r_gedi <- r_gedi[[cols]]

  pts_proj <- sf::st_transform(plots_sf, terra::crs(r_gedi))
  vals <- terra::extract(
    r_gedi,
    terra::vect(pts_proj),
    method = "bilinear",
    ID = FALSE
  )
  vals <- dplyr::mutate(
    tibble::as_tibble(vals),
    dplyr::across(
      dplyr::everything(),
      ~ ifelse(is.finite(.x), as.numeric(.x), NA_real_)
    )
  )

  dplyr::bind_cols(
    plots_sf |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year"),
    vals
  ) |>
    dplyr::distinct(
      .data$source,
      .data$source_plot_id,
      .data$obs_year,
      .keep_all = TRUE
    )
}

#' Warp regional NASA GEDI 500 m COG onto an aligned 30 m prediction tile
#'
#' Locally crops and bilinearly projects `regional_gedi_path` onto
#' `template_grid` (`EPSG:5070`, 30 m USGS ARD grid), writes a ZSTD COG, and
#' asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param regional_gedi_path Character path to regional GEDI 500 m COG.
#' @param out_path Character destination `.tif` path.
#'
#' @return Character `out_path` to the aligned 11-band 30 m tile GEDI COG.
build_gedi_tile_raster <- function(
  template_grid,
  regional_gedi_path,
  out_path
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  r_reg <- terra::rast(regional_gedi_path)[[gedi_feature_names()]]
  r_tile <- terra::project(r_reg, template_grid, method = "bilinear")
  names(r_tile) <- gedi_feature_names()
  write_zstd_cog(r_tile, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
