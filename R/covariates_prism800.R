#' Names of 800 m PRISM 30-year climate normal and water-balance predictors
#'
#' Lists the 14 biophysical climate predictors derived from 1991-2020 PRISM
#' 800 m monthly/annual normals and Hargreaves-Samani (1985) water balance:
#' annual normals (`ppt`, `tmean`, `tmin`, `tmax`, `vpdmax`), seasonal
#' snowpack/monsoon (`ppt_winter`, `ppt_summer`, `ppt_winter_frac`, `tmin_jan`,
#' `tmax_jul`, `vpdmax_summer`), and monthly-integrated potential
#' evapotranspiration (`pet_mm`), actual evapotranspiration (`aet_mm`), and
#' climatic water deficit (`cwd_mm`).
#'
#' @return Character vector of 14 predictor names.
prism800_feature_names <- function() {
  c(
    "prism800_ppt",
    "prism800_tmean",
    "prism800_tmin",
    "prism800_tmax",
    "prism800_vpdmax",
    "prism800_ppt_winter",
    "prism800_ppt_summer",
    "prism800_ppt_winter_frac",
    "prism800_tmin_jan",
    "prism800_tmax_jul",
    "prism800_vpdmax_summer",
    "prism800_pet_mm",
    "prism800_aet_mm",
    "prism800_cwd_mm"
  )
}

#' Compute monthly extraterrestrial radiation Ra (mm/day water equivalent)
#'
#' FAO-56 Eq. 21 extraterrestrial solar radiation converted to evaporation
#' equivalent (`mm/day` via `/ 2.45`) for mid-month day-of-year and latitude.
#'
#' @param lat_deg Numeric vector of latitudes in decimal degrees.
#' @param month Integer month `1..12`.
#'
#' @return Numeric vector of `Ra` in `mm/day` equivalent.
#' @keywords internal
.extraterrestrial_ra_mm <- function(lat_deg, month) {
  doy_mid <- c(15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349)
  j <- doy_mid[[as.integer(month)]]
  dr <- 1 + 0.033 * cos(2 * pi * j / 365)
  delta <- 0.409 * sin(2 * pi * j / 365 - 1.39)
  phi <- pmin(pmax(as.numeric(lat_deg), -60), 60) * pi / 180
  arg <- pmin(pmax(-tan(phi) * tan(delta), -1), 1)
  ws <- acos(arg)
  # Gsc = 0.0820 MJ m-2 min-1; (24*60/pi)*0.0820 = 37.58603 MJ m-2 d-1
  ra_mj <- (37.58603) *
    dr *
    (ws * sin(phi) * sin(delta) + cos(phi) * cos(delta) * sin(ws))
  pmax(ra_mj / 2.45, 0)
}

#' Compute annual Hargreaves-Samani PET, AET, and Climatic Water Deficit (CWD)
#'
#' Integrates monthly 1991-2020 climate normals (`ppt` in mm, `tmean`/`tmin`/
#' `tmax` in deg C) and latitude (`lat_deg`) through a snowpack + soil-bucket
#' water balance (`100 mm` default soil water capacity, snow accumulation below
#' `0 deg C` releasing linearly above `0 deg C`) to produce Stephenson (1998)
#' annual `pet_mm`, `aet_mm`, and `cwd_mm` (`PET - AET`).
#'
#' @param ppt_mat Numeric matrix (`N x 12`) of monthly precipitation (`mm`).
#' @param tmean_mat Numeric matrix (`N x 12`) of monthly mean temp (`deg C`).
#' @param tmin_mat Numeric matrix (`N x 12`) of monthly min temp (`deg C`).
#' @param tmax_mat Numeric matrix (`N x 12`) of monthly max temp (`deg C`).
#' @param lat_deg Numeric vector (length `N`) of latitudes in decimal degrees.
#' @param soil_cap_mm Numeric available soil water bucket capacity (`mm`).
#'   Defaults to `100`.
#'
#' @return Tibble with columns `prism800_pet_mm`, `prism800_aet_mm`, and
#'   `prism800_cwd_mm`.
compute_hargreaves_water_balance <- function(
  ppt_mat,
  tmean_mat,
  tmin_mat,
  tmax_mat,
  lat_deg,
  soil_cap_mm = 100
) {
  days_m <- c(31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  n <- nrow(ppt_mat)
  pet_mat <- matrix(0, nrow = n, ncol = 12L)

  for (m in seq_len(12L)) {
    ra_m <- .extraterrestrial_ra_mm(lat_deg, m)
    td <- pmax(tmax_mat[, m] - tmin_mat[, m], 0)
    tm <- tmean_mat[, m]
    # Hargreaves-Samani (1985), zeroed when mean monthly temp <= 0 deg C
    pet_m <- ifelse(
      tm <= 0,
      0,
      0.0023 * ra_m * (tm + 17.8) * sqrt(td) * days_m[[m]]
    )
    pet_mat[, m] <- pmax(pet_m, 0)
  }

  # Spin up snowpack & soil-water bucket for 2 years so seasonal carryover equilibrates
  snow <- rep(0, n)
  soil <- rep(soil_cap_mm * 0.5, n)
  aet_sum <- rep(0, n)
  pet_sum <- rep(0, n)

  for (yr_pass in seq_len(2L)) {
    if (yr_pass == 2L) {
      aet_sum[] <- 0
      pet_sum[] <- 0
    }
    for (m in seq_len(12L)) {
      p_m <- ppt_mat[, m]
      t_m <- tmean_mat[, m]
      e_m <- pet_mat[, m]

      # Rain/snow partitioning around 0 deg C
      snow_frac <- pmin(pmax((2 - t_m) / 4, 0), 1)
      rain_m <- p_m * (1 - snow_frac)
      snow <- snow + p_m * snow_frac

      # Degree-month snowmelt when T > 0 deg C
      melt_pot <- pmax(t_m, 0) * 50
      melt_m <- pmin(snow, melt_pot)
      snow <- snow - melt_m

      water_in <- rain_m + melt_m
      avail <- soil + water_in
      aet_m <- pmin(e_m, avail)
      soil <- pmin(pmax(avail - aet_m, 0), soil_cap_mm)

      if (yr_pass == 2L) {
        aet_sum <- aet_sum + aet_m
        pet_sum <- pet_sum + e_m
      }
    }
  }

  bad <- rowSums(
    is.na(ppt_mat) | is.na(tmean_mat) | is.na(tmin_mat) | is.na(tmax_mat)
  ) >
    0L |
    is.na(lat_deg)
  pet_sum[bad] <- NA_real_
  aet_sum[bad] <- NA_real_
  cwd_sum <- pmax(pet_sum - aet_sum, 0)

  tibble::tibble(
    prism800_pet_mm = as.numeric(pet_sum),
    prism800_aet_mm = as.numeric(aet_sum),
    prism800_cwd_mm = as.numeric(cwd_sum)
  )
}

#' Download, crop to Western US, and cache a PRISM 800 m 30-year normal raster
#'
#' Downloads a 1991-2020 PRISM 800 m normal zip from Oregon State's public
#' archive (`data.prism.oregonstate.edu/normals/us/800m/`), crops immediately
#' to the 11-state Western CONUS bounding box to keep local cache compact
#' (~3-5 MB per grid), writes a ZSTD GeoTIFF to `cache_dir`, and deletes the
#' temporary CONUS zip immediately.
#'
#' @param var Character PRISM variable (`"ppt"`, `"tmean"`, `"tmin"`, `"tmax"`,
#'   `"vpdmax"`).
#' @param period Character `"annual"` or two-digit month `"01"`..`"12"`.
#' @param cache_dir Character local cache directory (`"data/raw/prism_800m"`).
#' @param base_url Character PRISM 800 m normals base URL.
#' @param crop_ext_4326 Numeric vector `c(xmin, xmax, ymin, ymax)` in
#'   `EPSG:4326` covering the Western US.
#'
#' @return Character path to the cached cropped `.tif`.
fetch_prism800_normal_tif <- function(
  var,
  period = "annual",
  cache_dir = "data/raw/prism_800m",
  base_url = "https://data.prism.oregonstate.edu/normals/us/800m",
  crop_ext_4326 = c(-125.5, -101.5, 31.0, 49.5)
) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  per_tag <- if (identical(period, "annual")) {
    "annual"
  } else {
    sprintf("%02d", as.integer(period))
  }
  cached_tif <- file.path(
    cache_dir,
    sprintf("prism800_normal_%s_%s_west.tif", var, per_tag)
  )
  if (file.exists(cached_tif) && file.size(cached_tif) > 1024) {
    return(cached_tif)
  }

  date_code <- if (identical(period, "annual")) {
    "2020"
  } else {
    sprintf("2020%02d", as.integer(period))
  }
  fname <- sprintf("prism_%s_us_30s_%s_avg_30y.zip", var, date_code)
  url <- sprintf("%s/%s/monthly/%s", sub("/+$", "", base_url), var, fname)

  tmp_dir <- tempfile(sprintf("prism800_%s_%s_", var, per_tag))
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  zip_path <- file.path(tmp_dir, fname)
  httr2::request(url) |>
    httr2::req_retry(max_tries = 3) |>
    httr2::req_timeout(180) |>
    httr2::req_perform(path = zip_path)

  utils::unzip(zip_path, exdir = tmp_dir)
  rfiles <- list.files(
    tmp_dir,
    pattern = "\\.(tif|bil)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (length(rfiles) == 0L) {
    stop("No raster found inside PRISM 800m zip: ", url, call. = FALSE)
  }

  r <- terra::rast(rfiles[[1]])
  r_west <- terra::crop(r, terra::ext(crop_ext_4326))
  terra::writeRaster(
    r_west,
    filename = cached_tif,
    datatype = "FLT4S",
    gdal = c("COMPRESS=ZSTD", "TILED=YES"),
    overwrite = TRUE
  )
  cached_tif
}

#' Extract 800 m PRISM 30-year normals and Climatic Water Deficit at plots
#'
#' Extracts all 14 canyon-scale 800 m climate normal and Hargreaves-Samani
#' water-balance predictors (`prism800_*`) bilinearly at plot coordinates.
#'
#' @param plots_sf An `sf` point data frame (e.g. `EPSG:5070`) with `source`,
#'   `source_plot_id`, and `obs_year`.
#' @param cache_dir Character cache directory for cropped Western 800 m grids.
#' @param base_url Character PRISM 800 m normals base URL.
#'
#' @return Tibble keyed by `source`, `source_plot_id`, `obs_year` with the 14
#'   columns in [prism800_feature_names()].
extract_prism800_at_plots <- function(
  plots_sf,
  cache_dir = "data/raw/prism_800m",
  base_url = "https://data.prism.oregonstate.edu/normals/us/800m"
) {
  cols <- prism800_feature_names()
  if (nrow(plots_sf) == 0L) {
    out <- tibble::tibble(
      source = character(),
      source_plot_id = character(),
      obs_year = integer()
    )
    for (nm in cols) {
      out[[nm]] <- numeric()
    }
    return(out)
  }

  pts_4326 <- sf::st_transform(plots_sf, 4326)
  lat_deg <- sf::st_coordinates(pts_4326)[, 2]
  pts_v <- terra::vect(pts_4326)

  read_ex <- function(var, period) {
    rf <- fetch_prism800_normal_tif(
      var = var,
      period = period,
      cache_dir = cache_dir,
      base_url = base_url
    )
    r <- terra::rast(rf)
    pts_p <- if (!terra::same.crs(r, pts_v)) {
      terra::project(pts_v, terra::crs(r))
    } else {
      pts_v
    }
    as.numeric(terra::extract(r, pts_p, method = "bilinear", ID = FALSE)[[1]])
  }

  ann_ppt <- read_ex("ppt", "annual")
  ann_tmean <- read_ex("tmean", "annual")
  ann_tmin <- read_ex("tmin", "annual")
  ann_tmax <- read_ex("tmax", "annual")
  ann_vpdmax <- read_ex("vpdmax", "annual")

  n <- nrow(plots_sf)
  ppt_m <- matrix(NA_real_, nrow = n, ncol = 12L)
  tmean_m <- matrix(NA_real_, nrow = n, ncol = 12L)
  tmin_m <- matrix(NA_real_, nrow = n, ncol = 12L)
  tmax_m <- matrix(NA_real_, nrow = n, ncol = 12L)
  for (m in seq_len(12L)) {
    ppt_m[, m] <- read_ex("ppt", m)
    tmean_m[, m] <- read_ex("tmean", m)
    tmin_m[, m] <- read_ex("tmin", m)
    tmax_m[, m] <- read_ex("tmax", m)
  }
  vpd_sum <- (read_ex("vpdmax", 6L) +
    read_ex("vpdmax", 7L) +
    read_ex("vpdmax", 8L)) /
    3

  ppt_win <- ppt_m[, 12L] + ppt_m[, 1L] + ppt_m[, 2L]
  ppt_sum <- ppt_m[, 6L] + ppt_m[, 7L] + ppt_m[, 8L]
  ppt_wfrac <- ppt_win / pmax(ann_ppt, 1e-3)

  wb <- compute_hargreaves_water_balance(
    ppt_mat = ppt_m,
    tmean_mat = tmean_m,
    tmin_mat = tmin_m,
    tmax_mat = tmax_m,
    lat_deg = lat_deg
  )

  dplyr::bind_cols(
    plots_sf |>
      sf::st_drop_geometry() |>
      dplyr::select("source", "source_plot_id", "obs_year"),
    tibble::tibble(
      prism800_ppt = ann_ppt,
      prism800_tmean = ann_tmean,
      prism800_tmin = ann_tmin,
      prism800_tmax = ann_tmax,
      prism800_vpdmax = ann_vpdmax,
      prism800_ppt_winter = ppt_win,
      prism800_ppt_summer = ppt_sum,
      prism800_ppt_winter_frac = ppt_wfrac,
      prism800_tmin_jan = tmin_m[, 1L],
      prism800_tmax_jul = tmax_m[, 7L],
      prism800_vpdmax_summer = vpd_sum
    ),
    wb
  )
}

#' Build an aligned 14-band 800 m PRISM normal + CWD 30 m COG for a tile
#'
#' Projects and bilinearly resamples the 14 PRISM 800 m normal and water-balance
#' layers onto `template_grid` (`EPSG:5070`, 30 m), writes a ZSTD COG to
#' `out_path`, and asserts exact grid alignment.
#'
#' @param template_grid A `terra::SpatRaster` in `EPSG:5070` (30 m).
#' @param out_path Character destination `.tif` path.
#' @param cache_dir Character local cache directory for Western 800 m grids.
#' @param base_url Character PRISM 800 m normals base URL.
#'
#' @return Character `out_path`.
build_prism800_raster_stack <- function(
  template_grid,
  out_path,
  cache_dir = "data/raw/prism_800m",
  base_url = "https://data.prism.oregonstate.edu/normals/us/800m"
) {
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

  # Crop 800 m native grids to padded tile extent, compute water balance at
  # native ~800 m resolution (fast & exact!), then project bilinearly to 30 m
  tile_poly <- terra::as.polygons(
    terra::ext(template_grid),
    crs = terra::crs(template_grid)
  )
  tile_4326 <- terra::project(tile_poly, "EPSG:4326")
  e4326 <- terra::ext(tile_4326)
  crop_e <- terra::ext(
    e4326$xmin - 0.1,
    e4326$xmax + 0.1,
    e4326$ymin - 0.1,
    e4326$ymax + 0.1
  )

  load_crop <- function(var, period) {
    rf <- fetch_prism800_normal_tif(
      var = var,
      period = period,
      cache_dir = cache_dir,
      base_url = base_url
    )
    terra::crop(terra::rast(rf), crop_e)
  }

  r_ppt <- load_crop("ppt", "annual")
  r_tmean <- load_crop("tmean", "annual")
  r_tmin <- load_crop("tmin", "annual")
  r_tmax <- load_crop("tmax", "annual")
  r_vpdmax <- load_crop("vpdmax", "annual")

  n_cells <- terra::ncell(r_ppt)
  ppt_m <- matrix(NA_real_, nrow = n_cells, ncol = 12L)
  tmean_m <- matrix(NA_real_, nrow = n_cells, ncol = 12L)
  tmin_m <- matrix(NA_real_, nrow = n_cells, ncol = 12L)
  tmax_m <- matrix(NA_real_, nrow = n_cells, ncol = 12L)
  for (m in seq_len(12L)) {
    ppt_m[, m] <- terra::values(load_crop("ppt", m), mat = FALSE)
    tmean_m[, m] <- terra::values(load_crop("tmean", m), mat = FALSE)
    tmin_m[, m] <- terra::values(load_crop("tmin", m), mat = FALSE)
    tmax_m[, m] <- terra::values(load_crop("tmax", m), mat = FALSE)
  }
  r_vpd6 <- load_crop("vpdmax", 6L)
  r_vpd7 <- load_crop("vpdmax", 7L)
  r_vpd8 <- load_crop("vpdmax", 8L)
  r_vpd_sum <- (r_vpd6 + r_vpd7 + r_vpd8) / 3

  lat_vec <- terra::yFromCell(r_ppt, seq_len(n_cells))
  wb <- compute_hargreaves_water_balance(
    ppt_mat = ppt_m,
    tmean_mat = tmean_m,
    tmin_mat = tmin_m,
    tmax_mat = tmax_m,
    lat_deg = lat_vec
  )

  mk_lyr <- function(vals, nm) {
    out_r <- terra::rast(r_ppt)
    terra::values(out_r) <- as.numeric(vals)
    names(out_r) <- nm
    out_r
  }

  ppt_win_v <- ppt_m[, 12L] + ppt_m[, 1L] + ppt_m[, 2L]
  ppt_sum_v <- ppt_m[, 6L] + ppt_m[, 7L] + ppt_m[, 8L]
  ppt_ann_v <- terra::values(r_ppt, mat = FALSE)

  stk_800 <- c(
    r_ppt,
    r_tmean,
    r_tmin,
    r_tmax,
    r_vpdmax,
    mk_lyr(ppt_win_v, "prism800_ppt_winter"),
    mk_lyr(ppt_sum_v, "prism800_ppt_summer"),
    mk_lyr(ppt_win_v / pmax(ppt_ann_v, 1e-3), "prism800_ppt_winter_frac"),
    mk_lyr(tmin_m[, 1L], "prism800_tmin_jan"),
    mk_lyr(tmax_m[, 7L], "prism800_tmax_jul"),
    r_vpd_sum,
    mk_lyr(wb$prism800_pet_mm, "prism800_pet_mm"),
    mk_lyr(wb$prism800_aet_mm, "prism800_aet_mm"),
    mk_lyr(wb$prism800_cwd_mm, "prism800_cwd_mm")
  )
  names(stk_800) <- prism800_feature_names()

  aligned <- terra::project(stk_800, template_grid, method = "bilinear")
  names(aligned) <- prism800_feature_names()
  write_zstd_cog(aligned, out_path)
  assert_grid_aligned(terra::rast(out_path), template_grid, check_extent = TRUE)
  out_path
}
