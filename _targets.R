library(targets)

cfg <- yaml::read_yaml("config/default.yml")

tar_option_set(
  packages = c("dplyr", "sf", "terra", "yaml"),
  seed = cfg$seed
)

if (!is.null(cfg$terra$tempdir)) {
  terra::terraOptions(
    memfrac = cfg$terra$memfrac,
    tempdir = cfg$terra$tempdir
  )
} else {
  terra::terraOptions(memfrac = cfg$terra$memfrac)
}

tar_source("R")

list(
  tar_target(config_file, "config/default.yml", format = "file"),
  tar_target(config, yaml::read_yaml(config_file)),
  tar_target(
    pilot_grid_spec,
    {
      grid <- make_template_grid(
        bbox = config$study_area$pilot_bbox,
        crs = config$grid$crs,
        res = config$grid$resolution,
        origin = unlist(config$grid$origin)
      )
      list(
        bbox = as.vector(terra::ext(grid)),
        crs = config$grid$crs,
        resolution = terra::res(grid),
        origin = terra::origin(grid),
        nrow = terra::nrow(grid),
        ncol = terra::ncol(grid)
      )
    }
  )
)
