#' Harmonize multi-source vegetation plot and species tables
#'
#' Combines standardized plot `sf` layers (e.g. BLM AIM, NEON, FIA) into a
#' unified `EPSG:5070` spatial dataset, joins EPA Level III ecoregion strata
#' from `aoi`, enforces valid `[0, 100]` cover bounds and non-negative height /
#' basal area values, and aligns the long-format species table with retained
#' plot visits.
#'
#' @param plot_list List of standardized `sf` point tibbles in `crs`.
#' @param species_list List of standardized species tibbles.
#' @param aoi An `sf` polygon layer with `ecoregion_l3_code` and `ecoregion_l3`
#'   in `crs`.
#' @param crs Character canonical CRS. Defaults to `"EPSG:5070"`.
#'
#' @return A list with `plots` (`sf` point tibble in `crs`) and `species`
#'   (tibble keyed by `source`, `source_plot_id`, `plot_id`, `obs_year`,
#'   `species_code`).
harmonize_plots <- function(
  plot_list,
  species_list,
  aoi,
  crs = "EPSG:5070",
  ecoregions_sf = NULL
) {
  non_empty_plots <- purrr::keep(plot_list, ~ !is.null(.x) && nrow(.x) > 0L)
  if (length(non_empty_plots) == 0L) {
    stop("No plot records available to harmonize.", call. = FALSE)
  }

  purrr::walk(non_empty_plots, function(x) {
    if (sf::st_crs(x) != sf::st_crs(crs)) {
      stop("Plot layer CRS does not match canonical CRS ", crs, call. = FALSE)
    }
  })

  cover_cols <- c(
    "canopy_cover_pct",
    "cover_tree_pct",
    "cover_shrub_pct",
    "cover_peren_grass_pct",
    "cover_ann_grass_pct",
    "cover_forb_pct",
    "cover_bare_soil_pct"
  )

  eco_join_sf <- if (!is.null(ecoregions_sf) && nrow(ecoregions_sf) > 0L) {
    ecoregions_sf
  } else {
    aoi
  }

  plots <- dplyr::bind_rows(non_empty_plots) |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE) |>
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(cover_cols),
        ~ ifelse(is.na(.x), NA_real_, pmin(pmax(.x, 0), 100))
      ),
      canopy_height_m = ifelse(
        is.na(.data$canopy_height_m) | .data$canopy_height_m < 0,
        NA_real_,
        .data$canopy_height_m
      )
    )
  plots$in_pilot_aoi <- lengths(sf::st_intersects(plots, aoi)) > 0L
  plots <- plots |>
    sf::st_join(
      eco_join_sf |> dplyr::select("ecoregion_l3_code", "ecoregion_l3"),
      join = sf::st_intersects,
      left = TRUE
    ) |>
    dplyr::mutate(
      ecoregion_l3_code = dplyr::coalesce(.data$ecoregion_l3_code, "buffer"),
      ecoregion_l3 = dplyr::coalesce(.data$ecoregion_l3, "buffer")
    ) |>
    dplyr::distinct(.data$source, .data$source_plot_id, .keep_all = TRUE)

  plot_keys <- plots |>
    sf::st_drop_geometry() |>
    dplyr::select("source", "source_plot_id", "plot_id", "obs_year")

  non_empty_sp <- purrr::keep(species_list, ~ !is.null(.x) && nrow(.x) > 0L)
  species <- if (length(non_empty_sp) > 0L) {
    sp_bound <- dplyr::bind_rows(non_empty_sp)
    if (!"fia_w_spgrpcd" %in% names(sp_bound)) {
      sp_bound$fia_w_spgrpcd <- NA_integer_
    }
    sp_bound |>
      dplyr::inner_join(plot_keys, by = c("source", "source_plot_id")) |>
      dplyr::mutate(
        cover_pct = ifelse(
          is.na(.data$cover_pct),
          NA_real_,
          pmin(pmax(.data$cover_pct, 0), 100)
        ),
        basal_area_m2_ha = ifelse(
          is.na(.data$basal_area_m2_ha) | .data$basal_area_m2_ha < 0,
          NA_real_,
          .data$basal_area_m2_ha
        ),
        fia_w_spgrpcd = as.integer(.data$fia_w_spgrpcd)
      ) |>
      dplyr::select(
        "plot_id",
        "source",
        "source_plot_id",
        "obs_year",
        "species_code",
        "scientific_name",
        "presence",
        "cover_pct",
        "basal_area_m2_ha",
        "fia_w_spgrpcd"
      )
  } else {
    tibble::tibble(
      plot_id = character(),
      source = character(),
      source_plot_id = character(),
      obs_year = integer(),
      species_code = character(),
      scientific_name = character(),
      presence = integer(),
      cover_pct = numeric(),
      basal_area_m2_ha = numeric(),
      fia_w_spgrpcd = integer()
    )
  }

  list(plots = plots, species = species)
}
