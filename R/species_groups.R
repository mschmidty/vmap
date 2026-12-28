#' Load Western US tree species-group definitions from YAML
#'
#' Parses a species-group configuration file (default
#' `config/tree_species_groups.yml`) into a tidy tibble used by
#' [assign_tree_species_groups()] and [build_tree_group_targets()].
#'
#' @param path Character path to YAML species-group configuration file.
#'
#' @return A tibble with columns `group_id`, `group_label`, `functional_class`,
#'   `is_rollup`, `species_codes`, `genera`, and `fia_w_spgrpcd`.
load_tree_species_groups <- function(path = "config/tree_species_groups.yml") {
  cfg <- yaml::read_yaml(path)
  if (is.null(cfg$groups) || length(cfg$groups) == 0L) {
    stop("No `groups` entries found in ", path, call. = FALSE)
  }

  purrr::imap(cfg$groups, function(g, idx) {
    tibble::tibble(
      group_id = as.character(g$id),
      canonical_id = if (!is.null(g$code)) {
        as.integer(g$code)
      } else {
        as.integer(idx)
      },
      color = if (!is.null(g$color)) as.character(g$color) else "#6b7280",
      group_label = as.character(g$label),
      functional_class = as.character(g$functional_class),
      is_rollup = isTRUE(g$rollup),
      species_codes = list(toupper(as.character(unlist(g$species_codes)))),
      scientific_names = list(tolower(as.character(unlist(
        g$scientific_names
      )))),
      genera = list(tolower(as.character(unlist(g$genera)))),
      exclude_species_codes = list(toupper(as.character(unlist(
        g$exclude_species_codes
      )))),
      fia_w_spgrpcd = list(as.integer(unlist(g$fia_w_spgrpcd)))
    )
  }) |>
    dplyr::bind_rows()
}

#' Assign harmonized species observations to Western tree species groups
#'
#' Matches long-format species records to tree `group_id` values using priority:
#' 1. Exact USDA PLANTS `species_code` (case-insensitive)
#' 2. Genus extracted from `scientific_name` (only for unambiguous tree genera)
#' 3. FIA Western species group code `fia_w_spgrpcd` (when present)
#'
#' Non-tree records (e.g. grasses, forbs, or shrubs from BLM AIM) receive
#' `group_id = NA_character_` and are excluded from tree group aggregation.
#'
#' @param species_tbl Long-format species tibble from [harmonize_plots()].
#' @param group_defs Tibble returned by [load_tree_species_groups()].
#'
#' @return `species_tbl` with appended `group_id` and `functional_class`
#'   columns.
assign_tree_species_groups <- function(species_tbl, group_defs) {
  if (nrow(species_tbl) == 0L) {
    return(
      species_tbl |>
        dplyr::mutate(
          group_id = character(),
          functional_class = character()
        )
    )
  }

  # Lookup tables for each priority tier (first group listed wins on any overlap)
  code_lu <- purrr::map2(
    group_defs$group_id,
    group_defs$species_codes,
    function(gid, codes) {
      if (length(codes) == 0L) {
        return(NULL)
      }
      tibble::tibble(code_key = codes, gid_code = gid)
    }
  ) |>
    dplyr::bind_rows()
  code_lu <- if (nrow(code_lu) == 0L) {
    tibble::tibble(code_key = character(), gid_code = character())
  } else {
    dplyr::distinct(code_lu, .data$code_key, .keep_all = TRUE)
  }

  binom_lu <- if ("scientific_names" %in% names(group_defs)) {
    tmp_b <- purrr::map2(
      group_defs$group_id,
      group_defs$scientific_names,
      function(gid, bns) {
        if (length(bns) == 0L) {
          return(NULL)
        }
        tibble::tibble(binom_key = bns, gid_binom = gid)
      }
    ) |>
      dplyr::bind_rows()
    if (nrow(tmp_b) == 0L) {
      tibble::tibble(binom_key = character(), gid_binom = character())
    } else {
      dplyr::distinct(tmp_b, .data$binom_key, .keep_all = TRUE)
    }
  } else {
    tibble::tibble(binom_key = character(), gid_binom = character())
  }

  genus_lu <- purrr::map2(
    group_defs$group_id,
    group_defs$genera,
    function(gid, gens) {
      if (length(gens) == 0L) {
        return(NULL)
      }
      tibble::tibble(genus_key = gens, gid_genus = gid)
    }
  ) |>
    dplyr::bind_rows()
  genus_lu <- if (nrow(genus_lu) == 0L) {
    tibble::tibble(genus_key = character(), gid_genus = character())
  } else {
    dplyr::distinct(genus_lu, .data$genus_key, .keep_all = TRUE)
  }

  spgrp_lu <- purrr::map2(
    group_defs$group_id,
    group_defs$fia_w_spgrpcd,
    function(gid, cds) {
      if (length(cds) == 0L) {
        return(NULL)
      }
      tibble::tibble(spgrp_key = cds, gid_spgrp = gid)
    }
  ) |>
    dplyr::bind_rows()
  spgrp_lu <- if (nrow(spgrp_lu) == 0L) {
    tibble::tibble(spgrp_key = integer(), gid_spgrp = character())
  } else {
    dplyr::distinct(spgrp_lu, .data$spgrp_key, .keep_all = TRUE)
  }

  excl_codes <- if ("exclude_species_codes" %in% names(group_defs)) {
    unique(toupper(trimws(unlist(group_defs$exclude_species_codes))))
  } else {
    character()
  }

  has_spgrp <- "fia_w_spgrpcd" %in% names(species_tbl)

  out <- species_tbl |>
    dplyr::mutate(
      code_key = toupper(trimws(as.character(.data$species_code))),
      binom_key = tolower(sub(
        "^\\s*([A-Za-z]+\\s+[A-Za-z]+).*$",
        "\\1",
        trimws(as.character(.data$scientific_name))
      )),
      binom_key = ifelse(
        is.na(.data$scientific_name) |
          !grepl("^[a-z]+ [a-z]+$", .data$binom_key),
        NA_character_,
        .data$binom_key
      ),
      genus_key = tolower(sub(
        "^\\s*([A-Za-z]+).*$",
        "\\1",
        trimws(as.character(.data$scientific_name))
      )),
      genus_key = ifelse(
        is.na(.data$scientific_name) | !nzchar(.data$genus_key),
        NA_character_,
        .data$genus_key
      ),
      spgrp_key = if (has_spgrp) {
        as.integer(.data$fia_w_spgrpcd)
      } else {
        NA_integer_
      }
    ) |>
    dplyr::left_join(code_lu, by = "code_key") |>
    dplyr::left_join(binom_lu, by = "binom_key") |>
    dplyr::left_join(genus_lu, by = "genus_key") |>
    dplyr::left_join(spgrp_lu, by = "spgrp_key") |>
    dplyr::mutate(
      group_id = dplyr::if_else(
        !is.na(.data$code_key) & .data$code_key %in% excl_codes,
        NA_character_,
        dplyr::coalesce(
          .data$gid_code,
          .data$gid_binom,
          .data$gid_genus,
          .data$gid_spgrp
        )
      )
    ) |>
    dplyr::select(
      -"code_key",
      -"binom_key",
      -"genus_key",
      -"spgrp_key",
      -"gid_code",
      -"gid_binom",
      -"gid_genus",
      -"gid_spgrp"
    ) |>
    dplyr::left_join(
      group_defs |> dplyr::select("group_id", "functional_class"),
      by = "group_id"
    )

  out
}

#' Filter plot records by FIA ownership group
#'
#' Retains all non-FIA plots (e.g. exact-coordinate BLM AIM and NEON) and
#' filters FIA plots to requested `COND.OWNGRPCD` values (default
#' `c(10L, 20L, 30L)` for public lands, excluding swapped private plots
#' `OWNGRPCD == 40`).
#'
#' @param plots_sf An `sf` or data frame of harmonized plots.
#' @param fia_ownership_groups Optional integer vector of FIA `owngrpcd` values
#'   to retain (`NULL` retains all ownership groups).
#'
#' @return Filtered `plots_sf`.
filter_fia_ownership <- function(
  plots_sf,
  fia_ownership_groups = c(10L, 20L, 30L)
) {
  if (is.null(fia_ownership_groups) || !"owngrpcd" %in% names(plots_sf)) {
    return(plots_sf)
  }
  keep_codes <- as.integer(fia_ownership_groups)
  plots_sf[
    plots_sf$source != "fia" |
      (!is.na(plots_sf$owngrpcd) &
        as.integer(plots_sf$owngrpcd) %in% keep_codes),
    ,
    drop = FALSE
  ]
}

#' Build wide plot-level tree species-group presence and basal area targets
#'
#' Aggregates harmonized species records to Western tree species groups for
#' two-stage hurdle modeling:
#' - **Presence (`pres_<group_id>`):** `1L` when detected, `0L` on all FIA/NEON
#'   visits where absent (including zero-tree plots) and on treeless BLM AIM
#'   plots (`cover_tree_pct == 0`). When `aim_treed_nonhit_as_na = TRUE`,
#'   non-hits on treed BLM AIM plots (`cover_tree_pct > 0` or `NA`) are coded
#'   `NA_integer_` to avoid line-point intercept false-absence bias.
#' - **Basal area (`ba_<group_id>`):** Live basal area (`m^2/ha`, `>= 0`) for
#'   BA-measured sources (`fia`, `neon`); `NA_real_` for BLM AIM.
#' - **Rare-group rollup:** Non-rollup groups with fewer than
#'   `min_plots_presence` unique physical `plot_id` occurrences OR fewer than
#'   `min_plots_ba` unique BA-measured `plot_id` occurrences are rolled into
#'   `other_western_conifer` or `other_western_hardwood`.
#'
#' @param plots_sf Harmonized plot `sf` or data frame (`EPSG:5070`).
#' @param species_tbl Harmonized long-format species tibble.
#' @param group_defs Tibble from [load_tree_species_groups()].
#' @param min_plots_presence Integer minimum unique `plot_id` presences for a
#'   standalone group. Defaults to `40L`.
#' @param min_plots_ba Integer minimum unique BA-measured `plot_id` presences
#'   for a standalone group. Defaults to `30L`.
#' @param aim_treed_nonhit_as_na Logical; if `TRUE`, non-hits on treed BLM AIM
#'   plots become `NA_integer_` rather than `0L`. Defaults to `TRUE`.
#' @param dominant_cover_threshold Numeric minimum `cover_tree_pct` (`%`) for a
#'   BLM AIM/Riparian plot to be labeled as a forested dominant tree group
#'   (default `0`, i.e. any detected tree; set to `10` to match the USFS `>=10%`
#'   forest definition while retaining `pres_<group> = 1L` for sparse tree hits).
#'
#' @return A list with `plot_targets` (wide tibble keyed by `source`,
#'   `source_plot_id`, `obs_year`), `active_groups` (metadata tibble), and
#'   `rolled_up_groups` (character vector of rolled-up group IDs).
build_tree_group_targets <- function(
  plots_sf,
  species_tbl,
  group_defs,
  min_plots_presence = 40L,
  min_plots_ba = 30L,
  min_plots_presence_fallback = NULL,
  aim_treed_nonhit_as_na = TRUE,
  dominant_cover_threshold = 0
) {
  plots_df <- sf::st_drop_geometry(plots_sf)
  keys <- c("source", "source_plot_id", "obs_year")

  plot_base <- plots_df |>
    dplyr::select(dplyr::all_of(c(
      keys,
      "plot_id",
      intersect(
        c("cover_tree_pct", "plot_total_tree_ba_m2_ha"),
        names(plots_df)
      )
    ))) |>
    dplyr::distinct(
      .data$source,
      .data$source_plot_id,
      .data$obs_year,
      .keep_all = TRUE
    )

  if (!"cover_tree_pct" %in% names(plot_base)) {
    plot_base$cover_tree_pct <- NA_real_
  }
  if (!"plot_total_tree_ba_m2_ha" %in% names(plot_base)) {
    plot_base$plot_total_tree_ba_m2_ha <- NA_real_
  }

  ba_sources <- c("fia", "neon")

  assigned <- species_tbl |>
    dplyr::filter(
      .data$source != "neon_cover",
      !(.data$source == "neon" & is.na(.data$basal_area_m2_ha))
    ) |>
    dplyr::inner_join(
      plot_base |> dplyr::select(dplyr::all_of(keys)),
      by = keys
    ) |>
    assign_tree_species_groups(group_defs) |>
    dplyr::filter(
      !is.na(.data$group_id),
      !is.na(.data$presence),
      .data$presence > 0L
    )

  # Identify rare non-rollup groups and roll them into conifer / hardwood catch-alls
  group_counts <- assigned |>
    dplyr::group_by(.data$group_id, .data$functional_class) |>
    dplyr::summarise(
      n_plots_presence = dplyr::n_distinct(.data$plot_id),
      n_plots_ba = dplyr::n_distinct(.data$plot_id[
        .data$source %in%
          ba_sources &
          !is.na(.data$basal_area_m2_ha) &
          .data$basal_area_m2_ha > 0
      ]),
      .groups = "drop"
    ) |>
    dplyr::left_join(
      group_defs |> dplyr::select("group_id", "is_rollup"),
      by = "group_id"
    )

  use_fallback <- !is.null(min_plots_presence_fallback) &&
    is.finite(as.numeric(min_plots_presence_fallback)) &&
    as.numeric(min_plots_presence_fallback) > 0
  fb_min_pres <- if (use_fallback) {
    as.integer(min_plots_presence_fallback)
  } else {
    Inf
  }

  rare_groups <- group_counts |>
    dplyr::filter(
      !.data$is_rollup,
      !((.data$n_plots_presence >= as.integer(min_plots_presence) &
        .data$n_plots_ba >= as.integer(min_plots_ba)) |
        (use_fallback & .data$n_plots_presence >= fb_min_pres))
    ) |>
    dplyr::pull("group_id")

  if (length(rare_groups) > 0L) {
    assigned <- assigned |>
      dplyr::mutate(
        group_id = dplyr::case_when(
          .data$group_id %in%
            rare_groups &
            .data$functional_class == "conifer" ~ "other_western_conifer",
          .data$group_id %in%
            rare_groups &
            .data$functional_class == "hardwood" ~ "other_western_hardwood",
          TRUE ~ .data$group_id
        )
      )
  }

  # Recompute final active groups (retain rollup catch-alls only if they also meet minimum counts;
  # non-rollup groups meeting min_plots_presence_fallback stay active with stage2_ba_fallback = TRUE)
  final_counts <- assigned |>
    dplyr::group_by(.data$group_id) |>
    dplyr::summarise(
      n_visits_presence = dplyr::n_distinct(paste(
        .data$source,
        .data$source_plot_id,
        .data$obs_year,
        sep = "|"
      )),
      n_plots_presence = dplyr::n_distinct(.data$plot_id),
      n_plots_ba = dplyr::n_distinct(.data$plot_id[
        .data$source %in%
          ba_sources &
          !is.na(.data$basal_area_m2_ha) &
          .data$basal_area_m2_ha > 0
      ]),
      median_ba_m2_ha = stats::median(
        .data$basal_area_m2_ha[
          .data$source %in% ba_sources & .data$basal_area_m2_ha > 0
        ],
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    dplyr::left_join(
      group_defs |>
        dplyr::select(
          "group_id",
          "group_label",
          "functional_class",
          "is_rollup"
        ),
      by = "group_id"
    ) |>
    dplyr::filter(
      (.data$n_plots_presence >= as.integer(min_plots_presence) &
        .data$n_plots_ba >= as.integer(min_plots_ba)) |
        (!.data$is_rollup &
          use_fallback &
          .data$n_plots_presence >= fb_min_pres)
    ) |>
    dplyr::mutate(
      stage2_ba_fallback = .data$n_plots_ba < as.integer(min_plots_ba)
    ) |>
    dplyr::arrange(dplyr::desc(.data$n_plots_ba), .data$group_id)

  active_ids <- final_counts$group_id

  # Aggregate per plot-visit x group
  visit_grp <- assigned |>
    dplyr::filter(.data$group_id %in% active_ids) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(keys, "group_id")))) |>
    dplyr::summarise(
      pres = 1L,
      ba_sum = if (any(!is.na(.data$basal_area_m2_ha))) {
        sum(.data$basal_area_m2_ha, na.rm = TRUE)
      } else {
        NA_real_
      },
      cover_sum = if (any(!is.na(.data$cover_pct))) {
        sum(.data$cover_pct, na.rm = TRUE)
      } else {
        NA_real_
      },
      .groups = "drop"
    )

  # Total tree BA per visit (all tree species, even if rolled up or below threshold)
  total_ba_df <- assigned |>
    dplyr::filter(
      .data$source %in% ba_sources,
      !is.na(.data$basal_area_m2_ha)
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::summarise(
      total_tree_ba_m2_ha = sum(.data$basal_area_m2_ha, na.rm = TRUE),
      .groups = "drop"
    )

  # Dominant tree group per visit (max BA on BA-measured sources when BA > 0,
  # falling back to relative cover/seedling stem share on AIM & regenerating FIA stands)
  dom_df <- visit_grp |>
    dplyr::mutate(
      rank_val = dplyr::if_else(
        .data$source %in% ba_sources & !is.na(.data$ba_sum) & .data$ba_sum > 0,
        .data$ba_sum,
        .data$cover_sum
      )
    ) |>
    dplyr::filter(!is.na(.data$rank_val), .data$rank_val > 0) |>
    dplyr::arrange(
      .data$source,
      .data$source_plot_id,
      .data$obs_year,
      dplyr::desc(.data$rank_val),
      .data$group_id
    ) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::slice_head(n = 1L) |>
    dplyr::ungroup() |>
    dplyr::transmute(
      source = .data$source,
      source_plot_id = .data$source_plot_id,
      obs_year = .data$obs_year,
      dom_grp = .data$group_id
    )

  out <- plot_base |>
    dplyr::left_join(total_ba_df, by = keys) |>
    dplyr::left_join(dom_df, by = keys) |>
    dplyr::mutate(
      is_ba_source = .data$source %in% ba_sources,
      is_treeless_aim = .data$source %in%
        c("blm_aim", "blm_riparian") &
        !is.na(.data$cover_tree_pct) &
        .data$cover_tree_pct <= 0,
      is_below_forest_cover = isTRUE(as.numeric(dominant_cover_threshold) > 0) &
        .data$source %in% c("blm_aim", "blm_riparian", "fia") &
        !is.na(.data$cover_tree_pct) &
        .data$cover_tree_pct < as.numeric(dominant_cover_threshold),
      total_tree_ba_m2_ha = dplyr::case_when(
        .data$is_ba_source ~ dplyr::coalesce(.data$total_tree_ba_m2_ha, 0.0),
        TRUE ~ NA_real_
      ),
      dominant_tree_group = dplyr::case_when(
        .data$is_below_forest_cover ~ "non_forest",
        !is.na(.data$dom_grp) ~ .data$dom_grp,
        .data$is_ba_source & .data$total_tree_ba_m2_ha <= 0 ~ "non_forest",
        .data$is_treeless_aim ~ "non_forest",
        TRUE ~ NA_character_
      )
    )

  # Attach wide pres_<group> and ba_<group> columns cleanly
  for (gid in active_ids) {
    sub_g <- visit_grp[
      visit_grp$group_id == gid,
      c(keys, "pres", "ba_sum"),
      drop = FALSE
    ]
    joined <- dplyr::left_join(
      out[, c(keys, "is_ba_source", "is_treeless_aim"), drop = FALSE],
      sub_g,
      by = keys
    )

    pres_vec <- dplyr::case_when(
      !is.na(joined$pres) & joined$pres > 0L ~ 1L,
      joined$is_ba_source ~ 0L,
      joined$is_treeless_aim ~ 0L,
      joined$source == "blm_riparian" ~ NA_integer_,
      isTRUE(aim_treed_nonhit_as_na) & joined$source == "blm_aim" ~ NA_integer_,
      TRUE ~ 0L
    )

    ba_vec <- dplyr::case_when(
      !joined$is_ba_source ~ NA_real_,
      !is.na(joined$ba_sum) ~ as.numeric(joined$ba_sum),
      TRUE ~ 0.0
    )

    out[[paste0("pres_", gid)]] <- pres_vec
    out[[paste0("ba_", gid)]] <- ba_vec
  }

  plot_targets <- out |>
    dplyr::select(
      -"plot_id",
      -"cover_tree_pct",
      -"plot_total_tree_ba_m2_ha",
      -"dom_grp",
      -"is_ba_source",
      -"is_treeless_aim",
      -"is_below_forest_cover"
    )

  list(
    plot_targets = plot_targets,
    active_groups = final_counts,
    rolled_up_groups = rare_groups
  )
}

#' Build wide exact-GPS plot-level species-group foliar cover targets (shrub / invasive)
#'
#' Aggregates exact-coordinate understory species cover records (`blm_aim`,
#' `neon`, `neon_cover` visits with `!is.na(cover_shrub_pct)`) to canonical
#' species groups defined in YAML (e.g. `config/shrub_species_groups.yml` or
#' `config/invasive_species_groups.yml`). Surveyed absences receive `0.0` cover;
#' unsurveyed or fuzzed plots (`fia`, `blm_riparian`, woody-only `neon`) receive
#' `NA_real_` so downstream exact-GPS hurdle ensembles never see false zeros.
#'
#' @param plots_sf Harmonized plot `sf` or data frame (`EPSG:5070`).
#' @param species_tbl Harmonized long-format species tibble.
#' @param group_defs Tibble from [load_tree_species_groups()].
#' @param min_plots_presence Integer minimum unique physical `plot_id`
#'   occurrences required to retain a group (`40L`).
#' @param col_prefix Character target column prefix (`"shrub_cov_"` or
#'   `"inv_cov_"`).
#' @param surveyed_sources Character vector of exact-GPS sources with full
#'   understory species cover inventories.
#'
#' @return A list with `plot_targets` (wide tibble keyed by `source`,
#'   `source_plot_id`, `obs_year`) and `active_groups` (metadata tibble).
build_cover_species_targets <- function(
  plots_sf,
  species_tbl,
  group_defs,
  min_plots_presence = 40L,
  col_prefix = "shrub_cov_",
  surveyed_sources = c("blm_aim", "neon", "neon_cover")
) {
  keys <- c("source", "source_plot_id", "obs_year")
  plots_df <- sf::st_drop_geometry(plots_sf)
  plot_base <- plots_df |>
    dplyr::select(dplyr::all_of(c(
      keys,
      "plot_id",
      intersect(c("coord_precision", "cover_shrub_pct"), names(plots_df))
    ))) |>
    dplyr::distinct(
      .data$source,
      .data$source_plot_id,
      .data$obs_year,
      .keep_all = TRUE
    )

  is_surveyed <- plot_base$source %in%
    surveyed_sources &
    (!"coord_precision" %in% names(plot_base) |
      plot_base$coord_precision == "exact") &
    (!"cover_shrub_pct" %in% names(plot_base) |
      !is.na(plot_base$cover_shrub_pct))

  surveyed_keys <- plot_base[is_surveyed, c(keys, "plot_id"), drop = FALSE]

  assigned <- species_tbl[,
    setdiff(names(species_tbl), "plot_id"),
    drop = FALSE
  ] |>
    dplyr::filter(
      !is.na(.data$presence),
      .data$presence > 0L,
      !is.na(.data$cover_pct),
      .data$cover_pct > 0
    ) |>
    dplyr::inner_join(
      surveyed_keys[, c(keys, "plot_id"), drop = FALSE],
      by = keys
    ) |>
    assign_tree_species_groups(group_defs) |>
    dplyr::filter(!is.na(.data$group_id))

  if (nrow(assigned) == 0L) {
    return(list(
      plot_targets = plot_base[, keys, drop = FALSE],
      active_groups = tibble::tibble(
        group_id = character(),
        n_visits_presence = integer(),
        n_plots_presence = integer(),
        median_cover_pct = numeric(),
        group_label = character(),
        functional_class = character(),
        canonical_id = integer(),
        color = character()
      )
    ))
  }

  visit_grp <- assigned |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(
      keys,
      "plot_id",
      "group_id"
    )))) |>
    dplyr::summarise(
      cov_sum = pmin(sum(.data$cover_pct, na.rm = TRUE), 100),
      .groups = "drop"
    )

  active_groups <- visit_grp |>
    dplyr::group_by(.data$group_id) |>
    dplyr::summarise(
      n_visits_presence = dplyr::n(),
      n_plots_presence = dplyr::n_distinct(.data$plot_id),
      median_cover_pct = stats::median(.data$cov_sum, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::left_join(
      group_defs |>
        dplyr::select(
          "group_id",
          "group_label",
          "functional_class",
          "canonical_id",
          "color"
        ),
      by = "group_id"
    ) |>
    dplyr::filter(.data$n_plots_presence >= as.integer(min_plots_presence)) |>
    dplyr::arrange(dplyr::desc(.data$n_plots_presence), .data$group_id)

  out <- plot_base[, keys, drop = FALSE]
  for (gid in active_groups$group_id) {
    sub_g <- visit_grp[
      visit_grp$group_id == gid,
      c(keys, "cov_sum"),
      drop = FALSE
    ]
    joined <- dplyr::left_join(out[, keys, drop = FALSE], sub_g, by = keys)
    cov_vec <- ifelse(
      is_surveyed,
      dplyr::coalesce(as.numeric(joined$cov_sum), 0.0),
      NA_real_
    )
    out[[paste0(col_prefix, gid)]] <- cov_vec
  }

  list(
    plot_targets = out,
    active_groups = active_groups
  )
}
