#!/usr/bin/env Rscript
# Generalized dissimilarity modelling and compositional reassembly

# =============================================================================
# 1. Study settings and dependencies
# =============================================================================


# Fixed study settings; 
GDM_SEED <- 20260708L
GDM_FIT_SITE_LIMIT <- 900L
GDM_PERMUTATIONS <- 99L
GDM_PAIR_FRACTION <- 0.05
GDM_CV_TESTS <- 20L
GDM_CV_TRAIN_PROPORTION <- 0.80
GDM_CORES <- min(10L, parallel::detectCores(logical = FALSE))
# Permutation selection runs in parallel.

required_packages <- c("terra", "dplyr", "tidyr", "readr", "gdm", "FNN",
                       "vegan", "tibble", "stringr")
# Study versions, same order: 1.9.1,1.1.4,1.3.1,2.1.5,1.6.0.7,1.1.4.1,
# 2.7.1,3.3.0,1.6.0. Install dependencies before execution.
load_packages <- function() {
  missing <- required_packages[!vapply(required_packages, requireNamespace,
                                       logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(for (p in required_packages) library(p, character.only = TRUE))
}
require_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(label, " lacks columns: ", paste(missing, collapse = ", "))
}

run_analysis <- function(input_dir, output_dir) {
  set.seed(GDM_SEED)
  terraOptions(progress = 0, memfrac = 0.75)
  tables_dir <- file.path(output_dir, "tables")
  models_dir <- file.path(output_dir, "models")
  diagnostics_dir <- file.path(output_dir, "diagnostics")
  maps_dir <- file.path(output_dir, "maps")
  for (d in c(tables_dir, models_dir,
              diagnostics_dir, maps_dir)) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  range_elevation_summary_file <- file.path(tables_dir, "species_range_elevation.csv")
  change_summary_file <- file.path(tables_dir, "species_range_change.csv")
  binary_validation_file <- file.path(diagnostics_dir, "binary_presence_validation.csv")
  species_master <- read_csv(file.path(input_dir, "species_master.csv"), show_col_types = FALSE)
  sdm_predictor_selection <- read_csv(file.path(input_dir, "predictor_selection.csv"), show_col_types = FALSE)
  environment_metadata <- read_csv(file.path(input_dir, "environmental_variables.csv"), show_col_types = FALSE)
  require_columns(species_master, c("raster_name", "common_name_clean", "scientific_name"), "species_master.csv")
  require_columns(sdm_predictor_selection, c("species_slug", "guild", "predictor", "selected", "candidate_rank"),
                  "predictor_selection.csv")
  require_columns(environment_metadata, c("predictor_code", "description"), "environmental_variables.csv")
  if (anyDuplicated(species_master$raster_name) || anyDuplicated(species_master$common_name_clean) ||
      anyNA(species_master[c("raster_name", "common_name_clean", "scientific_name")])) stop("Invalid taxon identifiers.")
  if (!is.logical(sdm_predictor_selection$selected) || anyNA(sdm_predictor_selection$selected)) {
    stop("selected must be TRUE/FALSE.")
  }
  scenarios <- c("current", "SSP245", "SSP585")
  future_scenarios <- setdiff(scenarios, "current")
  scenario_tokens <- c(current = "current", SSP245 = "ssp245_2050", SSP585 = "ssp585_2050")
  environment_dirs <- setNames(file.path(input_dir, "environment", unname(scenario_tokens)), scenarios)
  elevation_file <- file.path(environment_dirs[["current"]], "elevation.tif")
  gdm_fit_site_limit <- GDM_FIT_SITE_LIMIT
  gdm_varimp_permutations <- GDM_PERMUTATIONS
  gdm_varimp_pair_fraction <- GDM_PAIR_FRACTION
  gdm_cv_tests <- GDM_CV_TESTS
  gdm_cv_train_proportion <- GDM_CV_TRAIN_PROPORTION
  gdm_parallel_cores <- GDM_CORES
  gdm_future_scenarios <- future_scenarios
  # =============================================================================
  # 2. Candidate predictors and matching SDM inputs
  # =============================================================================

  gdm_candidate_registry <- sdm_predictor_selection %>%
    filter(.data$selected) %>%
    group_by(.data$predictor) %>%
    summarise(
      n_species = n_distinct(.data$species_slug),
      n_guilds = n_distinct(.data$guild),
      best_species_rank = min(.data$candidate_rank),
      mean_species_rank = mean(.data$candidate_rank),
      .groups = "drop"
    ) %>%
    arrange(
      desc(.data$n_species),
      .data$best_species_rank,
      .data$predictor
    )
  gdm_candidate_predictor_union <- gdm_candidate_registry$predictor

  gdm_manifest <- bind_rows(lapply(scenarios, function(scenario) {
    paths <- list.files(environment_dirs[[scenario]], pattern = "\\.tif$", full.names = TRUE)
    tibble(scenario = scenario, predictor = tools::file_path_sans_ext(basename(paths)),
           path = normalizePath(paths, winslash = "/", mustWork = TRUE), exists_in_project = file.exists(paths))
  }))
  scenario_predictor_sets <- split(gdm_manifest$predictor, gdm_manifest$scenario)
  if (
    any(vapply(scenario_predictor_sets, length, integer(1)) != 44L) ||
      !all(vapply(
        scenario_predictor_sets[-1],
        setequal,
        logical(1),
        y = scenario_predictor_sets[[1]]
      ))
  ) {
    stop(
      "The local SDM environment must contain the same 44 predictors in all three scenarios.",
      call. = FALSE
    )
  }

  missing_gdm_candidates <- setdiff(
    gdm_candidate_predictor_union,
    scenario_predictor_sets[["current"]]
  )
  if (length(missing_gdm_candidates) > 0) {
    stop(
      "SDM-selected predictors are missing from the environment: ",
      paste(missing_gdm_candidates, collapse = ", "),
      call. = FALSE
    )
  }
  prediction_folder_aliases <- c(
    "Barking deer" = "northern_red_muntjac",
    "Elephant" = "asian_elephant",
    "Grey mongoose" = "indian_grey_mongoose",
    "Hanuman langur" = "himalayan_grey_langur"
  )

  slugify_species <- function(x) {
    x %>%
      str_to_lower() %>%
      str_replace_all("[^a-z0-9]+", "_") %>%
      str_replace_all("^_|_$", "")
  }


  # Retain the source taxon order; it determines species-matrix column order.
  if (!"prediction_folder" %in% names(species_master)) {
    species_master <- species_master %>% mutate(prediction_folder = if_else(
      common_name_clean %in% names(prediction_folder_aliases),
      unname(prediction_folder_aliases[common_name_clean]), slugify_species(common_name_clean)))
  }
  for (scenario in scenarios) for (product in c("binary", "suitability")) {
    product_token <- if (product == "binary") "binary_maxsss" else "ensemble_suitability"
    paths <- file.path(input_dir, "predictions", species_master$prediction_folder,
      paste0(species_master$prediction_folder, "_", scenario_tokens[[scenario]], "_", product_token, ".tif"))
    # Only current suitability is needed for the binary-coding diagnostic.
    if ((product == "binary" || scenario == "current") && any(!file.exists(paths))) {
      stop("Missing SDM inputs: ", paste(paths[!file.exists(paths)], collapse = ", "))
    }
    species_master[[paste0(product, "_path_", scenario)]] <- paths
  }
  species_lookup <- species_master %>%
    mutate(species_col = make.names(common_name_clean, unique = TRUE), species_order = row_number()) %>%
    select(species_order, raster_name, common_name_clean, scientific_name, species_col)
  write_csv(species_lookup, file.path(tables_dir, "species_lookup.csv"))
  # All file references are absolute, allowing execution from any working directory.
  input_path <- function(path) normalizePath(path, winslash = "/", mustWork = TRUE)

  # =============================================================================
  # 3. Validate binary coding and build aligned community matrices
  # =============================================================================

  align_to_template <- function(r, template, method = "near") {
    if (!terra::same.crs(r, template)) {
      r <- terra::project(r, template, method = method)
    }
    if (!terra::compareGeom(r, template, stopOnError = FALSE, crs = TRUE)) {
      r <- terra::resample(r, template, method = method)
    }
    r
  }

  binary_path_for <- function(row, scenario) {
    column_name <- paste0("binary_path_", scenario)
    row[[column_name]]
  }

  read_binary_layer <- function(r, template = NULL, layer_name = NULL) {
    if (!is.null(template)) {
      r <- align_to_template(r, template, method = "near")
    }
    observed_values <- sort(unique(na.omit(values(r, mat = FALSE))))
    if (!all(observed_values %in% c(0, 1))) {
      stop(
        "A MaxSSS binary raster contains values other than 0, 1, and NA: ",
        paste(observed_values, collapse = ", "),
        call. = FALSE
      )
    }
    out <- terra::ifel(is.na(r), NA, terra::ifel(r == 1, 1, 0))
    if (!is.null(layer_name)) {
      names(out) <- layer_name
    }
    out
  }

  message("Building recoded binary SDM stacks...")
  template_path <- input_path(species_master$binary_path_current[[1]])
  template <- rast(template_path)


  sdm_stacks <- setNames(vector("list", length(scenarios)), scenarios)
  for (scenario in scenarios) {
    scenario_layers <- lapply(seq_len(nrow(species_master)), function(i) {
      source_raster <- rast(binary_path_for(species_master[i, ], scenario))
      read_binary_layer(source_raster, template, species_lookup$species_col[[i]])
    })
    sdm_stacks[[scenario]] <- rast(scenario_layers)
    names(sdm_stacks[[scenario]]) <- species_lookup$species_col
  }
  template_mask <- !is.na(values(template, mat = FALSE))
  mask_mismatches <- unlist(lapply(scenarios, function(scenario) {
    scenario_values <- values(sdm_stacks[[scenario]], mat = TRUE)
    vapply(seq_len(ncol(scenario_values)), function(layer_index) {
      sum(is.na(scenario_values[, layer_index]) != !template_mask)
    }, numeric(1))
  }), use.names = FALSE)
  if (any(mask_mismatches > 0)) {
    stop(
      "At least one aligned binary raster has a different analysis-domain mask ",
      "from the current template.",
      call. = FALSE
    )
  }

  valid_cells <- which(!is.na(values(sdm_stacks$current[[1]], mat = FALSE)))
  cell_xy <- as_tibble(xyFromCell(template, valid_cells), .name_repair = "minimal") %>%
    rename(x = x, y = y)

  dem <- rast(elevation_file)
  if (!terra::compareGeom(dem, template, stopOnError = FALSE, crs = TRUE)) {
    stop(
      "The SDM elevation raster does not exactly match the prediction grid.",
      call. = FALSE
    )
  }
  names(dem) <- "elevation_m"
  elevation_values <- values(dem, mat = FALSE)[valid_cells]

  elevation_band_width <- 500
  elevation_band_min <- floor(elevation_values / elevation_band_width) * elevation_band_width
  elevation_band_max <- elevation_band_min + elevation_band_width
  elevation_band <- paste0(elevation_band_min, "-", elevation_band_max, " m")
  elevation_band <- factor(elevation_band, levels = unique(elevation_band[order(elevation_band_min)]))

  cell_metadata <- tibble(
    cell_id = valid_cells,
    x = cell_xy$x,
    y = cell_xy$y,
    elevation_m = elevation_values,
    elevation_band_min_m = elevation_band_min,
    elevation_band_max_m = elevation_band_max,
    elevation_band = as.character(elevation_band)
  )

  community_matrices <- lapply(sdm_stacks, function(stack) {
    mat <- values(stack, mat = TRUE)[valid_cells, , drop = FALSE]
    storage.mode(mat) <- "integer"
    mat
  })

  cell_area_km2 <- values(cellSize(template, unit = "km"), mat = FALSE)[valid_cells]

  # =============================================================================
  # 4. Species ranges and elevation changes
  # =============================================================================

  summarise_species_range <- function(scenario, species_index) {
    present <- community_matrices[[scenario]][, species_index] == 1
    occupied_elevation <- elevation_values[present & is.finite(elevation_values)]
    quantile_or_na <- function(probability) {
      if (length(occupied_elevation) == 0) return(NA_real_)
      unname(quantile(occupied_elevation, probability, na.rm = TRUE))
    }
    tibble(
      raster_name = species_master$raster_name[[species_index]],
      common_name_clean = species_master$common_name_clean[[species_index]],
      scenario = scenario,
      present_cells = sum(present, na.rm = TRUE),
      present_area_km2_approx = sum(cell_area_km2[present], na.rm = TRUE),
      elev_min_m = if (length(occupied_elevation) == 0) NA_real_ else min(occupied_elevation),
      elev_q10_m = quantile_or_na(0.10),
      elev_mean_m = if (length(occupied_elevation) == 0) NA_real_ else mean(occupied_elevation),
      elev_median_m = quantile_or_na(0.50),
      elev_q90_m = quantile_or_na(0.90),
      elev_max_m = if (length(occupied_elevation) == 0) NA_real_ else max(occupied_elevation)
    )
  }

  range_elevation_summary <- bind_rows(lapply(scenarios, function(scenario) {
    bind_rows(lapply(seq_len(nrow(species_master)), function(species_index) {
      summarise_species_range(scenario, species_index)
    }))
  })) %>%
    mutate(
      scenario = factor(scenario, levels = scenarios),
      species_order = match(raster_name, species_master$raster_name)
    ) %>%
    arrange(species_order, scenario) %>%
    mutate(scenario = as.character(scenario)) %>%
    select(-species_order)
  write_csv(range_elevation_summary, range_elevation_summary_file)

  range_elevation_lookup <- range_elevation_summary %>%
    select(raster_name, scenario, elev_mean_m, elev_median_m)

  change_summary <- bind_rows(lapply(future_scenarios, function(scenario) {
    bind_rows(lapply(seq_len(nrow(species_master)), function(species_index) {
      current_presence <- community_matrices$current[, species_index] == 1
      future_presence <- community_matrices[[scenario]][, species_index] == 1
      lost <- current_presence & !future_presence
      gained <- !current_presence & future_presence
      stable <- current_presence & future_presence
      current_count <- sum(current_presence, na.rm = TRUE)
      future_count <- sum(future_presence, na.rm = TRUE)
      current_elevation <- range_elevation_lookup %>%
        filter(
          raster_name == species_master$raster_name[[species_index]],
          .data$scenario == "current"
        )
      future_elevation <- range_elevation_lookup %>%
        filter(
          raster_name == species_master$raster_name[[species_index]],
          .data$scenario == !!scenario
        )
      tibble(
        raster_name = species_master$raster_name[[species_index]],
        common_name_clean = species_master$common_name_clean[[species_index]],
        scenario = scenario,
        current_cells = current_count,
        future_cells = future_count,
        loss_cells = sum(lost, na.rm = TRUE),
        gain_cells = sum(gained, na.rm = TRUE),
        stable_cells = sum(stable, na.rm = TRUE),
        net_change_cells = future_count - current_count,
        net_change_pct_of_current = if_else(
          current_count > 0,
          100 * (future_count - current_count) / current_count,
          NA_real_
        ),
        loss_area_km2_approx = sum(cell_area_km2[lost], na.rm = TRUE),
        gain_area_km2_approx = sum(cell_area_km2[gained], na.rm = TRUE),
        mean_elevation_shift_m = future_elevation$elev_mean_m - current_elevation$elev_mean_m,
        median_elevation_shift_m = future_elevation$elev_median_m - current_elevation$elev_median_m
      )
    }))
  })) %>%
    mutate(
      scenario = factor(scenario, levels = future_scenarios),
      species_order = match(raster_name, species_master$raster_name)
    ) %>%
    arrange(species_order, scenario) %>%
    mutate(scenario = as.character(scenario)) %>%
    select(-species_order)
  write_csv(change_summary, change_summary_file)

  message("Validating MaxSSS binary predictions against ensemble suitability...")
  binary_validation <- bind_rows(lapply(seq_len(nrow(species_master)), function(i) {
    binary_values <- community_matrices$current[, i]
    suitability_path <- input_path(species_master$suitability_path_current[[i]])
    suitability <- align_to_template(rast(suitability_path), template, method = "bilinear")
    suitability_values <- values(suitability, mat = FALSE)[valid_cells]
    presence_suitability <- suitability_values[binary_values == 1]
    absence_suitability <- suitability_values[binary_values == 0]
    tibble(
      raster_name = species_master$raster_name[[i]],
      common_name_clean = species_master$common_name_clean[[i]],
      binary_path_current = species_master$binary_path_current[[i]],
      ensemble_path_current = species_master$suitability_path_current[[i]],
      presence_value = 1,
      absence_values = "0",
      mean_suitability_presence_cells = mean(presence_suitability, na.rm = TRUE),
      mean_suitability_absence_cells = mean(absence_suitability, na.rm = TRUE),
      median_suitability_presence_cells = median(presence_suitability, na.rm = TRUE),
      median_suitability_absence_cells = median(absence_suitability, na.rm = TRUE),
      presence_mean_exceeds_absence_mean = mean(
        presence_suitability,
        na.rm = TRUE
      ) > mean(absence_suitability, na.rm = TRUE)
    )
  }))
  if (!all(binary_validation$presence_mean_exceeds_absence_mean)) {
    warning(
      "Some current binary layers do not have higher mean ensemble suitability ",
      "in presence cells; inspect binary_presence_validation.csv.",
      call. = FALSE
    )
  }
  write_csv(binary_validation, binary_validation_file)

  # =============================================================================
  # 5. Cell-level richness, temporal turnover and elevation profiles
  # =============================================================================

  make_template_raster <- function(cell_values, raster_name) {
    all_values <- rep(NA_real_, ncell(template))
    all_values[valid_cells] <- cell_values
    r <- setValues(template[[1]], all_values)
    names(r) <- raster_name
    r
  }

  safe_ratio <- function(numerator, denominator) {
    out <- numerator / denominator
    out[!is.finite(out)] <- NA_real_
    out
  }

  message("Calculating richness, range replacement, and direct turnover...")
  current_matrix <- community_matrices$current
  current_richness <- rowSums(current_matrix, na.rm = TRUE)
  current_richness_raster <- make_template_raster(current_richness, "richness_current")
  writeRaster(
    current_richness_raster,
    file.path(maps_dir, "richness_current.tif"),
    overwrite = TRUE
  )

  direct_turnover_list <- list()

  for (scenario in future_scenarios) {
    future_matrix <- community_matrices[[scenario]]
    future_richness <- rowSums(future_matrix, na.rm = TRUE)
    stable_species <- rowSums(current_matrix == 1 & future_matrix == 1, na.rm = TRUE)
    lost_species <- rowSums(current_matrix == 1 & future_matrix == 0, na.rm = TRUE)
    gained_species <- rowSums(current_matrix == 0 & future_matrix == 1, na.rm = TRUE)

    sorensen <- safe_ratio(lost_species + gained_species, 2 * stable_species + lost_species + gained_species)
    beta_sim <- safe_ratio(pmin(lost_species, gained_species), stable_species + pmin(lost_species, gained_species))
    beta_sne <- sorensen - beta_sim
    beta_sne[beta_sne < 0 & beta_sne > -1e-10] <- 0

    scenario_table <- cell_metadata %>%
      transmute(
        cell_id, x, y, elevation_m, elevation_band_min_m, elevation_band_max_m,
        elevation_band,
        scenario = scenario,
        richness_current = current_richness,
        richness_future = future_richness,
        richness_change = future_richness - current_richness,
        stable_species = stable_species,
        lost_species = lost_species,
        gained_species = gained_species,
        sorensen_turnover = sorensen,
        simpson_replacement = beta_sim,
        nestedness_component = beta_sne
      )
    direct_turnover_list[[scenario]] <- scenario_table

    raster_specs <- list(
      future_richness = future_richness,
      richness_change = future_richness - current_richness,
      stable_species = stable_species,
      lost_species = lost_species,
      gained_species = gained_species,
      sorensen_turnover = sorensen,
      simpson_replacement = beta_sim,
      nestedness_component = beta_sne
    )

    for (metric in names(raster_specs)) {
      r <- make_template_raster(raster_specs[[metric]], paste0(metric, "_", scenario))
      writeRaster(
        r,
        file.path(maps_dir, paste0(metric, "_", scenario, ".tif")),
        overwrite = TRUE
      )
    }
  }

  direct_turnover <- bind_rows(direct_turnover_list)
  write_csv(direct_turnover, file.path(tables_dir, "cellwise_direct_turnover.csv"))

  elevation_summary <- direct_turnover %>%
    group_by(scenario, elevation_band_min_m, elevation_band_max_m, elevation_band) %>%
    summarise(
      n_cells = n(),
      mean_elevation_m = mean(elevation_m, na.rm = TRUE),
      richness_current_mean = mean(richness_current, na.rm = TRUE),
      richness_future_mean = mean(richness_future, na.rm = TRUE),
      richness_change_mean = mean(richness_change, na.rm = TRUE),
      richness_change_median = median(richness_change, na.rm = TRUE),
      sorensen_turnover_mean = mean(sorensen_turnover, na.rm = TRUE),
      sorensen_turnover_median = median(sorensen_turnover, na.rm = TRUE),
      simpson_replacement_mean = mean(simpson_replacement, na.rm = TRUE),
      nestedness_component_mean = mean(nestedness_component, na.rm = TRUE),
      .groups = "drop"
    )

  write_csv(elevation_summary, file.path(tables_dir, "elevation_band_summary.csv"))

  # =============================================================================
  # 6. Ordered collinearity screen and reproducible site-pair sampling
  # =============================================================================

  load_predictor_stack <- function(scenario, selected_predictors = NULL) {
    scenario_manifest <- gdm_manifest %>%
      filter(.data$scenario == !!scenario, .data$exists_in_project)

    if (!is.null(selected_predictors)) {
      scenario_manifest <- scenario_manifest %>%
        filter(.data$predictor %in% selected_predictors) %>%
        mutate(predictor = factor(.data$predictor, levels = selected_predictors)) %>%
        arrange(.data$predictor)
    } else {
      scenario_manifest <- scenario_manifest %>%
        arrange(.data$predictor)
    }

    if (!is.null(selected_predictors) && nrow(scenario_manifest) != length(selected_predictors)) {
      stop(
        "The ", scenario, " SDM stack is missing a requested GDM predictor.",
        call. = FALSE
      )
    }

    layers <- lapply(seq_len(nrow(scenario_manifest)), function(i) {
      r <- rast(input_path(scenario_manifest$path[[i]]))
      if (!terra::compareGeom(r, template, stopOnError = FALSE, crs = TRUE)) {
        stop(
          "SDM predictor geometry differs from the prediction grid: ",
          scenario_manifest$path[[i]],
          call. = FALSE
        )
      }
      names(r) <- as.character(scenario_manifest$predictor[[i]])
      r
    })
    stack <- rast(layers)
    names(stack) <- as.character(scenario_manifest$predictor)
    stack
  }

  current_predictors_all <- load_predictor_stack(
    "current",
    gdm_candidate_predictor_union
  )
  candidate_predictor_values <- values(current_predictors_all, mat = TRUE)[valid_cells, , drop = FALSE]

  predictor_value_audit <- tibble(
    predictor = colnames(candidate_predictor_values),
    finite_cells = vapply(
      seq_len(ncol(candidate_predictor_values)),
      function(i) sum(is.finite(candidate_predictor_values[, i])),
      numeric(1)
    ),
    unique_finite_values = vapply(
      seq_len(ncol(candidate_predictor_values)),
      function(i) length(unique(candidate_predictor_values[is.finite(candidate_predictor_values[, i]), i])),
      numeric(1)
    )
  )
  finite_predictors <- predictor_value_audit %>%
    filter(.data$finite_cells > 100, .data$unique_finite_values > 1) %>%
    pull(predictor)
  predictor_order <- gdm_candidate_predictor_union[
    gdm_candidate_predictor_union %in% finite_predictors
  ]

  select_predictors_by_correlation <- function(values_matrix, ordered_names, threshold = 0.80) {
    selected <- character(0)
    dropped <- tibble(
      predictor = character(),
      dropped_due_to = character(),
      abs_correlation = numeric()
    )

    for (predictor in ordered_names) {
      if (length(selected) == 0) {
        selected <- c(selected, predictor)
        next
      }
      predictor_values <- values_matrix[, predictor]
      corrs <- vapply(selected, function(kept) {
        suppressWarnings(abs(cor(
          predictor_values,
          values_matrix[, kept],
          method = "spearman",
          use = "pairwise.complete.obs"
        )))
      }, numeric(1))
      max_corr <- max(corrs, na.rm = TRUE)
      if (is.finite(max_corr) && max_corr >= threshold) {
        dropped <- bind_rows(
          dropped,
          tibble(
            predictor = predictor,
            dropped_due_to = names(which.max(corrs)),
            abs_correlation = max_corr
          )
        )
      } else {
        selected <- c(selected, predictor)
      }
    }

    list(selected = selected, dropped = dropped)
  }

  screening <- select_predictors_by_correlation(
    candidate_predictor_values[, predictor_order, drop = FALSE],
    predictor_order,
    threshold = 0.80
  )
  candidate_gdm_predictors <- screening$selected
  write_csv(screening$dropped, file.path(diagnostics_dir, "gdm_predictors_dropped_collinearity.csv"))
  write_csv(
    gdm_candidate_registry %>%
      left_join(predictor_value_audit, by = "predictor") %>%
      left_join(screening$dropped, by = "predictor") %>%
      mutate(
        correlation_threshold = 0.80,
        correlation_method = "Spearman",
        gdm_candidate_status = case_when(
          .data$predictor %in% candidate_gdm_predictors ~ "Retained after correlation screen",
          .data$predictor %in% finite_predictors ~ "Removed by ordered correlation screen",
          TRUE ~ "Removed: insufficient finite variation"
        )
      ),
    file.path(diagnostics_dir, "gdm_candidate_predictor_registry.csv")
  )

  if (length(candidate_gdm_predictors) < 2) {
    stop("Fewer than two GDM predictors remained after screening.", call. = FALSE)
  }

  current_predictors_candidates <- load_predictor_stack("current", candidate_gdm_predictors)
  predictor_values_current <- values(current_predictors_candidates, mat = TRUE)[valid_cells, , drop = FALSE]

  eligible_gdm_rows <- which(
    current_richness >= 1 &
      complete.cases(predictor_values_current) &
      is.finite(cell_metadata$x) &
      is.finite(cell_metadata$y)
  )

  gdm_fit_sites <- min(gdm_fit_site_limit, length(eligible_gdm_rows))
  sampled_rows <- sort(sample(eligible_gdm_rows, gdm_fit_sites))

  bio_sample <- bind_cols(
    cell_metadata[sampled_rows, c("cell_id", "x", "y")],
    as_tibble(current_matrix[sampled_rows, , drop = FALSE], .name_repair = "minimal")
  ) %>%
    mutate(site = paste0("cell_", cell_id)) %>%
    relocate(site, x, y)

  pred_sample <- bind_cols(
    cell_metadata[sampled_rows, c("cell_id", "x", "y")],
    as_tibble(
      predictor_values_current[sampled_rows, candidate_gdm_predictors, drop = FALSE],
      .name_repair = "minimal"
    )
  ) %>%
    mutate(site = paste0("cell_", cell_id)) %>%
    relocate(site, x, y)

  message("Formatting GDM site-pair table for ", gdm_fit_sites, " sampled cells...")
  site_pair_table <- formatsitepair(
    bioData = as.data.frame(bio_sample %>% select(-cell_id)),
    bioFormat = 1,
    dist = "bray",
    abundance = FALSE,
    siteColumn = "site",
    XColumn = "x",
    YColumn = "y",
    predData = as.data.frame(pred_sample %>% select(-cell_id)),
    weightType = "richness",
    sppFilter = 1,
    verbose = TRUE
  )
  site_pair_table <- na.omit(site_pair_table)
  coordinate_key <- function(x, y) sprintf("%.10f|%.10f", x, y)
  class(site_pair_table) <- c("gdmData", "data.frame")

  subset_site_pair_predictors <- function(sp_table, predictors) {
    result <- as.data.frame(sp_table)[, c(
      names(sp_table)[1:6],
      paste0("s1.", predictors),
      paste0("s2.", predictors)
    )]
    class(result) <- c("gdmData", "data.frame")
    result
  }

  # Preserve this diagnostic sample and its position in the random sequence
  # before permutation selection; removing it would change the random stream.
  site_pair_table_sample <- as_tibble(site_pair_table)
  site_pair_table_sample <- slice_sample(
    site_pair_table_sample,
    n = min(10000, nrow(site_pair_table_sample))
  )
  write_csv(
    site_pair_table_sample,
    file.path(diagnostics_dir, "gdm_site_pair_table_sample.csv")
  )

  message("Fitting initial candidate GDM...")
  gdm_initial_model <- gdm(
    site_pair_table,
    geo = FALSE
  )

  # =============================================================================
  # 7. Backward permutation selection and final model calibration
  # =============================================================================


  saveRDS(gdm_initial_model, file.path(models_dir, "gdm_initial_model.rds"))
  varimp_file <- file.path(models_dir, "gdm_variable_importance.rds")
  cv_file <- file.path(models_dir, "gdm_crossvalidation.rds")
  message("Running backward permutation selection...")
  gdm_varimp <- gdm.varImp(
    site_pair_table, geo = FALSE, predSelect = TRUE, nPerm = gdm_varimp_permutations,
    pValue = 0.05, parallel = TRUE, cores = gdm_parallel_cores,
    sampleSites = 1, sampleSitePairs = gdm_varimp_pair_fraction
  )
  importance_matrix <- gdm_varimp[["Predictor Importance"]]
  p_value_matrix <- gdm_varimp[["Predictor p-values"]]
  convergence_matrix <- gdm_varimp[["Model Convergence"]]
  final_selection_column <- ncol(importance_matrix)
  permutation_selected_predictors <- rownames(importance_matrix)[
    !is.na(importance_matrix[, final_selection_column])
  ]
  if (length(permutation_selected_predictors) < 1) {
    stop("Permutation selection retained no GDM predictors.", call. = FALSE)
  }

  selected_predictors <- permutation_selected_predictors
  site_pair_table_final <- subset_site_pair_predictors(site_pair_table, selected_predictors)
  message("Refitting final GDM with ", length(selected_predictors), " retained predictors...")
  gdm_model <- gdm(
    site_pair_table_final,
    geo = FALSE
  )

  # gdm.varImp can retain a significant predictor that receives a zero I-spline
  # contribution when the selected set is refitted to all site pairs. Remove such
  # terms so the reported final model and transformed raster space are identical.
  refit_coefficient_groups <- rep(gdm_model$predictors, gdm_model$splines)
  refit_coefficient_sums <- tapply(
    gdm_model$coefficients,
    refit_coefficient_groups,
    sum
  )
  zero_final_refit_predictors <- names(refit_coefficient_sums)[
    !is.finite(refit_coefficient_sums) |
      refit_coefficient_sums <= sqrt(.Machine$double.eps)
  ]
  if (length(zero_final_refit_predictors) > 0) {
    message(
      "Removing zero-contribution predictor(s) after final refit: ",
      paste(zero_final_refit_predictors, collapse = ", ")
    )
    selected_predictors <- setdiff(
      selected_predictors,
      zero_final_refit_predictors
    )
    site_pair_table_final <- subset_site_pair_predictors(
      site_pair_table,
      selected_predictors
    )
    gdm_model <- gdm(site_pair_table_final, geo = FALSE)
  }
  saveRDS(gdm_model, file.path(models_dir, "gdm_final_model.rds"))
  saveRDS(
    site_pair_table_final,
    file.path(models_dir, "gdm_site_pairs.rds")
  )

  # =============================================================================
  # 8. Repeated whole-site validation conditional on predictor selection
  # =============================================================================

  weighted_binomial_deviance <- function(observed, predicted, weights) {
    epsilon <- 1e-12
    predicted <- pmin(pmax(predicted, epsilon), 1 - epsilon)
    term_present <- ifelse(observed == 0, 0, observed * log(observed / predicted))
    term_absent <- ifelse(
      observed == 1,
      0,
      (1 - observed) * log((1 - observed) / (1 - predicted))
    )
    2 * sum(weights * (term_present + term_absent), na.rm = TRUE)
  }

  weighted_pearson <- function(x, y, weights) {
    mean_x <- weighted.mean(x, weights, na.rm = TRUE)
    mean_y <- weighted.mean(y, weights, na.rm = TRUE)
    covariance <- sum(weights * (x - mean_x) * (y - mean_y), na.rm = TRUE)
    variance_x <- sum(weights * (x - mean_x)^2, na.rm = TRUE)
    variance_y <- sum(weights * (y - mean_y)^2, na.rm = TRUE)
    covariance / sqrt(variance_x * variance_y)
  }

  run_site_level_crossvalidation <- function(
      sp_table,
      train_proportion,
      n_repetitions,
      seed = 20260709) {
    site1_key <- coordinate_key(sp_table$s1.xCoord, sp_table$s1.yCoord)
    site2_key <- coordinate_key(sp_table$s2.xCoord, sp_table$s2.yCoord)
    site_keys <- unique(c(site1_key, site2_key))
    site1_id <- match(site1_key, site_keys)
    site2_id <- match(site2_key, site_keys)
    n_test_sites <- round(length(site_keys) * (1 - train_proportion))
    set.seed(seed)

    repetitions <- lapply(seq_len(n_repetitions), function(repetition) {
      test_sites <- sample(seq_along(site_keys), n_test_sites, replace = FALSE)
      is_test_pair <- site1_id %in% test_sites & site2_id %in% test_sites
      is_train_pair <- !site1_id %in% test_sites & !site2_id %in% test_sites
      train_table <- sp_table[is_train_pair, , drop = FALSE]
      test_table <- sp_table[is_test_pair, , drop = FALSE]
      class(train_table) <- c("gdmData", "data.frame")
      class(test_table) <- c("gdmData", "data.frame")

      train_model <- gdm(train_table, geo = FALSE)
      predicted <- predict(train_model, test_table)
      observed <- test_table$distance
      weights <- test_table$weights
      null_prediction <- rep(weighted.mean(observed, weights), length(observed))
      test_model_deviance <- weighted_binomial_deviance(observed, predicted, weights)
      test_null_deviance <- weighted_binomial_deviance(observed, null_prediction, weights)

      tibble(
        repetition = repetition,
        n_train_sites = length(site_keys) - n_test_sites,
        n_test_sites = n_test_sites,
        n_train_pairs = nrow(train_table),
        n_test_pairs = nrow(test_table),
        train_deviance_explained_pct = train_model$explained,
        test_deviance_explained_pct = 100 *
          (test_null_deviance - test_model_deviance) / test_null_deviance,
        test_null_deviance = test_null_deviance,
        test_model_deviance = test_model_deviance,
        weighted_mean_error = weighted.mean(observed - predicted, weights),
        weighted_mean_absolute_error = weighted.mean(abs(observed - predicted), weights),
        weighted_rmse = sqrt(weighted.mean((observed - predicted)^2, weights)),
        weighted_observed_predicted_correlation = weighted_pearson(
          observed,
          predicted,
          weights
        )
      )
    }) %>% bind_rows()

    list(
      method = "Repeated whole-site holdout with weighted intercept-only test null",
      seed = seed,
      train_proportion = train_proportion,
      predictors = sub(
        "^s1\\.",
        "",
        grep("^s1\\.", names(sp_table)[-(1:6)], value = TRUE)
      ),
      repetitions = repetitions
    )
  }

  # The same site cannot occur in both the training and test pair sets.
  # The selected predictor set is held fixed across validation repetitions.
  gdm_cv <- run_site_level_crossvalidation(site_pair_table_final,
    train_proportion = gdm_cv_train_proportion, n_repetitions = gdm_cv_tests)
  saveRDS(gdm_varimp, varimp_file)
  saveRDS(gdm_cv, cv_file)

  # =============================================================================
  # 9. Predictor contributions, fit and holdout diagnostics
  # =============================================================================

  coefficient_sums <- function(model) {
    groups <- rep(model$predictors, model$splines)
    tapply(model$coefficients, groups, sum)
  }
  initial_coefficient_sums <- coefficient_sums(gdm_initial_model)
  final_coefficient_sums <- coefficient_sums(gdm_model)

  fit_metrics <- tibble(
    fitted_mean_absolute_error = mean(abs(gdm_model$observed - gdm_model$predicted), na.rm = TRUE),
    fitted_rmse = sqrt(mean((gdm_model$observed - gdm_model$predicted)^2, na.rm = TRUE)),
    fitted_observed_predicted_correlation = cor(gdm_model$observed, gdm_model$predicted, use = "complete.obs")
  )

  predictor_label_for <- function(predictor) {
    scale_code <- str_match(predictor, "_(s03|s09|s21)$")[, 2]
    base_code <- str_remove(predictor, "_(s03|s09|s21)$")
    description <- environment_metadata %>%
      filter(.data$predictor_code == base_code) %>%
      pull(description)
    if (length(description) != 1) {
      return(predictor)
    }
    if (is.na(scale_code)) {
      return(description)
    }
    scale_label <- c(s03 = "3-km", s09 = "9-km", s21 = "21-km")[[scale_code]]
    paste0(description, " (", scale_label, " window)")
  }
  predictor_labels <- setNames(
    vapply(candidate_gdm_predictors, predictor_label_for, character(1)),
    candidate_gdm_predictors
  )

  decision_statistics <- lapply(candidate_gdm_predictors, function(predictor) {
    if (!predictor %in% rownames(importance_matrix)) {
      return(tibble(
        predictor = predictor,
        selection_round = 0L,
        importance_pct_decrease_deviance = 0,
        permutation_p_value = NA_real_,
        fitted_permutations = 0
      ))
    }
    tested_columns <- which(!is.na(importance_matrix[predictor, ]))
    decision_column <- max(tested_columns)
    tibble(
      predictor = predictor,
      selection_round = decision_column,
      importance_pct_decrease_deviance = importance_matrix[predictor, decision_column],
      permutation_p_value = p_value_matrix[predictor, decision_column],
      fitted_permutations = convergence_matrix[predictor, decision_column]
    )
  }) %>% bind_rows()

  predictor_statistics <- tibble(predictor = candidate_gdm_predictors) %>%
    left_join(decision_statistics, by = "predictor") %>%
    mutate(
      predictor_label = unname(predictor_labels[predictor]),
      status = case_when(
        predictor %in% selected_predictors ~ "Retained in final model",
        predictor %in% zero_final_refit_predictors ~
          "Excluded after final refit: zero I-spline contribution",
        predictor %in% rownames(importance_matrix) ~ "Excluded by permutation selection",
        TRUE ~ "Excluded: zero I-spline contribution in permutation assessment"
      ),
      initial_ispline_coefficient_sum = as.numeric(initial_coefficient_sums[predictor]),
      final_ispline_coefficient_sum = as.numeric(final_coefficient_sums[predictor]),
      final_relative_contribution_pct = 100 * final_ispline_coefficient_sum /
        sum(final_coefficient_sums, na.rm = TRUE),
      encoding = if_else(
        str_starts(.data$predictor, "pft_"),
        "Continuous PFT fraction at the named ecological window; three I-splines",
        "Continuous; three I-splines"
      )
    ) %>%
    select(
      predictor, predictor_label, encoding, status, selection_round,
      initial_ispline_coefficient_sum, importance_pct_decrease_deviance,
      permutation_p_value, fitted_permutations,
      final_ispline_coefficient_sum, final_relative_contribution_pct
    ) %>%
    arrange(desc(status == "Retained in final model"), desc(final_ispline_coefficient_sum))

  cv_repetitions <- gdm_cv$repetitions
  write_csv(
    cv_repetitions,
    file.path(diagnostics_dir, "gdm_crossvalidation_repetitions.csv")
  )

  cv_summary_row <- function(metric, label, digits = 4) {
    values <- cv_repetitions[[metric]]
    tibble(
      statistic = label,
      estimate = round(mean(values, na.rm = TRUE), digits),
      sd_across_repetitions = round(sd(values, na.rm = TRUE), digits),
      minimum = round(min(values, na.rm = TRUE), digits),
      maximum = round(max(values, na.rm = TRUE), digits),
      scope = paste0(
        gdm_cv_tests, " repeated ", round(100 * gdm_cv_train_proportion),
        "/", round(100 * (1 - gdm_cv_train_proportion)),
        " site-level train/test splits"
      )
    )
  }

  model_assessment <- gdm_varimp[["Model assessment"]]
  model_diagnostics <- bind_rows(
    tibble(
      statistic = c(
        "Sampled sites", "Full site pairs", "Candidate predictors",
        "Retained predictors", "Permutation replicates",
        "Site-pair fraction used per permutation assessment",
        "Final model null deviance", "Final model deviance",
        "Final model deviance explained (%)",
        "Permutation model p-value", "Fitted MAE", "Fitted RMSE",
        "Fitted observed-predicted Pearson correlation"
      ),
      estimate = c(
        gdm_fit_sites, nrow(site_pair_table_final), length(candidate_gdm_predictors),
        length(selected_predictors), gdm_varimp_permutations,
        gdm_varimp_pair_fraction, gdm_model$nulldeviance, gdm_model$gdmdeviance,
        gdm_model$explained, model_assessment["Model p-value", ncol(model_assessment)],
        fit_metrics$fitted_mean_absolute_error, fit_metrics$fitted_rmse,
        fit_metrics$fitted_observed_predicted_correlation
      ),
      sd_across_repetitions = NA_real_,
      minimum = NA_real_,
      maximum = NA_real_,
      scope = c(
        "Final full-data fit", "Final full-data fit", "After correlation screening",
        "After zero-spline removal and permutation selection",
        "Backward selection", "Backward selection",
        "Final full-data fit", "Final full-data fit", "Final full-data fit",
        "Final retained selection step", "Final full-data fit", "Final full-data fit",
        "Final full-data fit"
      )
    ),
    cv_summary_row("train_deviance_explained_pct", "CV training deviance explained (%)"),
    cv_summary_row("test_deviance_explained_pct", "CV test deviance explained (%)"),
    cv_summary_row("weighted_mean_absolute_error", "CV test weighted MAE"),
    cv_summary_row("weighted_rmse", "CV test weighted RMSE"),
    cv_summary_row(
      "weighted_observed_predicted_correlation",
      "CV test weighted observed-predicted Pearson correlation"
    )
  )


  write_csv(predictor_statistics, file.path(tables_dir, "gdm_predictor_statistics.csv"))
  write_csv(model_diagnostics, file.path(tables_dir, "gdm_model_diagnostics.csv"))
  gdm_observed_predicted <- tibble(
    observed = gdm_model$observed,
    predicted = gdm_model$predicted,
    ecological_distance = gdm_model$ecological
  )
  write_csv(gdm_observed_predicted, file.path(diagnostics_dir, "gdm_observed_predicted.csv"))

  # =============================================================================
  # 10. Environmental transformation, local similarity and ecological analogues
  # =============================================================================

  nearest_gdm_dissimilarity <- function(query_matrix, reference_matrix, k = 100) {
    k <- min(k, nrow(reference_matrix))
    nn <- FNN::get.knnx(reference_matrix, query_matrix, k = k)$nn.index
    best_l1 <- rep(Inf, nrow(query_matrix))
    for (j in seq_len(k)) {
      candidate <- reference_matrix[nn[, j], , drop = FALSE]
      l1 <- rowSums(abs(query_matrix - candidate), na.rm = FALSE)
      best_l1 <- pmin(best_l1, l1)
    }
    1 - exp(-best_l1)
  }

  build_transformed_gdm_space <- function(scenario) {
    selected_stack <- load_predictor_stack(scenario, selected_predictors)
    transformed <- gdm.transform(gdm_model, selected_stack)
    names(transformed) <- paste0("gdm_", names(transformed))
    transformed
  }

  gdm_summary_list <- list()

  trans_current <- build_transformed_gdm_space("current")
  writeRaster(
    trans_current,
    file.path(maps_dir, "gdm_transformed_predictors_current.tif"),
    overwrite = TRUE
  )
  trans_current_values <- values(trans_current, mat = TRUE)[valid_cells, , drop = FALSE]

  for (scenario in gdm_future_scenarios) {
    trans_future <- build_transformed_gdm_space(scenario)
    writeRaster(
      trans_future,
      file.path(maps_dir, paste0("gdm_transformed_predictors_", scenario, ".tif")),
      overwrite = TRUE
    )

    trans_future_values <- values(trans_future, mat = TRUE)[valid_cells, , drop = FALSE]
    complete_local <- complete.cases(trans_current_values, trans_future_values)

    local_l1 <- rep(NA_real_, length(valid_cells))
    local_l1[complete_local] <- rowSums(
      abs(trans_current_values[complete_local, , drop = FALSE] -
        trans_future_values[complete_local, , drop = FALSE])
    )
    gdm_local_turnover <- 1 - exp(-local_l1)
    gdm_local_similarity <- exp(-local_l1)

    current_reference <- trans_current_values[complete.cases(trans_current_values), , drop = FALSE]
    future_reference <- trans_future_values[complete.cases(trans_future_values), , drop = FALSE]

    novelty <- rep(NA_real_, length(valid_cells))
    future_complete <- complete.cases(trans_future_values)
    novelty[future_complete] <- nearest_gdm_dissimilarity(
      trans_future_values[future_complete, , drop = FALSE],
      current_reference,
      k = 100
    )

    disappearing <- rep(NA_real_, length(valid_cells))
    current_complete <- complete.cases(trans_current_values)
    disappearing[current_complete] <- nearest_gdm_dissimilarity(
      trans_current_values[current_complete, , drop = FALSE],
      future_reference,
      k = 100
    )

    gdm_metrics <- list(
      gdm_local_turnover = gdm_local_turnover,
      gdm_current_future_similarity = gdm_local_similarity,
      gdm_future_novelty = novelty,
      gdm_disappearing_current_assemblages = disappearing
    )

    for (metric in names(gdm_metrics)) {
      r <- make_template_raster(gdm_metrics[[metric]], paste0(metric, "_", scenario))
      writeRaster(
        r,
        file.path(maps_dir, paste0(metric, "_", scenario, ".tif")),
        overwrite = TRUE
      )
    }

    gdm_summary <- cell_metadata %>%
      transmute(
        cell_id, x, y, elevation_m, elevation_band_min_m, elevation_band_max_m,
        elevation_band,
        scenario = scenario,
        gdm_local_turnover = gdm_local_turnover,
        gdm_current_future_similarity = gdm_local_similarity,
        gdm_future_novelty = novelty,
        gdm_disappearing_current_assemblages = disappearing
      )
    gdm_summary_list[[scenario]] <- gdm_summary
  }

  gdm_cell_summary <- bind_rows(gdm_summary_list)
  write_csv(gdm_cell_summary, file.path(tables_dir, "cellwise_gdm_outputs.csv"))

  gdm_elevation_summary <- gdm_cell_summary %>%
    group_by(scenario, elevation_band_min_m, elevation_band_max_m, elevation_band) %>%
    summarise(
      n_cells = n(),
      gdm_local_turnover_mean = mean(gdm_local_turnover, na.rm = TRUE),
      gdm_current_future_similarity_mean = mean(gdm_current_future_similarity, na.rm = TRUE),
      gdm_future_novelty_mean = mean(gdm_future_novelty, na.rm = TRUE),
      gdm_disappearing_current_assemblages_mean = mean(gdm_disappearing_current_assemblages, na.rm = TRUE),
      .groups = "drop"
    )

  write_csv(gdm_elevation_summary, file.path(tables_dir, "gdm_elevation_band_summary.csv"))
  invisible(NULL)
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 2L || "--help" %in% args) {
    cat("Usage: Rscript GDM_Analysis.R INPUT_DIR OUTPUT_DIR\n")
    if ("--help" %in% args) return(invisible(NULL))
    stop("Supply input and output directories; see the input contract above.")
  }
  input_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
  output_dir <- normalizePath(args[2], winslash = "/", mustWork = FALSE)
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE))) {
    stop("OUTPUT_DIR must be empty to prevent overwriting or mixing model runs.")
  }
  if (identical(tolower(input_dir), tolower(output_dir))) stop("Input and output directories must differ.")
  if (!is.finite(GDM_CORES) || GDM_CORES < 1) stop("Set GDM_CORES to an available positive worker count.")
  load_packages()
  run_analysis(input_dir, output_dir)
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
