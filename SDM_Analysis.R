# =============================================================================
# 1. Study parameters and dependencies
# =============================================================================

RANDOM_SEED <- 20260810L

SCENARIOS <- c("current", "ssp245_2050", "ssp585_2050")
SCENARIO_LABELS <- c(
  current = "Current (1970-2000 climate; 2015 PFT)",
  ssp245_2050 = "MRI-ESM2-0 SSP2-4.5, 2041-2060 climate and 2050 PFT",
  ssp585_2050 = "MRI-ESM2-0 SSP5-8.5, 2041-2060 climate and 2050 PFT"
)

BIOCLIMATE_VARS <- c("bio5", "bio7", "bio12", "bio15")
TERRAIN_VARS <- c("slope", "tpi", "tri", "elevation")
PFT_GROUPS <- list(
  water = 1L,
  broadleaf_evergreen = c(2L, 3L),
  broadleaf_deciduous = c(4L, 5L, 6L),
  needleleaf = c(7L, 8L, 9L),
  shrub = c(10L, 11L, 12L),
  arctic_c3 = 13L,
  c3_grass = 14L,
  warm_mixed_grass = c(15L, 16L),
  barren = 17L,
  cropland = 18L,
  urban = 19L,
  snow_ice = 20L
)
PFT_WINDOWS <- c(s03 = 3L, s09 = 9L, s21 = 21L)

# Candidate order is an a-priori ecological ranking. The sample-size cap is
# applied first and then |Spearman rho| >= 0.80 removes a later covariate.
GUILD_CANDIDATES <- list(
  alpine_open = c("bio5", "pft_arctic_c3", "tri", "pft_cropland", "bio12",
                  "pft_barren", "slope", "pft_snow_ice", "bio7", "pft_shrub",
                  "pft_needleleaf"),
  montane_forest = c("bio5", "pft_broadleaf_deciduous", "tri", "bio12",
                     "pft_needleleaf", "slope", "pft_shrub", "bio15",
                     "pft_cropland", "pft_urban"),
  lowland_mosaic = c("bio5", "pft_cropland", "slope", "bio12",
                     "pft_broadleaf_deciduous", "tri", "pft_c3_grass",
                     "bio15", "pft_urban", "pft_shrub"),
  broad_generalist = c("bio5", "tri", "pft_cropland", "bio12",
                       "pft_broadleaf_deciduous", "slope", "bio15",
                       "pft_needleleaf", "pft_shrub", "pft_urban")
)
MAX_PREDICTORS <- c(n10_19 = 4L, n20_49 = 5L, n50_99 = 7L, n100_plus = 8L)
CORRELATION_LIMIT <- 0.80

MIN_UNIQUE_PRESENCE_CELLS <- 10L
BACKGROUND_MIN <- 1000L
BACKGROUND_MULTIPLIER <- 10L
BACKGROUND_MAX <- 5000L
MIN_BACKGROUND_PER_FOLD <- 100L

SPATIAL_CRS <- "EPSG:32644"
PRIMARY_BLOCK_SIZE_KM <- 50
RARE_FALLBACK_BLOCK_SIZE_KM <- 25
MIN_PRESENCES_PER_FOLD <- 2L
BLOCK_ITERATIONS <- 500L
ACCESSIBLE_BUFFER_KM <- c(s03 = 50, s09 = 75, s21 = 100)

MAXNET_REGULARIZATION <- c(1, 2, 3)
GAM_K <- 3L
BRT_N_TREES <- 1200L
BRT_SHRINKAGE <- 0.01
RF_N_TREES <- 600L
PERMUTATION_REPEATS <- 3L

ENSEMBLE_RULE <- "median of all successful pre-specified algorithm probabilities"
BINARY_THRESHOLD <- paste(
  "median of fold-specific MaxSSS thresholds calculated from spatial",
  "out-of-fold ensemble predictions"
)
FUTURE_CLAMP_TO_CURRENT_RANGE <- TRUE
PRIMARY_MIN_AUC <- 0.70
PRIMARY_MIN_TSS <- 0.40


required_packages <- c("terra", "sf", "blockCV", "maxnet", "mgcv", "scam",
                       "gbm", "ranger", "digest", "jsonlite")
# Study versions, in the same order: 1.9.1,1.1.0,3.2.0,0.1.4,1.9.1,1.2.22,
# 2.2.2,0.17.0,0.6.37,2.0.0. Install dependencies before running this script.
load_packages <- function() {
  missing <- required_packages[!vapply(required_packages, requireNamespace,
                                       logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(for (p in required_packages) {
    library(p, character.only = TRUE)
  })
}
output_path <- function(...) file.path(OUTPUT_DIR, ...)
log_message <- function(...) message(paste0(..., collapse = ""))
write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = FALSE, na = "")
}
write_json <- function(x, path) {
  jsonlite::write_json(x, path, pretty = TRUE, auto_unbox = TRUE,
                      na = "null", digits = 12)
}
require_columns <- function(x, columns, label) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(label, " lacks columns: ", paste(missing, collapse = ", "))
}

# Exact a-priori study guilds and movement-window assignments.
study_ecology <- function() {
  read.csv(text = "species_slug,guild,pft_scale,ecological_rationale
asian_elephant,lowland_mosaic,s21,wide-ranging lowland forest-mosaic herbivore
asiatic_black_bear,montane_forest,s21,wide-ranging forest-associated omnivore
blue_sheep,alpine_open,s21,wide-ranging alpine and trans-Himalayan ungulate
chital,lowland_mosaic,s09,lowland forest-grassland mosaic ungulate
common_leopard,broad_generalist,s21,wide-ranging habitat generalist
common_palm_civet,lowland_mosaic,s09,forest-edge and human-modified mosaic carnivore
eurasian_lynx,alpine_open,s21,wide-ranging high-elevation felid in the regional sample
golden_jackal,broad_generalist,s21,wide-ranging generalist canid
himalayan_brown_bear,alpine_open,s21,wide-ranging alpine-subalpine omnivore
himalayan_goral,montane_forest,s09,montane forest-cliff ungulate
himalayan_grey_langur,montane_forest,s09,montane forest primate
himalayan_marmot,alpine_open,s03,local alpine grassland burrower
himalayan_serow,montane_forest,s09,montane forest and rugged-slope ungulate
himalayan_tahr,alpine_open,s09,alpine-subalpine rugged-slope ungulate
indian_crested_porcupine,lowland_mosaic,s09,forest-agriculture mosaic herbivore
indian_grey_mongoose,lowland_mosaic,s03,small-bodied lowland open-mosaic carnivore
indian_hare,lowland_mosaic,s09,open and agricultural mosaic lagomorph
jungle_cat,lowland_mosaic,s09,lowland grassland-wetland-agriculture felid
leopard_cat,montane_forest,s09,forest-associated small felid
masked_palm_civet,montane_forest,s03,small forest-associated civet
musk_deer,montane_forest,s09,subalpine forest-shrub ungulate
northern_palm_squirrel,lowland_mosaic,s03,small lowland and human-modified habitat rodent
northern_red_muntjac,montane_forest,s09,forest-associated ungulate
red_fox,broad_generalist,s21,wide-ranging elevational generalist canid
red_giant_flying_squirrel,montane_forest,s03,local forest-canopy specialist
rhesus_macaque,broad_generalist,s09,forest-human mosaic generalist primate
royle_s_pika,alpine_open,s03,local high-elevation talus and meadow lagomorph
sambar,montane_forest,s21,wide-ranging forest ungulate
siberian_weasel,alpine_open,s03,small montane-alpine carnivore
snow_leopard,alpine_open,s21,wide-ranging alpine predator
stone_marten,broad_generalist,s09,montane habitat generalist carnivore
tibetan_wolf,alpine_open,s21,wide-ranging high-elevation canid
tibetan_woolly_hare,alpine_open,s09,high-elevation open-habitat lagomorph
tiger,lowland_mosaic,s21,wide-ranging lowland forest-mosaic predator
wild_boar,broad_generalist,s21,wide-ranging habitat generalist omnivore
yellow_throated_marten,montane_forest,s09,forest-associated mobile carnivore", stringsAsFactors = FALSE)
}

# =============================================================================
# 2. Numerical, raster and evaluation helpers
# =============================================================================

stable_seed <- function(text, offset = 0L) {
  h <- digest::digest(paste0(RANDOM_SEED, "::", text, "::", offset),
                      algo = "xxhash32", serialize = FALSE)
  as.integer((strtoi(substr(h, 1, 7), base = 16L) + RANDOM_SEED) %%
               .Machine$integer.max)
}

predictor_path <- function(scenario, predictor) {
  file.path(ENVIRONMENT_DIR, scenario,
               paste0(predictor, ".tif"))
}

load_predictors <- function(scenario, predictors) {
  paths <- vapply(predictors, function(p) predictor_path(scenario, p), character(1))
  if (!all(file.exists(paths))) {
    stop("Missing ", scenario, " covariates: ",
         paste(predictors[!file.exists(paths)], collapse = ", "))
  }
  x <- terra::rast(paths)
  names(x) <- predictors
  x
}

write_float_raster <- function(x, filename) {
  terra::writeRaster(x, filename, overwrite = TRUE, datatype = "FLT4S",
                     NAflag = -9999,
                     gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES"))
}

write_binary_raster <- function(x, filename) {
  terra::writeRaster(x, filename, overwrite = TRUE, datatype = "INT1U",
                     NAflag = 255,
                     gdal = c("COMPRESS=DEFLATE", "TILED=YES"))
}

complete_grid <- function(template) {
  cells <- which(!is.na(terra::values(template, mat = FALSE)))
  xy <- terra::xyFromCell(template, cells)
  out <- data.frame(cell = cells, long = xy[, 1], lat = xy[, 2])
  pts <- sf::st_as_sf(out, coords = c("long", "lat"), crs = terra::crs(template))
  utm <- sf::st_coordinates(sf::st_transform(pts, SPATIAL_CRS))
  out$x_utm <- utm[, 1]
  out$y_utm <- utm[, 2]
  out
}

desired_folds <- function(n_presence) {
  if (n_presence < 50L) 3L else if (n_presence < 100L) 4L else 5L
}

model_methods <- function(n_presence) {
  if (n_presence < 20L) c("maxnet", "gam", "bioclim")
  else if (n_presence < 50L) c("maxnet", "gam", "brt", "bioclim")
  else c("maxnet", "gam", "brt", "rf")
}

max_predictors <- function(n_presence) {
  if (n_presence < 20L) MAX_PREDICTORS[["n10_19"]]
  else if (n_presence < 50L) MAX_PREDICTORS[["n20_49"]]
  else if (n_presence < 100L) MAX_PREDICTORS[["n50_99"]]
  else MAX_PREDICTORS[["n100_plus"]]
}

roc_auc <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  y <- observed[ok]
  p <- predicted[ok]
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (!n1 || !n0) return(NA_real_)
  ranks <- rank(p, ties.method = "average")
  (sum(ranks[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

average_precision <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  y <- observed[ok]
  p <- predicted[ok]
  if (!any(y == 1L) || !any(y == 0L)) return(NA_real_)
  # Integrate the stepwise precision-recall curve by complete score groups.
  # This is invariant to row order when predictions are tied (unlike ranking
  # presences before backgrounds within a tie).
  scores <- sort(unique(p), decreasing = TRUE)
  group_pos <- vapply(scores, function(s) sum(y[p == s] == 1L), integer(1))
  group_neg <- vapply(scores, function(s) sum(y[p == s] == 0L), integer(1))
  cum_pos <- cumsum(group_pos); cum_neg <- cumsum(group_neg)
  precision <- cum_pos / (cum_pos + cum_neg)
  sum((group_pos / sum(group_pos)) * precision)
}

maxsss_threshold <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  y <- as.integer(observed[ok])
  p <- as.numeric(predicted[ok])
  if (!any(y == 1L) || !any(y == 0L)) return(NA_real_)
  by_score <- split(y, p)
  thresholds <- sort(as.numeric(names(by_score)), decreasing = TRUE)
  pos <- vapply(as.character(thresholds), function(z) sum(by_score[[z]] == 1L), integer(1))
  neg <- vapply(as.character(thresholds), function(z) sum(by_score[[z]] == 0L), integer(1))
  sensitivity <- cumsum(pos) / sum(pos)
  specificity <- 1 - cumsum(neg) / sum(neg)
  score <- sensitivity + specificity
  thresholds[which(score == max(score))[1]]
}

binary_metrics <- function(observed, predicted, threshold) {
  ok <- is.finite(observed) & is.finite(predicted) & is.finite(threshold)
  y <- observed[ok]
  b <- predicted[ok] >= threshold
  tp <- sum(b & y == 1L); fn <- sum(!b & y == 1L)
  tn <- sum(!b & y == 0L); fp <- sum(b & y == 0L)
  sensitivity <- if (tp + fn) tp / (tp + fn) else NA_real_
  specificity <- if (tn + fp) tn / (tn + fp) else NA_real_
  data.frame(threshold = threshold, sensitivity = sensitivity,
             specificity = specificity, tss = sensitivity + specificity - 1,
             tp = tp, fn = fn, tn = tn, fp = fp)
}

class_weights <- function(y) {
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  ifelse(y == 1L, 0.5 / n1, 0.5 / n0) * length(y)
}

fit_recipe <- function(d, predictors) {
  mu <- vapply(d[, predictors, drop = FALSE], mean, numeric(1))
  sig <- vapply(d[, predictors, drop = FALSE], sd, numeric(1))
  sig[!is.finite(sig) | sig <= 0] <- 1
  list(mean = mu, sd = sig, predictors = predictors)
}

apply_recipe <- function(d, recipe) {
  out <- as.data.frame(d[, recipe$predictors, drop = FALSE])
  out[] <- Map(function(z, m, s) (z - m) / s, out, recipe$mean, recipe$sd)
  out
}

clamp_predictors <- function(x, ranges) {
  out <- x
  for (p in names(out)) {
    rr <- ranges[ranges$predictor == p, ]
    if (nrow(rr) != 1L) stop("No calibration range for ", p)
    out[[p]] <- terra::clamp(out[[p]], lower = rr$minimum,
                             upper = rr$maximum, values = TRUE)
  }
  out
}

raster_area_km2 <- function(binary, area) {
  as.numeric(terra::global(binary * area, "sum", na.rm = TRUE)[1, 1])
}

binary_centroid <- function(binary, area) {
  b <- terra::values(binary, mat = FALSE)
  cells <- which(!is.na(b) & b == 1L)
  if (!length(cells)) {
    return(data.frame(long = NA_real_, lat = NA_real_,
                      x_utm = NA_real_, y_utm = NA_real_))
  }
  xy <- terra::xyFromCell(binary, cells)
  w <- terra::values(area, mat = FALSE)[cells]
  pts <- sf::st_as_sf(data.frame(long = xy[, 1], lat = xy[, 2]),
                      coords = c("long", "lat"), crs = terra::crs(binary))
  utm <- sf::st_coordinates(sf::st_transform(pts, SPATIAL_CRS))
  data.frame(long = weighted.mean(xy[, 1], w),
             lat = weighted.mean(xy[, 2], w),
             x_utm = weighted.mean(utm[, 1], w),
             y_utm = weighted.mean(utm[, 2], w))
}

interpretation_flag <- function(n_presence, macro_auc, macro_tss, fallback) {
  if (n_presence < 20L) return("sensitivity_only_small_sample")
  if (isTRUE(fallback)) return("sensitivity_only_reduced_block_independence")
  if (!is.finite(macro_auc) || macro_auc < PRIMARY_MIN_AUC ||
      !is.finite(macro_tss) || macro_tss < PRIMARY_MIN_TSS) {
    return("sensitivity_only_low_spatial_performance")
  }
  "primary_inference_eligible"
}

# =============================================================================
# 3. Covariate preparation: grid alignment and multiscale PFT fractions
# =============================================================================


prepare_environment <- function(input_dir) {
  sources <- list(
    template = file.path(input_dir, "raw", "template.tif"),
    current_climate = file.path(input_dir, "raw", "climate", "current"),
    ssp245_climate = file.path(input_dir, "raw", "climate", "ssp245_2050"),
    ssp585_climate = file.path(input_dir, "raw", "climate", "ssp585_2050"),
    current_pft = file.path(input_dir, "raw", "pft", "current.tif"),
    ssp245_pft = file.path(input_dir, "raw", "pft", "ssp245_2050.tif"),
    ssp585_pft = file.path(input_dir, "raw", "pft", "ssp585_2050.tif"),
    slope = file.path(input_dir, "raw", "terrain", "slope.tif"),
    tpi = file.path(input_dir, "raw", "terrain", "tpi.tif"),
    tri = file.path(input_dir, "raw", "terrain", "tri.tif"),
    elevation = file.path(input_dir, "raw", "terrain", "elevation.tif")
  )
  for (scenario in SCENARIOS) dir.create(file.path(ENVIRONMENT_DIR, scenario),
                                       recursive = TRUE, showWarnings = FALSE)
  template <- rast(sources$template)
  names(template) <- "study_mask"
  pft_template <- extend(template, max(PFT_WINDOWS) %/% 2L)

  align_continuous <- function(path) {
    x <- rast(path)
    if (same.crs(x, template) &&
        all(abs(res(x) - res(template)) < 1e-9) &&
        all(abs(origin(x) - origin(template)) < 1e-7)) {
      x <- crop(x, ext(template), snap = "near")
    } else {
      x <- project(x, template, method = "bilinear")
    }
    mask(x, template)
  }

  scenario_climate_dirs <- c(current = sources$current_climate,
                             ssp245_2050 = sources$ssp245_climate,
                             ssp585_2050 = sources$ssp585_climate)
  for (scenario in SCENARIOS) {
    for (bio in BIOCLIMATE_VARS) {
      out <- predictor_path(scenario, bio)
      if (!file.exists(out)) {
        log_message("Aligning ", scenario, " ", bio)
        x <- align_continuous(file.path(scenario_climate_dirs[[scenario]],
                                        paste0(bio, ".tif")))
        names(x) <- bio
        write_float_raster(x, out)
      }
    }
  }

  terrain_sources <- c(slope = sources$slope, tpi = sources$tpi,
                       tri = sources$tri, elevation = sources$elevation)
  for (terrain in names(terrain_sources)) {
    current_out <- predictor_path("current", terrain)
    if (!file.exists(current_out)) {
      log_message("Aligning terrain: ", terrain)
      x <- align_continuous(terrain_sources[[terrain]])
      names(x) <- terrain
      write_float_raster(x, current_out)
    }
    for (scenario in setdiff(SCENARIOS, "current")) {
      out <- predictor_path(scenario, terrain)
      if (!file.exists(out)) file.copy(current_out, out, overwrite = FALSE)
    }
  }

  # Crop the global equal-area PFT raster around the study rectangle before
  # binary reprojection. Reprojecting a 0/1 indicator with average resampling
  # estimates the fractional coverage of each PFT group in every 30-arc-second
  # target cell. Focal means are calculated before applying the Uttarakhand mask,
  # avoiding artificial zero cover along the state boundary.
  scenario_pft <- c(current = sources$current_pft,
                    ssp245_2050 = sources$ssp245_pft,
                    ssp585_2050 = sources$ssp585_pft)
  pft_audit <- list()
  for (scenario in SCENARIOS) {
    log_message("Deriving PFT fractions for ", scenario)
    pft <- rast(scenario_pft[[scenario]])
    target_polygon <- as.polygons(ext(template), crs = crs(template))
    target_pft <- project(target_polygon, crs(pft))
    pft <- crop(pft, ext(target_pft) + 25000)
    group_base <- list()
    for (group in names(PFT_GROUPS)) {
      indicator <- pft %in% PFT_GROUPS[[group]]
      fraction <- project(indicator, pft_template, method = "average")
      fraction <- clamp(fraction, 0, 1, values = TRUE)
      names(fraction) <- paste0("pft_", group)
      group_base[[group]] <- fraction
      for (scale in names(PFT_WINDOWS)) {
        out_name <- paste0("pft_", group, "_", scale)
        out <- predictor_path(scenario, out_name)
        n <- unname(PFT_WINDOWS[[scale]])
        smoothed <- focal(fraction, w = matrix(1, n, n), fun = "mean",
                          na.policy = "omit", fillvalue = NA)
        smoothed <- crop(smoothed, ext(template), snap = "near")
        smoothed <- mask(smoothed, template)
        names(smoothed) <- out_name
        write_float_raster(smoothed, out)
      }
    }
    base_stack <- rast(group_base)
    composition <- app(base_stack, sum, na.rm = TRUE)
    composition <- crop(composition, ext(template), snap = "near")
    composition <- mask(composition, template)
    vals <- values(composition, mat = FALSE)
    pft_audit[[scenario]] <- data.frame(
      scenario = scenario, n_valid = sum(is.finite(vals)),
      composition_min = min(vals, na.rm = TRUE),
      composition_mean = mean(vals, na.rm = TRUE),
      composition_max = max(vals, na.rm = TRUE),
      mean_abs_deviation_from_one = mean(abs(vals - 1), na.rm = TRUE)
    )
    rm(pft, group_base, base_stack, composition)
    gc(verbose = FALSE)
  }
  write_csv(do.call(rbind, pft_audit),
            output_path("prepared", "pft_composition_audit.csv"))

  # Verify geometry and valid-cell counts across the complete covariate set.
  all_predictors <- c(BIOCLIMATE_VARS, TERRAIN_VARS,
                      unlist(lapply(names(PFT_GROUPS), function(g) {
                        paste0("pft_", g, "_", names(PFT_WINDOWS))
                      })))
  geometry_rows <- list()
  i <- 0L
  for (scenario in SCENARIOS) {
    for (p in all_predictors) {
      i <- i + 1L
      x <- rast(predictor_path(scenario, p))
      geometry_rows[[i]] <- data.frame(
        scenario = scenario, predictor = p,
        aligned = compareGeom(template, x, stopOnError = FALSE),
        valid_cells = as.numeric(global(!is.na(x), "sum", na.rm = TRUE)[1, 1])
      )

    }
  }
  geometry_audit <- do.call(rbind, geometry_rows)
  write_csv(geometry_audit,
            output_path("prepared", "covariate_geometry_audit.csv"))
  if (!all(geometry_audit$aligned) || length(unique(geometry_audit$valid_cells)) != 1L) {
    stop("Covariate geometry or mask audit failed")
  }
}

# =============================================================================
# 4. Curated occurrence cells, target-group pool and ordered predictor screen
# =============================================================================


prepare_occurrences <- function(input_dir, ecology) {
  raw_occ <- c(base = file.path(input_dir, "raw", "occurrences_validated_base.csv"),
               rgf = file.path(input_dir, "raw", "RGF_squirrel.csv"),
               lynx = file.path(input_dir, "raw", "Eurasian_Lynx.csv"))
  template <- rast(predictor_path("current", "bio5"))
  grid <- complete_grid(template)
  base <- read.csv(raw_occ[["base"]], check.names = FALSE)
  required <- c("final_record_id", "model_label", "preferred_common_name",
                "scientific_name", "long", "lat", "source_group",
                "source_phase", "species_slug")
  if (!all(required %in% names(base))) stop("Base occurrence schema is incomplete")

  # Preserve the curated exclusion of one ecologically implausible wolf record
  # before grid deduplication, background construction and model fitting.
  exclude_id <- "FINAL_05559"
  removed <- base[base$final_record_id == exclude_id, , drop = FALSE]
  if (nrow(removed) != 1L || removed$species_slug != "tibetan_wolf") {
    stop("Expected exactly one Tibetan wolf record ", exclude_id)
  }
  base_retained <- base[base$final_record_id != exclude_id, required, drop = FALSE]

  make_supplement <- function(path, slug, common, scientific, prefix) {
    d <- read.csv(path, check.names = FALSE)
    if (!all(c("lng", "lat") %in% names(d))) stop(basename(path), " lacks lng/lat")
    data.frame(
      final_record_id = sprintf("SUPP2026_%s_%03d", prefix, seq_len(nrow(d))),
      model_label = common, preferred_common_name = common,
      scientific_name = scientific, long = as.numeric(d$lng),
      lat = as.numeric(d$lat), source_group = "Project surveys",
      source_phase = "supplemental_project_survey_2026", species_slug = slug
    )
  }
  supp <- rbind(
    make_supplement(raw_occ[["rgf"]], "red_giant_flying_squirrel",
                    "Red giant flying squirrel", "Petaurista petaurista", "RGF"),
    make_supplement(raw_occ[["lynx"]], "eurasian_lynx", "Eurasian lynx",
                    "Lynx lynx", "LYNX")
  )
  all_records <- rbind(base_retained, supp)
  if (anyDuplicated(all_records$final_record_id)) stop("Occurrence IDs are not unique")
  if (any(!is.finite(all_records$long) | !is.finite(all_records$lat))) {
    stop("Non-finite occurrence coordinates")
  }

  all_records$cell <- cellFromXY(template, as.matrix(all_records[, c("long", "lat")]))
  inside <- !is.na(all_records$cell)
  mask_values <- values(template, mat = FALSE)
  inside[inside] <- !is.na(mask_values[all_records$cell[inside]])
  if (!all(inside)) {
    write_csv(all_records[!inside, ], output_path("prepared",
                                                  "occurrences_rejected.csv"))
    stop(sum(!inside), " occurrence records fall outside the predictor mask")
  }
  rc <- rowColFromCell(template, all_records$cell)
  all_records$grid_row <- rc[, 1]
  all_records$grid_col <- rc[, 2]

  diagnostic_vars <- c("bio5", "bio12", "slope", "tri", "elevation",
                       paste0("pft_", names(PFT_GROUPS), "_s09"))
  diagnostics <- load_predictors("current", diagnostic_vars)
  extracted <- as.data.frame(extract(diagnostics, all_records$cell))
  all_records <- cbind(all_records, extracted)
  if (any(!complete.cases(all_records[, diagnostic_vars]))) {
    stop("Incomplete diagnostic covariates at occurrence cells")
  }

  all_records <- all_records[order(all_records$species_slug, all_records$grid_row,
                                   all_records$grid_col, all_records$final_record_id), ]
  duplicate_cell <- duplicated(all_records[, c("species_slug", "cell")])
  occurrences <- all_records[!duplicate_cell, ]

  removed$cell <- cellFromXY(template, as.matrix(removed[, c("long", "lat")]))
  removed_diag <- as.data.frame(extract(diagnostics, removed$cell))
  removed <- cbind(removed, exclusion_reason = paste(
    "Curated ecological outlier exclusion: very warm, flat, heavily cropped cell"
  ), removed_diag)
  write_csv(removed, output_path("prepared", "excluded_records_audit.csv"))

  # Rebuild the complete mammal target-group pool after exclusion and additions.
  cell_groups <- split(seq_len(nrow(all_records)), all_records$cell)
  target <- do.call(rbind, lapply(cell_groups, function(ii) {
    first <- all_records[ii[1], ]
    data.frame(cell = first$cell, grid_row = first$grid_row,
               grid_col = first$grid_col, long = first$long, lat = first$lat,
               n_target_group_records = length(ii),
               n_target_group_species = length(unique(all_records$species_slug[ii])))
  }))
  target <- target[order(target$cell), ]
  target_match <- match(target$cell, grid$cell)
  target$x_utm <- grid$x_utm[target_match]
  target$y_utm <- grid$y_utm[target_match]

  species_meta <- unique(all_records[, c("species_slug", "preferred_common_name",
                                         "scientific_name")])
  counts_all <- aggregate(final_record_id ~ species_slug, all_records, length)
  names(counts_all)[2] <- "validated_records"
  counts_cells <- aggregate(final_record_id ~ species_slug, occurrences, length)
  names(counts_cells)[2] <- "updated_unique_cells"
  supp_counts <- aggregate(final_record_id ~ species_slug, supp, length)
  names(supp_counts)[2] <- "supplemental_records_supplied"
  summary <- Reduce(function(a, b) merge(a, b, by = "species_slug", all.x = TRUE),
                    list(species_meta, counts_all, counts_cells, supp_counts))
  summary$supplemental_records_supplied[is.na(summary$supplemental_records_supplied)] <- 0L
  summary$explicit_exclusions <- as.integer(summary$species_slug == "tibetan_wolf")
  summary$eligible <- summary$updated_unique_cells >= MIN_UNIQUE_PRESENCE_CELLS
  summary$status <- ifelse(summary$eligible, "eligible", "excluded_below_10_cells")

  if (!setequal(summary$species_slug[summary$eligible], ecology$species_slug)) {
    stop("Species ecology table does not exactly match eligible taxa")
  }
  summary <- merge(summary, ecology, by = "species_slug", all.x = TRUE)
  summary <- summary[order(summary$preferred_common_name), ]

  # candidate list after a correlated variable is removed until the species'
  # sample-size cap is reached or the list is exhausted.
  selection_rows <- list()
  sel_i <- 0L
  for (row in seq_len(nrow(summary))) {
    if (!summary$eligible[row]) next
    slug <- summary$species_slug[row]
    n_presence <- summary$updated_unique_cells[row]
    guild <- summary$guild[row]
    scale <- summary$pft_scale[row]
    candidates_base <- GUILD_CANDIDATES[[guild]]
    candidates <- ifelse(grepl("^pft_", candidates_base),
                         paste0(candidates_base, "_", scale), candidates_base)
    cap <- max_predictors(n_presence)
    x <- load_predictors("current", candidates)
    set.seed(stable_seed(slug, 20L))
    vals <- spatSample(x, size = 20000, method = "random", na.rm = TRUE,
                       values = TRUE)
    cor_mat <- cor(vals, method = "spearman", use = "pairwise.complete.obs")
    selected <- character()
    for (rank in seq_along(candidates)) {
      p <- candidates[rank]
      selected_now <- FALSE
      reason <- "not_considered_after_sample_size_cap"
      conflict <- NA_character_
      conflict_rho <- NA_real_
      if (length(selected) < cap) {
        if (!length(selected)) {
          selected_now <- TRUE
          reason <- "selected"
        } else {
          rhos <- abs(cor_mat[p, selected])
          if (all(rhos < CORRELATION_LIMIT)) {
            selected_now <- TRUE
            reason <- "selected"
          } else {
            conflict <- selected[which.max(rhos)]
            conflict_rho <- unname(rhos[which.max(rhos)])
            reason <- "removed_by_ordered_correlation_screen"
          }
        }
      }
      if (selected_now) selected <- c(selected, p)
      sel_i <- sel_i + 1L
      selection_rows[[sel_i]] <- data.frame(
        species_slug = slug, guild = guild, pft_scale = scale,
        n_presence = n_presence, predictor_cap = cap, candidate_rank = rank,
        predictor = p, selected = selected_now, decision = reason,
        correlated_with = conflict, absolute_spearman_rho = conflict_rho
      )
    }
    if (length(selected) < 4L) stop(slug, " retained fewer than four covariates")
  }
  selection <- do.call(rbind, selection_rows)
  write_csv(selection, output_path("prepared",
                                    "predictor_selection.csv"))

  write_csv(occurrences, output_path("prepared",
                                      "occurrences.csv"))
  write_csv(target, output_path("prepared",
                                "background_pool.csv"))
  write_csv(summary, output_path("prepared", "occurrence_summary.csv"))
  list(occurrences = occurrences, target = target, selection = selection)
}

# =============================================================================
# 5. Spatial autocorrelation diagnostic for the fixed block design
# =============================================================================

spatial_autocorrelation_diagnostic <- function() {
  representative <- c("bio5", "bio12", "tri", "slope", "pft_arctic_c3_s09",
                      "pft_cropland_s09", "pft_broadleaf_deciduous_s09",
                      "pft_needleleaf_s09")
  x <- load_predictors("current", representative)
  set.seed(stable_seed("spatial_autocorrelation", 1L))
  ac <- cv_spatial_autocor(r = x, num_sample = 3000, plot = FALSE,
                           progress = FALSE)
  out <- ac$range_table
  names(out)[names(out) == "layers"] <- "predictor"
  names(out)[names(out) == "range"] <- "range_m"
  out$range_km <- out$range_m / 1000
  domain_poly <- as.polygons(!is.na(x[[1]]), dissolve = TRUE)
  domain_utm <- project(domain_poly, SPATIAL_CRS)
  bb <- ext(domain_utm)
  domain_diagonal_km <- sqrt((xmax(bb) - xmin(bb))^2 +
                             (ymax(bb) - ymin(bb))^2) / 1000
  out$estimable_within_domain <- out$range_km <= domain_diagonal_km
  plausible <- out$range_km[out$estimable_within_domain]
  out$block_design_role <- ifelse(out$range_km == min(plausible),
    "shortest domain-estimable range used as feasible-block anchor",
    ifelse(out$estimable_within_domain, "domain-estimable diagnostic",
           "range exceeds domain; treated as unidentifiable"))
  write_csv(out, output_path("evaluation",
                              "spatial_autocorrelation_ranges.csv"))
}

# =============================================================================
# 6. Calibration domains, spatial folds, model fitting and projections
# =============================================================================

# Accessible areas use buffered occurrence hulls and other-taxon sampling cells.
make_accessible_background <- function(slug, pres, target, scale) {
  pres_sf <- st_as_sf(pres, coords = c("x_utm", "y_utm"), crs = SPATIAL_CRS,
                      remove = FALSE)
  target_sf <- st_as_sf(target, coords = c("x_utm", "y_utm"), crs = SPATIAL_CRS,
                        remove = FALSE)
  base_buffer <- unname(ACCESSIBLE_BUFFER_KM[[scale]])
  for (extra in seq(0, 100, by = 25)) {
    buffer_km <- base_buffer + extra
    accessible <- st_buffer(st_convex_hull(st_union(pres_sf)), buffer_km * 1000)
    inside <- lengths(st_intersects(target_sf, accessible)) > 0L
    pool <- target[inside & !target$cell %in% pres$cell, , drop = FALSE]
    if (nrow(pool) >= 3L * MIN_BACKGROUND_PER_FOLD) {
      return(list(pool = pool, polygon = accessible, buffer_km = buffer_km,
                  expanded = extra > 0))
    }
  }
  stop(slug, ": accessible-area target-group pool is too small")
}

# Assign entire hexagonal blocks to folds; enforce both presence/background minima.
try_block_partition <- function(slug, pres, pool, template, k, size_km) {
  points <- rbind(
    data.frame(long = pres$long, lat = pres$lat, occurrence = 1L),
    data.frame(long = pool$long, lat = pool$lat, occurrence = 0L)
  )
  pts <- st_as_sf(points, coords = c("long", "lat"), crs = crs(template),
                  remove = FALSE)
  set.seed(stable_seed(paste(slug, k, size_km, sep = "::"), 100L))
  result <- try(cv_spatial(
    x = pts, column = "occurrence", r = template, k = k, hexagon = TRUE,
    flat_top = FALSE, size = size_km * 1000, selection = "random",
    iteration = BLOCK_ITERATIONS, biomod2 = FALSE, offset = c(0, 0),
    seed = stable_seed(slug, as.integer(size_km * 10 + k)),
    progress = FALSE, report = FALSE, plot = FALSE
  ), silent = TRUE)
  if (inherits(result, "try-error")) return(NULL)
  fold <- as.integer(result$folds_ids)
  if (length(fold) != nrow(points) || anyNA(fold)) return(NULL)
  pres_fold <- fold[seq_len(nrow(pres))]
  bg_fold <- fold[nrow(pres) + seq_len(nrow(pool))]
  p_count <- tabulate(pres_fold, nbins = k)
  b_count <- tabulate(bg_fold, nbins = k)
  if (min(p_count) < MIN_PRESENCES_PER_FOLD ||
      min(b_count) < MIN_BACKGROUND_PER_FOLD) return(NULL)
  list(result = result, presence_fold = pres_fold, background_fold = bg_fold,
       presence_count = p_count, background_count = b_count, k = k,
       block_size_km = size_km)
}

make_spatial_partition <- function(slug, pres, pool, template) {
  desired <- desired_folds(nrow(pres))
  for (size_km in c(PRIMARY_BLOCK_SIZE_KM, RARE_FALLBACK_BLOCK_SIZE_KM)) {
    for (k in seq(desired, 3L, by = -1L)) {
      log_message(slug, ": testing ", k, " folds at ", size_km, " km")
      ans <- try_block_partition(slug, pres, pool, template, k, size_km)
      if (!is.null(ans)) return(ans)
    }
  }
  stop(slug, ": no block partition meets presence/background minima")
}

balanced_background_sample <- function(slug, pool, fold, n_presence, k) {
  pool$spatial_fold <- fold
  requested <- min(BACKGROUND_MAX, max(BACKGROUND_MIN,
                                       BACKGROUND_MULTIPLIER * n_presence))
  available <- tabulate(pool$spatial_fold, nbins = k)
  per_fold <- min(floor(requested / k), min(available))
  if (per_fold < MIN_BACKGROUND_PER_FOLD) stop("Insufficient balanced background")
  selected <- unlist(lapply(seq_len(k), function(f) {
    ii <- which(pool$spatial_fold == f)
    set.seed(stable_seed(slug, 500L + f))
    sample(ii, per_fold)
  }), use.names = FALSE)
  pool[selected, , drop = FALSE]
}

maxnet_features <- function(n_presence) {
  if (n_presence < 20L) "l" else if (n_presence < 80L) "lq" else "lqh"
}

fit_maxnet_fixed <- function(d, predictors, n_presence, regmult) {
  recipe <- fit_recipe(d, predictors)
  x <- apply_recipe(d, recipe)
  y <- as.integer(d$occurrence)
  classes <- maxnet_features(n_presence)
  f <- maxnet.formula(p = y, data = x, classes = classes)
  fit <- suppressWarnings(maxnet(p = y, data = x, f = f, regmult = regmult))
  list(method = "maxnet", fit = fit, recipe = recipe, regmult = regmult,
       feature_classes = classes)
}

predict_algorithm <- function(model, newdata) {
  x <- apply_recipe(newdata, model$recipe)
  out <- switch(model$method,
    maxnet = as.numeric(predict(model$fit, x, type = "cloglog")),
    gam = as.numeric(predict(model$fit, newdata = x, type = "response")),
    brt = as.numeric(predict(model$fit, newdata = x, n.trees = model$n_trees,
                             type = "response")),
    rf = as.numeric(predict(model$fit, data = x)$predictions[, "presence"]),
    bioclim = {
      per_variable <- vapply(model$recipe$predictors, function(p) {
        ref <- model$presence_values[[p]]
        z <- x[[p]]
        below <- findInterval(z, ref, left.open = TRUE)
        at_or_below <- findInterval(z, ref)
        percentile <- (below + at_or_below) / (2 * length(ref))
        score <- 2 * pmin(percentile, 1 - percentile)
        score[z < min(ref) | z > max(ref)] <- 0
        pmax(0, score)
      }, numeric(nrow(x)))
      if (is.null(dim(per_variable))) per_variable <- matrix(per_variable, ncol = 1L)
      apply(per_variable, 1, min)
    },
    stop("Unknown method: ", model$method)
  )
  pmin(1, pmax(0, out))
}

# Select regularization by inner spatial folds; ties favour stronger penalties.
tune_maxnet <- function(d, predictors, n_presence, seed) {
  folds <- sort(unique(d$spatial_fold))
  scores <- vapply(MAXNET_REGULARIZATION, function(reg) {
    fold_auc <- vapply(folds, function(f) {
      train <- d[d$spatial_fold != f, , drop = FALSE]
      test <- d[d$spatial_fold == f, , drop = FALSE]
      if (!any(test$occurrence == 1L) || !any(test$occurrence == 0L)) return(NA_real_)
      m <- try(fit_maxnet_fixed(train, predictors,
                                sum(train$occurrence == 1L), reg), silent = TRUE)
      if (inherits(m, "try-error")) return(NA_real_)
      roc_auc(test$occurrence, predict_algorithm(m, test))
    }, numeric(1))
    mean(fold_auc, na.rm = TRUE)
  }, numeric(1))
  if (!any(is.finite(scores))) stop("All maxnet tuning fits failed")
  best_score <- max(scores, na.rm = TRUE)
  # Prefer stronger regularization when spatial CV scores tie.
  chosen <- max(MAXNET_REGULARIZATION[is.finite(scores) &
                                         abs(scores - best_score) < 1e-10])
  model <- fit_maxnet_fixed(d, predictors, n_presence, chosen)
  model$tuning <- data.frame(regmult = MAXNET_REGULARIZATION,
                             macro_inner_auc = scores)
  model
}

# Fit each component after centring/scaling on its own training data. Arctic
# C3 models retain the original monotone GAM/BRT responses to cover and climate.
fit_algorithm <- function(method, d, predictors, n_presence, seed) {
  set.seed(seed)
  if (method == "maxnet") return(tune_maxnet(d, predictors, n_presence, seed))
  recipe <- fit_recipe(d, predictors)
  x <- apply_recipe(d, recipe)
  y <- as.integer(d$occurrence)
  w <- class_weights(y)
  if (method == "bioclim") {
    presence_values <- lapply(x[y == 1L, , drop = FALSE], sort)
    return(list(method = method, recipe = recipe,
                presence_values = presence_values))
  }
  if (method == "gam") {
    dat <- cbind(occurrence = y, x)
    alpine_constrained <- any(grepl("^pft_arctic_c3", predictors))
    terms <- vapply(predictors, function(p) {
      if (alpine_constrained && p == "bio5") {
        paste0("s(", p, ", k=4, bs='mpd')")
      } else if (alpine_constrained && grepl("^pft_arctic_c3", p)) {
        paste0("s(", p, ", k=4, bs='mpi')")
      } else if (alpine_constrained && grepl("^pft_cropland", p)) {
        paste0("s(", p, ", k=4, bs='mpd')")
      } else if (length(unique(x[[p]])) >= GAM_K + 1L) {
        paste0("s(", p, ", k=", GAM_K, ", bs='ts')")
      } else p
    }, character(1))
    formula <- as.formula(paste("occurrence ~", paste(terms, collapse = " + ")))
    if (alpine_constrained) {
      fit <- suppressWarnings(scam::scam(formula, data = dat,
        family = binomial(), weights = w, gamma = 1.4))
    } else {
      fit <- suppressWarnings(gam(formula, data = dat, family = binomial(),
        weights = w, method = "REML", select = TRUE, gamma = 1.4))
    }
    return(list(method = method, fit = fit, recipe = recipe,
                shape_constrained = alpine_constrained))
  }
  if (method == "brt") {
    dat <- cbind(occurrence = y, x)
    depth <- if (n_presence < 50L) 1L else 2L
    monotone <- rep(0, length(predictors)); names(monotone) <- predictors
    if (any(grepl("^pft_arctic_c3", predictors))) {
      monotone[predictors == "bio5"] <- -1
      monotone[grepl("^pft_arctic_c3", predictors)] <- 1
      monotone[grepl("^pft_cropland", predictors)] <- -1
    }
    fit <- gbm(occurrence ~ ., data = dat, distribution = "bernoulli",
               weights = w, n.trees = BRT_N_TREES,
               interaction.depth = depth, shrinkage = BRT_SHRINKAGE,
               bag.fraction = 0.6, train.fraction = 1, keep.data = FALSE,
               var.monotone = monotone, verbose = FALSE)
    best <- suppressWarnings(try(gbm.perf(fit, method = "OOB", plot.it = FALSE),
                                 silent = TRUE))
    if (inherits(best, "try-error") || !is.finite(best)) best <- BRT_N_TREES
    best <- max(200L, min(BRT_N_TREES, as.integer(best)))
    return(list(method = method, fit = fit, recipe = recipe, n_trees = best,
                interaction_depth = depth, var_monotone = monotone))
  }
  if (method == "rf") {
    dat <- x
    dat$occurrence <- factor(ifelse(y == 1L, "presence", "background"),
                             levels = c("background", "presence"))
    fit <- ranger(occurrence ~ ., data = dat, probability = TRUE,
                  num.trees = RF_N_TREES,
                  mtry = max(1L, floor(sqrt(length(predictors)))),
                  min.node.size = max(5L, floor(n_presence / 20L)),
                  case.weights = w, importance = "permutation", seed = seed,
                  num.threads = 1L)
    return(list(method = method, fit = fit, recipe = recipe))
  }
  stop("Unsupported method: ", method)
}

fit_model_set <- function(d, predictors, methods, slug, offset) {
  out <- list()
  errors <- character()
  for (j in seq_along(methods)) {
    method <- methods[j]
    fit <- try(fit_algorithm(method, d, predictors,
                             sum(d$occurrence == 1L),
                             stable_seed(slug, offset + j)), silent = TRUE)
    if (inherits(fit, "try-error")) {
      errors[method] <- as.character(fit)
      log_message(slug, ": ", method, " failed: ", as.character(fit))
    } else out[[method]] <- fit
  }
  if (length(out) < 2L) stop("Fewer than two algorithms succeeded")
  attr(out, "errors") <- errors
  out
}

predict_model_set <- function(models, newdata) {
  pred <- vapply(models, predict_algorithm, numeric(nrow(newdata)),
                 newdata = newdata)
  if (is.null(dim(pred))) pred <- matrix(pred, ncol = 1L)
  colnames(pred) <- names(models)
  pred
}

ensemble_prediction <- function(pred) {
  apply(pred, 1, median, na.rm = TRUE)
}

# Evaluate held-out blocks and three within-fold predictor permutations.
fit_spatial_cv <- function(slug, data, predictors, methods, k) {
  oof <- list(); fold_metrics <- list(); algorithm_metrics <- list()
  importance <- list(); imp_i <- 0L
  for (fold in seq_len(k)) {
    log_message(slug, ": fitting outer spatial fold ", fold, "/", k)
    train <- data[data$spatial_fold != fold, , drop = FALSE]
    test <- data[data$spatial_fold == fold, , drop = FALSE]
    models <- fit_model_set(train, predictors, methods, slug, 1000L + 100L * fold)
    pred_success <- predict_model_set(models, test)
    pred <- matrix(NA_real_, nrow = nrow(test), ncol = length(methods),
                   dimnames = list(NULL, methods))
    pred[, colnames(pred_success)] <- pred_success
    ensemble <- ensemble_prediction(pred_success)
    oof[[fold]] <- cbind(
      data.frame(cell = test$cell, long = test$long, lat = test$lat,
                 occurrence = test$occurrence, spatial_fold = fold),
      as.data.frame(pred), ensemble = ensemble
    )
    fold_metrics[[fold]] <- data.frame(
      spatial_fold = fold, n_presence_test = sum(test$occurrence == 1L),
      n_background_test = sum(test$occurrence == 0L),
      ensemble_roc_auc = roc_auc(test$occurrence, ensemble),
      ensemble_average_precision = average_precision(test$occurrence, ensemble),
      successful_algorithms = paste(names(models), collapse = ";")
    )
    algorithm_metrics[[fold]] <- do.call(rbind, lapply(names(models), function(m) {
      data.frame(spatial_fold = fold, method = m,
                 roc_auc = roc_auc(test$occurrence, pred_success[, m]),
                 average_precision = average_precision(test$occurrence,
                                                       pred_success[, m]))
    }))
    baseline <- roc_auc(test$occurrence, ensemble)
    for (p in predictors) for (repeat_id in seq_len(PERMUTATION_REPEATS)) {
      permuted <- test
      set.seed(stable_seed(paste(slug, fold, p, repeat_id, sep = "::"), 4000L))
      permuted[[p]] <- sample(permuted[[p]])
      perm_pred <- predict_model_set(models, permuted)
      perm_ensemble <- ensemble_prediction(perm_pred)
      imp_i <- imp_i + 1L
      importance[[imp_i]] <- data.frame(
        spatial_fold = fold, predictor = p, permutation_repeat = repeat_id,
        baseline_auc = baseline,
        permuted_auc = roc_auc(test$occurrence, perm_ensemble),
        auc_decrease = baseline - roc_auc(test$occurrence, perm_ensemble)
      )
    }
    rm(models); gc(verbose = FALSE)
  }
  oof <- do.call(rbind, oof)
  # Choose each test-fold MaxSSS threshold from the pooled other-fold OOF
  # predictions, then apply that threshold to the held-out fold.
  thresholds <- lapply(seq_len(k), function(fold) {
    train_oof <- oof$spatial_fold != fold
    threshold <- maxsss_threshold(oof$occurrence[train_oof],
                                  oof$ensemble[train_oof])
    metrics <- binary_metrics(oof$occurrence[!train_oof],
                              oof$ensemble[!train_oof], threshold)
    cbind(data.frame(spatial_fold = fold,
                     training_oof_maxsss_threshold = threshold), metrics[, -1])
  })
  list(oof = oof, fold_metrics = do.call(rbind, fold_metrics),
       algorithm_metrics = do.call(rbind, algorithm_metrics),
       thresholds = do.call(rbind, thresholds),
       importance = do.call(rbind, importance))
}

summarise_importance <- function(x) {
  means <- aggregate(auc_decrease ~ predictor, x, mean)
  sds <- aggregate(auc_decrease ~ predictor, x, sd)
  ns <- aggregate(auc_decrease ~ predictor, x, length)
  names(means)[2] <- "mean_auc_decrease"
  names(sds)[2] <- "sd_auc_decrease"
  names(ns)[2] <- "n_permutations"
  out <- Reduce(function(a, b) merge(a, b, by = "predictor"),
                list(means, sds, ns))
  positive <- pmax(out$mean_auc_decrease, 0)
  out$relative_importance_percent <- if (sum(positive) > 0) {
    100 * positive / sum(positive)
  } else NA_real_
  out[order(out$relative_importance_percent, decreasing = TRUE), ]
}

dataframe_to_rasters <- function(stack, predictions, names_out) {
  valid <- complete.cases(values(stack, dataframe = TRUE, na.rm = FALSE))
  lapply(seq_along(names_out), function(j) {
    r <- stack[[1]]
    values(r) <- NA_real_
    z <- rep(NA_real_, ncell(r)); z[valid] <- predictions[, j]
    values(r) <- z; names(r) <- names_out[j]; r
  })
}

# Transfer the median ensemble and fixed threshold to each scenario. Novelty
# compares raw values with current statewide ranges before future clamping.
project_species <- function(slug, final_models, predictors, threshold, stacks,
                            ranges, area, pres) {
  pred_dir <- output_path("predictions", slug)
  range_dir <- output_path("range_change", "maps", slug)
  dir.create(pred_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(range_dir, recursive = TRUE, showWarnings = FALSE)
  scenario_rows <- list(); binary <- list(); centroids <- list()
  elev <- load_predictors("current", "elevation")[[1]]
  pres_elev <- extract(elev, pres$cell)[, 1]
  pres_bio5 <- extract(load_predictors("current", "bio5"), pres$cell)[, 1]
  lower_elev <- unname(quantile(pres_elev, .025))
  upper_bio5 <- unname(quantile(pres_bio5, .975))
  for (scenario in SCENARIOS) {
    log_message(slug, ": projecting ", scenario)
    x_original <- stacks[[scenario]]
    vals_original <- values(x_original, dataframe = TRUE, na.rm = FALSE)
    valid <- complete.cases(vals_original)
    novelty_count <- rowSums(vapply(predictors, function(p) {
      rr <- ranges[ranges$predictor == p, ]
      vals_original[[p]] < rr$minimum | vals_original[[p]] > rr$maximum
    }, logical(nrow(vals_original))), na.rm = TRUE)
    x <- if (scenario != "current" && FUTURE_CLAMP_TO_CURRENT_RANGE) {
      clamp_predictors(x_original, ranges)
    } else x_original
    vals <- values(x, dataframe = TRUE, na.rm = FALSE)
    pred <- predict_model_set(final_models, vals[valid, , drop = FALSE])
    ensemble <- ensemble_prediction(pred)
    algorithm_sd <- if (ncol(pred) > 1L) apply(pred, 1, sd) else rep(0, nrow(pred))
    rr <- dataframe_to_rasters(x, cbind(ensemble, algorithm_sd),
                               c("ensemble_suitability", "algorithm_sd"))
    ensemble_r <- rr[[1]]; sd_r <- rr[[2]]
    bin <- ensemble_r >= threshold
    names(bin) <- "binary_maxsss"
    novelty <- x[[1]]
    values(novelty) <- novelty_count
    novelty[is.na(x[[1]])] <- NA
    names(novelty) <- "novel_predictor_count"
    prefix <- file.path(pred_dir, paste0(slug, "_", scenario))
    write_float_raster(ensemble_r, paste0(prefix, "_ensemble_suitability.tif"))
    write_float_raster(sd_r, paste0(prefix, "_algorithm_sd.tif"))
    write_binary_raster(bin, paste0(prefix, "_binary_maxsss.tif"))
    write_binary_raster(novelty, paste0(prefix, "_novel_predictor_count.tif"))
    valid_area <- as.numeric(global((!is.na(ensemble_r)) * area, "sum",
                                    na.rm = TRUE)[1, 1])
    suitable_area <- raster_area_km2(bin, area)
    implausible_low <- bin & elev < lower_elev
    too_warm <- bin & load_predictors(scenario, "bio5")[[1]] > upper_bio5
    scenario_rows[[scenario]] <- data.frame(
      scenario = scenario, valid_area_km2 = valid_area,
      mean_suitability = as.numeric(global(ensemble_r, "mean", na.rm = TRUE)[1, 1]),
      suitable_area_km2 = suitable_area,
      suitable_area_percent = 100 * suitable_area / valid_area,
      mean_algorithm_sd = as.numeric(global(sd_r, "mean", na.rm = TRUE)[1, 1]),
      maxsss_threshold = threshold,
      presence_elevation_q025_m = lower_elev,
      suitable_area_below_presence_elevation_q025_percent = if (suitable_area > 0) {
        100 * raster_area_km2(implausible_low, area) / suitable_area
      } else NA_real_,
      presence_bio5_q975 = upper_bio5,
      suitable_area_above_presence_bio5_q975_percent = if (suitable_area > 0) {
        100 * raster_area_km2(too_warm, area) / suitable_area
      } else NA_real_,
      area_with_novel_covariates_percent = 100 * as.numeric(global(
        (novelty > 0) * area, "sum", na.rm = TRUE)[1, 1]) / valid_area
    )
    binary[[scenario]] <- bin
    centroids[[scenario]] <- binary_centroid(bin, area)
  }
  current_area <- raster_area_km2(binary$current, area)
  changes <- lapply(setdiff(SCENARIOS, "current"), function(scenario) {
    future <- binary[[scenario]]; current <- binary$current
    stable <- current & future; loss <- current & !future; gain <- !current & future
    stable_area <- raster_area_km2(stable, area)
    loss_area <- raster_area_km2(loss, area)
    gain_area <- raster_area_km2(gain, area)
    future_area <- raster_area_km2(future, area)
    change_map <- ifel(current & !future, 1L,
                       ifel(current & future, 2L,
                            ifel(!current & future, 3L, 0L)))
    names(change_map) <- "range_change_class"
    write_binary_raster(change_map, file.path(range_dir,
      paste0(slug, "_", scenario, "_range_change.tif")))
    c0 <- centroids$current; c1 <- centroids[[scenario]]
    dx <- c1$x_utm - c0$x_utm; dy <- c1$y_utm - c0$y_utm
    denominator <- stable_area + loss_area + gain_area
    data.frame(
      scenario = scenario, current_suitable_km2 = current_area,
      future_suitable_km2 = future_area, stable_km2 = stable_area,
      loss_km2 = loss_area, gain_km2 = gain_area,
      net_change_km2 = future_area - current_area,
      percent_net_change = if (current_area > 0) {
        100 * (future_area - current_area) / current_area
      } else NA_real_,
      retained_percent = if (current_area > 0) 100 * stable_area / current_area else NA_real_,
      expansion_percent = if (current_area > 0) 100 * gain_area / current_area else NA_real_,
      turnover_percent = if (denominator > 0) {
        100 * (loss_area + gain_area) / denominator
      } else NA_real_,
      current_centroid_long = c0$long, current_centroid_lat = c0$lat,
      future_centroid_long = c1$long, future_centroid_lat = c1$lat,
      centroid_shift_km = sqrt(dx^2 + dy^2) / 1000,
      centroid_bearing_degrees = (atan2(dx, dy) * 180 / pi + 360) %% 360,
      maxsss_threshold = threshold
    )
  })
  list(scenarios = do.call(rbind, scenario_rows), changes = do.call(rbind, changes))
}

fit_one_species <- function(slug, occurrences, target, ecology, selection,
                            template, area) {
  model_dir <- output_path("models", slug)
  cv_dir <- output_path("validation", slug)
  dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)
  status_path <- file.path(model_dir, "status.json")
  pres <- occurrences[occurrences$species_slug == slug, , drop = FALSE]
  if (nrow(pres) < MIN_UNIQUE_PRESENCE_CELLS) stop("Too few presences")
  grid <- complete_grid(template)
  idx <- match(pres$cell, grid$cell)
  pres$x_utm <- grid$x_utm[idx]; pres$y_utm <- grid$y_utm[idx]
  eco <- ecology[ecology$species_slug == slug, ]
  predictors <- selection$predictor[selection$species_slug == slug & selection$selected]
  methods <- model_methods(nrow(pres))
  x_current <- load_predictors("current", predictors)
  pres[, predictors] <- extract(x_current, pres$cell)
  pres$occurrence <- 1L

  accessible <- make_accessible_background(slug, pres, target, eco$pft_scale)
  partition <- make_spatial_partition(slug, pres, accessible$pool, template)
  pres$spatial_fold <- partition$presence_fold
  bg <- balanced_background_sample(slug, accessible$pool,
                                   partition$background_fold, nrow(pres),
                                   partition$k)
  bg[, predictors] <- extract(x_current, bg$cell)
  bg$occurrence <- 0L
  if (any(!complete.cases(pres[, predictors])) ||
      any(!complete.cases(bg[, predictors]))) stop("Missing calibration predictors")

  st_write(accessible$polygon, file.path(cv_dir, "accessible_area.gpkg"),
           delete_dsn = TRUE, quiet = TRUE)
  blocks <- partition$result$blocks
  if (!is.null(blocks)) {
    st_write(blocks, file.path(cv_dir, "spatial_blocks.gpkg"),
             delete_dsn = TRUE, quiet = TRUE)
  }
  write_csv(pres, file.path(cv_dir, "presence_spatial_folds.csv"))
  write_csv(bg, file.path(cv_dir, "background_sample.csv"))
  write_csv(data.frame(
    spatial_fold = seq_len(partition$k),
    presence_count = tabulate(pres$spatial_fold, nbins = partition$k),
    candidate_background_count = partition$background_count,
    sampled_background_count = tabulate(bg$spatial_fold, nbins = partition$k)
  ), file.path(cv_dir, "fold_balance.csv"))

  d <- rbind(pres[, c("cell", "long", "lat", "occurrence", "spatial_fold",
                      predictors)],
             bg[, c("cell", "long", "lat", "occurrence", "spatial_fold",
                    predictors)])
  cv <- fit_spatial_cv(slug, d, predictors, methods, partition$k)
  final_threshold <- median(cv$thresholds$training_oof_maxsss_threshold)
  macro_auc <- mean(cv$fold_metrics$ensemble_roc_auc)
  macro_ap <- mean(cv$fold_metrics$ensemble_average_precision)
  macro_tss <- mean(cv$thresholds$tss)
  fallback <- partition$block_size_km < PRIMARY_BLOCK_SIZE_KM
  interpretation <- interpretation_flag(nrow(pres), macro_auc, macro_tss, fallback)
  importance <- summarise_importance(cv$importance)
  common <- data.frame(species_slug = slug,
                       preferred_common_name = pres$preferred_common_name[1],
                       scientific_name = pres$scientific_name[1])
  write.csv(cv$oof, gzfile(file.path(cv_dir, "spatial_oof_predictions.csv.gz")),
            row.names = FALSE, na = "")
  write_csv(cv$fold_metrics, file.path(cv_dir, "fold_metrics.csv"))
  write_csv(cv$algorithm_metrics, file.path(cv_dir, "algorithm_fold_metrics.csv"))
  write_csv(cv$thresholds, file.path(cv_dir, "crossfit_maxsss_thresholds.csv"))
  write_csv(cv$importance, file.path(cv_dir, "permutation_importance_by_fold.csv"))
  write_csv(cbind(common[rep(1, nrow(importance)), ], importance),
            file.path(model_dir, "permutation_importance_summary.csv"))

  ensemble_metrics <- cbind(common, data.frame(
    n_presence = nrow(pres), n_background = nrow(bg),
    n_spatial_folds = partition$k, desired_spatial_folds = desired_folds(nrow(pres)),
    block_size_km = partition$block_size_km,
    reduced_block_independence = fallback,
    accessible_buffer_km = accessible$buffer_km,
    accessible_buffer_expanded = accessible$expanded,
    guild = eco$guild, pft_scale = eco$pft_scale,
    predictors = paste(predictors, collapse = ";"),
    methods = paste(methods, collapse = ";"),
    macro_spatial_auc = macro_auc, macro_spatial_average_precision = macro_ap,
    macro_crossfit_maxsss_tss = macro_tss,
    macro_crossfit_sensitivity = mean(cv$thresholds$sensitivity),
    macro_crossfit_specificity = mean(cv$thresholds$specificity),
    final_maxsss_threshold = final_threshold,
    threshold_min = min(cv$thresholds$training_oof_maxsss_threshold),
    threshold_max = max(cv$thresholds$training_oof_maxsss_threshold),
    ensemble_rule = ENSEMBLE_RULE, threshold_rule = BINARY_THRESHOLD,
    interpretation = interpretation
  ))
  write_csv(ensemble_metrics, file.path(model_dir, "ensemble_spatial_metrics.csv"))

  alg_summary <- aggregate(cbind(roc_auc, average_precision) ~ method,
                           cv$algorithm_metrics, mean)
  alg_sd <- aggregate(cbind(roc_auc, average_precision) ~ method,
                      cv$algorithm_metrics, sd)
  names(alg_summary)[2:3] <- c("macro_auc", "macro_average_precision")
  names(alg_sd)[2:3] <- c("sd_auc", "sd_average_precision")
  alg_summary <- merge(alg_summary, alg_sd, by = "method", all = TRUE)
  write_csv(cbind(common[rep(1, nrow(alg_summary)), ], alg_summary),
            file.path(model_dir, "algorithm_spatial_metrics.csv"))

  log_message(slug, ": fitting final model set")
  final_models <- fit_model_set(d, predictors, methods, slug, 8000L)
  saveRDS(list(models = final_models, predictors = predictors, methods = methods,
               ensemble_rule = ENSEMBLE_RULE, threshold = final_threshold,
               threshold_rule = BINARY_THRESHOLD, guild = eco$guild,
               pft_scale = eco$pft_scale),
          file.path(model_dir, "final_model_bundle.rds"), compress = "xz")
  ranges <- data.frame(
    predictor = predictors,
    minimum = vapply(predictors, function(p) min(values(x_current[[p]],
      mat = FALSE), na.rm = TRUE), numeric(1)),
    maximum = vapply(predictors, function(p) max(values(x_current[[p]],
      mat = FALSE), na.rm = TRUE), numeric(1))
  )
  write_csv(ranges, file.path(model_dir, "projection_clamping_ranges.csv"))
  stacks <- setNames(lapply(SCENARIOS, load_predictors, predictors = predictors),
                     SCENARIOS)
  projections <- project_species(slug, final_models, predictors, final_threshold,
                                 stacks, ranges, area, pres)
  projections$scenarios <- cbind(common[rep(1, nrow(projections$scenarios)), ],
                                 projections$scenarios,
                                 interpretation = interpretation)
  projections$changes <- cbind(common[rep(1, nrow(projections$changes)), ],
                               projections$changes,
                               interpretation = interpretation)
  write_csv(projections$scenarios, file.path(model_dir, "scenario_summary.csv"))
  write_csv(projections$changes, file.path(model_dir, "range_change_summary.csv"))
  write_json(list(
    complete = TRUE, species_slug = slug, completed_at = format(Sys.time(),
      "%Y-%m-%dT%H:%M:%S%z"), n_presence = nrow(pres), n_background = nrow(bg),
    guild = eco$guild, pft_scale = eco$pft_scale, predictors = predictors,
    methods_requested = methods, methods_final = names(final_models),
    spatial_folds = partition$k, block_size_km = partition$block_size_km,
    accessible_buffer_km = accessible$buffer_km,
    final_maxsss_threshold = final_threshold, interpretation = interpretation
  ), status_path)
  log_message(slug, ": complete; macro AUC=", sprintf("%.3f", macro_auc),
              ", crossfit TSS=", sprintf("%.3f", macro_tss))
  invisible(TRUE)
}


# =============================================================================
# 7. Aggregate evaluation and validate predictions
# =============================================================================

validate_outputs <- function(complete) {
  issues <- character()
  check <- function(condition, message) if (!isTRUE(condition)) issues <<- c(issues, message)
  status <- do.call(rbind, lapply(complete, function(slug) {
    x <- jsonlite::read_json(output_path("models", slug, "status.json"), simplifyVector = TRUE)
    data.frame(species_slug = slug, complete = isTRUE(x$complete))
  }))
  read_species_table <- function(filename) {
    do.call(rbind, lapply(complete, function(slug) {
      p <- output_path("models", slug, filename)
      if (!file.exists(p)) return(NULL)
      read.csv(p, check.names = FALSE)
    }))
  }
  ensemble <- read_species_table("ensemble_spatial_metrics.csv")
  algorithm <- read_species_table("algorithm_spatial_metrics.csv")
  importance <- read_species_table("permutation_importance_summary.csv")
  scenarios <- read_species_table("scenario_summary.csv")
  changes <- read_species_table("range_change_summary.csv")
  # Distinguish the pre-specified algorithm set from algorithms that converged in
  # the full-data refit. Fold-specific successes are recorded in the OOF and
  # algorithm-fold tables; retain final-refit failures in the aggregate record.
  method_status <- do.call(rbind, lapply(complete, function(slug) {
    x <- read_json(output_path("models", slug, "status.json"),
                   simplifyVector = TRUE)
    data.frame(species_slug = slug,
      methods_requested = paste(x$methods_requested, collapse = ";"),
      methods_final_successful = paste(x$methods_final, collapse = ";"))
  }))
  ensemble$methods_requested <- method_status$methods_requested[
    match(ensemble$species_slug, method_status$species_slug)]
  ensemble$methods_final_successful <- method_status$methods_final_successful[
    match(ensemble$species_slug, method_status$species_slug)]
  fold_balance <- do.call(rbind, lapply(complete, function(slug) {
    x <- read.csv(output_path("validation", slug, "fold_balance.csv"))
    x$species_slug <- slug; x
  }))

  tables <- output_path("evaluation")
  write_csv(status, file.path(tables, "model_status.csv"))
  write_csv(ensemble, file.path(tables, "ensemble_spatial_metrics.csv"))
  write_csv(algorithm, file.path(tables, "algorithm_spatial_metrics.csv"))
  write_csv(importance, file.path(tables, "variable_importance.csv"))
  write_csv(scenarios, file.path(tables, "scenario_suitability_summary.csv"))
  write_csv(changes, output_path("range_change", "tables", "range_change.csv"))
  write_csv(fold_balance, file.path(tables, "fold_balance_all_species.csv"))

  check(nrow(ensemble) == length(complete), "Ensemble table is incomplete")
  check(nrow(scenarios) == length(complete) * length(SCENARIOS), "Scenario table is incomplete")
  check(nrow(changes) == length(complete) * (length(SCENARIOS) - 1L), "Range-change table is incomplete")
  check(all(is.finite(ensemble$macro_spatial_auc) &
            ensemble$macro_spatial_auc >= 0 & ensemble$macro_spatial_auc <= 1),
        "Invalid macro spatial AUC")
  check(all(is.finite(ensemble$macro_crossfit_maxsss_tss) &
            ensemble$macro_crossfit_maxsss_tss >= -1 &
            ensemble$macro_crossfit_maxsss_tss <= 1), "Invalid cross-fitted TSS")
  check(all(is.finite(ensemble$final_maxsss_threshold) &
            ensemble$final_maxsss_threshold >= 0 &
            ensemble$final_maxsss_threshold <= 1), "Invalid MaxSSS threshold")
  check(all(ensemble$block_size_km %in% c(PRIMARY_BLOCK_SIZE_KM,
                                          RARE_FALLBACK_BLOCK_SIZE_KM)),
        "Unexpected spatial block size")
  check(all(fold_balance$presence_count >= MIN_PRESENCES_PER_FOLD),
        "A fold contains fewer than two presences")
  check(all(fold_balance$candidate_background_count >= MIN_BACKGROUND_PER_FOLD),
        "A fold contains fewer than 100 candidate backgrounds")
  check(all(fold_balance$sampled_background_count >= MIN_BACKGROUND_PER_FOLD),
        "A fold contains fewer than 100 sampled backgrounds")
  check(all(grepl("MaxSSS", ensemble$threshold_rule, fixed = TRUE)),
        "Unexpected binary threshold rule")

  template <- rast(predictor_path("current", "bio5"))
  area <- cellSize(template, unit = "km"); area[is.na(template)] <- NA
  prediction_count <- 0L; range_count <- 0L; restored <- 0L
  for (slug in complete) {
    bundle_path <- output_path("models", slug, "final_model_bundle.rds")
    check(file.exists(bundle_path), paste(slug, "is missing its final model bundle"))
    bundle <- try(readRDS(bundle_path), silent = TRUE)
    if (!inherits(bundle, "try-error") && length(bundle$models) >= 2L) restored <- restored + 1L
    else issues <- c(issues, paste(slug, "model bundle cannot be restored"))
    for (scenario in SCENARIOS) {
      prefix <- output_path("predictions", slug, paste0(slug, "_", scenario))
      paths <- c(paste0(prefix, "_ensemble_suitability.tif"),
                 paste0(prefix, "_algorithm_sd.tif"),
                 paste0(prefix, "_binary_maxsss.tif"),
                 paste0(prefix, "_novel_predictor_count.tif"))
      check(all(file.exists(paths)), paste(slug, scenario, "prediction raster(s) missing"))
      if (!all(file.exists(paths))) next
      rr <- rast(paths); prediction_count <- prediction_count + nlyr(rr)
      check(compareGeom(template, rr, stopOnError = FALSE),
            paste(slug, scenario, "prediction geometry mismatch"))
      mm <- minmax(rr)
      check(mm[1, 1] >= -1e-6 && mm[2, 1] <= 1 + 1e-6,
            paste(slug, scenario, "suitability outside [0,1]"))
      check(mm[1, 2] >= -1e-6, paste(slug, scenario, "negative algorithm SD"))
      check(mm[1, 3] >= 0 && mm[2, 3] <= 1,
            paste(slug, scenario, "binary map outside 0/1"))
      check(all(unique(na.omit(values(rr[[3]], mat = FALSE))) %in% c(0, 1)),
            paste(slug, scenario, "binary raster is not Boolean"))
    }
    for (scenario in setdiff(SCENARIOS, "current")) {
      p <- output_path("range_change", "maps", slug,
                        paste0(slug, "_", scenario, "_range_change.tif"))
      check(file.exists(p), paste(slug, scenario, "range-change raster missing"))
      if (file.exists(p)) {
        r <- rast(p); range_count <- range_count + 1L
        check(compareGeom(template, r, stopOnError = FALSE),
              paste(slug, scenario, "range geometry mismatch"))
        check(all(unique(na.omit(values(r, mat = FALSE))) %in% 0:3),
              paste(slug, scenario, "range classes outside 0:3"))
      }
    }
  }
  check(restored == length(complete), paste("Restored", restored, "model bundles"))
  check(prediction_count == length(complete) * length(SCENARIOS) * 4L,
        paste("Unexpected prediction-layer count:", prediction_count))
  check(range_count == length(complete) * (length(SCENARIOS) - 1L),
        paste("Unexpected range-change raster count:", range_count))

  binary_files <- list.files(output_path("predictions"),
                             pattern = "binary.*\\.tif$", recursive = TRUE,
                             full.names = TRUE, ignore.case = TRUE)
  check(length(binary_files) == length(complete) * length(SCENARIOS), "Unexpected binary-raster count")
  check(all(grepl("_binary_maxsss\\.tif$", binary_files)),
        "A non-MaxSSS binary prediction exists")
  tol <- 0.02
  check(all(abs(changes$current_suitable_km2 - changes$stable_km2 -
                changes$loss_km2) < tol), "Current extent partition does not close")
  check(all(abs(changes$future_suitable_km2 - changes$stable_km2 -
                changes$gain_km2) < tol), "Future extent partition does not close")
  check(all(abs(changes$net_change_km2 - changes$gain_km2 +
                changes$loss_km2) < tol), "Net change does not equal gain minus loss")

  # Explicit elevation-band audit of the current MaxSSS maps. 
  elevation <- rast(predictor_path("current", "elevation"))
  band_area <- function(binary, condition, total) {
    km2 <- as.numeric(global(binary * condition * area, "sum", na.rm = TRUE)[1, 1])
    data.frame(km2 = km2,
               percent_of_suitable = if (total > 0) 100 * km2 / total else NA_real_)
  }
  lowland_diagnostic <- do.call(rbind, lapply(complete, function(slug) {
    binary <- rast(output_path("predictions", slug,
      paste0(slug, "_current_binary_maxsss.tif")))
    total <- as.numeric(global(binary * area, "sum", na.rm = TRUE)[1, 1])
    below_1000 <- band_area(binary, elevation < 1000, total)
    below_2000 <- band_area(binary, elevation < 2000, total)
    above_3000 <- band_area(binary, elevation >= 3000, total)
    data.frame(
      species_slug = slug,
      current_suitable_below_1000m_km2 = below_1000$km2,
      current_suitable_below_1000m_percent = below_1000$percent_of_suitable,
      current_suitable_below_2000m_km2 = below_2000$km2,
      current_suitable_below_2000m_percent = below_2000$percent_of_suitable,
      current_suitable_at_or_above_3000m_km2 = above_3000$km2,
      current_suitable_at_or_above_3000m_percent = above_3000$percent_of_suitable
    )
  }))
  write_csv(lowland_diagnostic,
            file.path(tables, "current_elevation_band_diagnostic.csv"))
  if (length(issues)) stop("Analytical validation failed: ", paste(issues, collapse = "; "))
  message("All model bundles, fold minima, rasters and range partitions validated.")
}

# =============================================================================
# 8. Execute the complete workflow
# =============================================================================


main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) < 2L || "--help" %in% args) {
    cat("Usage: Rscript SDM_Analysis.R INPUT_DIR OUTPUT_DIR [prepared|curated]\n")
    if ("--help" %in% args) return(invisible(NULL))
    stop("Supply input and output directories; see the input contract above.")
  }
  mode <- if (length(args) >= 3L) match.arg(args[3], c("prepared", "curated")) else "prepared"
  input_dir <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
  output_dir <- normalizePath(args[2], winslash = "/", mustWork = FALSE)
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE,
                                                 no.. = TRUE))) {
    stop("OUTPUT_DIR must be empty to prevent overwriting or mixing model runs.")
  }
  if (identical(tolower(input_dir), tolower(output_dir))) stop("Input and output directories must differ.")
  load_packages()
  options(stringsAsFactors = FALSE, warn = 1)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  assign("OUTPUT_DIR", output_dir, envir = environment(main))
  assign("ENVIRONMENT_DIR", if (mode == "prepared") file.path(input_dir, "environment") else
    file.path(output_dir, "environment"), envir = environment(main))
  for (d in c("prepared", "validation", "models", "predictions", "evaluation")) {
    dir.create(output_path(d), recursive = TRUE, showWarnings = FALSE)
  }
  terraOptions(progress = 0, memfrac = 0.65)
  ecology_path <- file.path(input_dir, "species_ecology.csv")
  ecology <- if (file.exists(ecology_path)) read.csv(ecology_path) else study_ecology()
  require_columns(ecology, c("species_slug", "guild", "pft_scale"), "species_ecology.csv")
  if (anyDuplicated(ecology$species_slug) || any(!ecology$guild %in% names(GUILD_CANDIDATES)) ||
      any(!ecology$pft_scale %in% names(PFT_WINDOWS))) stop("Invalid ecology assignments.")
  if (mode == "curated") {
    prepare_environment(input_dir)
    prepared <- prepare_occurrences(input_dir, ecology)
  } else {
    prepared <- list(
      occurrences = read.csv(file.path(input_dir, "occurrences.csv"), check.names = FALSE),
      target = read.csv(file.path(input_dir, "background_pool.csv")),
      selection = read.csv(file.path(input_dir, "predictor_selection.csv"))
    )
  }
  occurrences <- prepared$occurrences; target <- prepared$target; selection <- prepared$selection
  require_columns(occurrences, c("species_slug", "preferred_common_name", "scientific_name",
                                "cell", "long", "lat"), "occurrences.csv")
  require_columns(target, c("cell", "long", "lat", "x_utm", "y_utm"), "background_pool.csv")
  require_columns(selection, c("species_slug", "guild", "pft_scale", "predictor", "selected"),
                  "predictor_selection.csv")
  if (anyNA(selection$selected) || !is.logical(selection$selected)) stop("selected must be TRUE/FALSE.")
  if (anyDuplicated(occurrences[c("species_slug", "cell")]) || anyDuplicated(target$cell)) {
    stop("Occurrence taxon/cell pairs and background cells must be unique.")
  }
  if ("final_record_id" %in% names(occurrences) && "FINAL_05559" %in% occurrences$final_record_id) {
    stop("The curated wolf exclusion has not been applied.")
  }
  template <- rast(predictor_path("current", "bio5"))
  valid <- which(is.finite(values(template, mat = FALSE)))
  if (any(!occurrences$cell %in% valid) || any(!target$cell %in% valid)) stop("Invalid raster cell indices.")
  if (!identical(as.integer(cellFromXY(template, as.matrix(occurrences[c("long", "lat")]))),
                 as.integer(occurrences$cell))) stop("Occurrence coordinates and cell indices disagree.")
  all_predictors <- c(BIOCLIMATE_VARS, TERRAIN_VARS, unlist(lapply(names(PFT_GROUPS),
    function(g) paste0("pft_", g, "_", names(PFT_WINDOWS)))))
  for (scenario in SCENARIOS) for (p in all_predictors) {
    r <- rast(predictor_path(scenario, p))
    if (!compareGeom(template, r, stopOnError = FALSE) ||
        !identical(is.na(values(r, mat = FALSE)), is.na(values(template, mat = FALSE)))) {
      stop("Predictor geometry/mask mismatch: ", scenario, "/", p)
    }
  }
  counts <- table(occurrences$species_slug)
  slugs <- sort(names(counts)[counts >= MIN_UNIQUE_PRESENCE_CELLS])
  if (!length(slugs) || !all(slugs %in% ecology$species_slug)) stop("Eligible taxa lack ecology assignments.")
  if (!all(slugs %in% selection$species_slug[selection$selected])) stop("Missing selected predictors.")
  for (slug in slugs) {
    s <- selection[selection$species_slug == slug & selection$selected, ]
    e <- ecology[ecology$species_slug == slug, ]
    if (anyDuplicated(s$predictor) || any(!s$predictor %in% all_predictors) ||
        any(s$guild != e$guild) || any(s$pft_scale != e$pft_scale) ||
        nrow(s) < 4L || nrow(s) > max_predictors(unname(counts[slug]))) stop("Invalid predictor selection for ", slug)
  }
  spatial_autocorrelation_diagnostic()
  area <- cellSize(template, unit = "km"); area[is.na(template)] <- NA
  for (slug in slugs) {
    fit_one_species(slug, occurrences, target, ecology, selection, template, area)
  }
  validate_outputs(slugs)
  invisible(NULL)
}

if (sys.nframe() == 0L) main()
