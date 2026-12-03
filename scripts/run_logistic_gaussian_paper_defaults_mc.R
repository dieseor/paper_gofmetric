#!/usr/bin/env Rscript

# Production runner for the compositional datasets.
# Datasets are processed sequentially; each multiplier-bootstrap computation
# uses `--n_cores` workers.  Auxiliary screening profiles and univariate or
# multivariate normality diagnostics are deliberately disabled: this runner
# computes only the inferential KS/CvM statistics and bootstrap p-values.

resolve_path <- function(...) {
  candidates <- c(file.path(...), file.path("..", ...), file.path("..", "..", ...))
  hit <- candidates[file.exists(candidates) | dir.exists(candidates)]
  if (!length(hit)) stop(sprintf("Cannot find %s.", file.path(...)))
  hit[[1L]]
}

source(resolve_path("real_data", "logistic_gaussian", "utils_logistic_gaussian_screening.R"))

parse_args <- function(args) {
  settings <- list(
    output_dir = file.path(
      "real_data", "logistic_gaussian", "screening", "fast",
      "paper_table_defaults_score_mc_M10000_B5000_cpp_shared"
    ),
    B = 5000L,
    derivative_mc_size = 10000L,
    n_cores = 5L,
    seed = 20260803L,
    datasets = "all"
  )
  for (arg in args) {
    if (!startsWith(arg, "--")) stop("Arguments must have the form --name=value.")
    pieces <- strsplit(substring(arg, 3L), "=", fixed = TRUE)[[1L]]
    if (length(pieces) != 2L || !pieces[[1L]] %in% names(settings)) {
      stop(sprintf("Unknown or invalid argument: %s", arg))
    }
    settings[[pieces[[1L]]]] <- pieces[[2L]]
  }
  for (name in c("B", "derivative_mc_size", "n_cores", "seed")) {
    settings[[name]] <- as.integer(settings[[name]])
  }
  if (any(!is.finite(unlist(settings[c("B", "derivative_mc_size", "n_cores", "seed")]))) ||
      settings$B < 1L || settings$derivative_mc_size < 1L || settings$n_cores < 1L) {
    stop("`B`, `derivative_mc_size`, `n_cores`, and `seed` must be positive integers.")
  }
  settings
}

paper_datasets <- data.frame(
  dataset = c(
    "Aar_oxides", "ArcticLake", "Boxite", "ClamEast", "ClamWest",
    "HouseholdExp", "Metabolites", "Sediments", "SerumProtein", "SkyeAFM",
    "Activity10", "Activity31", "AnimalVegetation", "Bayesite", "Coxite",
    "DiagnosticProb", "Firework", "Hongite", "Hydrochem", "juraset",
    "Kongite", "PogoJump", "ShiftOperators", "Supervisor",
    "WhiteCells_microscopic", "WhiteCells_image", "Yatquat_preference",
    "Yatquat_panel", "SkyeLavas"
  ),
  source_dataset = c(
    "Aar_oxides", "ArcticLake", "Boxite", "ClamEast", "ClamWest",
    "HouseholdExp", "Metabolites", "Sediments", "SerumProtein", "SkyeAFM",
    "Activity10", "Activity31", "AnimalVegetation", "Bayesite", "Coxite",
    "DiagnosticProb", "Firework", "Hongite", "Hydrochem", "juraset",
    "Kongite", "PogoJump", "ShiftOperators", "Supervisor",
    "WhiteCells_microscopic", "WhiteCells_image", "Yatquat_preference",
    "Yatquat_panel", "SkyeLavasAitchison32"
  ),
  stringsAsFactors = FALSE
)

paper_composition_control <- function(size, derivative_seed) {
  list(derivative_method = "score_mc", derivative_mc_size = size,
       derivative_mc_seed = derivative_seed)
}

paper_composition_test <- function(prepared, settings, dataset_seed, derivative_seed) {
  gofmetric::gof_test(
    prepared$X_closed, "logistic_gaussian", B = settings$B,
    seed = dataset_seed, n_cores = settings$n_cores,
    control = paper_composition_control(settings$derivative_mc_size, derivative_seed)
  )
}

composition_result_row <- function(result, item, prepared, settings,
                                   dataset_seed, derivative_seed) {
  d <- result[["diagnostics"]]
  required <- c(
    "n", "fast_multiplier_backend_effective", "derivative_method_effective",
    "derivative_mc_size", "derivative_mc_seed", "distance_profile_backend_effective",
    "fast_multiplier_cache_corrections_effective"
  )
  missing <- setdiff(required, names(d))
  if (length(missing)) {
    stop("Compositions diagnostics missing required field(s): ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  stopifnot(
    "Compositions require the complete sample and FAST without fallback" =
      identical(as.integer(d[["n"]]), as.integer(prepared$n)) &&
      identical(result$bootstrap$used, "fast") && identical(result$bootstrap$fallback, FALSE),
    "Compositions require C++ FAST and the specified score Monte Carlo configuration" =
      identical(d[["fast_multiplier_backend_effective"]], "cpp") &&
      identical(d[["derivative_method_effective"]], "score_mc") &&
      identical(as.integer(d[["derivative_mc_size"]]), settings$derivative_mc_size) &&
      identical(as.integer(d[["derivative_mc_seed"]]), derivative_seed),
    "Compositions require an effective profile backend" =
      is.character(d[["distance_profile_backend_effective"]]) &&
      length(d[["distance_profile_backend_effective"]]) == 1L,
    "Compositions require an effective correction-cache decision" =
      is.logical(d[["fast_multiplier_cache_corrections_effective"]]) &&
      length(d[["fast_multiplier_cache_corrections_effective"]]) == 1L &&
      !is.na(d[["fast_multiplier_cache_corrections_effective"]])
  )
  data.frame(
    dataset = item$dataset, source_dataset = item$source_dataset,
    n = prepared$n, D = prepared$D, ilr_dimension = prepared$D - 1L,
    B = settings$B, alpha = 0.05, dataset_seed = dataset_seed,
    derivative_method = d[["derivative_method_effective"]],
    derivative_mc_size = d[["derivative_mc_size"]], derivative_mc_seed = d[["derivative_mc_seed"]],
    omega_grid = "sample_points", omega_grid_size = prepared$n,
    bootstrap_method = "fast_multiplier",
    multiplier_backend = d[["fast_multiplier_backend_effective"]],
    correction_cache_effective = d[["fast_multiplier_cache_corrections_effective"]],
    distance_profile_backend = d[["distance_profile_backend_effective"]],
    ks_pvalue = result$inference$ks$p_value, cvm_pvalue = result$inference$cvm$p_value
  )
}

main <- function() {
  settings <- parse_args(commandArgs(trailingOnly = TRUE))
  selected <- if (identical(settings$datasets, "all")) paper_datasets$dataset else {
    strsplit(settings$datasets, ",", fixed = TRUE)[[1L]]
  }
  indices <- match(selected, paper_datasets$dataset)
  if (anyNA(indices) || anyDuplicated(indices) || !length(indices)) {
    stop("Unknown or duplicated compositional dataset.")
  }
  dir.create(settings$output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(
    list(datasets = paper_datasets[indices, , drop = FALSE],
         original_row_indices = indices, settings = settings,
         gofmetric_version = as.character(utils::packageVersion("gofmetric")),
         created_at = Sys.time(), R_version = R.version.string),
    file.path(settings$output_dir, "run_manifest.rds")
  )
  rows <- vector("list", length(indices))
  for (j in seq_along(indices)) {
    i <- indices[[j]]
    item <- paper_datasets[i, , drop = FALSE]
    dataset_seed <- as.integer(settings$seed + 100L * (i - 1L))
    derivative_seed <- as.integer(settings$seed + 50000L + i)
    prepared <- prepare_composition_dataset(item$source_dataset)
    if (!identical(prepared$status, "ok")) stop(sprintf("Could not prepare %s.", item$source_dataset))
    result_path <- file.path(settings$output_dir,
                             sprintf("%s_results.rds", slugify_dataset_name(item$source_dataset)))
    message(sprintf("[%d/%d] %s", j, length(indices), item$dataset))
    if (file.exists(result_path)) {
      checkpoint <- readRDS(result_path)
      if (!identical(checkpoint$data, prepared$X_closed) ||
          !identical(checkpoint$B, settings$B) ||
          !identical(checkpoint$seed, dataset_seed)) {
        stop(sprintf("Incompatible checkpoint for %s. Use a new output directory.", item$dataset))
      }
      result <- checkpoint$result
    } else {
      result <- paper_composition_test(prepared, settings, dataset_seed, derivative_seed)
    }
    rows[[j]] <- composition_result_row(result, item, prepared, settings, dataset_seed, derivative_seed)
    if (!file.exists(result_path)) {
      saveRDS(list(data = prepared$X_closed, B = settings$B, seed = dataset_seed,
                   result = result), result_path)
    }
    utils::write.csv(do.call(rbind, rows[seq_len(j)]),
                     file.path(settings$output_dir, "ks_cvm_pvalues.csv"), row.names = FALSE)
  }
}

if (sys.nframe() == 0L) main()
