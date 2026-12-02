#!/usr/bin/env Rscript

# Joint KS/CvM rerun for the C2 and small-circle fits in the paper.
# Run from the repository root.
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
source("real_data/comets/utils_comets_data.R", local = TRUE)

paper_comets_joint_control <- function(model, derivative_seed) {
  control <- list(derivative_mc_size = 10000L,
                  derivative_mc_seed = as.integer(derivative_seed))
  if (model == "C2") {
    control$optim_control <- list(observed = list(maxit = 1000L))
  } else {
    control$optim_control <- list(observed = list(maxit = 300L, reltol = 1e-9))
    control$profile_l_max <- 200L
    control$profile_quad_n <- 400L
  }
  control
}

run_paper_comets_joint_case <- function(data, model, B = 1000L,
                                      n_cores = 3L, seed,
                                      derivative_seed = seed + 50000L) {
  model <- match.arg(model, c("C2", "SC"))
  args <- list(
    data = data, h0 = if (model == "C2") "cardioid" else "small_circle",
    distance_type = "geodesic", statistics = c("ks", "cvm"),
    ks_grid = list(mode = "sample_points_unique_distances"),
    B = as.integer(B), n_cores = as.integer(n_cores),
    seed = as.integer(seed), bootstrap = "fast",
    control = paper_comets_joint_control(model, derivative_seed)
  )
  if (model == "C2") args$k <- 2L
  result <- do.call(gofmetric::gof_test, args)
  d <- result$diagnostics
  if (!identical(result$bootstrap$used, "fast") || !identical(result$bootstrap$fallback, FALSE) ||
      !identical(d$fast_multiplier_backend_effective, "cpp") ||
      !identical(d$derivative_method_effective, "score_mc") ||
      !identical(as.integer(d$derivative_mc_size), 10000L) ||
      !identical(as.integer(d$derivative_mc_seed), as.integer(derivative_seed))) {
    stop("Expected joint FAST with C++ and the recorded score-MC configuration.")
  }
  result
}

run_paper_comets_joint <- function(output_dir, B = 1000L, n_cores = 3L) {
  if (dir.exists(output_dir) || file.exists(output_dir)) {
    stop("Use a new output directory to preserve earlier results.")
  }
  if (B < 1L || n_cores < 1L) stop("B and n_cores must be positive.")
  design <- data.frame(
    model = c("C2", "C2", "SC", "SC"),
    period = c("short", "long", "short", "long"),
    seed = c(20260530L, 20260531L, 20260532L, 20260532L),
    stringsAsFactors = FALSE
  )
  data <- load_comets_real_data(finite_normals = "both")
  stopifnot(nrow(data$short$normal) == 784L, nrow(data$long$normal) == 610L)
  design$derivative_seed <- design$seed + 50000L
  design$B <- as.integer(B)
  design$n_cores <- as.integer(n_cores)
  design$derivative_mc_size <- 10000L
  dir.create(output_dir, recursive = TRUE)
  utils::write.csv(design, file.path(output_dir, "manifest.csv"), row.names = FALSE)
  saveRDS(Map(paper_comets_joint_control, design$model, design$derivative_seed),
          file.path(output_dir, "controls.rds"))
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  summaries <- list()
  for (i in seq_len(nrow(design))) {
    job <- design[i, ]
    cat(sprintf("Running %s %s: joint KS/CvM, B=%d, Nderiv=10000, cores=%d\n",
                job$model, job$period, B, n_cores))
    result <- run_paper_comets_joint_case(
      data = data[[job$period]]$normal, model = job$model,
      B = B, n_cores = n_cores,
      seed = job$seed, derivative_seed = job$derivative_seed
    )
    saveRDS(result, file.path(output_dir, paste0(job$model, "_", job$period, ".rds")))
    summaries[[i]] <- data.frame(
      model = job$model, period = job$period, n = result$diagnostics$n,
      B = B, derivative_mc_size = 10000L, n_cores = n_cores,
      ks_pvalue = result$inference$ks$p_value,
      cvm_pvalue = result$inference$cvm$p_value,
      ks_reject = result$inference$ks$reject,
      cvm_reject = result$inference$cvm$reject,
      backend = result$diagnostics$fast_multiplier_backend_effective,
      # Joint sample-grid FAST in main uses the shared preparation and fused C++ kernel.
      kernel = "contiguous_double",
      fused = TRUE,
      shared = TRUE
    )
    utils::write.csv(do.call(rbind, summaries), file.path(output_dir, "summary.csv"),
                     row.names = FALSE)
  }
  invisible(do.call(rbind, summaries))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cli <- list(B = 1000L, n_cores = 3L)
  for (arg in args) {
    if (!grepl("^--[^=]+=.+$", arg)) stop("Use --name=value arguments.")
    pair <- strsplit(substring(arg, 3L), "=", fixed = TRUE)[[1L]]
    cli[[pair[1L]]] <- paste(pair[-1L], collapse = "=")
  }
  unknown <- setdiff(names(cli), c("output_dir", "B", "n_cores"))
  if (length(unknown)) stop("Unknown arguments: ", paste(unknown, collapse = ", "))
  requested_B <- as.integer(cli$B)
  if (is.null(cli$output_dir)) {
    cli$output_dir <- file.path("real_data/reruns",
      paste0("paper_comets_joint_B", requested_B, "_Nderiv10000_",
             format(Sys.time(), "%Y%m%d_%H%M%S")))
  }
  run_paper_comets_joint(output_dir = cli$output_dir, B = requested_B,
                         n_cores = as.integer(cli$n_cores))
}
