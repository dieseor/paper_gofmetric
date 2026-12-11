#!/usr/bin/env Rscript

# Published short- and long-period uniform-beta tests with joint re-estimation.
source("real_data/comets/utils_comets_data.R", local = TRUE)

run_comets_uniform_beta <- function(args = commandArgs(trailingOnly = TRUE)) {
  cli <- list(B = 1000L, n_cores = 8L)
  for (arg in args) {
    if (!grepl("^--[^=]+=.+$", arg)) stop("Use --name=value arguments.")
    pair <- strsplit(substring(arg, 3L), "=", fixed = TRUE)[[1L]]
    if (!pair[1L] %in% c("B", "n_cores", "output_root")) stop("Unknown argument: ", pair[1L])
    cli[[pair[1L]]] <- paste(pair[-1L], collapse = "=")
  }
  B <- as.integer(cli$B)
  n_cores <- min(8L, as.integer(cli$n_cores))
  if (!is.finite(B) || B < 1L || !is.finite(n_cores) || n_cores < 1L) stop("`B` and `n_cores` must be positive.")
  output_root <- cli$output_root
  if (is.null(output_root)) {
    output_root <- file.path("real_data", "reruns", sprintf("comets_uniform_beta_joint_kernel_B%d", B))
  }
  if (file.exists(output_root)) stop("Use a new output directory to preserve earlier results.")
  dir.create(output_root, recursive = TRUE)

  control <- list(
    profile_l_max = 150L,
    profile_quad_n = 100L,
    optim_control = list(observed = list(maxit = 350L, reltol = 1e-9),
                         refit = list(optim = list(maxit = 80L, reltol = 1e-6))),
    progress_bar = TRUE
  )
  comets <- load_comets_real_data(finite_normals = "both")
  joint_seeds <- c(short = 20261711L, long = 20261712L)
  rows <- list()

  for (dataset in names(joint_seeds)) {
    x <- comets[[dataset]]$normal
    label <- paste0(dataset, "_period")
    out <- file.path(output_root, paste0(label, "_uniform_beta_mixture"))
    dir.create(out)
    start <- proc.time()[["elapsed"]]
    result <- gofmetric::gof_test(
      data = x, h0 = "uniform_beta_mixture", bootstrap = "reestimated",
      statistics = c("ks", "cvm"),
      distance_type = "geodesic", B = B, n_cores = n_cores, seed = joint_seeds[[dataset]],
      keep = list(bootstrap_statistics = FALSE), control = control
    )
    elapsed_seconds <- proc.time()[["elapsed"]] - start
    if (!identical(result$bootstrap$used, "reestimated") || !identical(result$bootstrap$fallback, FALSE)) {
      stop("Expected direct re-estimation in the joint uniform-beta test.")
    }
    saveRDS(result, file.path(out, "gof_joint_ks_cvm.rds"))
    theta <- result$observed$theta_hat
    inference <- result$inference
    rows[[dataset]] <- data.frame(
      dataset = label, model = "uniform_beta_mixture", n = nrow(x), B = B, n_cores = n_cores,
      seed = joint_seeds[[dataset]], gof_ks_observed = inference$ks$observed,
      gof_ks_p_value = inference$ks$p_value, gof_cvm_observed = inference$cvm$observed,
      gof_cvm_p_value = inference$cvm$p_value, bootstrap_method = result$bootstrap$used,
      # The joint sample-grid route in main shares the preparation and fuses re-estimation.
      shared_sample_ks_cvm_cache = TRUE, reestimated_fuse_ks_cvm_effective = TRUE,
      elapsed_seconds = elapsed_seconds, mu_1 = theta$mu[[1L]], mu_2 = theta$mu[[2L]],
      mu_3 = theta$mu[[3L]], weight_uniform = theta$weight_uniform, alpha = theta$alpha, beta = theta$beta
    )
    utils::write.csv(rows[[dataset]][, c("model", "mu_1", "mu_2", "mu_3", "weight_uniform", "alpha", "beta")],
                     file.path(out, "theta_hat.csv"), row.names = FALSE)
  }
  utils::write.csv(do.call(rbind, rows), file.path(output_root, "comets_uniform_beta_joint_summary.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_root, "sessionInfo.txt"))
  writeLines(c(
    "Joint KS and CvM with direct re-estimation and a common fit per replicate.",
    "Observed fit: BFGS maxit = 350, reltol = 1e-9; refits: maxit = 80, reltol = 1e-6.",
    "Geodesic Legendre profiles of degree 150 with 100 nodes.",
    "Historical seeds: 20261711 (short) and 20261712 (long)."
  ), file.path(output_root, "manifest.txt"))
  message("Joint uniform-beta run written to: ", normalizePath(output_root))
}

if (sys.nframe() == 0L) run_comets_uniform_beta()
