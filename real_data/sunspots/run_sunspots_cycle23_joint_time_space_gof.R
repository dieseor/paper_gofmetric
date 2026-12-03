#!/usr/bin/env Rscript

# Joint time--space GOF analysis for cycle-23 sunspot-group first records.
# This is intentionally separate from the legacy rank-based conditional runner.

resolve_sunspots_joint_runner_path <- function(...) {
  candidates <- c(file.path(...), file.path("..", ...), file.path("..", "..", ...))
  for (candidate in candidates) {
    if (file.exists(candidate) || dir.exists(candidate)) return(candidate)
  }
  stop(sprintf("Could not resolve path: %s", file.path(...)))
}

sunspots_joint_module_path <- resolve_sunspots_joint_runner_path(
  "real_data", "sunspots", "sunspots_cycle23_joint_time_space.R"
)
source(sunspots_joint_module_path)
source(resolve_sunspots_joint_runner_path("utils.R"))

sunspots_joint_summary_row <- function(statistic_name, inference, fit, diagnostics,
                                       data, settings, elapsed) {
  theta <- fit$theta_hat
  eta <- fit$eta_hat
  data.frame(
    model = sprintf("joint_time_space_%s_small_circle_beta_mixture", settings$hemisphere_regression),
    hemisphere_regression = settings$hemisphere_regression,
    n_parameters = fit$n_parameters,
    statistic_type = if (identical(statistic_name, "ks")) {
      "ks_sample_centers_product_metric"
    } else {
      "cvm_sample_centers_product_metric"
    },
    bootstrap_method = "fast_multiplier_joint_time_space",
    profile_scope = "joint_time_space_product_law",
    product_metric = "0.5 * (geodesic/pi + absolute_time_difference)",
    n = nrow(data$x), n_sample_centers = nrow(data$x), B = settings$B,
    derivative_mc_size = diagnostics[["derivative_mc_size"]],
    n_cores = settings$n_cores,
    observed_profile_n_cores = settings$observed_profile_n_cores,
    start_date = settings$start_date, end_date_exclusive = settings$end_date,
    dequantization_seed = settings$dequantization_seed,
    derivative_mc_seed = settings$derivative_mc_seed,
    bootstrap_seed = settings$bootstrap_seed,
    time_quad_n_per_component = settings$time_quad_n,
    profile_l_max = settings$profile_l_max,
    spatial_quad_n = settings$spatial_quad_n,
    distance_profile_backend = diagnostics[["distance_profile_backend_effective"]],
    statistic = inference$observed,
    critical_value_0.95 = inference$critical_value,
    p_value = inference$p_value,
    temporal_weight1 = eta$weight1,
    temporal_alpha1 = eta$alpha1,
    temporal_beta1 = eta$beta1,
    temporal_alpha2 = eta$alpha2,
    temporal_beta2 = eta$beta2,
    temporal_mean1 = eta$mean1,
    temporal_mean2 = eta$mean2,
    temporal_loglik = fit$temporal_loglik,
    conditional_loglik = fit$conditional_loglik,
    joint_loglik = fit$loglik,
    aic = fit$aic,
    bic = fit$bic,
    a_N = theta$a_N, b_N = theta$b_N, a_S = theta$a_S, b_S = theta$b_S, c = theta$c,
    temporal_convergence = eta$opt$convergence,
    spatial_convergence = theta$opt$convergence,
    temporal_boundary_weight = eta$boundary_flags$weight,
    temporal_boundary_shape_lower = eta$boundary_flags$shape_lower,
    temporal_boundary_shape_upper = eta$boundary_flags$shape_upper,
    vhat_rcond = diagnostics[["Vhat_rcond"]],
    vhat_method = diagnostics[["vhat_method"]],
    total_seconds = elapsed,
    stringsAsFactors = FALSE
  )
}

run_sunspots_cycle23_joint_time_space_gof <- function(
    input_csv = file.path("real_data", "sunspots", "output", "sunspots_cycle23_s2_all.csv"),
    output_dir = file.path("real_data", "sunspots", "output", "cycle23_joint_time_space_gof_sampleks_fast"),
    start_date = "1996-08-06",
    end_date = "2008-11-28",
    statistics = c("ks", "cvm"),
    B = 1000L,
    n_cores = 3L,
    observed_profile_n_cores = n_cores,
    dequantization_seed = 20260712L,
    derivative_mc_seed = 20260713L,
    bootstrap_seed = 20260714L,
    derivative_mc_size = 10000L,
    time_quad_n = 64L) {
  hemisphere_regression <- "shared"
  settings <- list(
    hemisphere_regression = hemisphere_regression, B = B,
    n_cores = n_cores, observed_profile_n_cores = observed_profile_n_cores,
    start_date = start_date, end_date = end_date,
    dequantization_seed = dequantization_seed, derivative_mc_seed = derivative_mc_seed,
    bootstrap_seed = bootstrap_seed, time_quad_n = time_quad_n,
    profile_l_max = 100L, spatial_quad_n = 400L
  )
  total_start <- proc.time()[["elapsed"]]
  retained <- prepare_sunspots_cycle23_joint_time_space_data(
    input_csv = input_csv, start_date = start_date, end_date = end_date,
    dequantization_seed = dequantization_seed
  )
  data <- sunspots_joint_validate_data(
    as.matrix(retained[, c("x1", "x2", "x3")]), retained$s
  )

  result <- gofmetric::gof_test(
    cbind(data$x, data$s), "sunspots_joint_time_space",
    statistics = statistics, B = B, n_cores = n_cores, seed = bootstrap_seed,
    control = list(
      time_quad_n = time_quad_n, profile_l_max = settings$profile_l_max,
      profile_quad_n = settings$spatial_quad_n,
      observed_profile_n_cores = observed_profile_n_cores,
      derivative_mc_size = derivative_mc_size, derivative_mc_seed = derivative_mc_seed
    )
  )
  d <- result[["diagnostics"]]
  required <- c(
    "distance_profile_backend_effective", "fast_multiplier_backend_effective",
    "derivative_method_effective", "derivative_mc_size", "derivative_mc_seed",
    "Vhat_rcond", "vhat_method"
  )
  missing <- setdiff(required, names(d))
  if (length(missing)) {
    stop("Sunspots diagnostics missing required field(s): ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  stopifnot(
    "Sunspots require FAST without fallback" = identical(result$bootstrap$used, "fast") &&
      identical(result$bootstrap$fallback, FALSE),
    "Sunspots require C++ profiles and C++ FAST" =
      identical(d[["distance_profile_backend_effective"]], "cpp") &&
      identical(d[["fast_multiplier_backend_effective"]], "cpp"),
    "Sunspots require the specified score Monte Carlo configuration" =
      identical(d[["derivative_method_effective"]], "score_mc") &&
      identical(as.integer(d[["derivative_mc_size"]]), as.integer(derivative_mc_size)) &&
      identical(as.integer(d[["derivative_mc_seed"]]), as.integer(derivative_mc_seed)),
    "Sunspots require the information-matrix diagnostics" =
      is.numeric(d[["Vhat_rcond"]]) && length(d[["Vhat_rcond"]]) == 1L &&
      is.character(d[["vhat_method"]]) && length(d[["vhat_method"]]) == 1L
  )
  fit <- result$observed$theta_hat
  eta_hat <- fit$eta_hat
  theta_hat <- fit$theta_hat

  center_indices <- seq_len(nrow(data$x))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  diagnostics <- plot_sunspots_cycle23_joint_time_space_diagnostics(data, fit, output_dir)
  retained$temporal_fitted_density <- sunspots_joint_time_density(data$s, eta_hat)
  retained$temporal_pit <- diagnostics$time_pit
  retained$conditional_axial_pit <- diagnostics$axial_pit
  utils::write.csv(retained, file.path(output_dir, "cycle23_joint_time_space_retained_data.csv"), row.names = FALSE)
  utils::write.csv(data.frame(
    hemisphere_regression = hemisphere_regression, n_parameters = fit$n_parameters,
    temporal_weight1 = eta_hat$weight1, temporal_alpha1 = eta_hat$alpha1,
    temporal_beta1 = eta_hat$beta1, temporal_alpha2 = eta_hat$alpha2,
    temporal_beta2 = eta_hat$beta2, temporal_mean1 = eta_hat$mean1,
    temporal_mean2 = eta_hat$mean2, temporal_loglik = fit$temporal_loglik,
    conditional_loglik = fit$conditional_loglik, joint_loglik = fit$loglik,
    aic = fit$aic, bic = fit$bic, a_N = theta_hat$a_N, b_N = theta_hat$b_N,
    a_S = theta_hat$a_S, b_S = theta_hat$b_S, c = theta_hat$c,
    temporal_convergence = eta_hat$opt$convergence, spatial_convergence = theta_hat$opt$convergence,
    temporal_boundary_weight = eta_hat$boundary_flags$weight,
    temporal_boundary_shape_lower = eta_hat$boundary_flags$shape_lower,
    temporal_boundary_shape_upper = eta_hat$boundary_flags$shape_upper,
    stringsAsFactors = FALSE
  ), file.path(output_dir, "cycle23_joint_time_space_mle.csv"), row.names = FALSE)
  utils::write.csv(
    eta_hat$boundary_diagnostics,
    file.path(output_dir, "cycle23_joint_time_space_temporal_boundary_diagnostics.csv"),
    row.names = FALSE
  )
  utils::write.csv(data.frame(
    center_rank = seq_along(center_indices), center_index = center_indices,
    recorded_timestamp = retained$recorded_timestamp[center_indices],
    calendar_day = retained$calendar_day[center_indices],
    dequantization_jitter_day = retained$dequantization_jitter_day[center_indices],
    s = data$s[center_indices], x1 = data$x[center_indices, 1L],
    x2 = data$x[center_indices, 2L], x3 = data$x[center_indices, 3L]
  ), file.path(output_dir, "cycle23_joint_time_space_centers.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(
      n = nrow(data$x), n_sample_centers = length(center_indices),
      observed_profile_n_cores = observed_profile_n_cores,
      derivative_mc_size = d[["derivative_mc_size"]], Vhat_rcond = d[["Vhat_rcond"]],
      vhat_method = d[["vhat_method"]],
      temporal_near_any_bound = any(eta_hat$boundary_diagnostics$near_any_bound),
      temporal_min_distance_to_lower_bound = min(eta_hat$boundary_diagnostics$distance_to_lower),
      temporal_min_distance_to_upper_bound = min(eta_hat$boundary_diagnostics$distance_to_upper)
    ),
    file.path(output_dir, "cycle23_joint_time_space_numerical_diagnostics.csv"),
    row.names = FALSE
  )
  elapsed <- proc.time()[["elapsed"]] - total_start
  bootstrap_statistics <- result$bootstrap$statistics
  observed_statistics <- vapply(result$inference, function(x) x$observed, numeric(1L))
  summary <- do.call(rbind, lapply(names(result$inference), function(statistic_name) {
    sunspots_joint_summary_row(statistic_name, result$inference[[statistic_name]],
                               fit, d, data, settings, elapsed)
  }))
  utils::write.csv(summary, file.path(output_dir, "cycle23_joint_time_space_samplegof_fast_results.csv"), row.names = FALSE)
  for (statistic_name in names(bootstrap_statistics)) {
    utils::write.csv(data.frame(
      replicate = seq_along(bootstrap_statistics[[statistic_name]]),
      statistic = bootstrap_statistics[[statistic_name]]
    ), file.path(output_dir, sprintf("cycle23_joint_time_space_samplegof_fast_bootstrap_%s.csv", statistic_name)), row.names = FALSE)
  }
  utils::write.csv(data.frame(total_seconds = elapsed), file.path(output_dir, "cycle23_joint_time_space_timing.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  invisible(list(
    summary = summary, fit = fit, observed_statistics = observed_statistics,
    bootstrap_statistics = bootstrap_statistics, centers = center_indices,
    timing = list(total_seconds = elapsed), output_dir = output_dir
  ))
}

parse_sunspots_joint_time_space_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 0L) return(list())
  out <- list()
  integer_keys <- c("B", "n_cores", "observed_profile_n_cores", "dequantization_seed",
                    "derivative_mc_seed", "bootstrap_seed", "derivative_mc_size", "time_quad_n")
  character_keys <- c("input_csv", "output_dir", "start_date", "end_date")
  for (arg in args) {
    if (arg %in% c("--help", "-h")) {
      cat("Options: --statistics=ks,cvm", paste0("--", c(integer_keys, character_keys), "=VALUE"), "\n")
      quit(save = "no", status = 0L)
    }
    parts <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1L]]
    if (!startsWith(arg, "--") || length(parts) != 2L) stop(sprintf("Invalid option: %s", arg))
    key <- parts[[1L]]
    value <- parts[[2L]]
    if (key %in% integer_keys) {
      out[[key]] <- as.integer(value)
    } else if (key %in% character_keys) {
      out[[key]] <- value
    } else if (key == "statistics") {
      out[[key]] <- strsplit(tolower(value), ",", fixed = TRUE)[[1L]]
    } else {
      stop(sprintf("Unknown option: %s", key))
    }
  }
  out
}

if (sys.nframe() == 0L) {
  do.call(run_sunspots_cycle23_joint_time_space_gof, parse_sunspots_joint_time_space_args())
}
