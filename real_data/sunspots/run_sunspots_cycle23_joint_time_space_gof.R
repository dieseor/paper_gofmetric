#!/usr/bin/env Rscript

library(gofmetric)

sunspots_joint_with_seed <- function(seed, expr) {
  seed <- as.integer(seed)
  if (length(seed) != 1L || !is.finite(seed)) stop("`seed` must be one finite integer.")
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  eval.parent(substitute(expr))
}

prepare_sunspots_cycle23_joint_time_space_data <- function(
    input_csv,
    start_date = "1997-06-01",
    end_date = "2006-01-01",
    dequantization_seed = 20260711L) {
  if (!file.exists(input_csv)) stop(sprintf("Input CSV not found: %s", input_csv))

  df <- utils::read.csv(input_csv, stringsAsFactors = FALSE)
  required <- c("cycle", "date", "x1", "x2", "x3")
  if (!all(required %in% names(df))) {
    stop(sprintf("Input CSV is missing: %s", paste(setdiff(required, names(df)), collapse = ", ")))
  }
  if (!all(df$cycle == 23L)) stop("The joint runner is restricted to cycle 23 data.")

  recorded_timestamp <- as.POSIXct(df$date, tz = "UTC")
  calendar_day <- as.Date(recorded_timestamp, tz = "UTC")
  start_time <- as.POSIXct(as.Date(start_date), tz = "UTC")
  end_time <- as.POSIXct(as.Date(end_date), tz = "UTC")
  if (is.na(start_time) || is.na(end_time) || start_time >= end_time) {
    stop("`start_date` and `end_date` must define a non-empty chronological interval.")
  }
  day_start <- as.POSIXct(calendar_day, tz = "UTC")
  keep <- !is.na(recorded_timestamp) & day_start >= start_time & day_start < end_time
  retained <- df[keep, , drop = FALSE]
  retained$recorded_timestamp <- recorded_timestamp[keep]
  retained$calendar_day <- calendar_day[keep]
  retained$calendar_day_start <- day_start[keep]
  retained <- retained[order(retained$calendar_day_start, retained$NOAA), , drop = FALSE]
  if (nrow(retained) == 0L) stop("The requested date interval retains no observations.")

  # The recorded date is treated as the center of a one-day observation
  # interval. Break artificial daily ties with an independent centered offset.
  jitter <- sunspots_joint_with_seed(
    dequantization_seed,
    stats::runif(nrow(retained), min = -0.5, max = 0.5)
  )
  jitter <- pmin(
    pmax(jitter, -0.5 + .Machine$double.eps),
    0.5 - .Machine$double.eps
  )
  dequantized_seconds <- as.numeric(retained$calendar_day_start) + jitter * 86400

  # The possible randomized times range from half a day before `start_date`
  # to half a day before the exclusive `end_date`.
  support_start_seconds <- as.numeric(start_time) - 0.5 * 86400
  support_end_seconds <- as.numeric(end_time) - 0.5 * 86400
  span_seconds <- support_end_seconds - support_start_seconds
  s <- (dequantized_seconds - support_start_seconds) / span_seconds
  if (any(!is.finite(s)) || any(s <= 0 | s >= 1)) {
    stop("Centered randomized times must lie strictly inside their support.")
  }

  retained$dequantization_jitter_day <- jitter
  retained$dequantization_jitter_centered_day <- jitter
  retained$dequantized_timestamp <- as.POSIXct(dequantized_seconds, origin = "1970-01-01", tz = "UTC")
  retained$s <- s
  retained$start_date <- start_date
  retained$end_date_exclusive <- end_date
  retained
}

run_sunspots_cycle23_joint_time_space_gof <- function(
    input_csv = file.path("real_data", "sunspots", "output", "sunspots_cycle23_s2_all.csv"),
    output_dir = file.path("real_data", "sunspots", "output", "cycle23_joint_time_space_gof_sampleks_fast"),
    start_date = "1996-08-06",
    end_date = "2008-11-28",
    statistics = c("ks", "cvm"),
    B = 1000L,
    n_cores = 3L,
    dequantization_seed = 20260712L,
    derivative_mc_seed = 20260713L,
    bootstrap_seed = 20260714L,
    derivative_mc_size = 10000L,
    time_quad_n = 64L) {
  retained <- prepare_sunspots_cycle23_joint_time_space_data(
    input_csv, start_date, end_date, dequantization_seed)
  x <- as.matrix(retained[, c("x1", "x2", "x3")])
  result <- gof_test(list(x = x, s = retained$s), "spherical_time_mixture",
                     statistics = statistics, B = B, n_cores = n_cores,
                     seed = bootstrap_seed,
                     control = list(time_quad_n = time_quad_n, profile_l_max = 100L,
                                    profile_quad_n = 400L, derivative_mc_size = derivative_mc_size,
                                    derivative_mc_seed = derivative_mc_seed))
  beta <- result$observed$theta_hat$beta
  gamma <- result$observed$theta_hat$gamma
  d <- result$diagnostics
  stopifnot(result$bootstrap$used == "fast", !result$bootstrap$fallback,
            d$derivative_mc_size == derivative_mc_size, d$derivative_mc_seed == derivative_mc_seed)
  dir.create(output_dir, recursive = TRUE)
  write.csv(retained, file.path(output_dir, "cycle23_joint_time_space_retained_data.csv"), row.names = FALSE)
  # Retain the column names read by the paper's figure script.
  write.csv(data.frame(
    temporal_weight1 = beta$w, temporal_alpha1 = beta$alpha1, temporal_beta1 = beta$beta1,
    temporal_alpha2 = beta$alpha2, temporal_beta2 = beta$beta2,
    a_N = gamma$a, b_N = gamma$b, a_S = gamma$a, b_S = gamma$b, c = gamma$kappa,
    temporal_convergence = beta$opt$convergence, spatial_convergence = gamma$opt$convergence
  ), file.path(output_dir, "cycle23_joint_time_space_mle.csv"), row.names = FALSE)
  summary <- do.call(rbind, lapply(names(result$inference), function(name) {
    inference <- result$inference[[name]]
    data.frame(statistic_type = name, n = nrow(x), B = B, statistic = inference$observed,
               critical_value = inference$critical_value, p_value = inference$p_value,
               Vhat_rcond = d$Vhat_rcond)
  }))
  write.csv(summary, file.path(output_dir, "cycle23_joint_time_space_samplegof_fast_results.csv"),
            row.names = FALSE)
  for (name in names(result$bootstrap$statistics)) {
    values <- result$bootstrap$statistics[[name]]
    write.csv(data.frame(replicate = seq_along(values), statistic = values),
              file.path(output_dir, sprintf("cycle23_joint_time_space_samplegof_fast_bootstrap_%s.csv", name)),
              row.names = FALSE)
  }
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  invisible(result)
}

parse_sunspots_joint_time_space_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 0L) return(list())
  out <- list()
  integer_keys <- c("B", "n_cores", "dequantization_seed",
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
