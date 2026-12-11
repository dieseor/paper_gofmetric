#!/usr/bin/env Rscript

# Section 6 HvMF experiments. S5 and S6 also use the checkpoint and bootstrap helpers below.

library(gofmetric)

source("scripts/simulation_helpers.R", local = TRUE)

`%||%` <- function(x, y) if (is.null(x)) y else x

section6_families <- "hvmf"

parse_section6_csv <- function(value, default, storage.mode = "numeric") {
  if (is.null(value) || !nzchar(value)) return(default)
  values <- trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
  switch(
    storage.mode,
    integer = as.integer(values),
    numeric = as.numeric(values),
    character = as.character(values),
    stop("Unsupported storage mode.")
  )
}

section6_seed <- function(base_seed, design_id, rep, stream = 0L) {
  modulus <- 2147483647
  value <- (as.numeric(base_seed) + 1000003 * as.numeric(design_id) +
    1009 * as.numeric(rep) + 10000019 * as.numeric(stream)) %% modulus
  as.integer(value) + 1L
}

section6_e <- function(d, index = 1L) {
  out <- numeric(d)
  out[[as.integer(index)]] <- 1
  out
}

section6_hvmf_radial_mu1 <- function(d, c_shift) {
  rho0 <- asinh(1)
  rho1 <- rho0 + c_shift / sqrt(d)
  c(cosh(rho1), sinh(rho1) * section6_e(d))
}

section6_scenario_catalog <- function() {
  list(
    hvmf_1_mixture = list(
      family = "hvmf",
      alternative = "halfway_hvmf_location_mixture",
      description = "(1-beta/2) HvMF((sqrt(2),e1),d) + (beta/2) HvMF((sqrt(2),e2),d)"
    ),
    hvmf_1_radial_c_sqrt2 = list(
      family = "hvmf",
      alternative = "radial_hvmf_location_mixture_c_sqrt2",
      description = "(1-beta/2) HvMF((sqrt(2),e1),d) + (beta/2) HvMF(mu1,d), d_H(mu0,mu1)=sqrt(2/d)"
    ),
    hvmf_2_angular_sqrt_d_concentration = list(
      family = "hvmf",
      alternative = "conditional_angular_hvmf_mixture_sqrt_d_concentration",
      description = "(1-beta) HvMF((sqrt(2),e1),2sqrt(d)) + beta Q_delta, delta=pi/5"
    )
  )
}

make_section6_design <- function(family,
                                 dimensions = c(2L, 10L),
                                 n_values = c(50L, 100L, 200L, 400L),
                                 beta_values = c(0, 0.5, 1),
                                 scenarios = NULL) {
  if (!family %in% section6_families) stop("Unknown Section 6 family.")
  catalog <- section6_scenario_catalog()
  available <- names(catalog)[vapply(catalog, function(x) identical(x$family, family), logical(1))]
  scenario_names <- if (is.null(scenarios)) {
    available
  } else {
    scenarios <- unique(as.character(scenarios))
    invalid <- setdiff(scenarios, available)
    if (length(invalid)) {
      stop(sprintf("Invalid scenario(s) for family '%s': %s", family, paste(invalid, collapse = ", ")))
    }
    scenarios
  }
  rows <- list()
  index <- 1L
  for (scenario in scenario_names) {
    for (d in sort(unique(as.integer(dimensions)))) {
      for (n in sort(unique(as.integer(n_values)))) {
        for (beta in sort(unique(as.numeric(beta_values)))) {
          rows[[index]] <- data.frame(
            scenario = scenario,
            family = family,
            alternative = catalog[[scenario]]$alternative,
            description = catalog[[scenario]]$description,
            d = d,
            n = n,
            beta = beta,
            stringsAsFactors = FALSE
          )
          index <- index + 1L
        }
      }
    }
  }
  design <- do.call(rbind, rows)
  design$design_id <- seq_len(nrow(design))
  design
}

# Angular contamination used in the HvMF experiments.
rhvmf_angular_mixture <- local({
  quantile_cache <- new.env(parent = emptyenv())

  function(n, mu, kappa, delta, tangent) {
    n <- as.integer(n)
    mu <- as.numeric(mu)
    q <- length(mu) - 1L
    p_max <- 0.999

    spatial_norm <- sqrt(sum(mu[-1L]^2))
    chi <- asinh(spatial_norm)
    mean_direction <- if (spatial_norm > sqrt(.Machine$double.eps)) {
      mu[-1L] / spatial_norm
    } else {
      c(1, rep.int(0, q - 1L))
    }

    cache_key <- paste(
      q,
      formatC(kappa, digits = 17, format = "fg"),
      formatC(chi, digits = 17, format = "fg"),
      sep = "_"
    )
    if (exists(cache_key, envir = quantile_cache, inherits = FALSE)) {
      quantile_table <- get(cache_key, envir = quantile_cache, inherits = FALSE)
    } else {
      quantile_table <- gofmetric:::hvmf_build_radial_quantile_table(
        q = q,
        kappa = kappa,
        chi = chi,
        p_max = p_max
      )
      assign(cache_key, quantile_table, envir = quantile_cache)
    }

    radial_probability <- runif(n, min = 0, max = p_max)
    u <- approx(
      x = quantile_table$base,
      y = quantile_table$quantile_values,
      xout = radial_probability,
      rule = 2
    )$y
    lambda <- kappa * sinh(chi) * sinh(u)
    signs <- sample(c(-1, 1), size = n, replace = TRUE)
    angular_part <- matrix(NA_real_, nrow = n, ncol = q)
    zero_lambda <- !is.finite(lambda) | lambda <= .Machine$double.eps

    if (any(zero_lambda)) {
      if (q == 2L) {
        uniform_angles <- runif(sum(zero_lambda), min = -pi, max = pi)
        angular_part[zero_lambda, ] <- cbind(cos(uniform_angles),
                                             sin(uniform_angles))
      } else {
        angular_part[zero_lambda, ] <- rotasym::r_unif_sphere(
          n = sum(zero_lambda),
          p = q
        )
      }
    }

    for (index in which(!zero_lambda)) {
      angular_part[index, ] <- rotasym::r_vMF(
        n = 1L,
        mu = cos(delta) * mean_direction + signs[[index]] * sin(delta) * tangent,
        kappa = lambda[[index]]
      )
    }

    cbind(cosh(u), sinh(u) * angular_part)
  }
})

generate_section6_sample <- function(design_row) {
  scenario <- as.character(design_row$scenario)
  d <- as.integer(design_row$d)
  n <- as.integer(design_row$n)
  beta <- as.numeric(design_row$beta)
  e1 <- section6_e(d)

  if (identical(scenario, "hvmf_1_mixture")) {
    mu0 <- c(sqrt(2), section6_e(d))
    mu1 <- c(sqrt(2), section6_e(d, index = 2L))
    choose_alt <- stats::runif(n) < beta / 2
    x <- gofmetric:::rhvmf_polar(n, mu = mu0, kappa = d)
    if (any(choose_alt)) {
      x[choose_alt, ] <- gofmetric:::rhvmf_polar(sum(choose_alt), mu = mu1, kappa = d)
    }
    return(x)
  }

  if (identical(scenario, "hvmf_1_radial_c_sqrt2")) {
    mu0 <- c(sqrt(2), e1)
    mu1 <- section6_hvmf_radial_mu1(d, sqrt(2))
    choose_alt <- stats::runif(n) < beta / 2
    x <- gofmetric:::rhvmf_polar(n, mu = mu0, kappa = d)
    if (any(choose_alt)) {
      x[choose_alt, ] <- gofmetric:::rhvmf_polar(sum(choose_alt), mu = mu1, kappa = d)
    }
    return(x)
  }

  if (identical(scenario, "hvmf_2_angular_sqrt_d_concentration")) {
    mu0 <- c(sqrt(2), section6_e(d))
    tangent <- section6_e(d, index = 2L)
    kappa <- 2 * sqrt(d)
    choose_alt <- stats::runif(n) < beta
    x <- gofmetric:::rhvmf_polar(n, mu = mu0, kappa = kappa)
    if (any(choose_alt)) {
      x[choose_alt, ] <- rhvmf_angular_mixture(
        sum(choose_alt), mu = mu0, kappa = kappa,
        delta = pi / 5, tangent = tangent
      )
    }
    return(x)
  }

  stop(sprintf("Unsupported scenario '%s'.", scenario))
}

run_section6_bootstrap <- function(design_row, x, B, seed, derivative_seed = NULL,
                                   derivative_mc_size = 10000L,
                                   derivative_method = "score_mc",
                                   n_cores = 1L) {
  family <- as.character(design_row$family)
  args <- list(data = x, h0 = family, B = as.integer(B), seed = as.integer(seed),
               n_cores = as.integer(n_cores), keep = list(bootstrap_statistics = FALSE))
  if (family %in% c("vmf", "vmf_fixed_kappa")) args$distance_type <- "geodesic"
  if (family == "vmf_fixed_kappa") args$kappa <- design_row$kappa
  args$control <- if (family == "vmf_fixed_kappa") {
    list(derivative_grid_size = 4097L)
  } else if (derivative_method == "score_mc") {
    list(derivative_method = derivative_method, derivative_mc_size = derivative_mc_size,
         derivative_mc_seed = derivative_seed)
  } else {
    list(derivative_method = derivative_method)
  }
  do.call(gofmetric::gof_test, args)
}

section6_inference <- function(out, fit) {
  if (fit$bootstrap$used != "fast" || fit$bootstrap$fallback) {
    stop("Section 6 requires the fast bootstrap without fallback.")
  }
  out$ks_pvalue <- fit$inference$ks$p_value
  out$cvm_pvalue <- fit$inference$cvm$p_value
  out$ks_reject <- fit$inference$ks$reject
  out$cvm_reject <- fit$inference$cvm$reject
  out$bootstrap_method_effective <- fit$bootstrap$used
  out$fallback_to_reestimated <- fit$bootstrap$fallback
  out
}

empty_section6_results <- function() {
  data.frame(
    scenario = character(), family = character(), alternative = character(), d = integer(), n = integer(), beta = numeric(),
    design_id = integer(), rep = integer(), status = character(), error_message = character(),
    ks_pvalue = numeric(), cvm_pvalue = numeric(), ks_reject = logical(), cvm_reject = logical(),
    bootstrap_method_requested = character(), bootstrap_method_effective = character(), fallback_to_reestimated = logical(),
    derivative_method_requested = character(),
    ks_grid = character(),
    seed_data = integer(), seed_bootstrap = integer(), seed_derivative = integer(), elapsed_seconds = numeric(),
    stringsAsFactors = FALSE
  )
}

run_section6_job <- function(job, B, base_seed, derivative_mc_size,
                             derivative_method = "score_mc") {
  started <- proc.time()[["elapsed"]]
  data_seed <- section6_seed(base_seed, job$design_id, job$rep, 0L)
  bootstrap_seed <- section6_seed(base_seed, job$design_id, job$rep, 1L)
  derivative_seed <- section6_seed(base_seed, job$design_id, job$rep, 2L)
  out <- data.frame(
    scenario = as.character(job$scenario), family = as.character(job$family), alternative = as.character(job$alternative),
    d = as.integer(job$d), n = as.integer(job$n), beta = as.numeric(job$beta), design_id = as.integer(job$design_id),
    rep = as.integer(job$rep), status = "ok", error_message = NA_character_,
    ks_pvalue = NA_real_, cvm_pvalue = NA_real_, ks_reject = NA, cvm_reject = NA,
    bootstrap_method_requested = "fast", bootstrap_method_effective = NA_character_, fallback_to_reestimated = NA,
    derivative_method_requested = derivative_method,
    ks_grid = "sample_unique_distances",
    seed_data = data_seed, seed_bootstrap = bootstrap_seed, seed_derivative = derivative_seed,
    elapsed_seconds = NA_real_, stringsAsFactors = FALSE
  )
  out <- tryCatch({
    set.seed(data_seed)
    x <- generate_section6_sample(job)
    fit <- run_section6_bootstrap(
      job, x, B, bootstrap_seed, derivative_seed, derivative_mc_size,
      derivative_method = derivative_method
    )
    out <- section6_inference(out, fit)
    out
  }, error = function(e) {
    out$status <- "error"
    out$error_message <- conditionMessage(e)
    out
  })
  out$elapsed_seconds <- proc.time()[["elapsed"]] - started
  out
}

section6_write_atomic_csv <- function(x, path) {
  temporary <- paste0(path, ".tmp")
  utils::write.csv(x, temporary, row.names = FALSE)
  if (!file.rename(temporary, path)) stop(sprintf("Could not update '%s'.", path))
}

section6_output_lock_path <- function(output_dir) {
  file.path(output_dir, ".section6.lock")
}

section6_acquire_output_lock <- function(output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  lock_path <- section6_output_lock_path(output_dir)
  acquired <- dir.create(lock_path, showWarnings = FALSE)
  if (!isTRUE(acquired)) {
    owner_path <- file.path(lock_path, "owner.txt")
    owner <- if (file.exists(owner_path)) {
      paste(readLines(owner_path, warn = FALSE), collapse = "; ")
    } else {
      "owner metadata unavailable"
    }
    stop(sprintf(
      "Section 6 output directory '%s' is already locked by another process or job (%s).",
      output_dir, owner
    ), call. = FALSE)
  }

  initialized <- FALSE
  on.exit({
    if (!initialized && dir.exists(lock_path)) {
      unlink(lock_path, recursive = TRUE, force = TRUE)
    }
  }, add = TRUE)

  hostname <- unname(Sys.info()[["nodename"]])
  if (is.null(hostname) || is.na(hostname) || !nzchar(hostname)) {
    hostname <- "unknown"
  }
  slurm_job_id <- Sys.getenv("SLURM_JOB_ID", unset = "")
  if (!nzchar(slurm_job_id)) slurm_job_id <- "unavailable"
  acquired_at <- format(Sys.time(), "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")
  owner_token <- paste(hostname, Sys.getpid(), acquired_at, sep = "|")
  owner <- c(
    sprintf("slurm_job_id: %s", slurm_job_id),
    sprintf("hostname: %s", hostname),
    sprintf("pid: %d", Sys.getpid()),
    sprintf("acquired_at_utc: %s", acquired_at),
    sprintf("owner_token: %s", owner_token)
  )
  writeLines(owner, file.path(lock_path, "owner.txt"))
  initialized <- TRUE

  structure(
    list(path = lock_path, owner_token = owner_token),
    class = "section6_output_lock"
  )
}

section6_release_output_lock <- function(lock) {
  if (is.null(lock) || is.null(lock$path) || !dir.exists(lock$path)) {
    return(invisible(FALSE))
  }
  owner_path <- file.path(lock$path, "owner.txt")
  owner <- if (file.exists(owner_path)) readLines(owner_path, warn = FALSE) else character()
  expected <- sprintf("owner_token: %s", lock$owner_token)
  if (!expected %in% owner) {
    warning(sprintf(
      "Refusing to release Section 6 lock '%s' because its owner token changed.",
      lock$path
    ), call. = FALSE)
    return(invisible(FALSE))
  }
  unlink(lock$path, recursive = TRUE, force = TRUE)
  invisible(!dir.exists(lock$path))
}

section6_design_key <- function(x, include_rep = FALSE) {
  required <- c("scenario", "d", "n", "beta")
  if (!all(required %in% names(x))) {
    stop("Section 6 design rows must contain scenario, d, n, and beta.")
  }
  pieces <- list(
    as.character(x$scenario),
    as.integer(x$d),
    as.integer(x$n),
    formatC(as.numeric(x$beta), digits = 16L, format = "fg", flag = "#")
  )
  if (isTRUE(include_rep)) {
    if (!"rep" %in% names(x)) stop("Replication rows must contain `rep`.")
    pieces <- c(pieces, list(as.integer(x$rep)))
  }
  do.call(paste, c(pieces, sep = "|"))
}

section6_validate_manifest_design <- function(manifest_path, design, M, B,
                                              base_seed,
                                              derivative_mc_size,
                                              derivative_method = "score_mc") {
  if (!file.exists(manifest_path)) return(invisible(TRUE))
  manifest <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
  required <- c(
    "scenario", "d", "n", "beta", "M", "B", "base_seed",
    "ks_grid",
    "fast_multiplier_backend", "fast_multiplier_cpp_kernel", "fused_ks_cvm_kernel"
  )
  if (!is.null(derivative_mc_size)) required <- c(required, "derivative_mc_size")
  if (!all(required %in% names(manifest))) {
    stop("Existing Section 6 manifest is incomplete; use a new output directory.")
  }

  checks <- c(
    design = setequal(section6_design_key(manifest), section6_design_key(design)),
    M = all(as.integer(manifest$M) == as.integer(M)),
    B = all(as.integer(manifest$B) == as.integer(B)),
    base_seed = all(as.integer(manifest$base_seed) == as.integer(base_seed)),
    derivative_mc_size = is.null(derivative_mc_size) || all(
      as.integer(manifest$derivative_mc_size) == as.integer(derivative_mc_size)
    ),
    derivative_method = all(
      as.character(
        if ("derivative_method" %in% names(manifest)) {
          manifest$derivative_method
        } else {
          rep.int("score_mc", nrow(manifest))
        }
      ) == as.character(derivative_method)
    ),
    ks_grid = all(as.character(manifest$ks_grid) == "sample_unique_distances"),
    fast_multiplier_backend = all(
      as.character(manifest$fast_multiplier_backend) == "cpp"
    ),
    fast_multiplier_cpp_kernel = all(
      as.character(manifest$fast_multiplier_cpp_kernel) == "contiguous_double"
    ),
    fused_ks_cvm_kernel = all(as.logical(manifest$fused_ks_cvm_kernel))
  )
  checks[is.na(checks)] <- FALSE
  if (!all(checks)) {
    stop(sprintf(
      paste(
        "The existing output directory has an incompatible Section 6 manifest",
        "(mismatched fields: %s). Do not resume into it; use a new output",
        "directory or recover matching rows first."
      ),
      paste(names(checks)[!checks], collapse = ", ")
    ), call. = FALSE)
  }
  invisible(TRUE)
}

section6_make_manifest <- function(design, M, B, cores, base_seed,
                                   derivative_mc_size,
                                   derivative_method = "score_mc") {
  transform(design,
    M = as.integer(M), B = as.integer(B), cores = as.integer(cores),
    base_seed = as.integer(base_seed), derivative_mc_size = as.integer(derivative_mc_size),
    derivative_method = as.character(derivative_method),
    ks_grid = "sample_unique_distances", bootstrap_method = "fast_multiplier",
    fast_multiplier_backend = "cpp",
    fast_multiplier_cpp_kernel = "contiguous_double",
    fused_ks_cvm_kernel = TRUE
  )
}

summarize_section6_results <- function(results) {
  ok <- results[results$status == "ok", , drop = FALSE]
  if (nrow(ok) == 0L) return(data.frame())
  keys <- interaction(ok$scenario, ok$d, ok$n, ok$beta, drop = TRUE)
  out <- lapply(split(ok, keys), function(x) data.frame(
    scenario = x$scenario[[1L]], family = x$family[[1L]], alternative = x$alternative[[1L]],
    d = x$d[[1L]], n = x$n[[1L]], beta = x$beta[[1L]], M = nrow(x),
    rejection_ks = mean(x$ks_reject), rejection_cvm = mean(x$cvm_reject), stringsAsFactors = FALSE
  ))
  do.call(rbind, out)
}

section6_write_status <- function(path, family, total, completed, results, started, cores) {
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  successful <- results$elapsed_seconds[results$status == "ok"]
  per_job <- if (length(successful)) mean(successful) else NA_real_
  eta <- if (is.finite(per_job)) per_job * (total - completed) / cores else NA_real_
  writeLines(c(
    sprintf("family: %s", family),
    sprintf("updated: %s", format(Sys.time(), tz = "Europe/Madrid")),
    sprintf("completed: %d/%d", completed, total),
    sprintf("remaining: %d", total - completed),
    sprintf("elapsed_seconds: %.1f", elapsed),
    sprintf("mean_seconds_per_successful_job: %s", if (is.finite(per_job)) format(round(per_job, 3), nsmall = 3) else "NA"),
    sprintf("eta_seconds: %s", if (is.finite(eta)) format(round(eta), scientific = FALSE) else "NA"),
    sprintf("ok: %d", sum(results$status == "ok")),
    sprintf("nonconforming: %d", sum(results$status == "nonconforming")),
    sprintf("errors: %d", sum(results$status == "error"))
  ), path)
}

section6_progress <- function(completed, total, started, results, cores, width = 34L) {
  proportion <- completed / total
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  successful <- results$elapsed_seconds[results$status == "ok"]
  per_job <- if (length(successful)) mean(successful) else NA_real_
  eta <- if (is.finite(per_job)) per_job * (total - completed) / cores else NA_real_
  bar <- paste0(strrep("=", floor(width * proportion)), strrep("-", width - floor(width * proportion)))
  cat(sprintf("\r[%s] %6.2f%%  %d/%d  elapsed %s  ETA %s", bar, 100 * proportion, completed, total,
    format(round(elapsed), units = "secs"), if (is.finite(eta)) format(round(eta), units = "secs") else "--"))
  if (completed == total) cat("\n")
  flush.console()
}

# Refill each worker slot as soon as its replication finishes.
section6_run_dynamic_queue <- function(pending, B, base_seed,
                                       derivative_mc_size,
                                       derivative_method,
                                       cores, checkpoint_results,
                                       on_checkpoint, on_progress) {
  if (nrow(pending) == 0L) return(invisible(NULL))
  workers <- min(as.integer(cores), nrow(pending))
  next_job <- 1L
  finished <- 0L
  buffer <- empty_section6_results()
  active <- list()
  on.exit({
    if (length(active)) {
      try(parallel:::mckill(unname(active), signal = 2L), silent = TRUE)
    }
  }, add = TRUE)
  submit <- function(index) {
    process <- parallel::mcparallel(
      run_section6_job(pending[index, , drop = FALSE], B, base_seed,
                       derivative_mc_size, derivative_method),
      mc.set.seed = FALSE, silent = TRUE
    )
    active[[as.character(process$pid)]] <<- process
  }
  for (worker in seq_len(workers)) {
    submit(next_job)
    next_job <- next_job + 1L
  }
  while (finished < nrow(pending)) {
    received <- parallel::mccollect(active, wait = FALSE, timeout = -1)
    if (is.null(received)) next
    for (pid in names(received)) {
      active[[pid]] <- NULL
      result <- received[[pid]]
      if (!is.data.frame(result) || nrow(result) != 1L) {
        stop("A Section 6 worker returned an invalid replication result.", call. = FALSE)
      }
      buffer <- rbind(buffer, result)
      finished <- finished + 1L
      if (next_job <= nrow(pending)) {
        submit(next_job)
        next_job <- next_job + 1L
      }
      if (nrow(buffer) >= checkpoint_results || finished == nrow(pending)) {
        on_checkpoint(buffer, finished)
        buffer <- empty_section6_results()
      }
      on_progress(finished)
    }
  }
  invisible(NULL)
}

run_section6_family <- function(family,
                                output_dir,
                                M = 1000L,
                                B = 5000L,
                                dimensions = c(2L, 10L),
                                n_values = c(50L, 100L, 200L, 400L),
                                beta_values = c(0, 0.5, 1),
                                cores = 8L,
                                base_seed = 20260727L,
                                derivative_mc_size = 10000L,
                                derivative_method = "score_mc",
                                checkpoint_results = 64L,
                                show_progress = TRUE,
                                scenarios = NULL) {
  family <- tolower(family)
  if (!family %in% section6_families) stop("`family` must be hvmf.")
  cores <- as.integer(cores)
  if (!is.finite(cores) || cores < 1L) stop("`cores` must be a positive integer.")
  if (.Platform$OS.type != "unix" && cores > 1L) stop("This runner requires a Unix platform for outer parallelism.")
  derivative_method <- tolower(as.character(derivative_method))
  if (identical(derivative_method, "auto")) {
    derivative_method <- "score_mc"
  }
  if (length(derivative_method) != 1L ||
      !derivative_method %in% c("score_mc", "quadrature")) {
    stop("`derivative_method` must be either 'score_mc' or 'quadrature'.")
  }
  checkpoint_results <- as.integer(checkpoint_results)
  if (!is.finite(checkpoint_results) || checkpoint_results < 1L) {
    stop("`checkpoint_results` must be a positive integer.")
  }

  design <- make_section6_design(family, dimensions, n_values, beta_values, scenarios = scenarios)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_lock <- section6_acquire_output_lock(output_dir)
  on.exit(section6_release_output_lock(output_lock), add = TRUE)
  result_path <- file.path(output_dir, "raw_results.csv")
  manifest_path <- file.path(output_dir, "manifest.csv")
  status_path <- file.path(output_dir, "progress_status.txt")
  summary_path <- file.path(output_dir, "summary.csv")
  log_path <- file.path(output_dir, "run.log")
  section6_validate_manifest_design(
    manifest_path, design, M = M, B = B,
    base_seed = base_seed,
    derivative_mc_size = derivative_mc_size,
    derivative_method = derivative_method
  )
  if (!file.exists(manifest_path)) {
    section6_write_atomic_csv(section6_make_manifest(
      design, M, B, cores, base_seed, derivative_mc_size,
      derivative_method = derivative_method
    ), manifest_path)
  }
  existing <- if (file.exists(result_path)) {
    utils::read.csv(result_path, stringsAsFactors = FALSE)
  } else {
    empty_section6_results()
  }
  jobs <- merge(design, data.frame(rep = seq_len(as.integer(M))), by = NULL)
  key <- function(x) paste(x$design_id, x$rep, sep = "|")
  done <- if (nrow(existing)) {
    section6_design_key(existing[existing$status == "ok", , drop = FALSE], include_rep = TRUE)
  } else {
    character()
  }
  pending <- jobs[!section6_design_key(jobs, include_rep = TRUE) %in% done, , drop = FALSE]
  started <- Sys.time()
  completed <- nrow(jobs) - nrow(pending)
  cat(sprintf("%s family=%s M=%d B=%d cores=%d derivative_method=%s pending=%d\n", format(started, tz = "Europe/Madrid"), family, M, B, cores, derivative_method, nrow(pending)), file = log_path, append = TRUE)
  section6_write_status(status_path, family, nrow(jobs), completed, existing, started, cores)
  if (isTRUE(show_progress)) section6_progress(completed, nrow(jobs), started, existing, cores)
  if (nrow(pending) == 0L) return(invisible(list(results = existing, summary = summarize_section6_results(existing))))

  section6_run_dynamic_queue(
    pending = pending, B = B, base_seed = base_seed,
    derivative_mc_size = derivative_mc_size,
    derivative_method = derivative_method,
    cores = cores, checkpoint_results = checkpoint_results,
    on_checkpoint = function(rows, finished) {
    existing <<- rbind(existing, rows)
    existing <- existing[order(existing$design_id, existing$rep), , drop = FALSE]
    section6_write_atomic_csv(existing, result_path)
    section6_write_atomic_csv(summarize_section6_results(existing), summary_path)
    completed <<- nrow(jobs) - nrow(pending) + finished
    section6_write_status(status_path, family, nrow(jobs), completed, existing, started, cores)
    cat(sprintf("%s completed=%d/%d\n", format(Sys.time(), tz = "Europe/Madrid"), completed, nrow(jobs)), file = log_path, append = TRUE)
    },
    on_progress = function(finished) {
      if (isTRUE(show_progress)) {
        section6_progress(nrow(jobs) - nrow(pending) + finished, nrow(jobs), started, existing, cores)
      }
    }
  )
  invisible(list(results = existing, summary = summarize_section6_results(existing)))
}

if (sys.nframe() == 0L) {
  args <- parse_args(commandArgs(trailingOnly = TRUE))
  family <- tolower(as.character(args$family %||% "hvmf"))
  M <- as.integer(args$M %||% 1000L)
  B <- as.integer(args$B %||% 5000L)
  output_dir <- as.character(args$output_dir %||% file.path(
    "simulation_results", "section6_new_scenarios",
    sprintf("final_%s_d2_d10_M%d_B%d", family, M, B)
  ))
  common <- list(
    family = family,
    output_dir = output_dir,
    M = M,
    B = B,
    dimensions = parse_section6_csv(args$dimensions, c(2L, 10L), "integer"),
    n_values = parse_section6_csv(args$n_values, c(50L, 100L, 200L, 400L), "integer"),
    beta_values = parse_section6_csv(args$beta_values, c(0, 0.5, 1), "numeric"),
    cores = as.integer(args$cores %||% 8L),
    base_seed = as.integer(args$seed %||% 20260727L),
    derivative_mc_size = as.integer(args$derivative_mc_size %||% 10000L),
    derivative_method = tolower(as.character(args$derivative_method %||% "score_mc")),
    scenarios = if (is.null(args$scenarios)) NULL else parse_section6_csv(args$scenarios, NULL, "character")
  )
  do.call(run_section6_family, c(common, list(
    checkpoint_results = as.integer(args$checkpoint_results %||% 64L),
    show_progress = !identical(tolower(as.character(args$show_progress %||% "true")), "false")
  )))
}
