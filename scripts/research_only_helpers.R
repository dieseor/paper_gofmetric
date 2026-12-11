# Numerical helpers for the vMF process figures.

joint_probability_vmf_s1_chordal_exact <- function(omega1,
                                                   t1,
                                                   omega2,
                                                   t2,
                                                   mu,
                                                   kappa,
                                                   cdf_object = NULL,
                                                   cdf_grid_size = 16385) {
  if (t1 <= 0 || t2 <= 0) return(0)
  if (is.null(cdf_object)) {
    cdf_object <- build_vmf_s1_cdf(mu, kappa, n_grid = cdf_grid_size)
  }
  seg1 <- s1_event_segments_chordal(omega1, t1)
  seg2 <- s1_event_segments_chordal(omega2, t2)
  overlap <- s1_intersect_segments(seg1, seg2)
  vmf_s1_segments_probability(overlap, cdf_object)
}
invert_distance_profile_vmf_s1_chordal <- function(omega,
                                                   mu,
                                                   kappa,
                                                   u_values,
                                                   cdf_object = NULL,
                                                   cdf_grid_size = 16385,
                                                   tol = 1e-8) {
  if (is.null(cdf_object)) {
    cdf_object <- build_vmf_s1_cdf(mu, kappa, n_grid = cdf_grid_size)
  }

  u_values <- as.numeric(u_values)
  vapply(u_values, function(u) {
    if (u <= 0) return(0)
    if (u >= 1) return(2)
    root_fun <- function(t) {
      theoretical_distance_profile_vmf_s1_chordal(
        omega = omega,
        mu = mu,
        kappa = kappa,
        t_values = t,
        cdf_object = cdf_object,
        cdf_grid_size = cdf_grid_size
      ) - u
    }
    uniroot(root_fun, interval = c(0, 2), tol = tol)$root
  }, numeric(1))
}
cov_vmf_s1_simple_exact <- function(omega_grid,
                                    t_grid,
                                    mu,
                                    kappa,
                                    cdf_object = NULL,
                                    cdf_grid_size = 16385) {
  omega_grid <- as.matrix(omega_grid)
  t_grid <- as.numeric(t_grid)
  if (ncol(omega_grid) != 2) {
    stop("`omega_grid` must have exactly 2 columns for exact S^1 covariance.")
  }
  if (any(t_grid < 0) || any(t_grid > 2)) {
    stop("`t_grid` must lie in [0, 2] for chordal distance on S^1.")
  }
  if (is.null(cdf_object)) {
    cdf_object <- build_vmf_s1_cdf(mu, kappa, n_grid = cdf_grid_size)
  }

  n_omega <- nrow(omega_grid)
  n_t <- length(t_grid)
  n_total <- n_omega * n_t
  F_matrix <- t(vapply(seq_len(n_omega), function(i) {
    theoretical_distance_profile_vmf_s1_chordal(
      omega = omega_grid[i, ],
      mu = mu,
      kappa = kappa,
      t_values = t_grid,
      cdf_object = cdf_object,
      cdf_grid_size = cdf_grid_size
    )
  }, numeric(n_t)))
  F_vec <- as.vector(F_matrix)

  segment_list <- vector("list", n_total)
  for (t_idx in seq_len(n_t)) {
    for (omega_idx in seq_len(n_omega)) {
      flat_idx <- omega_idx + (t_idx - 1) * n_omega
      segment_list[[flat_idx]] <- s1_event_segments_chordal(
        omega = omega_grid[omega_idx, ],
        t = t_grid[t_idx]
      )
    }
  }

  cov_matrix <- matrix(0, nrow = n_total, ncol = n_total)
  for (i in seq_len(n_total)) {
    for (j in i:n_total) {
      joint_prob <- vmf_s1_segments_probability(
        s1_intersect_segments(segment_list[[i]], segment_list[[j]]),
        cdf_object = cdf_object
      )
      cov_value <- joint_prob - F_vec[i] * F_vec[j]
      cov_matrix[i, j] <- cov_value
      cov_matrix[j, i] <- cov_value
    }
  }

  cov_matrix
}
vmf_s2_projected_density <- function(u, omega, mu, kappa, log = FALSE) {
  omega <- as.numeric(omega)
  mu <- as.numeric(mu)
  if (length(omega) != 3 || length(mu) != 3) {
    stop("`omega` and `mu` must both have length 3 for S^2 projected densities.")
  }
  omega <- omega / sqrt(sum(omega^2))
  mu <- mu / sqrt(sum(mu^2))

  u <- as.numeric(u)
  out <- rep(if (log) -Inf else 0, length(u))
  valid <- u >= -1 & u <= 1
  if (!any(valid)) {
    return(out)
  }

  m1 <- sum(mu * omega)
  m1 <- pmin(pmax(m1, -1), 1)
  radial_sq <- pmax(0, 1 - u[valid]^2)
  tangential_sq <- max(0, 1 - m1^2)
  lambda <- kappa * sqrt(radial_sq * tangential_sq)

  log_density <- rotasym::c_vMF(p = 3, kappa = kappa, log = TRUE) +
    kappa * m1 * u[valid] -
    rotasym::c_vMF(p = 2, kappa = lambda, log = TRUE)

  out[valid] <- if (log) log_density else exp(log_density)
  out
}
joint_probability_vmf_s2_simple_integral <- function(omega1,
                                                     t1,
                                                     omega2,
                                                     t2,
                                                     mu,
                                                     kappa,
                                                     distance_type = "chordal",
                                                     rel.tol_outer = 1e-7,
                                                     abs.tol_outer = 1e-9,
                                                     rel.tol_inner = 1e-8,
                                                     abs.tol_inner = 1e-10,
                                                     subdivisions_outer = 200L,
                                                     subdivisions_inner = 200L,
                                                     tol = 1e-10) {
  omega1 <- as.numeric(omega1)
  omega2 <- as.numeric(omega2)
  mu <- as.numeric(mu)
  if (length(omega1) != 3 || length(omega2) != 3 || length(mu) != 3) {
    stop("`omega1`, `omega2`, and `mu` must all have length 3 for S^2 exact probabilities.")
  }
  omega1 <- omega1 / sqrt(sum(omega1^2))
  omega2 <- omega2 / sqrt(sum(omega2^2))
  mu <- mu / sqrt(sum(mu^2))
  distance_type <- match.arg(distance_type, choices = c("chordal", "geodesic"))

  a1 <- sphere_distance_to_dot_threshold(t1, distance_type)
  a2 <- sphere_distance_to_dot_threshold(t2, distance_type)
  if (a1 >= 1 || a2 >= 1) return(0)
  if (a1 <= -1 && a2 <= -1) return(1)

  rho <- sum(omega1 * omega2)
  rho <- pmin(pmax(rho, -1), 1)
  m1 <- sum(mu * omega1)
  m1 <- pmin(pmax(m1, -1), 1)

  density_u <- function(u) {
    vmf_s2_projected_density(u, omega = omega1, mu = mu, kappa = kappa)
  }

  if (rho >= 1 - tol) {
    lower <- max(a1, a2, -1)
    if (lower >= 1) return(0)
    return(integrate(
      f = density_u,
      lower = lower,
      upper = 1,
      rel.tol = rel.tol_outer,
      abs.tol = abs.tol_outer,
      subdivisions = subdivisions_outer
    )$value)
  }

  if (rho <= -1 + tol) {
    lower <- max(a1, -1)
    upper <- min(1, -a2)
    if (upper <= lower + tol) return(0)
    return(integrate(
      f = density_u,
      lower = lower,
      upper = upper,
      rel.tol = rel.tol_outer,
      abs.tol = abs.tol_outer,
      subdivisions = subdivisions_outer
    )$value)
  }

  denom_rho <- sqrt(max(0, 1 - rho^2))
  denom_mu <- sqrt(max(0, 1 - m1^2))
  cos_alpha <- if (denom_mu <= tol) {
    1
  } else {
    (sum(mu * omega2) - m1 * rho) / (denom_mu * denom_rho)
  }
  alpha <- acos(pmin(pmax(cos_alpha, -1), 1))

  lower <- max(a1, -1)
  if (lower >= 1) return(0)

  integrand <- function(u_vec) {
    vapply(u_vec, function(u) {
      radial <- sqrt(max(0, 1 - u^2))
      if (radial <= tol) {
        inner_prob <- as.numeric(rho * u >= a2 - tol)
      } else {
        b <- (a2 - rho * u) / (denom_rho * radial)
        lambda <- kappa * radial * denom_mu
        inner_prob <- vmf_s1_cap_probability_integral(
          lambda = lambda,
          alpha = alpha,
          b = b,
          rel.tol = rel.tol_inner,
          abs.tol = abs.tol_inner,
          subdivisions = subdivisions_inner,
          tol = tol
        )
      }
      density_u(u) * inner_prob
    }, numeric(1))
  }

  integrate(
    f = integrand,
    lower = lower,
    upper = 1,
    rel.tol = rel.tol_outer,
    abs.tol = abs.tol_outer,
    subdivisions = subdivisions_outer
  )$value
}
cov_vmf_s2_simple_integral <- function(omega_grid,
                                       t_grid,
                                       mu,
                                       kappa,
                                       distance_type = "chordal",
                                       rel.tol_outer = 1e-7,
                                       abs.tol_outer = 1e-9,
                                       rel.tol_inner = 1e-8,
                                       abs.tol_inner = 1e-10,
                                       subdivisions_outer = 200L,
                                       subdivisions_inner = 200L,
                                       tol = 1e-10) {
  omega_grid <- as.matrix(omega_grid)
  t_grid <- as.numeric(t_grid)
  mu <- as.numeric(mu)
  if (ncol(omega_grid) != 3 || length(mu) != 3) {
    stop("`omega_grid` must have 3 columns and `mu` must have length 3 for S^2 exact covariance.")
  }

  n_omega <- nrow(omega_grid)
  n_t <- length(t_grid)
  n_total <- n_omega * n_t

  omega_idx_vec <- ((0:(n_total - 1)) %% n_omega) + 1
  t_idx_vec <- ((0:(n_total - 1)) %/% n_omega) + 1
  joint <- matrix(0, nrow = n_total, ncol = n_total)

  for (i in seq_len(n_total)) {
    omega1 <- omega_grid[omega_idx_vec[i], ]
    t1 <- t_grid[t_idx_vec[i]]
    for (j in i:n_total) {
      joint_prob <- joint_probability_vmf_s2_simple_integral(
        omega1 = omega1,
        t1 = t1,
        omega2 = omega_grid[omega_idx_vec[j], ],
        t2 = t_grid[t_idx_vec[j]],
        mu = mu,
        kappa = kappa,
        distance_type = distance_type,
        rel.tol_outer = rel.tol_outer,
        abs.tol_outer = abs.tol_outer,
        rel.tol_inner = rel.tol_inner,
        abs.tol_inner = abs.tol_inner,
        subdivisions_outer = subdivisions_outer,
        subdivisions_inner = subdivisions_inner,
        tol = tol
      )
      joint[i, j] <- joint_prob
      joint[j, i] <- joint_prob
    }
  }

  # Each diagonal entry is the probability of one cap intersected with itself.
  profiles <- diag(joint)
  joint - tcrossprod(profiles)
}
compute_conditional_expectation_vmf <- function(omega, t, mu, kappa,
                                               distance_type, mc_samples) {
  if (t <= 0) return(rep(0, length(mu)))
  dots <- mc_samples %*% omega
  if (distance_type == "chordal") {
    dists <- sqrt(2 * (1 - dots))
  } else {
    dots <- check_dot_products(dots)
    dists <- acos(dots)
  }
  in_ball <- dists <= t
  if (sum(in_ball) == 0) return(rep(0, length(mu)))
  filtered_samples <- mc_samples[in_ball, , drop = FALSE]
  return(colMeans(filtered_samples))
}
compute_precomp_vmf <- function(mc_samples, omega_grid, t_grid, mu, kappa, distance_type, A_q_kappa) {
  n_omega <- nrow(omega_grid)
  n_t <- length(t_grid)
  q <- length(mu) - 1
  n_mc <- nrow(mc_samples)

  # Dot products and distances from all MC samples to all omegas
  dots_all <- mc_samples %*% t(omega_grid)
  if (distance_type != "chordal") dots_all <- check_dot_products(dots_all)
  dists_all <- if (distance_type == "chordal") sqrt(2 * (1 - dots_all)) else acos(dots_all)

  # F2_matrix: marginal probabilities for each omega2 and t
  F2_matrix <- t(apply(omega_grid, 1, function(omega2) {
    theoretical_distance_profile_vmf(omega2, mu, kappa, t_grid, distance_type)
  }))

  # Build E2_mat (n_total x q+1) using a simpler and explicit rbind-by-t approach
  in_ball_list <- vector("list", n_t)
  E2_rows_by_t <- lapply(seq_len(n_t), function(k) {
    in_ball_k <- dists_all <= t_grid[k]
    in_ball_list[[k]] <<- in_ball_k
    counts_k <- colSums(in_ball_k)
    if (all(counts_k == 0)) return(matrix(0, nrow = n_omega, ncol = q + 1))
    sums_mat <- t(mc_samples) %*% (in_ball_k * 1) # (q+1) x n_omega
    counts_k_safe <- counts_k
    counts_k_safe[counts_k_safe == 0] <- 1
    means_mat <- sweep(sums_mat, 2, counts_k_safe, "/")
    if (any(counts_k == 0)) means_mat[, counts_k == 0] <- 0
    return(t(means_mat))
  })
  E2_mat <- do.call(rbind, E2_rows_by_t)
  E2_array <- array(NA, dim = c(n_omega, n_t, q + 1))
  for (k in seq_len(n_t)) {
    E2_array[, k, ] <- E2_rows_by_t[[k]]
  }

  F2_vec <- as.vector(F2_matrix)
  m2_mat <- sweep(E2_mat, 2, A_q_kappa * mu, "-")

  return(list(
    dists_all = dists_all,
    F2_matrix = F2_matrix,
    E2_array = E2_array,
    E2_mat = E2_mat,
    F2_vec = F2_vec,
    m2_mat = m2_mat,
    in_ball_list = in_ball_list
  ))
}
simulate_limit_gaussian <- function(cov_matrix, M = 10000, seed = NULL, tol = 1e-10) {
  cov_matrix <- as.matrix(cov_matrix)
  n_total <- nrow(cov_matrix)

  validate_covariance_matrix(
    cov_matrix,
    symmetry_tol = tol,
    psd_tol = tol,
    stop_on_failure = TRUE
  )

  cat("Generating", M, "multivariate normal samples from", n_total, "dimensional process...\n")
  if (!is.null(seed)) set.seed(seed)
  gaussian_samples <- tryCatch(
    mvtnorm::rmvnorm(M, mean = rep(0, n_total), sigma = cov_matrix),
    error = function(e) {
      stop(sprintf("simulate_limit_gaussian failed: %s", e$message))
    }
  )

  supremum_values <- apply(gaussian_samples, 1, function(row) max(abs(row)))
  return(supremum_values)
}
validate_covariance_matrix <- function(cov_matrix,
                                       symmetry_tol = 1e-8,
                                       psd_tol = 1e-8,
                                       stop_on_failure = TRUE) {
  cov_matrix <- as.matrix(cov_matrix)
  if (nrow(cov_matrix) != ncol(cov_matrix)) {
    stop("Covariance matrix must be square.")
  }
  if (!all(is.finite(cov_matrix))) {
    stop("Covariance matrix contains non-finite entries.")
  }

  symmetry_gap <- max(abs(cov_matrix - t(cov_matrix)))
  eigenvalues <- eigen(cov_matrix, symmetric = TRUE, only.values = TRUE)$values
  min_eigenvalue <- min(eigenvalues)
  max_eigenvalue <- max(eigenvalues)
  negative_eigenvalues <- sum(eigenvalues < -psd_tol)
  is_valid <- symmetry_gap <= symmetry_tol && min_eigenvalue >= -psd_tol

  diagnostics <- list(
    valid = is_valid,
    symmetry_gap = symmetry_gap,
    min_eigenvalue = min_eigenvalue,
    max_eigenvalue = max_eigenvalue,
    negative_eigenvalues = negative_eigenvalues,
    symmetry_tol = symmetry_tol,
    psd_tol = psd_tol
  )

  if (!is_valid && isTRUE(stop_on_failure)) {
    reasons <- character(0)
    if (symmetry_gap > symmetry_tol) {
      reasons <- c(
        reasons,
        sprintf("symmetry gap %.3e exceeds tolerance %.3e", symmetry_gap, symmetry_tol)
      )
    }
    if (min_eigenvalue < -psd_tol) {
      reasons <- c(
        reasons,
        sprintf("minimum eigenvalue %.3e is below tolerance %.3e", min_eigenvalue, -psd_tol)
      )
    }
    stop(
      sprintf(
        "Covariance matrix rejected for simulation: %s.",
        paste(reasons, collapse = "; ")
      )
    )
  }

  diagnostics
}
safe_ks_test <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y)) {
    warning('safe_ks_test: inputs are not numeric; returning NA p.value')
    return(list(statistic = NA_real_, p.value = NA_real_, success = FALSE, message = 'non-numeric inputs'))
  }
  if (any(is.na(x)) || any(is.na(y))) {
    warning('safe_ks_test: inputs contain NA; returning NA p.value')
    return(list(statistic = NA_real_, p.value = NA_real_, success = FALSE, message = 'missing values'))
  }
  res <- tryCatch({
    ks <- ks.test(x, y)
    list(statistic = ks$statistic, p.value = ks$p.value, success = TRUE)
  }, error = function(e) {
    warning(sprintf('safe_ks_test: ks.test failed: %s', e$message))
    list(statistic = NA_real_, p.value = NA_real_, success = FALSE, message = e$message)
  })
  return(res)
}
analyze_single_trajectory <- function(mu_true, kappa_true, sample_sizes, trajectory_id) {
  q <- length(mu_true) - 1
  xi_true <- kappa_true * mu_true

  results <- data.frame()

  for (n in sample_sizes) {
    # Draw an independent sample for each n (no cumulative sample growth)
    current_sample <- r_vMF(n, mu_true, kappa_true)
    xi_hat <- compute_mle_xi(current_sample)
    quantity_1 <- sqrt(n) * (xi_hat - xi_true)

    score_sum <- rep(0, q + 1)
    for (i in 1:n) {
      score_sum <- score_sum + psi_xi(current_sample[i, ], xi_true, q)
    }

    dot_psi_matrix <- dot_psi_xi(xi_true, q)

    if (det(dot_psi_matrix) != 0) {
      dot_psi_inv <- solve(dot_psi_matrix)
      quantity_2 <- -dot_psi_inv %*% (score_sum / sqrt(n))
    } else {
      stop(sprintf("Singular matrix for trajectory %d at n = %d", trajectory_id, n))
    }

    difference_norm <- norm(quantity_1 - as.vector(quantity_2), type = "2")

    # Print progress messages at key sample sizes
    if (n %in% c(10000, 25000, 50000, 75000)) {
      cat("  >> Trajectory", trajectory_id, "reached n =", n, "- Difference norm:",
          round(difference_norm, 6), "\n")
    }

    results <- rbind(results, data.frame(
      trajectory = trajectory_id,
      n = n,
      difference_norm = difference_norm
    ))
  }

  return(results)
}

vmf_s1_cap_probability_integral <- function(lambda,
                                            alpha,
                                            b,
                                            rel.tol = 1e-8,
                                            abs.tol = 1e-10,
                                            subdivisions = 200L,
                                            tol = 1e-10) {
  lambda <- as.numeric(lambda)
  alpha <- as.numeric(alpha)
  b <- as.numeric(b)

  if (b <= -1 + tol) return(1)
  if (b >= 1 - tol) return(0)

  delta <- acos(pmin(pmax(b, -1), 1))
  if (delta >= pi - tol) return(1)
  if (lambda <= tol) {
    return(delta / pi)
  }

  i0_scaled <- besselI(lambda, nu = 0, expon.scaled = TRUE)
  integrand <- function(phi) {
    exp(lambda * (cos(phi - alpha) - 1)) / (2 * pi * i0_scaled)
  }
  integrate(
    f = integrand,
    lower = -delta,
    upper = delta,
    rel.tol = rel.tol,
    abs.tol = abs.tol,
    subdivisions = subdivisions
  )$value
}

s1_intersect_segments <- function(seg1, seg2, tol = 1e-12) {
  if (length(seg1) == 0 || length(seg2) == 0 || nrow(seg1) == 0 || nrow(seg2) == 0) {
    return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }

  intersections <- list()
  idx <- 0
  for (i in seq_len(nrow(seg1))) {
    for (j in seq_len(nrow(seg2))) {
      lower <- max(seg1[i, 1], seg2[j, 1])
      upper <- min(seg1[i, 2], seg2[j, 2])
      if (upper - lower > tol) {
        idx <- idx + 1
        intersections[[idx]] <- c(lower, upper)
      }
    }
  }

  if (length(intersections) == 0) {
    return(matrix(numeric(0), ncol = 2, dimnames = list(NULL, c("start", "end"))))
  }

  do.call(rbind, intersections)
}

check_dot_products <- function(dot_products, tolerance = 1e-10) {
  if (any(dot_products < -1 - tolerance) || any(dot_products > 1 + tolerance)) {
    bad_values <- dot_products[dot_products < -1 - tolerance | dot_products > 1 + tolerance]
    stop(paste0("Invalid dot products detected: range [",
                round(min(bad_values), 10), ", ", round(max(bad_values), 10),
                "]. Check that inputs are unit vectors."))
  }
  return(dot_products)
}

generate_canonical_lattice <- function(n, dim = 3) {
  if (dim == 3) {
    golden_ratio <- (1 + sqrt(5)) / 2
    i <- seq(0, n - 1)
    theta <- 2 * pi * i / golden_ratio
    phi <- acos(1 - 2 * (i + 0.5) / n)
    x <- cos(theta) * sin(phi)
    y <- sin(theta) * sin(phi)
    z <- cos(phi)
    mat <- cbind(x, y, z)
    return(mat)
  } else if (dim > 1) {
    mat <- matrix(rnorm(n * dim), nrow = n, ncol = dim)
    mat <- t(apply(mat, 1, function(v) v / sqrt(sum(v^2))))
    return(mat)
  } else {
    stop("Dimension must be >= 2")
  }
}

generate_circle_grid <- function(n_angles, theta0 = 0) {
  if (!is.numeric(n_angles) || length(n_angles) != 1 || n_angles < 2) {
    stop("`n_angles` must be a single integer >= 2.")
  }
  theta <- wrap_angle_2pi(theta0 + 2 * pi * (0:(n_angles - 1)) / n_angles)
  theta <- sort(theta)
  data.frame(
    theta = theta,
    x = cos(theta),
    y = sin(theta),
    label = sprintf("%.2f", theta),
    stringsAsFactors = FALSE
  )
}

circle_angles_from_matrix <- function(omega_grid) {
  omega_grid <- as.matrix(omega_grid)
  if (ncol(omega_grid) != 2) {
    stop("`omega_grid` must have exactly 2 columns for S^1 computations.")
  }
  apply(omega_grid, 1, circle_angle_from_point)
}

compute_mle_xi <- function(data) {
  gofmetric:::fit_vmf_theta(data, null = list(type = "composite"))$xi
}
