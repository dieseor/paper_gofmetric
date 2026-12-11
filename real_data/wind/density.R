# The densities are with respect to dtheta dr. The HvMF Jacobian is sinh(r).

log_i0 <- function(kappa) {
  log(besselI(kappa, nu = 0, expon.scaled = TRUE)) + abs(kappa)
}

log_von_mises_kernel <- function(delta, kappa) {
  kappa * cos(delta) - log(2 * pi) - log_i0(kappa)
}

log_sum_exp <- function(x) {
  maximum <- max(x)
  maximum + log(sum(exp(x - maximum)))
}

hvmf_hyperbolic_density <- function(r, theta, fit) {
  x0 <- cosh(r)
  x1 <- sinh(r) * cos(theta)
  x2 <- sinh(r) * sin(theta)
  inner <- -x0 * fit$mu[[1L]] + x1 * fit$mu[[2L]] + x2 * fit$mu[[3L]]
  normalizer <- fit$kappa * exp(fit$kappa) / (2 * pi)
  normalizer * exp(fit$kappa * inner)
}

density_to_hdr_content <- function(density) {
  if (any(!is.finite(density)) || any(density < 0) || sum(density) <= 0) {
    stop("HDR conversion requires a finite, nonnegative density grid.", call. = FALSE)
  }
  ord <- order(density, decreasing = TRUE)
  cumulative_mass <- cumsum(density[ord]) / sum(density)
  content <- numeric(length(density))
  content[ord] <- cumulative_mass
  content
}

log_reflected_gaussian_kernel <- function(r, center, bandwidth) {
  a <- stats::dnorm((r - center) / bandwidth, log = TRUE)
  b <- stats::dnorm((r + center) / bandwidth, log = TRUE)
  pmax(a, b) + log1p(exp(-abs(a - b))) - log(bandwidth)
}

select_r_bandwidths <- function(r, theta) {
  n <- length(r)
  radial_scale <- min(stats::sd(r), stats::IQR(r) / 1.349)
  if (!is.finite(radial_scale) || radial_scale <= 0) radial_scale <- stats::sd(r)
  if (!is.finite(radial_scale) || radial_scale <= 0) radial_scale <- 0.25
  h_initial <- max(0.04, 1.06 * radial_scale * n^(-1 / 6))

  resultant <- Mod(mean(exp(1i * theta)))
  kappa_initial <- if (resultant < 0.53) {
    2 * resultant + resultant^3 + 5 * resultant^5 / 6
  } else if (resultant < 0.85) {
    -0.4 + 1.39 * resultant + 0.43 / (1 - resultant)
  } else {
    1 / (resultant^3 - 4 * resultant^2 + 3 * resultant)
  }
  kappa_initial <- min(max(kappa_initial, 0.15), 50)

  objective <- function(par) {
    h <- exp(par[[1L]])
    kappa <- exp(par[[2L]])
    total <- 0
    for (i in seq_len(n)) {
      other <- seq_len(n) != i
      terms <- log_von_mises_kernel(theta[[i]] - theta[other], kappa) +
        log_reflected_gaussian_kernel(r[[i]], r[other], h)
      total <- total + log_sum_exp(terms) - log(n - 1)
    }
    -total
  }

  fit <- stats::optim(
    log(c(h_initial, kappa_initial)), objective, method = "L-BFGS-B",
    lower = log(c(max(0.015, radial_scale / 20), 0.05)),
    upper = log(c(max(0.25, 2.5 * radial_scale), 100))
  )
  if (fit$convergence != 0L || any(!is.finite(fit$par))) {
    warning("Reflected-r bandwidth optimization failed; using initial values.")
    return(c(h_r = h_initial, kappa_theta = kappa_initial))
  }
  c(h_r = exp(fit$par[[1L]]), kappa_theta = exp(fit$par[[2L]]))
}

hvmf_r_cylinder_density <- function(r, theta, fit) {
  hvmf_hyperbolic_density(r, theta, fit) * sinh(r)
}

kde_r_cylinder_density <- function(r_grid, theta_grid, r, theta, bandwidths) {
  density <- numeric(length(r_grid))
  for (j in seq_along(r)) {
    density <- density + exp(
      log_von_mises_kernel(theta_grid - theta[[j]], bandwidths[["kappa_theta"]]) +
        log_reflected_gaussian_kernel(r_grid, r[[j]], bandwidths[["h_r"]])
    )
  }
  density / length(r)
}
