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
