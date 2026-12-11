#!/usr/bin/env Rscript

# Filled parametric highest-density regions on S^2, following the visual idea
# of ks::plot.kde(..., display = "filled.contour", cont = c(25, 50, 75)).
# The bands use fitted parametric densities only. No KDE is plotted or fitted.

resolve_spherical_hdr_band_path <- function(...) {
  candidates <- c(
    file.path(...),
    file.path("..", ...),
    file.path("..", "..", ...)
  )
  for (candidate in candidates) {
    if (file.exists(candidate) || dir.exists(candidate)) return(candidate)
  }
  stop(sprintf("Could not resolve path: %s", file.path(...)))
}

source(resolve_spherical_hdr_band_path(
  "real_data", "sunspots", "plot_helpers.R"
), local = TRUE)

sunspots_component_log_axis_density <- function(z, c_value, nu) {
  z <- as.numeric(z)
  nu <- as.numeric(nu)
  if (length(z) != length(nu)) {
    stop("`z` and `nu` must have the same length.")
  }
  log_norm <- gofmetric:::small_circle_log_norm_constant(kappa = c_value, nu = nu)
  -log(2) - log_norm - c_value * (z - nu)^2
}

sunspots_joint_parametric_conditional_density <- function(x, center_s, theta_hat) {
  x <- gofmetric:::jp_normalize_unit_matrix(x, arg_name = "`x`", min_ncol = 3L)
  u <- rep(as.numeric(center_s), nrow(x))
  nu <- theta_hat$a + theta_hat$b * u
  z <- pmin(pmax(x[, 3L], -1), 1)
  log_north <- sunspots_component_log_axis_density(z, theta_hat$c, nu)
  log_south <- sunspots_component_log_axis_density(-z, theta_hat$c, nu)
  exp(-log(2 * pi) + gofmetric:::rotational_logsumexp2(
    log(0.5) + log_north, log(0.5) + log_south
  ))
}

sunspots_joint_load_window_plot_inputs <- function(source_dir) {
  retained <- utils::read.csv(
    file.path(source_dir, "cycle23_joint_time_space_retained_data.csv")
  )
  if (!all(c("x1", "x2", "x3", "s") %in% names(retained))) {
    stop("Retained data CSV is missing one of x1, x2, x3, s.")
  }
  mle <- utils::read.csv(file.path(source_dir, "cycle23_joint_time_space_mle.csv"))
  fields <- c("a_N", "b_N", "a_S", "b_S", "c")
  if (nrow(mle) != 1L || !all(fields %in% names(mle))) {
    stop("The fit CSV must contain one row of spatial parameters.")
  }
  values <- vapply(mle[fields], as.numeric, numeric(1L))
  if (any(!is.finite(values)) ||
      ("hemisphere_regression" %in% names(mle) &&
       !identical(mle$hemisphere_regression, "shared")) ||
      values[["a_N"]] != values[["a_S"]] || values[["b_N"]] != values[["b_S"]]) {
    stop("The fit CSV must specify a shared hemisphere regression.")
  }
  a <- values[["a_N"]]
  b <- values[["b_N"]]
  c <- values[["c"]]
  if (b >= 0 || a + b <= 1e-6 || a >= 1 - 1e-6 || c < 1e-8 || c > 1e6) {
    stop("The fit CSV contains parameters outside the admissible interval.")
  }
  list(retained = retained, theta_hat = list(a = a, b = b, c = c))
}

spherical_hdr_band_validate <- function(levels, alphas, rear_factor) {
  levels <- sort(unique(as.numeric(levels)))
  alphas <- as.numeric(alphas)
  rear_factor <- as.numeric(rear_factor)
  if (!identical(levels, c(0.25, 0.50, 0.75))) {
    stop("The ks-style bands require probability contents 0.25, 0.50, and 0.75.")
  }
  if (length(alphas) != length(levels) || any(!is.finite(alphas)) ||
      any(alphas <= 0 | alphas > 1) || any(diff(alphas) < 0)) {
    stop("`alphas` must contain three nondecreasing values in (0, 1].")
  }
  if (length(rear_factor) != 1L || !is.finite(rear_factor) ||
      rear_factor <= 0 || rear_factor >= 1) {
    stop("`rear_factor` must lie strictly inside (0, 1).")
  }
  list(levels = levels, alphas = alphas, rear_factor = rear_factor)
}

spherical_hdr_band_raster <- function(
    density_fun, thresholds, camera, surface = c("front", "rear"),
    base_color = c("#E2E6BD", "#EEAB65", "#8E063B"), alphas = rep(1, 3),
    rear_factor = 0.35, n_pixels = 701L) {
  surface <- match.arg(surface)
  thresholds <- as.numeric(thresholds)
  n_pixels <- as.integer(n_pixels)
  if (length(thresholds) != 3L || any(!is.finite(thresholds)) ||
      is.unsorted(rev(thresholds), strictly = TRUE)) {
    stop("Thresholds must be finite and strictly decreasing for 25%, 50%, 75% HDRs.")
  }
  if (!is.finite(n_pixels) || n_pixels < 201L) {
    stop("`n_pixels` must be an integer of at least 201.")
  }

  x_seq <- seq(-1, 1, length.out = n_pixels)
  y_seq <- seq(1, -1, length.out = n_pixels)
  plane <- expand.grid(x = x_seq, y = y_seq)
  radius_squared <- plane$x^2 + plane$y^2
  inside <- radius_squared <= 1
  depth <- sqrt(pmax(0, 1 - radius_squared[inside]))
  if (identical(surface, "rear")) depth <- -depth

  xyz <- tcrossprod(plane$x[inside], camera$right) +
    tcrossprod(plane$y[inside], camera$up) +
    tcrossprod(depth, camera$view)
  density <- as.numeric(density_fun(xyz))
  if (length(density) != nrow(xyz) || any(!is.finite(density))) {
    stop("The density function returned non-finite or incorrectly sized values.")
  }

  # thresholds[1:3] correspond respectively to the 25%, 50%, and 75% HDRs.
  band <- integer(length(density))
  band[density >= thresholds[[3L]]] <- 1L
  band[density >= thresholds[[2L]]] <- 2L
  band[density >= thresholds[[1L]]] <- 3L
  surface_alphas <- alphas * if (identical(surface, "rear")) rear_factor else 1
  band_colors <- c(
    "#00000000",
    vapply(
      seq_along(surface_alphas),
      function(i) grDevices::adjustcolor(base_color[[i]], alpha.f = surface_alphas[[i]]),
      character(1L)
    )
  )
  colors <- rep("#00000000", nrow(plane))
  colors[inside] <- band_colors[band + 1L]
  as.raster(matrix(colors, nrow = n_pixels, ncol = n_pixels, byrow = TRUE))
}

spherical_hdr_band_draw_panel <- function(
    x, density_fun, thresholds, camera,
    base_color = c("#E2E6BD", "#EEAB65", "#8E063B"), alphas = rep(1, 3),
    rear_factor = 0.35, back_alpha = 0.18, n_pixels = 701L) {
  rear_raster <- spherical_hdr_band_raster(
    density_fun, thresholds, camera, surface = "rear",
    base_color = base_color, alphas = alphas,
    rear_factor = rear_factor, n_pixels = n_pixels
  )
  front_raster <- spherical_hdr_band_raster(
    density_fun, thresholds, camera, surface = "front",
    base_color = base_color, alphas = alphas,
    rear_factor = rear_factor, n_pixels = n_pixels
  )

  graphics::plot.new()
  graphics::plot.window(
    xlim = c(-1.08, 1.08), ylim = c(-1.08, 1.08),
    asp = 1, xaxs = "i", yaxs = "i"
  )
  graphics::rasterImage(rear_raster, -1, -1, 1, 1, interpolate = FALSE)
  graphics::rasterImage(front_raster, -1, -1, 1, 1, interpolate = FALSE)
  sunspots_joint_draw_sphere_outline(camera, back_alpha = back_alpha)
  for (front in c(FALSE, TRUE)) {
    sunspots_joint_draw_window_scatter(
      x_window = x,
      camera = camera,
      front = front,
      back_alpha = back_alpha
    )
  }
  invisible(NULL)
}

spherical_hdr_band_render_one <- function(
    x, density_fun, thresholds, camera, output_path, device,
    base_color, alphas, rear_factor, back_alpha, n_pixels) {
  if (identical(device, "pdf")) {
    grDevices::pdf(
      output_path, width = 3.2, height = 3.2,
      onefile = FALSE, paper = "special", bg = "transparent",
      version = "1.4", useDingbats = FALSE
    )
  } else if (identical(device, "png")) {
    grDevices::png(
      output_path, width = 960, height = 960, res = 300, bg = "white"
    )
  } else {
    stop("Unknown graphics device: ", device)
  }
  old_par <- graphics::par(no.readonly = TRUE)
  tryCatch(
    {
      graphics::par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA)
      spherical_hdr_band_draw_panel(
        x = x, density_fun = density_fun, thresholds = thresholds,
        camera = camera, base_color = base_color, alphas = alphas,
        rear_factor = rear_factor, back_alpha = back_alpha,
        n_pixels = n_pixels
      )
    },
    finally = {
      graphics::par(old_par)
      grDevices::dev.off()
    }
  )
  invisible(output_path)
}

run_sunspot_parametric_hdr_bands <- function(
    source_dir = file.path("paper", "artifacts", "sunspots"),
    output_dir = file.path(source_dir, "individual_spheres_hdr_bands"),
    levels = c(0.25, 0.50, 0.75),
    base_color = c("#E2E6BD", "#EEAB65", "#8E063B"),
    alphas = rep(1, 3),
    rear_factor = 0.35,
    back_alpha = 0.18,
    view_theta = 35,
    view_phi = 18,
    n_pixels = 701L,
    threshold_reference_size = 200001L) {
  style <- spherical_hdr_band_validate(levels, alphas, rear_factor)
  levels <- style$levels
  alphas <- style$alphas
  rear_factor <- style$rear_factor
  loaded <- sunspots_joint_load_window_plot_inputs(source_dir)
  retained <- loaded$retained
  theta_hat <- loaded$theta_hat
  x <- gofmetric:::jp_normalize_unit_matrix(
    as.matrix(retained[, c("x1", "x2", "x3")]),
    arg_name = "`retained`", min_ncol = 3L
  )
  windows <- sunspots_joint_spatial_rank_windows(
    retained$s,
    lower_levels = seq(0, 0.8, by = 0.2),
    upper_levels = seq(0.2, 1, by = 0.2),
    center_levels = seq(0.1, 0.9, by = 0.2)
  )
  definitions <- windows$summary

  camera <- sunspots_joint_sphere_camera(theta = view_theta, phi = view_phi)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  threshold_rows <- vector("list", nrow(definitions))
  pdf_paths <- png_paths <- character(nrow(definitions))

  for (i in seq_len(nrow(definitions))) {
    center_s <- definitions$center_s[[i]]
    density_fun <- local({
      center_s_i <- center_s
      theta_i <- theta_hat
      function(x_eval) sunspots_joint_parametric_conditional_density(
        x_eval, center_s = center_s_i, theta_hat = theta_i
      )
    })
    z_reference <- -1 +
      (2 * seq_len(as.integer(threshold_reference_size)) - 1) /
        as.integer(threshold_reference_size)
    x_reference <- cbind(
      sqrt(pmax(0, 1 - z_reference^2)),
      0,
      z_reference
    )
    density_reference <- density_fun(x_reference)
    reference_weights <- rep(
      1 / length(density_reference), length(density_reference)
    )
    hdr <- sunspots_joint_hdr_thresholds(
      density_reference,
      area_weights = reference_weights,
      levels = levels
    )
    total_reference_mass <- sum(density_reference * reference_weights)
    probability_content <- vapply(
      hdr$threshold,
      function(threshold) {
        sum(
          density_reference[density_reference >= threshold] *
            reference_weights[density_reference >= threshold]
        ) / total_reference_mass
      },
      numeric(1L)
    )
    threshold_rows[[i]] <- data.frame(
      dataset = "sunspots", window_id = i,
      probability = hdr$level, density_threshold = hdr$threshold,
      probability_content = probability_content,
      stringsAsFactors = FALSE
    )
    x_window <- x[windows$windows[[i]]$index, , drop = FALSE]
    pdf_paths[[i]] <- file.path(
      output_dir, sprintf("cycle23_joint_spatial_window_%02d_hdr_bands.pdf", i)
    )
    png_paths[[i]] <- sub("[.]pdf$", ".png", pdf_paths[[i]])
    spherical_hdr_band_render_one(
      x_window, density_fun, hdr$threshold, camera, pdf_paths[[i]], "pdf",
      base_color, alphas, rear_factor, back_alpha, n_pixels
    )
    spherical_hdr_band_render_one(
      x_window, density_fun, hdr$threshold, camera, png_paths[[i]], "png",
      base_color, alphas, rear_factor, back_alpha, n_pixels
    )
  }
  names(pdf_paths) <- names(png_paths) <- sprintf("window_%02d", seq_len(5L))
  utils::write.csv(
    definitions, file.path(output_dir, "window_definitions.csv"), row.names = FALSE
  )
  utils::write.csv(
    do.call(rbind, threshold_rows),
    file.path(output_dir, "hdr_band_thresholds.csv"), row.names = FALSE
  )
  utils::write.csv(data.frame(
    source_dir = source_dir,
    source_fit = source_dir,
    hdr_probability_contents = paste(levels, collapse = ","),
    interpretation = "nested parametric highest-density regions",
    band_alpha_outer_to_inner = paste(alphas, collapse = ","),
    rear_surface_alpha_factor = rear_factor,
    base_color = paste(base_color, collapse = ","),
    boundary_lines = "none",
    view_theta = view_theta,
    view_phi = view_phi,
    back_alpha = back_alpha,
    n_pixels = as.integer(n_pixels),
    threshold_reference_size = as.integer(threshold_reference_size),
    threshold_integration = "uniform midpoint rule in z on [-1,1]",
    style_reference = "ks filled.contour idea adapted to S2",
    stringsAsFactors = FALSE
  ), file.path(output_dir, "plot_metadata.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  invisible(list(pdf = pdf_paths, png = png_paths))
}

if (sys.nframe() == 0L) run_sunspot_parametric_hdr_bands()
