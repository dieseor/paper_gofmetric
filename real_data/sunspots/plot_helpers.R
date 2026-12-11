sunspots_joint_xyz_from_lon_lat <- function(lon_deg, lat_deg) {
  lon_rad <- as.numeric(lon_deg) * pi / 180
  lat_rad <- as.numeric(lat_deg) * pi / 180
  x <- cos(lat_rad) * cos(lon_rad)
  y <- cos(lat_rad) * sin(lon_rad)
  z <- sin(lat_rad)
  cbind(x, y, z)
}

sunspots_joint_spatial_rank_windows <- function(s,
                                                lower_levels = c(0, 0.10, 0.20, 0.40, 0.60),
                                                upper_levels = c(0.10, 0.20, 0.40, 0.60, 0.80),
                                                center_levels = c(0.05, 0.15, 0.30, 0.50, 0.70)) {
  s <- as.numeric(s)
  n <- length(s)
  if (n < 1L || any(!is.finite(s))) stop("`s` must contain finite values.")
  if (!(length(lower_levels) == length(upper_levels) && length(lower_levels) == length(center_levels))) {
    stop("Window level vectors must have identical lengths.")
  }

  order_index <- order(s, seq_along(s), na.last = TRUE)
  windows <- vector("list", length(lower_levels))
  summary_rows <- vector("list", length(lower_levels))
  for (i in seq_along(lower_levels)) {
    start_rank <- floor(lower_levels[[i]] * n) + 1L
    end_rank <- floor(upper_levels[[i]] * n)
    center_rank <- min(max(as.integer(ceiling(center_levels[[i]] * n)), 1L), n)
    idx <- if (end_rank >= start_rank) order_index[start_rank:end_rank] else integer(0L)
    center_index <- order_index[[center_rank]]
    windows[[i]] <- list(
      index = idx,
      center_index = center_index,
      center_s = s[[center_index]],
      lower = lower_levels[[i]],
      upper = upper_levels[[i]],
      center_level = center_levels[[i]]
    )
    summary_rows[[i]] <- data.frame(
      window_id = i,
      lower_rank_level = lower_levels[[i]],
      upper_rank_level = upper_levels[[i]],
      center_rank_level = center_levels[[i]],
      center_rank = center_rank,
      n = length(idx),
      center_s = s[[center_index]],
      stringsAsFactors = FALSE
    )
  }

  list(summary = do.call(rbind, summary_rows), windows = windows)
}

sunspots_joint_hdr_thresholds <- function(density_values, area_weights,
                                          levels = c(0.50, 0.80, 0.95)) {
  density_values <- as.numeric(density_values)
  area_weights <- as.numeric(area_weights)
  levels <- as.numeric(levels)
  if (length(density_values) != length(area_weights)) {
    stop("`density_values` and `area_weights` must have the same length.")
  }
  if (any(!is.finite(density_values)) || any(!is.finite(area_weights)) || any(area_weights < 0)) {
    stop("Density values and area weights must be finite with nonnegative weights.")
  }
  if (sum(area_weights) <= 0) stop("Area weights must sum to a positive value.")
  if (length(levels) == 0L || any(!is.finite(levels)) || any(levels <= 0 | levels >= 1)) {
    stop("`levels` must lie strictly inside (0, 1).")
  }

  ord <- order(density_values, decreasing = TRUE)
  mass <- density_values[ord] * area_weights[ord]
  total_mass <- sum(mass)
  if (!is.finite(total_mass) || total_mass <= 0) {
    stop("Weighted density mass must be finite and positive.")
  }
  cumulative <- cumsum(mass) / total_mass
  thresholds <- vapply(levels, function(level) {
    density_values[ord[[which(cumulative >= level)[[1L]]]]]
  }, numeric(1L))

  data.frame(level = levels, threshold = thresholds, stringsAsFactors = FALSE)
}

sunspots_joint_sphere_camera <- function(theta = 35, phi = 18) {
  theta <- as.numeric(theta) * pi / 180
  phi <- as.numeric(phi) * pi / 180

  view <- c(
    cos(phi) * cos(theta),
    cos(phi) * sin(theta),
    sin(phi)
  )
  view <- view / sqrt(sum(view^2))

  up_reference <- c(0, 0, 1)
  if (abs(sum(view * up_reference)) > 0.98) {
    up_reference <- c(0, 1, 0)
  }

  right <- c(
    up_reference[[2L]] * view[[3L]] - up_reference[[3L]] * view[[2L]],
    up_reference[[3L]] * view[[1L]] - up_reference[[1L]] * view[[3L]],
    up_reference[[1L]] * view[[2L]] - up_reference[[2L]] * view[[1L]]
  )
  right <- right / sqrt(sum(right^2))

  up <- c(
    view[[2L]] * right[[3L]] - view[[3L]] * right[[2L]],
    view[[3L]] * right[[1L]] - view[[1L]] * right[[3L]],
    view[[1L]] * right[[2L]] - view[[2L]] * right[[1L]]
  )
  up <- up / sqrt(sum(up^2))

  list(view = view, right = right, up = up)
}

sunspots_joint_project_sphere_xyz <- function(xyz, camera) {
  xyz <- as.matrix(xyz)
  if (ncol(xyz) != 3L || any(!is.finite(xyz))) {
    stop("`xyz` must be a finite matrix with three columns.")
  }
  data.frame(
    x = drop(xyz %*% camera$right),
    y = drop(xyz %*% camera$up),
    depth = drop(xyz %*% camera$view),
    stringsAsFactors = FALSE
  )
}

sunspots_joint_visibility_runs <- function(depth, front) {
  depth <- as.numeric(depth)
  target <- if (isTRUE(front)) depth >= 0 else depth < 0
  if (length(target) < 2L) return(list())

  runs <- rle(target)
  run_end <- cumsum(runs$lengths)
  run_start <- c(1L, head(run_end, -1L) + 1L)
  keep <- which(runs$values & runs$lengths >= 2L)
  lapply(keep, function(i) run_start[[i]]:run_end[[i]])
}

sunspots_joint_draw_projected_curve <- function(
    xyz,
    camera,
    color,
    lty = 1,
    lwd = 1.5,
    front = TRUE,
    alpha = 1) {
  projected <- sunspots_joint_project_sphere_xyz(xyz, camera)
  runs <- sunspots_joint_visibility_runs(projected$depth, front = front)
  draw_color <- grDevices::adjustcolor(color, alpha.f = alpha)
  for (idx in runs) {
    graphics::lines(
      projected$x[idx], projected$y[idx],
      col = draw_color, lty = lty, lwd = lwd
    )
  }
  invisible(NULL)
}

sunspots_joint_draw_sphere_outline <- function(
    camera,
    back_alpha = 0.18,
    grid_color = "#555555") {
  graphics::symbols(
    0, 0, circles = 1, inches = FALSE, add = TRUE,
    fg = "#111111", lwd = 1.05
  )

  lon_dense <- seq(-180, 180, length.out = 361L)
  lat_dense <- seq(-90, 90, length.out = 181L)

  draw_grid_curve <- function(xyz) {
    sunspots_joint_draw_projected_curve(
      xyz, camera, grid_color,
      lwd = 0.45, front = FALSE,
      alpha = back_alpha * 0.65
    )
    sunspots_joint_draw_projected_curve(
      xyz, camera, grid_color,
      lwd = 0.45, front = TRUE,
      alpha = 0.25
    )
  }

  for (latitude in c(-60, -30, 0, 30, 60)) {
    draw_grid_curve(
      sunspots_joint_xyz_from_lon_lat(
        lon_dense,
        rep(latitude, length(lon_dense))
      )
    )
  }
  for (longitude in seq(-180, 120, by = 60)) {
    draw_grid_curve(
      sunspots_joint_xyz_from_lon_lat(
        rep(longitude, length(lat_dense)),
        lat_dense
      )
    )
  }
  invisible(NULL)
}

sunspots_joint_draw_window_scatter <- function(
    x_window,
    camera,
    front,
    back_alpha = 0.18,
    point_cex = 0.3375) {
    x_window <- gofmetric:::jp_normalize_unit_matrix(
    x_window,
    arg_name = "`x_window`",
    min_ncol = 3L
  )
  projected <- sunspots_joint_project_sphere_xyz(x_window, camera)
  keep <- if (isTRUE(front)) projected$depth >= 0 else projected$depth < 0
  if (any(keep)) {
    graphics::points(
      projected$x[keep], projected$y[keep],
      pch = 16, cex = point_cex,
      col = if (isTRUE(front)) {
        "#000000"
      } else {
        grDevices::adjustcolor("#111111", alpha.f = back_alpha)
      }
    )
  }
  invisible(NULL)
}
