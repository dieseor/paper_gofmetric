check_ncdf4_available <- function() {
  if (!requireNamespace("ncdf4", quietly = TRUE)) {
    stop("Package 'ncdf4' is required. Install it with install.packages('ncdf4').", call. = FALSE)
  }
}

parse_netcdf_time_units <- function(units_string) {
  if (!is.character(units_string) || length(units_string) != 1L || !nzchar(units_string)) {
    stop("NetCDF time units must be a non-empty character scalar.")
  }

  match <- regexec("^\\s*([A-Za-z]+)\\s+since\\s+(.+)\\s*$", units_string)
  parts <- regmatches(units_string, match)[[1L]]

  if (length(parts) != 3L) {
    stop(sprintf("Unsupported NetCDF time units string: %s", units_string))
  }

  unit_name <- tolower(parts[[2L]])
  origin_text <- parts[[3L]]
  seconds_per_unit <- switch(
    unit_name,
    second = 1,
    seconds = 1,
    minute = 60,
    minutes = 60,
    hour = 3600,
    hours = 3600,
    day = 86400,
    days = 86400,
    stop(sprintf("Unsupported NetCDF time unit: %s", unit_name))
  )

  list(
    unit_name = unit_name,
    origin_text = origin_text,
    seconds_per_unit = seconds_per_unit
  )
}

extract_calendar_fields <- function(datetime, fixed_tz = "UTC") {
  datetime_lt <- as.POSIXlt(datetime, tz = fixed_tz)

  data.frame(
    year = datetime_lt$year + 1900L,
    month = datetime_lt$mon + 1L,
    day = datetime_lt$mday,
    hour = datetime_lt$hour,
    minute = datetime_lt$min,
    stringsAsFactors = FALSE
  )
}

read_risoe_nc_metadata <- function(path, fixed_tz = "UTC") {
  check_ncdf4_available()

  if (!file.exists(path)) {
    stop(sprintf("Input NetCDF not found: %s", path), call. = FALSE)
  }

  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  required_vars <- c("ws77", "wd77", "ws125", "wd125")
  missing_vars <- setdiff(required_vars, names(nc$var))
  if (length(missing_vars) > 0L) {
    stop(sprintf("Missing required NetCDF variables: %s", paste(missing_vars, collapse = ", ")))
  }

  if (is.null(nc$dim[["time"]])) {
    stop("NetCDF file does not contain a `time` dimension.")
  }

  time_units <- nc$dim[["time"]]$units
  if (is.null(time_units) || !nzchar(time_units)) {
    stop("NetCDF `time` dimension does not provide units.")
  }

  time_calendar <- ncdf4::ncatt_get(nc, "time", "calendar")$value
  if (is.null(time_calendar) || identical(time_calendar, 0) || !nzchar(time_calendar)) {
    time_calendar <- NA_character_
  }

  time_info <- parse_netcdf_time_units(time_units)
  heights_m <- c(
    ws77 = as.numeric(ncdf4::ncatt_get(nc, "ws77", "height")$value),
    wd77 = as.numeric(ncdf4::ncatt_get(nc, "wd77", "height")$value),
    ws125 = as.numeric(ncdf4::ncatt_get(nc, "ws125", "height")$value),
    wd125 = as.numeric(ncdf4::ncatt_get(nc, "wd125", "height")$value)
  )

  list(
    path = path,
    fixed_tz = fixed_tz,
    required_vars = required_vars,
    time_units = time_units,
    time_calendar = time_calendar,
    time_origin_text = time_info$origin_text,
    time_unit_name = time_info$unit_name,
    time_seconds_per_unit = time_info$seconds_per_unit,
    time_length = nc$dim[["time"]]$len,
    heights_m = heights_m
  )
}

load_risoe_concurrent <- function(path, fixed_tz = "UTC") {
  metadata <- read_risoe_nc_metadata(path, fixed_tz = fixed_tz)
  nc <- ncdf4::nc_open(path)
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  time_values <- as.numeric(nc$dim[["time"]]$vals)
  origin_time <- as.POSIXct(metadata$time_origin_text, tz = fixed_tz)

  if (is.na(origin_time)) {
    stop(sprintf("Could not parse NetCDF time origin: %s", metadata$time_origin_text))
  }

  datetime <- origin_time + time_values * metadata$time_seconds_per_unit
  attr(datetime, "tzone") <- fixed_tz

  ws77 <- as.numeric(ncdf4::ncvar_get(nc, "ws77"))
  wd77 <- as.numeric(ncdf4::ncvar_get(nc, "wd77"))
  ws125 <- as.numeric(ncdf4::ncvar_get(nc, "ws125"))
  wd125 <- as.numeric(ncdf4::ncvar_get(nc, "wd125"))

  n_time <- length(datetime)
  series_lengths <- c(
    ws77 = length(ws77),
    wd77 = length(wd77),
    ws125 = length(ws125),
    wd125 = length(wd125)
  )

  if (any(series_lengths != n_time)) {
    bad <- names(series_lengths)[series_lengths != n_time]
    stop(sprintf("Length mismatch between `time` and variables: %s", paste(bad, collapse = ", ")))
  }

  calendar_fields <- extract_calendar_fields(datetime, fixed_tz = fixed_tz)

  data.frame(
    datetime = datetime,
    year = calendar_fields$year,
    month = calendar_fields$month,
    day = calendar_fields$day,
    hour = calendar_fields$hour,
    minute = calendar_fields$minute,
    ws77 = ws77,
    wd77 = wd77,
    ws125 = ws125,
    wd125 = wd125,
    stringsAsFactors = FALSE
  )
}

select_noon_all_months <- function(df, fixed_tz = "UTC") {
  df$date <- as.Date(df$datetime, tz = fixed_tz)
  noon_time <- as.POSIXct(sprintf("%s 12:00:00", df$date), tz = fixed_tz)
  df$abs_noon_diff <- abs(as.numeric(difftime(df$datetime, noon_time, units = "secs")))
  df$datetime_num <- as.numeric(df$datetime)

  ord <- order(df$date, df$abs_noon_diff, df$datetime_num)
  df_ord <- df[ord, , drop = FALSE]
  selected <- df_ord[!duplicated(df_ord$date), , drop = FALSE]
  selected <- selected[order(selected$datetime), , drop = FALSE]
  rownames(selected) <- NULL

  selected$abs_noon_diff <- NULL
  selected$datetime_num <- NULL
  selected$date <- NULL
  selected
}

cross_year_months <- c(11L, 12L, 1L)
cross_year_days <- c(4L, 8L, 12L, 16L, 20L, 24L, 28L)

build_nov_dec_jan_case <- function(selected, height_m) {
  speed_col <- sprintf("ws%d", height_m)
  direction_col <- sprintf("wd%d", height_m)
  cutoff <- if (height_m == 77L) as.Date("2005-01-01") else as.Date("2004-11-12")
  date <- as.Date(selected$datetime, tz = "UTC")
  rows <- selected[
    selected$year >= 1996L & selected$year <= 2004L &
      selected$month %in% cross_year_months & selected$day %in% cross_year_days &
      date < cutoff,
    , drop = FALSE
  ]
  valid <- is.finite(rows[[speed_col]]) & is.finite(rows[[direction_col]]) & rows[[speed_col]] > 0
  rows <- rows[valid, , drop = FALSE]
  if (nrow(rows) < 2L || anyDuplicated(as.Date(rows$datetime, tz = "UTC"))) {
    stop(sprintf("Invalid selected sample at %d m.", height_m), call. = FALSE)
  }
  speed <- as.numeric(rows[[speed_col]])
  theta <- ((as.numeric(rows[[direction_col]]) %% 360) + 360) %% 360 * pi / 180
  speed_mean <- mean(speed)
  r <- speed / speed_mean
  data.frame(
    datetime = rows$datetime, year = rows$year, month = rows$month, day = rows$day,
    speed = speed, speed_mean = speed_mean, r = r, z = log(r), theta = theta,
    theta_deg = theta * 180 / pi, x0 = cosh(r), x1 = sinh(r) * cos(theta),
    x2 = sinh(r) * sin(theta), stringsAsFactors = FALSE
  )
}

target_months <- c(5L, 6L, 7L)
target_days <- c(4L, 8L, 12L, 16L, 20L, 24L, 28L)

build_target_case <- function(selected) {
  date <- as.Date(selected$datetime, tz = "UTC")
  rows <- selected[
    selected$year >= 1996L & selected$year <= 2004L &
      selected$month %in% target_months & selected$day %in% target_days &
      date < as.Date("2004-11-12"),
    , drop = FALSE
  ]
  valid <- is.finite(rows$ws77) & is.finite(rows$wd77) & rows$ws77 > 0
  rows <- rows[valid, , drop = FALSE]
  if (nrow(rows) != 188 || anyDuplicated(as.Date(rows$datetime, tz = "UTC"))) {
    stop("The plotting sample does not match the 77 m May--June--July start4 screening sample.", call. = FALSE)
  }
  speed <- as.numeric(rows$ws77)
  theta <- ((as.numeric(rows$wd77) %% 360) + 360) %% 360 * pi / 180
  speed_mean <- mean(speed)
  r <- speed / speed_mean
  data.frame(
    datetime = rows$datetime, year = rows$year, month = rows$month, day = rows$day,
    speed = speed, speed_mean = speed_mean, r = r, theta = theta,
    theta_deg = theta * 180 / pi, x0 = cosh(r), x1 = sinh(r) * cos(theta),
    x2 = sinh(r) * sin(theta), stringsAsFactors = FALSE
  )
}
