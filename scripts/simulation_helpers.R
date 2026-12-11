# Utilities shared by the simulation runners.

parse_args <- function(args) {
  out <- list()
  for (arg in args[startsWith(args, "--")]) {
    fields <- strsplit(substring(arg, 3L), "=", fixed = TRUE)[[1L]]
    out[[fields[[1L]]]] <- if (length(fields) == 1L) "TRUE" else paste(fields[-1L], collapse = "=")
  }
  out
}

parse_csv <- function(value, default, integer = FALSE) {
  if (is.null(value) || !nzchar(value)) return(default)
  out <- as.numeric(trimws(strsplit(value, ",", fixed = TRUE)[[1L]]))
  if (!length(out) || any(!is.finite(out))) stop("Invalid comma-separated option.")
  if (isTRUE(integer)) {
    if (any(out != as.integer(out))) stop("Expected integer values.")
    out <- as.integer(out)
  }
  out
}

write_atomic_csv <- function(x, path) {
  temporary <- paste0(path, ".tmp.", Sys.getpid())
  utils::write.csv(x, temporary, row.names = FALSE)
  if (!file.rename(temporary, path)) stop(sprintf("Could not update '%s'.", path))
}

simulation_seed <- function(base_seed, design_id, replication, stream) {
  as.integer((as.numeric(base_seed) + 1000003 * design_id +
    1009 * replication + 10000019 * stream) %% 2147483647) + 1L
}

parse_character_csv <- function(value, default) {
  if (is.null(value) || !nzchar(value)) return(default)
  trimws(strsplit(value, ",", fixed = TRUE)[[1L]])
}

parse_bool <- function(value, default = FALSE) {
  if (is.null(value)) return(isTRUE(default))
  x <- tolower(trimws(as.character(value)))
  if (x %in% c("true", "1", "yes", "y")) return(TRUE)
  if (x %in% c("false", "0", "no", "n")) return(FALSE)
  stop(sprintf("Could not parse logical value '%s'.", value))
}

write_status <- function(path, total, results, started, cores, derivative_mc_size) {
  ok <- if (nrow(results)) conforming(results, derivative_mc_size) else logical()
  per_job <- if (any(ok)) mean(results$elapsed_seconds[ok]) else NA_real_
  remaining <- total - sum(ok)
  eta <- if (is.finite(per_job)) per_job * remaining / cores else NA_real_
  writeLines(c(
    sprintf("updated: %s", format(Sys.time(), tz = "Europe/Madrid")),
    sprintf("completed: %d/%d", sum(ok), total),
    sprintf("pending: %d", remaining),
    sprintf("elapsed_seconds: %.1f", as.numeric(difftime(Sys.time(), started, units = "secs"))),
    sprintf("mean_seconds_per_conforming_job: %s", if (is.finite(per_job)) per_job else "NA"),
    sprintf("eta_seconds: %s", if (is.finite(eta)) round(eta) else "NA"),
    sprintf("ok: %d", sum(results$status == "ok")),
    sprintf("errors: %d", sum(results$status == "error")),
    sprintf("nonconforming: %d", sum(results$status == "nonconforming"))
  ), path)
}
