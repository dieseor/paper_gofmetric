gofmetric_revision <- function() {
  path <- find.package("gofmetric")
  description <- utils::packageDescription("gofmetric")
  files <- c(list.files(file.path(path, "R"), full.names = TRUE, pattern = "\\.(rdb|rdx)$"),
             list.files(file.path(path, "libs"), recursive = TRUE, full.names = TRUE,
                        pattern = "\\.(so|dll|dylib)$"))
  list(version = description$Version, commit = description$RemoteSha,
       md5 = setNames(unname(tools::md5sum(files)), basename(files)))
}

check_gofmetric_output_directory <- function(path) {
  lock <- paste0(path, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) {
    stop("Cannot lock the output directory for package validation: ", dirname(path))
  }
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)

  revision <- gofmetric_revision()
  if (file.exists(path)) {
    if (!identical(readRDS(path), revision)) {
      stop("Output directory uses a different gofmetric build. Use a new directory.")
    }
  } else {
    contents <- list.files(dirname(path), all.files = TRUE, no.. = TRUE)
    if (length(setdiff(contents, basename(lock)))) {
      stop("Non-empty output directory has no gofmetric build identification. Use a new directory.")
    }
    saveRDS(revision, path)
  }
}

if (sys.nframe() == 0L) {
  check_gofmetric_output_directory(commandArgs(trailingOnly = TRUE)[[1L]])
}
