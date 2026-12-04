gofmetric_revision <- function() {
  path <- find.package("gofmetric")
  description <- utils::packageDescription("gofmetric")
  files <- c(list.files(file.path(path, "R"), full.names = TRUE, pattern = "\\.(rdb|rdx)$"),
             list.files(file.path(path, "libs"), recursive = TRUE, full.names = TRUE,
                        pattern = "\\.(so|dll|dylib)$"))
  list(version = description$Version, commit = description$RemoteSha,
       md5 = setNames(unname(tools::md5sum(files)), basename(files)))
}

if (sys.nframe() == 0L) {
  path <- commandArgs(trailingOnly = TRUE)[[1L]]
  revision <- gofmetric_revision()
  if (file.exists(path)) {
    if (!identical(readRDS(path), revision)) {
      stop("Output directory uses a different gofmetric build. Use a new directory.")
    }
  } else if (!length(list.files(dirname(path), all.files = TRUE, no.. = TRUE))) {
    saveRDS(revision, path)
  }
}
