#!/usr/bin/env Rscript
# sync_shared.R -- R twin of tools/sync_shared.py (no Python needed): keep the build-time copies of config/ identical.
#   config/ -> r/inst/config/  and  python/src/hiddencredit/config/
#   Rscript tools/sync_shared.R            copy (and delete stale files in the copies)
#   Rscript tools/sync_shared.R --check    compare only; exit status 1 if a copy differs
args <- commandArgs(trailingOnly = TRUE); check <- "--check" %in% args
f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ROOT <- normalizePath(file.path(dirname(f), ".."))
src <- file.path(ROOT, "config")
dsts <- file.path(ROOT, c("r/inst/config", "python/src/hiddencredit/config"))
want <- list.files(src, recursive = TRUE, all.files = TRUE)
bad <- character(0)
for (d in dsts) {
  have <- setdiff(list.files(d, recursive = TRUE, all.files = TRUE), "__init__.py")
  if (check) {
    for (x in want) if (!file.exists(file.path(d, x)) || !identical(unname(tools::md5sum(file.path(src, x))), unname(tools::md5sum(file.path(d, x)))))
      bad <- c(bad, file.path(d, x))
    bad <- c(bad, file.path(d, setdiff(have, want)))
  } else {
    unlink(file.path(d, setdiff(have, want)))
    for (x in want) { dir.create(dirname(file.path(d, x)), recursive = TRUE, showWarnings = FALSE); file.copy(file.path(src, x), file.path(d, x), overwrite = TRUE, copy.date = TRUE) }
  }
}
if (check) { if (length(bad)) { cat("out of date:\n", paste0("  ", bad, "\n")); quit(status = 1) } else cat("shared copies identical to config/\n") } else cat("synced config/ ->", paste(dsts, collapse = ", "), "\n")
