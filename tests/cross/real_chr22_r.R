#!/usr/bin/env Rscript
# real_chr22_r.R <out_dir> <paths.yaml>: build the first 30 chr22 windows from the real inputs in R; write them in the
# exchange format (for the Python comparison and for the cross-language fits).
a <- commandArgs(trailingOnly = TRUE); out <- normalizePath(a[1], mustWork = FALSE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
suppressMessages(pkgload::load_all(file.path(root, "r"), quiet = TRUE))
cfg <- read_config(file.path(root, "tests/cross/real_chr22_config.yaml"), paths_file = a[2],
                   overrides = list(paths = list(root = out, output = "output")))
d <- build_windows(cfg, verbose = FALSE)
write_window_exchange(d, file.path(out, "windows_r"))
cat("R real chr22 windows:", length(d$wins), "| rows:", sum(vapply(d$wins, function(w) length(w$z), 0)), "\n")
