#!/usr/bin/env Rscript
# realformat_r.R <out_dir> -- write the simulated real-format inputs (r/tests/testthat/helper-realformat.R), build the
# windows in R through the real-data path (hits_map + genotype LD), and write them in the exchange format.
a <- commandArgs(trailingOnly = TRUE); out <- normalizePath(a[1], mustWork = FALSE)
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
suppressMessages(pkgload::load_all(file.path(root, "r"), quiet = TRUE))
source(file.path(root, "r", "tests", "testthat", "helper-realformat.R"))
f <- write_realformat_inputs(file.path(out, "inputs"))
d <- build_windows(read_config(f, paths_file = ""), verbose = FALSE)
write_window_exchange(d, file.path(out, "windows_r"))
cat("R real-format windows:", length(d$wins), "\n")
