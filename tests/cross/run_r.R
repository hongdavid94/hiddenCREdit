#!/usr/bin/env Rscript
# run_r.R <out_dir> <config> <window_exchange_dir> [seeds] -- the R side of the cross-language test: three models + finemap,
# the module-6 outputs, and the held-out runner, under <out_dir>.
a <- commandArgs(trailingOnly = TRUE); out <- normalizePath(a[1], mustWork = FALSE); config <- a[2]; ex <- normalizePath(a[3])
seeds <- if (length(a) > 3) as.integer(strsplit(a[4], ",")[[1]]) else 1L
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
suppressMessages(pkgload::load_all(file.path(root, "r"), quiet = TRUE))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ov <- list(paths = list(root = out, output = "output", window_exchange = ex),
           states = list(theta_family_map = file.path(ex, "family_map.tsv")))
t0 <- Sys.time()
run_models(config, steps = c("windows", "fit", "outputs"), seeds = seeds, overrides = ov, paths_file = "")
run_heldout(config, steps = c("fit", "outputs"), overrides = ov, paths_file = "")
cat("R side done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
