#!/usr/bin/env Rscript
# 03_windows.R -- MODULE 3: build the window file of one config (motif classes + LD + CRE covariates).
#   Rscript r/scripts/03_windows.R --config <run.yaml> [--paths <paths.yaml>] [--cores N]
# Configs that share the motif / ld / windows sections share one window file: build it once.
# Output: <paths.work>/windows_<id>.rds (+ _classes.tsv, _log.tsv).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
cfg <- load_cfg()
cat("config", cfg$config_file, "| windows id", NS$windows_id(cfg), "| cores", NCORES, "\n")
d <- build_windows(cfg, cores = NCORES)
cat("saved", save_windows(d, cfg), "\n")
