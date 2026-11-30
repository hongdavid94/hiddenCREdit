#!/usr/bin/env Rscript
# 05b_summarize.R -- tables and figures over every finished fit in paths.fits (best start per config and split,
# held-out comparison against the "none" config with a 5-Mb block bootstrap, w / theta / gamma, states x labels,
# scale-tier diagnostic, seed stability).
#   Rscript r/scripts/05b_summarize.R --config <any run.yaml with the same paths> [--smoke]
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
summarize_fits(load_cfg(), smoke = isTRUE(ARGS$smoke) || Sys.getenv("SMOKE") == "1")
