#!/usr/bin/env Rscript
# 06_benchmark.R -- MODULE 6: compare the fits of one window file (with per-variant posteriors) and the baselines
# (top |z|, top |z| inside the peak, single-causal ABF W = 5.70, SuSiE-RSS without TF prior) against the reference:
# the simulation truth, Kosoy's released fine-mapping (benchmark.kosoy_finemap: true), and registered external datasets.
#   Rscript r/scripts/06_benchmark.R --config <run.yaml> [--paths <paths.yaml>]
# Output: <paths.table>/benchmark_<windows id>.tsv (+ benchmark_external_<id>.tsv)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
b <- run_benchmark(load_cfg())
print(b$methods, digits = 3)
