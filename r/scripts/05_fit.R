#!/usr/bin/env Rscript
# 05_fit.R -- MODULES 4 + 5: one fit = one config, one held-out split, one random start.
#   Rscript r/scripts/05_fit.R --config <run.yaml> [--split primary|second] [--seed 1] [--smoke] [--posteriors]
#   Rscript r/scripts/05_fit.R --tasks <your_tasks.tsv> --task 4      (or SGE_TASK_ID in an array job)
# A task file has columns task, config, split, seed [, model] (config: a path or pkg:config/<name>.yaml).
#   --model <name>: one model of a multi-model config (or a model column in the task file).
# --smoke: 3,000 training / 1,000 test windows, 5 iterations (a code check). --posteriors: per-variant posteriors.
# Output: <paths.fits>/<name>_<split>_seed<s>[_smoke]/
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
split <- if (!is.null(ARGS$split)) ARGS$split else "primary"; seed <- as.integer(if (!is.null(ARGS$seed)) ARGS$seed else 1)
config <- ARGS$config
if (!is.null(ARGS$tasks)) {
  id <- as.integer(if (!is.null(ARGS$task)) ARGS$task else Sys.getenv("SGE_TASK_ID"))
  tk <- fread(resolve_config_arg(ARGS$tasks))[task == id]
  if (nrow(tk) != 1) stop("task ", id, " not found (once) in ", ARGS$tasks)
  config <- tk$config; split <- tk$split; seed <- as.integer(tk$seed)
  if ("model" %in% names(tk) && !is.na(tk$model) && nzchar(tk$model)) ARGS$model <- tk$model
}
cfg <- load_cfg(config)
run_fit(cfg, split, seed, smoke = isTRUE(ARGS$smoke) || Sys.getenv("SMOKE") == "1",
        posteriors = isTRUE(ARGS$posteriors) || Sys.getenv("POSTERIORS") == "1", cores = NCORES)
