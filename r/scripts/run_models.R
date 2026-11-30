#!/usr/bin/env Rscript
# run_models.R -- every model of a multi-model config (e.g. none, encode, kosoy, semisup6, hidden6) on ONE window file,
# fitted side by side, plus the standard fine-map "finemap" (SuSiE-RSS, no TF prior), then the module-6 outputs (docs/outputs.md).
#   Rscript r/scripts/run_models.R --config config/run_main_models.yaml [--paths <paths.yaml>]
#          [--steps windows,fit,outputs] [--model none[,encode,kosoy,semisup6,finemap]] [--split primary|ho_<chr>] [--seeds 1,2] [--smoke] [--cores N]
#   Tables from held-out fits, for the models that have them (one folder per fold, <paths.table>/<name>/ho_<chr>/):
#   Rscript r/scripts/run_models.R --config config/run_main_models.yaml --steps outputs --split ho_chr22 --model none,encode,kosoy,semisup6
# Real data: run the steps as batch jobs (r/inst/scc/run_models.qsub); one array task per model for the fits.
# Outputs: <paths.fits>/<name>_<model>_<split>_seed<s>/ and <paths.table>/<name>/ (split primary) or <paths.table>/<name>/<split>/.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
if (is.null(ARGS$config)) stop("give --config <yaml>")
steps <- strsplit(if (!is.null(ARGS$steps)) ARGS$steps else "windows,fit,outputs", ",")[[1]]
models <- if (!is.null(ARGS$model)) strsplit(ARGS$model, ",")[[1]] else NULL
if ("fit" %in% steps && is.null(models) && nzchar(Sys.getenv("SGE_TASK_ID")) && Sys.getenv("SGE_TASK_ID") != "undefined") {
  all_m <- c(read_config(resolve_config_arg(ARGS$config), paths_file = paths_arg())$model_names, "finemap")
  models <- all_m[as.integer(Sys.getenv("SGE_TASK_ID"))]                 # array job: task i = model i (last = finemap)
}
seeds <- as.integer(strsplit(if (!is.null(ARGS$seeds)) ARGS$seeds else "1", ",")[[1]])
split <- if (!is.null(ARGS$split)) ARGS$split else "primary"
smoke <- isTRUE(ARGS$smoke) || Sys.getenv("SMOKE") == "1"
cfg_path <- resolve_config_arg(ARGS$config)
if (identical(steps, "outputs")) {                                        # outputs only: the --model list, else every model
  run_models(cfg_path, models = models, steps = "outputs", split = split, smoke = smoke, paths_file = paths_arg(), cores = NCORES)
} else if ("outputs" %in% steps && !is.null(models)) {                    # fit one model, then outputs of every model
  run_models(cfg_path, models = models, steps = setdiff(steps, "outputs"), split = split, seeds = seeds, smoke = smoke,
             paths_file = paths_arg(), cores = NCORES)
  run_models(cfg_path, steps = "outputs", split = split, smoke = smoke, paths_file = paths_arg(), cores = NCORES)
} else run_models(cfg_path, models = models, steps = steps, split = split, seeds = seeds, smoke = smoke, paths_file = paths_arg(), cores = NCORES)
