#!/usr/bin/env Rscript
# run_models.R -- every model of a multi-model config (e.g. none, encode, kosoy, semisup6, hidden6) on ONE window file,
# fitted side by side, plus the standard fine-map "finemap" (SuSiE-RSS, no TF prior), then the module-6 outputs (docs/outputs.md).
#   Rscript r/scripts/run_models.R --config config/run_main_models.yaml [--paths <paths.yaml>]
#          [--steps windows,fit,outputs,handover] [--model none[,encode,kosoy,semisup6,finemap]]
#          [--split primary|ho_<chr>|heldout] [--seeds 1,2] [--smoke] [--cores N]
#   Tables of one held-out fold from its fits (models: --model, else every model of outputs.models with a finished fit):
#   Rscript r/scripts/run_models.R --config config/run_main_models.yaml --steps outputs --split ho_chr22
#   Tables of every fold, then the hand-over SNP x peak file (outputs.handover; e.g. for WTC11):
#   Rscript r/scripts/run_models.R --config config/run_main_models.yaml --steps outputs,handover --split heldout
# Real data: run the steps as batch jobs; the whole main run is r/inst/scc/run_main.sh (docs/running.md).
# Outputs: <paths.fits>/<name>_<model>_<split>_seed<s>/ and <paths.table>/<name>/ (split primary) or <paths.table>/<name>/<split>/;
#          hand-over: <paths.table>/<name>/<outputs.handover.dir>/.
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
fit_steps <- intersect(steps, c("windows", "fit")); out_steps <- intersect(steps, c("outputs", "handover"))
if (length(fit_steps))
  run_models(cfg_path, models = models, steps = fit_steps, split = split, seeds = seeds, smoke = smoke, paths_file = paths_arg(), cores = NCORES)
if (length(out_steps))                     # after fitting one model: the tables of every fitted model (outputs.models)
  run_models(cfg_path, models = if (length(fit_steps)) NULL else models, steps = out_steps, split = split, smoke = smoke,
             paths_file = paths_arg(), cores = NCORES)
