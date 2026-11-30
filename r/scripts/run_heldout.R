#!/usr/bin/env Rscript
# run_heldout.R -- held-out chromosome results: for each model (hidden = main, encode, kosoy, and the one-state "none") and each
# held-out chromosome (heldout.chrs; default chr22, chr16, chr11, chr6, chr1), fit on the other autosomes and score it.
#   Rscript r/scripts/run_heldout.R --config config/run_main_models.yaml [--paths <paths.yaml>] --list      (the task grid)
#   Rscript r/scripts/run_heldout.R --config ... --steps fit --task 3        (one model x chromosome; or SGE_TASK_ID in an array job)
#   Rscript r/scripts/run_heldout.R --config ... --steps outputs             (heldout_results.tsv)
# Needs the run's window file (r/scripts/run_models.R --steps windows). Batch example: r/inst/scc/run_heldout.qsub.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
cfg_path <- resolve_config_arg(ARGS$config)
g <- heldout_tasks(cfg_path, paths_arg())
if (isTRUE(ARGS$list)) { print(g); quit(save = "no") }
steps <- strsplit(if (!is.null(ARGS$steps)) ARGS$steps else "fit,outputs", ",")[[1]]
task <- if (!is.null(ARGS$task)) as.integer(strsplit(ARGS$task, ",")[[1]]) else {
  t <- Sys.getenv("SGE_TASK_ID"); if (nzchar(t) && t != "undefined") as.integer(t) else NULL }
seeds <- as.integer(strsplit(if (!is.null(ARGS$seeds)) ARGS$seeds else "1", ",")[[1]])
res <- run_heldout(cfg_path, tasks = task, steps = steps, seeds = seeds, smoke = isTRUE(ARGS$smoke) || Sys.getenv("SMOKE") == "1",
                   paths_file = paths_arg(), cores = NCORES)
if ("outputs" %in% steps) print(res, digits = 4)
