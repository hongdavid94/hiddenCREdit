#!/usr/bin/env Rscript
# 01_motif.R -- MODULE 1: OPTIONAL pre-step. Runs the Python motif scan (python -m hiddencredit.scanner.motif_scan, needs the
# hiddencredit Python package with its [scan] extra) with the config's paths. The R pipeline itself never needs Python: it starts
# from the scan outputs (motif.method jaspar_scan) or from a hit table + motif -> TF-group map (motif.method hits_map).
#   Rscript r/scripts/01_motif.R --config <run.yaml> [--paths <paths.yaml>] [--dry-run]
#   Rscript r/scripts/01_motif.R --config <run.yaml> --diagnostics    (TF expression; caQTL signal by match strength)
# Heavy (8 cores, hours): run as a batch job, see r/inst/scc/01_motif.qsub. Outputs: paths.motif_work, paths.motif_table.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
cfg <- load_cfg()
if (isTRUE(ARGS$diagnostics)) {
  dir.create(cfg$paths$motif_table, recursive = TRUE, showWarnings = FALSE)
  if (!is.null(cfg$paths$rna_voom)) {
    lf <- motif_list_file(if (!is.null(cfg$paths$motif_list)) cfg$paths$motif_list else cfg$motif$list)
    fwrite(tf_expression(cfg$paths$rna_voom, lf), file.path(cfg$paths$motif_table, "tf_expression.tsv"), sep = "\t", na = "absent")
  }
  mf <- get_module("motif", cfg$motif$method)$files(cfg)
  vc <- as.data.table(arrow::read_parquet(mf$variant_class)); h <- as.data.table(arrow::read_parquet(mf$variant_hits))
  t <- as.data.table(arrow::read_parquet(cfg$paths$kosoy_tests, col_select = c("variant_id", "peak_id", "z", "offset_bp")))
  va <- as.data.table(arrow::read_parquet(cfg$paths$variant_alleles, col_select = c("variant_id", "ref", "alt", "ref_match")))[ref_match == TRUE]
  t <- t[va, on = "variant_id", nomatch = NULL]
  t[, a2 := tstrsplit(variant_id, ":", fixed = TRUE)[[4]]][, z_alt := fifelse(a2 == alt, z, -z)]
  t[, snp_key := paste(sub(":.*", "", variant_id), tstrsplit(variant_id, ":", fixed = TRUE)[[2]], ref, alt, sep = ":")]
  out <- motif_cutoff_signal(vc, h, t)
  fwrite(out, file.path(cfg$paths$motif_table, "cutoff_signal.tsv"), sep = "\t"); print(out, digits = 3, nrows = 200)
} else {
  cmd <- run_motif_module(cfg, dry_run = isTRUE(ARGS[["dry-run"]]))
  cat(cmd, "\n")
}
