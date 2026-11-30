#!/usr/bin/env Rscript
# 02_ld.R -- MODULE 2: choose the LD option by null far-peak calibration (find_LD), in four steps.
#   Rscript r/scripts/02_ld.R --config <run.yaml> --step prepare          windows, far-peak pairs, genotype ranges, unrelated people
#   (then extract genotypes with plink2: r/inst/scc/02_ld_genotypes.qsub)
#   Rscript r/scripts/02_ld.R --config <run.yaml> --step null --chr 22     null z vectors (one chromosome; pure R)
#   Rscript r/scripts/02_ld.R --config <run.yaml> --step calibrate --chr 22   T, df, null log-likelihood per option x lambda
#   Rscript r/scripts/02_ld.R --config <run.yaml> --step summarize        block bootstrap, best option -> paths.table/ld_*.tsv
# Needs paths: cres, peaks, legacy_model_snps (the calibration windows' variants: the original model's SNP set), variant_alleles, psam, kosoy_caqtl_dir.
# Outputs go to paths.ld_work (work files) and paths.table. Afterwards, set ld.option / ld.weights / ld.lambda (one
# YAML in config/modules/ld/).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
cfg <- load_cfg(); WK <- cfg$paths$ld_work; dir.create(WK, recursive = TRUE, showWarnings = FALSE)
dir.create(cfg$paths$table, recursive = TRUE, showWarnings = FALSE)
step <- ARGS$step; CHR <- if (!is.null(ARGS$chr)) sub("^chr", "", ARGS$chr) else Sys.getenv("SGE_TASK_ID")
if (identical(step, "prepare")) {
  s <- fread(cfg$paths$legacy_model_snps, select = c("peak", "chrom", "pos", "ref", "alt", "snp_key"))
  cr <- fread(cfg$paths$cres, select = c("peak", "chrom", "centre"))
  pk <- as.data.table(arrow::read_parquet(cfg$paths$peaks))
  fwrite(s, file.path(WK, "windows_snps.tsv.gz"), sep = "\t")
  far <- ld_null_pairs(cr, pk)
  fwrite(far, file.path(WK, "far_pairs.tsv.gz"), sep = "\t")
  cat("windows:", uniqueN(s$peak), "| far pairs:", nrow(far), "\n")
  va <- as.data.table(arrow::read_parquet(cfg$paths$variant_alleles, col_select = c("chrom", "pos", "ref_match")))[ref_match == TRUE]
  r <- unique(rbind(s[, .(chrom, pos)], va[, .(chrom, pos)])[, .(c = sub("^chr", "", chrom), st = pos, en = pos)])
  fwrite(r, file.path(WK, "ranges_all.txt"), sep = "\t", col.names = FALSE)
  ps <- fread(cfg$paths$psam); setnames(ps, 1, "IID")
  keep <- ps[PAT == "0" & MAT == "0"]                     # unrelated: trio children removed
  writeLines(c("#IID", keep$IID), file.path(WK, "keep_unrelated.txt"))
  print(keep[, .N, by = SuperPop][order(SuperPop)])
} else if (identical(step, "null")) {                    # pure R (ld_null_extract); no Python needed
  res <- ld_null_extract(CHR, fread(file.path(WK, "windows_snps.tsv.gz")), fread(file.path(WK, "far_pairs.tsv.gz")),
                         file.path(cfg$paths$kosoy_caqtl_dir, sprintf("combined_results_chr%s_sorted.gz", CHR)))
  fwrite(res, file.path(WK, sprintf("null_chr%s.tsv.gz", CHR)), sep = "\t")
  cat("null rows", nrow(res), "| vectors", uniqueN(res[, .(window, far_peak)]), "\n")
} else if (identical(step, "calibrate")) {
  pre <- if (file.exists(file.path(WK, paste0("geno_chr", CHR, ".bed")))) file.path(WK, paste0("geno_chr", CHR)) else file.path(WK, cfg$ld$genotypes)
  res <- ld_calibrate_chr(CHR, pre, cfg$paths$psam, fread(file.path(WK, sprintf("null_chr%s.tsv.gz", CHR))),
                          fread(file.path(WK, "windows_snps.tsv.gz")), fread(cfg$paths$cres, select = c("peak", "centre")))
  fwrite(res, file.path(WK, sprintf("calib_chr%s.tsv.gz", CHR)), sep = "\t")
  cat("done | windows skipped:", attr(res, "skipped"), "\n")
} else if (identical(step, "summarize")) {
  fs <- list.files(WK, pattern = "^calib_chr.*\\.tsv\\.gz$", full.names = TRUE)
  s <- ld_summarize_calibration(rbindlist(lapply(fs, fread)))
  fwrite(s$all, file.path(cfg$paths$table, "ld_options_all.tsv"), sep = "\t")
  fwrite(s$best_vs_ref, file.path(cfg$paths$table, "ld_best_vs_AMR.tsv"), sep = "\t")
  fwrite(s$by_bin, file.path(cfg$paths$table, "ld_by_distance_bin.tsv"), sep = "\t")
  cat("best (option, lambda) by null log-likelihood:", s$overall$option, s$overall$lambda, "\n"); print(s$best_vs_ref, digits = 3)
} else stop("--step must be prepare, null, calibrate or summarize")
