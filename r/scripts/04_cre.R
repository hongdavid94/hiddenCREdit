#!/usr/bin/env Rscript
# 04_cre.R -- MODULE 4 check: the CRE setting of a config on its window file (no fitting). Prints the label groups,
# CRE counts per label, the scale and prior design columns, and writes <paths.table>/cre_design_<config>.tsv.
#   Rscript r/scripts/04_cre.R --config <run.yaml> [--paths <paths.yaml>]
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "_common.R"))
cfg <- load_cfg(); NS$ensure_dirs(cfg)
d <- readRDS(NS$windows_file(cfg))
lab <- get_module("labels", cfg$states$label_source)
d$cre[, label := lab$assign(d$cre)]
cat("states.mode:", cfg$states$mode, "| label source:", cfg$states$label_source, "| groups:", paste(lab$groups, collapse = ", "), "\n")
print(d$cre[, .N, by = label][order(-N)])
Xs <- build_design(d$cre, cfg$scale$covariates, FALSE, lab$groups, lab$ref)
Xp <- build_design(d$cre, cfg$prior$covariates, isTRUE(cfg$prior$include_labels) && cfg$states$mode != "none", lab$groups, lab$ref)
cat("scale design:", colnames(Xs), "\nprior design:", colnames(Xp), "\n")
tab <- rbind(data.table(design = "scale", column = colnames(Xs), mean = colMeans(Xs), sd = apply(Xs, 2, sd)),
             data.table(design = "prior", column = colnames(Xp), mean = colMeans(Xp), sd = apply(Xp, 2, sd)))
print(tab, digits = 3)
fwrite(tab, file.path(cfg$paths$table, paste0("cre_design_", cfg$name, ".tsv")), sep = "\t")
