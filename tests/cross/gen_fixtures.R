#!/usr/bin/env Rscript
# gen_fixtures.R <out_dir> [n_windows] [seed] [n_groups] -- simulate a window file in R (from a seed) and write it once in
# the language-neutral exchange format: <out_dir>/windows/. Nothing here is real data.
a <- commandArgs(trailingOnly = TRUE); out <- a[1]
n <- if (length(a) > 1) as.integer(a[2]) else 300L; seed <- if (length(a) > 2) as.integer(a[3]) else 7L
ng <- if (length(a) > 3) as.integer(a[4]) else 3L
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", ".."))
suppressMessages(pkgload::load_all(file.path(root, "r"), quiet = TRUE))
d <- simulate_window_file(n_windows = n, J = 12, seed = seed, n_groups = ng)
write_window_exchange(d, file.path(out, "windows"))
# a TF group -> family map for the theta pooling check: the first two groups share a family, the rest are alone
writeLines(c("tf_group\tfamily", paste0(d$tf_groups, "\t", c("famA", "famA", paste0("fam", seq_along(d$tf_groups))[-(1:2)]))),
           file.path(out, "windows", "family_map.tsv"))
cat("fixture windows:", length(d$wins), "->", file.path(out, "windows"), "\n")
