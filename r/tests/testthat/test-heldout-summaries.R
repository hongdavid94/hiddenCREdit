# Held-out chromosome runner and the two count workbooks.

HELDOUT_COLS <- c("model", "heldout_chr", "n_cre", "n_snp", "loglik_z", "loglik_fit_scale", "z_scale", "loglik_z_per_cre",
                  "diff_z_vs_none", "diff_lo", "diff_hi", "diff_per_cre_vs_none", "loglik_tfgroup_z", "lead_agrees_top_z",
                  "engine", "mode", "iterations", "converged", "fit")
VARIANT_SHEETS <- c("README", "snp_type", "tf_group", "tf", "snp_type_by_label", "tf_group_by_label", "abs_z_by_snp_type",
                    "chromosome", "distance_to_centre")
MOTIF_SHEETS <- c("README", "tf_group", "tf", "tf_group_by_label", "tf_by_label", "hidden_state_tf_group")

test_that("held-out chromosomes: one fit per model x chromosome, results vs the one-state model", {
  f <- sim_models_config(n_windows = 120, max_iter = 4)
  run_models(f, steps = "windows")
  g <- heldout_tasks(f)
  expect_equal(nrow(g), 4 * 2)                                      # hidden, encode, kosoy, none x chr2, chr3
  expect_equal(unique(g$model), c("hidden", "encode", "kosoy", "none"))
  res <- run_heldout(f, steps = c("fit", "outputs"))
  expect_equal(names(res), HELDOUT_COLS)
  expect_equal(nrow(res), 8)
  expect_true(all(res[model == "none"]$diff_z_vs_none == 0))
  expect_true(all(is.finite(res$loglik_z)) && all(res$n_cre > 0))
  expect_true(all(res$diff_lo <= res$diff_z_vs_none + 1e-9 & res$diff_hi >= res$diff_z_vs_none - 1e-9))
  expect_true(all(res$lead_agrees_top_z >= 0 & res$lead_agrees_top_z <= 1))
  cfg <- read_config(f)
  expect_true(file.exists(file.path(cfg$paths$table, cfg$run_name, "heldout_results.tsv")))
})

test_that("count workbooks: sheet names, README sheets and columns", {
  skip_if_not_installed("writexl"); skip_if_not_installed("readxl")
  f <- sim_models_config(n_groups = 3, n_windows = 120, max_iter = 4)
  cfgs <- run_models(f, steps = c("windows", "fit", "outputs"))
  od <- file.path(cfgs[[1]]$paths$table, cfgs[[1]]$run_name)
  vx <- file.path(od, "variant_summary.xlsx"); mx <- file.path(od, "motif_summary.xlsx")
  expect_equal(readxl::excel_sheets(vx), VARIANT_SHEETS)
  expect_equal(readxl::excel_sheets(mx), MOTIF_SHEETS)
  rd <- readxl::read_excel(vx, "README"); expect_equal(names(rd), c("sheet", "description")); expect_true(all(VARIANT_SHEETS[-1] %in% rd$sheet))
  st <- readxl::read_excel(vx, "snp_type")
  expect_equal(names(st), c("item", "n_rows", "n_unique_snps", "share_rows"))
  expect_true(all(c("dropped_undefined_ld", "window_half_bp", "total_in_windows") %in% st$item))
  expect_equal(st$n_rows[st$item == "window_half_bp"], 2000)
  expect_equal(sum(st$n_rows[grepl("_motif_", st$item)]), st$n_rows[st$item == "total_in_windows"])
  expect_equal(names(readxl::read_excel(vx, "tf")), c("motif_id", "tf_name", "tf_group", "n_rows", "n_unique_snps"))
  sl <- readxl::read_excel(vx, "snp_type_by_label"); expect_equal(unique(sl$label_source), c("hidden", "encode", "kosoy"))
  g <- readxl::read_excel(mx, "tf_group")
  expect_true(all(c("tf_group", "n_matrices", "tfs", "n_snps_assigned", "n_cres_with_assigned_snp", "n_snps_any_hit") %in% names(g)))
  expect_setequal(stats::na.omit(g$tf_group[g$tf_group != "other_motif"]), paste0("TG_", 1:3))
  expect_equal(names(readxl::read_excel(mx, "tf_group_by_label"))[1:4], c("label_source", "label", "tf_group", "n_snps"))
  expect_true(file.exists(file.path(od, "variant_summary", "snp_type.tsv")) && file.exists(file.path(od, "motif_summary", "tf_group.tsv")))
})

HANDOVER_FILES <- c("README.txt", "outside_motif_outside_peak_summary.tsv", "snp_peak_betas.tsv.gz", "top_outside_motif_outside_peak.tsv")

test_that("[2026-11-30] split 'heldout': per-fold tables of the fitted models, then the hand-over SNP x peak file", {
  f <- sim_models_config(n_windows = 120, max_iter = 3)
  run_models(f, steps = "windows")
  run_heldout(f, steps = "fit")
  run_models(f, steps = c("outputs", "handover"), split = "heldout")
  cfg <- read_config(f); T <- file.path(cfg$paths$table, cfg$run_name)
  for (ch in c("chr2", "chr3")) {
    u <- data.table::fread(file.path(T, paste0("ho_", ch), "fits_used.tsv"))
    expect_equal(u$model, c("none", "hidden", "encode", "kosoy"))          # outputs.models = all: "none" first
  }
  od <- file.path(T, "handover"); expect_setequal(list.files(od), HANDOVER_FILES)
  b <- data.table::fread(file.path(od, "snp_peak_betas.tsv.gz"))
  base <- data.table::fread(file.path(T, "ho_chr2", "snp_peak_table.tsv.gz"))
  expect_equal(nrow(b), nrow(base))
  expect_equal(names(b)[1:6], c("snp_id", "snp_key", "chrom", "pos", "ref", "alt"))
  expect_false(any(c("state_hidden", "p_state_hidden") %in% names(b)))
  expect_true(all(c("post_z_none", paste0("beta_", c("none", "hidden", "encode", "kosoy"), "_heldout")) %in% names(b)))
  expect_equal(b$beta_none, signif(base$beta_none, 6))
  # *_heldout: filled exactly on the held-out chromosomes, from the fold that held each one out
  expect_true(all(is.na(b$beta_none_heldout[!b$chrom %in% c("chr2", "chr3")])))
  h3 <- data.table::fread(file.path(T, "ho_chr3", "snp_peak_table.tsv.gz"))[startsWith(snp_key, "chr3:")]
  x <- b[chrom == "chr3"]; j <- match(paste(x$snp_key, x$peak_id), paste(h3$snp_key, h3$peak_id))
  expect_equal(x$beta_encode_heldout, signif(h3$beta_encode[j], 6))
  expect_equal(b[chrom == "chr2"]$beta_none_heldout, b[chrom == "chr2"]$beta_none)   # base fold = ho_chr2: the same fit
  rd <- readLines(file.path(od, "README.txt")); expect_true(any(grepl("^  delta ", rd)))
  s <- data.table::fread(file.path(od, "outside_motif_outside_peak_summary.tsv"))
  expect_equal(names(s)[1:4], c("snp_type", "rows", "post_z_none_ge3", "pip_finemap_ge0_5"))
  expect_equal(sum(s$rows), nrow(b))
})

test_that("[2026-11-30] membership of a label-seeded hidden-state model vs its seed labels", {
  par <- list(state_names = c("P1_a", "P2_b", "P3_free"))
  cfg <- list(states = list(label_source = "encode", init_from = list(model = "encode"),
                            starts = list(list(name = "a", prior_labels = list("A")), list(name = "b", prior_labels = list("B")))))
  P <- rbind(c(0.1, 0.8, 0.05, 0.05), c(0.7, 0.1, 0.15, 0.05), c(0.2, 0.1, 0.1, 0.6), c(0.3, 0.3, 0.3, 0.1))
  cs <- data.table::data.table(peak = paste0("p", 1:4), chrom = "chr1", split = "train", label = c("A", "B", "B", "C"))
  cs[, paste0("p_state", 0:3) := as.data.frame(P)]
  pl <- data.table::data.table(peak = paste0("p", 1:4), p_local_encode = c(0.9, 0.2, 0.5, 0.4))
  m <- membership_tables("semi", cfg, par, cs, NULL, pl)
  o <- m$per_cre
  expect_equal(m$source, "encode")
  expect_equal(o$label_seed_state, c("P1_a", "P2_b", "P2_b", NA))
  expect_equal(o$semi_state_if_local, c("P1_a", "P2_b", "P3_free", "P1_a"))
  expect_equal(o$semi_map_state, c("P1_a", "null", "P3_free", "null"))
  expect_equal(o$membership, c("same as label", "same as label", "changed", "no seed state"))
  expect_equal(o$encode_p_local, pl$p_local_encode)
  expect_equal(o$semi_p_local, 1 - P[, 1])
  s <- m$summary
  expect_equal(names(s), c("subset", "label_encode", "seed_state", "semi_state", "n", "row_pct"))
  a <- s[subset == "all CREs (state if local)" & label_encode == "B"]
  expect_equal(a$n, c(0, 1, 1)); expect_equal(a$row_pct, c(0, 50, 50))
  expect_null(membership_tables("h", list(states = list(label_source = "encode", starts = list(list(name = "x", up = list("AP-1"))))), par, cs, NULL))
})
