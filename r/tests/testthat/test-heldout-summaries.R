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
