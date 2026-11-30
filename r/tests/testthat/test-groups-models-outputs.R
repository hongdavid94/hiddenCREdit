# TF groups are data-driven; the three default models (hidden, encode, kosoy) run side by side; the module-6 output
# tables have a fixed schema.

EFFECTS_COLS <- c("model", "state", "state_type", "tf_group", "class_type", "is_reference_class", "n_snps_soft", "n_snps_train",
                  "w", "sigma2_at_median_s", "median_s_cre", "theta", "theta_se_complete", "theta_lo_complete",
                  "theta_hi_complete", "theta_sign", "theta_signif_complete", "theta_se_method")
HIDDEN_COLS <- c("model", "state", "state_name", "n_cre_soft", "n_cre_hard", "mean_s_cre", "mean_openness",
                 "mean_log10_abs_dist_tss", "median_abs_dist_tss_hard", "mean_in_peak_snp_share", "top_tf_groups_w", "top_tf_groups_theta")
CONF_COLS <- c("model", "label_source", "subset", "state", "state_name", "label", "n", "row_prop", "col_prop")
AGREE_COLS <- c("model", "label_source", "subset", "n_cre", "n_states", "n_labels", "adjusted_rand_index", "normalized_mutual_information")
snp_peak_cols <- function(models) snp_peak_columns(models)

for (G in c(3, 7)) test_that(sprintf("three models end to end with %d TF groups; output schemas", G), {
  f <- sim_models_config(n_groups = G, n_windows = 160, max_iter = 6, K = 2)
  cfgs <- run_models(f, steps = c("windows", "fit", "outputs"))
  expect_equal(names(cfgs), c("hidden", "encode", "kosoy"))
  d <- readRDS(windows_file(cfgs[[1]]))
  expect_equal(length(d$tf_groups), G)
  od <- file.path(cfgs[[1]]$paths$table, cfgs[[1]]$run_name)
  eff <- data.table::fread(file.path(od, "effects_by_state_tfgroup.tsv"))
  expect_equal(names(eff), EFFECTS_COLS)
  expect_equal(unique(eff$model), c("hidden", "encode", "kosoy"))
  expect_setequal(unique(eff[class_type == "tf_group"]$tf_group), d$tf_groups)
  # every model: (null + non-null states) x (G TF groups + 3 non-motif classes)
  ns <- c(hidden = 2, encode = 5, kosoy = 4)
  for (m in names(ns)) expect_equal(nrow(eff[model == m]), (ns[[m]] + 1) * (G + 3))
  expect_true(all(eff[state == "null"]$w == 0))
  expect_true(all(eff[is_reference_class == TRUE & state != "null"]$w == 1))
  expect_true(all(is.na(eff[class_type == "non_motif"]$theta)))
  hs <- data.table::fread(file.path(od, "hidden_state_summary.tsv")); expect_equal(names(hs), HIDDEN_COLS); expect_equal(nrow(hs), 3)
  cf <- data.table::fread(file.path(od, "hidden_state_label_confusion.tsv")); expect_equal(names(cf), CONF_COLS)
  expect_setequal(unique(cf$label_source), c("encode", "kosoy"))
  expect_equal(sum(cf[label_source == "encode" & subset == "all"]$n), nrow(d$cre))
  ag <- data.table::fread(file.path(od, "hidden_state_label_agreement.tsv")); expect_equal(names(ag), AGREE_COLS)
  sp <- data.table::fread(file.path(od, "snp_peak_table.tsv.gz"))
  expect_equal(names(sp), snp_peak_cols(c("hidden", "encode", "kosoy")))
  expect_equal(nrow(sp), sum(vapply(d$wins, function(w) length(w$z), 0)))        # one row per (SNP, peak)
  expect_true(all(sp$snp_type %in% c("in_motif_in_peak", "in_motif_outside_peak", "no_motif_in_peak", "no_motif_outside_peak")))
  expect_true(all(grepl("^chr[0-9XY]+:[0-9]+-[0-9]+$", sp$peak_region)))
  expect_true(all(abs(sp$dist_to_peak_centre) <= 2000))
  expect_true(all(sp$tf_group %in% c(d$tf_groups, "other_motif", "none")))
  expect_false(anyNA(sp$beta_encode)); expect_true(all(sp$sd_beta_hidden >= 0))
  expect_equal(utils::tail(names(sp), 2), c("caqtl_z", "kosoy_finemap_pp"))
  expect_equal(sp$beta_marginal, sp$caqtl_z / sqrt(93 - 2 + sp$caqtl_z^2), tolerance = 1e-9)
  if (requireNamespace("susieR", quietly = TRUE)) expect_false(anyNA(sp$pip_finemap))
  expect_setequal(unique(sp$label_kosoy), c("Promoter", "Intron", "Other_genic", "Distal_intergenic"))
})

test_that("one half-width everywhere: windows and the SNP-peak table follow window.half_bp", {
  f <- sim_models_config(n_windows = 80, max_iter = 3, half_bp = 800)
  cfgs <- run_models(f, steps = c("windows", "fit", "outputs"))
  d <- readRDS(windows_file(cfgs[[1]]))
  expect_true(all(abs(unlist(lapply(d$wins, `[[`, "offset"))) <= 800))
  sp <- data.table::fread(file.path(cfgs[[1]]$paths$table, cfgs[[1]]$run_name, "snp_peak_table.tsv.gz"))
  expect_true(all(abs(sp$dist_to_peak_centre) <= 800))
})

test_that("hits_map: best mapped hit by p, unmapped motifs are other_motif, any number of TF groups", {
  hits <- data.table::data.table(snp_key = c("s1", "s1", "s2", "s3", "s3", "s4"), motif_id = c("m1", "m2", "m9", "m3", "m4", "m5"),
                                 delta = c(1, -2, 3, 0.5, 0.7, 1), p = c(1e-6, 1e-7, 1e-6, 2e-6, 2e-6, 1e-4),
                                 hit_1e5 = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
  map <- data.table::data.table(motif_id = c("m1", "m2", "m3", "m4", "m5"), tf_group = c("Alpha", "Beta", "Zeta", "Gamma", "Alpha"))
  a <- hits_map_snp_table(hits, map, "1e5")
  data.table::setkey(a, snp_key)
  expect_equal(a["s1"]$mclass, "Beta")                 # smallest p wins
  expect_equal(a["s1"]$mdelta, -2)
  expect_equal(a["s2"]$mclass, "other_motif")          # m9 not in the map
  expect_equal(a["s3"]$mclass, "Gamma")                # tie on p: TF-group name
  expect_false("s4" %in% a$snp_key)                    # no hit at 1e-5
  # the same rule through the registered implementation and config paths
  dir <- tempfile("hm_"); dir.create(dir)
  data.table::fwrite(hits, file.path(dir, "hits.tsv"), sep = "\t"); data.table::fwrite(map, file.path(dir, "map.tsv"), sep = "\t")
  f <- file.path(dir, "c.yaml")
  yaml::write_yaml(list(name = "hm", paths = list(root = dir, motif_hits = "hits.tsv", motif_group_map = "map.tsv"),
                        motif = list(method = "hits_map", cutoff = "1e5")), f)
  cfg <- read_config(f); impl <- get_module("motif", "hits_map")
  expect_equal(impl$tf_groups(cfg), c("Alpha", "Beta", "Zeta", "Gamma"))
  expect_equal(nrow(impl$snp_table(cfg)), 3)
  expect_null(impl$peak_sites(cfg, "Alpha"))
})

test_that("label sources are pluggable: a table plus a collapse map; unmapped labels can stop the run", {
  dir <- tempfile("ls_"); dir.create(dir)
  data.table::fwrite(data.table::data.table(PeakID = c("P1", "P2", "P3"), annot = c("Promoter", "Intron", "Exon")), file.path(dir, "lab.csv"))
  f <- file.path(dir, "c.yaml")
  yaml::write_yaml(list(name = "ls", paths = list(root = dir, mylabels = "lab.csv"),
                        label_sources = list(mine = list(table = "mylabels", id_column = "PeakID", column = "annot",
                                                         collapse = list(Promoter = "Prom", Intron = "Body"), groups = c("Prom", "Body", "Other"),
                                                         ref = "Other", unmapped = "Other", missing = "Other")),
                        states = list(mode = "labels", label_source = "mine")), f)
  cfg <- read_config(f)
  lab <- get_module("labels", "mine")
  expect_equal(lab$assign(data.frame(peak = c("P1", "P2", "P3", "P9"))), c("Prom", "Body", "Other", "Other"))
  expect_equal(lab$raw(data.frame(peak = "P3")), "Exon")
  k <- get_module("labels", "kosoy")                   # default Kosoy source: unmapped -> error
  expect_equal(k$groups, c("Promoter", "Intron", "Other_genic", "Distal_intergenic"))
})

test_that("cluster agreement: ARI and NMI are 1 for identical partitions (up to relabelling) and ~0 for independent ones", {
  a <- rep(1:3, each = 50)
  expect_equal(unname(cluster_agreement(a, c("x", "y", "z")[a])), c(1, 1))
  set.seed(1); r <- cluster_agreement(sample(1:3, 3000, TRUE), sample(1:4, 3000, TRUE))
  expect_lt(abs(r[["ari"]]), 0.02); expect_lt(r[["nmi"]], 0.02)
})

test_that("SNP-peak table: explicit column order (effects block, finemap, marginal, z, Kosoy PP last)", {
  expect_equal(snp_peak_columns(), c(
    "snp_id", "peak_id", "peak_region", "snp_key", "dist_to_peak_centre", "snp_type", "tf_group", "motif_id", "delta",
    "state_hidden", "p_state_hidden", "label_encode", "label_kosoy",
    "beta_hidden", "sd_beta_hidden", "beta_encode", "sd_beta_encode", "beta_kosoy", "sd_beta_kosoy",
    "beta_finemap", "sd_beta_finemap", "pip_finemap", "beta_marginal",
    "p_local_hidden", "p_local_encode", "p_local_kosoy", "caqtl_z", "kosoy_finemap_pp"))
})

test_that("one unit: for a single-SNP window without prior pull, beta_finemap ~ beta_marginal ~ our beta (correlation scale)", {
  n <- 93
  for (z in c(3, 6, 10)) {
    r <- z / sqrt(n - 2 + z^2)                                        # beta_marginal
    w <- list(peak = "P", chrom = "chr1", snp = "chr1:1:A:G", z = z, R = matrix(1), cls = "flank_nomotif", delta = 0)
    # our engine on the correlation scale (z* = sqrt(n) r), with a very wide prior: posterior mean -> r
    po <- state_loglik_post(list(z = sqrt(n) * r, R = matrix(1)), m = 0, d = 1e6, n = n)
    expect_equal(po$mu, r, tolerance = 1e-4)
    if (z < 6 || !requireNamespace("susieR", quietly = TRUE)) next  # weak z: SuSiE's estimated prior shrinks visibly
    fs <- fit_susie_window(w, n = n, L = 1)$snp
    expect_equal(fs$pip, 1, tolerance = 0.05)
    expect_equal(fs$post_mean_beta, r, tolerance = 0.06)            # SuSiE: within its (estimated) prior shrinkage
    expect_lt(fs$post_mean_beta, r + 1e-9)
  }
})
