# Module 6: metrics and baselines.

test_that("single-causal ABF: PP monotone in |z|, and the implied W is recovered", {
  z <- c(0.5, -2, 3.1, 1.2, -4)
  pp <- abf_pp(z, 5.70)
  expect_equal(sum(pp), 1)
  expect_equal(order(-pp), order(-abs(z)))
  expect_equal(unname(implied_abf_W(z, pp)["W"]), 5.70, tolerance = 1e-8)
})

test_that("top-variant agreement counts ties fractionally", {
  pl <- data.table::data.table(peak = c("a", "a", "b", "c"), snp = c("x1", "x2", "y1", "z9"))
  rl <- data.table::data.table(peak = c("a", "b", "c", "d"), snp = c("x1", "y1", "z1", "w1"))
  a <- top_variant_agreement(pl, rl)
  expect_equal(a$per_window[peak == "a"]$top_hit, 0.5)
  expect_equal(a$per_window[peak == "b"]$top_hit, 1)
  expect_equal(a$per_window[peak == "d"]$top_hit_all, 0)         # no lead -> a miss over all windows
  expect_equal(a$top_hit_all, (0.5 + 1 + 0 + 0) / 4)
})

test_that("credible sets, Jaccard, PIP vs PP", {
  expect_equal(credible_set(c(0.1, 0.6, 0.3), 0.85), c(2L, 3L))
  expect_equal(cs_jaccard(c("a", "b"), c("b", "c")), 1 / 3)
  expect_equal(cs_jaccard(character(0), "a"), 0)
  p <- data.table::data.table(peak = "a", snp = letters[1:4], pip = c(0.1, 0.2, 0.3, 0.4))
  r <- data.table::data.table(peak = "a", snp = letters[1:4], PP = c(0.05, 0.25, 0.3, 0.4))
  expect_equal(pip_vs_pp(p, r)$spearman, 1)
})

test_that("harmonize_alleles flips effects to the hg38 ALT allele and drops ambiguous variants", {
  snps <- data.table::data.table(snp = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:A:T"))
  ext <- data.table::data.table(chrom = "chr1", pos = c(100, 200, 300), ref = c("G", "C", "A"), alt = c("A", "T", "T"),
                                effect = c(0.5, -0.2, 1), effect_allele = c("A", "T", "T"))
  h <- harmonize_alleles(ext, snps)
  expect_equal(h[order(pos)]$snp, c("chr1:100:A:G", "chr1:200:C:T"))
  expect_equal(h[order(pos)]$effect_alt, c(-0.5, -0.2))            # effect of A at chr1:100 = -(effect of G)
})

test_that("run_benchmark compares fits and baselines with the simulation truth", {
  cfg <- sim_ready(sim_config(n_windows = 200, max_iter = 15, extra = list(benchmark = list(baselines = c("top_z", "top_z_in_peak", "abf")))))
  run_fit(cfg, "primary", 1, posteriors = TRUE)
  b <- run_benchmark(cfg)
  expect_true(all(c("top_z", "top_z_in_peak", "abf") %in% b$methods$method))
  expect_true(any(grepl("seed1", b$methods$method)))
  expect_true(all(b$methods$top_hit_all >= 0 & b$methods$top_hit_all <= 1))
  expect_gt(b$methods[method == "top_z"]$top_hit_all, 0.2)
})

test_that("an external dataset plugs in through the registry", {
  cfg <- sim_ready(sim_config(n_windows = 80, extra = list(benchmark = list(baselines = "top_z", external = "toy_ext"))))
  d <- readRDS(windows_file(cfg))
  tv <- d$truth$variants[active == TRUE]
  register_external_dataset("toy_ext", function(cfg) data.table::data.table(snp_key = tv$snp, effect = tv$beta + 1e-9, effect_allele = "G"),
                            "toy: the simulated beta itself")
  b <- run_benchmark(cfg)
  expect_equal(b$external$toy_ext$method, "top_z")
  expect_gt(b$external$toy_ext$lead_direction_concordance, 0.6)
})
