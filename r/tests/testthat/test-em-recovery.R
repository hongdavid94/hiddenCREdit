# Module 5: the engines recover known effects on simulated windows.

test_that("Gaussian EM (states none) recovers the strong TF group, its direction and the active CREs", {
  cfg <- sim_ready(sim_config(mode = "none", n_windows = 400, max_iter = 60))
  out <- run_fit(cfg, "primary", 1, posteriors = TRUE, cores = 1)
  w <- data.table::fread(file.path(out, "w.tsv")); th <- data.table::fread(file.path(out, "theta.tsv"))
  wv <- setNames(w$w, w$class)
  expect_gt(wv[["TG_A"]], 5 * wv[["flank_nomotif"]])               # truth 25
  expect_gt(wv[["TG_A"]], wv[["TG_B"]])                           # truth 25 vs 5
  expect_gt(th[tf_group == "TG_A"]$theta, 0.02)                       # truth 0.06
  expect_lt(abs(th[tf_group == "TG_B"]$theta), th[tf_group == "TG_A"]$theta)   # truth 0
  d <- readRDS(windows_file(cfg))
  cs <- data.table::fread(file.path(out, "cre_states.tsv.gz"))
  act <- d$truth$active[match(cs$peak, d$cre$peak)]
  expect_gt(auc(1 - cs$p_state0, act), 0.8)
  g <- data.table::fread(file.path(out, "gamma.tsv"))
  expect_gt(g[covariate == "openness"]$gamma, 0)                     # truth 0.5: more open, bigger effects
  s <- data.table::fread(file.path(out, "summary.tsv"))
  ll0 <- sum(vapply(d$wins[d$cre$chrom %in% c("chr8", "chr9")], function(w) {
    ch <- chol(w$R); -0.5 * (length(w$z) * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(backsolve(ch, w$z, transpose = TRUE)^2)) }, 0))
  expect_gt(s$loglik_test_z, ll0)                                    # beats "no local genetic control anywhere"
})

test_that("labels mode (ridge) and programs mode (equal total variance) run and keep their constraints", {
  f <- sim_config(mode = "labels", n_windows = 300, max_iter = 25,
                  extra = list(states = list(theta_shrink_sd = 0.05, logw_shrink_sd = 0.5)))
  cfg <- sim_ready(f)
  out <- run_fit(cfg, "primary", 1)
  w <- data.table::fread(file.path(out, "w.tsv"))
  expect_equal(sort(unique(w$state)), sort(c("Promoter", "Enhancer", "CTCF_bound", "Other_open", "Unlabeled")))
  expect_true(all(w[class == "flank_nomotif"]$w == 1))
  expect_true(all(w[class == "TG_A"]$w > w[class == "flank_nomotif"]$w))

  cfg2 <- sim_ready(sim_config(mode = "programs", n_windows = 300, max_iter = 25, extra = list(states = list(K = 2))))
  out2 <- run_fit(cfg2, "primary", 1)
  w2 <- data.table::fread(file.path(out2, "w.tsv"))
  tot <- w2[class != "flank_nomotif", list(T = sum(w * n_train_variants)), by = state]
  expect_equal(nrow(tot), 2)
  expect_lt(abs(diff(tot$T)) / mean(tot$T), 1e-4)                    # sum_c n_c w[k, c] equal across programs
  st <- data.table::fread(file.path(out2, "scale_tier.tsv"))
  expect_false(any(st$flag_scale_tier & abs(log(st$ratio_design)) > log(2)))
})

test_that("SuSiE-RSS engine finds the causal variant in strong windows", {
  skip_if_not_installed("susieR")
  cfg <- sim_ready(sim_config(engine = "susie_rss", n_windows = 200))
  out <- run_fit(cfg, "primary", 1)
  po <- data.table::fread(file.path(out, "snp_posteriors.tsv.gz"))
  d <- readRDS(windows_file(cfg))
  tv <- d$truth$variants[active == TRUE]
  strong <- tv[, list(top = snp[which.max(abs(beta))], maxz = max(abs(z))), by = peak][maxz > 5]
  lead <- po[, list(lead = snp[which.max(pip)]), by = peak]
  m <- merge(strong, lead, by = "peak")
  expect_gt(nrow(m), 10)
  expect_gt(mean(m$top == m$lead), 0.4)                              # chance is about 1 / 12
})
