# w bounds in the equal-total-variance branch of cm_w (fix 2026-11-24: in the first v4 fits one TF group reached w = 8e5).
test_that("project_w_bounded keeps w inside [lo, hi] and the budget sum(n w) = T", {
  n <- c(1000, 50, 900, 20); w <- c(1, 2e6, 0.5, 1e-9); Tp <- sum(n * c(1, 3, 0.5, 1))
  p <- project_w_bounded(w, n, Tp, 1e-4, 1e4)
  expect_true(all(p >= 1e-4 & p <= 1e4)); expect_equal(p[2], 1e4); expect_equal(p[4], 1e-4)
  w2 <- c(1, 2, 3, 4); expect_equal(project_w_bounded(w2, n, sum(n * w2), 1e-4, 1e4), w2)          # inside: unchanged
})

test_that("cm_w (equal total variance) cannot push a TF group above w_max", {
  cls <- c("L1", "L2", "L3", "flank_nomotif"); P <- 2
  n_c <- c(L1 = 800, L2 = 5000, L3 = 4000, flank_nomotif = 1e5)
  N <- matrix(rep(n_c, each = P), P, 4); colnames(N) <- cls
  A <- N * 1; A[, "L1"] <- n_c["L1"] * 1e7                            # L1: a few LD-artefact variants want w ~ 1e7
  par <- list(n_c = n_c, ref = 4L, w = matrix(1, P, 4, dimnames = list(NULL, cls)), logw_rho = 0, w_min = 1e-4, w_max = 1e4,
              equal_total = TRUE, T_free = sum(n_c[1:3]))
  out <- par; mx <- numeric(0)
  for (i in 1:30) { out <- cm_w(out, A, N); mx <- c(mx, max(out$w))
    expect_true(all(out$w <= 1e4 * (1 + 1e-9))); expect_true(all(out$w >= 1e-4 * (1 - 1e-9))) }   # every EM step
  expect_equal(unname(out$w[, "L1"]), c(1e4, 1e4))                       # it does reach the bound, and stays there
  expect_true(all(abs(log(out$w[, c("L2", "L3")])) < log(1.5)))         # the other groups stay near their own optimum (w = 1)
  expect_equal(unname(rowSums(sweep(out$w[, 1:3], 2, n_c[1:3], `*`))), rep(out$T_free, P), tolerance = 1e-6)
  expect_equal(unname(out$w[, 4]), c(1, 1))
})

test_that("a short simulated fit with sigma2_cap = 1 runs and reports the new flags", {
  f <- sim_config(mode = "programs", n_windows = 120, max_iter = 4, extra = list(likelihood = list(sigma2_cap = 1)))
  sim_ready(f); o <- run_fit(read_config(f), "primary", 1)
  s <- data.table::fread(file.path(o, "summary.tsv"))
  expect_true(all(c("n_w_at_max", "n_w_at_min", "max_w", "n_cre_local_h2_gt1", "n_cre_opp_sign_pairs") %in% names(s)))
  expect_lte(s$max_w, 1e4)
})
