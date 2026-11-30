# Monotone (safeguarded) ECM, patience stopping and the start from a fitted labels model (2026-11-25).

test_that("with monotone_eta = 0 the penalized objective never falls, and the stop reason is reported", {
  f <- sim_config(mode = "programs", n_windows = 150, max_iter = 25,
                  extra = list(states = list(shared_nontf_w = TRUE, theta_shrink_sd = 0.05, logw_shrink_sd = 0.5),
                               fit = list(monotone_eta = 0, patience = 1000, max_backtracks = 4)))
  sim_ready(f); o <- run_fit(read_config(f), "primary", 1)
  tr <- data.table::fread(file.path(o, "trace.tsv")); s <- data.table::fread(file.path(o, "summary.tsv"))
  expect_true(all(c("objective", "loglik") %in% names(tr)))
  d <- diff(tr$objective)
  expect_true(all(d >= -1e-9 * abs(tr$objective[-1])))       # monotone (up to rounding)
  expect_true(s$stop_reason %in% c("tol", "patience", "max_iter", "stalled"))
  expect_true(all(c("objective_train", "n_backtracks", "n_block_rejections") %in% names(s)))
})

test_that("patience stops a fit whose objective has stopped improving", {
  f <- sim_config(mode = "programs", n_windows = 150, max_iter = 200,
                  extra = list(fit = list(monotone_eta = 0, patience = 3, patience_tol = 1e-2, tol = 1e-15)))
  sim_ready(f); o <- run_fit(read_config(f), "primary", 1)
  s <- data.table::fread(file.path(o, "summary.tsv"))
  expect_equal(s$stop_reason, "patience")
  expect_lt(s$iterations, 200)
})

test_that("without monotone_eta / patience the original loop runs (stop reason tol or max_iter)", {
  f <- sim_config(mode = "programs", n_windows = 120, max_iter = 4)
  sim_ready(f); o <- run_fit(read_config(f), "primary", 1)
  s <- data.table::fread(file.path(o, "summary.tsv"))
  expect_true(s$stop_reason %in% c("tol", "max_iter"))
  expect_true(all(is.na(data.table::fread(file.path(o, "trace.tsv"))$objective)))
})

test_that("blend_par keeps equal budgets over the budget classes", {
  cls <- c("G1", "G2", "G3", "other_motif", "flank_nomotif"); n <- c(G1 = 100, G2 = 300, G3 = 200, other_motif = 900, flank_nomotif = 5000)
  mk <- function(W, Tf) list(theta = matrix(0, 2, 5), w = W, gamma = c(a = 0), A = matrix(0, 1, 2), T_free = Tf, equal_total = TRUE,
                             P = 2L, n_c = n, ref = 5L, grp_cols = 1:3, shared_nontf_w = TRUE)
  W1 <- rbind(c(1, 1, 1, 2, 1), c(1, 1, 1, 2, 1)); W2 <- rbind(c(3, 0.5, 1, 2, 1), c(0.5, 1, 1.5, 2, 1))
  for (k in 1:2) W2[k, 1:3] <- W2[k, 1:3] * 1200 / sum(n[1:3] * W2[k, 1:3])
  b <- blend_par(mk(W1, 600), mk(W2, 1200), 0.5)
  bud <- drop(b$w[, 1:3] %*% n[1:3]); expect_lt(max(bud) / min(bud) - 1, 1e-10); expect_equal(unname(bud[1]), b$T_free)
  expect_equal(unname(b$w[, 4]), c(2, 2))
})

test_that("init_from_ref: seeded states start from their label's w and theta; budgets equal; shared classes equal", {
  cls <- c("G1", "G2", "G3", "other_motif", "peak_nomotif", "flank_nomotif")
  n <- c(G1 = 400, G2 = 900, G3 = 700, other_motif = 2000, peak_nomotif = 1500, flank_nomotif = 2e4)
  spec <- list(mode = "programs", K = 3L, P = 3L, classes = cls, tf_groups = cls[1:3], ref_class = "flank_nomotif",
               label_groups = c("Promoter", "Enhancer"), equal_total = TRUE, theta_on = TRUE, theta_rho = 0, logw_rho = 0,
               theta_fam_rho = 0, fam_of_class = rep(NA, 6), shared_nontf_w = TRUE,
               starts = list(list(name = "promoter", prior_labels = list("Promoter")), list(name = "enhancer", prior_labels = list("Enhancer"))),
               informative_seeds = 2L, start_fold = 4, start_jitter_sd = 0.3, random_sd = 0.7, start_prior_strength = 3,
               w_min = 1e-4, w_max = 1e4, n = 93, z_scale = "z", sigma2_floor = 1e-6, sigma2_cap = Inf,
               scale_ridge = 1e-3, init_log_s = log(0.01), prior_ridge = 1e-3)
  par <- init_par_v2(spec, n, c("intercept", "openness"), c("intercept", "openness", "label_Promoter"), seed = 1)
  Wr <- rbind(Promoter = c(4, 1, 0.5, 2, 1.5, 1), Enhancer = c(0.5, 2, 1.2, 2, 1.5, 1)); colnames(Wr) <- cls
  for (k in 1:2) Wr[k, 1:3] <- Wr[k, 1:3] * 2000 / sum(n[1:3] * Wr[k, 1:3])
  Tr <- matrix(c(0.02, 0, 0, 0, 0, 0, -0.01, 0.03, 0, 0, 0, 0), 2, 6, byrow = TRUE, dimnames = dimnames(Wr))
  ref <- list(w = Wr, theta = Tr, gamma = c(intercept = -5, openness = 0.3, label_Promoter = 0.2),
              A = matrix(c(-1, 0.4, 0.5), 3, 1, dimnames = list(c("intercept", "openness", "label_Promoter"), "nonnull")))
  p2 <- init_from_ref(par, ref, spec, seed = 1)
  expect_equal(unname(p2$w[1, 1:3] / sum(p2$w[1, 1:3])), unname(Wr["Promoter", 1:3] / sum(Wr["Promoter", 1:3])), tolerance = 1e-10)
  expect_equal(unname(p2$theta[2, ]), unname(Tr["Enhancer", ]))
  bud <- drop(p2$w[, 1:3] %*% n[1:3]); expect_lt(max(bud) / min(bud) - 1, 1e-10)
  expect_equal(unname(p2$w[, "other_motif"]), rep(2, 3)); expect_equal(unname(p2$w[, "flank_nomotif"]), rep(1, 3))
  expect_equal(unname(p2$gamma), c(-5, 0.3))
  expect_equal(unname(p2$A["openness", ]), rep(0.4, 3))
  expect_equal(unname(p2$A["label_Promoter", 1] - p2$A["label_Promoter", 2]), 3 + 3 + 0)   # nudges +3 / -3 kept on top
  expect_error(init_from_ref(par, list(w = Wr[, 1:5], theta = Tr[, 1:5]), spec, 1), "other classes")
})

test_that("q_effects_fast equals q_effects exactly, including floored and capped variances", {
  set.seed(5); P <- 3; C <- 6; nr <- 400; R <- 2000
  S <- cbind(r = sample(R, nr, TRUE), p = sample(P, nr, TRUE), c = sample(C, nr, TRUE), n = rpois(nr, 3) + 1,
             a = rexp(nr), b = rnorm(nr), cc = rexp(nr))
  Xs <- cbind(intercept = 1, x = rnorm(R))
  par <- list(gamma = c(intercept = -1, x = 1.5), w = matrix(exp(rnorm(P * C, 0, 2)), P, C), theta = matrix(rnorm(P * C, 0, 0.1), P, C),
              sigma2_floor = 1e-3, sigma2_cap = 1)
  s <- exp(drop(Xs %*% par$gamma)); v <- s[S[, "r"]] * par$w[cbind(S[, "p"], S[, "c"])]
  expect_true(any(v > 1) && any(v < 1e-3))                  # the test covers capped and floored rows
  expect_equal(q_effects_fast(q_prep(S, P), par, s), q_effects(S, par, Xs), tolerance = 1e-12)
})
