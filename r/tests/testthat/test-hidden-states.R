# Hidden states that differ by TF composition, not by size (2026-11-25).
#   1. cm_w keeps EQUAL budgets across states even when one state pushes a w to w_max (the 2026-11-24 fix clipped
#      after the solve and never re-balanced; the v4 hidden seed-2 fit had one state with a 100-250x budget).
#   2. states.shared_nontf_w: non-TF classes get one w for all states, outside the budget.
#   3. prior.tied_covariates: a tied covariate moves CREs between null and non-null only, not between states.
#   4. label-seeded starts (prior_labels), including the reference label that has no one-hot column.

budgets <- function(out, cols) drop(out$w[, cols, drop = FALSE] %*% out$n_c[cols])
cls8 <- c("G1", "G2", "G3", "G4", "G5", "other_motif", "peak_nomotif", "flank_nomotif")
n8 <- c(G1 = 400, G2 = 900, G3 = 700, G4 = 300, G5 = 500, other_motif = 2000, peak_nomotif = 1500, flank_nomotif = 2e4)
make_par <- function(P, shared = FALSE, w_max = 1e4) {
  list(n_c = n8, ref = 8L, grp_cols = 1:5, w = matrix(1, P, 8, dimnames = list(paste0("S", 1:P), cls8)), logw_rho = 0,
       w_min = 1e-4, w_max = w_max, equal_total = TRUE, shared_nontf_w = shared,
       T_free = if (shared) sum(n8[1:5]) else sum(n8[1:7]))
}

test_that("budgets stay equal across states when ONE state pushes a TF group to w_max (the v4 hidden-model bug)", {
  P <- 3; N <- matrix(rep(n8, each = P), P, 8, dimnames = list(NULL, cls8)) * 0.3
  A <- N * 1
  A[2, "G1"] <- N[2, "G1"] * 1e8                       # state 2 alone wants G1 enormous (an LD-artefact state)
  A[3, "G4"] <- N[3, "G4"] * 8                          # state 3: a moderate, real preference
  out <- make_par(P)
  for (i in 1:20) {
    out <- cm_w(out, A, N)
    b <- budgets(out, 1:7)
    expect_lt(max(b) / min(b) - 1, 1e-8)                # equal budgets at every EM step
    expect_true(all(out$w <= 1e4 * (1 + 1e-9) & out$w >= 1e-4 * (1 - 1e-9)))
  }
  expect_equal(unname(out$w[2, "G1"]), 1e4)            # the bound is reached ...
  expect_equal(unname(b[1]), unname(out$T_free), tolerance = 1e-8)   # ... and every state still has budget T
  expect_true(out$w[3, "G4"] > out$w[3, "G2"])          # the moderate preference survives
  expect_equal(unname(out$w[, "flank_nomotif"]), rep(1, P))
})

test_that("the bug case: budgets were unequal with the 2026-11-24 rule (pre-clip, then no rebalancing)", {
  # direct check of the old two-step rule on a row that clips differently from the others
  W <- rbind(c(1, 1, 1), c(5e5, 1, 1)); n <- c(100, 100, 100)
  Wc <- pmin(pmax(W, 1e-4), 1e4); Tp <- mean(drop(Wc %*% n))
  old <- t(apply(Wc, 1, project_w_bounded, n = n, Tp = Tp, lo = 1e-4, hi = 1e4))
  b <- drop(old %*% n); expect_gt(max(b) / min(b), 10)  # the old rule leaves the budgets far apart
})

test_that("shared_nontf_w: non-TF classes are one w for all states; states differ only over TF groups", {
  P <- 3; N <- matrix(rep(n8, each = P), P, 8, dimnames = list(NULL, cls8)) * 0.3
  A <- N * 1
  A[2, c("other_motif", "peak_nomotif")] <- N[2, c("other_motif", "peak_nomotif")] * 4000   # the v4 "everything big" state
  A[1, "G2"] <- N[1, "G2"] * 5
  out <- make_par(P, shared = TRUE)
  for (i in 1:15) out <- cm_w(out, A, N)
  expect_equal(length(unique(round(out$w[, "other_motif"], 10))), 1)
  expect_equal(length(unique(round(out$w[, "peak_nomotif"], 10))), 1)
  b <- budgets(out, 1:5); expect_lt(max(b) / min(b) - 1, 1e-8)
  # the shared value is the pooled estimate: sum A / sum N over states
  expect_equal(unname(out$w[1, "other_motif"]), sum(A[, "other_motif"]) / sum(N[, "other_motif"]), tolerance = 1e-8)
  expect_true(out$w[1, "G2"] > out$w[2, "G2"])          # state 1 keeps its TF preference
})

test_that("without any bound reached, the solve gives equal budgets and the states' own preferences", {
  P <- 2; N <- matrix(rep(n8, each = P), P, 8, dimnames = list(NULL, cls8)) * 0.3
  A <- N * 1; A[1, "G3"] <- N[1, "G3"] * 3; A[2, "G5"] <- N[2, "G5"] * 3
  out <- make_par(P)
  for (i in 1:10) out <- cm_w(out, A, N)
  b <- budgets(out, 1:7); expect_lt(max(b) / min(b) - 1, 1e-8)
  expect_true(out$w[1, "G3"] > out$w[2, "G3"]); expect_true(out$w[2, "G5"] > out$w[1, "G5"])
  expect_true(all(out$w < 1e4 & out$w > 1e-4))
})

test_that("tied prior covariates have one coefficient for every non-null state; untied fit is unchanged", {
  set.seed(3); n <- 600
  X <- cbind(intercept = 1, openness = rnorm(n), label_P = rbinom(n, 1, 0.3))
  G <- t(apply(cbind(0, 0.8 * X[, "openness"], 2 * X[, "label_P"], -1), 1, function(v) exp(v) / sum(exp(v))))
  A0 <- matrix(0, 3, 3, dimnames = list(colnames(X), paste0("k", 1:3)))
  At <- fit_state_prior(X, G, A0, 1e-3, tied = 2L)
  expect_equal(length(unique(round(At["openness", ], 10))), 1)       # tied: same for all non-null states
  expect_false(length(unique(round(At["label_P", ], 6))) == 1)      # labels stay free
  Au <- fit_state_prior(X, G, A0, 1e-3)                            # default path = the v1 function
  expect_false(length(unique(round(Au["openness", ], 6))) == 1)
})

test_that("label-seeded starts nudge state k toward its label, including the reference label (no column)", {
  spec <- list(mode = "programs", K = 3L, P = 3L, classes = cls8, tf_groups = cls8[1:5], ref_class = "flank_nomotif",
               label_groups = c("Promoter", "Enhancer", "CTCF_bound"), equal_total = TRUE, theta_on = TRUE, theta_rho = 0,
               logw_rho = 0, theta_fam_rho = 0, fam_of_class = rep(NA, 8), shared_nontf_w = TRUE,
               starts = list(list(name = "promoter", prior_labels = list("Promoter")),
                             list(name = "enhancer", prior_labels = list("Enhancer"))),     # Enhancer = reference
               informative_seeds = 2L, start_fold = 4, start_jitter_sd = 0.3, random_sd = 0.7, start_prior_strength = 3,
               w_min = 1e-4, w_max = 1e4, n = 93, z_scale = "correlation", sigma2_floor = 1e-6, sigma2_cap = Inf,
               scale_ridge = 1e-3, init_log_s = log(0.01), prior_ridge = 1e-3)
  pn <- c("intercept", "label_Promoter", "label_CTCF_bound")
  par <- init_par_v2(spec, n8, c("intercept"), pn, seed = 1)
  expect_equal(unname(par$A["label_Promoter", 1]), 3)
  expect_equal(unname(par$A["label_Promoter", 2]), -3); expect_equal(unname(par$A["label_CTCF_bound", 2]), -3)
  expect_gt(par$A["intercept", 2], par$A["intercept", 3])           # reference label favoured through the intercept
  expect_equal(unname(par$w[, "other_motif"]), rep(1, 3))           # shared classes start equal
  b <- drop(par$w[, 1:5] %*% n8[1:5]); expect_lt(max(b) / min(b) - 1, 1e-10)
})

test_that("a short simulated programs fit with the new settings runs and reports the tier alarm", {
  f <- sim_config(mode = "programs", n_windows = 120, max_iter = 4,
                  extra = list(likelihood = list(sigma2_cap = 1),
                               states = list(shared_nontf_w = TRUE, theta_shrink_sd = 0.05, logw_shrink_sd = 0.5),
                               prior = list(tied_covariates = list("openness"))))
  sim_ready(f); o <- run_fit(read_config(f), "primary", 1)
  s <- data.table::fread(file.path(o, "summary.tsv"))
  expect_true(all(c("tier_budget_ratio", "tier_max_rho_openness", "tier_max_rho_max_abs_z", "tier_max_rho_local_h2") %in% names(s)))
  expect_lt(s$tier_budget_ratio, 1.001)
})

test_that("cm_w (equal budgets) never lowers its own objective, also when states disagree about the total (T search fix)", {
  # The objective over the shared budget T can have several peaks; the 2026-11-25 T search could return a T worse than
  # the current one (chr22 kosoy replay: -6,000 log-likelihood units in one update). Property test on random problems.
  qw <- function(old, W, A, N) {                       # what cm_w maximizes, with the across-row means of the OLD weights
    fr <- setdiff(which(old$n_c > 0), old$ref); m <- colMeans(log(old$w))[fr]; lw <- log(W[, fr, drop = FALSE])
    sum(-0.5 * N[, fr] * lw - 0.5 * pmax(A[, fr], 0) / W[, fr, drop = FALSE]) - 0.5 * old$logw_rho * sum(sweep(lw, 2, m)^2)
  }
  set.seed(42); worst <- 0
  for (case in 1:40) {
    G <- 20; cls <- c(paste0("G", 1:G), "other_motif", "peak_nomotif", "flank_nomotif"); C <- length(cls); P <- 4
    n_c <- setNames(c(round(exp(runif(G, log(30), log(3000)))), 4000, 2500, 3e4), cls)
    mass <- runif(P, 0.1, 0.5); scale_row <- c(0.1, 1, 5, 20)[sample(4)]          # rows want very different totals
    N <- outer(mass, n_c); A <- N * outer(scale_row, exp(rnorm(C, 0, 1))); colnames(N) <- colnames(A) <- cls
    shared <- case %% 2 == 0; rho <- c(0, 4)[1 + (case %% 3 == 0)]
    W <- matrix(exp(rnorm(P * C, 0, 0.5)), P, C, dimnames = list(NULL, cls)); W[, C] <- 1
    fr <- 1:(C - 1); cons <- if (shared) 1:G else fr; if (shared) W[, (G + 1):(G + 2)] <- 1
    Tn <- sum(n_c[cons]); for (k in 1:P) W[k, cons] <- W[k, cons] * Tn / sum(n_c[cons] * W[k, cons])
    par <- list(n_c = n_c, ref = C, grp_cols = 1:G, w = W, logw_rho = rho, w_min = 1e-4, w_max = 1e4, equal_total = TRUE,
                shared_nontf_w = shared, T_free = Tn)
    for (step in 1:3) {
      new <- cm_w(par, A, N); d <- qw(par, new$w, A, N) - qw(par, par$w, A, N)
      worst <- min(worst, d / abs(qw(par, par$w, A, N)))
      expect_gte(d, -1e-8 * abs(qw(par, par$w, A, N)))
      b <- drop(new$w[, cons] %*% n_c[cons]); expect_lt(max(b) / min(b) - 1, 1e-8)
      par <- new
    }
  }
  expect_gte(worst, -1e-8)
})

test_that("regression: the real chr22 kosoy weight update that lost ~5,000 log-likelihood units no longer does", {
  # fixtures/cmw_tsearch_case.rds: the exact cm_w input from the chr22 kosoy fit (replay from the start, iteration 1,
  # first CM cycle; captured by output/dev/capture_cmw_case.R). The pre-fix T search moved T 6.0e5 -> 1.8e6 and changed
  # the objective by -5,356; the fixed one keeps T and improves it (+116). The random property test above did not
  # trigger this case, so this fixture is the real check.
  fx <- readRDS(test_path("fixtures", "cmw_tsearch_case.rds"))
  qw <- function(old, W, A, N) { fr <- setdiff(which(old$n_c > 0), old$ref); m <- colMeans(log(old$w))[fr]; lw <- log(W[, fr, drop = FALSE])
    sum(-0.5 * N[, fr] * lw - 0.5 * pmax(A[, fr], 0) / W[, fr, drop = FALSE]) - 0.5 * old$logw_rho * sum(sweep(lw, 2, m)^2) }
  new <- cm_w(fx$par, fx$Amat, fx$N)
  d <- qw(fx$par, new$w, fx$Amat, fx$N) - qw(fx$par, fx$par$w, fx$Amat, fx$N)
  expect_gt(d, 0)
  expect_lt(new$T_free / fx$par$T_free, 1.5)          # no jump of T
})

test_that("state-size diagnostics: share, support and nearest-state distance (next-steps 1.4a-3 step A)", {
  # 3 states over 4 TF groups (+ reference and one non-TF class). States 1 and 2 are near copies; state 3 is distinct.
  par <- list(P = 3L, ref = 1L, grp_cols = 3:6, n_c = c(100, 50, 10, 10, 10, 10), state_names = c("P1", "P2", "P3"),
              w = rbind(c(1, 2, 4, 1, 1, 1), c(1, 2, 4.04, 1, 1, 1), c(1, 2, 1, 4, 1, 1)))
  rownames(par$w) <- par$state_names
  # 6 CREs: column 1 = null, then the 3 states; CREs 1-3 informative
  G <- rbind(c(0.5, 0.5, 0, 0), c(0, 1, 0, 0), c(0, 0, 0, 1), c(0, 0.5, 0.5, 0), c(1, 0, 0, 0), c(0, 0, 1, 0))
  inf <- c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
  sz <- state_size_table(par, G, inf)
  expect_equal(sz$mass, c(2, 1.5, 1))
  expect_equal(sum(sz$share), 1)
  expect_equal(sz$support, c(1.5, 0, 1))
  expect_identical(sz$nearest[1:2], c("P2", "P1"))
  expect_lt(sz$nearest_logw_rms[1], 0.01)                          # near copies
  expect_gt(sz$nearest_logw_rms[3], 0.5)                           # distinct
  expect_error(state_size_table(par, G[, 1:3], inf), "does not match")
  lim <- size_alarm_limits(NULL)
  expect_equal(unlist(lim), c(min_share = 0.01, max_share = 0.8, min_support = 100, min_nearest_rms = 0.1))
  expect_equal(size_alarm_limits(list(max_share = 0.9))$max_share, 0.9)
})
