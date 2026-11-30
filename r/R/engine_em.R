# ==========================================================================================================
# engine_em.R -- MODULE 5, engine "gaussian_em": model.v1, the caQTL EM model (Gaussian engine; monotone ECM).
# Source: investigation/20261123_train-model/R/em_functions_v2.R (written 2026-11-23 for next-steps sections 1.3 and
# 1.4). Copied with these structural changes only: build_design moved to module_cre.R; the label groups are a
# parameter (spec$label_groups, from the label source) instead of the global LABEL_GROUPS; library() calls removed
# (package imports). Formulas, defaults and the order of the M-step are unchanged. "[v2]" marks the changes from the
# original 2026-11 engine (removed 2026-11-30; history in project_mini/project-description/20261130_log_what-we-tried.md).
#
# DATA per CRE window r (script/01_build_windows.R): z (J caQTL z for ALT), R (J x J LD, already shrunk by lambda),
#   cls (variant class), delta (motif score ALT - REF of the assigned unit; 0 for non-motif classes),
#   CRE table: label (the model's label source), openness, resid_sd, J, in_peak_share, n_motif_sites.
#
# MODEL
#   state       Z_r = 0 (no local genetic control) or a non-null state.
#               [v2] states = labels   (Option 1): the non-null state's parameters are those of the CRE's OBSERVED
#                                       label l_r (5 ENCODE groups); only null vs non-null is hidden.
#                                       P(Z_r != 0) = logistic(x_prior_r' a).
#                    states = programs (Option 3): K hidden programs; P(Z_r = k) = softmax_k(x_prior_r' a_k), a_0 = 0;
#                                       x_prior may hold the label one-hot (semi-supervised).
#                    states = none      : one non-null state (K = 1, no labels): the baseline.
#               In code, p = the "parameter row" of a non-null state: l_r (labels) or k (programs).
#   effects     beta_rj | non-null, row p ~ N( theta[p, c_j] * delta_j ,  sigma2_rj )        (beta = 0 if Z_r = 0)
#               [v2] sigma2_rj = s_r * w[p, c_j],   log s_r = gamma' x_scale_r
#                    s_r carries the CRE's overall effect scale (openness, residual SD, J, in-peak share);
#                    w[p, c] is a RELATIVE weight with w[p, ref_class] = 1 (ref_class = flank_nomotif), so states
#                    can only differ in composition (which classes carry effects), never in overall scale.
#                    (v1: sigma2[k, c] free per program -> the programs became small / medium / large tiers.)
#               [v2] programs: equal-total-variance constraint  sum_c n_c w[k, c] = T  for every k  (n_c = training
#                    variant count of class c; T shared and estimated), so no program can have more total prior
#                    variance than another (no "large-effect program").
#   z-scores    z_r | beta_r ~ N( sqrt(n) R_r beta_r , R_r )                                   (RSS likelihood, as v1)
#   integrated  z_r | row p  ~ N( sqrt(n) R m_p , R + n R D_p R ),  m_p = theta[p, c] * delta, D_p = diag(sigma2_r.)
#   [v2] z scale (likelihood.z_scale = correlation): z is replaced by z* = sqrt(n) * r, r = z / sqrt(n - 2 + z^2)
#        (the marginal genotype-phenotype correlation implied by z with n - 2 df). What changes:
#          - the data vector is z* (|z*| < sqrt(n) = 9.6); the likelihood formula is unchanged:
#            z* ~ N(sqrt(n) R b, R) is the RSS likelihood of correlations, r ~ N(R b, R / n);
#          - beta (b) is then a correlation-scale (standardized) joint effect, bounded by 1 for a single causal variant,
#            so a z of 15-19 no longer implies beta of 2 (the "small-effect" RSS approximation broke there, spec 9.1);
#          - the variance R / n is still the small-effect one (it ignores the (1 - rho^2) shrinkage of strong effects);
#          - log-likelihoods are on the z* scale; held-out log-likelihoods are ALSO reported on the z scale by adding
#            the log-Jacobian sum_j log dz*_j/dz_j = sum_j [0.5 log n + log(n - 2) - 1.5 log(n - 2 + z_j^2)],
#            so z-scale and correlation-scale fits can be compared on held-out data (loglik_z columns).
# EM (ECM). E-step per CRE: state posteriors g_rp and, per state, posterior N(mu, V) of beta (v1 math unchanged):
#   V = (n R + D^-1)^-1, mu = V (sqrt(n) z + D^-1 m). Sufficient statistics are kept per (CRE r, row p, class c):
#     n = g * #variants, a = g * sum E[b^2], b = g * sum delta E[b], cc = g * sum delta^2
#   [v2] they are kept per CRE (not pooled as in v1) because s_r differs between CREs; the expected complete-data
#   log-likelihood of the effect prior is then exact for any (theta, w, gamma):
#     Q = sum_{r,p,c} [ -0.5 n (log s_r + log w_pc) - 0.5 (a - 2 theta_pc b + theta_pc^2 cc) / (s_r w_pc) ]
#   M-step = conditional maximizations of Q, repeated cm_cycles times per E-step, then the state prior:
#     theta  theta_pc = sum b/s_r / sum cc/s_r                              (weighted regression of E[b] on delta)
#            labels + theta_shrink_sd: ridge toward a shared theta_bar_c (prior SD = theta_shrink_sd)
#            + theta_family_sd [added 2026-11-24]: TFClass-family pooling. Within every state row p,
#              theta_pc ~ N(theta_fam[p, f(c)], theta_family_sd^2), with f(c) the TFClass family of TF group c (map
#              states.theta_family_map: tf_group, family) and theta_fam[p, f] = mean of theta_pc over the groups of f
#              (its MAP under a flat prior). Groups alone in their family, or not in the map, are not pooled.
#              Both ridges together: theta_pc = (B/w + rho tbar_c + rf tfam_pf) / (C/w + rho + rf), iterated.
#     w      unconstrained: w_pc = A_pc / N_pc with A_pc = sum (a - 2 theta b + theta^2 cc)/s_r, N_pc = sum n
#            labels + logw_shrink_sd: ridge on log w toward a shared log w_bar_c (1-D root per cell)
#            programs: equal total variance -> per program w_p = T * softmax(eta_p) / n_c over the free classes,
#            BFGS in eta for each program, 1-D search over the shared T
#     gamma  Newton steps on sum_r [ -0.5 M_r log s_r - 0.5 E_r / s_r ] (concave; a Gamma GLM with log link):
#            M_r = sum n (non-null mass x J), E_r = sum (a - 2 theta b + theta^2 cc) / w
#     prior  softmax regression of the state posteriors on x_prior (v1 fit_state_prior, unchanged)
#   The trace is the observed-data log-likelihood (unpenalized); with ridge terms on, EM maximizes the penalized one.
# ==========================================================================================================

# ------------------------------------------------------------------------------------------------- z scale [v2]
z_to_corr    <- function(z, n) sqrt(n) * z / sqrt(n - 2 + z^2)
log_jac_corr <- function(z, n) 0.5 * log(n) + log(n - 2) - 1.5 * log(n - 2 + z^2)

gauss_ll <- function(x, mu, S) {
  ch <- chol(S); J <- length(x)
  -0.5 * (J * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(backsolve(ch, x - mu, transpose = TRUE)^2))
}

# ------------------------------------------------------------------------------------------------- spec [v2]
# make_spec: everything the engine needs from a config + the window file.
#' @rdname em_v2
#' @export
make_spec <- function(cfg, d, label_groups = LABEL_GROUPS) {
  st <- cfg$states; mode <- st$mode
  K <- if (mode == "programs") as.integer(st$K) else 1L
  list(mode = mode, K = K, P = if (mode == "labels") length(label_groups) else K, label_groups = label_groups,
       classes = d$classes, tf_groups = d$tf_groups, ref_class = st$ref_class,
       equal_total = isTRUE(st$equal_total_variance),        # "auto" was resolved by read_config (programs: on)
       theta_on = isTRUE(st$theta_on),
       theta_rho = 1 / num_or_inf(st$theta_shrink_sd)^2, logw_rho = 1 / num_or_inf(st$logw_shrink_sd)^2,
       theta_fam_rho = 1 / num_or_inf(st$theta_family_sd %||% "none")^2,
       fam_of_class = family_of_class(st$theta_family_map %||% "none", d$classes, d$tf_groups),
       starts = st$starts, informative_seeds = as.integer(st$informative_seeds), start_fold = st$start_fold,
       start_jitter_sd = st$start_jitter_sd, random_sd = st$random_sd, w_min = st$w_min, w_max = st$w_max,
       # [added 2026-11-25] states differ by TF composition only (see cm_w); label-seeded starts; tied prior covariates
       shared_nontf_w = isTRUE(st$shared_nontf_w),
       start_prior_strength = as.numeric(st$start_prior_strength %||% 1),
       prior_tied = as.character(unlist(cfg$prior$tied_covariates %||% character(0))),
       # [added 2026-11-25, later] start from a fitted model of the same run / split (e.g. encode); monotone EM; patience
       init_from = st$init_from %||% "none",
       monotone_eta = num_or_inf(cfg$fit$monotone_eta %||% "none"),   # Inf = off (no check); 0 = no decrease accepted
       max_backtracks = as.integer(cfg$fit$max_backtracks %||% 4),
       patience = num_or_inf(cfg$fit$patience %||% "none"),            # Inf = off
       patience_tol = as.numeric(cfg$fit$patience_tol %||% 1e-6),
       scale_tier_tol = st$scale_tier_tol,
       n = cfg$likelihood$n_eff, z_scale = cfg$likelihood$z_scale,
       sigma2_floor = cfg$likelihood$sigma2_floor, sigma2_cap = num_or_inf(cfg$likelihood$sigma2_cap),
       scale_ridge = cfg$scale$ridge, init_log_s = cfg$scale$init_log_s, prior_ridge = cfg$prior$ridge,
       cm_cycles = as.integer(cfg$fit$cm_cycles))
}

# family_of_class [added 2026-11-24]: TFClass family of each class (NA = not pooled: not a TF group, not in the map,
# or alone in its family). map = "none" or a TSV with columns tf_group, family.
family_of_class <- function(map, classes, tf_groups) {
  out <- rep(NA_character_, length(classes))
  if (is.null(map) || identical(as.character(map), "none")) return(out)
  if (!file.exists(map)) stop("states.theta_family_map not found: ", map)
  m <- data.table::fread(map, colClasses = "character")
  if (!all(c("tf_group", "family") %in% names(m))) stop("theta_family_map needs columns tf_group, family")
  if (anyDuplicated(m$tf_group)) stop("theta_family_map: a tf_group appears more than once")
  f <- m$family[match(classes, m$tf_group)]; f[!classes %in% tf_groups | !nzchar(f %||% "")] <- NA
  tb <- table(f); f[f %in% names(tb)[tb < 2]] <- NA          # a family with one group has nothing to pool with
  f
}

# project_w_bounded [added 2026-11-24]: w within [lo, hi] with sum(n * w) = Tp held (when feasible). Bounded groups are
# fixed at the bound and the remaining budget is spread over the others in proportion to their current w.
project_w_bounded <- function(w, n, Tp, lo, hi) {
  fixed <- rep(FALSE, length(w))
  for (k in seq_len(length(w) + 1)) {
    over <- !fixed & w > hi; under <- !fixed & w < lo
    if (!any(over | under)) break
    w[over] <- hi; w[under] <- lo; fixed <- fixed | over | under
    rest <- Tp - sum(n[fixed] * w[fixed]); fr <- !fixed
    if (!any(fr) || rest <= 0) break
    w[fr] <- w[fr] * rest / sum(n[fr] * w[fr])
  }
  pmin(pmax(w, lo), hi)
}

# ------------------------------------------------------------------------------------------------- windows
# prepare_windows_v2: z scale, class index, label index, state-0 log-likelihood. R is already shrunk (01).
# [v2] if R is not positive definite (possible only at lambda = 0), 1e-4 I is added and the window is flagged.
#' @rdname em_v2
#' @export
prepare_windows_v2 <- function(wins, spec, label_idx) {
  n <- spec$n
  Map(function(w, li) {
    J <- length(w$z); w$z_raw <- w$z
    if (spec$z_scale == "correlation") { w$z <- z_to_corr(w$z_raw, n); w$logjac_j <- log_jac_corr(w$z_raw, n) }
    else w$logjac_j <- rep(0, J)
    w$ci <- match(w$cls, spec$classes); if (anyNA(w$ci)) stop("unknown class in window ", w$peak)
    w$is_grp <- w$cls %in% spec$tf_groups
    w$label_idx <- li
    ch <- tryCatch(chol(w$R), error = function(e) NULL)
    if (is.null(ch)) { w$R <- w$R + diag(1e-4, J); ch <- chol(w$R); w$jittered <- TRUE }
    w$ll0 <- -0.5 * (J * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(backsolve(ch, w$z, transpose = TRUE)^2))
    w
  }, wins, label_idx)
}

# rows of the parameter matrices a window can occupy when non-null [v2]
state_rows <- function(par, w) if (par$mode == "labels") w$label_idx else seq_len(par$P)

# per-variant prior variance and mean in row p [v2: s_r * w instead of sigma2[k, c]; floor and optional cap]
prior_var  <- function(par, w, p, s) pmin(pmax(s * par$w[p, w$ci], par$sigma2_floor), par$sigma2_cap)
prior_mean <- function(par, w, p) par$theta[p, w$ci] * w$delta

# state_loglik_post: as v1, but takes the prior variance d and mean m directly
state_loglik_post <- function(w, m, d, n, need_post = TRUE) {
  J <- length(w$z); Rs <- w$R
  Sigma <- Rs + n * Rs %*% (d * Rs)                 # R + n R D R
  ch <- chol(Sigma)
  r <- w$z - sqrt(n) * drop(Rs %*% m)
  ll <- -0.5 * (J * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(backsolve(ch, r, transpose = TRUE)^2))
  if (!need_post) return(list(ll = ll, Sigma = Sigma, mean = sqrt(n) * drop(Rs %*% m)))
  P <- n * Rs + diag(1 / d, J)                      # posterior precision of beta
  V <- chol2inv(chol(P))
  mu <- drop(V %*% (sqrt(n) * w$z + m / d))
  list(ll = ll, mu = mu, vjj = diag(V), V = V)
}

softmax_rows <- function(eta_mat) { e <- exp(eta_mat - apply(eta_mat, 1, max)); e / rowSums(e) }
state_prior  <- function(X, A) softmax_rows(cbind(0, X %*% A))      # n x (1 + Kp), state 0 first (v1)
mixture_loglik <- function(LL, prior) { lw <- log(prior) + LL; mx <- apply(lw, 1, max); mx + log(rowSums(exp(lw - mx))) }
state_post <- function(LL, prior) { lw <- log(prior) + LL; G <- exp(lw - apply(lw, 1, max)); G / rowSums(G) }

# fit_state_prior: v1 (softmax regression of soft labels G on X, ridge on non-intercept rows).
# [added 2026-11-25] tied: rows of A (covariates) whose coefficient is the SAME for every non-null state, so the covariate
# can move a CRE between "null" and "non-null" but not between non-null states (e.g. openness: more open CREs are more
# often under local control, but openness must not decide WHICH state a CRE is in). tied = none: v1 exactly.
fit_state_prior <- function(X, G, A0, ridge = 1e-3, tied = integer(0)) {
  p <- ncol(X); K <- ncol(G) - 1
  tied <- setdiff(tied, 1L)                                  # the intercept is never tied
  if (!length(tied) || K < 2) {
    f <- function(a) { A <- matrix(a, p, K); P <- state_prior(X, A)
      -sum(G * log(pmax(P, 1e-300))) / nrow(X) + ridge * sum(A[-1, ]^2) / 2 }
    g <- function(a) { A <- matrix(a, p, K); P <- state_prior(X, A)
      gr <- crossprod(X, (P - G)[, -1, drop = FALSE]) / nrow(X); gr[-1, ] <- gr[-1, ] + ridge * A[-1, ]; as.vector(gr) }
    return(matrix(optim(as.vector(A0), f, g, method = "BFGS", control = list(maxit = 200))$par, p, K,
                  dimnames = dimnames(A0)))
  }
  un <- setdiff(seq_len(p), tied); nu <- length(un) * K
  unpack <- function(a) { A <- matrix(0, p, K); A[un, ] <- matrix(a[seq_len(nu)], length(un), K); A[tied, ] <- a[nu + seq_along(tied)]; A }
  f <- function(a) { A <- unpack(a); P <- state_prior(X, A)
    -sum(G * log(pmax(P, 1e-300))) / nrow(X) + ridge * sum(A[-1, ]^2) / 2 }
  g <- function(a) { A <- unpack(a); P <- state_prior(X, A)
    gr <- crossprod(X, (P - G)[, -1, drop = FALSE]) / nrow(X); gr[-1, ] <- gr[-1, ] + ridge * A[-1, ]
    c(as.vector(gr[un, , drop = FALSE]), rowSums(gr[tied, , drop = FALSE])) }
  a0 <- c(as.vector(A0[un, , drop = FALSE]), rowMeans(A0[tied, , drop = FALSE]))
  A <- unpack(optim(a0, f, g, method = "BFGS", control = list(maxit = 200))$par)
  dimnames(A) <- dimnames(A0); A
}

# ------------------------------------------------------------------------------------------------- E-step
# e_step_chunk_v2: LL (windows x (1 + Kp)) and the per-(r, p, c) statistics [v2] as a matrix r, p, c, n, a, b, cc.
#   gidx: index of each window in the training set (row of Xs / s).
e_step_chunk_v2 <- function(wins, gidx, par, prior, s, need_post = TRUE) {
  Kp <- ncol(prior) - 1
  LL <- matrix(NA_real_, length(wins), Kp + 1)
  st <- vector("list", length(wins))
  for (i in seq_along(wins)) {
    w <- wins[[i]]; LL[i, 1] <- w$ll0
    rows <- state_rows(par, w); posts <- vector("list", length(rows))
    for (q in seq_along(rows)) {
      posts[[q]] <- state_loglik_post(w, prior_mean(par, w, rows[q]), prior_var(par, w, rows[q], s[i]), par$n, need_post)
      LL[i, q + 1] <- posts[[q]]$ll
    }
    if (!need_post) next
    lw <- log(prior[i, ]) + LL[i, ]; g <- exp(lw - max(lw)); g <- g / sum(g)
    blk <- list()
    for (q in seq_along(rows)) if (g[q + 1] > 1e-10) {
      po <- posts[[q]]
      M <- rowsum(cbind(1, po$mu^2 + po$vjj, w$delta * po$mu, w$delta^2), w$ci)
      blk[[length(blk) + 1]] <- cbind(gidx[i], rows[q], as.integer(rownames(M)), g[q + 1] * M)
    }
    if (length(blk)) st[[i]] <- do.call(rbind, blk)
  }
  S <- do.call(rbind, st)
  if (is.null(S)) S <- matrix(numeric(0), 0, 7)
  colnames(S) <- c("r", "p", "c", "n", "a", "b", "cc")
  list(LL = LL, S = S)
}

chunks_of <- function(n, cores) split(seq_len(n), cut(seq_len(n), max(1, min(n, cores * 4)), labels = FALSE))

e_step_v2 <- function(wins, par, prior, s, cores = 1, need_post = TRUE) {
  idx <- chunks_of(length(wins), cores)
  res <- mclapply(idx, function(ii) e_step_chunk_v2(wins[ii], ii, par, prior[ii, , drop = FALSE], s[ii], need_post), mc.cores = cores)
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop("E-step worker failed: ", res[[which(bad)[1]]])
  list(LL = do.call(rbind, lapply(res, `[[`, "LL")), S = do.call(rbind, lapply(res, `[[`, "S")))
}

# ------------------------------------------------------------------------------------------------- M-step [v2]
# agg_pc: per (row p, class c): N = sum n; A1, B1, C1 = sums of a, b, cc divided by s_r
agg_pc <- function(S, s, P, C) {
  is <- 1 / s[S[, "r"]]; key <- (S[, "p"] - 1) * C + S[, "c"]
  sm <- rowsum(cbind(S[, "n"], S[, "a"] * is, S[, "b"] * is, S[, "cc"] * is), key)
  kk <- as.integer(rownames(sm)); pp <- (kk - 1) %/% C + 1; cc <- (kk - 1) %% C + 1   # decode key -> (p, c)
  out <- lapply(1:4, function(j) { m <- matrix(0, P, C); m[cbind(pp, cc)] <- sm[, j]; m })
  names(out) <- c("N", "A1", "B1", "C1"); out
}

cm_theta <- function(ag, par) {
  th <- par$theta; if (!par$theta_on) return(th * 0)
  fc <- par$grp_cols; if (!length(fc)) return(th)
  B <- ag$B1[, fc, drop = FALSE]; Cm <- ag$C1[, fc, drop = FALSE]
  rf <- par$theta_fam_rho %||% 0; fam <- if (is.null(par$fam_of_class)) rep(NA, length(fc)) else par$fam_of_class[fc]
  pooled <- !is.na(fam); if (!any(pooled)) rf <- 0
  if (par$theta_rho == 0 && rf == 0) {
    th[, fc] <- ifelse(Cm > 0, B / pmax(Cm, 1e-300), 0)
  } else {                                            # ridges: toward theta_bar across rows and/or the family mean
    W <- par$w[, fc, drop = FALSE]; rho <- par$theta_rho; cur <- th[, fc, drop = FALSE]
    a <- Cm / W; b <- B / W; fl <- split(which(pooled), fam[pooled])
    for (it in 1:200) {
      tb <- if (rho > 0) matrix(colMeans(cur), nrow(cur), ncol(cur), byrow = TRUE) else matrix(0, nrow(cur), ncol(cur))
      bb <- b + rho * tb; aa <- a + rho              # row-ridge folded in; then the family ridge solved exactly:
      new <- bb / aa                                 # m_pf = sum bb/(aa+rf) / sum aa/(aa+rf), theta = (bb + rf m)/(aa + rf)
      if (rf > 0) for (g in fl) {
        den <- aa[, g, drop = FALSE] + rf
        m <- rowSums(bb[, g, drop = FALSE] / den) / pmax(rowSums(aa[, g, drop = FALSE] / den), 1e-300)
        new[, g] <- (bb[, g, drop = FALSE] + rf * m) / den
      }
      new[!is.finite(new)] <- 0                      # unpooled group with no variants in that row (0/0), as the closed form
      done <- max(abs(new - cur)) < 1e-12; cur <- new; if (done || rho == 0) break   # rho = 0: exact in one pass
    }
    th[, fc] <- cur
  }
  th
}

# cm_w: update of the relative weights w (P x C); ref class fixed at 1; classes without training variants fixed.
cm_w <- function(par, Amat, N) {
  P <- nrow(Amat); n_c <- par$n_c; ref <- par$ref
  free <- setdiff(which(n_c > 0), ref)
  W <- par$w; rho <- par$logw_rho; lo <- log(par$w_min); hi <- log(par$w_max)
  Amat <- pmax(Amat, 0); m <- colMeans(log(W))
  if (!(par$equal_total && P > 1)) {
    for (rd in seq_len(if (rho > 0) 10 else 1)) {
      for (p in seq_len(P)) for (c in free) {
        a <- Amat[p, c]; nn <- N[p, c]
        if (rho == 0) { if (nn > 1e-8) W[p, c] <- exp(min(max(log(max(a, 1e-300) / nn), lo), hi)) }
        else {                                        # maximize -0.5 nn u - 0.5 a e^-u - rho/2 (u - m_c)^2 over u = log w
          f <- function(u) -0.5 * nn + 0.5 * a * exp(-u) - rho * (u - m[c])
          W[p, c] <- exp(if (f(lo) <= 0) lo else if (f(hi) >= 0) hi else uniroot(f, c(lo, hi), tol = 1e-10)$root)
        }
      }
      if (rho > 0) m <- colMeans(log(W))
    }
  } else {
    # equal total variance: for every row, sum_{c constrained} n_c w_pc = T_free (shared); w_p = budget * softmax / n_c.
    # [fix 2026-11-25] The 2026-11-24 version clipped w to [w_min, w_max] AFTER the optimizer and then called
    # project_w_bounded, which only acts on values outside the bounds -- none were left after the clip, so rows that lost
    # budget to the clip were never brought back to T: in an earlier hidden-state fit one state kept a budget 100-250x the
    # others (a "large-effect" state). Now the bounds are part of each row's solve (active set): a class whose optimum
    # leaves [w_min, w_max] is fixed at the bound and the other classes are re-solved with the remaining budget, until none
    # leaves; T is searched only where every row can meet it. Every row ends with exactly the same budget (tested in
    # test-hidden-states.R). Without any bound reached this is the previous solve (one BFGS per row, same T search).
    # [added 2026-11-25] states.shared_nontf_w: the free classes that are NOT TF groups (other_motif, peak_nomotif) get ONE
    # w shared by all rows (pooled estimate) and are outside the budget; rows then differ only in how the budget is spread
    # over TF groups, so no state can make "every variant big" (an earlier hidden "huge" state had w ~ 4,000 on other_motif).
    shared <- if (isTRUE(par$shared_nontf_w)) setdiff(free, par$grp_cols) else integer(0)
    for (c in shared) {
      a <- sum(Amat[, c]); nn <- sum(N[, c])
      if (nn > 1e-8) W[, c] <- exp(min(max(log(max(a, 1e-300) / nn), lo), hi))
    }
    cons <- setdiff(free, shared)
    nF <- n_c[cons]; Ntot <- sum(N[, cons]) + 1e-12; wlo <- par$w_min; whi <- par$w_max
    eta <- log(sweep(W[, cons, drop = FALSE], 2, nF, `*`))          # P x F starts; softmax = n_c w_pc / budget
    eta0 <- eta                                                     # every row solve starts HERE (deterministic objective
                                                                    # for the T search; warm-starting from the last solve made
                                                                    # it order-dependent and the search oscillated)
    qval <- function(p, wv) { lw <- log(wv); sum(-0.5 * N[p, cons] * lw - 0.5 * Amat[p, cons] / wv - 0.5 * rho * (lw - m[cons])^2) / Ntot }
    row_fit <- function(p, Tp) {
      fixed <- rep(NA_real_, length(cons)); wv <- rep(wlo, length(cons))
      for (round in seq_len(length(cons))) {
        fr <- which(is.na(fixed)); fx <- which(!is.na(fixed))
        Tr <- Tp - sum(nF[fx] * fixed[fx])
        if (!length(fr) || Tr <= sum(nF[fr]) * wlo) { wv[fr] <- wlo; break }       # nothing left to spread
        Nf <- N[p, cons[fr]]; Af <- Amat[p, cons[fr]]; mf <- m[cons[fr]]; nf <- nF[fr]
        obj <- function(e) {
          q <- exp(e - max(e)); q <- q / sum(q); w1 <- Tr * q / nf; lw <- log(w1)
          h <- (-0.5 * Nf + 0.5 * Af / w1 - rho * (lw - mf)) / Ntot                # dQ/dlog w
          list(val = sum(-0.5 * Nf * lw - 0.5 * Af / w1 - 0.5 * rho * (lw - mf)^2) / Ntot, grad = h - q * sum(h))
        }
        e0 <- eta0[p, fr]
        o <- if (length(fr) == 1) list(par = e0) else
          optim(e0, function(e) -obj(e)$val, function(e) -obj(e)$grad, method = "BFGS", control = list(maxit = 500, reltol = 1e-14))
        q <- exp(o$par - max(o$par)); q <- q / sum(q); w1 <- Tr * q / nf
        over <- w1 > whi * (1 + 1e-12); under <- w1 < wlo * (1 - 1e-12)
        wv[fr] <- w1
        if (!any(over | under)) break
        fixed[fr[over]] <- whi; fixed[fr[under]] <- wlo                          # active set: fix and re-solve the rest
      }
      fx <- which(!is.na(fixed)); wv[fx] <- fixed[fx]
      list(w = wv, val = qval(p, wv))
    }
    # [fix 2026-11-25, later] T search must never end worse than the current T. The objective over T can have several peaks
    # (a row that "wants" a smaller total must put the excess budget somewhere; the cheapest place is one small TF group,
    # and which group takes it can switch as T changes), and optimize() only compares the points it evaluates, so it
    # could return a T worse than the current one: in the chr22 kosoy fit one weight update moved T 6.6e5 -> 2.8e6 and
    # lost ~6,000 log-likelihood units (replay, output/dev/debug_cmw_labels.R). Now the current T is always evaluated and
    # a new T is taken only if it scores higher; otherwise the weights are re-solved at the current T, which (starting from
    # the current weights) cannot lower the objective. Tested in test-hidden-states.R ("never lowers its objective").
    lt0 <- log(par$T_free)
    lr <- c(max(lt0 - 3, log(sum(nF) * wlo) + 1e-9), min(lt0 + 3, log(sum(nF) * whi) - 1e-9))
    fT <- function(lt) sum(vapply(seq_len(P), function(p) row_fit(p, exp(lt))$val, 0))
    f0 <- if (lt0 >= lr[1] && lt0 <= lr[2]) fT(lt0) else -Inf
    op <- optimize(fT, lr, maximum = TRUE, tol = 1e-4)    # [speed 2026-11-25] log T to 1e-4 (was 1e-6); never worse than the current T (f0)
    Tp <- exp(if (op$objective > f0) op$maximum else lt0)
    for (p in seq_len(P)) W[p, cons] <- row_fit(p, Tp)$w
    par$T_free <- Tp
  }
  W[, ref] <- 1
  par$w <- W; par
}

# cm_scale: Newton steps for gamma in log s_r = x_scale_r' gamma (ridge on non-intercept terms)
cm_scale <- function(S, par, Xs) {
  th <- par$theta[cbind(S[, "p"], S[, "c"])]; wl <- par$w[cbind(S[, "p"], S[, "c"])]
  e <- (S[, "a"] - 2 * th * S[, "b"] + th^2 * S[, "cc"]) / wl
  Mr <- rowsum(S[, "n"], S[, "r"]); Er <- rowsum(pmax(e, 0), S[, "r"])
  if (sum(Mr) < 1e-8) return(par$gamma)
  X <- Xs[as.integer(rownames(Mr)), , drop = FALSE]; M <- drop(Mr); E <- drop(Er)
  k <- ncol(X); lam <- par$scale_ridge * nrow(Xs); pen <- c(0, rep(1, k - 1))
  obj <- function(g) { eta <- drop(X %*% g); sum(-0.5 * M * eta - 0.5 * E * exp(-eta)) - 0.5 * lam * sum(pen * g^2) }
  g <- par$gamma; f0 <- obj(g)
  for (it in 1:50) {
    eta <- drop(X %*% g); u <- E * exp(-eta)
    grad <- drop(crossprod(X, 0.5 * (u - M))) - lam * pen * g
    H <- -0.5 * crossprod(X, X * u) - lam * diag(pen, k)
    step <- tryCatch(solve(H, grad), error = function(e) -grad * 1e-3)
    a <- 1; repeat { gn <- g - a * step; fn <- obj(gn); if (is.finite(fn) && fn >= f0 - 1e-10) break; a <- a / 2; if (a < 1e-8) { gn <- g; fn <- f0; break } }
    conv <- max(abs(gn - g)) < 1e-9; g <- gn; f0 <- fn; if (conv) break
  }
  setNames(g, colnames(Xs))
}

# ------------------------------------------------------------------------------------------------- init [v2]
# programs: start s (seed) <= informative_seeds -> the first programs follow spec$starts (classes in `up` x start_fold;
# seed 1 without jitter, later informative seeds with jitter); the remaining programs, and every program of the
# other seeds, start random (exp(N(0, random_sd)) per class). Rows are then projected onto the equal-total constraint.
init_par_v2 <- function(spec, n_c, scale_names, prior_names, seed) {
  set.seed(seed)
  P <- spec$P; C <- length(spec$classes); ref <- match(spec$ref_class, spec$classes)
  if (is.na(ref)) stop("states.ref_class not a class: ", spec$ref_class)
  informative <- spec$mode == "programs" && seed <= spec$informative_seeds && length(spec$starts) > 0
  snames <- if (spec$mode == "labels") spec$label_groups else if (spec$mode == "none") "nonnull" else
    paste0("P", seq_len(P), "_", vapply(seq_len(P), function(k)
      if (informative && k <= length(spec$starts)) spec$starts[[k]]$name else "random", ""))
  W <- matrix(1, P, C, dimnames = list(snames, spec$classes))
  Kp <- if (spec$mode == "labels") 1L else spec$K
  A <- matrix(0, length(prior_names), Kp, dimnames = list(prior_names, if (spec$mode == "labels") "nonnull" else snames))
  A[1, ] <- log(0.1 / Kp / 0.9)                                      # ~10% of CREs start non-null (v1)
  if (spec$mode == "programs") for (k in seq_len(P)) {
    if (informative && k <= length(spec$starts)) {
      up <- intersect(as.character(unlist(spec$starts[[k]]$up)), spec$classes)
      miss <- setdiff(as.character(unlist(spec$starts[[k]]$up)), spec$classes)
      if (length(miss)) message("start ", spec$starts[[k]]$name, ": classes not in the model, ignored: ", paste(miss, collapse = ", "))
      W[k, up] <- spec$start_fold
      if (seed > 1) W[k, ] <- W[k, ] * exp(rnorm(C, 0, spec$start_jitter_sd))
      for (l in as.character(unlist(spec$starts[[k]]$prior_labels))) {   # semi-supervised nudge (label-seeded state)
        s0 <- spec$start_prior_strength %||% 1; rn <- paste0("label_", l); lc <- grep("^label_", prior_names)
        if (rn %in% prior_names) A[rn, k] <- s0
        else if (l %in% spec$label_groups && length(lc)) {               # the reference label has no column: favour it
          A[1, k] <- A[1, k] + s0; A[lc, k] <- A[lc, k] - s0              # by intercept up, every other label down
        } else message("start ", spec$starts[[k]]$name, ": prior label not in the design, ignored: ", l)
      }
    } else W[k, ] <- exp(rnorm(C, 0, spec$random_sd))
  } else if (seed > 1) W[] <- exp(rnorm(length(W), 0, spec$start_jitter_sd))
  W[, ref] <- 1
  free <- setdiff(which(n_c > 0), ref)
  shared <- if (isTRUE(spec$shared_nontf_w)) setdiff(free, which(spec$classes %in% spec$tf_groups)) else integer(0)
  if (length(shared)) W[, shared] <- 1                                  # one w for all rows (outside the budget)
  cons <- setdiff(free, shared); T_free <- sum(n_c[cons])                # budget of an all-ones row
  if (spec$equal_total && P > 1) for (k in seq_len(P)) W[k, cons] <- W[k, cons] * T_free / sum(n_c[cons] * W[k, cons])
  gamma <- setNames(c(spec$init_log_s, rep(0, length(scale_names) - 1)), scale_names)
  c(spec[c("mode", "K", "P", "classes", "tf_groups", "ref_class", "equal_total", "theta_on", "theta_rho", "logw_rho",
           "theta_fam_rho", "fam_of_class", "shared_nontf_w",
           "w_min", "w_max", "n", "z_scale", "sigma2_floor", "sigma2_cap", "scale_ridge", "prior_ridge")],
    list(ref = ref, grp_cols = which(spec$classes %in% spec$tf_groups), state_names = snames, n_c = n_c,
         T_free = T_free, w = W, theta = matrix(0, P, C, dimnames = dimnames(W)), gamma = gamma, A = A,
         seed = seed, informative_start = informative))
}

# ------------------------------------------------------------------------------------------------- fit
#' @rdname em_v2
#' @export
fit_em_v2 <- function(wins, Xs, Xp, spec, seed = 1, cores = 1, max_iter = 400, tol = 1e-7, verbose = TRUE, init_ref = NULL) {
  C <- length(spec$classes)
  n_c <- tabulate(unlist(lapply(wins, `[[`, "ci")), nbins = C); names(n_c) <- spec$classes
  par <- init_par_v2(spec, n_c, colnames(Xs), colnames(Xp), seed)
  if (!is.null(init_ref)) par <- init_from_ref(par, init_ref, spec, seed)
  safe <- is.finite(spec$monotone_eta %||% Inf); usepat <- is.finite(spec$patience %||% Inf)
  tied <- which(colnames(Xp) %in% spec$prior_tied)
  if (!safe && !usepat) {
    # ---- the original loop (unchanged): no monotonicity check, stop on the relative change of the log-likelihood
    trace <- c(); t0 <- Sys.time()
    for (it in seq_len(max_iter)) {
      s <- exp(drop(Xs %*% par$gamma)); prior <- state_prior(Xp, par$A)
      es <- e_step_v2(wins, par, prior, s, cores)
      ll <- sum(mixture_loglik(es$LL, prior)); trace <- c(trace, ll)
      G <- state_post(es$LL, prior)
      for (cyc in seq_len(spec$cm_cycles)) {                 # theta -> w -> gamma, each given the latest others
        ag <- agg_pc(es$S, s, par$P, C)
        par$theta <- cm_theta(ag, par)
        Amat <- ag$A1 - 2 * par$theta * ag$B1 + par$theta^2 * ag$C1
        par <- cm_w(par, Amat, ag$N)
        par$gamma <- cm_scale(es$S, par, Xs)
        s <- exp(drop(Xs %*% par$gamma))
      }
      par$A <- fit_state_prior(Xp, G, par$A, spec$prior_ridge, tied = tied)
      if (verbose) cat(sprintf("  iter %3d  loglik %.3f  P(non-null) %.4f  log s0 %.3f  T %.4g  [%.1f min]\n", it, ll,
                               mean(1 - G[, 1]), par$gamma[1], par$T_free, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      if (it > 2 && abs(trace[it] - trace[it - 1]) < tol * abs(trace[it])) break
    }
    tobj <- rep(NA_real_, length(trace)); stop_reason <- if (length(trace) < max_iter) "tol" else "max_iter"; nb <- 0L; nrej <- 0L
  } else {
    # ---- [added 2026-11-25] monotone (safeguarded) ECM + patience. The objective is what the ECM maximizes: the observed
    # log-likelihood plus the ridge / pooling penalties (penalty_v2). Two safeguards:
    #   block level   : each CM block (theta, w, gamma, state prior) is kept only if it does not lower its own penalized
    #                   expected complete-data objective (q_effects / q_prior); otherwise that block keeps its old values
    #                   (a generalized-EM step, so the observed objective cannot fall);
    #   iteration level: if the new E-step still shows a drop larger than eta * |objective| (fit.monotone_eta; 0 = none
    #                   accepted, up to 1e-10 relative rounding), the step is halved toward the last accepted point
    #                   (fit.max_backtracks times); if it still falls, the fit stops at the last accepted point ("stalled").
    # Stops: relative change < tol ("tol"), or gain over the last fit.patience iterations < fit.patience_tol * |objective|
    # ("patience"), or max_iter ("max_iter": not converged). The returned parameters are always an evaluated, accepted point.
    nX <- nrow(Xs); t0 <- Sys.time()
    estep <- function(par) {
      s <- exp(drop(Xs %*% par$gamma)); prior <- state_prior(Xp, par$A)
      es <- e_step_v2(wins, par, prior, s, cores); ll <- sum(mixture_loglik(es$LL, prior))
      list(s = s, prior = prior, es = es, ll = ll, obj = ll + penalty_v2(par, nX))
    }
    worse <- function(new, old) new < old - 1e-10 * abs(old)
    trace <- c(); tobj <- c(); acc <- NULL; stop_reason <- "max_iter"; nb <- 0L; nrej <- 0L
    cur <- estep(par)
    for (it in seq_len(max_iter)) {
      if (it > 1) cur <- estep(par)
      if (safe && !is.null(acc)) {
        thr <- max(spec$monotone_eta * abs(acc$obj), 1e-10 * abs(acc$obj))
        if (cur$obj < acc$obj - thr) {
          ok <- FALSE; cand <- par
          for (h in seq_len(spec$max_backtracks)) {
            cand <- blend_par(acc$par, cand, 0.5); nb <- nb + 1L; cur <- estep(cand)
            if (cur$obj >= acc$obj - thr) { ok <- TRUE; par <- cand; break }
          }
          if (!ok) {
            if (verbose) cat(sprintf("  iter %3d  objective fell below the last accepted point after %d step-halvings: stop (stalled)\n", it, spec$max_backtracks))
            par <- acc$par; cur <- acc$cur; stop_reason <- "stalled"; break
          }
        }
      }
      trace <- c(trace, cur$ll); tobj <- c(tobj, cur$obj)
      G <- state_post(cur$es$LL, cur$prior)
      acc <- list(par = par, obj = cur$obj, cur = cur, G = G)
      n <- length(tobj)
      if (n > 2 && abs(tobj[n] - tobj[n - 1]) < tol * abs(tobj[n])) { stop_reason <- "tol"; break }
      if (usepat && n > spec$patience && (tobj[n] - tobj[n - spec$patience]) < spec$patience_tol * abs(tobj[n])) {
        stop_reason <- "patience"; break
      }
      s <- cur$s; S <- cur$es$S
      Q <- if (safe) q_prep(S, par$P) else NULL
      pen3 <- function(pp) penalty_v2(pp, nX, parts = c("theta", "w", "gamma"))
      qcur <- if (safe) q_effects_fast(Q, par, s) + pen3(par) else NA_real_   # score before the first block; then reused
      for (cyc in seq_len(spec$cm_cycles)) {
        ag <- agg_pc(S, s, par$P, C)
        old <- par; par$theta <- cm_theta(ag, par)
        if (safe) { qn <- q_effects_fast(Q, par, s) + pen3(par); if (worse(qn, qcur)) { par <- old; nrej <- nrej + 1L } else qcur <- qn }
        Amat <- ag$A1 - 2 * par$theta * ag$B1 + par$theta^2 * ag$C1
        old <- par; par <- cm_w(par, Amat, ag$N)
        if (safe) { qn <- q_effects_fast(Q, par, s) + pen3(par); if (worse(qn, qcur)) { par <- old; nrej <- nrej + 1L } else qcur <- qn }
        old <- par; par$gamma <- cm_scale(S, par, Xs); s_new <- exp(drop(Xs %*% par$gamma))
        if (safe) { qn <- q_effects_fast(Q, par, s_new) + pen3(par)
          if (worse(qn, qcur)) { par <- old; nrej <- nrej + 1L; s_new <- s } else qcur <- qn }
        s <- s_new
      }
      oldA <- par$A; par$A <- fit_state_prior(Xp, G, par$A, spec$prior_ridge, tied = tied)
      if (safe && worse(q_prior(Xp, G, par$A, spec$prior_ridge), q_prior(Xp, G, oldA, spec$prior_ridge))) { par$A <- oldA; nrej <- nrej + 1L }
      if (verbose) cat(sprintf("  iter %3d  loglik %.3f  objective %.3f  P(non-null) %.4f  log s0 %.3f  T %.4g  [%.1f min]\n", it,
                               cur$ll, cur$obj, mean(1 - G[, 1]), par$gamma[1], par$T_free, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
    par <- acc$par; cur <- acc$cur; G <- acc$G                # always report the last evaluated, accepted point
    es <- cur$es; s <- cur$s
  }
  s <- exp(drop(Xs %*% par$gamma)); ag <- agg_pc(es$S, s, par$P, C)
  par$trace <- trace; par$trace_objective <- tobj; par$loglik_train <- tail(trace, 1); par$objective_train <- tail(tobj, 1)
  par$iterations <- length(trace); par$stop_reason <- stop_reason; par$converged <- stop_reason %in% c("tol", "patience")
  par$n_backtracks <- nb; par$n_block_rejections <- nrej
  par$G_train <- G
  par$state_mass <- state_mass(par, G, vapply(wins, `[[`, 0L, "label_idx"))
  par$scale_tier <- scale_tier_table(par, ag, es$S, s, spec$scale_tier_tol)
  # [package] kept for the effects table (module 6): soft variant counts per (state row, class), the theta information
  # sum(delta^2 / s_r) and the training s_r (no effect on the fit)
  par$N_pc <- ag$N; par$C1_pc <- ag$C1; par$s_train <- s
  par
}

# ------------------------------------------------------------------------------------------------- objective [2026-11-25]
# penalty_v2: the ridge / pooling terms the ECM maximizes on top of the observed log-likelihood (likelihood units):
#   theta  -0.5 theta_rho * sum (theta_pc - mean_p theta_pc)^2            (across-state / across-label ridge)
#          -0.5 theta_fam_rho * sum (theta_pc - mean of its family in row p)^2   (TFClass-family pooling)
#   w      -0.5 logw_rho * sum over free classes (log w_pc - mean_p log w_pc)^2
#   gamma  -0.5 scale_ridge * nX * sum gamma[-1]^2                         (as cm_scale)
#   prior  -0.5 prior_ridge * nX * sum A[-1, ]^2                           (as fit_state_prior)
penalty_v2 <- function(par, nX, parts = c("theta", "w", "gamma", "prior")) {
  pen <- 0
  if ("theta" %in% parts && isTRUE(par$theta_on) && length(par$grp_cols)) {
    th <- par$theta[, par$grp_cols, drop = FALSE]
    if (is.finite(par$theta_rho) && par$theta_rho > 0 && nrow(th) > 1) pen <- pen - 0.5 * par$theta_rho * sum(sweep(th, 2, colMeans(th))^2)
    rf <- par$theta_fam_rho %||% 0
    if (is.finite(rf) && rf > 0 && !is.null(par$fam_of_class)) {
      fam <- par$fam_of_class[par$grp_cols]
      for (f in unique(stats::na.omit(fam))) { g <- which(fam == f); pen <- pen - 0.5 * rf * sum((th[, g, drop = FALSE] - rowMeans(th[, g, drop = FALSE]))^2) }
    }
  }
  if ("w" %in% parts && is.finite(par$logw_rho) && par$logw_rho > 0 && nrow(par$w) > 1) {
    fr <- setdiff(which(par$n_c > 0), par$ref); lw <- log(par$w[, fr, drop = FALSE])
    pen <- pen - 0.5 * par$logw_rho * sum(sweep(lw, 2, colMeans(lw))^2)
  }
  if ("gamma" %in% parts) pen <- pen - 0.5 * par$scale_ridge * nX * sum(par$gamma[-1]^2)
  if ("prior" %in% parts && !is.null(par$A) && nrow(par$A) > 1) pen <- pen - 0.5 * par$prior_ridge * nX * sum(par$A[-1, ]^2)
  pen
}

# expected complete-data log-likelihood of the effects (theta, w, gamma), with the same variance as the E-step
# (s_r * w floored and capped)
q_effects <- function(S, par, Xs) {
  s <- exp(drop(Xs %*% par$gamma))[S[, "r"]]
  th <- par$theta[cbind(S[, "p"], S[, "c"])]; v <- pmin(pmax(s * par$w[cbind(S[, "p"], S[, "c"])], par$sigma2_floor), par$sigma2_cap)
  sum(-0.5 * S[, "n"] * log(v) - 0.5 * (S[, "a"] - 2 * th * S[, "b"] + th^2 * S[, "cc"]) / v)
}
# [speed 2026-11-25] the same quantity as q_effects, computed from integer positions prepared once per E-step (q_prep):
# plain vector indexing instead of two-column matrix indexing, and s passed in (computed once per gamma). Exact: the
# same floor / cap as the E-step. Tested equal to q_effects in test-monotone-em.R.
q_prep <- function(S, P) list(r = as.integer(S[, "r"]), k = as.integer(S[, "p"] + (S[, "c"] - 1) * P),
                              n = S[, "n"], a = S[, "a"], b = S[, "b"], cc = S[, "cc"])
q_effects_fast <- function(Q, par, s) {
  v <- pmin(pmax(s[Q$r] * par$w[Q$k], par$sigma2_floor), par$sigma2_cap); th <- par$theta[Q$k]
  sum(-0.5 * Q$n * log(v) - 0.5 * (Q$a - 2 * th * Q$b + th^2 * Q$cc) / v)
}
# expected complete-data log-likelihood of the state prior (minus its ridge), as fit_state_prior
q_prior <- function(X, G, A, ridge) sum(G * log(pmax(state_prior(X, A), 1e-300))) - 0.5 * ridge * nrow(X) * sum(A[-1, ]^2)

# step-halving: a point between the last accepted parameters a and the new ones b (theta, log w, gamma, A, log T); rows
# are put back on the equal budget afterwards
blend_par <- function(a, b, f) {
  out <- b
  out$theta <- a$theta + f * (b$theta - a$theta)
  out$w <- exp(log(a$w) + f * (log(b$w) - log(a$w)))
  out$gamma <- a$gamma + f * (b$gamma - a$gamma)
  out$A <- a$A + f * (b$A - a$A)
  out$T_free <- exp(log(a$T_free) + f * (log(b$T_free) - log(a$T_free)))
  if (isTRUE(out$equal_total) && out$P > 1) {
    free <- setdiff(which(out$n_c > 0), out$ref)
    cons <- if (isTRUE(out$shared_nontf_w)) intersect(free, out$grp_cols) else free
    for (k in seq_len(out$P)) out$w[k, cons] <- out$w[k, cons] * out$T_free / sum(out$n_c[cons] * out$w[k, cons])
  }
  out
}

# init_from_ref [2026-11-25]: start a programs fit from a fitted labels model of the same run and split (states.init_from).
# State k with prior_labels l starts with that label's w and theta (and keeps the label nudge in the state prior); a state
# without a label starts at the across-label geometric mean of w (theta mean) with a small perturbation. gamma is copied
# for the covariates both models share; the state prior starts from the reference's non-null coefficients (intercept
# split over the K states) plus the label nudges. Seeds > 1 add the usual start jitter. Rows are put on the equal budget.
init_from_ref <- function(par, ref, spec, seed) {
  if (!identical(colnames(ref$w), colnames(par$w))) stop("states.init_from: the reference fit has other classes (another window file?)")
  P <- par$P; labs <- rownames(ref$w)
  gw <- exp(colMeans(log(ref$w))); gt <- colMeans(ref$theta)
  set.seed(seed * 7919L)
  for (k in seq_len(P)) {
    l <- if (k <= length(spec$starts)) as.character(unlist(spec$starts[[k]]$prior_labels))[1] else NA_character_
    if (!is.na(l) && l %in% labs) { par$w[k, ] <- ref$w[l, ]; par$theta[k, ] <- ref$theta[l, ] }
    else { par$w[k, ] <- gw * exp(stats::rnorm(length(gw), 0, 0.1)); par$theta[k, ] <- gt }
    if (seed > 1) par$w[k, ] <- par$w[k, ] * exp(stats::rnorm(ncol(par$w), 0, spec$start_jitter_sd))
  }
  par$w[, par$ref] <- 1
  free <- setdiff(which(par$n_c > 0), par$ref)
  shared <- if (isTRUE(par$shared_nontf_w)) setdiff(free, par$grp_cols) else integer(0)
  if (length(shared)) par$w[, shared] <- matrix(gw[shared], P, length(shared), byrow = TRUE)
  cons <- setdiff(free, shared)
  if (isTRUE(par$equal_total) && P > 1) {
    Tn <- mean(drop(par$w[, cons, drop = FALSE] %*% par$n_c[cons]))
    for (k in seq_len(P)) par$w[k, cons] <- par$w[k, cons] * Tn / sum(par$n_c[cons] * par$w[k, cons])
    par$T_free <- Tn
  }
  par$w <- pmin(pmax(par$w, par$w_min), par$w_max)
  nm <- intersect(names(par$gamma), names(ref$gamma)); par$gamma[nm] <- ref$gamma[nm]
  if (!is.null(ref$A)) {
    base0 <- matrix(0, nrow(par$A), ncol(par$A)); base0[1, ] <- log(0.1 / spec$K / 0.9)   # init_par_v2 baseline
    nudge <- par$A - base0
    nmA <- intersect(rownames(par$A), rownames(ref$A)); ra <- ref$A[nmA, 1]
    if ("intercept" %in% nmA) ra["intercept"] <- ra["intercept"] - log(spec$K)
    par$A[nmA, ] <- ra; par$A <- par$A + nudge
  }
  par$init_from <- "reference fit"
  par
}
# [2026-11-26] per-state size diagnostics (programs mode), next-steps 1.4a-3 step A:
#   share             soft number of training CREs in the state / all non-null soft CREs
#   support           soft number of training CREs in the state that have a SNP in a TF-group word with |z| >= 3
#                     (only these CREs carry information about WHICH state, see slides Round 12)
#   nearest_logw_rms  RMS difference of log w over the TF groups to the closest other state (encode chr22 labels: 0.19-0.26;
#                     collapsed v5d hidden states: ~0.04)
state_size_table <- function(par, G, informative) {
  P <- par$P; Gk <- G[, -1, drop = FALSE]
  if (ncol(Gk) != P || nrow(Gk) != length(informative)) stop("state_size_table: G does not match the states / CREs")
  mass <- colSums(Gk)
  tf <- intersect(setdiff(which(par$n_c > 0), par$ref), par$grp_cols)
  lw <- log(par$w[, tf, drop = FALSE])
  D <- as.matrix(stats::dist(lw)) / sqrt(max(1, ncol(lw))); diag(D) <- Inf
  nn <- apply(D, 1, which.min)
  nm <- par$state_names %||% rownames(par$w)
  data.table::data.table(state = nm, mass = mass, share = mass / sum(mass), support = colSums(Gk[informative, , drop = FALSE]),
                         nearest = nm[nn], nearest_logw_rms = D[cbind(seq_len(P), nn)])
}
# reporting lines for the state-size alarm (states.size_alarm in the config; all optional)
size_alarm_limits <- function(x) {
  x <- x %||% list()
  list(min_share = as.numeric(x$min_share %||% 0.01), max_share = as.numeric(x$max_share %||% 0.8),
       min_support = as.numeric(x$min_support %||% 100), min_nearest_rms = as.numeric(x$min_nearest_rms %||% 0.1))
}

# soft number of training CREs in each non-null row p
state_mass <- function(par, G, label_idx) {
  if (par$mode == "labels") vapply(seq_len(par$P), function(p) sum(G[label_idx == p, 2]), 0) else colSums(G[, -1, drop = FALSE])
}

# ------------------------------------------------------------------------------------------------- diagnostic [v2]
# scale_tier_table: is a state just a bigger / smaller version of the others?
#   v_design  sum_c n_c w_pc / sum_c n_c         average relative prior variance over ALL training variants
#                                                (equal for every program under the constraint; differs for labels)
#   v_member  sum_c N_pc w_pc / sum_c N_pc       the same over the variants of the state's own CREs (composition)
#   v_total   sum n s_r w_pc / sum n             realized prior variance incl. the covariate scale s_r
#   ratio_*   value / median of the other states
#   flag_scale_tier = |log ratio_design| > log(tol) or |log ratio_total| > log(tol). A flag means "look at it":
#   in programs mode a design flag means the constraint failed; a total flag means the state collects CREs with a
#   much larger covariate scale (e.g. only very open CREs). For labels, differences are allowed (labels are observed)
#   and the table is descriptive.
scale_tier_table <- function(par, ag, S, s, tol = 2) {
  P <- par$P; W <- par$w; n_c <- par$n_c
  v_design <- drop(W %*% n_c) / sum(n_c)
  v_member <- rowSums(ag$N * W) / pmax(rowSums(ag$N), 1e-12)
  wl <- W[cbind(S[, "p"], S[, "c"])]
  num <- rowsum(S[, "n"] * s[S[, "r"]] * wl, S[, "p"]); den <- rowsum(S[, "n"], S[, "p"])
  v_total <- rep(NA_real_, P); v_total[as.integer(rownames(num))] <- num / den
  rel <- function(v) if (P < 2) rep(NA_real_, P) else vapply(seq_len(P), function(k) v[k] / median(v[-k], na.rm = TRUE), 0)
  out <- data.table(state = par$state_names, mass = par$state_mass %||% NA_real_,
                    v_design = v_design, v_member = v_member, v_total = v_total,
                    ratio_design = rel(v_design), ratio_member = rel(v_member), ratio_total = rel(v_total))
  lt <- log(tol)
  out[, flag_scale_tier := (!is.na(ratio_design) & abs(log(ratio_design)) > lt) | (!is.na(ratio_total) & abs(log(ratio_total)) > lt)]
  out[, mode := par$mode]
  out
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ------------------------------------------------------------------------------------------------- scoring
# loglik_v2: held-out log-likelihood per window, with the fitted prior.
#   loglik         on the fitted scale (z* if correlation)
#   loglik_z       + log-Jacobian: on the z scale for every fit (comparable across z_scale settings)
#   loglik_tfgroup TF-group-restricted metric (next-steps 1.5.3): log p(z_tfgroup | z_other), mixed over states,
#                  on the z scale; 0 for windows without TF-group variants
#' @rdname em_v2
#' @export
loglik_v2 <- function(wins, Xs, Xp, par, cores = 1) {
  s_all <- exp(drop(Xs %*% par$gamma)); prior_all <- state_prior(Xp, par$A)
  idx <- chunks_of(length(wins), cores)
  res <- mclapply(idx, function(ii) {
    t(vapply(ii, function(i) {
      w <- wins[[i]]; rows <- state_rows(par, w); nf <- which(!w$is_grp); hasf <- any(w$is_grp)
      llf <- w$ll0; lls <- if (hasf && length(nf)) gauss_ll(w$z[nf], 0, w$R[nf, nf, drop = FALSE]) else if (hasf) 0 else w$ll0
      for (p in rows) {
        po <- state_loglik_post(w, prior_mean(par, w, p), prior_var(par, w, p, s_all[i]), par$n, need_post = FALSE)
        llf <- c(llf, po$ll)
        lls <- c(lls, if (hasf && length(nf)) gauss_ll(w$z[nf], po$mean[nf], po$Sigma[nf, nf, drop = FALSE]) else if (hasf) 0 else po$ll)
      }
      lp <- log(prior_all[i, ])
      lse <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }
      full <- lse(lp + llf); sub <- lse(lp + lls)
      c(full, full + sum(w$logjac_j), if (hasf) full - sub + sum(w$logjac_j[w$is_grp]) else 0, sum(w$is_grp))
    }, numeric(4)))
  }, mc.cores = cores)
  M <- do.call(rbind, res)
  data.table(peak = vapply(wins, `[[`, "", "peak"), loglik = M[, 1], loglik_z = M[, 2], loglik_tfgroup = M[, 3], n_tfgroup = M[, 4])
}

# ------------------------------------------------------------------------------------------------- posteriors
# posteriors_v2: per CRE: state probabilities, s_r, local h2 = E[b' R b] (v1 definition), a count of confidently
# opposite-sign pairs in strong LD (R_ij > 0.5, both |post mean / post sd| > 2, opposite signs: an LD-mismatch symptom),
# max |posterior mean|; per variant (want_snp): posterior mean / SD of beta mixed over states.
#' @rdname em_v2
#' @export
posteriors_v2 <- function(wins, Xs, Xp, par, cores = 1, want_snp = FALSE) {
  s_all <- exp(drop(Xs %*% par$gamma)); prior_all <- state_prior(Xp, par$A)
  pn <- if (par$mode == "labels") c("p_null", "p_nonnull") else paste0("p_state", 0:par$P)
  idx <- chunks_of(length(wins), cores)
  res <- mclapply(idx, function(ii) {
    cre <- vector("list", length(ii)); snp <- vector("list", length(ii))
    for (q in seq_along(ii)) {
      i <- ii[q]; w <- wins[[i]]; rows <- state_rows(par, w)
      ll <- w$ll0; mus <- list(); Vs <- list()
      for (p in rows) {
        po <- state_loglik_post(w, prior_mean(par, w, p), prior_var(par, w, p, s_all[i]), par$n)
        ll <- c(ll, po$ll); mus[[length(mus) + 1]] <- po$mu; Vs[[length(Vs) + 1]] <- po$V
      }
      lw <- log(prior_all[i, ]) + ll; g <- exp(lw - max(lw)); g <- g / sum(g)
      Eb  <- Reduce(`+`, Map(function(gk, mu) gk * mu, g[-1], mus))
      Eb2 <- Reduce(`+`, Map(function(gk, mu, V) gk * (mu^2 + diag(V)), g[-1], mus, Vs))
      h2 <- sum(g[-1] * vapply(seq_along(rows), function(k) drop(t(mus[[k]]) %*% w$R %*% mus[[k]]) + sum(w$R * Vs[[k]]), 0))
      sdb <- sqrt(pmax(Eb2 - Eb^2, 0)); tt <- Eb / pmax(sdb, 1e-12); J <- length(w$z)
      opp <- 0L
      if (J > 1) { ij <- which(upper.tri(w$R) & w$R > 0.5, arr.ind = TRUE)
        if (nrow(ij)) opp <- sum(abs(tt[ij[, 1]]) > 2 & abs(tt[ij[, 2]]) > 2 & sign(Eb[ij[, 1]]) != sign(Eb[ij[, 2]])) }
      cre[[q]] <- data.table(peak = w$peak, chrom = w$chrom, J = J, max_abs_z = max(abs(w$z_raw)), s_r = s_all[i],
                             t(setNames(g, pn)), local_h2 = h2, max_abs_post_beta = max(abs(Eb)), n_opp_sign_pairs = opp)
      if (want_snp) snp[[q]] <- data.table(peak = w$peak, snp = w$snp, class = w$cls, delta = w$delta, z = w$z_raw,
                                           post_mean_beta = Eb, post_sd_beta = sdb)
    }
    list(cre = rbindlist(cre), snp = rbindlist(snp))
  }, mc.cores = cores)
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop("posterior worker failed: ", res[[which(bad)[1]]])
  list(cre = rbindlist(lapply(res, `[[`, "cre")), snp = rbindlist(lapply(res, `[[`, "snp")))
}

# ------------------------------------------------------------------------------------------------- tables
param_tables <- function(par) {
  w  <- as.data.table(as.table(par$w)); setnames(w, c("state", "class", "w"))
  w[, n_train_variants := par$n_c[as.character(class)]]
  w[, sigma2_at_median_s := w * exp(par$gamma[1])]           # s_r at all-zero (= average) covariates
  th <- as.data.table(as.table(par$theta)); setnames(th, c("state", "tf_group", "theta"))
  th <- th[tf_group %in% par$tf_groups]
  ga <- data.table(covariate = names(par$gamma), gamma = unname(par$gamma))
  pr <- data.table(covariate = rownames(par$A), par$A)
  list(w = w, theta = th, gamma = ga, prior = pr)
}

# ==========================================================================================================
# Engine run (registry "gaussian_em"). Source: investigation/20261123_train-model/script/02_fit.R (fit + score +
# posteriors; unchanged except that the label groups come from the label source and outputs are returned, not
# written; run_fit() writes them).
# ==========================================================================================================
#' Fit the Gaussian EM (v2) on prepared windows
#'
#' Main entry points of engine \code{gaussian_em}; normally called through \code{run_fit()}.
#' @param wins Windows prepared by \code{prepare_windows_v2}.
#' @param Xs,Xp Design matrices of the effect scale and the state prior (rows = windows).
#' @param spec Model spec from \code{make_spec}.
#' @param seed Random start (programs: seeds <= informative_seeds use the informative starts).
#' @param cores,max_iter,tol,verbose Fitting controls.
#' @param par A fitted model (from \code{fit_em_v2}).
#' @param want_snp Also return per-variant posteriors.
#' @param cfg Config (from read_config).
#' @param d Window object (list with wins, cre, classes, tf_groups).
#' @param label_groups Label groups of the label source (Option 1 rows).
#' @param label_idx Per window, the index of its label in label_groups.
#' @return make_spec: the model spec; prepare_windows_v2: windows with z scale, class index and state-0
#'   log-likelihood; fit_em_v2: the fitted parameters; loglik_v2: held-out log-likelihood per window;
#'   posteriors_v2: per-CRE (and per-variant) posteriors.
#' @name em_v2
NULL

engine_gaussian_em_run <- function(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke) {
  lab <- label_source(cfg)
  d$cre[, label := lab$assign(d$cre)]                    # programs mode: an annotation only (never in the fit; check_no_labels)
  ref <- label_reference(lab, d$cre$label)               # reference of the label one-hot: the largest group unless configured
  spec <- make_spec(cfg, d, lab$groups)
  Xs_all <- build_design(d$cre, cfg$scale$covariates, include_labels = FALSE, label_groups = lab$groups, ref_label = ref)
  Xp_all <- build_design(d$cre, cfg$prior$covariates, include_labels = isTRUE(cfg$prior$include_labels) && spec$mode != "none",
                         label_groups = lab$groups, ref_label = ref)
  lab_all <- match(d$cre$label, lab$groups)
  w_tr <- prepare_windows_v2(d$wins[tr], spec, lab_all[tr]); w_te <- prepare_windows_v2(d$wins[te], spec, lab_all[te])
  cat("windows", d$settings$windows_id, "| mode", spec$mode, "| states", spec$P, "| z scale", spec$z_scale,
      "| train", length(w_tr), "| test", length(w_te), "\n")
  cat("scale covariates:", colnames(Xs_all), "\nprior covariates:", colnames(Xp_all), "\n")
  # [2026-11-25] states.init_from: start from a fitted model of the SAME run and split (no information from the test
  # chromosome), e.g. {model: encode, seed: 1} -> <fits>/<run>_encode_<split>_seed1/params.rds
  init_ref <- NULL; ifr <- spec$init_from
  if (!is.null(ifr) && !identical(ifr, "none")) {
    im <- if (is.list(ifr)) ifr$model else as.character(ifr); iseed <- if (is.list(ifr) && !is.null(ifr$seed)) ifr$seed else 1
    sp <- cfg$current_split %||% stop("states.init_from needs the split: run the fit through run_fit()")
    f <- file.path(cfg$paths$fits, paste0(cfg$run_name, "_", im, "_", sp, "_seed", iseed, if (isTRUE(smoke)) "_smoke" else ""), "params.rds")
    if (!file.exists(f)) stop("states.init_from: reference fit not found: ", f, " -- fit model '", im, "' on split ", sp, " first", call. = FALSE)
    init_ref <- readRDS(f); cat("start from the fitted", im, "model:", f, "\n")
  }
  par <- fit_em_v2(w_tr, Xs_all[tr, , drop = FALSE], Xp_all[tr, , drop = FALSE], spec, seed = seed, cores = cores,
                   max_iter = max_iter, tol = cfg$fit$tol, init_ref = init_ref)
  ll_te <- loglik_v2(w_te, Xs_all[te, , drop = FALSE], Xp_all[te, , drop = FALSE], par, cores = cores)
  st <- par$scale_tier
  summ <- list(mode = spec$mode, K = spec$K, n_state_rows = spec$P, z_scale = spec$z_scale,
               informative_start = par$informative_start, iterations = par$iterations, converged = par$converged,
               stop_reason = par$stop_reason %||% NA_character_, objective_train = par$objective_train %||% NA_real_,
               n_backtracks = par$n_backtracks %||% NA_integer_, n_block_rejections = par$n_block_rejections %||% NA_integer_,
               init_from = if (is.null(init_ref)) "none" else (if (is.list(ifr)) paste0(ifr$model, "_seed", ifr$seed %||% 1) else as.character(ifr)),
               last_step = if (par$iterations > 1) diff(utils::tail(par$trace, 2)) else NA_real_,
               loglik_train = par$loglik_train, loglik_test = sum(ll_te$loglik), loglik_test_z = sum(ll_te$loglik_z),
               loglik_test_z_per_cre = mean(ll_te$loglik_z), loglik_tfgroup_test_z = sum(ll_te$loglik_tfgroup),
               n_test_with_tfgroup = sum(ll_te$n_tfgroup > 0),
               share_nonnull_train = mean(1 - par$G_train[, 1]), any_scale_tier_flag = any(st$flag_scale_tier),
               label_reference = if (any(grepl("^label_", c(colnames(Xs_all), colnames(Xp_all))))) ref else NA_character_)
  # [flags 2026-11-24] weights at their bounds (free TF-group / class cells only)
  fw <- par$w[, setdiff(which(par$n_c > 0), par$ref), drop = FALSE]
  summ$n_w_at_max <- sum(fw >= spec$w_max * (1 - 1e-9)); summ$n_w_at_min <- sum(fw <= spec$w_min * (1 + 1e-9))
  summ$max_w <- max(fw)
  pt <- param_tables(par)
  # posteriors for every fitted CRE (train + test; in smoke mode the sampled ones): needed for the state x label tables
  ia <- sort(c(tr, te))
  w_all <- c(w_tr, w_te)[order(c(tr, te))]
  po <- posteriors_v2(w_all, Xs_all[ia, , drop = FALSE], Xp_all[ia, , drop = FALSE], par, cores = cores, want_snp = posteriors)
  po$cre[, `:=`(label = d$cre$label[ia], openness = d$cre$openness[ia], split = data.table::fifelse(te_all[ia], "test", "train"))]
  cat("CREs with local h2 > 1:", sum(po$cre$local_h2 > 1), "| with >= 1 opposite-sign LD pair:", sum(po$cre$n_opp_sign_pairs > 0), "\n")
  summ$n_cre_local_h2_gt1 <- sum(po$cre$local_h2 > 1); summ$n_cre_opp_sign_pairs <- sum(po$cre$n_opp_sign_pairs > 0)
  if (!is.null(po$snp) && "post_mean_beta" %in% names(po$snp)) summ$n_snp_abs_beta_gt1 <- sum(abs(po$snp$post_mean_beta) > 1)
  # [tier alarm 2026-11-25] are the states differences of SIZE rather than of TF composition?
  #   tier_budget_ratio   max / min over state rows of sum_c n_c w_pc over the budget classes (must be 1 under the
  #                       equal-total constraint; > 1.001 means the constraint failed)
  #   tier_max_rho_*      largest |Spearman| between a non-null state's posterior and the CRE's openness, strongest |z|
  #                       and local h2 (all CREs scored); high values mean states sort CREs by loudness, not by TFs
  free_c <- setdiff(which(par$n_c > 0), par$ref)
  cons_c <- if (isTRUE(par$shared_nontf_w)) intersect(free_c, par$grp_cols) else free_c
  bud <- drop(par$w[, cons_c, drop = FALSE] %*% par$n_c[cons_c])
  summ$tier_budget_ratio <- if (spec$P > 1) max(bud) / min(bud) else 1
  pcols <- grep("^p_state[1-9][0-9]*$", names(po$cre), value = TRUE)
  rho_max <- function(v) if (!length(pcols)) NA_real_ else
    max(abs(vapply(pcols, function(cn) suppressWarnings(stats::cor(po$cre[[cn]], v, method = "spearman", use = "complete.obs")), 0)), na.rm = TRUE)
  if (spec$mode == "programs") {
    summ$tier_max_rho_openness <- rho_max(po$cre$openness)
    summ$tier_max_rho_max_abs_z <- rho_max(po$cre$max_abs_z)
    summ$tier_max_rho_local_h2 <- rho_max(po$cre$local_h2)
  }
  # [state sizes 2026-11-26; next-steps 1.4a-3 step A] measured, never constrained: share, support (CREs with a clear
  # TF-word signal), distinctness from the nearest state. Thresholds are reporting lines (states.size_alarm), not rules.
  sz <- NULL
  if (spec$mode == "programs" && spec$P > 1) {
    informative <- vapply(d$wins[tr], function(x) any(abs(x$z) >= 3 & x$cls %in% d$tf_groups), TRUE)
    sz <- state_size_table(par, par$G_train, informative)
    al <- size_alarm_limits(cfg$states$size_alarm)
    summ$state_min_share <- min(sz$share); summ$state_max_share <- max(sz$share)
    summ$state_min_support <- min(sz$support); summ$state_min_nearest_logw_rms <- min(sz$nearest_logw_rms)
    bad <- sz[share < al$min_share | share > al$max_share | support < al$min_support | nearest_logw_rms < al$min_nearest_rms]
    summ$state_size_alarm <- nrow(bad) > 0
    if (nrow(bad)) cat("WARNING: state-size alarm -- ", paste(sprintf("%s (share %.3f, support %.0f, nearest %s at %.3f)",
        bad$state, bad$share, bad$support, bad$nearest, bad$nearest_logw_rms), collapse = "; "),
        ". Check state_sizes.tsv; consider K - 1 (next-steps 1.4a-3).\n", sep = "")
  }
  if (isTRUE(summ$any_scale_tier_flag) || summ$tier_budget_ratio > 1.001)
    cat("WARNING: tier alarm -- a state differs in SIZE from the others (scale_tier.tsv flag_scale_tier; budget ratio ",
        signif(summ$tier_budget_ratio, 4), "). Do not interpret the states before checking.\n", sep = "")
  list(summary = summ, params = par[setdiff(names(par), "G_train")],
       tables = list(w = pt$w, theta = pt$theta, gamma = pt$gamma, prior_coef = pt$prior, scale_tier = st, state_sizes = sz %||% data.table::data.table(),
                     trace = data.table(iteration = seq_along(par$trace), loglik = par$trace,
                                        objective = par$trace_objective %||% rep(NA_real_, length(par$trace)))),
       test_loglik = ll_te, cre_states = po$cre, snp_posteriors = if (posteriors) po$snp else NULL)
}

register_builtin_em_v2 <- function() {
  register_module("engine", "gaussian_em", list(
    description = "v2 Gaussian EM: beta ~ N(theta[state,tf_group] delta, s_r w[state,class]), RSS likelihood, CRE-state module",
    run = engine_gaussian_em_run))
}
