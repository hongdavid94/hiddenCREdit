# ==========================================================================================================
# engine_susie.R -- MODULE 5, engine "susie_rss": sparse fine-mapping of each window with SuSiE-RSS, on the same
# windows (z, R from module 2, n) as the Gaussian EM.
# Source: investigation/20261123_generate-finemapped-caQTL/script/03_finemap.R, arm A3/A4 call:
#   susie_rss(z = z, R = R_lambda, n = 93, L = min(10, J)), estimate_s_rss(z, R, n), susieR 0.14.2 defaults
#   (prior variance estimated, 95% credible sets with purity >= 0.5, max 100 iterations); errors and warnings are
#   captured per window; a "null fit" (every PIP < 1e-6) has no lead.
# Differences from the source: one window = one CRE window of module 3 (the source fine-mapped Kosoy's cis set per
# fine-mapped peak); R comes already shrunk from the window file. The optional TF prior (susie.prior_weights, prior
# inclusion weight per variant class) is NEW and has not been used in any run; the default "none" is the baseline
# "SuSiE-RSS without TF prior".
# The CRE-state module (states) does not enter SuSiE; a labels/programs config is accepted but the states are ignored.
# ==========================================================================================================

# run one expression, capturing errors (as a "fit_error") and warnings/messages (03_finemap.R::run_fit)
susie_capture <- function(expr) {
  w <- character(0)
  f <- withCallingHandlers(tryCatch(expr, error = function(e) structure(list(msg = conditionMessage(e)), class = "fit_error")),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
                           message = function(x) { w <<- c(w, trimws(conditionMessage(x))); invokeRestart("muffleMessage") })
  list(fit = f, warn = paste(unique(substr(w, 1, 80)), collapse = " | "))
}

#' Fine-map one window with SuSiE-RSS
#'
#' @param w A window (z on the z scale, R shrunk, cls, snp, peak).
#' @param n Sample size passed to susie_rss (93); NULL = z only (susieR then assumes a large n).
#' @param L Maximum number of single effects (10; capped at J).
#' @param coverage,min_abs_corr Credible-set coverage (0.95) and purity (0.5).
#' @param max_iter Maximum IBSS iterations (100).
#' @param estimate_s TRUE: also estimate_s_rss (LD-z inconsistency).
#' @param prior_weights Optional prior inclusion weight per variant (NULL = uniform).
#' @return list(cre = one-row data.table, snp = per-variant data.table).
#' @export
fit_susie_window <- function(w, n = 93, L = 10, coverage = 0.95, min_abs_corr = 0.5, max_iter = 100,
                             estimate_s = TRUE, prior_weights = NULL) {
  if (!requireNamespace("susieR", quietly = TRUE)) stop("engine susie_rss needs the R package susieR")
  J <- length(w$z); z <- w$z; R <- w$R
  ok <- validate_window(w)
  s_rss <- if (ok && estimate_s) tryCatch(suppressMessages(suppressWarnings(
    if (is.null(n)) susieR::estimate_s_rss(z, R) else susieR::estimate_s_rss(z, R, n = n))), error = function(e) NA_real_) else NA_real_
  args <- list(z = z, R = R, L = min(L, J), coverage = coverage, min_abs_corr = min_abs_corr, max_iter = max_iter)
  if (!is.null(n)) args$n <- n
  if (!is.null(prior_weights)) args$prior_weights <- prior_weights
  f <- if (ok) susie_capture(do.call(susieR::susie_rss, args)) else
    list(fit = structure(list(msg = "validate_window failed"), class = "fit_error"), warn = "")
  fit <- f$fit; err <- inherits(fit, "fit_error")
  pip <- if (err) rep(NA_real_, J) else as.numeric(fit$pip)
  pm <- if (err) rep(NA_real_, J) else as.numeric(susieR::susie_get_posterior_mean(fit))
  psd <- if (err) rep(NA_real_, J) else as.numeric(susieR::susie_get_posterior_sd(fit))
  cs <- if (err) list() else fit$sets$cs
  csi <- rep(NA_integer_, J); for (i in seq_along(cs)) csi[cs[[i]]] <- ifelse(is.na(csi[cs[[i]]]), i, csi[cs[[i]]])
  null_fit <- !err && max(pip) < 1e-6                     # every effect has prior variance 0: no signal claimed
  lead <- if (err || null_fit) NA_integer_ else which.max(pip)
  cre <- data.table::data.table(peak = w$peak, chrom = w$chrom, J = J, valid = ok, error = if (err) fit$msg else "",
    warnings = f$warn, null_fit = null_fit, lead_snp = if (is.na(lead)) NA_character_ else w$snp[lead],
    lead_pip = if (err) NA_real_ else max(pip), n_cs = length(cs), cs_sizes = paste(lengths(cs), collapse = ","),
    cs_purity_min = if (!err && length(cs)) paste(signif(fit$sets$purity$min.abs.corr, 3), collapse = ",") else "",
    converged = if (err) NA else isTRUE(fit$converged), niter = if (err) NA_integer_ else fit$niter,
    V = if (err) NA_character_ else paste(signif(fit$V[fit$V > 0], 4), collapse = ","), s_rss = s_rss,
    max_abs_z = max(abs(z)))
  snp <- data.table::data.table(peak = w$peak, snp = w$snp, class = w$cls, delta = w$delta, z = z, pip = pip, cs = csi,
                                post_mean_beta = pm, post_sd_beta = psd)
  list(cre = cre, snp = snp)
}

susie_prior_weights <- function(cfg, w) {
  pw <- cfg$susie$prior_weights
  if (is.null(pw) || identical(pw, "none")) return(NULL)
  pw <- unlist(pw); v <- pw[w$cls]; v[is.na(v)] <- 1
  as.numeric(v)
}

# engine run: every window (train + test; SuSiE has no training step). No held-out likelihood.
engine_susie_run <- function(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke) {
  if (!requireNamespace("susieR", quietly = TRUE)) stop("engine susie_rss needs the R package susieR (not installed)")
  if (cfg$states$mode != "none") message("engine susie_rss: states.mode = ", cfg$states$mode, " is ignored (SuSiE has no CRE states)")
  sc <- cfg$susie; ia <- sort(c(tr, te))
  n <- if (isTRUE(sc$use_n)) cfg$likelihood$n_eff else NULL
  res <- parallel::mclapply(chunks_of(length(ia), cores), function(ii) lapply(ia[ii], function(i) {
    w <- d$wins[[i]]
    fit_susie_window(w, n = n, L = sc$L, coverage = sc$coverage, min_abs_corr = sc$min_abs_corr,
                     max_iter = if (smoke) min(10, sc$max_iter) else sc$max_iter,
                     estimate_s = isTRUE(sc$estimate_s_rss), prior_weights = susie_prior_weights(cfg, w))
  }), mc.cores = cores)
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop("SuSiE worker failed: ", res[[which(bad)[1]]])
  res <- unlist(res, recursive = FALSE)
  cre <- data.table::rbindlist(lapply(res, `[[`, "cre")); snp <- data.table::rbindlist(lapply(res, `[[`, "snp"))
  cre[, split := data.table::fifelse(te_all[ia], "test", "train")]
  summ <- list(n_windows = nrow(cre), n_errors = sum(nzchar(cre$error)), share_null_fit = mean(cre$null_fit, na.rm = TRUE),
               share_ge1_cs = mean(cre$n_cs >= 1), share_ge2_cs = mean(cre$n_cs >= 2),
               median_s_rss = stats::median(cre$s_rss, na.rm = TRUE), L = sc$L, use_n = isTRUE(sc$use_n),
               prior_weights = if (identical(sc$prior_weights, "none")) "none" else "class")
  list(summary = summ, params = list(susie = sc, n = n), tables = list(), test_loglik = NULL,
       cre_states = cre, snp_posteriors = snp)
}

register_builtin_susie <- function() {
  register_module("engine", "susie_rss", list(
    description = "SuSiE-RSS per window (L = 10, n = 93, estimate_s_rss); no TF prior unless susie.prior_weights is set",
    run = engine_susie_run, always_posteriors = TRUE))
}
