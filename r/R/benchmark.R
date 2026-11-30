# ==========================================================================================================
# benchmark.R -- MODULE 6 (benchmark): baselines, metrics and the hook for external datasets.
#
# Sources of the metrics (definitions kept):
#   investigation/20261123_generate-finemapped-caQTL/script/04_compare.R  top-variant agreement with ties (top_hit),
#       rank of the reference top, credible-set Jaccard, PIP vs PP (Pearson, Spearman), the ABF prior W that Kosoy's
#       PPs imply (log PP linear in z^2/2), lead |r|.
#   investigation/20261123_train-model/script/03_summarize.R  paired held-out log-likelihood difference with a 5-Mb
#       genome-block bootstrap.
#   investigation/20261122_validation_common/ (README, BRIEF.md)  the baselines (top-|z|, top-|z| inside the peak,
#       motif-delta sign) and the allele conventions (everything on the hg38 ALT allele).
#
# Baselines (registry "baseline"): top_z, top_z_in_peak, abf (Kosoy-style single-causal ABF, W = 5.70), susie_noprior.
# The one-state model is the run config "none" (states.mode = none) and is compared through summarize_fits().
# Held-out chromosomes: the config's split section (chr8 + chr9; chr3 + chr5 + chr11).
# External datasets (registry "external"): none bundled; see register_external_dataset() and docs/modules.md.
# ==========================================================================================================

# ---- per-variant prediction table (the common currency of module 6) ---------------------------------------
# pred: data.table(peak, snp, score) where a larger score = more likely causal; optional: pip, cs, beta (signed, ALT).
# leads: every variant at the window's maximum score (ties kept).

#' Lead variants of a prediction table (ties kept)
#' @param pred data.table(peak, snp, score).
#' @param tol Tolerance for ties.
#' @return data.table(peak, snp) with every tied lead.
#' @export
lead_variants <- function(pred, tol = 1e-10) {
  p <- data.table::as.data.table(pred)[is.finite(score)]
  p[, .SD[score >= max(score) - tol], by = peak][, list(peak, snp)]
}

#' Top-variant agreement with a reference
#'
#' top_hit = share of the method's tied leads that are reference top variants (ties counted fractionally), per window.
#' Reported over all windows (a window where the reference top is not among the method's variants, or the method has
#' no lead, counts 0) and over evaluable windows.
#' @param pred_leads data.table(peak, snp): the method's leads (ties kept).
#' @param ref_leads data.table(peak, snp): the reference top variants (ties kept).
#' @param universe Optional data.table(peak, snp) of the method's variants (for "evaluable").
#' @return list(per_window, top_hit_all, top_hit_evaluable, n_evaluable).
#' @export
top_variant_agreement <- function(pred_leads, ref_leads, universe = NULL) {
  pl <- data.table::as.data.table(pred_leads); rl <- data.table::as.data.table(ref_leads)
  pk <- unique(rl$peak)
  per <- data.table::rbindlist(lapply(pk, function(p) {
    l <- pl[peak == p]$snp; r <- rl[peak == p]$snp
    ev <- if (is.null(universe)) TRUE else any(r %in% universe[peak == p]$snp)
    data.table::data.table(peak = p, n_lead = length(l), top_hit = if (length(l)) mean(l %in% r) else NA_real_, evaluable = ev)
  }))
  per[, top_hit_all := data.table::fifelse(is.na(top_hit), 0, top_hit)]
  list(per_window = per, top_hit_all = mean(per$top_hit_all),
       top_hit_evaluable = mean(per[evaluable & !is.na(top_hit)]$top_hit), n_evaluable = sum(per$evaluable & !is.na(per$top_hit)))
}

#' Rank of the reference top variant in a method's order
#' @param pred data.table(peak, snp, score).
#' @param ref_leads data.table(peak, snp).
#' @return data.table(peak, rank) (1 = the method's lead; NA if absent).
#' @export
rank_of_reference <- function(pred, ref_leads) {
  p <- data.table::as.data.table(pred); rl <- data.table::as.data.table(ref_leads)
  p[, rk := rank(-score, ties.method = "min"), by = peak]
  m <- merge(rl, p[, list(peak, snp, rk)], by = c("peak", "snp"), all.x = TRUE)
  m[, list(rank = if (all(is.na(rk))) NA_integer_ else as.integer(min(rk, na.rm = TRUE))), by = peak]
}

#' Credible set from PIPs (or posterior probabilities)
#' @param pip Numeric vector (one window).
#' @param coverage Coverage (0.95).
#' @return Indices of the credible set (largest first until the cumulative sum reaches coverage).
#' @export
credible_set <- function(pip, coverage = 0.95) { o <- order(-pip); o[seq_len(which(cumsum(pip[o]) >= coverage)[1])] }

#' Jaccard index of two credible sets
#' @param a,b Character vectors of variant ids.
#' @return |a and b| / |a or b| (0 if a is empty).
#' @export
cs_jaccard <- function(a, b) if (length(a)) length(intersect(a, b)) / length(union(a, b)) else 0

#' PIP vs reference PP
#' @param pred data.table(peak, snp, pip).
#' @param ref data.table(peak, snp, PP).
#' @return data.table(n_pairs, pearson, spearman) over the reference variants present in pred.
#' @export
pip_vs_pp <- function(pred, ref) {
  m <- merge(data.table::as.data.table(pred)[, list(peak, snp, pip)], data.table::as.data.table(ref)[, list(peak, snp, PP)], by = c("peak", "snp"))
  data.table::data.table(n_pairs = nrow(m), pearson = if (nrow(m) > 2) stats::cor(m$pip, m$PP) else NA_real_,
                         spearman = if (nrow(m) > 2) stats::cor(m$pip, m$PP, method = "spearman") else NA_real_)
}

#' Single-causal approximate Bayes factor fine-mapping (Kosoy-style)
#'
#' One causal variant per window, no LD: PP_j proportional to exp(r z_j^2 / 2), r = W / (W + 1), W = prior variance on
#' the z scale. Kosoy's released fine-mapping fits this with W = 5.70 on the meta z in every peak (log PP linear in
#' z^2/2 with r^2 = 1; 04_compare.R).
#' @param z Numeric z vector (one window).
#' @param W Prior variance on the z scale (5.70).
#' @return Posterior probabilities (sum 1).
#' @export
abf_pp <- function(z, W = 5.70) { r <- W / (W + 1); l <- r * z^2 / 2; e <- exp(l - max(l)); e / sum(e) }

#' Prior variance W implied by single-causal PPs
#' @param z,pp z and PP of one window (>= 3 variants).
#' @return W = r / (1 - r) from the slope r of log PP on z^2/2, and the fit r^2.
#' @export
implied_abf_W <- function(z, pp) {
  ok <- is.finite(z) & pp > 0
  if (sum(ok) < 3 || stats::var(z[ok]^2) == 0) return(c(W = NA_real_, r2 = NA_real_))
  f <- stats::lm(log(pp[ok]) ~ I(z[ok]^2 / 2)); r <- unname(stats::coef(f)[2])
  c(W = r / (1 - r), r2 = suppressWarnings(summary(f)$r.squared))
}

#' Direction agreement between a predicted and an observed effect
#' @param pred_sign,obs_sign Numeric (signs are taken).
#' @return list(n, concordance).
#' @export
direction_concordance <- function(pred_sign, obs_sign) {
  ok <- is.finite(pred_sign) & is.finite(obs_sign) & pred_sign != 0 & obs_sign != 0
  list(n = sum(ok), concordance = if (any(ok)) mean(sign(pred_sign[ok]) == sign(obs_sign[ok])) else NA_real_)
}

#' Paired held-out log-likelihood difference with a genome-block bootstrap
#'
#' Same test CREs only (same window file and split). Source: train-model 03_summarize.R.
#' @param ll_fit,ll_ref data.table(peak, loglik_z, loglik_tfgroup) per test CRE.
#' @param cre data.table(peak, chrom, centre).
#' @param block Block size (5 Mb).
#' @param B Bootstrap replicates (500).
#' @return One-row data.table (n_test, diff, CI, TF-group-restricted diff and CI).
#' @export
heldout_difference <- function(ll_fit, ll_ref, cre, block = 5e6, B = 500L) {
  x <- merge(data.table::as.data.table(ll_fit)[, list(peak, l1 = loglik_z, f1 = loglik_tfgroup)],
             data.table::as.data.table(ll_ref)[, list(peak, l0 = loglik_z, f0 = loglik_tfgroup)], by = "peak")
  cr <- data.table::as.data.table(cre)
  x[cr, block := paste0(i.chrom, ":", floor(i.centre / block)), on = "peak"]
  bl <- x[, list(d = sum(l1 - l0), df = sum(f1 - f0)), by = block]
  q <- function(v, p) if (any(!is.finite(v))) NA_real_ else stats::quantile(v, p, names = FALSE)
  bt <- replicate(B, { i <- sample(nrow(bl), replace = TRUE); c(sum(bl$d[i]), sum(bl$df[i])) })
  data.table::data.table(n_test = nrow(x), loglik_test_z = sum(x$l1), loglik_tfgroup_test_z = sum(x$f1),
                         diff_vs_ref = sum(x$l1 - x$l0), diff_lo = q(bt[1, ], 0.025), diff_hi = q(bt[1, ], 0.975),
                         diff_tfgroup_vs_ref = sum(x$f1 - x$f0), diff_tfgroup_lo = q(bt[2, ], 0.025), diff_tfgroup_hi = q(bt[2, ], 0.975))
}

# ---- baselines (registry) ------------------------------------------------------------------------------------
# snps: data.table(peak, snp, z, in_peak[, ...]) -> data.table(peak, snp, score, pip?)
register_builtin_baselines <- function() {
  register_module("baseline", "top_z", list(
    description = "the variant with the largest |z| in the window",
    lead = function(snps, ...) data.table::as.data.table(snps)[, list(peak, snp, score = abs(z))]))
  register_module("baseline", "top_z_in_peak", list(
    description = "the variant with the largest |z| inside the peak body (no lead if none is inside)",
    lead = function(snps, ...) data.table::as.data.table(snps)[, list(peak, snp, score = data.table::fifelse(in_peak, abs(z), -Inf))]))
  register_module("baseline", "abf", list(
    description = "single-causal ABF on the window's z (Kosoy-style; W = benchmark.abf_W, 5.70)",
    lead = function(snps, W = 5.70, ...) data.table::as.data.table(snps)[, list(snp, score = abf_pp(z, W), pip = abf_pp(z, W)), by = peak]))
  register_module("baseline", "susie_noprior", list(
    description = "SuSiE-RSS without a TF prior (needs the window file: use the susie_rss engine run's snp_posteriors)",
    lead = function(snps, ...) {
      if (!"pip" %in% names(snps)) stop("susie_noprior: pass the snp_posteriors of an engine susie_rss run (prior_weights none)")
      data.table::as.data.table(snps)[, list(peak, snp, score = pip, pip)]
    }))
}

#' Variant table of a window file (z, class, delta, in_peak per variant)
#' @param d Window object.
#' @return data.table(peak, chrom, snp, pos, z, class, delta, in_peak).
#' @export
window_snps <- function(d) {
  data.table::rbindlist(lapply(d$wins, function(w) data.table::data.table(peak = w$peak, chrom = w$chrom, snp = w$snp,
    pos = w$pos, z = w$z, class = w$cls, delta = w$delta, in_peak = w$in_peak)))
}

# ---- external datasets (registry "external") ---------------------------------------------------------------
# Schema of an external table (one row per variant, or per (peak, variant)):
#   snp_key   chrom:pos:REF:ALT on hg38, or chrom/pos/ref/alt columns
#   effect    signed effect of the dataset's effect allele (beta, log fold change, allelic imbalance direction)
#   effect_allele  the allele `effect` refers to (flipped to hg38 ALT by harmonize_alleles)
#   p | fdr   optional significance; lead (logical) optional: the dataset's own lead per locus; peak optional
# Planned datasets (not bundled): Alasoo 2018 macrophage caQTL, ADASTRA / UDACHA allele-specific binding/accessibility,
# MiGA microglia eQTL, WTC11 allele-specific ATAC.

#' Register an external validation dataset
#'
#' @param name Dataset name (used in \code{benchmark.external} of the config).
#' @param loader Function(...) returning a data.table in the external schema (see \code{docs/modules.md}).
#' @param description One line.
#' @return Invisibly, the implementation.
#' @export
register_external_dataset <- function(name, loader, description = "") {
  register_module("external", name, list(load = loader, description = description))
}

#' Harmonize an external table to the hg38 ALT allele
#'
#' Matches on chrom, pos and the unordered allele pair, flips the sign of \code{effect} when the effect allele is REF,
#' and drops strand-ambiguous A/T and C/G variants unless \code{keep_ambiguous}.
#' @param ext External table (snp_key or chrom/pos/ref/alt; effect; effect_allele).
#' @param snps Model variants: data.table(snp) with snp = chrom:pos:REF:ALT.
#' @param keep_ambiguous Keep A/T and C/G variants.
#' @return ext with columns snp (model id) and effect_alt (effect of the hg38 ALT allele).
#' @export
harmonize_alleles <- function(ext, snps, keep_ambiguous = FALSE) {
  e <- data.table::copy(data.table::as.data.table(ext))
  if (!all(c("chrom", "pos", "ref", "alt") %in% names(e)))
    e[, c("chrom", "pos", "ref", "alt") := data.table::tstrsplit(snp_key, ":", fixed = TRUE)]
  e[, pos := as.integer(pos)]
  pair <- function(a, b) ifelse(a < b, paste0(a, ":", b), paste0(b, ":", a))
  s <- unique(data.table::as.data.table(snps)[, list(snp)])
  s[, c("chrom", "pos", "ref", "alt") := data.table::tstrsplit(snp, ":", fixed = TRUE)][, pos := as.integer(pos)]
  s[, key := paste0(chrom, ":", pos, ":", pair(ref, alt))]
  e[, key := paste0(chrom, ":", pos, ":", pair(ref, alt))]
  amb <- function(a, b) paste0(a, b) %in% c("AT", "TA", "CG", "GC")
  m <- merge(e, s[, list(key, snp, m_ref = ref, m_alt = alt)], by = "key")
  if (!keep_ambiguous) m <- m[!amb(m_ref, m_alt)]
  ea <- if ("effect_allele" %in% names(m)) m$effect_allele else m$alt
  m[, effect_alt := data.table::fifelse(ea == m_alt, effect, data.table::fifelse(ea == m_ref, -effect, NA_real_))]
  m[!is.na(effect_alt)]
}

#' Score a prediction against an external dataset
#'
#' Direction concordance of the predicted sign (beta, or z for baselines) with the external effect, on the method's
#' lead variants and on all variants; and, if the dataset flags its own leads, the share of method leads among them.
#' @param pred data.table(peak, snp, score[, beta]) with leads defined by score.
#' @param ext Harmonized external table (from \code{harmonize_alleles}).
#' @return One-row data.table.
#' @export
benchmark_external <- function(pred, ext) {
  p <- data.table::as.data.table(pred); e <- data.table::as.data.table(ext)
  if (!"beta" %in% names(p)) p[, beta := NA_real_]
  ld <- lead_variants(p)[, is_lead := TRUE]
  p <- merge(p, ld, by = c("peak", "snp"), all.x = TRUE)[is.na(is_lead), is_lead := FALSE]
  m <- merge(p, e[, list(snp, effect_alt, ext_lead = if ("lead" %in% names(e)) lead else NA)], by = "snp")
  dl <- direction_concordance(m[is_lead == TRUE]$beta, m[is_lead == TRUE]$effect_alt)
  da <- direction_concordance(m$beta, m$effect_alt)
  data.table::data.table(n_variants_matched = nrow(m), n_leads_matched = sum(m$is_lead),
                         lead_direction_n = dl$n, lead_direction_concordance = dl$concordance,
                         all_direction_n = da$n, all_direction_concordance = da$concordance,
                         lead_is_external_lead = if (all(is.na(m$ext_lead))) NA_real_ else mean(m[is_lead == TRUE]$ext_lead %in% TRUE))
}

#' Read Kosoy's released fine-mapping as a reference
#'
#' @param file Kosoy fine-mapping text file (Chr, Gene = peak, eQTL_order, Variant = rsID, Non-effect_allele,
#'   effect_allele, direction, PP). The \code{direction} column is not used (it is wrong in 2,109 peaks).
#' @param variants Kosoy variant table (parquet or data.table: snp = rsID, chrom, pos, a1, a2) for positions.
#' @return data.table(peak, rsid, key = chrom:pos:allele pair, PP), peaks with PP = nan dropped.
#' @export
read_kosoy_finemap <- function(file, variants) {
  fm <- data.table::fread(file, na.strings = c("NA", "nan", "-nan"))
  data.table::setnames(fm, c("chr", "peak", "order", "rsid", "nea", "ea", "direction", "PP"))
  bad <- fm[is.na(PP), unique(peak)]; fm <- fm[!peak %in% bad]
  va <- if (is.character(variants)) read_parquet_cols(variants, c("snp", "chrom", "pos", "a1", "a2")) else data.table::as.data.table(variants)
  pair <- function(a, b) ifelse(a < b, paste0(a, ":", b), paste0(b, ":", a))
  va[, ap := pair(a1, a2)]
  va <- va[!(duplicated(va, by = c("snp", "ap")) | duplicated(va, by = c("snp", "ap"), fromLast = TRUE))]
  fm[, ap := pair(nea, ea)]
  fm[va, `:=`(pos = i.pos, chrom = i.chrom), on = c(rsid = "snp", ap = "ap")]
  fm[, key := data.table::fifelse(is.na(pos), NA_character_, paste0(chrom, ":", pos, ":", ap))]
  fm[, list(peak, rsid, key, PP)]
}

# model snp id chrom:pos:REF:ALT -> chrom:pos:allele pair (to match Kosoy keys)
pair_key <- function(snp) {
  x <- data.table::tstrsplit(snp, ":", fixed = TRUE)
  paste0(x[[1]], ":", x[[2]], ":", ifelse(x[[3]] < x[[4]], paste0(x[[3]], ":", x[[4]]), paste0(x[[4]], ":", x[[3]])))
}

# ---- one benchmark run ---------------------------------------------------------------------------------------
#' Run module 6 on one window file
#'
#' Compares every method (fits of this window file with per-variant posteriors, and the configured baselines) with the
#' reference: the simulation truth when the window file is simulated, Kosoy's released fine-mapping when
#' \code{benchmark.kosoy_finemap: true}, and every registered external dataset listed in \code{benchmark.external}.
#' @param cfg Config.
#' @param fits Fit folders to include (default: every fit of this window file with snp_posteriors.tsv.gz).
#' @return list(methods = per-method agreement table, external = external results); also written to paths$table.
#' @export
run_benchmark <- function(cfg, fits = NULL) {
  ensure_dirs(cfg)
  d <- readRDS(windows_file(cfg))
  snps <- window_snps(d)
  methods <- list()
  for (b in unlist(cfg$benchmark$baselines)) {
    if (b == "susie_noprior") next                         # comes from a susie_rss fit below
    methods[[b]] <- get_module("baseline", b)$lead(snps, W = cfg$benchmark$abf_W)
  }
  dirs <- if (is.null(fits)) list.dirs(cfg$paths$fits, recursive = FALSE) else fits
  for (f in dirs) {
    sf <- file.path(f, "snp_posteriors.tsv.gz"); sm <- file.path(f, "summary.tsv")
    if (!file.exists(sf) || !file.exists(sm)) next
    s <- data.table::fread(sm)
    if (!identical(s$windows_id[1], d$settings$windows_id)) next
    po <- data.table::fread(sf)
    if ("pip" %in% names(po)) methods[[basename(f)]] <- po[, list(peak, snp, score = pip, pip, beta = post_mean_beta)]
    else methods[[basename(f)]] <- po[, list(peak, snp, score = abs(post_mean_beta / pmax(post_sd_beta, 1e-12)), beta = post_mean_beta)]
  }
  if (!length(methods)) stop("nothing to benchmark")
  ref <- NULL; ref_name <- NULL; ref_pp <- NULL
  if (!is.null(d$truth)) {                                 # simulation: the true causal = largest |beta| in active windows
    tv <- d$truth$variants[active == TRUE]
    ref <- tv[, .SD[abs(beta) >= max(abs(beta)) - 1e-12], by = peak][, list(peak, snp)]; ref_name <- "simulation truth (largest |beta|)"
  } else if (isTRUE(cfg$benchmark$kosoy_finemap)) {
    fm <- read_kosoy_finemap(need_path(cfg, "kosoy_finemap"), need_path(cfg, "kosoy_variants"))
    snps[, key := pair_key(snp)]
    fm <- merge(fm[!is.na(key)], unique(snps[, list(peak, key, snp)]), by = c("peak", "key"))
    ref <- fm[, .SD[PP >= max(PP) * (1 - 1e-9)], by = peak][, list(peak, snp)]; ref_name <- "Kosoy released fine-mapping (top PP)"
    ref_pp <- fm[, list(peak, snp, PP)]
  }
  rows <- list()
  for (m in names(methods)) {
    p <- methods[[m]]; ld <- lead_variants(p)
    row <- data.table::data.table(method = m, n_windows = data.table::uniqueN(p$peak), n_with_lead = data.table::uniqueN(ld$peak))
    if (!is.null(ref)) {
      a <- top_variant_agreement(ld, ref, universe = p[, list(peak, snp)])
      rk <- rank_of_reference(p, ref)
      row[, `:=`(reference = ref_name, n_reference = data.table::uniqueN(ref$peak), top_hit_all = a$top_hit_all,
                 top_hit_evaluable = a$top_hit_evaluable, n_evaluable = a$n_evaluable,
                 median_rank_reference = as.double(stats::median(rk$rank, na.rm = TRUE)))]
      if ("pip" %in% names(p) && !is.null(ref_pp)) row <- cbind(row, pip_vs_pp(p, ref_pp))
    }
    rows[[m]] <- row
  }
  tab <- data.table::rbindlist(rows, fill = TRUE)
  ext <- list()
  for (e in unlist(cfg$benchmark$external)) {
    et <- harmonize_alleles(get_module("external", e)$load(cfg), snps)
    ext[[e]] <- data.table::rbindlist(lapply(names(methods), function(m) {
      p <- methods[[m]]; if (!"beta" %in% names(p)) p <- merge(p, snps[, list(peak, snp, beta = z)], by = c("peak", "snp"))
      cbind(dataset = e, method = m, benchmark_external(p, et)) }))
  }
  tag <- d$settings$windows_id
  data.table::fwrite(tab, file.path(cfg$paths$table, paste0("benchmark_", tag, ".tsv")), sep = "\t")
  if (length(ext)) data.table::fwrite(data.table::rbindlist(ext, fill = TRUE), file.path(cfg$paths$table, paste0("benchmark_external_", tag, ".tsv")), sep = "\t")
  list(methods = tab, external = ext)
}
