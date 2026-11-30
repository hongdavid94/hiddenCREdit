# ==========================================================================================================
# outputs.R -- MODULE 6 (benchmark-friendly outputs) for a multi-model run (default: hidden = main; encode / kosoy =
# comparisons), and the
# runner that fits every model of one config side by side. Column dictionary: docs/outputs.md.
#
# Files (<paths.table>/<run name>/):
#   effects_by_state_tfgroup.tsv       (a) every model x state x class: soft SNP count, w, sigma2 at the median s_CRE,
#                                          theta with a complete-data SE; null-state rows and the reference class included
#   hidden_state_summary.tsv           (b) per hidden state: CRE counts, s_CRE, openness, distance to TSS, in-peak
#                                          share, top TF groups by w and by |theta|
#   hidden_state_label_enrichment.tsv  (b) hidden state x label (ENCODE, Kosoy): soft counts, shares, enrichment, odds ratio
#   hidden_state_label_confusion.tsv   (b) MAP hidden state x label: counts, row and column proportions
#   hidden_state_label_agreement.tsv   (b) adjusted Rand index and normalized mutual information, per label source
#   snp_peak_table.tsv.gz              (c) one row per (SNP, peak) of every window (+-window.half_bp)
#   cre_table.tsv.gz                       one row per CRE: coordinates, labels, covariates, p_local and hidden state
#   variant_summary.xlsx, motif_summary.xlsx (+ folders of TSVs)   count summaries (R/summaries.R)
#   <model>_vs_<label>_membership.tsv.gz (+ _summary.tsv)   label-seeded hidden-state models (e.g. semisup6): per CRE, its
#                                          label and seed state vs the state the fit put it in (membership_tables())
#   heldout_results.tsv                    held-out chromosomes (R/heldout.R, run_heldout())
#   <outputs.handover.dir>/                one SNP x peak file over all held-out folds, for external comparisons (e.g. WTC11
#                                          allelic imbalance): write_handover(), step "handover"
# Held-out folds: split "ho_<chr>" writes <run>/ho_<chr>/; split "heldout" runs every fold of heldout.chrs in turn.
# Nothing here changes a fit; everything is read from the fit folders (params.rds, cre_states, snp_posteriors).
# ==========================================================================================================

# ---- run several models of one config ----------------------------------------------------------------------
#' Run every model of a multi-model config (default: hidden = main model; encode, kosoy = comparisons)
#'
#' Reads the config once per model (\code{read_config(model = )}); all models share one window file. Steps: "windows"
#' (build it), "fit" (one fit per model x seed, with per-variant posteriors), "outputs" (the module-6 tables), "handover"
#' (one SNP x peak file over all held-out folds, from their outputs; \code{write_handover()}).
#' @param config Path of a config with a \code{models:} section (e.g. \code{config/run_main_models.yaml}).
#' @param models Model names (default: all in the config; for the outputs step alone, the models of
#'   \code{outputs.models} that have a finished fit on the split).
#' @param steps Any of "windows", "fit", "outputs", "handover".
#' @param split Split of the fits: "primary", "ho_<chr>" (one held-out fold), or "heldout" (every fold of heldout.chrs).
#' @param seeds Random starts per model (the best training log-likelihood is used in the outputs).
#' @param smoke Smoke fits (3,000 / 1,000 windows, 5 iterations).
#' @param paths_file,overrides Passed to \code{read_config()}.
#' @param cores Cores.
#' @return Invisibly, the list of model configs.
#' @export
run_models <- function(config, models = NULL, steps = c("windows", "fit", "outputs"), split = "primary", seeds = 1,
                       smoke = FALSE, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL,
                       cores = as.integer(Sys.getenv("NSLOTS", "1"))) {
  if (identical(split, "heldout")) {                                     # [2026-11-30] every held-out fold in turn
    chrs <- as.character(unlist(read_config(config, paths_file, overrides)$heldout$chrs))
    if ("windows" %in% steps) run_models(config, models, "windows", paste0("ho_", chrs[1]), seeds, smoke, paths_file, overrides, cores)
    fs <- intersect(steps, c("fit", "outputs"))
    if (length(fs)) for (ch in chrs) run_models(config, models, fs, paste0("ho_", ch), seeds, smoke, paths_file, overrides, cores)
    if ("handover" %in% steps) write_handover(config, paths_file, overrides, smoke)
    return(invisible(NULL))
  }
  cfgs <- NULL
  if (any(c("windows", "fit", "outputs") %in% steps)) {
    if (identical(steps, "outputs") && is.null(models)) models <- fitted_models(config, split, smoke, paths_file, overrides)
    fit_fm <- is.null(models) || "finemap" %in% models
    cfgs <- model_configs(config, setdiff(models, "finemap"), paths_file, overrides)
    cfg_fm <- finemap_config(config, paths_file, overrides)
    if ("windows" %in% steps) save_windows(build_windows(cfgs[[1]], cores = cores), cfgs[[1]])
    if ("fit" %in% steps) {
      if (!(length(models) == 1 && identical(models, "finemap")))
        for (m in names(cfgs)) for (s in seeds) run_fit(cfgs[[m]], split, s, smoke = smoke, posteriors = TRUE, cores = cores)
      if (fit_fm && !is.null(cfg_fm)) run_fit(cfg_fm, split, 1, smoke = smoke, posteriors = TRUE, cores = cores)
    }
    if ("outputs" %in% steps) write_model_outputs(cfgs, split = split, smoke = smoke, finemap_cfg = cfg_fm)
  }
  if ("handover" %in% steps) write_handover(config, paths_file, overrides, smoke)
  invisible(cfgs)
}

# [2026-11-30] the models of outputs.models ("all" = the config's models plus the held-out baseline "none", which goes
# first) that have a finished fit on this split; the outputs step uses these when no --model is given
fitted_models <- function(config, split, smoke = FALSE, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL) {
  base <- read_config(config, paths_file, overrides)
  want <- as.character(unlist(base$outputs$models))
  if (!length(want) || identical(want, "all")) want <- c("none", setdiff(base$model_names, "none"))
  have <- want[vapply(want, function(m) !is.null(best_fit_dir(read_config(config, paths_file, overrides, model = m), split, smoke)), TRUE)]
  if (!length(have)) stop("no finished fit on split ", split, " for any of: ", paste(want, collapse = ", "))
  if (length(setdiff(want, have))) message("outputs on ", split, ": no finished fit for ", paste(setdiff(want, have), collapse = ", "), " (left out)")
  have
}

# the "finemap" model: SuSiE-RSS without the TF prior on the same windows (NULL if outputs.finemap is false)
finemap_config <- function(config, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL) {
  base <- read_config(config, paths_file, overrides)
  if (isFALSE(base$outputs$finemap) || is.null(base$outputs$finemap)) return(NULL)
  read_config(config, paths_file, overrides, model = "finemap")
}

model_configs <- function(config, models = NULL, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL) {
  base <- read_config(config, paths_file, overrides)
  if (!length(models)) models <- base$model_names
  if (!length(models)) stop("the config has no models: section: ", config)
  cfgs <- stats::setNames(lapply(models, function(m) read_config(config, paths_file, overrides, model = m)), models)
  wid <- unique(vapply(cfgs, windows_id, ""))
  if (length(wid) > 1) stop("the models of one run must share the motif / ld / window / variants settings (one window file)")
  cfgs
}

# best fit folder of a model config (highest training log-likelihood among its seeds)
best_fit_dir <- function(cfg, split, smoke = FALSE) {
  pat <- paste0("^", gsub("([.])", "\\\\\\1", cfg$name), "_", split, "_seed[0-9]+", if (smoke) "_smoke" else "", "$")
  dd <- list.dirs(cfg$paths$fits, recursive = FALSE); dd <- dd[grepl(pat, basename(dd)) & file.exists(file.path(dd, "summary.tsv"))]
  if (!length(dd)) return(NULL)
  ll <- vapply(dd, function(x) { s <- data.table::fread(file.path(x, "summary.tsv")); if ("loglik_train" %in% names(s)) s$loglik_train[1] else NA_real_ }, 0)
  dd[order(-ll)][1]
}

# ---- (a) state x TF-group effects ------------------------------------------------------------------------------
# theta_se_complete: the COMPLETE-DATA SE, from the M-step information sum(delta^2 / (s_r w)) (+ the ridge precision).
# It ignores the uncertainty in the CRE states and in beta, so it is too narrow. A proper SE needs a refit-based
# bootstrap (outputs.theta_bootstrap; not implemented, see theta_bootstrap_todo()).
effects_table <- function(model, par, cre_states, d, tr_peaks) {
  P <- par$P; cls <- par$classes; W <- par$w; TH <- par$theta
  med_s <- stats::median(par$s_train)
  rows <- data.table::CJ(row = seq_len(P), c = seq_along(cls))
  rows[, `:=`(state = par$state_names[row], class = cls[c], w = W[cbind(row, c)], theta = TH[cbind(row, c)],
              n_snps_soft = if (is.null(par$N_pc)) NA_real_ else par$N_pc[cbind(row, c)],
              info = if (is.null(par$C1_pc)) NA_real_ else par$C1_pc[cbind(row, c)])]
  rows[, is_grp := class %in% par$tf_groups]
  rho <- if (is.finite(par$theta_rho)) par$theta_rho else 0
  rows[, theta_se_complete := data.table::fifelse(is_grp & info > 0, 1 / sqrt(info / w + rho), NA_real_)]
  rows[is_grp == FALSE, theta := NA_real_]
  rows[, state_type := if (par$mode == "labels") "label" else if (par$mode == "programs") "hidden" else "nonnull"]
  # null state: beta = 0 for every class; its soft SNP count from P(null) over the training CREs
  cnt <- data.table::rbindlist(lapply(d$wins, function(w) data.table::data.table(peak = w$peak, class = w$cls)))[, .N, by = list(peak, class)]
  pn <- if ("p_null" %in% names(cre_states)) cre_states[, list(peak, p0 = p_null)] else cre_states[, list(peak, p0 = p_state0)]
  nl <- merge(cnt[peak %in% tr_peaks], pn, by = "peak")[, list(n_snps_soft = sum(N * p0)), by = class]
  null <- data.table::data.table(state = "null", class = cls, w = 0, theta = NA_real_, theta_se_complete = NA_real_, state_type = "null",
                                 is_grp = cls %in% par$tf_groups)
  null[nl, n_snps_soft := i.n_snps_soft, on = "class"][is.na(n_snps_soft), n_snps_soft := 0]
  out <- rbind(null, rows[, list(state, class, w, theta, theta_se_complete, state_type, is_grp, n_snps_soft)], fill = TRUE)
  out[, `:=`(model = model, class_type = data.table::fifelse(is_grp, "tf_group", "non_motif"),
             is_reference_class = class == par$ref_class, n_snps_train = unname(par$n_c[class]),
             sigma2_at_median_s = w * med_s, median_s_cre = med_s,
             theta_lo_complete = theta - 1.96 * theta_se_complete, theta_hi_complete = theta + 1.96 * theta_se_complete,
             theta_sign = data.table::fifelse(is.na(theta), NA_integer_, as.integer(sign(theta))),
             theta_signif_complete = !is.na(theta_se_complete) & abs(theta / theta_se_complete) > 1.96,
             theta_se_method = "complete-data (ignores state and beta uncertainty: too narrow)")]
  data.table::setnames(out, "class", "tf_group")
  out[, list(model, state, state_type, tf_group, class_type, is_reference_class, n_snps_soft, n_snps_train, w,
             sigma2_at_median_s, median_s_cre, theta, theta_se_complete, theta_lo_complete, theta_hi_complete, theta_sign,
             theta_signif_complete, theta_se_method)]
}

# TODO(theta_bootstrap): David is deciding whether to add it. Plan: a block bootstrap over 5-Mb genome blocks
# (resample blocks of CREs with replacement, B replicates); refit each replicate with warm starts from the full fit;
# align the hidden states of each replicate to the full fit by matching their w profiles (log w over classes,
# Hungarian matching on the correlation / distance matrix); the SD of theta over replicates is the SE.
theta_bootstrap_todo <- function(cfg) {
  if (isTRUE(cfg$outputs$theta_bootstrap))
    stop("outputs.theta_bootstrap = true is not implemented yet (TODO: 5-Mb block bootstrap with warm-started refits and ",
         "Hungarian matching of hidden states by w profile). Set it to false; theta_se_complete is the complete-data SE.", call. = FALSE)
  invisible(FALSE)
}

# ---- agreement measures --------------------------------------------------------------------------------------
#' Adjusted Rand index and normalized mutual information of two labelings
#' @param a,b Vectors of the same length (NA pairs are dropped).
#' @return c(ari, nmi) (NMI normalized by the mean of the two entropies).
#' @export
cluster_agreement <- function(a, b) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  if (n < 2) return(c(ari = NA_real_, nmi = NA_real_))
  tab <- table(a, b); ch2 <- function(x) sum(x * (x - 1) / 2)
  sij <- ch2(tab); sa <- ch2(rowSums(tab)); sb <- ch2(colSums(tab)); tot <- n * (n - 1) / 2
  ex <- sa * sb / tot; mx <- (sa + sb) / 2
  ari <- if (mx == ex) NA_real_ else (sij - ex) / (mx - ex)
  p <- tab / n; pa <- rowSums(p); pb <- colSums(p)
  nz <- p > 0; mi <- sum(p[nz] * log(p[nz] / outer(pa, pb)[nz]))
  h <- function(q) { q <- q[q > 0]; -sum(q * log(q)) }
  den <- (h(pa) + h(pb)) / 2
  c(ari = ari, nmi = if (den > 0) mi / den else NA_real_)
}

# CRE annotation: labels from every label source that can be computed, and the distance to the TSS
cre_annotation <- function(cfg, cre) {
  out <- data.table::data.table(peak = cre$peak)
  for (src in c("encode", "kosoy")) {                                   # the comparison label sets
    lab <- tryCatch(get_module("labels", src), error = function(e) NULL); if (is.null(lab)) next
    r <- tryCatch(list(raw = lab$raw(cre), grp = lab$assign(cre)), error = function(e) { warning("label source ", src, ": ", conditionMessage(e)); NULL })
    out[, (paste0("label_", src, "_raw")) := if (is.null(r)) NA_character_ else r$raw]
    out[, (paste0("label_", src)) := if (is.null(r)) NA_character_ else r$grp]
  }
  tss <- NA_real_
  if ("distanceToTSS" %in% names(cre)) tss <- cre$distanceToTSS
  else if (!is.null(cfg$paths$kosoy_peakinfo) && file.exists(cfg$paths$kosoy_peakinfo)) {
    pi <- data.table::fread(cfg$paths$kosoy_peakinfo, select = c("PeakID", "distanceToTSS"))
    tss <- pi$distanceToTSS[match(cre$peak, pi$PeakID)]
  }
  out[, distance_to_tss := as.numeric(tss)]
  out
}

# ---- (b) hidden-state interpretation -----------------------------------------------------------------------------
hidden_state_tables <- function(model, par, cs, ann, cre) {
  pc <- grep("^p_state[0-9]+$", names(cs), value = TRUE)
  K <- length(pc) - 1; Pm <- as.matrix(cs[, pc, with = FALSE])
  map <- max.col(Pm, ties.method = "first") - 1L
  sn <- c("null", par$state_names)
  x <- merge(cs[, c("peak", "s_r", pc), with = FALSE], cre[, list(peak, openness, in_peak_share)], by = "peak")
  x <- merge(x, ann, by = "peak", all.x = TRUE)
  Px <- as.matrix(x[, pc, with = FALSE]); mapx <- max.col(Px, ties.method = "first") - 1L
  W <- par$w; TH <- par$theta; grp <- par$tf_groups
  top <- function(v, nm, k = 3, abs_ = FALSE) { o <- order(-(if (abs_) abs(v) else v)); paste0(nm[o][seq_len(min(k, length(o)))], " (", signif(v[o][seq_len(min(k, length(o)))], 3), ")", collapse = "; ") }
  summ <- data.table::rbindlist(lapply(0:K, function(k) {
    p <- Px[, k + 1]; h <- mapx == k; wm <- function(v) sum(p * v, na.rm = TRUE) / sum(p[!is.na(v)])
    data.table::data.table(model = model, state = k, state_name = sn[k + 1], n_cre_soft = sum(p), n_cre_hard = sum(h),
      mean_s_cre = wm(x$s_r), mean_openness = wm(x$openness),
      mean_log10_abs_dist_tss = wm(log10(1 + abs(x$distance_to_tss))), median_abs_dist_tss_hard = if (any(h)) stats::median(abs(x$distance_to_tss[h]), na.rm = TRUE) else NA_real_,
      mean_in_peak_snp_share = wm(x$in_peak_share),
      top_tf_groups_w = if (k == 0) NA_character_ else top(W[k, grp], grp),
      top_tf_groups_theta = if (k == 0) NA_character_ else top(TH[k, grp], grp, abs_ = TRUE))
  }))
  enr <- list(); conf <- list(); agr <- list()
  for (src in c("encode", "kosoy")) {
    lc <- paste0("label_", src); if (!lc %in% names(x) || all(is.na(x[[lc]]))) next
    L <- x[[lc]]; labs <- sort(unique(L[!is.na(L)]))
    for (k in 0:K) for (l in labs) {
      p <- Px[, k + 1]; isl <- L %in% l; h <- mapx == k
      a <- sum(h & isl) + 0.5; b <- sum(h & !isl) + 0.5; c_ <- sum(!h & isl) + 0.5; d_ <- sum(!h & !isl) + 0.5
      enr[[length(enr) + 1]] <- data.table::data.table(model = model, state = k, state_name = sn[k + 1], label_source = src, label = l,
        n_soft = sum(p[isl]), share_of_state_soft = sum(p[isl]) / sum(p), share_overall = mean(isl),
        enrichment = (sum(p[isl]) / sum(p)) / mean(isl), n_hard = sum(h & isl), odds_ratio_hard = (a * d_) / (b * c_))
    }
    for (sub in c("all", "nonnull_map")) {
      keep <- if (sub == "all") rep(TRUE, length(L)) else mapx != 0
      tb <- as.data.frame(table(state = factor(mapx[keep], levels = 0:K), label = factor(L[keep], levels = labs)), stringsAsFactors = FALSE)
      tb <- data.table::as.data.table(tb); data.table::setnames(tb, "Freq", "n")
      tb[, `:=`(row_prop = n / pmax(sum(n), 1)), by = state][, col_prop := n / pmax(sum(n), 1), by = label]
      conf[[length(conf) + 1]] <- tb[, list(model = model, label_source = src, subset = sub, state = as.integer(as.character(state)),
                                             state_name = sn[as.integer(as.character(state)) + 1], label, n, row_prop, col_prop)]
      ag <- cluster_agreement(mapx[keep], L[keep])
      agr[[length(agr) + 1]] <- data.table::data.table(model = model, label_source = src, subset = sub, n_cre = sum(keep & !is.na(L)),
                                                       n_states = length(unique(mapx[keep])), n_labels = length(labs),
                                                       adjusted_rand_index = ag[["ari"]], normalized_mutual_information = ag[["nmi"]])
    }
  }
  list(summary = summ, enrichment = data.table::rbindlist(enr), confusion = data.table::rbindlist(conf), agreement = data.table::rbindlist(agr),
       map = data.table::data.table(peak = cs$peak, state_hidden = map, p_state_hidden = Pm[cbind(seq_len(nrow(Pm)), map + 1L)]))
}

# ---- (b2) label-seeded hidden states: which CREs changed group ---------------------------------------------------
#' Membership of a label-seeded hidden-state model against its seed labels
#'
#' For a hidden-state model whose states start from label groups (\code{states.starts[i].prior_labels}, e.g. semisup6:
#' states 1-5 seeded by the 5 ENCODE groups, state 6 free): per CRE, its label, the state seeded by that label, and the
#' state the fit put it in. "state if local" is the most likely non-null state (the state the CRE belongs to when it is
#' under local control); "map state" also allows the null state.
#' @param model Model name.
#' @param cfg The model's config.
#' @param par Fitted parameters (params.rds).
#' @param cs The fit's cre_states table.
#' @param ann CRE annotation (cre_annotation()).
#' @param pl p_local per model and CRE (columns peak, p_local_<model>).
#' @return NULL (no seeded states) or list(source, per_cre, summary).
#' @export
membership_tables <- function(model, cfg, par, cs, ann, pl = NULL) {
  src <- cfg$states$label_source; st <- cfg$states$starts
  if (is.null(src) || !length(st)) return(NULL)
  sn <- par$state_names; seed_of <- character(0)
  for (i in seq_along(st)) for (l in as.character(unlist(st[[i]]$prior_labels))) if (i <= length(sn)) seed_of[l] <- sn[i]
  if (!length(seed_of)) return(NULL)
  pc <- paste0("p_state", 0:length(sn)); if (!all(pc %in% names(cs))) return(NULL)
  lab <- if ("label" %in% names(cs)) as.character(cs$label) else ann[[paste0("label_", src)]][match(cs$peak, ann$peak)]
  init <- cfg$states$init_from$model
  o <- data.table::data.table(peak_id = cs$peak, chrom = cs$chrom, split = cs$split)
  o[, (paste0("label_", src)) := lab]
  o[, label_seed_state := unname(seed_of[lab])]
  if (!is.null(init) && !is.null(pl) && paste0("p_local_", init) %in% names(pl))
    o[, (paste0(init, "_p_local")) := pl[[paste0("p_local_", init)]][match(cs$peak, pl$peak)]]
  P <- as.matrix(cs[, pc, with = FALSE]); nm <- c("null", sn)
  for (k in seq_along(pc)) o[, (paste0(model, "_p_", nm[k])) := P[, k]]
  nn <- P[, -1, drop = FALSE]; il <- max.col(nn, ties.method = "first")
  o[, (paste0(model, "_p_local")) := 1 - P[, 1]]
  o[, (paste0(model, "_state_if_local")) := sn[il]]
  o[, (paste0(model, "_p_that_state_given_local")) := round(nn[cbind(seq_len(nrow(nn)), il)] / rowSums(nn), 4)]
  o[, (paste0(model, "_map_state")) := nm[max.col(P, ties.method = "first")]]
  sil <- o[[paste0(model, "_state_if_local")]]
  o[, membership := data.table::fifelse(is.na(label_seed_state), "no seed state",
                                        data.table::fifelse(sil == label_seed_state, "same as label", "changed"))]
  rows <- list()
  subs <- list(c("all CREs (state if local)", "all"), c(sprintf("CREs with %s p_local >= 0.5", model), "local"))
  for (sb in subs) {
    x <- if (sb[2] == "all") o else o[o[[paste0(model, "_p_local")]] >= 0.5]
    L <- x[[paste0("label_", src)]]; S <- x[[paste0(model, "_state_if_local")]]
    labs <- sort(unique(L[!is.na(L)]), method = "radix"); sts <- sort(unique(S), method = "radix")
    for (l in labs) { tot <- sum(L %in% l)
      for (k in sts) { n <- sum(L %in% l & S == k)
        rows[[length(rows) + 1]] <- data.table::data.table(subset = sb[1], label = l, seed_state = unname(seed_of[l]),
                                                           state = k, n = n, row_pct = round(100 * n / tot, 1)) } }
  }
  sm <- data.table::rbindlist(rows)
  data.table::setnames(sm, c("label", "state"), c(paste0("label_", src), paste0(model, "_state")))
  list(source = src, per_cre = o, summary = sm)
}

# ---- (c) the SNP-peak table ------------------------------------------------------------------------------------
snp_motif_ids <- function(cfg, d) {
  if (!is.null(d$truth)) return(unique(d$truth$variants[, list(snp_key = snp, motif_id)]))
  tryCatch(get_module("motif", cfg$motif$method)$snp_table(cfg)[, list(snp_key, motif_id)], error = function(e) NULL)
}

rsid_lookup <- function(cfg, keys) {
  f <- cfg$paths$kosoy_variants; if (is.null(f) || !file.exists(f)) return(NULL)
  va <- read_parquet_cols(f, c("snp", "chrom", "pos", "a1", "a2"))
  pair <- function(a, b) ifelse(a < b, paste0(a, ":", b), paste0(b, ":", a))
  va[, key := paste0(chrom, ":", pos, ":", pair(a1, a2))]
  va <- va[!(duplicated(key) | duplicated(key, fromLast = TRUE))]
  va[key %in% keys, list(key, rsid = snp)]
}

#' Column order of the SNP-peak table
#' @param models The model names, in config order (default hidden = main, then encode, kosoy).
#' @return Character vector of column names, in order.
#' @export
snp_peak_columns <- function(models = c("hidden", "encode", "kosoy")) {
  c("snp_id", "peak_id", "peak_region", "snp_key", "dist_to_peak_centre", "snp_type", "tf_group", "motif_id", "delta",
    "state_hidden", "p_state_hidden", "label_encode", "label_kosoy",
    as.vector(rbind(paste0("beta_", models), paste0("sd_beta_", models))),
    "beta_finemap", "sd_beta_finemap", "pip_finemap", "beta_marginal", paste0("p_local_", models), "caqtl_z", "kosoy_finemap_pp")
}

#' Write the module-6 outputs of a multi-model run
#'
#' @param cfgs Named list of model configs (from \code{model_configs()}; names = model names).
#' @param split Split of the fits to use.
#' @param smoke Use the smoke fits.
#' @param finemap_cfg Config of the SuSiE-RSS "finemap" model (from finemap_config()), or NULL.
#' @return Invisibly, the output folder.
#' @export
write_model_outputs <- function(cfgs, split = "primary", smoke = FALSE, finemap_cfg = NULL) {
  c1 <- cfgs[[1]]; theta_bootstrap_todo(c1); d <- readRDS(windows_file(c1))
  od <- file.path(c1$paths$table, paste0(c1$run_name, if (smoke) "_smoke" else ""))
  if (!identical(split, "primary")) od <- file.path(od, split)          # [2026-11-30] tables of one held-out fold
  dir.create(od, recursive = TRUE, showWarnings = FALSE)
  fits <- lapply(cfgs, best_fit_dir, split = split, smoke = smoke)
  miss <- names(fits)[vapply(fits, is.null, TRUE)]
  if (length(miss)) stop("no finished fit for model(s): ", paste(miss, collapse = ", "))
  ann <- cre_annotation(c1, d$cre)
  te_all <- in_test(d$cre$chrom, d$cre$centre, c1$split[[split]]); tr_peaks <- d$cre$peak[!te_all]
  # (a) effects
  eff <- list(); cs_all <- list(); po_all <- list(); hid <- NULL; par_all <- list()
  for (m in names(cfgs)) {
    f <- fits[[m]]; cs <- data.table::fread(file.path(f, "cre_states.tsv.gz")); cs_all[[m]] <- cs
    sp <- file.path(f, "snp_posteriors.tsv.gz"); if (file.exists(sp)) po_all[[m]] <- data.table::fread(sp)
    if (!identical(cfgs[[m]]$engine, "gaussian_em")) next
    par <- readRDS(file.path(f, "params.rds")); par_all[[m]] <- par
    eff[[m]] <- effects_table(m, par, cs, d, tr_peaks)
    if (par$mode == "programs" && is.null(hid)) hid <- c(list(model = m), hidden_state_tables(m, par, cs, ann, d$cre))
  }
  data.table::fwrite(data.table::rbindlist(eff), file.path(od, "effects_by_state_tfgroup.tsv"), sep = "\t")
  if (!is.null(hid)) {
    data.table::fwrite(hid$summary, file.path(od, "hidden_state_summary.tsv"), sep = "\t")
    data.table::fwrite(hid$enrichment, file.path(od, "hidden_state_label_enrichment.tsv"), sep = "\t")
    data.table::fwrite(hid$confusion, file.path(od, "hidden_state_label_confusion.tsv"), sep = "\t")
    data.table::fwrite(hid$agreement, file.path(od, "hidden_state_label_agreement.tsv"), sep = "\t")
  }
  # p_local per model and CRE
  pl <- data.table::data.table(peak = d$cre$peak)
  for (m in names(cs_all)) { cs <- cs_all[[m]]
    v <- if ("p_null" %in% names(cs)) 1 - cs$p_null else if ("p_state0" %in% names(cs)) 1 - cs$p_state0 else rep(NA_real_, nrow(cs))
    pl[, (paste0("p_local_", m)) := v[match(peak, cs$peak)]] }
  # (b2) label-seeded hidden-state models: per-CRE membership vs the seed labels
  for (m in names(par_all)) if (par_all[[m]]$mode == "programs") {
    mt <- membership_tables(m, cfgs[[m]], par_all[[m]], cs_all[[m]], ann, pl); if (is.null(mt)) next
    data.table::fwrite(mt$per_cre, file.path(od, sprintf("%s_vs_%s_membership.tsv.gz", m, mt$source)), sep = "\t")
    data.table::fwrite(mt$summary, file.path(od, sprintf("%s_vs_%s_membership_summary.tsv", m, mt$source)), sep = "\t")
  }
  # CRE table
  cre <- d$cre[, list(peak_id = peak, chrom, start, end, peak_region = paste0(chrom, ":", start + 1L, "-", end), centre, J,
                      openness, resid_sd, in_peak_share, n_motif_sites)]
  cre <- merge(cre, ann, by.x = "peak_id", by.y = "peak", all.x = TRUE, sort = FALSE)
  cre <- merge(cre, pl, by.x = "peak_id", by.y = "peak", all.x = TRUE, sort = FALSE)
  if (!is.null(hid)) cre <- merge(cre, hid$map, by.x = "peak_id", by.y = "peak", all.x = TRUE, sort = FALSE)
  cre[, split := data.table::fifelse(peak_id %in% tr_peaks, "train", "test")]
  lead <- intersect(c("peak_id", "chrom", "start", "end", "peak_region", "centre", "state_hidden", "p_state_hidden"), names(cre))
  data.table::setcolorder(cre, lead)                                     # the main model's state first
  data.table::fwrite(cre, file.path(od, "cre_table.tsv.gz"), sep = "\t")
  # (c) SNP-peak table
  sp <- window_snps(d)
  sp <- merge(sp, data.table::data.table(peak = d$cre$peak, centre = d$cre$centre, chrom_c = d$cre$chrom, start = d$cre$start, end = d$cre$end),
              by = "peak", sort = FALSE)
  grp <- d$tf_groups
  sp[, `:=`(peak_region = paste0(chrom_c, ":", start + 1L, "-", end), dist_to_peak_centre = pos - centre,
            in_motif = class %in% c(grp, "other_motif"))]
  sp[, snp_type := paste0(data.table::fifelse(in_motif, "in_motif", "no_motif"), "_", data.table::fifelse(in_peak, "in_peak", "outside_peak"))]
  sp[, tf_group := data.table::fifelse(class %in% grp, class, data.table::fifelse(class == "other_motif", "other_motif", "none"))]
  mi <- snp_motif_ids(c1, d)
  sp[, motif_id := if (is.null(mi)) NA_character_ else mi$motif_id[match(snp, mi$snp_key)]]
  sp[!class %in% c(grp, "other_motif"), motif_id := ""]
  sp[, key := pair_key(snp)]
  rs <- rsid_lookup(c1, unique(sp$key))
  sp[, snp_id := if (is.null(rs)) snp else data.table::fifelse(is.na(rs$rsid[match(key, rs$key)]), snp, rs$rsid[match(key, rs$key)])]
  sp[, kosoy_finemap_pp := NA_real_]
  if (!is.null(c1$paths$kosoy_finemap) && file.exists(c1$paths$kosoy_finemap) && !is.null(c1$paths$kosoy_variants) && file.exists(c1$paths$kosoy_variants)) {
    fm <- read_kosoy_finemap(c1$paths$kosoy_finemap, c1$paths$kosoy_variants)[!is.na(key)]
    fm <- fm[, list(PP = max(PP)), by = list(peak, key)]
    sp[fm, kosoy_finemap_pp := i.PP, on = c("peak", "key")]
  }
  for (lc in c("label_encode", "label_kosoy")) if (!lc %in% names(ann)) ann[, (lc) := NA_character_]
  sp[ann, `:=`(label_encode = i.label_encode, label_kosoy = i.label_kosoy), on = "peak"]
  if (!is.null(hid)) sp[hid$map, `:=`(state_hidden = i.state_hidden, p_state_hidden = i.p_state_hidden), on = "peak"]
  else sp[, `:=`(state_hidden = NA_integer_, p_state_hidden = NA_real_)]
  # effect columns, all on ONE unit: the correlation scale (genotype-openness correlation per ALT allele)
  out <- sp[, list(snp_id, peak_id = peak, peak_region, snp_key = snp, dist_to_peak_centre, snp_type, tf_group, motif_id, delta,
                   state_hidden, p_state_hidden, label_encode, label_kosoy)]
  key_of <- function(a, b) paste(a, b)
  ok <- key_of(out$peak_id, out$snp_key)
  for (m in names(cfgs)) {                                              # 1. our model, per CRE setting
    po <- po_all[[m]]
    if (!identical(cfgs[[m]]$likelihood$z_scale, "correlation"))
      warning("model ", m, " was fitted with likelihood.z_scale = ", cfgs[[m]]$likelihood$z_scale,
              ": its beta is z / sqrt(n) (equal to the correlation scale only for small effects)")
    i <- if (is.null(po)) NULL else match(ok, key_of(po$peak, po$snp))
    out[, (paste0("beta_", m)) := if (is.null(i)) NA_real_ else po$post_mean_beta[i]]
    out[, (paste0("sd_beta_", m)) := if (is.null(i)) NA_real_ else po$post_sd_beta[i]]
  }
  fm <- NULL                                                             # 2. standard fine-map, no TF prior
  if (!is.null(finemap_cfg)) { ff <- best_fit_dir(finemap_cfg, split, smoke)
    # [2026-11-30] SuSiE fits every window on its own (no parameter is learned from the training chromosomes), so its
    # fit is the same for every split: use a fit of any split when this split has none.
    if (is.null(ff)) ff <- best_fit_dir(finemap_cfg, "[A-Za-z0-9_]+", smoke)
    if (!is.null(ff) && file.exists(file.path(ff, "snp_posteriors.tsv.gz"))) fm <- data.table::fread(file.path(ff, "snp_posteriors.tsv.gz"))
    else warning("no finemap (SuSiE-RSS) fit found: beta_finemap columns are NA") }
  i <- if (is.null(fm)) NULL else match(ok, key_of(fm$peak, fm$snp))
  out[, `:=`(beta_finemap = if (is.null(i)) NA_real_ else fm$post_mean_beta[i], sd_beta_finemap = if (is.null(i)) NA_real_ else fm$post_sd_beta[i],
             pip_finemap = if (is.null(i)) NA_real_ else fm$pip[i])]
  n_eff <- as.numeric(c1$likelihood$n_eff)                               # 3. the marginal input on the same scale
  out[, beta_marginal := sp$z / sqrt(n_eff - 2 + sp$z^2)]
  for (m in names(cfgs)) out[, (paste0("p_local_", m)) := pl[[paste0("p_local_", m)]][match(peak_id, pl$peak)]]
  out[, caqtl_z := sp$z]
  out[, kosoy_finemap_pp := sp$kosoy_finemap_pp]                         # benchmark only; probability scale; last
  writeLines(c("snp_peak_table.tsv.gz: one row per (SNP, peak); data dictionary: docs/outputs.md of the R package",
               "UNIT of every beta_* and sd_beta_* column and of beta_marginal: the correlation scale = the genotype-openness correlation per ALT allele",
               sprintf("  beta_marginal = z / sqrt(n - 2 + z^2), n = %g; beta_<model> and beta_finemap are joint (LD-adjusted) effects on that scale", n_eff),
               "  beta_finemap = SuSiE-RSS on the same z, LD, n and window, WITHOUT the TF prior (susieR posterior mean / SD; pip_finemap = PIP)",
               "caqtl_z = the input marginal z (ALT); kosoy_finemap_pp (last) = Kosoy's released fine-mapping PP: BENCHMARK ONLY, a probability,",
               "  from a different dataset (microglia + macrophage meta-analysis, unknown n), so it cannot be put on the beta scale",
               sprintf("window half-width: %g bp; peak_region is UCSC 1-based inclusive (chrom:start+1-end of Kosoy's BED coordinates)", as.numeric(c1$window$half_bp))),
             file.path(od, "snp_peak_table.README.txt"))
  data.table::fwrite(out, file.path(od, "snp_peak_table.tsv.gz"), sep = "\t")
  utils::write.table(data.frame(model = names(fits), fit = basename(unlist(fits))), file.path(od, "fits_used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write_count_summaries(cfgs, od)                                        # variant_summary.xlsx, motif_summary.xlsx (+ TSVs)
  message("module-6 outputs written to ", od)
  invisible(od)
}


# ---- (d) hand-over file: one SNP x peak table over all held-out folds ---------------------------------------------
#' Write the hand-over SNP x peak file of a run (step "handover")
#'
#' One row per (SNP, CRE) from the outputs of the base fold (\code{outputs.handover.base_split}; default the first fold
#' of heldout.chrs), plus \code{beta_<model>_heldout} / \code{sd_beta_<model>_heldout} for SNPs on a held-out chromosome:
#' the estimate from the fold that did not train on that chromosome. Needs the outputs step of every fold first. Also
#' writes a per-SNP-type count summary and the strongest SNPs outside every motif and outside the peak.
#' @param config Config path.
#' @param paths_file,overrides Passed to read_config().
#' @param smoke Use the smoke tables.
#' @return Invisibly, the hand-over folder.
#' @export
write_handover <- function(config, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL, smoke = FALSE) {
  base <- read_config(config, paths_file, overrides); ho <- base$outputs$handover
  T <- file.path(base$paths$table, paste0(base$run_name, if (smoke) "_smoke" else ""))
  chrs <- as.character(unlist(base$heldout$chrs)); folds <- paste0("ho_", chrs)
  bs <- if (is.null(ho$base_split) || identical(ho$base_split, "auto")) folds[1] else ho$base_split
  tf <- function(sp) file.path(T, sp, "snp_peak_table.tsv.gz")
  if (!file.exists(tf(bs))) stop("no outputs for the base fold ", bs, " (", tf(bs), "): run the outputs step first")
  od <- file.path(T, ho$dir); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  b <- data.table::fread(tf(bs))
  dc <- intersect(c("state_hidden", "p_state_hidden"), names(b)); if (length(dc)) b[, (dc) := NULL]   # one fold's hidden state: per-fold tables only
  k <- data.table::tstrsplit(b$snp_key, ":", fixed = TRUE)
  b[, `:=`(chrom = k[[1]], pos = as.integer(k[[2]]), ref = k[[3]], alt = k[[4]])]
  mods <- sub("^sd_beta_", "", grep("^sd_beta_", names(b), value = TRUE)); mods <- setdiff(mods, "finemap")
  mm <- ho$main_model
  if (paste0("beta_", mm) %in% names(b)) b[, (paste0("post_z_", mm)) := get(paste0("beta_", mm)) / get(paste0("sd_beta_", mm))]
  key <- paste(b$snp_key, b$peak_id)
  for (m in mods) b[, (paste0(c("beta_", "sd_beta_"), m, "_heldout")) := list(NA_real_, NA_real_)]
  used <- character(0)
  for (i in seq_along(chrs)) {
    if (!file.exists(tf(folds[i]))) { message("handover: no outputs for ", folds[i], " (its *_heldout values stay NA)"); next }
    h <- data.table::fread(tf(folds[i]))[startsWith(snp_key, paste0(chrs[i], ":"))]
    j <- match(key, paste(h$snp_key, h$peak_id)); ok <- which(!is.na(j)); used <- c(used, folds[i])
    for (m in intersect(mods, sub("^sd_beta_", "", grep("^sd_beta_", names(h), value = TRUE))))
      data.table::set(b, ok, paste0(c("beta_", "sd_beta_"), m, "_heldout"), list(h[[paste0("beta_", m)]][j[ok]], h[[paste0("sd_beta_", m)]][j[ok]]))
  }
  lead <- c("snp_id", "snp_key", "chrom", "pos", "ref", "alt", "peak_id", "peak_region", "dist_to_peak_centre", "snp_type",
            "tf_group", "motif_id", "delta", grep("^label_", names(b), value = TRUE), "caqtl_z", "beta_marginal")
  tail_ <- c(grep("_heldout$", names(b), value = TRUE))
  mid <- setdiff(names(b), c(lead, tail_, paste0("post_z_", mm), "kosoy_finemap_pp"))
  data.table::setcolorder(b, c(intersect(lead, names(b)), mid, intersect(c("kosoy_finemap_pp", paste0("post_z_", mm)), names(b)), tail_))
  fu <- file.path(T, bs, "fits_used.tsv"); fits <- if (file.exists(fu)) data.table::fread(fu) else NULL
  writeLines(handover_readme(base, ho, bs, used, mods, mm, fits), file.path(od, "README.txt"))
  # per SNP type: how many strong SNPs, and the strongest outside every motif and outside the peak
  pz <- paste0("post_z_", mm); zt <- as.numeric(ho$strong_post_z); pt <- as.numeric(ho$strong_pip)
  nz <- paste0("post_z_", mm, "_ge", zt); np5 <- paste0("pip_finemap_ge", gsub(".", "_", pt, fixed = TRUE))
  types <- sort(unique(b$snp_type), method = "radix")
  s <- data.table::rbindlist(lapply(types, function(t) { g <- b[snp_type == t]
    r <- data.table::data.table(snp_type = t, rows = nrow(g))
    r[, (nz) := sum(abs(g[[pz]]) >= zt, na.rm = TRUE)]; r[, (np5) := sum(g$pip_finemap >= pt, na.rm = TRUE)]
    r[, pip_finemap_ge0_9 := sum(g$pip_finemap >= 0.9, na.rm = TRUE)]
    r[, (paste0("sum_abs_beta_", mm)) := round(sum(abs(g[[paste0("beta_", mm)]]), na.rm = TRUE), 2)]; r }))
  for (cc in c(nz, np5, paste0("sum_abs_beta_", mm))) s[, (paste0("share_", cc)) := round(get(cc) / sum(get(cc)), 3)]
  data.table::fwrite(s, file.path(od, "outside_motif_outside_peak_summary.tsv"), sep = "\t")
  o <- b[snp_type == "no_motif_outside_peak"]
  o[, both_strong := !is.na(get(pz)) & abs(get(pz)) >= zt & !is.na(pip_finemap) & pip_finemap >= pt]
  o <- o[order(-both_strong, -pip_finemap, method = "radix", na.last = TRUE)][seq_len(min(.N, as.integer(ho$top_n)))]
  data.table::fwrite(o, file.path(od, "top_outside_motif_outside_peak.tsv"), sep = "\t")
  num <- names(b)[vapply(b, is.double, TRUE)]                            # round only for writing: the counts above use full values
  for (cc in num) data.table::set(b, j = cc, value = signif(b[[cc]], 6))
  data.table::fwrite(b, file.path(od, ho$file), sep = "\t")
  message("hand-over written to ", od, ": ", nrow(b), " rows, ", data.table::uniqueN(b$snp_key), " SNPs, ", data.table::uniqueN(b$peak_id), " CREs")
  invisible(od)
}

handover_readme <- function(base, ho, bs, used, mods, mm, fits) {
  n_eff <- as.numeric(base$likelihood$n_eff)
  c(sprintf("%s -- hiddenCREdit %s, run %s, written %s", ho$file, as.character(utils::packageVersion("hiddenCREdit")),
            base$run_name, format(Sys.Date())),
    "One row per (SNP, CRE): every tested SNP within +-window.half_bp of a CRE (peak) centre. A SNP near two CREs has two rows.",
    "Coordinates hg38; ref / alt = hg38 REF / ALT; snp_key = chrom:pos:ref:alt; peak_region = UCSC 1-based inclusive.",
    "SIGN: every beta is the effect of the ALT allele on openness (ALT more open = positive). caqtl_z is the input z, oriented to ALT.",
    sprintf("UNIT: correlation scale (genotype-openness correlation per ALT allele); beta_marginal = z / sqrt(%g + z^2).", n_eff - 2),
    "Columns",
    "  snp_type        in_motif / no_motif x in_peak / outside_peak (motif = a hit of the run's motif list on either allele)",
    "  tf_group        the SNP's TF group (V###) if its best hit is a modeled TF group; other_motif = a hit of a matrix outside",
    "                  the modeled groups; none = no hit",
    "  motif_id        the matrix behind tf_group (the best-matching matrix of that group); empty when tf_group is none",
    "  delta           how much the SNP changes the TF word: motif score of the ALT sequence minus that of the REF sequence, in",
    "                  bits (PWM log2 odds vs the background base frequencies). Each score is the best over every motif position",
    "                  covering the SNP, both strands, for the matrix in motif_id. > 0: ALT matches the word better (gain);",
    "                  < 0: ALT breaks the word. 0 when tf_group is none or other_motif. The model's prior mean of beta is",
    "                  theta[state, tf_group] x delta (theta learned per TF group), so delta alone does not give the direction.",
    "  label_*         the CRE's ENCODE / Kosoy group",
    sprintf("  beta_<model>, sd_beta_<model>   posterior mean and SD of the joint (LD-adjusted) effect; models: %s", paste(mods, collapse = ", ")),
    "  beta_finemap, sd_beta_finemap, pip_finemap   SuSiE-RSS on the same z, LD and window, WITHOUT TF information",
    "  p_local_<model> probability that the CRE is under local genetic control",
    "  kosoy_finemap_pp   Kosoy's released fine-mapping PP (benchmark only: a probability from a different analysis)",
    sprintf("  post_z_%s     beta_%s / sd_beta_%s", mm, mm, mm),
    sprintf("  *_heldout       for SNPs on %s only: the estimate from the fit that did not train on that chromosome", paste(sub("^ho_", "", used), collapse = ", ")),
    "                  (out-of-sample for the shared TF parameters); NA elsewhere",
    sprintf("Provenance: every other column comes from the fits of fold %s (trained on every autosome except %s):", bs, sub("^ho_", "", bs)),
    if (is.null(fits)) "  (fits_used.tsv not found)" else paste0("  ", fits$model, ": ", fits$fit),
    "  SuSiE fits each window on its own (no shared parameters), so its fit is the same for every fold.",
    "The shared parameters (TF weights) use the z-scores of the training chromosomes; each SNP's own estimate always uses its own",
    "CRE's z-scores (it is a fine-mapping posterior). Numbers are rounded to 6 significant digits.",
    "Docs: docs/outputs.md of the hiddenCREdit repository (sections snp_peak_table and handover).")
}
