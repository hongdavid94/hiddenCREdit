# ==========================================================================================================
# module_windows.R -- MODULE 3 (cis-caQTL windows): one object per CRE window, built from the motif module, the LD
# module and the CRE annotation, as set in one config. These windows are the INPUT to fine-mapping (module 5); nothing
# is fine-mapped here.
# Source: investigation/20261123_train-model/script/01_build_windows.R (logic unchanged; split into functions; paths
# from the config; the in_peak check against the v1 classes is skipped when paths.legacy_model_snps is not given;
# variants.chromosomes / variants.max_peaks restrict the input for code checks only).
#
# Per CRE r (one Kosoy peak). Variants (variants.source): kosoy_all (default) = every Kosoy-tested variant within
# +-half_bp of the centre (filter 1 only). paths.legacy_model_snps (optional) = the variants of the original 2026-11
# model (before model.v1), used only for a consistency check of the in-peak rule (class_v1) and by module 2.
#   z        Kosoy caQTL z for the hg38 ALT allele (z_alt), stored raw. The correlation scale
#            (likelihood.z_scale = correlation: z* = sqrt(n) z / sqrt(n - 2 + z^2), n = 93) is applied at fit time
#            (prepare_windows_v2), so one window file serves both scales.
#   R        LD of ALT dosage from module 2, shrunk: R_lambda = (1 - lambda) R + lambda I.
#   cls      variant class from module 1 at motif.cutoff: a modeled TF group -> that group (or its collapse);
#            a TF group not in motif.tf_groups, or "other_motif" -> "other_motif"; "no_motif" ->
#            "peak_nomotif" if inside the peak body, else "flank_nomotif".
#   delta    motif score change ALT - REF of the assigned motif; 0 for the other classes.
#   in_peak  start < pos <= end: Kosoy peaks are BED (0-based start, exclusive end), SNP pos is 1-based, so the peak
#            covers bases start + 1 .. end. (The source 01_build_windows.R used start <= pos <= end, one base too many;
#            changed on purpose in 0.5.0, docs/CHANGES.md.)
#   ld_ok    FALSE = no LD estimate (rare in the mix; identity row/column; keep_all rule).
# Safeguard: variants with undefined LD are dropped; every window must pass validate_window(), or it is dropped.
#
# Window file (output contract, read by module 5):
#   list(wins = list of windows (peak, chrom, snp, pos, z, R, cls, delta, in_peak, offset, ld_ok),
#        cre = data.table one row per window (module 4 covariates), classes, tf_groups, settings (fingerprint), log)
# ==========================================================================================================

#' Is a 1-based position inside a BED interval?
#'
#' BED intervals have a 0-based start and an exclusive end, so they cover the 1-based bases start + 1 .. end.
#' @param pos 1-based positions.
#' @param start,end BED start (0-based) and end (exclusive).
#' @return Logical: start < pos <= end.
#' @export
in_peak_bed <- function(pos, start, end) pos > start & pos <= end

# ---- variant sources (registry "variants"): load(cfg) -> data.table(peak, chrom, pos, ref, alt, snp_key, offset_bp,
#      z_alt, class_v1). class_v1 may be NA (it is used only for a consistency check of the in-peak rule).
read_parquet_cols <- function(f, cols = NULL) {
  if (!requireNamespace("arrow", quietly = TRUE)) stop("package 'arrow' is needed to read ", f)
  if (is.null(cols)) return(data.table::as.data.table(arrow::read_parquet(f)))
  data.table::as.data.table(arrow::read_parquet(f, col_select = tidyselect::all_of(cols)))
}

load_v1_snps <- function(cfg) {
  f <- cfg$paths$legacy_model_snps
  if (is.null(f) || !file.exists(f)) return(NULL)
  v1 <- data.table::fread(f, select = c("peak", "chrom", "pos", "ref", "alt", "snp_key", "offset_bp", "z_alt", "class"))
  data.table::setnames(v1, "class", "class_v1")
  v1
}

register_builtin_variants <- function() {
  register_module("variants", "kosoy_all", list(
    description = "every Kosoy-tested variant within +-half_bp of the CRE centre (filter 1 only), z re-oriented to hg38 ALT",
    load = function(cfg, cres, lg = function(k, v) NULL) {
      kt <- read_parquet_cols(need_path(cfg, "kosoy_tests"), c("variant_id", "chrom", "pos", "peak_id", "z", "offset_bp"))
      va <- read_parquet_cols(need_path(cfg, "variant_alleles"), c("variant_id", "ref", "alt", "ref_match"))
      kt <- kt[va[ref_match == TRUE], on = "variant_id", nomatch = NULL]
      kt[, a2 := data.table::tstrsplit(variant_id, ":", fixed = TRUE)[[4]]]
      kt[, z_alt := data.table::fifelse(a2 == alt, z, -z)]                         # Kosoy z counts a2; re-orient to hg38 ALT
      kt[, z_flipped := a2 != alt]                                                 # used by ld.consistency_filter (restore rule)
      t <- kt[peak_id %in% cres$peak, list(peak = peak_id, chrom, pos, ref, alt, snp_key = paste(chrom, pos, ref, alt, sep = ":"),
                                          offset_bp, z_alt, z_flipped)]
      v1 <- load_v1_snps(cfg)
      if (!is.null(v1)) t[v1, class_v1 := i.class_v1, on = c("peak", "snp_key")] else t[, class_v1 := NA_character_]
      lg("window-variant rows (Kosoy, filter 1 only)", nrow(t)); lg("of which also in the v1 model", sum(!is.na(t$class_v1)))
      t
    }))
  register_module("variants", "exchange", list(
    description = "a window file in the language-neutral exchange format (paths.window_exchange; write_window_exchange)",
    load = function(cfg, cres, lg = function(k, v) NULL) stop("exchange windows are read by read_window_exchange()")))
  register_module("variants", "simulated", list(
    description = "a simulated window file with known effects (simulate_window_file; tests and quickstart)",
    load = function(cfg, cres, lg = function(k, v) NULL) stop("simulated windows are built by simulate_window_file()")))
}

#' Build the window file (module 3)
#'
#' Reads the variants, assigns motif classes (module 1 outputs), computes LD (module 2) with the undefined-LD
#' safeguard, and builds the CRE covariate table (module 4). With \code{variants.source: simulated} it returns a
#' simulated window file instead.
#' @param cfg Config from \code{read_config()}.
#' @param cores Cores for the LD step (default: NSLOTS or 1).
#' @param verbose Print the log.
#' @return The window object: list(wins, cre, classes, tf_groups, settings, log).
#' @export
build_windows <- function(cfg, cores = as.integer(Sys.getenv("NSLOTS", "1")), verbose = TRUE) {
  check_ld_filled(cfg)                                   # stops with a clear message while ld.* = FILL_ME
  wid <- windows_id(cfg)
  LOG <- list()
  lg <- function(k, v) { LOG[[k]] <<- v; if (verbose) cat(sprintf("  %-45s %s\n", k, paste(format(v, big.mark = ","), collapse = " "))) }
  if (cfg$variants$source %in% c("simulated", "exchange")) {
    if (identical(cfg$variants$source, "exchange")) d <- read_window_exchange(need_path(cfg, "window_exchange")) else {
      sim <- cfg$simulation; if (is.null(sim$half_bp)) sim$half_bp <- as.numeric(cfg$window$half_bp)   # one half-width everywhere
      d <- do.call(simulate_window_file, sim)
    }
    okw <- vapply(d$wins, validate_window, TRUE)
    lg(if (identical(cfg$variants$source, "exchange")) "exchange windows" else "simulated windows", length(d$wins))
    lg("windows failing the LD safeguard (dropped)", sum(!okw))
    d$wins <- d$wins[okw]; d$cre <- d$cre[okw]
    d$settings <- c(d$settings, list(windows_id = wid, fingerprint = windows_fingerprint(cfg), config_file = cfg$config_file,
                                     motif_cutoff = cfg$motif$cutoff, ld_tag = ld_tag(cfg), lambda = NA_real_, created = format(Sys.time())))
    d$log <- LOG
    return(d)
  }

  # ---------------------------------------------------------------------------------------------- variants, CREs
  cut <- cfg$motif$cutoff
  cres <- data.table::fread(need_path(cfg, "cres"), select = c("peak", "chrom", "start", "end", "centre", "label_ENCODE", "median_log2cpm"))
  t <- get_module("variants", cfg$variants$source)$load(cfg, cres, lg)
  if (!"class_v1" %in% names(t)) t[, class_v1 := NA_character_]
  if (length(cfg$variants$chromosomes)) { t <- t[chrom %in% unlist(cfg$variants$chromosomes)]; lg("restricted to chromosomes", paste(unlist(cfg$variants$chromosomes), collapse = ",")) }
  hb <- as.numeric(cfg$window$half_bp)
  cover <- max(abs(t$offset_bp), na.rm = TRUE)
  if (hb > cover + 1) warning("window.half_bp = ", hb, " but the variant input only reaches +-", cover,
                              " bp from the CRE centre: windows are limited by the input, not by half_bp")
  t <- t[abs(offset_bp) <= hb]
  t[cres, `:=`(start = i.start, end = i.end, centre = i.centre), on = "peak"]
  t[, in_peak := in_peak_bed(pos, start, end)]
  if (!is.null(cfg$variants$max_peaks)) {
    keep_pk <- utils::head(unique(t[order(chrom, centre, peak)]$peak), as.integer(cfg$variants$max_peaks))
    t <- t[peak %in% keep_pk]; lg("code check: peaks kept (max_peaks)", length(keep_pk))
  }
  # [added 2026-11-26] window.exclude_regions: CREs whose centre lies in a region where the borrowed LD is known to be
  # unreliable (rule: known a priori AND excess z-vs-LD contradictions in a model-free check; 2026-11-26: the MHC only)
  # are dropped whole (all their window-SNP rows), from training and testing alike. A SNP that is also near a CRE outside
  # the region stays in that CRE's window.
  if (length(cfg$window$exclude_regions)) {
    ex <- excluded_peaks(t, unlist(cfg$window$exclude_regions))
    lg("CREs dropped (window.exclude_regions)", length(ex))
    lg("window-variant rows dropped (window.exclude_regions)", sum(t$peak %in% ex))
    t <- t[!peak %in% ex]
  }
  # check of the peak-body rule against the v1 model's own peak/flank split (non-motif variants only)
  chk <- t[class_v1 %in% c("peak_nomotif", "flank_nomotif")]
  if (nrow(chk)) {
    agr <- mean(chk$in_peak == (chk$class_v1 == "peak_nomotif"))
    lg("in_peak agreement with v1 peak/flank classes", round(agr, 4))
    if (agr < 0.99) warning("in_peak disagrees with the v1 peak/flank split for > 1% of variants: check the start/end convention")
  }

  # ---------------------------------------------------------------------------------------------- motif module
  cl <- assign_variant_classes(t, cfg, lg)
  t <- cl$t

  # ---------------------------------------------------------------------------------------------- LD module
  wins <- compute_ld_windows(t, cfg, cores, lg)
  # ---- safeguard: every variant kept has defined LD; every window passes validate_window(), or it is dropped here,
  #      before any model run (run_fit() checks again and stops if anything slipped through)
  n_in <- nrow(t); n_kept <- sum(vapply(wins, function(w) length(w$z), 0))
  lg("window-variant rows in", n_in); lg("window-variant rows kept (defined LD)", n_kept)
  lg("window-variant rows dropped (undefined LD: not in reference / same allele in everyone of the mix)", n_in - n_kept)
  lg("kept rows with estimated LD (common in the mix)", sum(vapply(wins, function(w) sum(w$ld_ok), 0)))
  lg("kept rows without LD (rare in the mix; identity)", sum(vapply(wins, function(w) sum(!w$ld_ok), 0)))
  okw <- vapply(wins, validate_window, TRUE)
  lg("windows failing the LD safeguard (dropped)", sum(!okw))
  wins <- wins[okw]

  # ---------------------------------------------------------------------------------------------- z-vs-LD consistency
  clog <- NULL
  if (isTRUE(cfg$ld$consistency_filter)) {
    fl <- if ("z_flipped" %in% names(t)) t[, list(key = paste(peak, snp_key, sep = "|"), z_flipped)] else NULL
    cf <- ld_consistency_filter(wins, cfg, flipped = if (is.null(fl)) NULL else stats::setNames(fl$z_flipped, fl$key), lg = lg)
    wins <- cf$wins; clog <- cf$log
  }

  # ---------------------------------------------------------------------------------------------- CRE table
  rs <- peak_resid_sd(need_path(cfg, "kosoy_resid"))
  wpk <- vapply(wins, `[[`, "", "peak")
  ns <- get_module("motif", cfg$motif$method)$peak_sites(cfg, cl$available, wpk)   # sites of every available TF group, window peaks only
  cre <- build_cre_table(wins, cres, rs, ns, get_module("labels", "encode"), lg)
  check_site_counts(cre$n_motif_sites, cfg, lg)
  if (length(cfg$window$low_confidence_regions)) {        # e.g. the MHC: kept and fitted, but marked in the outputs
    cre[, low_conf_region := in_regions(chrom, centre, unlist(cfg$window$low_confidence_regions))]
    lg("CREs in window.low_confidence_regions (kept, marked)", sum(cre$low_conf_region))
  }

  # ---------------------------------------------------------------------------------------------- assemble
  cls_all <- unlist(lapply(wins, `[[`, "cls"))
  cc <- data.table::data.table(class = cl$classes, n_variants = as.integer(table(factor(cls_all, levels = cl$classes))))
  cc[, share := round(n_variants / sum(n_variants), 5)]
  lg("windows", length(wins)); lg("window-variant rows", length(cls_all)); lg("median J", stats::median(cre$J))
  lg("TF-group rows (share)", round(sum(cc[class %in% cl$tf_groups]$n_variants) / length(cls_all), 4))
  if (verbose) { print(cc); print(cre[, .N, by = label5]) }
  opt <- cfg$ld$option
  settings <- list(windows_id = wid, fingerprint = windows_fingerprint(cfg), config_file = cfg$config_file,
                   motif_cutoff = cut, motif_smoke = isTRUE(cfg$motif$smoke), ld_option = opt, ld_tag = ld_tag(cfg),
                   ld_weights = if (opt == "mixture") ld_weights(cfg) else NULL, lambda = as.numeric(cfg$ld$lambda),
                   maf_min = cfg$ld$maf_min, maf_rule = cfg$ld$maf_rule, half_bp = cfg$window$half_bp,
                   tf_groups_available = cl$available, motif_method = cfg$motif$method, created = format(Sys.time()))
  list(wins = wins, cre = cre, classes = cl$classes, tf_groups = cl$tf_groups, settings = settings, log = LOG, class_counts = cc,
       consistency_log = clog)
}

# ==========================================================================================================
# LD-consistency filter [added 2026-11-25; ld.consistency_filter: true]. Model-free check of Kosoy z against the
# borrowed LD, applied per window before any fit.
#   Near-copy pair: |R_ij| >= ld.consistency_r_tight (default 0.9). Whatever the true effects are, they are shared by
#   near-copies, so z_i ~ R_ij z_j; Var(z_i - R_ij z_j) = 1 - R_ij^2 <= 0.19. CONTRADICTION: |z_i - R_ij z_j| >= gap or
#   |z_j - R_ij z_i| >= gap (ld.consistency_gap, default 3, ~7 SD).
#   Repeat until no contradiction is left:
#     1. RESTORE (ld.consistency_restore_flip, default true): a strand-ambiguous SNP (A/T or C/G) whose z our allele
#        alignment flipped (Kosoy's second allele = hg38 REF), if flipping its sign back removes ALL its contradictions:
#        z <- -z (Kosoy's own sign). For such SNPs "same strand, alleles swapped" and "other strand, same order" read the
#        same, and the near-copies are independent evidence of the right orientation. At most once per SNP.
#     2. Otherwise REMOVE the SNP in the most contradictions (tie: larger conditional residual |t_i|, t = R^-1 z /
#        sqrt(diag R^-1); then the first). Removal is per SNP and per window; the window and its other SNPs stay.
#   Every action is logged (peak, snp, action, z before / after, contradictions, strand-ambiguous, flipped).
#   Investigation: investigation/20261125_ld-consistency (genome-wide: 247 of 2,524,347 near-copy pairs contradict,
#   in 36 windows; 13 in the MHC).
# ==========================================================================================================
is_strand_ambiguous <- function(snp) {
  a <- data.table::tstrsplit(snp, ":", fixed = TRUE)
  paste0(a[[3]], a[[4]]) %in% c("AT", "TA", "CG", "GC")
}

# keep a subset of a window's variants (every per-variant field and R)
subset_window <- function(w, keep) {
  J <- length(w$z)
  for (nm in names(w)) {
    if (nm == "R") w$R <- w$R[keep, keep, drop = FALSE]
    else if (!(nm %in% c("peak", "chrom")) && is.atomic(w[[nm]]) && length(w[[nm]]) == J) w[[nm]] <- w[[nm]][keep]
  }
  w
}

# contradiction matrix of one window (logical J x J, symmetric, FALSE on the diagonal)
contradictions <- function(z, R, r_tight, gap) {
  A <- abs(R) >= r_tight; diag(A) <- FALSE
  if (!any(A)) return(A)
  D <- abs(z - R * matrix(z, length(z), length(z), byrow = TRUE)) >= gap    # D[i, j]: |z_i - R_ij z_j| >= gap
  A & (D | t(D))
}

#' LD-consistency check of one window
#'
#' @param w Window (peak, snp, z, R, ...).
#' @param flipped Logical per variant: did the allele alignment flip Kosoy's z? (NULL: unknown, no restore step).
#' @param r_tight,gap Near-copy threshold on |R| and contradiction threshold on the z gap.
#' @param restore Apply the restore rule to strand-ambiguous flipped variants.
#' @return list(w = the cleaned window, log = data.table of actions).
#' @export
ld_consistency_window <- function(w, flipped = NULL, r_tight = 0.9, gap = 3, restore = TRUE) {
  amb <- is_strand_ambiguous(w$snp); fl <- if (is.null(flipped)) rep(FALSE, length(w$z)) else as.logical(flipped)
  fl[is.na(fl)] <- FALSE
  done <- rep(FALSE, length(w$z)); log <- list()
  repeat {
    J <- length(w$z); if (J < 2) break
    C <- contradictions(w$z, w$R, r_tight, gap); n <- rowSums(C)
    if (!any(n > 0)) break
    if (restore) {
      cand <- which(n > 0 & amb & fl & !done)
      ok <- cand[vapply(cand, function(i) { z2 <- w$z; z2[i] <- -z2[i]; sum(contradictions(z2, w$R, r_tight, gap)[i, ]) == 0 }, TRUE)]
      if (length(ok)) {
        i <- ok[which.max(n[ok])]
        log[[length(log) + 1]] <- data.table::data.table(peak = w$peak, snp = w$snp[i], action = "restored_sign", z_before = w$z[i],
                                                          z_after = -w$z[i], n_contradictions = n[i], strand_ambiguous = amb[i], flipped = fl[i])
        w$z[i] <- -w$z[i]; done[i] <- TRUE; next
      }
    }
    tres <- tryCatch({ Ri <- solve(w$R); abs(drop(Ri %*% w$z)) / sqrt(diag(Ri)) }, error = function(e) rep(0, J))
    top <- which(n == max(n)); i <- top[which.max(tres[top])]
    log[[length(log) + 1]] <- data.table::data.table(peak = w$peak, snp = w$snp[i], action = "removed", z_before = w$z[i],
                                                      z_after = NA_real_, n_contradictions = n[i], strand_ambiguous = amb[i], flipped = fl[i])
    keep <- seq_len(J) != i
    w <- subset_window(w, keep); amb <- amb[keep]; fl <- fl[keep]; done <- done[keep]
  }
  list(w = w, log = data.table::rbindlist(log))
}

#' LD-consistency filter over all windows (module 3; ld.consistency_filter: true)
#'
#' @param wins List of windows.
#' @param cfg Config (ld.consistency_r_tight, ld.consistency_gap, ld.consistency_restore_flip).
#' @param flipped Named logical, names "peak|snp": did the allele alignment flip Kosoy's z? NULL: no restore step.
#' @param lg Logger.
#' @return list(wins, log).
#' @export
ld_consistency_filter <- function(wins, cfg, flipped = NULL, lg = function(k, v) NULL) {
  rt <- as.numeric(cfg$ld$consistency_r_tight %||% 0.9); gp <- as.numeric(cfg$ld$consistency_gap %||% 3)
  rs <- !isFALSE(cfg$ld$consistency_restore_flip) && !is.null(flipped)
  logs <- vector("list", length(wins))
  for (k in seq_along(wins)) {
    w <- wins[[k]]; if (length(w$z) < 2) next
    if (!any(contradictions(w$z, w$R, rt, gp))) next
    f <- if (is.null(flipped)) NULL else unname(flipped[paste(w$peak, w$snp, sep = "|")])
    res <- ld_consistency_window(w, f, rt, gp, rs)
    wins[[k]] <- res$w; logs[[k]] <- res$log
  }
  L <- data.table::rbindlist(logs)
  if (!nrow(L)) L <- data.table::data.table(peak = character(), snp = character(), action = character(), z_before = numeric(),
                                            z_after = numeric(), n_contradictions = integer(), strand_ambiguous = logical(), flipped = logical())
  lg("consistency filter: near-copy |r| >= / z gap >=", c(rt, gp))
  lg("consistency filter: windows changed", data.table::uniqueN(L$peak))
  lg("consistency filter: signs restored (strand-ambiguous, flipped)", sum(L$action == "restored_sign"))
  lg("consistency filter: variants removed", sum(L$action == "removed"))
  list(wins = wins, log = L)
}

# is a (chrom, position) inside any "chrN:start-end" region (1-based, inclusive)?
# peaks (CREs) whose centre lies in one of the regions (window.exclude_regions); t has one row per window-variant
excluded_peaks <- function(t, regions) unique(t$peak[in_regions(t$chrom, t$centre, regions)])

in_regions <- function(chrom, pos, regions) {
  out <- rep(FALSE, length(chrom))
  for (rg in regions) {
    m <- regmatches(rg, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", rg))[[1]]
    if (length(m) != 4) stop("region must look like chr6:28500000-33500000, got: ", rg, call. = FALSE)
    out <- out | (chrom == m[2] & pos >= as.numeric(m[3]) & pos <= as.numeric(m[4]))
  }
  out
}

# sanity check: motif sites per CRE (TF groups, inside the peak, at the cutoff). A stale or truncated site file (e.g. the
# chr22 smoke peak_unit_counts made before the scan's site-merge fix: 89 in-peak sites on 1,509 chr22 peaks at 1e-5,
# against 5,446 in the full file) gives implausibly few. Threshold: motif.min_sites_per_cre (mean; default 0.5).
check_site_counts <- function(n, cfg, lg = function(k, v) NULL) {
  if (is.null(n) || all(is.na(n))) return(invisible(NA))
  m <- mean(n, na.rm = TRUE); thr <- as.numeric(cfg$motif$min_sites_per_cre %||% 0.5)
  lg("motif sites per CRE (mean, TF groups, in peak)", round(m, 3))
  if (is.finite(thr) && m < thr)
    warning(sprintf("motif sites per CRE look implausibly low: mean %.3f in-peak sites of the TF groups per CRE (threshold %g; %d of %d CREs have none). ",
                    m, thr, sum(n == 0, na.rm = TRUE), length(n)),
            "Is the peak_unit_counts / motif_peak_sites file stale or truncated (e.g. an old smoke file)? See motif.peak_counts.", call. = FALSE)
  invisible(m)
}

#' Save a window file and its class counts / log
#' @param d Window object from \code{build_windows()}.
#' @param cfg Config.
#' @return The .rds path (invisibly).
#' @export
save_windows <- function(d, cfg) {
  ensure_dirs(cfg); out <- windows_file(cfg)
  saveRDS(d[intersect(c("wins", "cre", "classes", "tf_groups", "settings", "truth"), names(d))], out)   # truth: simulated only
  if (!is.null(d$class_counts)) data.table::fwrite(d$class_counts, sub("\\.rds$", "_classes.tsv", out), sep = "\t")
  if (!is.null(d$consistency_log)) data.table::fwrite(d$consistency_log, sub("\\.rds$", "_consistency.tsv", out), sep = "\t")
  LOG <- d$log
  if (length(LOG)) data.table::fwrite(data.table::data.table(item = names(LOG), value = vapply(LOG, function(x) paste(format(x), collapse = " "), "")),
                                      sub("\\.rds$", "_log.tsv", out), sep = "\t")
  invisible(out)
}

# assign_variant_classes: the motif-module section of 01_build_windows.R (logic unchanged; the motif tables now come
# from the motif implementation's contract, so any motif -> TF-group mapping can be used).
assign_variant_classes <- function(t, cfg, lg = function(k, v) NULL) {
  impl <- get_module("motif", cfg$motif$method)
  avail <- impl$tf_groups(cfg); controls <- impl$controls(cfg)
  sel <- as.character(unlist(cfg$motif$tf_groups))
  grps <- if (!length(sel) || identical(sel, "all") || identical(sel, "all_panelA")) avail else sel
  if (length(bad <- setdiff(grps, avail))) stop("motif.tf_groups not provided by the motif module: ", paste(bad, collapse = ", "))
  vc <- impl$snp_table(cfg)
  if (isTRUE(cfg$motif$smoke)) {                         # the smoke scan covers chr22 only
    chr_ok <- unique(sub(":.*$", "", vc$snp_key)); t <- t[chrom %in% chr_ok]
    lg("smoke: chromosomes kept", paste(chr_ok, collapse = ","))
  }
  t <- merge(t, vc[, list(snp_key, mclass, mdelta)], by = "snp_key", all.x = TRUE)
  lg("variants without a motif-module row (-> no motif)", sum(is.na(t$mclass)))
  t[is.na(mclass), `:=`(mclass = "no_motif", mdelta = 0)]
  t[, cls := data.table::fifelse(mclass %in% grps, mclass,
              data.table::fifelse(mclass %in% avail | mclass == "other_motif", "other_motif",
              data.table::fifelse(in_peak, "peak_nomotif", "flank_nomotif")))]
  t[, delta := data.table::fifelse(cls %in% grps, mdelta, 0)]
  tf_groups <- grps
  if (length(cfg$motif$groups)) {                        # optional collapse of TF groups into fewer classes (delta kept)
    gm <- unlist(cfg$motif$groups)
    if (length(bad <- setdiff(names(gm), grps))) stop("motif.groups names TF groups that are not modeled: ", paste(bad, collapse = ", "))
    t[cls %in% names(gm), cls := gm[cls]]
    tf_groups <- unique(c(unname(gm), setdiff(grps, names(gm))))
  }
  if (isTRUE(cfg$motif$negative_controls_as_classes) && length(controls)) {  # control hits on otherwise other_motif variants
    h <- impl$control_hits(cfg)
    h <- h[unit %in% controls & margin >= 0][order(snp_key, -margin)][!duplicated(snp_key)]
    t[h, `:=`(cls = data.table::fifelse(cls == "other_motif", i.unit, cls), delta = data.table::fifelse(cls == "other_motif", i.delta, delta)), on = "snp_key"]
    tf_groups <- c(tf_groups, controls)
  }
  classes <- c(tf_groups, "other_motif", "peak_nomotif", "flank_nomotif")
  lg("modeled classes (TF groups)", length(tf_groups))
  list(t = t, tf_groups = tf_groups, classes = classes, available = avail, controls = controls)
}

# compute_ld_windows: the LD-module section of 01_build_windows.R (unchanged; the per-window step is
# ld_window_from_genotypes() in module_ld.R).
compute_ld_windows <- function(t, cfg, cores = 1, lg = function(k, v) NULL) {
  lam <- as.numeric(cfg$ld$lambda); opt <- cfg$ld$option
  data.table::setorder(t, chrom, centre, peak, pos)
  peaks <- unique(t$peak)
  mk_win <- function(g, R, ld_ok = rep(TRUE, nrow(g))) list(peak = g$peak[1], chrom = g$chrom[1], snp = g$snp_key, pos = g$pos,
                                z = g$z_alt, R = shrink_ld(R, lam), cls = g$cls, delta = g$delta, in_peak = g$in_peak,
                                offset = g$offset_bp, ld_ok = ld_ok)   # ld_ok = FALSE: no LD estimate (keep_all rule)
  keep_all <- cfg$ld$maf_rule == "keep_all"
  {
    pre <- cfg$ld$genotypes; if (!startsWith(pre, "/")) pre <- file.path(cfg$paths$ld_work, pre)
    if (!file.exists(paste0(pre, ".bed"))) stop("genotypes not found: ", pre, ".bed (run module 2 genotype extraction first)")
    bim <- data.table::fread(paste0(pre, ".bim"), header = FALSE, col.names = c("chr", "id", "cm", "pos", "A1", "A2"))
    fam <- data.table::fread(paste0(pre, ".fam"), header = FALSE); nppl <- nrow(fam)
    ps <- data.table::fread(need_path(cfg, "psam")); data.table::setnames(ps, 1, "IID")
    sp <- ps$SuperPop[match(as.character(fam[[2]]), ps$IID)]
    panels <- list(EUR = which(sp == "EUR"), AMR = which(sp == "AMR"), AFR = which(sp == "AFR"))
    lg("people in genotype file", nppl); lg("EUR / AMR / AFR", paste(lengths(panels), collapse = " / "))
    wts <- if (opt == "mixture") ld_weights(cfg) else NULL
    pair <- function(a, b) ifelse(a < b, paste0(a, b), paste0(b, a))
    bim[, `:=`(row = .I, key = paste0("chr", sub("^chr", "", chr), ":", pos, ":", pair(A1, A2)))]
    bim <- bim[!(duplicated(key) | duplicated(key, fromLast = TRUE))]
    t[, key := paste0(chrom, ":", pos, ":", pair(ref, alt))]
    t[bim, `:=`(row = i.row, A1 = i.A1), on = "key"]
    lg("window-variant rows not in the genotype file", sum(is.na(t$row)))
    if (!keep_all) t <- t[!is.na(row)]                   # keep_all: kept, with no LD (identity)
    peaks <- unique(t$peak)
    idx <- split(seq_len(nrow(t)), factor(t$peak, levels = peaks))
    chunks <- split(peaks, ceiling(seq_along(peaks) / 1000))
    bed <- paste0(pre, ".bed")
    res <- parallel::mclapply(chunks, function(pk) {
      tt <- t[unlist(idx[pk], use.names = FALSE)]
      rows <- sort(unique(stats::na.omit(tt$row)))
      G0 <- read_bed_rows(bed, rows, nppl); rownames(G0) <- rows
      lapply(split(tt, by = "peak"), function(g) ld_window_from_genotypes(g, G0, panels, wts, cfg, mk_win))
    }, mc.cores = cores)
    bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop("LD worker failed: ", res[[which(bad)[1]]])
    wins <- unlist(res, recursive = FALSE)
  }
  wins <- wins[!vapply(wins, is.null, TRUE)]
  names(wins) <- NULL
  wins
}
