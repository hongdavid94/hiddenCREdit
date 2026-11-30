# ==========================================================================================================
# module_ld.R -- MODULE 2 (LD): the R matrix of one window from 1000 Genomes genotypes, the undefined-LD safeguard,
# and the machinery that chooses the best LD option (null far-peak calibration).
#
# Sources (formulas and defaults unchanged):
#   investigation/20261123_train-model/R/ld_mixture.R         read_bed_rows, maf_keep, mixture_ld, all_ld, shrink_ld,
#                                                             ld_full, validate_window (verbatim)
#   investigation/20261123_train-model/script/01_build_windows.R   the per-window genotype step -> ld_window_from_genotypes
#   investigation/20261123_find_LD/script/01_prepare.R         far-peak null pairs, ranges, unrelated people
#   investigation/20261123_find_LD/script/04_calibrate.R       per-window calibration (T, df, null log-likelihood)
#   investigation/20261123_find_LD/script/05_summarize.R       block bootstrap, best option
#
# The model:
#   per panel p (EUR, AMR, AFR): mu_p = mean ALT dosage, C_p = cov(ALT dosage) (n - 1 denominator)
#   mu_bar = sum_p w_p mu_p
#   cov_mix = sum_p w_p [ C_p + (mu_p - mu_bar)(mu_p - mu_bar)' ]     (law of total covariance; NOT an average of R's)
#   R = cov2cor(cov_mix);   R_lambda = (1 - lambda) R + lambda I
#   The between-panel mean term is the extra LD that allele-frequency differences between ancestries create.
# Genotypes must already be oriented to the hg38 ALT allele (dosage of ALT), so R matches the sign of z_alt.
# Chosen (find_LD, 2026-11-23, all 22 chromosomes): EUR 1/2, AMR 1/4, AFR 1/4, lambda = 0.002 (sensitivity 0.01).
# ==========================================================================================================

#' Read genotypes of selected variants from a PLINK 1 .bed file
#'
#' @param bed_file Path of the .bed file (variant-major, SNP-major mode).
#' @param rows 1-based variant indices (rows of the .bim).
#' @param n Number of people (rows of the .fam).
#' @return Integer matrix, variants x people, dosage of allele A1 (0, 1, 2 or NA).
#' @export
read_bed_rows <- function(bed_file, rows, n) {
  bpr <- ceiling(n / 4)
  lut <- c(2L, NA_integer_, 1L, 0L)
  con <- file(bed_file, "rb"); on.exit(close(con))
  out <- matrix(NA_integer_, nrow = length(rows), ncol = n)
  for (i in seq_along(rows)) {
    seek(con, 3 + (rows[i] - 1) * bpr)
    b <- as.integer(readBin(con, "raw", bpr))
    g <- lut[rbind(b %% 4L, (b %/% 4L) %% 4L, (b %/% 16L) %% 4L, (b %/% 64L) %% 4L) + 1L]   # 4 people per byte, in order
    out[i, ] <- g[seq_len(n)]
  }
  out
}

# MAF filter. rule "each_panel": MAF >= maf_min in every panel with weight > 0 (same idea as find_LD, which required
# it in all three panels); rule "mixture": MAF of the mixture frequency sum_p w_p f_p >= maf_min.
# rule "keep_all" (default): no variant is dropped. Variants that are common in the mixture (MAF >= maf_min) get their
# estimated LD; variants that are rare, monomorphic or absent in the reference get no LD (independent of the others:
# identity row/column), because a correlation estimated from a handful of reference carriers is mostly noise.
maf_keep <- function(G, panels, wts, maf_min, rule) {
  use <- names(wts)[wts > 0]
  f <- vapply(use, function(p) rowMeans(G[, panels[[p]], drop = FALSE]) / 2, numeric(nrow(G)))
  f <- matrix(f, nrow = nrow(G))
  if (rule == "each_panel") return(apply(pmin(f, 1 - f) >= maf_min, 1, all))
  # "mixture" and "keep_all" both judge commonness in the mixture; keep_all keeps the rest without LD (see ld_full)
  fm <- drop(f %*% wts[use]); pmin(fm, 1 - fm) >= maf_min
}

#' Mixture LD of a weighted cohort of reference panels
#'
#' @param G ALT dosage, variants x all people.
#' @param panels Named list of column indices per panel (EUR, AMR, AFR).
#' @param wts Named panel weights (sum 1).
#' @param maf_min Minimum minor allele frequency.
#' @param rule MAF rule: "each_panel", "mixture" or "keep_all".
#' @return list(keep = variants kept, R = correlation among kept variants, unshrunk).
#' @export
mixture_ld <- function(G, panels, wts, maf_min = 0.01, rule = "each_panel") {
  keep <- maf_keep(G, panels, wts, maf_min, rule)
  if (!any(keep)) return(list(keep = keep, R = NULL))
  G <- G[keep, , drop = FALSE]
  use <- names(wts)[wts > 0]; wv <- wts[use]
  st <- lapply(panels[use], function(ix) { X <- G[, ix, drop = FALSE]; list(mu = rowMeans(X), C = stats::cov(t(X))) })
  mb <- Reduce(`+`, Map(function(s, x) x * s$mu, st, wv))
  S <- Reduce(`+`, Map(function(s, x) x * (s$C + tcrossprod(s$mu - mb)), st, wv))
  ok <- diag(S) > 1e-12                                       # guard: no variance in the mixture
  if (!all(ok)) { keep[which(keep)[!ok]] <- FALSE; S <- S[ok, ok, drop = FALSE] }
  if (!any(ok)) return(list(keep = keep, R = NULL))
  list(keep = keep, R = stats::cov2cor(S))
}

all_ld <- function(G, maf_min = 0.01) {
  f <- rowMeans(G) / 2; keep <- pmin(f, 1 - f) >= maf_min
  if (!any(keep)) return(list(keep = keep, R = NULL))
  G <- G[keep, , drop = FALSE]
  list(keep = keep, R = if (nrow(G) == 1) matrix(1) else stats::cor(t(G)))
}

#' Shrink an LD matrix toward the identity
#' @param R Correlation matrix.
#' @param lambda Shrinkage weight in [0, 1).
#' @return (1 - lambda) R + lambda I.
#' @export
shrink_ld <- function(R, lambda) (1 - lambda) * R + lambda * diag(nrow(R))

#' LD of one window under the keep_all rule, with the undefined-LD flags
#'
#' Three kinds of variant: \emph{undefined} (absent from the genotype file, or the same allele in everyone of the
#' chosen panel mix; the caller drops it), \emph{rare} (defined, MAF < maf_min in the mix: kept with no LD, an identity
#' row and column, \code{ld_ok = FALSE}) and \emph{common} (kept with its estimated LD, \code{ld_ok = TRUE}).
#'
#' @param J Number of window variants.
#' @param g_ok Indices (1..J) of the variants that have genotypes.
#' @param G ALT dosage of those variants (length(g_ok) x people).
#' @param panels,wts Panels and weights as in \code{mixture_ld}.
#' @param maf_min Minimum MAF for an LD estimate.
#' @param all_people TRUE for option "ALL" (plain correlation over every person; weights ignored).
#' @return list(R = J x J unshrunk LD, ld_ok, defined).
#' @export
ld_full <- function(J, g_ok, G, panels, wts, maf_min, all_people = FALSE) {
  R <- diag(J); ld_ok <- rep(FALSE, J); defined <- rep(FALSE, J)
  if (length(g_ok)) {
    if (all_people) fm <- rowMeans(G) / 2 else {
      use <- names(wts)[wts > 0]
      f <- matrix(vapply(use, function(p) rowMeans(G[, panels[[p]], drop = FALSE]) / 2, numeric(nrow(G))), nrow = nrow(G))
      fm <- drop(f %*% wts[use])
    }
    defined[g_ok] <- fm > 1e-9 & fm < 1 - 1e-9          # mixture variance > 0 exactly when 0 < mixture frequency < 1
    ld <- if (all_people) all_ld(G, maf_min) else mixture_ld(G, panels, wts, maf_min, "mixture")
    if (!is.null(ld$R)) { k <- g_ok[ld$keep]; R[k, k] <- ld$R; ld_ok[k] <- TRUE }
  }
  list(R = R, ld_ok = ld_ok, defined = defined)
}

#' The LD safeguard: may this window enter the model?
#'
#' A window passes only if R is J x J, all finite, symmetric, with unit diagonal and positive semi-definite (smallest
#' eigenvalue > -1e-8), and z is finite.
#' @param w A window: list with \code{z} (length J) and \code{R} (J x J).
#' @return TRUE or FALSE.
#' @export
validate_window <- function(w) {
  R <- w$R; J <- length(w$z)
  if (J < 1 || !is.matrix(R) || any(dim(R) != J) || any(!is.finite(R)) || any(!is.finite(w$z))) return(FALSE)
  if (!isSymmetric(unname(R), tol = 1e-8) || any(abs(diag(R) - 1) > 1e-6)) return(FALSE)
  J == 1 || min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > -1e-8
}

# ------------------------------------------------------------------------------------------------------------
# ld_window_from_genotypes: the per-window step of 01_build_windows.R (logic unchanged; moved into a function).
#   g: the window's variant rows (data.table: snp_key, alt, row = .bed row or NA, A1 = bim A1), G0: dosage matrix of
#   the needed .bed rows (rownames = row numbers). Returns the window (via mk_win) or NULL.
# ------------------------------------------------------------------------------------------------------------
ld_window_from_genotypes <- function(g, G0, panels, wts, cfg, mk_win) {
  opt <- cfg$ld$option; keep_all <- cfg$ld$maf_rule == "keep_all"
  g <- g[!duplicated(g$snp_key)]
  gi <- which(!is.na(g$row))                                         # variants with reference genotypes
  G <- matrix(as.numeric(G0[as.character(g$row[gi]), , drop = FALSE]), nrow = length(gi))
  if (length(gi)) {
    mu <- rowMeans(G, na.rm = TRUE); mi <- which(is.na(G), arr.ind = TRUE); if (nrow(mi)) G[mi] <- mu[mi[, 1]]
    flip <- g$A1[gi] != g$alt[gi]; G[flip, ] <- 2 - G[flip, ]        # ALT dosage (matches z_alt)
  }
  if (keep_all) {
    lf <- get_module("ld", opt)$window_ld(nrow(g), gi, G, panels, wts, cfg$ld$maf_min)
    k <- which(lf$defined)                                           # safeguard: undefined LD -> dropped
    if (!length(k)) return(NULL)
    return(mk_win(g[k], lf$R[k, k, drop = FALSE], lf$ld_ok[k]))
  }
  ld <- if (opt == "ALL") all_ld(G, cfg$ld$maf_min) else mixture_ld(G, panels, wts, cfg$ld$maf_min, cfg$ld$maf_rule)
  if (is.null(ld$R)) return(NULL)
  mk_win(g[ld$keep], ld$R)
}

# ------------------------------------------------------------------------------------------------------------
# LD module registry. window_ld(J, g_ok, G, panels, wts, maf_min) -> list(R, ld_ok, defined) (keep_all rule).
# ------------------------------------------------------------------------------------------------------------
register_builtin_ld <- function() {
  register_module("ld", "mixture", list(
    description = "weighted EUR/AMR/AFR cohort LD with the between-panel mean term (find_LD formula)",
    window_ld = function(J, g_ok, G, panels, wts, maf_min) ld_full(J, g_ok, G, panels, wts, maf_min, all_people = FALSE)))
  register_module("ld", "ALL", list(
    description = "plain correlation over every unrelated 1000 Genomes person (weights ignored)",
    window_ld = function(J, g_ok, G, panels, wts, maf_min) ld_full(J, g_ok, G, panels, wts, maf_min, all_people = TRUE)))
}

# ==========================================================================================================
# Choosing the LD option (find_LD): null far-peak calibration
# ==========================================================================================================

#' The LD options scored by the calibration
#'
#' Pure AMR (the reference), the 7 mixtures of EUR, AMR and AFR whose weights are halves, thirds or quarters, and
#' IDENTITY (no LD; a check that shows why inflation alone is not enough).
#' @return data.table(option, w_EUR, w_AMR, w_AFR).
#' @export
ld_options_default <- function() {
  opts <- data.table::data.table(option = c("AMR100", "EUR50_AMR50", "EUR50_AFR50", "AMR50_AFR50", "EUR33_AMR33_AFR33",
                                            "EUR50_AMR25_AFR25", "EUR25_AMR50_AFR25", "EUR25_AMR25_AFR50"),
                                 w_EUR = c(0, 1/2, 1/2, 0, 1/3, 1/2, 1/4, 1/4),
                                 w_AMR = c(1, 1/2, 0, 1/2, 1/3, 1/4, 1/2, 1/4),
                                 w_AFR = c(0, 0, 1/2, 1/2, 1/3, 1/4, 1/4, 1/2))
  rbind(opts, data.table::data.table(option = "IDENTITY", w_EUR = NA, w_AMR = NA, w_AFR = NA))
}

LD_LAMBDAS_DEFAULT <- c(0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1)

#' Panel weights from a calibration option name
#' @param option For example "EUR50_AMR25_AFR25" (33 means one third).
#' @return Named numeric weights (EUR, AMR, AFR) summing to 1.
#' @export
ld_weights_from_option <- function(option) {
  w <- c(EUR = 0, AMR = 0, AFR = 0)
  for (p in names(w)) { m <- regmatches(option, regexec(paste0(p, "([0-9]+)"), option))[[1]]
    if (length(m) == 2) w[p] <- if (m[2] == "33") 1 / 3 else as.numeric(m[2]) / 100 }
  if (sum(w) <= 0) stop("not a mixture option: ", option)
  w / sum(w)
}

#' Far-peak null pairs for the LD calibration
#'
#' For each CRE window, up to \code{f_per_bin} random peaks on the same chromosome per distance bin. Variants of the
#' window tested against such a far peak should have no real effect on it, so their z ~ N(0, R_donors).
#' @param cres data.table(peak, chrom, centre): the windows.
#' @param peaks data.table(peak_id, chrom, centre): every Kosoy peak.
#' @param f_per_bin Far peaks per window and bin (3).
#' @param bins Bin edges in bp (200-400, 400-700, 700-1000 kb).
#' @param seed Random seed (20261123).
#' @return data.table(window, far_peak, dist, bin).
#' @export
ld_null_pairs <- function(cres, peaks, f_per_bin = 3L, bins = c(2e5, 4e5, 7e5, 1e6), seed = 20261123L) {
  pk <- data.table::as.data.table(peaks)[, list(far_peak = peak_id, chrom, fcentre = centre)]
  cr <- data.table::as.data.table(cres)
  set.seed(seed)
  data.table::rbindlist(lapply(split(cr, by = "chrom"), function(w) {
    p <- pk[chrom == w$chrom[1]]
    x <- w[, list(window = peak, chrom, centre, lo = centre - bins[4], hi = centre + bins[4])]
    j <- p[x, on = list(chrom, fcentre > lo, fcentre < hi), list(window, far_peak = x.far_peak, dist = abs(x.fcentre - i.centre)),
           nomatch = NULL, allow.cartesian = TRUE]
    j <- j[dist >= bins[1]]
    j[, bin := cut(dist, bins, right = FALSE, labels = c("200-400kb", "400-700kb", "700-1000kb"))]
    j[, r := stats::runif(.N)][order(r)][, utils::head(.SD, f_per_bin), by = list(window, bin)][, r := NULL][]
  }))
}

#' Null caQTL tests for the LD calibration (window variants tested against far peaks), one chromosome
#'
#' R port of the scan's null_extract.py (find_LD 03_null_extract.py; same logic), so module 2 needs no Python. Reads
#' Kosoy's caQTL file in chunks and keeps the tests of window variants against the far peaks paired with their window,
#' only when Kosoy's allele pair equals the model's REF/ALT pair; z is re-oriented to the hg38 ALT allele.
#' @param chromosome Chromosome number or name.
#' @param windows_snps data.table(peak, chrom, pos, ref, alt, snp_key).
#' @param far_pairs data.table(window, far_peak, bin) from \code{ld_null_pairs()}.
#' @param caqtl_file Kosoy \code{combined_results_chr<N>_sorted.gz} (no header: chr start0 pos snp a1 a2 peak beta se z).
#' @param chunk Lines per chunk.
#' @return data.table(window, far_peak, bin, snp_key, z_alt).
#' @export
ld_null_extract <- function(chromosome, windows_snps, far_pairs, caqtl_file, chunk = 2e6) {
  CHR <- sub("^chr", "", as.character(chromosome))
  ws <- data.table::as.data.table(windows_snps)[chrom == paste0("chr", CHR), list(window = peak, pos, ref, alt, snp_key)]
  far <- data.table::as.data.table(far_pairs)[window %in% ws$window, list(window, far_peak, bin)]
  pos_ok <- unique(ws$pos); far_ok <- unique(far$far_peak)
  con <- gzfile(caqtl_file, "r"); on.exit(close(con))
  out <- list()
  repeat {
    x <- readLines(con, n = chunk)
    if (!length(x)) break
    ch <- data.table::fread(text = x, header = FALSE, sep = "\t", select = c(3, 5, 6, 7, 10),
                            col.names = c("pos", "a1", "a2", "peak", "z"), colClasses = list(character = c(5, 6, 7)))
    ch <- ch[pos %in% pos_ok & peak %in% far_ok]
    if (!nrow(ch)) next
    m <- merge(ch, ws, by = "pos", allow.cartesian = TRUE)
    m <- m[(a1 == ref & a2 == alt) | (a1 == alt & a2 == ref)]
    m <- merge(m, far, by.x = c("window", "peak"), by.y = c("window", "far_peak"))
    m[, z_alt := data.table::fifelse(a2 == alt, z, -z)]
    out[[length(out) + 1]] <- m[, list(window, far_peak = peak, bin, snp_key, z_alt)]
  }
  res <- data.table::rbindlist(out)
  if (!nrow(res)) return(data.table::data.table(window = character(0), far_peak = character(0), bin = character(0), snp_key = character(0), z_alt = numeric(0)))
  unique(res, by = c("window", "far_peak", "snp_key"))
}

#' Calibration statistics of one window for every LD option and lambda
#'
#' For a null vector z: T = z' R_lambda^-1 z over eigen-directions (lambda = 0: eigenvalue > 1e-6), df = number of
#' directions, null log-likelihood ll = -1/2 (T + log det R_lambda + df log 2 pi). Under the donors' LD, T ~ chi2(df).
#' @param G ALT dosage (J x people) of the window's variants.
#' @param z J x P matrix of null z vectors (one column per far peak).
#' @param panels Named list of person indices per panel.
#' @param opts Options table (\code{ld_options_default()}).
#' @param lambdas Shrinkage grid.
#' @return data.table(o, lambda, T, df, ll, p05, p001), one row per option x lambda x vector.
#' @export
ld_calib_window <- function(G, z, panels, opts = ld_options_default(), lambdas = LD_LAMBDAS_DEFAULT) {
  st <- lapply(panels, function(ix) { X <- G[, ix, drop = FALSE]; list(mu = rowMeans(X), C = stats::cov(t(X))) })
  res <- vector("list", nrow(opts))
  for (o in seq_len(nrow(opts))) {
    if (opts$option[o] == "IDENTITY") R <- diag(nrow(G)) else {
      wv <- c(EUR = opts$w_EUR[o], AMR = opts$w_AMR[o], AFR = opts$w_AFR[o])
      mb <- Reduce(`+`, Map(function(s, x) x * s$mu, st, wv))
      S <- Reduce(`+`, Map(function(s, x) x * (s$C + tcrossprod(s$mu - mb)), st, wv))
      R <- stats::cov2cor(S)
    }
    e <- eigen(R, symmetric = TRUE); pr <- crossprod(e$vectors, z)^2
    res[[o]] <- data.table::rbindlist(lapply(lambdas, function(l) {
      d <- (1 - l) * e$values + l; k <- if (l == 0) e$values > 1e-6 else rep(TRUE, length(d))
      T <- colSums(pr[k, , drop = FALSE] / d[k]); df <- sum(k); p <- stats::pchisq(T, df, lower.tail = FALSE)
      ll <- -0.5 * (T + sum(log(d[k])) + df * log(2 * pi))            # null log-likelihood of z under N(0, R_lambda)
      data.table::data.table(o = o, lambda = l, T = T, df = df, ll = ll, p05 = p < 0.05, p001 = p < 0.001)
    }))
  }
  data.table::rbindlist(res)
}

#' Calibrate every LD option on one chromosome
#'
#' Same loop as find_LD 04_calibrate.R. Variants: the window's variants with MAF >= maf_min in EUR, AMR and AFR each,
#' so every option sees the same variants. Only null vectors in which every window variant was tested are used.
#' @param chromosome Chromosome number or name ("22" or "chr22").
#' @param geno_prefix PLINK 1 prefix (.bed/.bim/.fam) of the unrelated 1000 Genomes people.
#' @param psam 1000 Genomes .psam (superpopulation per person).
#' @param null_z data.table(window, far_peak, bin, snp_key, z_alt) for this chromosome (from null_extract.py).
#' @param windows_snps data.table(peak, chrom, pos, ref, alt, snp_key).
#' @param cres data.table(peak, centre).
#' @param opts,lambdas Options and lambda grid.
#' @param block Genome block size for the bootstrap (5 Mb).
#' @param maf_min MAF filter (1\%).
#' @param verbose Print progress.
#' @return data.table summed per block x bin x option x lambda (n_vec, sum_T, sum_df, sum_ll, n_p05, n_p001).
#' @export
ld_calibrate_chr <- function(chromosome, geno_prefix, psam, null_z, windows_snps, cres, opts = ld_options_default(),
                             lambdas = LD_LAMBDAS_DEFAULT, block = 5e6, maf_min = 0.01, verbose = TRUE) {
  CHR <- sub("^chr", "", as.character(chromosome))
  bim <- data.table::fread(paste0(geno_prefix, ".bim"), header = FALSE, col.names = c("chr", "id", "cm", "pos", "A1", "A2"))
  fam <- data.table::fread(paste0(geno_prefix, ".fam"), header = FALSE)
  ps <- data.table::fread(psam); data.table::setnames(ps, 1, "IID")
  sp <- ps$SuperPop[match(as.character(fam[[2]]), ps$IID)]
  panels <- list(EUR = which(sp == "EUR"), AMR = which(sp == "AMR"), AFR = which(sp == "AFR"))
  pair <- function(a, b) ifelse(a < b, paste0(a, b), paste0(b, a))
  bim[, `:=`(row = .I, key = paste0("chr", sub("^chr", "", chr), ":", pos, ":", pair(A1, A2)))]
  bim <- bim[sub("^chr", "", chr) == CHR][!(duplicated(key) | duplicated(key, fromLast = TRUE))]
  nul <- data.table::as.data.table(null_z)
  ws <- data.table::as.data.table(windows_snps)[chrom == paste0("chr", CHR)]
  ws[, key := paste0(chrom, ":", pos, ":", pair(ref, alt))]
  ws[bim, `:=`(row = i.row, A1 = i.A1), on = "key"]
  ws <- ws[!is.na(row) & snp_key %in% nul$snp_key]
  cen <- data.table::as.data.table(cres)
  wins <- unique(ws$peak); out <- list(); skipped <- 0L
  for (b in split(wins, ceiling(seq_along(wins) / 300))) {
    wb <- ws[peak %in% b]
    G0 <- read_bed_rows(paste0(geno_prefix, ".bed"), sort(unique(wb$row)), nrow(fam)); rownames(G0) <- sort(unique(wb$row))
    acc <- list()
    for (wn in b) {
      w <- wb[peak == wn][!duplicated(row)]
      G <- G0[as.character(w$row), , drop = FALSE]
      G <- matrix(as.numeric(G), nrow = nrow(G)); mu <- rowMeans(G, na.rm = TRUE)
      mi <- which(is.na(G), arr.ind = TRUE); if (nrow(mi)) G[mi] <- mu[mi[, 1]]
      flip <- w$A1 != w$alt; G[flip, ] <- 2 - G[flip, ]                      # ALT dosage
      ok <- Reduce(`&`, lapply(panels, function(ix) { f <- rowMeans(G[, ix, drop = FALSE]) / 2; pmin(f, 1 - f) >= maf_min }))
      w <- w[ok]; G <- G[ok, , drop = FALSE]
      if (nrow(w) < 2) { skipped <- skipped + 1L; next }
      zz <- data.table::dcast(nul[window == wn & snp_key %in% w$snp_key], far_peak + bin ~ snp_key, value.var = "z_alt")
      if (nrow(zz) == 0) { skipped <- skipped + 1L; next }
      zz <- zz[stats::complete.cases(zz)]                                    # vectors with every window variant tested
      if (nrow(zz) == 0) { skipped <- skipped + 1L; next }
      z <- t(as.matrix(zz[, w$snp_key, with = FALSE]))
      r <- ld_calib_window(G, z, panels, opts, lambdas)
      r[, bin := rep(zz$bin, length.out = .N)]
      blk <- paste0("chr", CHR, ":", floor(cen[peak == wn]$centre / block))
      acc[[length(acc) + 1]] <- r[, list(n_vec = .N, sum_T = sum(T), sum_df = sum(df), sum_ll = sum(ll), n_p05 = sum(p05), n_p001 = sum(p001)),
                                  by = list(o, lambda, bin)][, block := blk]
    }
    if (length(acc)) out[[length(out) + 1]] <- data.table::rbindlist(acc)[, list(n_vec = sum(n_vec), sum_T = sum(sum_T), sum_df = sum(sum_df),
                                                                                 sum_ll = sum(sum_ll), n_p05 = sum(n_p05), n_p001 = sum(n_p001)),
                                                                          by = list(block, bin, o, lambda)]
    if (verbose) message("windows done: ", match(utils::tail(b, 1), wins), " / ", length(wins))
  }
  if (!length(out)) return(NULL)
  res <- data.table::rbindlist(out)[, list(n_vec = sum(n_vec), sum_T = sum(sum_T), sum_df = sum(sum_df), sum_ll = sum(sum_ll),
                                           n_p05 = sum(n_p05), n_p001 = sum(n_p001)), by = list(block, bin, o, lambda)]
  res <- cbind(opts[res$o], res[, !"o"])
  attr(res, "skipped") <- skipped
  res
}

#' Summarize the LD calibration and pick the best option
#'
#' Primary criterion: mean null log-likelihood per vector (higher = better), compared only at lambda > 0, where every
#' R_lambda has full rank. Secondary: inflation sum(T)/sum(df) (1 = perfect) and the share of vectors with p < 0.05 and
#' p < 0.001. Uncertainty: bootstrap over genome blocks (B = 500) for inflation and for the log-likelihood difference
#' from the reference option (pure AMR).
#' @param d Calibration rows (\code{ld_calibrate_chr} outputs, all chromosomes, rbind-ed).
#' @param B Bootstrap replicates.
#' @param ref Reference option ("AMR100").
#' @param seed Seed (1).
#' @return list(all, best_vs_ref, by_bin, overall).
#' @export
ld_summarize_calibration <- function(d, B = 500L, ref = "AMR100", seed = 1) {
  set.seed(seed); d <- data.table::as.data.table(d)
  tot <- d[, list(n_vec = sum(n_vec), inflation = sum(sum_T) / sum(sum_df), p05 = sum(n_p05) / sum(n_vec),
                  p001 = sum(n_p001) / sum(n_vec), ll_per_vec = sum(sum_ll) / sum(n_vec)), by = list(option, w_EUR, w_AMR, w_AFR, lambda)]
  blk <- d[, list(T = sum(sum_T), df = sum(sum_df), ll = sum(sum_ll), n = sum(n_vec)), by = list(block, option, lambda)]
  bl <- unique(blk$block)
  bt <- data.table::rbindlist(lapply(seq_len(B), function(i) {
    s <- data.table::data.table(block = sample(bl, replace = TRUE))[, .N, by = block]
    blk[s, on = "block", nomatch = NULL][, list(infl = sum(T * N) / sum(df * N), llv = sum(ll * N) / sum(n * N)), by = list(option, lambda)][, rep := i]
  }))
  bt[bt[option == ref], `:=`(ref_llv = i.llv), on = list(lambda, rep)]
  ci <- bt[, list(infl_lo = stats::quantile(infl, 0.025), infl_hi = stats::quantile(infl, 0.975),
                  dll_vs_ref = stats::median(llv - ref_llv), dll_lo = stats::quantile(llv - ref_llv, 0.025),
                  dll_hi = stats::quantile(llv - ref_llv, 0.975)), by = list(option, lambda)]
  tot <- ci[tot, on = list(option, lambda)]
  data.table::setcolorder(tot, c("option", "w_EUR", "w_AMR", "w_AFR", "lambda", "n_vec", "ll_per_vec", "dll_vs_ref", "dll_lo", "dll_hi",
                                 "inflation", "infl_lo", "infl_hi", "p05", "p001"))
  cand <- tot[lambda > 0 & option != "IDENTITY"]
  best <- cand[, .SD[which.max(ll_per_vec)], by = lambda]
  cols <- c("lambda", "option", "ll_per_vec", "dll_vs_ref", "dll_lo", "dll_hi", "inflation", "infl_lo", "infl_hi", "p05", "p001")
  cmp <- rbind(best[, c(list(which = "best"), .SD), .SDcols = cols],
               tot[option == ref & lambda > 0, c(list(which = "reference"), .SD), .SDcols = cols],
               tot[option == "IDENTITY" & lambda > 0, c(list(which = "IDENTITY (check)"), .SD), .SDcols = cols])
  data.table::setorder(cmp, lambda, which)
  overall <- cand[which.max(ll_per_vec)]
  bb <- d[lambda == overall$lambda & option %in% c(overall$option, ref),
          list(n_vec = sum(n_vec), ll_per_vec = sum(sum_ll) / sum(n_vec), inflation = sum(sum_T) / sum(sum_df), p05 = sum(n_p05) / sum(n_vec)),
          by = list(option, bin)]
  list(all = tot[order(lambda, -ll_per_vec)], best_vs_ref = cmp, by_bin = bb[order(option, bin)], overall = overall)
}
