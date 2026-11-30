# ==========================================================================================================
# simulate.R -- a small simulated window file with known effects, in the exact format of module 3's output, for the
# tests and the quickstart. Nothing here comes from real data.
#
# Truth (defaults): each CRE is under local genetic control ("active") with probability p_active, higher in more open
# CREs. In an active CRE, variant j has beta_j ~ N(theta[c_j] delta_j, s_r w[c_j]) with s_r = exp(log_s0 + gamma_open x_r)
# (x_r = openness, z-scored) and w[flank_nomotif] = 1. TF groups: by default two (TG_A strong and directional, TG_B
# weaker with no direction); with n_groups > 2, n_groups groups with random weights and directions. Then
# z_r = sqrt(n) R beta + e, e ~ N(0, R) (the RSS model, z scale). LD R is an AR(1) correlation along the window
# (rho_r drawn per window), shrunk by lambda. Each CRE also gets an ENCODE class, a Kosoy-style annotationSimple and a
# distance to the TSS (random), and each motif variant a motif id, so that every module-6 output can be built.
# ==========================================================================================================

#' Simulate a window file with known effects
#'
#' @param n_windows Number of CRE windows.
#' @param J Typical number of variants per window (each window has J - 4 ... J + 4, at least 3).
#' @param seed Random seed.
#' @param n Effective sample size (93).
#' @param p_active Share of CREs under local genetic control (at average openness).
#' @param log_s0,gamma_open Effect scale: log s_r = log_s0 + gamma_open * openness.
#' @param n_groups Number of TF groups. NULL or 2 = the default two groups (w, theta, class_prob as given); any other
#'   number = groups TG_1 .. TG_n with random w (1 to 25), theta (N(0, 0.03^2)) and equal shares of 16\% of variants.
#' @param w Relative prior variance per class (flank_nomotif = 1).
#' @param theta Direction per TF group (effect per unit of motif-score change).
#' @param class_prob Share of variants per motif class (the rest are peak/flank no-motif by position).
#' @param rho_max Largest AR(1) LD correlation.
#' @param lambda LD shrinkage applied to R.
#' @param n_chrom Windows are spread over chr1..chr<n_chrom> (chr8, chr9 = the primary test split).
#' @param half_bp Window half-width (variants lie within +-half_bp of the centre; the peak body is +-250 bp).
#' @return list(wins, cre, classes, tf_groups, settings, truth): the window-file format of \code{build_windows()}.
#' @export
simulate_window_file <- function(n_windows = 400, J = 12, seed = 1, n = 93, p_active = 0.3, log_s0 = log(0.01),
                                 gamma_open = 0.5, n_groups = NULL,
                                 w = c(TG_A = 25, TG_B = 5, other_motif = 1.5, peak_nomotif = 3, flank_nomotif = 1),
                                 theta = c(TG_A = 0.06, TG_B = 0),
                                 class_prob = c(TG_A = 0.08, TG_B = 0.08, other_motif = 0.15),
                                 rho_max = 0.7, lambda = 0.002, n_chrom = 10, half_bp = 2000) {
  set.seed(seed)
  w <- unlist(w); theta <- unlist(theta); class_prob <- unlist(class_prob)
  if (!is.null(n_groups) && n_groups != 2) {
    g <- paste0("TG_", seq_len(n_groups))
    theta <- stats::setNames(round(stats::rnorm(n_groups, 0, 0.03), 4), g)
    w <- c(stats::setNames(round(exp(stats::runif(n_groups, 0, log(25))), 3), g), other_motif = 1.5, peak_nomotif = 3, flank_nomotif = 1)
    class_prob <- c(stats::setNames(rep(0.16 / n_groups, n_groups), g), other_motif = 0.15)
  }
  tf_groups <- names(theta)
  classes <- c(tf_groups, "other_motif", "peak_nomotif", "flank_nomotif")
  labs <- c("PLS", "dELS", "pELS", "CA-CTCF", "CA", "unlabeled")
  kos <- c("Promoter", "5' UTR", "Intron", "Exon", "3' UTR", "Downstream", "Distal Intergenic")
  openness <- stats::rnorm(n_windows)
  active <- stats::runif(n_windows) < stats::plogis(stats::qlogis(p_active) + 0.5 * openness)
  s_r <- exp(log_s0 + gamma_open * openness)
  wins <- vector("list", n_windows); beta_all <- vector("list", n_windows)
  chrom <- paste0("chr", (seq_len(n_windows) - 1) %% n_chrom + 1)
  centre <- 1e6 + seq_len(n_windows) * 1e5
  hb <- as.integer(half_bp)
  for (i in seq_len(n_windows)) {
    Ji <- max(3L, J + sample(-4:4, 1))
    off <- sort(sample(-hb:hb, Ji))
    in_peak <- abs(off) <= 250
    u <- stats::runif(Ji); cp <- cumsum(class_prob)
    cls <- ifelse(u < cp[1], names(cp)[1], NA_character_)
    for (k in seq_along(cp)[-1]) cls <- ifelse(is.na(cls) & u < cp[k], names(cp)[k], cls)
    cls[is.na(cls)] <- ifelse(in_peak[is.na(cls)], "peak_nomotif", "flank_nomotif")
    delta <- ifelse(cls %in% tf_groups, round(stats::rnorm(Ji, 0, 3), 3), 0)
    rho <- stats::runif(1, 0.2, rho_max)
    R0 <- rho^abs(outer(seq_len(Ji), seq_len(Ji), "-"))
    R <- shrink_ld(R0, lambda)
    beta <- rep(0, Ji)
    if (active[i]) {
      th <- ifelse(cls %in% tf_groups, theta[cls], 0); th[is.na(th)] <- 0
      beta <- stats::rnorm(Ji, th * delta, sqrt(s_r[i] * w[cls]))
    }
    z <- drop(sqrt(n) * R %*% beta + t(chol(R)) %*% stats::rnorm(Ji))
    pos <- centre[i] + off
    snp <- paste0(chrom[i], ":", pos, ":A:G")
    motif_id <- ifelse(cls %in% tf_groups, paste0("MOTIF_", cls, "_", sample(1:3, Ji, replace = TRUE)),
                       ifelse(cls == "other_motif", paste0("MOTIF_bg_", sample(1:5, Ji, replace = TRUE)), ""))
    wins[[i]] <- list(peak = sprintf("SimPeak_%04d", i), chrom = chrom[i], snp = snp, pos = pos, z = z, R = R,
                      cls = cls, delta = delta, in_peak = in_peak, offset = off, ld_ok = rep(TRUE, Ji))
    beta_all[[i]] <- data.table::data.table(peak = wins[[i]]$peak, snp = snp, beta = beta, class = cls, delta = delta, z = z,
                                            in_peak = in_peak, active = active[i], motif_id = motif_id)
  }
  lab <- sample(labs, n_windows, replace = TRUE, prob = c(0.1, 0.35, 0.15, 0.05, 0.1, 0.25))
  cre <- data.table::data.table(peak = vapply(wins, `[[`, "", "peak"), chrom = chrom, centre = centre,
                                start = centre - 251, end = centre + 250, label_ENCODE = lab)
  cre[, label5 := get_module("labels", "encode")$assign(cre)]
  cre[, `:=`(openness = openness, resid_sd = exp(stats::rnorm(n_windows, 0, 0.2)),
             J = vapply(wins, function(x) length(x$z), 0), in_peak_share = vapply(wins, function(x) mean(x$in_peak), 0),
             n_motif_sites = stats::rpois(n_windows, 2),
             annotationSimple = sample(kos, n_windows, replace = TRUE, prob = c(0.21, 0.01, 0.34, 0.02, 0.01, 0.01, 0.40)),
             distanceToTSS = round(stats::rnorm(n_windows, 0, 3e4)))]
  truth <- list(active = active, s_r = s_r, w = w, theta = theta, log_s0 = log_s0, gamma_open = gamma_open,
                variants = data.table::rbindlist(beta_all))
  list(wins = wins, cre = cre, classes = classes, tf_groups = tf_groups,
       settings = list(simulated = TRUE, seed = seed, n = n, lambda_sim = lambda, half_bp = half_bp), truth = truth)
}

# ==========================================================================================================
# Window exchange format: a language-neutral folder holding a window file, read and written identically by the R and
# the Python package (tests/cross). Numbers are written with 17 significant digits, so they round-trip exactly.
#   meta.yaml            classes, tf_groups, settings, truth scalars (simulated files)
#   cre.tsv              the CRE table (one row per window, window order)
#   variants.tsv         win (1-based window index), peak, chrom, snp, pos, z, cls, delta, in_peak, offset, ld_ok
#   ld.tsv               win, i, j, r: the lower triangle (i >= j, 1-based) of each window's R (already shrunk)
#   truth_variants.tsv   simulated files only: peak, snp, beta, class, delta, z, in_peak, active, motif_id
#   truth_cre.tsv        simulated files only: peak, active, s_r
# ==========================================================================================================
fmt17 <- function(x) if (is.double(x)) ifelse(is.na(x), "NA", sprintf("%.17g", x)) else if (is.logical(x)) ifelse(is.na(x), "NA", ifelse(x, "TRUE", "FALSE")) else ifelse(is.na(x), "NA", as.character(x))
write_tsv17 <- function(x, f) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  for (j in seq_along(x)) x[[j]] <- fmt17(x[[j]])
  utils::write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
read_tsv17 <- function(f) {
  x <- data.table::fread(f, sep = "\t", quote = "", na.strings = "NA", showProgress = FALSE)
  if ("peak" %in% names(x)) x[, peak := as.character(peak)]
  x
}

#' Write / read a window file in the language-neutral exchange format
#'
#' The same folder can be read by the Python package (\code{hiddencredit.windows.read_window_exchange}), so both
#' languages can run on identical inputs.
#' @param d Window object (as from \code{build_windows()} or \code{simulate_window_file()}).
#' @param dir Output folder (created).
#' @return write: the folder (invisibly); read: the window object.
#' @export
write_window_exchange <- function(d, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  st <- d$settings[intersect(names(d$settings), c("simulated", "seed", "n", "lambda_sim", "half_bp"))]
  tr <- if (is.null(d$truth)) NULL else list(w = as.list(d$truth$w), theta = as.list(d$truth$theta), log_s0 = d$truth$log_s0,
                                            gamma_open = d$truth$gamma_open)
  yaml::write_yaml(list(classes = d$classes, tf_groups = d$tf_groups, settings = st, truth = tr), file.path(dir, "meta.yaml"),
                   precision = 17)
  write_tsv17(d$cre, file.path(dir, "cre.tsv"))
  v <- data.table::rbindlist(lapply(seq_along(d$wins), function(i) { w <- d$wins[[i]]
    data.table::data.table(win = i, peak = w$peak, chrom = w$chrom, snp = w$snp, pos = as.double(w$pos), z = as.double(w$z), cls = w$cls,
                           delta = as.double(w$delta), in_peak = w$in_peak, offset = as.double(w$offset), ld_ok = w$ld_ok) }))
  write_tsv17(v, file.path(dir, "variants.tsv"))
  ld <- data.table::rbindlist(lapply(seq_along(d$wins), function(i) { R <- d$wins[[i]]$R; ij <- which(lower.tri(R, diag = TRUE), arr.ind = TRUE)
    data.table::data.table(win = i, i = ij[, 1], j = ij[, 2], r = R[ij]) }))
  write_tsv17(ld, file.path(dir, "ld.tsv"))
  if (!is.null(d$truth)) {
    write_tsv17(d$truth$variants, file.path(dir, "truth_variants.tsv"))
    write_tsv17(data.table::data.table(peak = d$cre$peak, active = d$truth$active, s_r = d$truth$s_r), file.path(dir, "truth_cre.tsv"))
  }
  invisible(dir)
}

#' @rdname write_window_exchange
#' @export
read_window_exchange <- function(dir) {
  meta <- yaml::read_yaml(file.path(dir, "meta.yaml"))
  cre <- read_tsv17(file.path(dir, "cre.tsv"))
  v <- read_tsv17(file.path(dir, "variants.tsv")); ld <- read_tsv17(file.path(dir, "ld.tsv"))
  vs <- split(v, by = "win", keep.by = FALSE); ls_ <- split(ld, by = "win", keep.by = FALSE)
  wins <- lapply(seq_len(nrow(cre)), function(i) {
    g <- vs[[as.character(i)]]; l <- ls_[[as.character(i)]]; J <- nrow(g)
    R <- matrix(0, J, J); R[cbind(l$i, l$j)] <- l$r; R[cbind(l$j, l$i)] <- l$r
    list(peak = g$peak[1], chrom = g$chrom[1], snp = g$snp, pos = as.double(g$pos), z = as.double(g$z), R = R, cls = g$cls,
         delta = as.double(g$delta), in_peak = as.logical(g$in_peak), offset = as.double(g$offset), ld_ok = as.logical(g$ld_ok))
  })
  d <- list(wins = wins, cre = cre, classes = as.character(unlist(meta$classes)), tf_groups = as.character(unlist(meta$tf_groups)),
            settings = meta$settings)
  if (file.exists(file.path(dir, "truth_variants.tsv"))) {
    tv <- read_tsv17(file.path(dir, "truth_variants.tsv")); tc <- read_tsv17(file.path(dir, "truth_cre.tsv"))
    tv[is.na(motif_id), motif_id := ""]
    d$truth <- list(active = as.logical(tc$active), s_r = tc$s_r, w = unlist(meta$truth$w), theta = unlist(meta$truth$theta),
                    log_s0 = meta$truth$log_s0, gamma_open = meta$truth$gamma_open, variants = tv)
  }
  d
}
