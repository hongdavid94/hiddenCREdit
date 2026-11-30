# ==========================================================================================================
# heldout.R -- MODULE 6: held-out chromosome results. For each model (default hidden = main, encode, kosoy, plus the one-state
# baseline "none") and each held-out chromosome (default chr22, chr16, chr11, chr6, chr1: small to large), fit on all
# other autosomes and score the held-out chromosome. Each chromosome is the split "ho_<chr>" (added by read_config from
# heldout.chrs); the older multi-chromosome splits (primary = chr8 + chr9, second = chr3 + chr5 + chr11) stay available.
# Output: <paths.table>/<run name>/heldout_results.tsv (docs/outputs.md).
# ==========================================================================================================

#' The (model x held-out chromosome) task grid of a run
#' @param config Config path (with models: and heldout.chrs).
#' @param paths_file,overrides Passed to read_config().
#' @param include_baseline Add the one-state model "none".
#' @return data.table(task, model, heldout_chr, split).
#' @export
heldout_tasks <- function(config, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL, include_baseline = TRUE) {
  base <- read_config(config, paths_file, overrides)
  models <- c(base$model_names, if (include_baseline && !"none" %in% base$model_names) "none")
  chrs <- as.character(unlist(base$heldout$chrs))
  g <- data.table::CJ(model = models, heldout_chr = chrs, sorted = FALSE)
  g[, `:=`(task = .I, split = paste0("ho_", heldout_chr))]
  g[, list(task, model, heldout_chr, split)]
}

#' Run the held-out chromosome fits and/or their summary table
#'
#' @param config Config path.
#' @param tasks Task numbers of \code{heldout_tasks()} to fit (default: all; an array job passes one).
#' @param steps "fit" and/or "outputs".
#' @param seeds Random starts per task (the best training log-likelihood is used).
#' @param smoke Smoke fits.
#' @param paths_file,overrides,cores As in run_models().
#' @return Invisibly, the results table (outputs step) or the task grid.
#' @export
run_heldout <- function(config, tasks = NULL, steps = c("fit", "outputs"), seeds = 1, smoke = FALSE,
                        paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL,
                        cores = as.integer(Sys.getenv("NSLOTS", "1"))) {
  g <- heldout_tasks(config, paths_file, overrides)
  if ("fit" %in% steps) {
    todo <- if (is.null(tasks)) g else g[task %in% tasks]
    for (i in seq_len(nrow(todo))) {
      cfg <- read_config(config, paths_file, overrides, model = todo$model[i])
      for (s in seeds) run_fit(cfg, todo$split[i], s, smoke = smoke, posteriors = isTRUE(cfg$heldout$posteriors), cores = cores)
    }
  }
  if ("outputs" %in% steps) return(invisible(heldout_results(config, g, smoke, paths_file, overrides)))
  invisible(g)
}

# paired bootstrap over CREs of a per-CRE difference
boot_ci <- function(x, B = 1000, seed = 1) {
  if (!length(x)) return(c(NA_real_, NA_real_))
  set.seed(seed); b <- replicate(B, sum(x[sample.int(length(x), replace = TRUE)]))
  stats::quantile(b, c(0.025, 0.975), names = FALSE)
}

heldout_results <- function(config, g, smoke = FALSE, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL) {
  cfgs <- stats::setNames(lapply(unique(g$model), function(m) read_config(config, paths_file, overrides, model = m)), unique(g$model))
  c1 <- cfgs[[1]]; d <- readRDS(windows_file(c1))
  od <- file.path(c1$paths$table, paste0(c1$run_name, if (smoke) "_smoke" else "")); dir.create(od, recursive = TRUE, showWarnings = FALSE)
  J <- stats::setNames(d$cre$J, d$cre$peak)
  topz <- data.table::rbindlist(lapply(d$wins, function(w) data.table::data.table(peak = w$peak, top_z = w$snp[which.max(abs(w$z))])))
  rows <- list(); tl <- list()
  for (i in seq_len(nrow(g))) {
    m <- g$model[i]; cfg <- cfgs[[m]]; f <- best_fit_dir(cfg, g$split[i], smoke)
    if (is.null(f) || !file.exists(file.path(f, "test_loglik_per_cre.tsv.gz"))) { warning("no held-out fit for ", m, " / ", g$heldout_chr[i]); next }
    x <- data.table::fread(file.path(f, "test_loglik_per_cre.tsv.gz")); s <- data.table::fread(file.path(f, "summary.tsv"))
    tl[[paste(m, g$heldout_chr[i])]] <- x[, list(model = m, heldout_chr = g$heldout_chr[i], peak, loglik, loglik_z)]
    lead <- NA_real_
    sp <- file.path(f, "snp_posteriors.tsv.gz")
    if (file.exists(sp)) {
      po <- data.table::fread(sp)[peak %in% x$peak]
      if ("pip" %in% names(po)) po[, sc := pip] else po[, sc := abs(post_mean_beta / pmax(post_sd_beta, 1e-12))]
      ld <- po[order(peak, -sc)][!duplicated(peak), list(peak, lead = snp)]
      lead <- mean(merge(ld, topz, by = "peak")[, lead == top_z])
    }
    rows[[length(rows) + 1]] <- data.table::data.table(model = m, heldout_chr = g$heldout_chr[i], fit = basename(f),
      engine = cfg$engine, mode = cfg$states$mode, z_scale = cfg$likelihood$z_scale, n_cre = nrow(x), n_snp = sum(J[x$peak], na.rm = TRUE),
      loglik_z = sum(x$loglik_z), loglik_fit_scale = sum(x$loglik), loglik_z_per_cre = mean(x$loglik_z),
      loglik_tfgroup_z = if ("loglik_tfgroup" %in% names(x)) sum(x$loglik_tfgroup) else NA_real_,
      iterations = if ("iterations" %in% names(s)) s$iterations else NA_integer_, converged = if ("converged" %in% names(s)) s$converged else NA,
      lead_agrees_top_z = lead)
  }
  res <- data.table::rbindlist(rows, fill = TRUE)
  TL <- data.table::rbindlist(tl)
  B <- as.integer(c1$heldout$B); sd_ <- as.integer(c1$heldout$seed)
  res[, c("diff_z_vs_none", "diff_lo", "diff_hi", "diff_per_cre_vs_none") := {
    out <- list(NA_real_, NA_real_, NA_real_, NA_real_)
    r0 <- TL[model == "none" & heldout_chr == .BY$heldout_chr]
    r1 <- TL[model == .BY$model & heldout_chr == .BY$heldout_chr]
    if (nrow(r0) && nrow(r1)) {
      dd <- merge(r1[, list(peak, l1 = loglik_z)], r0[, list(peak, l0 = loglik_z)], by = "peak")[, l1 - l0]
      ci <- boot_ci(dd, B, sd_); out <- list(sum(dd), ci[1], ci[2], mean(dd))
    }
    out }, by = list(model, heldout_chr)]
  data.table::setcolorder(res, c("model", "heldout_chr", "n_cre", "n_snp", "loglik_z", "loglik_fit_scale", "z_scale", "loglik_z_per_cre",
                                 "diff_z_vs_none", "diff_lo", "diff_hi", "diff_per_cre_vs_none", "loglik_tfgroup_z", "lead_agrees_top_z",
                                 "engine", "mode", "iterations", "converged", "fit"))
  data.table::fwrite(res, file.path(od, "heldout_results.tsv"), sep = "\t")
  message("held-out results written to ", file.path(od, "heldout_results.tsv"))
  res
}
