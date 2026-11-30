# ==========================================================================================================
# run_pipeline.R -- the runner: one fit per (config, split, seed), the summary over fits, and the module dispatcher.
# Sources: investigation/20261123_train-model/script/02_fit.R (checks, split, smoke subset, outputs) and
#          investigation/20261123_train-model/script/03_summarize.R (tables over fits). Logic unchanged; the engine
#          is chosen from the registry, and engine-specific outputs come back as named tables.
#
# Engine contract (registry "engine"): run(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke) returns
#   list(summary = named list of scalars, params = any R object (saved as params.rds), tables = named list of
#        data.tables (written as <name>.tsv), test_loglik = data.table(peak, loglik, loglik_z, loglik_tfgroup, n_tfgroup) or
#        NULL, cre_states = data.table or NULL, snp_posteriors = data.table(peak, snp, z, post_mean_beta, post_sd_beta
#        [, pip, cs]) or NULL)
# ==========================================================================================================

fit_name <- function(cfg, split, seed, smoke) paste0(cfg$name, "_", split, "_seed", seed, if (smoke) "_smoke" else "")

#' Run one fit (modules 4 and 5)
#'
#' Loads the window file that matches the config, checks the LD safeguard and the window settings, splits train and
#' test windows, runs the configured engine and writes its outputs to \code{<paths.fits>/<name>_<split>_seed<s>/}.
#' @param cfg Config from \code{read_config()}.
#' @param split Held-out split name in the config ("primary" or "second").
#' @param seed Random start.
#' @param smoke TRUE: 3,000 training / 1,000 test windows and 5 iterations (a code check).
#' @param posteriors TRUE: also write per-variant posteriors (large).
#' @param cores Cores (default NSLOTS or 1).
#' @return The fit folder (invisibly).
#' @export
run_fit <- function(cfg, split = "primary", seed = 1, smoke = FALSE, posteriors = FALSE,
                    cores = as.integer(Sys.getenv("NSLOTS", "1"))) {
  check_engine(cfg)
  check_ld_filled(cfg)
  ensure_dirs(cfg)
  impl <- get_module("engine", cfg$engine)
  if (!split %in% names(cfg$split)) stop("split '", split, "' not defined in ", cfg$config_file)
  name <- fit_name(cfg, split, seed, smoke)
  out <- file.path(cfg$paths$fits, name); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  cat("[", format(Sys.time()), "] ", name, " | engine ", cfg$engine, " | cores ", cores, "\n", sep = "")
  file.copy(cfg$config_file, file.path(out, "config_used.yaml"), overwrite = TRUE)
  yaml::write_yaml(cfg, file.path(out, "config_resolved.yaml"))

  wf <- windows_file(cfg)
  if (!file.exists(wf)) stop("window file missing: ", wf, "\n  run module 3 first: Rscript r/scripts/03_windows.R --config ", cfg$config_file)
  d <- readRDS(wf)
  bad_w <- which(!vapply(d$wins, validate_window, TRUE))
  if (length(bad_w)) stop("LD safeguard: ", length(bad_w), " window(s) have undefined or invalid LD (first: ",
                          d$wins[[bad_w[1]]]$peak, "). Rebuild the windows (module 3); the model is not run.")
  if (!identical(d$settings$fingerprint, windows_fingerprint(cfg)))
    stop("the motif / ld / window / variants settings of ", cfg$config_file, " differ from those the window file was built with; rebuild it")
  stopifnot(identical(d$cre$peak, vapply(d$wins, `[[`, "", "peak")))
  te_all <- in_test(d$cre$chrom, d$cre$centre, cfg$split[[split]])
  tr <- which(!te_all); te <- which(te_all)
  if (!length(te)) stop("no test windows for split ", split)
  if (smoke) { set.seed(1); tr <- sort(sample(tr, min(3000, length(tr)))); te <- sort(sample(te, min(1000, length(te)))) }
  max_iter <- if (smoke) 5L else as.integer(cfg$fit$max_iter)
  want_po <- posteriors || isTRUE(impl$always_posteriors)

  t0 <- Sys.time()
  cfg$current_split <- split                             # [2026-11-25] for states.init_from (reference fit of this split)
  r <- impl$run(d, cfg, tr, te, te_all, seed, cores, max_iter, want_po, smoke)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  summ <- data.table::as.data.table(c(list(name = name, config = cfg$name, config_file = cfg$config_file,
    windows_id = d$settings$windows_id, split = split, test_chr = paste(cfg$split[[split]]$test_chr, collapse = ","),
    seed = seed, smoke = smoke, engine = cfg$engine, motif_cutoff = cfg$motif$cutoff, ld = d$settings$ld_tag,
    lambda = d$settings$lambda, n_train = length(tr), n_test = length(te)), r$summary, list(minutes = round(mins, 1))))
  data.table::fwrite(summ, file.path(out, "summary.tsv"), sep = "\t")
  params <- r$params; if (is.list(params)) { params$config <- cfg; params$windows_id <- d$settings$windows_id; params$windows_settings <- d$settings }
  saveRDS(params, file.path(out, "params.rds"))
  for (nm in names(r$tables)) data.table::fwrite(r$tables[[nm]], file.path(out, paste0(nm, ".tsv")), sep = "\t")
  if (!is.null(r$test_loglik)) data.table::fwrite(r$test_loglik, file.path(out, "test_loglik_per_cre.tsv.gz"), sep = "\t")
  # [2026-11-25] window.low_confidence_regions (e.g. the MHC): those CREs are fitted as usual and marked in the outputs
  mark_lc <- function(x) {
    if (is.null(x) || !"low_conf_region" %in% names(d$cre) || !"peak" %in% names(x)) return(x)
    x <- data.table::copy(data.table::as.data.table(x)); lc <- d$cre[, list(peak, low_conf_region)]
    x[lc, low_conf_region := i.low_conf_region, on = "peak"][]
  }
  r$cre_states <- mark_lc(r$cre_states); r$snp_posteriors <- mark_lc(r$snp_posteriors)
  if (!is.null(r$cre_states)) data.table::fwrite(r$cre_states, file.path(out, "cre_states.tsv.gz"), sep = "\t")
  if (!is.null(r$snp_posteriors)) data.table::fwrite(r$snp_posteriors, file.path(out, "snp_posteriors.tsv.gz"), sep = "\t")
  # [flags 2026-11-24] variants with an impossible effect on the correlation scale (|E[beta]| > 1): almost always a borrowed-
  # LD artefact (two variants near-identical in the reference panel but with different z). Written even when empty.
  if (!is.null(r$snp_posteriors) && "post_mean_beta" %in% names(r$snp_posteriors))
    data.table::fwrite(r$snp_posteriors[abs(post_mean_beta) > 1], file.path(out, "flags_large_effects.tsv"), sep = "\t")
  print(summ)
  cat("[", format(Sys.time()), "] done\n", sep = "")
  invisible(out)
}

#' Summarize every finished fit (tables and figures)
#'
#' Best start = highest training log-likelihood among the seeds of one (config, split). Held-out comparison: paired
#' difference of the z-scale held-out log-likelihood (and the TF-group-restricted metric) against the reference config of
#' the same window file and split (states = none if present, else the first), with a 5-Mb block bootstrap (B = 500).
#' Source: train-model 03_summarize.R (tables 01-11, w heat maps).
#' @param cfg Config (only its paths are used).
#' @param smoke TRUE: only *_smoke fits; table names get the prefix smoke_.
#' @param B Bootstrap replicates.
#' @return The best-fit table (invisibly).
#' @export
summarize_fits <- function(cfg, smoke = FALSE, B = 500L) {
  ensure_dirs(cfg)
  pre <- if (smoke) "smoke_" else ""; BLOCK <- 5e6; set.seed(1)
  TB <- cfg$paths$table; FG <- cfg$paths$figure; FD <- cfg$paths$fits
  dirs <- list.dirs(FD, recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs, "summary.tsv")) & (grepl("_smoke$", dirs) == smoke)]
  if (!length(dirs)) stop("no finished fits in ", FD, if (smoke) " (smoke)" else "")
  rd <- function(f, dd = dirs) data.table::rbindlist(lapply(dd, function(x) { p <- file.path(x, f); if (file.exists(p)) data.table::fread(p)[, fit := basename(x)] }), fill = TRUE)
  fits <- rd("summary.tsv")
  data.table::fwrite(fits, file.path(TB, paste0(pre, "01_fits_all.tsv")), sep = "\t")
  if (!"loglik_train" %in% names(fits)) fits[, loglik_train := NA_real_]
  if (!"mode" %in% names(fits)) fits[, mode := NA_character_]
  best <- fits[order(-loglik_train)][, .SD[1], by = list(config, split)]
  best[, n_starts := fits[best, on = list(config, split), .N, by = .EACHI]$N]
  data.table::fwrite(best, file.path(TB, paste0(pre, "02_best_fits.tsv")), sep = "\t")
  cat("fits:", nrow(fits), "| best fits:", nrow(best), "\n")

  # ---- held-out (fits with a held-out log-likelihood only)
  hb <- best[file.exists(file.path(FD, fit, "test_loglik_per_cre.tsv.gz"))]
  if (nrow(hb)) {
    cre_of <- function(wid) {                            # chrom / centre of the windows (from the window file)
      wf <- file.path(cfg$paths$work, paste0("windows_", wid, ".rds"))
      if (file.exists(wf)) readRDS(wf)$cre[, list(peak, chrom, centre)] else NULL
    }
    cmp <- data.table::rbindlist(lapply(split(hb, by = c("windows_id", "split")), function(b) {
      cr <- cre_of(b$windows_id[1]); if (is.null(cr)) return(NULL)
      ref <- if (any(b$mode %in% "none")) b[mode %in% "none"]$fit[1] else b$fit[1]
      r0 <- data.table::fread(file.path(FD, ref, "test_loglik_per_cre.tsv.gz"))
      data.table::rbindlist(lapply(b$fit, function(f) {
        x <- data.table::fread(file.path(FD, f, "test_loglik_per_cre.tsv.gz"))
        cbind(data.table::data.table(fit = f, reference = ref, windows_id = b$windows_id[1], split = b$split[1]),
              heldout_difference(x, r0, cr, BLOCK, B))
      }))
    }), fill = TRUE)
    if (nrow(cmp)) {
      keep <- intersect(c("fit", "config", "engine", "mode", "K", "z_scale", "motif_cutoff", "ld", "lambda", "seed", "n_starts",
                          "converged", "share_nonnull_train", "any_scale_tier_flag"), names(best))
      cmp <- best[, keep, with = FALSE][cmp, on = "fit"]
      data.table::fwrite(cmp, file.path(TB, paste0(pre, "03_heldout_comparison.tsv")), sep = "\t")
      print(cmp[, list(fit, reference, diff_vs_ref, diff_lo, diff_hi, diff_tfgroup_vs_ref)])
    }
  }

  # ---- parameters (gaussian_em fits)
  em <- best[engine %in% "gaussian_em"]
  if (!nrow(em)) return(invisible(best))
  rdb <- function(f) rd(f, file.path(FD, em$fit))
  W <- rdb("w.tsv"); TH <- rdb("theta.tsv"); GA <- rdb("gamma.tsv"); PR <- rdb("prior_coef.tsv"); ST <- rdb("scale_tier.tsv")
  data.table::fwrite(W, file.path(TB, paste0(pre, "04_w.tsv")), sep = "\t"); data.table::fwrite(TH, file.path(TB, paste0(pre, "05_theta.tsv")), sep = "\t")
  data.table::fwrite(GA, file.path(TB, paste0(pre, "06_gamma.tsv")), sep = "\t"); data.table::fwrite(PR, file.path(TB, paste0(pre, "07_prior_coef.tsv")), sep = "\t")
  data.table::fwrite(ST, file.path(TB, paste0(pre, "10_scale_tier.tsv")), sep = "\t")

  # ---- per state, x label
  ss <- list(); xt <- list()
  for (f in em$fit) {
    pf <- file.path(FD, f, "cre_states.tsv.gz"); if (!file.exists(pf)) next
    cs <- data.table::fread(pf); mode <- em[fit == f]$mode
    w <- W[fit == f]
    top3 <- w[!class %in% c("flank_nomotif")][order(-w)][, list(top_classes = paste0(utils::head(class, 3), " (", round(utils::head(w, 3), 2), ")", collapse = "; ")), by = state]
    if (mode == "labels") {
      cs[, state := label]; cs[, pk := p_nonnull]
      tab <- cs[, list(soft_n = sum(pk), hard_n = sum(pk > 0.5), mean_s = sum(pk * s_r) / sum(pk),
                       med_max_abs_z = stats::median(max_abs_z[pk > 0.5]), med_openness = stats::median(openness[pk > 0.5]),
                       n_h2_gt1 = sum(local_h2 > 1 & pk > 0.5), n_opp_pairs = sum(n_opp_sign_pairs > 0 & pk > 0.5)), by = state]
    } else {
      pc <- grep("^p_state[1-9]", names(cs), value = TRUE); sn <- unique(w$state)
      hard <- max.col(as.matrix(cs[, c("p_state0", pc), with = FALSE])) - 1
      tab <- data.table::rbindlist(lapply(seq_along(pc), function(k) { pk <- cs[[pc[k]]]; h <- hard == k
        data.table::data.table(state = sn[k], soft_n = sum(pk), hard_n = sum(h), mean_s = sum(pk * cs$s_r) / sum(pk),
                               med_max_abs_z = stats::median(cs$max_abs_z[h]), med_openness = stats::median(cs$openness[h]),
                               n_h2_gt1 = sum(cs$local_h2 > 1 & h), n_opp_pairs = sum(cs$n_opp_sign_pairs > 0 & h)) }))
      lx <- data.table::rbindlist(lapply(seq_along(pc), function(k) cs[, list(soft_n = sum(get(pc[k]))), by = label][, state := sn[k]]))
      lx[, row_share := soft_n / sum(soft_n), by = state]
      lab_share <- cs[, .N, by = label][, list(label, base = N / sum(N))]
      lx[lab_share, obs_over_exp := row_share / i.base, on = "label"]
      xt[[f]] <- lx[, fit := f]
    }
    ss[[f]] <- top3[tab, on = "state"][, fit := f]
  }
  if (length(ss)) data.table::fwrite(data.table::rbindlist(ss, fill = TRUE), file.path(TB, paste0(pre, "08_state_summary.tsv")), sep = "\t")
  if (length(xt)) data.table::fwrite(data.table::rbindlist(xt), file.path(TB, paste0(pre, "09_state_by_label.tsv")), sep = "\t")

  # ---- seed stability (programs)
  stab <- list(); fe <- fits[engine %in% "gaussian_em"]
  for (cf in unique(fe[mode == "programs"]$config)) for (sp in unique(fe[config == cf]$split)) {
    fs <- fe[config == cf & split == sp]; if (nrow(fs) < 2) next
    bf <- best[config == cf & split == sp]$fit
    lw <- function(f) { x <- data.table::fread(file.path(FD, f, "w.tsv"))[class != "flank_nomotif"]; data.table::dcast(x, state ~ class, value.var = "w") }
    Mb <- lw(bf); mb <- log(as.matrix(Mb[, -1]))
    for (of in setdiff(fs$fit, bf)) {
      Mo <- lw(of); mo <- log(as.matrix(Mo[, colnames(Mb)[-1], with = FALSE]))
      cm <- stats::cor(t(mb), t(mo)); used <- c(); r <- c()
      for (k in order(-apply(cm, 1, max))) { j <- setdiff(order(-cm[k, ]), used)[1]; used <- c(used, j); r <- c(r, cm[k, j]) }
      stab[[length(stab) + 1]] <- data.table::data.table(config = cf, split = sp, best_fit = bf, other_fit = of,
                                                         mean_matched_cor = mean(r), min_matched_cor = min(r))
    }
  }
  if (length(stab)) data.table::fwrite(data.table::rbindlist(stab), file.path(TB, paste0(pre, "11_seed_stability.tsv")), sep = "\t")

  # ---- figures
  if (requireNamespace("ggplot2", quietly = TRUE)) for (f in unique(W$fit)) {
    x <- W[fit == f]; x[, log2w := log2(w)]
    g <- ggplot2::ggplot(x, ggplot2::aes(class, state, fill = log2w)) + ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(low = "#3b6fb6", mid = "white", high = "#c0392b", midpoint = 0) +
      ggplot2::labs(title = f, subtitle = "log2 w (relative prior variance; flank_nomotif = 1)", x = NULL, y = NULL) +
      ggplot2::theme_minimal(base_size = 10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1))
    ggplot2::ggsave(file.path(FG, paste0(pre, "w_heatmap_", f, ".png")), g, width = 10, height = 2 + 0.35 * data.table::uniqueN(x$state), dpi = 150)
  }
  cat("[", format(Sys.time()), "] done\n", sep = "")
  invisible(best)
}

#' Run pipeline steps for one config
#'
#' Convenience wrapper for small runs (the simulated quickstart, code checks). Real-data steps are batch jobs: use the
#' scripts in \code{scripts/} and the qsub examples in \code{r/inst/scc/}.
#' @param cfg Config (or a path to one).
#' @param steps Any of "motif", "windows", "fit", "summarize", "benchmark".
#' @param splits,seeds Splits and seeds for the fit step.
#' @param posteriors Write per-variant posteriors (needed by the benchmark for EM fits).
#' @param ... Passed to \code{run_fit()}.
#' @return Invisibly, the config.
#' @export
run_pipeline <- function(cfg, steps = c("windows", "fit", "summarize", "benchmark"), splits = "primary", seeds = 1,
                         posteriors = TRUE, ...) {
  if (is.character(cfg)) cfg <- read_config(cfg)
  if ("motif" %in% steps) run_motif_module(cfg)
  if ("windows" %in% steps) save_windows(build_windows(cfg), cfg)
  if ("fit" %in% steps) for (sp in splits) for (s in seeds) run_fit(cfg, sp, s, posteriors = posteriors, ...)
  if ("summarize" %in% steps) summarize_fits(cfg)
  if ("benchmark" %in% steps) run_benchmark(cfg)
  invisible(cfg)
}
