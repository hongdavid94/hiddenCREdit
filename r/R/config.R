# ==========================================================================================================
# config.R -- one YAML config per run: defaults, includes, reading, checks, and the "windows id" that ties a fit to
# the window file it needs.
# Source: investigation/20261123_train-model/R/config_v2.R (defaults, merge rule, checks and windows id kept; the
# hard-coded paths were replaced by the `paths` section; `include:` and the module registry were added).
#
# A config has these sections (every field has a default below; a config file only needs what differs):
#   name                    run name
#   include                 YAML fragments merged first, in order (one per module choice; "pkg:" = this package's
#                           inst/ folder). Fields in the config itself override them.
#   paths                   every input and output path (nothing is hard-coded in the package)
#   motif      module 1     method, scan run name (`list`: names the scan files; the list FILE is paths.motif_list, never bundled),
#                           cutoff (1e5 | 1e4), smoke files, peak-count file, modeled units, groups
#   ld         module 2     option (mixture | ALL), panel weights, lambda, MAF rule, genotype file prefix
#   variants, window  m. 3  variant source (kosoy_all | simulated | exchange) and window half width
#   states, scale, prior m4 CRE-state setting (labels | programs | none), label source, K, constraints, starts;
#                           covariates of the effect scale s_r and of the state prior
#   engine     module 5     gaussian_em | susie_rss; likelihood, fit and susie sections
#   benchmark  module 6     baselines, reference fit, external datasets
#   split                   held-out splits (primary, second)
# The motif / ld / window / variants sections decide the window file; the rest is fit-time only. Configs that share
# them (e.g. all models of run_main_models.yaml) therefore share one window file.
# ==========================================================================================================

PLACEHOLDER <- "FILL_ME"

CFG_DEFAULTS <- list(
  name = NA_character_,
  engine = "gaussian_em",
  paths = list(
    root = ".",                  # relative paths below resolve against root (default: the working directory)
    output = "output",           # work/, fits/, table/, figure/ are created inside
    work = NULL, fits = NULL, table = NULL, figure = NULL,
    # module 1 (motif)
    python = "python3", genome_fasta = NULL, peaks = NULL, variant_alleles = NULL, motif_list = NULL,
    homer_known_motifs = NULL, motif_work = NULL, motif_table = NULL, rna_voom = NULL,
    motif_hits = NULL, motif_group_map = NULL, motif_peak_sites = NULL,   # motif.method hits_map (the generic contract)
    # module 2 (LD)
    ld_work = NULL, psam = NULL, kosoy_caqtl_dir = NULL, genotypes_1000g = NULL,
    # module 3 (windows) and module 4 (CRE table)
    kosoy_tests = NULL, legacy_model_snps = NULL, cres = NULL, kosoy_resid = NULL,
    kosoy_peakinfo = NULL,       # PeakInfoDetailed_210832_OCRs.csv: Kosoy label (annotationSimple), distanceToTSS
    # module 6 (benchmark)
    kosoy_finemap = NULL, kosoy_variants = NULL,
    window_exchange = NULL),     # variants.source exchange: a window folder in the language-neutral format
  motif = list(method = "jaspar_scan", list = "motifv1", cutoff = "1e5", smoke = FALSE, tf_groups = "all",
               peak_counts = "full", min_sites_per_cre = 0.5,
               groups = list(), negative_controls_as_classes = FALSE, hit_column = "auto",
               scan = list(bg_n = 3000, bg_len = 4001, bg_seed = 7, sites = TRUE, matrix_hits = FALSE)),
  ld = list(option = PLACEHOLDER, weights = list(EUR = PLACEHOLDER, AMR = PLACEHOLDER, AFR = PLACEHOLDER),
            lambda = PLACEHOLDER, maf_min = 0.01, maf_rule = "keep_all", genotypes = "geno_all",
            consistency_filter = FALSE),   # TRUE: z-vs-LD check per window (ld.consistency_r_tight / _gap / _restore_flip)
  variants = list(source = "kosoy_all",   # kosoy_all = every Kosoy-tested variant within the window (filter 1 only);
                                          # simulated = a simulated window file (see simulation)
                  chromosomes = NULL,     # code checks only: restrict to these chromosomes (NULL = all)
                  max_peaks = NULL),      # code checks only: keep the first N peaks after sorting (NULL = all)
  window = list(half_bp = 2000),
  likelihood = list(n_eff = 93, z_scale = "correlation", sigma2_floor = 1e-6, sigma2_cap = "none"),
  states = list(mode = "labels", label_source = "encode", K = 6, ref_class = "flank_nomotif",
                equal_total_variance = "auto",
                theta_on = TRUE, theta_shrink_sd = "none", logw_shrink_sd = "none",
                theta_family_sd = "none", theta_family_map = "none",
                starts = list(), informative_seeds = 2, start_fold = 4, start_jitter_sd = 0.3, random_sd = 0.7,
                w_min = 1e-4, w_max = 1e4, scale_tier_tol = 2),
  scale = list(covariates = c("openness", "resid_sd", "log_J", "in_peak_share"), ridge = 1e-3,
               init_log_s = log(0.01)),
  prior = list(covariates = c("openness", "log_J", "log1p_motif_sites"), include_labels = TRUE, ridge = 1e-3),
  fit = list(max_iter = 400, tol = 1e-7, cm_cycles = 2),
  susie = list(L = 10, use_n = TRUE, estimate_s_rss = TRUE, coverage = 0.95, min_abs_corr = 0.5,
               max_iter = 100, prior_weights = "none"),
  benchmark = list(baselines = c("top_z", "top_z_in_peak", "abf"), abf_W = 5.70, coverage = 0.95,
                   reference = "none", fits = "all", external = list(), kosoy_finemap = FALSE),
  simulation = list(n_windows = 400, J = 12, seed = 1),
  label_sources = list(),        # module 4: CRE -> label tables + collapse maps (see register_label_source)
  models = list(),               # several models in one run (e.g. hidden / encode / kosoy); see read_config(model =)
  outputs = list(split = "primary",
                 models = "all",            # outputs step without --model: these models, where a finished fit exists
                 # step "handover": one SNP x peak file over all held-out folds (write_handover(); docs/outputs.md)
                 handover = list(dir = "handover", file = "snp_peak_betas.tsv.gz", base_split = "auto", main_model = "none",
                                 strong_post_z = 3, strong_pip = 0.5, top_n = 200),
                 theta_bootstrap = FALSE,   # TODO: 5-Mb block bootstrap of theta (not implemented; theta_bootstrap_todo())
                 # the standard fine-map WITHOUT the TF prior for the SNP-peak table: SuSiE-RSS on the same z, LD, n and
                 # windows (model name "finemap"; set finemap: false to skip)
                 finemap = list(include = list("pkg:config/modules/engine/susie_rss.yaml"), states = list(mode = "none"))),
  # held-out chromosomes (module 6): one fit per model x chromosome; each chromosome becomes the split "ho_<chr>"
  heldout = list(chrs = c("chr22", "chr16", "chr11", "chr6", "chr1"),
                 baseline = list(include = list("pkg:config/modules/cre/none.yaml")),   # the one-state model "none"
                 posteriors = TRUE, B = 1000, seed = 1),
  split = list(primary = list(test_chr = c("chr8", "chr9"), test_ranges = character(0)),
               second  = list(test_chr = c("chr3", "chr5", "chr11"), test_ranges = character(0))))

# recursive merge: named lists are merged field by field; anything else (vectors, unnamed lists such as
# `starts`) is replaced as a whole. (utils::modifyList drops unnamed lists and NULLs, so it is not used.)
merge_cfg <- function(d, x) {
  for (nm in names(x)) {
    if (is.list(d[[nm]]) && is.list(x[[nm]]) && !is.null(names(x[[nm]])) && length(names(d[[nm]])))
      d[[nm]] <- merge_cfg(d[[nm]], x[[nm]])
    else if (is.null(x[[nm]])) d[nm] <- list(NULL)
    else d[[nm]] <- x[[nm]]
  }
  d
}

# "none" / Inf / NULL -> Inf (used for caps and shrinkage SDs)
num_or_inf <- function(x) if (is.null(x) || identical(x, "none") || (is.character(x) && tolower(x) %in% c("inf", ".inf"))) Inf else as.numeric(x)

norm_cutoff <- function(x) {
  x <- as.character(x)
  if (x %in% c("1e5", "1e-05", "1e-5", "1e+05")) return("1e5")
  if (x %in% c("1e4", "1e-04", "1e-4", "1e+04")) return("1e4")
  stop("motif.cutoff must be 1e5 or 1e4 (FPR 1e-5 or 1e-4); got: ", x)
}

ENGINE_ALIASES <- c(gaussian = "gaussian_em", susie = "susie_rss")

# resolve an include / ld_file entry: "pkg:<path>" -> this package's inst/<path>; relative -> the including file's
# folder, then paths.root
resolve_cfg_file <- function(f, base_dir) {
  if (startsWith(f, "pkg:")) {
    p <- pkg_file(sub("^pkg:", "", f))
    if (!nzchar(p)) stop("package file not found: ", f)
    return(p)
  }
  if (file.exists(f)) return(normalizePath(f))
  g <- file.path(base_dir, f); if (file.exists(g)) return(normalizePath(g))
  stop("config file not found: ", f, " (also looked in ", base_dir, ")")
}

# read one YAML with its includes, depth first (an include may include others)
read_yaml_with_includes <- function(path, depth = 0) {
  if (depth > 10) stop("include depth > 10 (loop?) at ", path)
  raw <- yaml::read_yaml(path)
  if (is.null(raw)) raw <- list()
  inc <- as.character(unlist(raw$include)); raw$include <- NULL
  base <- list()
  for (f in inc) base <- merge_cfg(base, read_yaml_with_includes(resolve_cfg_file(f, dirname(path)), depth + 1))
  merge_cfg(base, raw)
}

#' Read a pipeline config
#'
#' Reads a YAML config, merges its \code{include:} fragments and an optional paths file, fills defaults, checks the
#' settings and resolves every path.
#'
#' @param path YAML config file.
#' @param paths_file Optional YAML holding a \code{paths:} section (overrides the config's paths). Defaults to the
#'   environment variable \code{CRE_MODEL_PATHS} when set.
#' @param overrides Optional named list merged last (for example \code{list(fit = list(max_iter = 5))}).
#' @param model Optional model name from the config's \code{models:} section (e.g. "encode", "kosoy", "hidden").
#'   The model's fields (and its \code{include:} fragments) are merged over the base config, and the run name becomes
#'   \code{<name>_<model>}. All models of one config share the motif / LD / window settings, hence one window file.
#' @return The resolved config (a nested list).
#' @export
read_config <- function(path, paths_file = Sys.getenv("CRE_MODEL_PATHS", ""), overrides = NULL, model = NULL) {
  path <- normalizePath(path)
  raw <- read_yaml_with_includes(path)
  model_names <- names(raw$models)
  run_name <- raw$name
  if (!is.null(model) && !model %in% model_names && identical(model, "none")) {   # the held-out baseline model
    bl <- if (!is.null(raw$heldout$baseline)) raw$heldout$baseline else CFG_DEFAULTS$heldout$baseline
    raw$models[["none"]] <- bl; model_names <- c(model_names, "none")
  }
  if (!is.null(model) && !model %in% model_names && identical(model, "finemap")) {  # SuSiE-RSS, no TF prior (outputs)
    fm <- if (is.list(raw$outputs$finemap)) raw$outputs$finemap else CFG_DEFAULTS$outputs$finemap
    raw$models[["finemap"]] <- fm; model_names <- c(model_names, "finemap")
  }
  if (!is.null(model)) {
    if (!model %in% model_names) stop("model '", model, "' is not in the models: section of ", path,
                                      " (models: ", paste(model_names, collapse = ", "), ")", call. = FALSE)
    mraw <- raw$models[[model]]; inc <- as.character(unlist(mraw$include)); mraw$include <- NULL
    mb <- list()
    for (f in inc) mb <- merge_cfg(mb, read_yaml_with_includes(resolve_cfg_file(f, dirname(path))))
    raw <- merge_cfg(raw, merge_cfg(mb, mraw))
    raw$name <- paste0(run_name, "_", model)
  }
  raw$models <- NULL
  # ld_file: a shared YAML holding the LD section (the chosen LD option, written once); an `ld:` block in the config
  # itself overrides single fields of it.
  ld_src <- "the config itself"
  if (!is.null(raw$ld_file)) {
    lf <- resolve_cfg_file(raw$ld_file, dirname(normalizePath(path)))
    ldy <- yaml::read_yaml(lf); ldy <- if (!is.null(ldy$ld)) ldy$ld else ldy
    raw$ld <- if (is.null(raw$ld)) ldy else merge_cfg(ldy, raw$ld)
    ld_src <- lf; raw$ld_file <- NULL
  }
  if (!is.null(paths_file) && nzchar(paths_file)) {
    py <- yaml::read_yaml(paths_file); py <- if (!is.null(py$paths)) py$paths else py
    raw$paths <- if (is.null(raw$paths)) py else merge_cfg(raw$paths, py)
  }
  if (!is.null(overrides)) raw <- merge_cfg(raw, overrides)
  cfg <- merge_cfg(CFG_DEFAULTS, raw)
  cfg$ld_source <- ld_src
  if (is.null(cfg$name) || is.na(cfg$name) || !nzchar(cfg$name))
    cfg$name <- sub("^config_", "", tools::file_path_sans_ext(basename(path)))
  cfg$config_file <- path
  cfg$run_name <- if (is.null(run_name) || is.na(run_name)) cfg$name else run_name
  cfg$model <- model
  cfg$model_names <- model_names
  check_config(cfg)
}

# checks and normalisation (from config_v2.R::read_config) + path resolution
check_config <- function(cfg) {
  cfg$motif$cutoff <- norm_cutoff(cfg$motif$cutoff)
  cfg$likelihood$z_scale <- match.arg(cfg$likelihood$z_scale, c("z", "correlation"))
  if (cfg$engine %in% names(ENGINE_ALIASES)) cfg$engine <- unname(ENGINE_ALIASES[cfg$engine])
  if (!cfg$ld$maf_rule %in% c("each_panel", "mixture", "keep_all")) stop("ld.maf_rule must be keep_all, mixture or each_panel")
  get_module("variants", cfg$variants$source)            # stops with the list of registered sources
  get_module("motif", cfg$motif$method)
  hb <- suppressWarnings(as.numeric(cfg$window$half_bp))
  if (length(hb) != 1 || !is.finite(hb) || hb <= 0) stop("window.half_bp must be a positive number of bp")
  for (chr in as.character(unlist(cfg$heldout$chrs)))                  # held-out single chromosomes as named splits
    if (is.null(cfg$split[[paste0("ho_", chr)]])) cfg$split[[paste0("ho_", chr)]] <- list(test_chr = chr, test_ranges = character(0))
  for (s in names(cfg$split)) for (f in c("test_chr", "test_ranges"))
    cfg$split[[s]][[f]] <- as.character(unlist(cfg$split[[s]][[f]]))
  cfg$paths <- resolve_paths(cfg$paths)
  # label sources: the defaults (encode, kosoy) with this config's paths, then the config's own (module 4)
  for (nm in union(names(LABEL_SOURCE_DEFAULTS), names(cfg$label_sources)))
    register_label_source(nm, if (is.null(cfg$label_sources[[nm]])) list() else cfg$label_sources[[nm]], cfg$paths)
  get_module("states", cfg$states$mode)$check(cfg) -> cfg
  cfg
}

# every relative path resolves against paths$root; derived output folders default to <output>/<name>
resolve_paths <- function(p) {
  root <- if (is.null(p$root) || !is.character(p$root) || is.na(p$root) || !nzchar(p$root)) "." else p$root   # YAML reads a bare . as NaN
  root <- normalizePath(root, mustWork = FALSE)
  abs_ <- function(x) if (is.null(x) || !nzchar(x) || grepl("^(/|~)", x)) x else file.path(root, x)
  keep_cmd <- c("python")                                 # a command, not a path
  for (nm in setdiff(names(p), c("root", keep_cmd))) p[[nm]] <- abs_(p[[nm]])
  p$root <- root
  for (d in c("work", "fits", "table", "figure")) if (is.null(p[[d]])) p[[d]] <- file.path(p$output, d)
  if (is.null(p$motif_work)) p$motif_work <- file.path(p$output, "motif", "work")
  if (is.null(p$motif_table)) p$motif_table <- file.path(p$output, "motif", "table")
  if (is.null(p$ld_work)) p$ld_work <- file.path(p$output, "ld", "work")
  p
}

need_path <- function(cfg, key) {
  v <- cfg$paths[[key]]
  if (is.null(v) || !nzchar(v)) stop("paths.", key, " is not set in the config (", cfg$config_file, ")", call. = FALSE)
  if (!file.exists(v)) stop("paths.", key, " does not exist: ", v, call. = FALSE)
  v
}

# ---- the run must fail loudly while the LD module is still a placeholder ------------------------------------
check_ld_filled <- function(cfg) {
  if (cfg$variants$source %in% c("simulated", "exchange")) return(invisible(TRUE))   # these windows carry their own R
  ld <- cfg$ld; bad <- character(0)
  if (identical(ld$option, PLACEHOLDER)) bad <- c(bad, "ld.option")
  if (identical(ld$option, "mixture")) for (p in names(ld$weights)) if (identical(ld$weights[[p]], PLACEHOLDER)) bad <- c(bad, paste0("ld.weights.", p))
  if (identical(ld$lambda, PLACEHOLDER)) bad <- c(bad, "ld.lambda")
  if (length(bad))
    stop("\n  The LD module is not chosen yet for ", cfg$config_file, " (LD fields read from: ", cfg$ld_source, ").\n",
         "  Placeholder '", PLACEHOLDER, "' still in: ", paste(bad, collapse = ", "), ".\n",
         "  Choose the best LD option first (module 2: r/scripts/02_ld.R summarize -> table ld_options_all.tsv),\n",
         "  then set ld.option (mixture | ALL), ld.weights (EUR/AMR/AFR, for mixture) and ld.lambda.\n",
         "  See docs/modules.md, module 2.", call. = FALSE)
  get_module("ld", ld$option)                             # stops with the list of registered options
  if (ld$option == "mixture") {
    w <- unlist(lapply(ld$weights, as.numeric))
    if (!all(c("EUR", "AMR", "AFR") %in% names(w)) || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0)
      stop("ld.weights must give non-negative numbers for EUR, AMR and AFR", call. = FALSE)
    if (abs(sum(w) - 1) > 1e-6) warning("ld.weights sum to ", sum(w), "; they are rescaled to sum to 1")
  }
  lam <- as.numeric(ld$lambda)
  if (!is.finite(lam) || lam < 0 || lam >= 1) stop("ld.lambda must be in [0, 1)", call. = FALSE)
  cf <- ld$consistency_filter %||% FALSE                 # absent = false
  if (!is.logical(cf) || length(cf) != 1 || is.na(cf)) stop("ld.consistency_filter must be true or false", call. = FALSE)
  if (isTRUE(ld$consistency_filter)) {                   # [added 2026-11-25] z-vs-borrowed-LD check (module_windows.R)
    rt <- as.numeric(ld$consistency_r_tight %||% 0.9); gp <- as.numeric(ld$consistency_gap %||% 3)
    if (!is.finite(rt) || rt <= 0 || rt >= 1) stop("ld.consistency_r_tight must be in (0, 1)", call. = FALSE)
    if (!is.finite(gp) || gp <= 0) stop("ld.consistency_gap must be > 0", call. = FALSE)
    if (!is.logical(ld$consistency_restore_flip %||% TRUE)) stop("ld.consistency_restore_flip must be true or false", call. = FALSE)
  }
  invisible(TRUE)
}

check_engine <- function(cfg) { get_module("engine", cfg$engine); invisible(TRUE) }

ld_weights <- function(cfg) { w <- unlist(lapply(cfg$ld$weights, as.numeric))[c("EUR", "AMR", "AFR")]; w / sum(w) }

ld_tag <- function(cfg) {
  if (identical(cfg$variants$source, "simulated")) return("SIM")
  if (identical(cfg$variants$source, "exchange")) return("EXCH")
  o <- cfg$ld$option
  if (o == "mixture") { w <- ld_weights(cfg); return(sprintf("EUR%02d_AMR%02d_AFR%02d", round(12 * w[1]), round(12 * w[2]), round(12 * w[3]))) }
  if (o == "ALL") return("ALL")
  o
}

# the part of the config that decides the window file, as text (stored in the window file and re-checked at fit time)
windows_fingerprint <- function(cfg) {
  x <- list(motif = cfg$motif, ld = cfg$ld, window = cfg$window, variants = cfg$variants)
  if (identical(cfg$variants$source, "simulated")) x$simulation <- cfg$simulation
  if (identical(cfg$variants$source, "exchange")) x$window_exchange <- cfg$paths$window_exchange
  yaml::as.yaml(x)
}

# readable id + short hash of the fingerprint: windows_<cutoff>_<LD>_lam<lambda>[_smoke]_<hash>.rds
windows_id <- function(cfg) {
  tf <- tempfile(); writeLines(windows_fingerprint(cfg), tf); h <- substr(unname(tools::md5sum(tf)), 1, 6); unlink(tf)
  lam <- suppressWarnings(as.numeric(cfg$ld$lambda))
  paste0("cut", cfg$motif$cutoff, "_", ld_tag(cfg), "_lam", if (is.na(lam)) "NA" else format(lam),
         if (isTRUE(cfg$motif$smoke)) "_smoke" else "", "_", h)
}
windows_file <- function(cfg) file.path(cfg$paths$work, paste0("windows_", windows_id(cfg), ".rds"))

# test windows of a split: chromosome in test_chr, or centre inside one of test_ranges ("chr22:35000000-51000000")
in_test <- function(chrom, centre, split_def) {
  te <- chrom %in% split_def$test_chr
  for (rg in split_def$test_ranges) {
    m <- regmatches(rg, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", rg))[[1]]
    if (length(m) != 4) stop("bad test range: ", rg)
    te <- te | (chrom == m[2] & centre >= as.numeric(m[3]) & centre <= as.numeric(m[4]))
  }
  te
}

ensure_dirs <- function(cfg) {
  for (d in c("work", "fits", "table", "figure")) dir.create(cfg$paths[[d]], recursive = TRUE, showWarnings = FALSE)
  invisible(cfg)
}
