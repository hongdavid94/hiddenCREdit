# ==========================================================================================================
# module_motif.R -- MODULE 1 (motif -> per-SNP data). Which motifs are scanned, and how motifs are grouped into TF
# groups, are NOT fixed: both are inputs. ("TF group" / tf_group, not "family": TFClass families are a biological
# classification; a TF group is whatever grouping the map table gives, any number, any names.)
#
# CONTRACT (what module 3 needs from any motif implementation, at the configured cutoff motif.cutoff):
#   tf_groups(cfg)      character: every TF group the implementation can assign (data-driven; no fixed number)
#   snp_table(cfg)      data.table(snp_key, mclass, mdelta, motif_id): one row per scored SNP. mclass = a TF group,
#                       "other_motif" (a motif hit that maps to no TF group) or "no_motif"; mdelta = ALT - REF score of
#                       the assigned motif (0 unless mclass is a TF group); motif_id = the assigned motif ("" if none)
#   peak_sites(cfg, g)  data.table(peak_id, n): motif sites of TF groups g in each peak body, or NULL (then the
#                       covariate log1p_motif_sites cannot be used)
#   controls(cfg), control_hits(cfg)   optional negative-control groups and their hits (motif.negative_controls_as_classes)
#   motif_map(cfg)      optional data.table(motif_id, tf_name, tf_group): TF (matrix) -> TF group, for the count workbooks
#   hits(cfg)           optional data.table(snp_key, motif_id, tf_group): every hit at the cutoff (not only the assigned one)
#   peak_sites_by_group(cfg, peaks)  optional: motif sites per TF group in the given peaks / windows
#   run(cfg, dry_run)   optional: produce the inputs (e.g. run a scan)
# Implementations (registry "motif"):
#   hits_map     THE GENERIC ONE. Two tables: a per-SNP motif hit table (paths.motif_hits: snp_key, motif_id, delta,
#                p and/or score, optional allele and hit_1e5 / hit_1e4 flags) and a motif -> TF-group map
#                (paths.motif_group_map: motif_id, tf_group [, tf_name]; motifs absent from the map, or with an empty tf_group,
#                count as other_motif). Per SNP: the best mapped hit (smallest p; ties by TF-group name; without p,
#                the largest score) gives the TF group.
#   jaspar_scan  ADAPTER for the 20261123 motif-scan outputs (Python pre-step hiddencredit.scanner.motif_scan; source
#                investigation/20261123_motif-scan/script/01_motif_scan.py). Reads its variant_class / matrices /
#                peak_unit_counts files unchanged (unit = TF group); motif.groups can collapse units. motif_scan.py
#                --matrix-hits also writes the generic hit table and map (one row per SNP x matrix), so a regrouping
#                of matrices can be run with hits_map.
# Diagnostics: tf_expression() (00_tf_expression.R), motif_cutoff_signal() (02_cutoff_signal.R).
# ==========================================================================================================

# the file suffix of a motif run: "_<list>" (e.g. "_motifv1"), plus "_smoke"; an empty list name gives no suffix
motif_suffix <- function(cfg) {
  lst <- as.character(cfg$motif$list)
  paste0(if (lst %in% c("", "NA")) "" else paste0("_", tools::file_path_sans_ext(basename(lst))),
         if (isTRUE(cfg$motif$smoke)) "_smoke" else "")
}

#' Path of the user's motif list
#'
#' No motif list is bundled with the package: which matrices are scanned is an input (a list of motif IDs is data).
#' Give it as \code{paths.motif_list} (or a file path in \code{motif.list}).
#' @param list A file path (a TSV: class/group, tf, matrix_id, ...).
#' @return The normalized path; stops if the file does not exist.
#' @export
motif_list_file <- function(list) {
  if (!is.null(list) && length(list) == 1 && file.exists(list)) return(normalizePath(list))
  stop("motif list not found: ", list, ". No motif list is bundled; set paths.motif_list to your list (TSV).", call. = FALSE)
}

# motif.peak_counts: which peak x unit site counts to use. "full" (default) = the full scan's peak_unit_counts (also for
# smoke / chr22 runs; it is filtered to the window peaks): the chr22 smoke file (peak_unit_counts_smoke) predates the
# scan's site-merge fix and holds about 60x too few sites. "same" = the file with the run's own suffix.
motif_files <- function(cfg) {
  suf <- motif_suffix(cfg); wk <- cfg$paths$motif_work; tb <- cfg$paths$motif_table
  pc_suf <- if (identical(cfg$motif$peak_counts %||% "full", "same")) suf else sub("_smoke$", "", suf)
  list(matrices = file.path(wk, paste0("matrices", suf, ".tsv")),
       variant_class = file.path(wk, paste0("variant_class", suf, ".parquet")),
       peak_unit_counts = file.path(wk, paste0("peak_unit_counts", pc_suf, ".parquet")),
       variant_hits = file.path(wk, paste0("variant_hits_1e4", suf, ".parquet")),
       top5_1e5 = file.path(tb, paste0("snp_motif_top5_fpr1e5", suf, ".tsv.gz")),
       top5_1e4 = file.path(tb, paste0("snp_motif_top5_fpr1e4", suf, ".tsv.gz")),
       matrix_hits = file.path(wk, paste0("variant_hits_matrix_1e4", suf, ".parquet")),
       group_map = file.path(wk, paste0("motif_group_map", suf, ".tsv")))
}

# The scan itself is an OPTIONAL Python pre-step (python/src/hiddencredit/scanner/motif_scan.py, run as
# `python -m hiddencredit.scanner.motif_scan`; needs the Python package with its [scan] extra). The R pipeline never
# needs Python: it starts from the scan's outputs (jaspar_scan adapter) or from the generic hits_map tables.
motif_scan_args <- function(cfg) {
  sc <- cfg$motif$scan
  lf <- motif_list_file(if (!is.null(cfg$paths$motif_list)) cfg$paths$motif_list else cfg$motif$list)
  c("-m", "hiddencredit.scanner.motif_scan",
    "--fasta", need_path(cfg, "genome_fasta"), "--peaks", need_path(cfg, "peaks"),
    "--variants", need_path(cfg, "variant_alleles"), "--list", lf,
    if (!is.null(cfg$paths$homer_known_motifs)) c("--homer-known", cfg$paths$homer_known_motifs),
    "--out-work", cfg$paths$motif_work, "--out-table", cfg$paths$motif_table, "--suffix", motif_suffix(cfg),
    "--bg-n", sc$bg_n, "--bg-len", sc$bg_len, "--bg-seed", sc$bg_seed,
    "--window", as.integer(cfg$window$half_bp),                    # the same half-width as module 3 (window.half_bp)
    if (isTRUE(cfg$motif$smoke)) "--smoke", if (!isTRUE(sc$sites)) "--no-sites", if (isTRUE(sc$matrix_hits)) "--matrix-hits")
}

#' Run module 1 (the motif scan)
#'
#' OPTIONAL Python pre-step: calls \code{python -m hiddencredit.scanner.motif_scan} with the paths and settings of the
#' config (\code{paths.python} = an interpreter with the hiddencredit Python package and its [scan] extra). Nothing else
#' in the R package needs Python. The scan is heavy (8 cores, about 12 h for every Kosoy variant): run it as a batch job.
#' @param cfg Config from \code{read_config()}.
#' @param dry_run TRUE: only return the command.
#' @return The command (invisibly); stops if the scan fails.
#' @export
run_motif_module <- function(cfg, dry_run = FALSE) {
  impl <- get_module("motif", cfg$motif$method)
  impl$run(cfg, dry_run)
}

read_any <- function(f, cols = NULL) {
  if (grepl("\\.parquet$", f)) return(read_parquet_cols(f, cols))
  if (is.null(cols)) data.table::fread(f) else data.table::fread(f, select = cols)
}

# hits_map: the per-SNP assignment from a hit table + a motif -> TF-group map
hits_map_snp_table <- function(hits, map, cutoff, hit_column = "auto") {
  h <- data.table::as.data.table(hits); m <- data.table::as.data.table(map)[, list(motif_id = as.character(motif_id), tf_group = as.character(tf_group))]
  if (anyDuplicated(m$motif_id)) stop("motif group map: a motif_id appears more than once")
  hc <- if (identical(hit_column, "auto")) { x <- paste0("hit_", cutoff); if (x %in% names(h)) x else NULL } else hit_column
  if (!is.null(hc)) { if (!hc %in% names(h)) stop("motif hit table has no column ", hc); h <- h[as.logical(get(hc)) %in% TRUE] }
  if (!"p" %in% names(h)) h[, p := if (all(c("p_ref", "p_alt") %in% names(h))) pmin(p_ref, p_alt) else NA_real_]
  if (!"score" %in% names(h)) h[, score := if (all(c("s_ref", "s_alt") %in% names(h))) pmax(s_ref, s_alt) else NA_real_]
  if (all(is.na(h$p)) && all(is.na(h$score))) stop("motif hit table needs p (or p_ref/p_alt) or score (or s_ref/s_alt) to rank hits")
  h[, motif_id := as.character(motif_id)]
  h[m, tf_group := i.tf_group, on = "motif_id"]
  h[is.na(tf_group) | !nzchar(tf_group), tf_group := NA_character_]
  # rank: smallest p (ties: TF-group name, as the scan's argmin over sorted units); without p, the largest score
  h[, rk := if (any(!is.na(p))) p else -score]
  best <- h[!is.na(tf_group)][order(snp_key, rk, tf_group)][!duplicated(snp_key)]
  out <- best[, list(snp_key, mclass = tf_group, mdelta = as.numeric(delta), motif_id)]
  oth <- setdiff(unique(h$snp_key), out$snp_key)
  rbind(out, data.table::data.table(snp_key = oth, mclass = rep("other_motif", length(oth)), mdelta = 0, motif_id = ""))
}

register_builtin_motif <- function() {
  register_module("motif", "jaspar_scan", list(
    description = "adapter: the 20261123 JASPAR scan outputs (motif.v1: panel A = TF groups; background panel B = other_motif)",
    files = motif_files,
    tf_groups = function(cfg) { mt <- data.table::fread(motif_files(cfg)$matrices); sort(unique(mt[panel == "A", unit])) },
    controls = function(cfg) { mt <- data.table::fread(motif_files(cfg)$matrices); sort(unique(mt[panel == "control", unit])) },
    snp_table = function(cfg) {
      cut <- cfg$motif$cutoff
      vc <- read_parquet_cols(motif_files(cfg)$variant_class, c("snp_key", paste0("class_", cut), paste0("delta_", cut), paste0("matrix_", cut)))
      data.table::setnames(vc, c("snp_key", "mclass", "mdelta", "motif_id")); vc
    },
    control_hits = function(cfg) {
      mcol <- if (cfg$motif$cutoff == "1e5") "margin5" else "margin4"
      h <- read_parquet_cols(motif_files(cfg)$variant_hits, c("snp_key", "unit", mcol, "delta"))
      data.table::setnames(h, mcol, "margin"); h
    },
    motif_map = function(cfg) { mt <- data.table::fread(motif_files(cfg)$matrices)
      mt[, list(motif_id = matrix_id, tf_name = name, tf_group = data.table::fifelse(panel == "A", unit, NA_character_), panel)] },
    hits = function(cfg) {
      mcol <- if (cfg$motif$cutoff == "1e5") "margin5" else "margin4"
      h <- read_parquet_cols(motif_files(cfg)$variant_hits, c("snp_key", "unit", "matrix_id", mcol)); data.table::setnames(h, mcol, "margin")
      mt <- data.table::fread(motif_files(cfg)$matrices); A <- unique(mt[panel == "A", unit])
      h[margin >= 0, list(snp_key, motif_id = matrix_id, tf_group = data.table::fifelse(unit %in% A, unit, NA_character_))]
    },
    peak_sites_by_group = function(cfg, peaks) {
      if (!file.exists(motif_files(cfg)$peak_unit_counts)) return(NULL)   # scan run with sites off (e.g. motif.v1)
      pu <- read_parquet_cols(motif_files(cfg)$peak_unit_counts); cut <- cfg$motif$cutoff
      mt <- data.table::fread(motif_files(cfg)$matrices); A <- unique(mt[panel == "A", unit])
      pu[peak_id %in% peaks & unit %in% A, list(n_sites_in_peaks = sum(get(paste0("n_peak_", cut))), n_sites_in_windows = sum(get(paste0("n_window_", cut))),
                                               n_cres_with_site_in_window = sum(get(paste0("n_window_", cut)) > 0)), by = list(tf_group = unit)]
    },
    peak_sites = function(cfg, groups, peaks = NULL) {
      f <- motif_files(cfg)$peak_unit_counts
      if (!file.exists(f)) {                                           # scan run with sites off (e.g. motif.v1): no site counts;
        message("motif: no peak site counts (", basename(f), "); n_motif_sites = NA, do not use the covariate log1p_motif_sites")
        return(NULL) }
      pu <- read_parquet_cols(f)
      if (!is.null(peaks)) pu <- pu[peak_id %in% peaks]                # e.g. the chr22 peaks of a smoke run
      ncol_ <- paste0("n_peak_", cfg$motif$cutoff)
      pu[unit %in% groups, list(n = sum(get(ncol_))), by = peak_id]
    },
    run = function(cfg, dry_run = FALSE) {
      a <- motif_scan_args(cfg)
      cmd <- paste(shQuote(cfg$paths$python), paste(shQuote(a), collapse = " "))
      if (dry_run) return(invisible(cmd))
      dir.create(cfg$paths$motif_work, recursive = TRUE, showWarnings = FALSE)
      dir.create(cfg$paths$motif_table, recursive = TRUE, showWarnings = FALSE)
      st <- system2(cfg$paths$python, shQuote(a))
      if (!identical(as.integer(st), 0L)) stop("motif scan failed (exit ", st, "): ", cmd,
                                              "\n  The scan is an optional Python pre-step: paths.python must have the hiddencredit",
                                              " Python package with its [scan] extra. Or skip it and use motif.method: hits_map.")
      invisible(cmd)
    }))
  register_module("motif", "hits_map", list(
    description = "generic: per-SNP motif hit table + motif -> TF-group map (any grouping, any number of groups)",
    files = function(cfg) list(hits = cfg$paths$motif_hits, group_map = cfg$paths$motif_group_map, peak_sites = cfg$paths$motif_peak_sites),
    tf_groups = function(cfg) { m <- read_any(need_path(cfg, "motif_group_map")); g <- as.character(m$tf_group); unique(g[!is.na(g) & nzchar(g)]) },
    controls = function(cfg) character(0),
    snp_table = function(cfg) hits_map_snp_table(read_any(need_path(cfg, "motif_hits")), read_any(need_path(cfg, "motif_group_map")),
                                                 cfg$motif$cutoff, cfg$motif$hit_column),
    control_hits = function(cfg) NULL,
    motif_map = function(cfg) { m <- read_any(need_path(cfg, "motif_group_map"))
      if (!"tf_name" %in% names(m)) m[, tf_name := motif_id]
      m[, list(motif_id = as.character(motif_id), tf_name = as.character(tf_name), tf_group = data.table::fifelse(nzchar(as.character(tf_group)), as.character(tf_group), NA_character_))] },
    hits = function(cfg) {
      h <- read_any(need_path(cfg, "motif_hits")); m <- read_any(need_path(cfg, "motif_group_map"))
      hc <- if (identical(cfg$motif$hit_column, "auto")) { x <- paste0("hit_", cfg$motif$cutoff); if (x %in% names(h)) x else NULL } else cfg$motif$hit_column
      if (!is.null(hc)) h <- h[as.logical(get(hc)) %in% TRUE]
      h[, motif_id := as.character(motif_id)]
      h[, list(snp_key, motif_id, tf_group = as.character(m$tf_group)[match(motif_id, as.character(m$motif_id))])]
    },
    peak_sites_by_group = function(cfg, peaks) {
      f <- cfg$paths$motif_peak_sites; if (is.null(f) || !file.exists(f)) return(NULL)
      ps <- read_any(f); ps[peak_id %in% peaks, list(n_sites_in_peaks = sum(n), n_cres_with_site_in_peak = sum(n > 0)), by = tf_group]
    },
    peak_sites = function(cfg, groups, peaks = NULL) {
      f <- cfg$paths$motif_peak_sites; if (is.null(f) || !file.exists(f)) return(NULL)
      ps <- read_any(f)                                                # peak_id, tf_group, n
      if (!is.null(peaks)) ps <- ps[peak_id %in% peaks]
      ps[tf_group %in% groups, list(n = sum(n)), by = peak_id]
    },
    run = function(cfg, dry_run = FALSE) { message("motif method hits_map: nothing to run; supply paths.motif_hits and paths.motif_group_map"); invisible(NULL) }))
}

#' Convert the 20261123 scan outputs to the generic hit table and group map
#'
#' Writes the inputs of motif.method \code{hits_map} from the scan's per-(SNP, unit) best-matrix hits
#' (variant_hits_1e4) and the motif list (matrix_id -> class). With this map, hits_map assigns the same TF group as the
#' adapter (the deltas agree to the scan's 3-decimal rounding). For a regrouping that splits units, use the per-matrix
#' hits written by \code{motif_scan.py --matrix-hits} instead.
#' @param cfg Config (motif method jaspar_scan).
#' @param out_dir Folder for motif_hits.parquet-like TSV and motif_group_map.tsv.
#' @return list(hits, map) file paths.
#' @export
scan_to_hits_map <- function(cfg, out_dir = cfg$paths$motif_work) {
  mf <- motif_files(cfg)
  h <- read_parquet_cols(mf$variant_hits)
  h[, `:=`(motif_id = matrix_id, hit_1e4 = margin4 >= 0, hit_1e5 = margin5 >= 0, allele = data.table::fifelse(s_alt > s_ref, "ALT", "REF"))]
  mt <- data.table::fread(mf$matrices)
  map <- unique(mt[panel == "A", list(motif_id = matrix_id, tf_name = name, tf_group = unit)])
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fh <- file.path(out_dir, paste0("motif_hits", motif_suffix(cfg), ".tsv.gz")); fm <- file.path(out_dir, paste0("motif_group_map", motif_suffix(cfg), ".tsv"))
  data.table::fwrite(h[, list(snp_key, motif_id, unit, s_ref, s_alt, delta, p_ref, p_alt, allele, hit_1e4, hit_1e5)], fh, sep = "\t")
  data.table::fwrite(map, fm, sep = "\t")
  list(hits = fh, map = fm)
}

#' Expression of the listed TFs in microglia RNA
#'
#' Median log2 CPM and percentile among all genes of every TF in a motif list (dimers: each partner).
#' Source: 20261123_motif-scan/script/00_tf_expression.R.
#' @param rna_rda Kosoy voom RNA .RDa (objects \code{RNAseq_GeneInfo}, \code{modeledVoomObj}).
#' @param motif_list Motif list TSV (column \code{tf}); user-supplied, none is bundled.
#' @return data.table(gene, median_log2cpm, percentile); NA = not expressed (filtered by Kosoy).
#' @export
tf_expression <- function(rna_rda, motif_list) {
  motif_list <- motif_list_file(motif_list)
  e <- new.env(); load(rna_rda, envir = e)
  tab <- data.table::data.table(gene = e$RNAseq_GeneInfo$gene_Symbol, median_log2cpm = apply(e$modeledVoomObj$E, 1, stats::median))
  tab[, percentile := round(100 * data.table::frank(median_log2cpm) / .N, 1)]
  lst <- data.table::fread(motif_list)
  genes <- unique(toupper(unlist(strsplit(lst$tf, "::"))))
  out <- merge(data.table::data.table(gene = genes),
               tab[, list(gene = toupper(gene), median_log2cpm = round(median_log2cpm, 2), percentile)], all.x = TRUE)
  out[order(-percentile)]
}

#' Does a motif match of a given strength carry caQTL signal?
#'
#' Bins modeled-class variants by the empirical p of their best match (either allele) and compares, per bin, the share
#' of own-peak caQTL tests with |z| > 3 against no-motif variants, and direction agreement sign(z_alt) == sign(delta)
#' among tests with |z| > 2. Source: 20261123_motif-scan/script/02_cutoff_signal.R.
#' @param variant_class data.table from variant_class.parquet (snp_key, class_1e4, class_1e5, delta_1e4).
#' @param hits data.table from variant_hits_1e4.parquet (snp_key, unit, p_ref, p_alt).
#' @param tests data.table of caQTL tests with snp_key and z_alt (z for the hg38 ALT allele).
#' @return data.table by class and p bin.
#' @export
motif_cutoff_signal <- function(variant_class, hits, tests) {
  vc <- data.table::as.data.table(variant_class); h <- data.table::as.data.table(hits); t <- data.table::as.data.table(tests)
  modeled <- setdiff(unique(vc$class_1e4), c("no_motif", "other_motif"))
  x <- vc[class_1e4 %in% modeled][h, on = list(snp_key, class_1e4 = unit), nomatch = NULL]
  x[, p := pmin(p_ref, p_alt)]
  x[, bin := cut(p, c(0, 3e-6, 1e-5, 2e-5, 3e-5, 5e-5, 7e-5, 1.0001e-4),
                 labels = c("<3e-6", "3e-6..1e-5", "1e-5..2e-5", "2e-5..3e-5", "3e-5..5e-5", "5e-5..7e-5", "7e-5..1e-4"))]
  base <- t[snp_key %in% vc[class_1e4 == "no_motif"]$snp_key, mean(abs(z_alt) > 3)]
  tx <- t[x, on = "snp_key", nomatch = NULL]
  summ <- function(d) d[, list(variants = data.table::uniqueN(snp_key), tests = .N, share_absz_gt3 = mean(abs(z_alt) > 3),
                               enrich_vs_nomotif = mean(abs(z_alt) > 3) / base,
                               n_absz_gt2 = sum(abs(z_alt) > 2 & delta_1e4 != 0),
                               concordance = mean((sign(z_alt) == sign(delta_1e4))[abs(z_alt) > 2 & delta_1e4 != 0]))]
  out <- rbind(cbind(class = "ALL modeled", tx[, summ(.SD), by = bin]),
               cbind(class = "ALL modeled, 1e-5 or stronger", summ(tx[p <= 1e-5])[, bin := "<=1e-5"]),
               cbind(class = "ALL modeled, 1e-5..1e-4 only", summ(tx[p > 1e-5])[, bin := "1e-5..1e-4"]),
               tx[, summ(.SD), by = list(class = class_1e4, bin = data.table::fifelse(p <= 1e-5, "<=1e-5", "1e-5..1e-4"))], fill = TRUE)
  data.table::setorder(out, class, bin)
  attr(out, "nomotif_baseline") <- base
  out
}
