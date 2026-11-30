# ==========================================================================================================
# module_cre.R -- MODULE 4 (CRE setting): what a CRE "state" means, the CRE label source, the CRE covariate table and
# the design matrices of the effect scale s_r and of the state prior.
#
# Sources: investigation/20261123_train-model/R/em_functions_v2.R (build_design, LABEL_GROUPS),
#          investigation/20261123_train-model/script/01_build_windows.R (CRE table: LABEL_MAP, resid_sd, site count n_sites_panelA -> n_motif_sites),
#          investigation/20261123_train-model/R/config_v2.R (state-mode checks).
#
# Settings (config `states`):
#   mode = programs  MAIN MODEL ("hidden"): K hidden TF-composition states (K = 6), equal total variance, unsupervised.
#                    It uses NO known CRE label: not as a state, not in the scale covariates, not in the prior covariates
#                    (check_no_labels() stops otherwise, unless states.semi_supervised: true). Labels are used only
#                    afterwards, to interpret the hidden states (module 6: enrichment, confusion matrices, ARI / NMI).
#   mode = labels    comparison models (encode, kosoy): the observed label is the state; only null vs non-null is hidden.
#   mode = none      one non-null state (the v1 M2s model + the covariate scale): the reference for held-out gains.
#   NEVER effect-size tiers: overall size is s_r = exp(gamma' x_r) from CRE covariates, not a state.
# A new label source (e.g. cEpiNets modules, co-accessibility clusters) is a register_module("labels", ...) call.
# ==========================================================================================================

# 5 ENCODE groups (cCRE labels collapsed); the ENCODE label set of Kosoy peaks
LABEL_GROUPS <- c("Promoter", "Enhancer", "CTCF_bound", "Other_open", "Unlabeled")
LABEL_MAP_ENCODE5 <- c(PLS = "Promoter", `CA-H3K4me3` = "Promoter", pELS = "Enhancer", dELS = "Enhancer", `CA-CTCF` = "CTCF_bound",
                       CA = "Other_open", `CA-TF` = "Other_open", TF = "Other_open", unlabeled = "Unlabeled")

# ---- label sources ------------------------------------------------------------------------------------------
# A label source = a CRE -> raw label table + a collapse map raw label -> model group. Spec fields (config
# `label_sources: <name>: {...}`):
#   table      "cres" (the CRE table of the window file) | a paths key (e.g. kosoy_peakinfo) | a file (csv/tsv/parquet)
#   id_column  peak id column of the table ("peak" for cres; "PeakID" in PeakInfoDetailed)
#   column     raw label column
#   collapse   map raw label -> group (missing = identity)
#   groups     group order (= parameter rows in labels mode); default: the collapse values in order
#   ref        reference group of the label one-hot: "auto" (default) = the LARGEST group among the CREs being fitted
#              (ties: the first in `groups`), or a group name. Why a reference: the design matrices have an intercept,
#              so a full one-hot of the labels would be collinear with it; one group is left out and every label
#              coefficient (gamma, prior coefficient) is read as a contrast with that group. The choice changes only how
#              those coefficients are read, not the fitted model (exactly so without the ridge; the small ridge,
#              1e-3, shrinks contrasts toward the reference, so a different reference moves the fit very slightly).
#   unmapped   group for raw labels not in `collapse` ("error" = stop); default "Other"
#   missing    group for CREs absent from the table or with an empty label; default = `unmapped` (or the last group
#              when unmapped is "error")
LABEL_SOURCE_DEFAULTS <- list(
  encode = list(table = "cres", id_column = "peak", column = "label_ENCODE", collapse = as.list(LABEL_MAP_ENCODE5),
                groups = LABEL_GROUPS, ref = "auto", unmapped = "Unlabeled", missing = "Unlabeled",
                description = "ENCODE cCRE class (largest overlap), 5 groups"),
  kosoy = list(table = "kosoy_peakinfo", id_column = "PeakID", column = "annotationSimple",
               collapse = list(Promoter = "Promoter", `5' UTR` = "Promoter", Intron = "Intron",
                               Exon = "Other_genic", `3' UTR` = "Other_genic", Downstream = "Other_genic",
                               `Distal Intergenic` = "Distal_intergenic"),
               groups = c("Promoter", "Intron", "Other_genic", "Distal_intergenic"), ref = "auto",
               unmapped = "error", missing = "Distal_intergenic",
               description = "Kosoy peak annotation (ChIPseeker annotationSimple; position-based, not a functional state), 4 groups"))

read_label_table <- function(f, cols) {
  if (grepl("\\.parquet$", f)) return(read_parquet_cols(f, cols))
  data.table::fread(f, select = cols)
}

#' Register a CRE label source (module 4)
#'
#' @param name Label source name (used in \code{states.label_source}).
#' @param spec List: table, id_column, column, collapse, groups, ref, unmapped, missing (see docs/modules.md).
#' @param paths Resolved config paths (a \code{table} that names a paths key is looked up here).
#' @return Invisibly, the implementation.
#' @export
register_label_source <- function(name, spec, paths = list()) {
  base <- LABEL_SOURCE_DEFAULTS[[name]]
  spec <- if (is.null(base)) spec else merge_cfg(base, spec)
  if (is.null(spec$table)) spec$table <- "cres"
  if (is.null(spec$id_column)) spec$id_column <- if (identical(spec$table, "cres")) "peak" else "peak_id"
  if (is.null(spec$column)) stop("label source ", name, ": give `column`")
  col <- if (!is.null(spec$collapse)) unlist(spec$collapse) else NULL
  groups <- as.character(unlist(spec$groups))
  if (!length(groups)) groups <- unique(c(unname(col), spec$unmapped %||% "Other"))
  ref <- as.character(spec$ref %||% "auto")
  if (!identical(ref, "auto") && !ref %in% groups) stop("label source ", name, ": ref '", ref, "' is not one of the groups (or auto)")
  unm <- spec$unmapped %||% "Other"; mis <- spec$missing %||% (if (identical(unm, "error")) utils::tail(groups, 1) else unm)
  tab_file <- if (identical(spec$table, "cres")) NULL else if (!is.null(paths[[spec$table]])) paths[[spec$table]] else spec$table
  cache <- new.env()
  raw_fun <- function(cre) {
    if (is.null(tab_file)) {
      if (!spec$column %in% names(cre)) stop("label source ", name, ": column '", spec$column, "' is not in the CRE table", call. = FALSE)
      return(as.character(cre[[spec$column]]))
    }
    if (is.null(cache$t)) {
      if (!file.exists(tab_file)) stop("label source ", name, ": table not found: ", tab_file,
                                       " (set paths.", spec$table, " or label_sources.", name, ".table)", call. = FALSE)
      t <- read_label_table(tab_file, c(spec$id_column, spec$column))
      cache$t <- stats::setNames(as.character(t[[spec$column]]), as.character(t[[spec$id_column]]))
    }
    unname(cache$t[as.character(cre$peak)])
  }
  assign_fun <- function(cre) {
    r <- raw_fun(cre)
    g <- if (is.null(col)) r else unname(col[r])
    bad <- !is.na(r) & nzchar(r) & is.na(g)
    if (any(bad)) {
      if (identical(unm, "error")) stop("label source ", name, ": labels not in the collapse map: ",
                                        paste(utils::head(unique(r[bad]), 5), collapse = ", "), call. = FALSE)
      g[bad] <- unm
    }
    g[is.na(r) | !nzchar(r)] <- mis
    if (length(odd <- setdiff(unique(g), groups))) stop("label source ", name, ": groups not declared in `groups`: ", paste(odd, collapse = ", "))
    g
  }
  register_module("labels", name, list(description = spec$description %||% paste("label source", name),
                                        groups = groups, ref = ref, assign = assign_fun, raw = raw_fun, spec = spec))
}

register_builtin_cre <- function() {
  register_label_source("encode", list())
  register_label_source("encode5", LABEL_SOURCE_DEFAULTS$encode)          # alias (the source code's name)
  chk_common <- function(cfg) {
    get_module("labels", cfg$states$label_source)
    if (identical(cfg$states$equal_total_variance, "auto")) cfg$states$equal_total_variance <- cfg$states$mode == "programs"
    cfg
  }
  register_module("states", "labels", list(
    description = "Option 1: observed CRE label picks the parameter row; only null vs non-null is hidden",
    check = chk_common))
  register_module("states", "programs", list(
    description = "main model (\"hidden\"): K hidden TF-composition states, no known label; equal total variance; w[k, ref_class] = 1",
    check = function(cfg) { cfg <- chk_common(cfg); if (as.integer(cfg$states$K) < 1) stop("states.K must be >= 1"); check_no_labels(cfg); cfg }))
  register_module("states", "none", list(
    description = "one non-null state (v1 M2s + covariate scale): the reference for held-out gains",
    check = chk_common))
}

label_source <- function(cfg) get_module("labels", cfg$states$label_source)

#' Reference group of a label one-hot
#'
#' "auto" (the default of every label source) = the largest group among the given labels; ties go to the first group in
#' the source's group order. A group name in the config (\code{label_sources.<name>.ref}) overrides it.
#' @param lab A label implementation (\code{get_module("labels", name)}): groups and ref.
#' @param labels The labels of the CREs being fitted.
#' @return The reference group (one of lab$groups).
#' @export
label_reference <- function(lab, labels) {
  if (!is.null(lab$ref) && !identical(lab$ref, "auto")) return(lab$ref)
  n <- tabulate(match(labels, lab$groups), nbins = length(lab$groups))
  lab$groups[which.max(n)]                               # which.max: first of tied maxima
}

# the main model must not use any known CRE label (programs mode): not in the scale, not in the prior covariates
check_no_labels <- function(cfg) {
  if (!identical(cfg$states$mode, "programs") || isTRUE(cfg$states$semi_supervised)) return(invisible(TRUE))
  bad <- c(if ("label" %in% unlist(cfg$scale$covariates)) "scale.covariates contains label",
           if ("label" %in% unlist(cfg$prior$covariates)) "prior.covariates contains label",
           if (isTRUE(cfg$prior$include_labels)) "prior.include_labels is true")
  if (length(bad)) stop("the hidden-state model (states.mode = programs) must not use known CRE labels: ", paste(bad, collapse = "; "),
                        ". Labels are used only afterwards, to interpret the hidden states. Remove them, or set states.semi_supervised: true",
                        " on purpose.", call. = FALSE)
  invisible(TRUE)
}

#' Residual SD of every peak's caQTL phenotype
#'
#' SD of Kosoy's residualized ATAC value per peak (the spread of the caQTL phenotype); a scale covariate.
#' @param rda Kosoy residualized ATAC .RDa (object \code{residualizedVoomExp}: peaks x donors).
#' @return Named numeric vector (names = peak ids).
#' @export
peak_resid_sd <- function(rda) {
  e <- new.env(); load(rda, envir = e)                    # residualizedVoomExp: peaks x 107 donors (the caQTL phenotype)
  Rm <- if (exists("residualizedVoomExp", envir = e)) e$residualizedVoomExp else get(ls(e)[1], envir = e)
  Rm <- as.matrix(Rm)
  row_sd <- function(m) { n <- ncol(m); mu <- rowMeans(m); sqrt(pmax(rowSums(m^2) - n * mu^2, 0) / (n - 1)) }
  rs <- row_sd(Rm); names(rs) <- rownames(Rm)
  rs
}

# build_cre_table: one row per window, same order as wins (01_build_windows.R, CRE table section).
#   cres: peak, chrom, start, end, centre, label_ENCODE, median_log2cpm; rs: named residual SD; ns: data.table(peak_id, n)
#   = sites of the modeled TF groups in the peak body (NULL if the motif implementation gives none).
#   label5 = the ENCODE group at build time (as in the source); the model's own label is recomputed at fit time.
build_cre_table <- function(wins, cres, rs, ns, labels_impl, lg = function(k, v) NULL) {
  wp <- vapply(wins, `[[`, "", "peak")
  cre <- data.table::as.data.table(cres)[match(wp, peak)]
  cre[, label5 := labels_impl$assign(cre)]
  cre[, openness := median_log2cpm]
  cre[, J := vapply(wins, function(w) length(w$z), 0)]
  cre[, in_peak_share := vapply(wins, function(w) mean(w$in_peak), 0)]
  cre[, resid_sd := unname(rs[peak])]
  lg("CREs without a residual SD (set to median)", sum(is.na(cre$resid_sd)))
  cre[is.na(resid_sd), resid_sd := stats::median(cre$resid_sd, na.rm = TRUE)]
  if (is.null(ns)) cre[, n_motif_sites := NA_real_] else                 # motif implementation without peak site counts
    cre[, n_motif_sites := ns$n[match(peak, ns$peak_id)]][is.na(n_motif_sites), n_motif_sites := 0]
  cre[, list(peak, chrom, centre, start, end, label_ENCODE, label5, openness, resid_sd, J, in_peak_share, n_motif_sites)]
}

# ------------------------------------------------------------------------------------------------- design
# Covariates are z-scored over all windows (train + test; they use no caQTL statistic). "label" (or include_labels)
# adds the label one-hot without the reference group (label_reference(): the largest group unless the config names one).
#' Design matrix of CRE covariates
#'
#' @param cre CRE table (columns openness, resid_sd, J, in_peak_share, n_motif_sites, label).
#' @param covs Covariate names: openness, resid_sd, log_J, in_peak_share, log1p_motif_sites, label.
#' @param include_labels Add the label one-hot (also switched on by "label" in covs).
#' @param label_groups,ref_label Label groups and the reference group.
#' @return Numeric matrix with an intercept column.
#' @export
build_design <- function(cre, covs, include_labels = FALSE, label_groups = LABEL_GROUPS, ref_label = "Unlabeled") {
  if (identical(ref_label, "auto")) ref_label <- label_reference(list(groups = label_groups, ref = "auto"), cre$label)
  zs <- function(x) { m <- mean(x, na.rm = TRUE); s <- stats::sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) s <- 1; (x - m) / s }
  covs <- as.character(unlist(covs)); if ("label" %in% covs) { include_labels <- TRUE; covs <- setdiff(covs, "label") }
  cols <- list(intercept = rep(1, nrow(cre)))
  for (v in covs) cols[[v]] <- switch(v,
    openness           = zs(cre$openness),                 # median log2 CPM (Kosoy voom)
    resid_sd           = zs(log(cre$resid_sd)),            # log SD of the residualized ATAC value (caQTL phenotype)
    log_J              = zs(log(cre$J)),
    in_peak_share      = zs(cre$in_peak_share),
    log1p_motif_sites  = ,
    log1p_sites_panelA = { if (is.null(cre$n_motif_sites) || all(is.na(cre$n_motif_sites)))
                             stop("covariate log1p_motif_sites needs motif-site counts per peak (motif module peak_sites)")
                           zs(log1p(cre$n_motif_sites)) },   # sites of the modeled TF groups in the peak body
    stop("unknown covariate: ", v))
  if (include_labels) for (l in setdiff(label_groups, ref_label)) cols[[paste0("label_", l)]] <- as.numeric(cre$label == l)
  X <- do.call(cbind, cols); X[is.na(X)] <- 0; X
}
