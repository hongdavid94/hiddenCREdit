# ==========================================================================================================
# summaries.R -- MODULE 6: count summaries of a run as two Excel workbooks (writexl) plus the same sheets as TSVs:
#   variant_summary.xlsx  what kinds of variants the windows hold (snp_type, TF group, labels, |z|, chromosome, distance)
#   motif_summary.xlsx    how TFs and TF groups are distributed (matrices, sites, SNPs, CREs; by CRE label; hidden states)
# Every workbook starts with a README sheet describing each sheet and its columns (docs/outputs.md has the same text).
# Built from the run's snp_peak_table / cre_table / effects table and the motif module's map and hits.
# ==========================================================================================================

# motif map (motif_id, tf_name, tf_group) and every SNP x motif hit at the cutoff (snp_key, motif_id, tf_group)
motif_map_hits <- function(cfg, d) {
  if (!is.null(d$truth)) {                                   # simulated
    v <- d$truth$variants[nzchar(motif_id)]
    map <- unique(v[, list(motif_id, tf_name = motif_id, tf_group = data.table::fifelse(class %in% d$tf_groups, class, NA_character_))])
    return(list(map = map, hits = unique(v[, list(snp_key = snp, motif_id, tf_group = map$tf_group[match(motif_id, map$motif_id)])])))
  }
  impl <- get_module("motif", cfg$motif$method)
  map <- tryCatch(impl$motif_map(cfg), error = function(e) NULL)
  hits <- tryCatch(impl$hits(cfg), error = function(e) NULL)
  list(map = map, hits = hits)
}

sheet_readme <- function(title, rows) data.frame(sheet = c(title, names(rows)), description = c("", unname(unlist(rows))), stringsAsFactors = FALSE)

write_book <- function(sheets, xlsx, tsv_dir) {
  dir.create(tsv_dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(sheets)) data.table::fwrite(sheets[[nm]], file.path(tsv_dir, paste0(nm, ".tsv")), sep = "\t")
  if (requireNamespace("writexl", quietly = TRUE)) writexl::write_xlsx(lapply(sheets, as.data.frame), xlsx)
  else warning("package writexl is not installed: only the TSVs were written (", tsv_dir, ")")
  invisible(xlsx)
}

share_by <- function(x, by) { x[, share := n / sum(n), by = by]; x }

#' Write the variant and motif count workbooks of a run
#'
#' @param cfgs Named list of model configs (as for write_model_outputs()).
#' @param od Output folder of the run (holds snp_peak_table.tsv.gz, cre_table.tsv.gz, effects_by_state_tfgroup.tsv).
#' @return Invisibly, the two workbook paths.
#' @export
write_count_summaries <- function(cfgs, od) {
  c1 <- cfgs[[1]]; d <- readRDS(windows_file(c1))
  sp <- data.table::fread(file.path(od, "snp_peak_table.tsv.gz"))
  cre <- data.table::fread(file.path(od, "cre_table.tsv.gz"))
  for (cc in c("state_hidden", "label_encode", "label_kosoy")) {        # [2026-11-30] runs without a hidden-state model
    if (!cc %in% names(cre)) cre[, (cc) := NA_character_]
    if (!cc %in% names(sp)) sp[, (cc) := NA_character_]
  }
  eff <- if (file.exists(file.path(od, "effects_by_state_tfgroup.tsv"))) data.table::fread(file.path(od, "effects_by_state_tfgroup.tsv")) else NULL
  hb <- as.numeric(c1$window$half_bp)
  logf <- sub("\\.rds$", "_log.tsv", windows_file(c1)); dropped <- NA_real_
  if (file.exists(logf)) { lg <- data.table::fread(logf, sep = "\t"); r <- lg[grepl("dropped \\(undefined LD", item)]
    if (nrow(r)) dropped <- as.numeric(gsub(",", "", r$value[1])) }
  if (is.na(dropped) && !is.null(d$truth)) dropped <- 0                   # simulated windows: nothing is dropped
  sp[, chrom := sub(":.*$", "", snp_key)]
  sp[, in_motif := grepl("^in_motif", snp_type)]
  labsets <- c(hidden = "state_hidden", encode = "label_encode", kosoy = "label_kosoy")   # main model first
  long_by_label <- function(x, what) data.table::rbindlist(lapply(names(labsets), function(ls) {
    if (all(is.na(x[[labsets[[ls]]]]))) return(NULL)
    y <- x[, .N, by = c(labsets[[ls]], what)]; data.table::setnames(y, c("label", what, "n"))
    y[, label := as.character(label)][, `:=`(label_source = ls, share_within_label = n / sum(n)), by = label]
    data.table::setcolorder(y, c("label_source", "label", what, "n", "share_within_label")); y }))

  # ------------------------------------------------------------------- variant_summary.xlsx
  st <- sp[, list(n_rows = .N, n_unique_snps = data.table::uniqueN(snp_key)), by = snp_type][order(snp_type)]
  st[, share_rows := n_rows / sum(n_rows)]
  st <- rbind(st[, list(item = snp_type, n_rows, n_unique_snps, share_rows)],
              data.table::data.table(item = c("total_in_windows", "dropped_undefined_ld", "window_half_bp", "n_cres"),
                                      n_rows = c(nrow(sp), dropped, hb, data.table::uniqueN(sp$peak_id)),
                                      n_unique_snps = c(data.table::uniqueN(sp$snp_key), NA, NA, NA), share_rows = c(1, NA, NA, NA)))
  im <- sp[in_motif == TRUE]
  mm <- motif_map_hits(c1, d)
  by_grp <- im[, list(n_rows = .N, n_unique_snps = data.table::uniqueN(snp_key), n_cres = data.table::uniqueN(peak_id)), by = tf_group][order(-n_rows)]
  by_grp[, share_rows := n_rows / sum(n_rows)]
  by_tf <- im[nzchar(motif_id) & !is.na(motif_id), list(n_rows = .N, n_unique_snps = data.table::uniqueN(snp_key)), by = list(motif_id, tf_group)]
  by_tf[, tf_name := if (is.null(mm$map)) NA_character_ else mm$map$tf_name[match(motif_id, mm$map$motif_id)]]
  data.table::setcolorder(by_tf, c("motif_id", "tf_name", "tf_group")); by_tf <- by_tf[order(-n_rows)]
  zb <- sp[, list(n = .N), by = list(abs_z_bin = cut(abs(caqtl_z), c(0, 1, 2, 3, 5, 10, Inf), right = FALSE), snp_type)][order(abs_z_bin, snp_type)]
  zb[, abs_z_bin := as.character(abs_z_bin)]; zb <- share_by(zb, "abs_z_bin")
  chr <- sp[, list(n = .N), by = list(chrom, snp_type)][, share := n / sum(n), by = chrom]
  chr <- chr[order(suppressWarnings(as.integer(sub("chr", "", chrom))), chrom, snp_type)]
  brk <- unique(c(0, 250, 500, 1000, seq(2000, max(2000, hb), by = 1000), hb, Inf)); brk <- sort(unique(brk[brk <= hb | is.infinite(brk)]))
  db <- sp[, list(n = .N), by = list(dist_bin = cut(abs(dist_to_peak_centre), brk, right = TRUE, include.lowest = TRUE, dig.lab = 6), snp_type)][order(dist_bin, snp_type)]
  db[, dist_bin := as.character(dist_bin)]; db <- share_by(db, "dist_bin")
  vsheets <- list(
    snp_type = st, tf_group = by_grp, tf = by_tf,
    snp_type_by_label = long_by_label(sp, "snp_type"), tf_group_by_label = long_by_label(im, "tf_group"),
    abs_z_by_snp_type = zb, chromosome = chr, distance_to_centre = db)
  vread <- sheet_readme("variant_summary.xlsx: one row of the SNP-peak table = one (SNP, peak) pair; n_unique_snps counts SNPs once", list(
    snp_type = paste0("item = snp_type (in/out motif x in/out peak) or a run fact; n_rows = (SNP, peak) pairs; n_unique_snps; share_rows. ",
                      "dropped_undefined_ld = window-variant rows dropped by the LD safeguard; window_half_bp = the half-width used (bp)"),
    tf_group = "in-motif variants by assigned TF group (other_motif = a motif hit in no TF group): n_rows, n_unique_snps, n_cres, share_rows",
    tf = "in-motif variants by assigned motif (motif_id, tf_name = TF, tf_group): n_rows, n_unique_snps",
    snp_type_by_label = "label_source (hidden = MAP hidden state of the main model, encode, kosoy), label, snp_type, n, share_within_label",
    tf_group_by_label = "in-motif variants: label_source, label, tf_group, n, share_within_label",
    abs_z_by_snp_type = "abs_z_bin (|caqtl_z|, left-closed), snp_type, n, share (within the bin)",
    chromosome = "chrom, snp_type, n, share (within the chromosome)",
    distance_to_centre = "dist_bin (|SNP - CRE centre| in bp), snp_type, n, share (within the bin)"))
  vx <- file.path(od, "variant_summary.xlsx")
  write_book(c(list(README = vread), vsheets), vx, file.path(od, "variant_summary"))

  # ------------------------------------------------------------------- motif_summary.xlsx
  map <- mm$map; hits <- mm$hits
  win_snps <- unique(sp$snp_key)
  if (!is.null(hits)) hits <- hits[snp_key %in% win_snps]
  grp_rows <- if (!is.null(map)) map[!is.na(tf_group), list(n_matrices = .N, tfs = paste(unique(tf_name), collapse = ",")), by = tf_group] else data.table::data.table(tf_group = d$tf_groups)
  ps_grp <- tryCatch({ impl <- get_module("motif", c1$motif$method); if (is.null(impl$peak_sites_by_group)) NULL else impl$peak_sites_by_group(c1, cre$peak_id) }, error = function(e) NULL)
  g1 <- merge(grp_rows, im[, list(n_snps_assigned = data.table::uniqueN(snp_key), n_cres_with_assigned_snp = data.table::uniqueN(peak_id)), by = tf_group],
              by = "tf_group", all = TRUE)
  if (!is.null(hits)) g1 <- merge(g1, hits[!is.na(tf_group), list(n_snps_any_hit = data.table::uniqueN(snp_key)), by = tf_group], by = "tf_group", all.x = TRUE)
  if (!is.null(ps_grp)) g1 <- merge(g1, ps_grp, by = "tf_group", all.x = TRUE)
  g1 <- g1[order(-n_snps_assigned)]
  t1 <- if (!is.null(hits) && !is.null(map)) {
    x <- hits[, list(n_snps_any_hit = data.table::uniqueN(snp_key)), by = motif_id]
    x <- merge(map, x, by = "motif_id", all = TRUE)
    y <- im[nzchar(motif_id), list(n_snps_assigned = data.table::uniqueN(snp_key), n_cres_with_assigned_snp = data.table::uniqueN(peak_id)), by = motif_id]
    merge(x, y, by = "motif_id", all.x = TRUE)[order(tf_group, -n_snps_any_hit)]
  } else by_tf
  cre_lab <- cre[, list(peak_id, state_hidden, label_encode, label_kosoy)]
  g_by_lab <- data.table::rbindlist(lapply(names(labsets), function(ls) {
    col <- labsets[[ls]]; if (all(is.na(cre_lab[[col]]))) return(NULL)
    x <- merge(im[, list(peak_id, snp_key, tf_group)], cre_lab[, c("peak_id", col), with = FALSE], by = "peak_id")
    data.table::setnames(x, col, "label"); x[, label := as.character(label)]
    n_cre_lab <- cre_lab[, list(n_cres_label = .N), by = c(col)]; data.table::setnames(n_cre_lab, col, "label"); n_cre_lab[, label := as.character(label)]
    y <- x[, list(n_snps = .N, n_cres_with_hit = data.table::uniqueN(peak_id)), by = list(label, tf_group)]
    y <- merge(y, n_cre_lab, by = "label")
    y[, `:=`(label_source = ls, share_of_label_snps = n_snps / sum(n_snps), share_cres_with_hit = n_cres_with_hit / n_cres_label), by = label]
    ov <- x[, .N, by = tf_group][, list(tf_group, share_overall = N / sum(N))]
    y <- merge(y, ov, by = "tf_group"); y[, enrichment := share_of_label_snps / share_overall]
    data.table::setcolorder(y, c("label_source", "label", "tf_group", "n_snps", "n_cres_with_hit", "n_cres_label", "share_of_label_snps",
                                 "share_cres_with_hit", "share_overall", "enrichment")); y[order(label, -n_snps)] }))
  tf_by_lab <- if (!is.null(map)) {
    data.table::rbindlist(lapply(names(labsets), function(ls) {
      col <- labsets[[ls]]; if (all(is.na(cre_lab[[col]]))) return(NULL)
      x <- merge(im[nzchar(motif_id), list(peak_id, motif_id)], cre_lab[, c("peak_id", col), with = FALSE], by = "peak_id")
      data.table::setnames(x, col, "label"); x[, label := as.character(label)]
      y <- x[, list(n_snps = .N), by = list(label, motif_id)][, share_within_label := n_snps / sum(n_snps), by = label]
      y[, `:=`(label_source = ls, tf_name = map$tf_name[match(motif_id, map$motif_id)], tf_group = map$tf_group[match(motif_id, map$motif_id)])]
      data.table::setcolorder(y, c("label_source", "label", "motif_id", "tf_name", "tf_group")); y[order(label, -n_snps)] }))
  } else NULL
  hid <- if (!is.null(eff)) eff[state_type %in% c("hidden", "null") & model %in% names(cfgs)[vapply(cfgs, function(x) x$states$mode == "programs", TRUE)] & class_type == "tf_group",
                                list(model, state, tf_group, n_snps_soft, w, sigma2_at_median_s, theta, theta_se_complete, theta_signif_complete)] else NULL
  msheets <- list(tf_group = g1, tf = t1, tf_group_by_label = g_by_lab)
  if (!is.null(tf_by_lab)) msheets$tf_by_label <- tf_by_lab
  if (!is.null(hid) && nrow(hid)) msheets$hidden_state_tf_group <- hid
  mread <- sheet_readme("motif_summary.xlsx: TF = a motif matrix (motif_id, tf_name); TF grouping = tf_group from the motif -> group map", list(
    tf_group = paste("per TF group: n_matrices and tfs (from the map), n_snps_assigned (window SNPs whose best motif is in the group),",
                     "n_cres_with_assigned_snp, n_snps_any_hit (window SNPs with any hit of the group at the cutoff), and, if the motif module gives them, motif sites in the windows"),
    tf = "per motif: motif_id, tf_name, tf_group, n_snps_any_hit, n_snps_assigned, n_cres_with_assigned_snp",
    tf_group_by_label = paste("label_source (hidden = MAP state of the main model, encode, kosoy), label, tf_group: n_snps (assigned), n_cres_with_hit, n_cres_label,",
                              "share_of_label_snps, share_cres_with_hit, share_overall (of all in-motif SNPs), enrichment = share_of_label_snps / share_overall"),
    tf_by_label = "label_source, label, motif_id, tf_name, tf_group, n_snps (assigned), share_within_label",
    hidden_state_tf_group = "the hidden model's state x TF group rows of effects_by_state_tfgroup.tsv: n_snps_soft, w, sigma2 at the median s_CRE, theta (+ complete-data SE, too narrow, and significance)"))
  mread <- mread[mread$sheet %in% c(mread$sheet[1], names(msheets)), ]
  mx <- file.path(od, "motif_summary.xlsx")
  write_book(c(list(README = mread), msheets), mx, file.path(od, "motif_summary"))
  invisible(c(vx, mx))
}
