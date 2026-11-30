#' caQTL -> TF -> CRE models with hidden CRE states and swappable modules
#'
#' Six modules (motif, LD, cis-caQTL windows, CRE setting, effect engine, benchmark), each selected by name in one YAML
#' config. See the README and \code{docs/} for the model and the module contracts.
#' @keywords internal
#' @import data.table
#' @importFrom parallel mclapply
#' @importFrom stats sd median quantile optim optimize uniroot rnorm cor setNames
#' @importFrom utils tail
"_PACKAGE"

# the package's own files (the package name is never written in the code: it comes from DESCRIPTION)
pkg_file <- function(...) system.file(..., package = utils::packageName())

.onLoad <- function(libname, pkgname) {
  register_builtin_motif()
  register_builtin_ld()
  register_builtin_variants()
  register_builtin_cre()
  register_builtin_em_v2()
  register_builtin_susie()
  register_builtin_baselines()
  invisible(NULL)
}

# data.table columns used with non-standard evaluation (R CMD check)
utils::globalVariables(c(
  "low_conf_region", "i.low_conf_region", "z_flipped",
  "A1", "A2", "J", "N", "PP", "a1", "a2", "abs_z_bin", "active", "allele", "alt", "ap", "beta_marginal",
  "bin", "block", "caqtl_z", "centre", "chr", "chrom", "chrom_c", "class_1e4", "class_type", "class_v1",
  "cls", "col_prop", "config", "delta", "delta_1e4", "df", "diff_fam_vs_ref", "diff_hi", "diff_lo",
  "diff_tfgroup_vs_ref", "diff_vs_ref", "dist", "dist_bin", "dist_to_peak_centre", "distance_to_tss", "ea",
  "effect", "effect_alt", "end", "engine", "enrichment", "evaluable", "f0", "f1", "fcentre", "fit",
  "flag_scale_tier", "gene", "heldout_chr", "hi", "hit_1e4", "hit_1e5", "i.A1", "i.PP", "i.base", "i.centre",
  "i.chrom", "i.class_v1", "i.delta", "i.end", "i.label_encode", "i.label_kosoy", "i.llv", "i.n_snps_soft",
  "i.p_state_hidden", "i.pos", "i.row", "i.start", "i.state_hidden", "i.tf_group", "i.unit", "in_motif",
  "in_peak", "in_peak_share", "infl", "info", "is_grp", "is_lead", "is_reference_class", "item",
  "kosoy_finemap_pp", "l0", "l1", "label", "label5", "label_ENCODE", "label_encode", "label_kosoy", "lambda",
  "lead", "ll", "ll_per_vec", "llv", "lo", "local_h2", "log2w", "loglik", "loglik_fam", "loglik_tfgroup",
  "loglik_train", "loglik_z", "m_alt", "m_ref", "margin", "margin4", "margin5", "matrix_id", "max_abs_z",
  "mclass", "mdelta", "median_log2cpm", "median_s_cre", "model", "motif_id", "n", "n_cres_label",
  "n_cres_with_hit", "n_motif_sites", "n_opp_sign_pairs", "n_p001", "n_p05", "n_rows", "n_sites_panelA",
  "n_snps", "n_snps_any_hit", "n_snps_assigned", "n_snps_soft", "n_snps_train", "n_starts",
  "n_train_variants", "n_unique_snps", "n_variants", "n_vec", "name", "nea", "o", "obs_over_exp",
  "offset_bp", "openness", "option", "p", "p0", "p001", "p05", "p_alt", "p_nonnull", "p_null", "p_ref",
  "p_state0", "p_state_hidden", "panel", "peak", "peak_id", "peak_region", "percentile", "pip", "pk", "pos",
  "post_mean_beta", "post_sd_beta", "r", "ratio_design", "ratio_total", "ref", "ref_llv", "ref_match",
  "reference", "resid_sd", "rk", "row_prop", "row_share", "rsid", "s_alt", "s_r", "s_ref", "sc", "score",
  "share", "share_of_label_snps", "share_overall", "share_rows", "share_within_label", "sigma2_at_median_s",
  "snp", "snp_id", "snp_key", "snp_type", "soft_n", "start", "state", "state_hidden", "state_type", "sum_T",
  "sum_df", "sum_ll", "task", "tf_group", "tf_name", "theta", "theta_hi", "theta_lo", "theta_se",
  "theta_se_method", "theta_sign", "theta_signif", "theta_se_complete", "theta_lo_complete", "theta_hi_complete", "theta_signif_complete", "win", "far_peak", "a1", "a2", "bin", "top_hit", "top_hit_all", "top_z", "unit", "variant_id",
  "w", "w_AFR", "w_AMR", "w_EUR", "window", "x.far_peak", "x.fcentre", "z", "z_alt"))
