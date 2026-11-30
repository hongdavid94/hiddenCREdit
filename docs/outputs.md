# Outputs of a run: data dictionary

The main run (`config/run_main_models.yaml`, `r/scripts/run_models.R`) fits its models on one window file: CRE settings with observed labels (`encode`, `kosoy`) and with hidden states (`semisup6`, `hidden6`); the held-out runs add the baseline `none`. Every table lists the models in the config's order. It then writes the tables below to `<paths.table>/<run name>/` (for example `output/scc/table/three_models/`).

- **Layperson.** For each model, one table says which groups of protein landing words matter, and in which direction, in each kind of switch. A second set of tables describes the switch kinds the model found on its own, and compares them with the known kinds. The third table has one row for each DNA letter near each switch, with everything we know about it and what each model concluded.
- **Bioinformatician.**
  - All effects are for the **hg38 ALT allele**.
  - β is on the scale the model was fitted on: the correlation scale (z* = √n z / √(n − 2 + z²)) when `likelihood.z_scale: correlation` (default), else the z scale.
  - Model names come from the config's `models:` section. By default they are `encode`, `kosoy` and `hidden`.
  - Each model uses its best seed (highest training log-likelihood) on the configured split. `fits_used.tsv` lists the fit folder used for each model.

## Coordinates

- **Kosoy `start` is 0-based and `end` is exclusive (BED).** The peak covers bases `start + 1 .. end`. This is the convention of the project's data preparation (`20261118_investigation/script/01_peaks.R`), and the one the motif scan and the ENCODE overlap used.
- **`peak_region`** is UCSC style, 1-based and inclusive: `chrom:(start + 1)-end`. Example: Peak_13 has `start` 817105 and `end` 817588 in `PeakInfoDetailed_210832_OCRs.csv`, so `peak_region` = `chr1:817106-817588`.
- **SNP positions** (`snp_key`, `pos`) are 1-based (hg38).
- **CRE centre** = floor((start + end) / 2) on the source coordinates. `dist_to_peak_centre` = pos − centre.
- **In-peak rule (0.5.0).** A SNP is inside the peak iff `start < pos <= end` (BED start, 1-based SNP position): the peak covers bases `start + 1 .. end`. The model's in-peak class (`peak_nomotif` vs `flank_nomotif`), the `in_peak_share` covariate, `snp_type` and every summary use this rule. (Up to 0.4.0 the rule was `start <= pos <= end`, from the source `01_build_windows.R`, which counted one base before the peak; see `docs/CHANGES.md`.)

## (a) `effects_by_state_tfgroup.tsv`: state × TF-group effects, all models

Long format. One row per model × state × class. The null state and the reference class are included.

| Column | Meaning |
|---|---|
| `model` | hidden (main), encode, kosoy (the config's model names, in config order) |
| `state` | `null` (no local genetic control: β = 0), a label group (labels mode), a hidden state name (`P1_<start>` …), or `nonnull` (states none) |
| `state_type` | null, label, hidden, nonnull |
| `tf_group` | a TF group, or a non-motif class: `other_motif` (a motif hit outside every TF group), `peak_nomotif`, `flank_nomotif` |
| `class_type` | tf_group or non_motif |
| `is_reference_class` | TRUE for `flank_nomotif`, whose w is fixed at 1 |
| `n_snps_soft` | expected number of training SNPs of this class in this state: Σ over training CREs of P(state) × count |
| `n_snps_train` | all training SNPs of this class |
| `w` | relative prior variance of β for this class in this state (0 in the null state) |
| `sigma2_at_median_s` | implied prior variance σ² = s_CRE × w at the median s_CRE of the training CREs |
| `median_s_cre` | that median s_CRE (the CRE effect scale, exp(γ′x)) |
| `theta` | direction: prior mean of β = θ × δ (δ = ALT − REF motif score). NA for non-motif classes |
| `theta_se_complete`, `theta_lo_complete`, `theta_hi_complete` | the **complete-data** standard error and its ±1.96 SE interval: 1 / √(Σ δ²/(s w) + ridge precision). It ignores the uncertainty in the CRE states and in β, so it is too narrow. |
| `theta_sign`, `theta_signif_complete` | sign of θ; TRUE if \|θ / theta_se_complete\| > 1.96 (too liberal, for the same reason) |
| `theta_se_method` | "complete-data (ignores state and beta uncertainty: too narrow)". A proper SE needs a refit-based bootstrap: the switch `outputs.theta_bootstrap: false` is a placeholder (TODO: 5-Mb genome-block bootstrap with warm-started refits, hidden states aligned to the full fit by Hungarian matching of their w profiles); it stops with a message if set to true |

## (b) Hidden-state interpretation (the `hidden` model)

**`hidden_state_summary.tsv`**: one row per hidden state (0 = null).

| Column | Meaning |
|---|---|
| `model`, `state`, `state_name` | the hidden model; state number (0 = null); name |
| `n_cre_soft`, `n_cre_hard` | Σ P(state) over all CREs; CREs whose most likely (MAP) state is this one |
| `mean_s_cre` | probability-weighted mean of the CRE effect scale s_CRE |
| `mean_openness` | weighted mean of the median log2 CPM |
| `mean_log10_abs_dist_tss`, `median_abs_dist_tss_hard` | distance to the nearest TSS (Kosoy `distanceToTSS`): weighted mean of log10(1 + \|d\|); median \|d\| over MAP CREs |
| `mean_in_peak_snp_share` | weighted mean share of a CRE's SNPs that lie inside the peak |
| `top_tf_groups_w`, `top_tf_groups_theta` | the 3 TF groups with the largest w, and with the largest \|θ\| (values in brackets) |

**`hidden_state_label_enrichment.tsv`**: state × label source × label.

| Column | Meaning |
|---|---|
| `label_source`, `label` | `encode` or `kosoy`, and the label group |
| `n_soft`, `share_of_state_soft`, `share_overall`, `enrichment` | soft count; share of the state's CREs with this label; share of all CREs; ratio of the two |
| `n_hard`, `odds_ratio_hard` | MAP counts; odds ratio of (state, label) vs the rest, +0.5 in each cell |

**`hidden_state_label_confusion.tsv`**: confusion matrices, MAP hidden state × label, in long format.
- Columns: `label_source`, `subset`, `state`, `state_name`, `label`, `n`, `row_prop` (within state), `col_prop` (within label).
- `subset`: `all` (every CRE, including MAP state 0) or `nonnull_map` (CREs whose MAP state is not 0).

**`hidden_state_label_agreement.tsv`**: `label_source`, `subset`, `n_cre`, `n_states`, `n_labels`, `adjusted_rand_index`, `normalized_mutual_information` (normalized by the mean of the two entropies).

## (c) `snp_peak_table.tsv.gz`: one row per (SNP, peak)

Every SNP of every window: the window is ±`window.half_bp` around the CRE centre, the same window the model used. A SNP near two peaks appears once per peak. A short note on the units is written next to the table (`snp_peak_table.README.txt`).

**One unit for every effect column: the correlation scale.** This is the genotype–openness correlation per ALT allele, the scale model.v1 is fitted on (`likelihood.z_scale: correlation`). The three effect blocks can therefore be compared directly:
- **Our model** (`beta_<model>`, `sd_beta_<model>`): the posterior mean and SD of the joint (LD-adjusted) effect, mixed over the CRE's states.
- **The standard fine-map** (`beta_finemap`, `sd_beta_finemap`, `pip_finemap`): SuSiE-RSS (susieR) on the same microglia z, the same LD, the same n = 93 and the same window, **without the TF prior**. It is fitted as the model `finemap` of the run. Given raw z and n, susieR rescales each z by √((n − 1)/(n − 2 + z²)) and works with standardized genotype and phenotype. Its posterior mean and SD (`susie_get_posterior_mean` / `_sd`) are therefore on the same correlation scale.
- **The input** (`beta_marginal`): the marginal correlation z / √(n − 2 + z²). This is the same transform the EM applies (z* = √n × beta_marginal).
- Check (tests): for a single-SNP window with no prior pull, our β equals beta_marginal (to 1e-4), and SuSiE's posterior mean is within its estimated-prior shrinkage of it (≤ 6% at \|z\| ≥ 6).
- If a model is fitted with `z_scale: z`, its β is z / √n. That equals the correlation scale only for small effects, and the run warns.

| # | Column | Meaning |
|---|---|---|
| 1 | `snp_id` | rsID (from Kosoy's variant table, `paths.kosoy_variants`); if missing, `chr:pos:REF:ALT` |
| 2 | `peak_id` | Kosoy PeakID |
| 3 | `peak_region` | `chr:start-end`, UCSC 1-based inclusive (see Coordinates) |
| 4 | `snp_key` | `chr:pos:REF:ALT`, hg38; ALT is the effect allele for every effect in the row |
| 5 | `dist_to_peak_centre` | pos − CRE centre (bp) |
| 6 | `snp_type` | `in_motif_in_peak`, `in_motif_outside_peak`, `no_motif_in_peak`, `no_motif_outside_peak`. "In motif" = any motif hit at the configured cutoff (a TF group or other_motif) |
| 7 | `tf_group` | the SNP's TF group, `other_motif`, or `none` |
| 8 | `motif_id` | the assigned motif (matrix ID); empty if none |
| 9 | `delta` | motif score change ALT − REF of the assigned motif (0 unless the SNP is in a TF group) |
| 10–11 | `state_hidden`, `p_state_hidden` | the CRE's MAP hidden state in the main model (0 = null) and its probability |
| 12–13 | `label_encode`, `label_kosoy` | the CRE's label groups in the two comparison models (collapsed; raw labels are in the CRE table) |
| 14–19 | `beta_hidden`, `sd_beta_hidden`, `beta_encode`, `sd_beta_encode`, `beta_kosoy`, `sd_beta_kosoy` | **our model**: posterior mean and posterior SD of the joint effect; main model first, then the comparisons (correlation scale) |
| 20–22 | `beta_finemap`, `sd_beta_finemap`, `pip_finemap` | **standard fine-map without the TF prior** (SuSiE-RSS): posterior mean, posterior SD (correlation scale), PIP |
| 23 | `beta_marginal` | the input marginal caQTL on the same scale: z / √(n − 2 + z²), n = 93 |
| 24–26 | `p_local_hidden`, `p_local_encode`, `p_local_kosoy` | P(CRE under local genetic control) in each model |
| 27 | `caqtl_z` | the input marginal z (Kosoy microglia caQTL, ALT-oriented), for reference |
| 28 (last) | `kosoy_finemap_pp` | **benchmark only, a probability.** Kosoy's released fine-mapping PP when the SNP is in their 95% credible set for this peak, else NA (matched on rsID + allele pair → position). It cannot be put on the β scale: it comes from a different dataset (microglia + 4 macrophage cohorts, a meta-analysis), the meta sample size is unknown, and it holds only a probability (single-causal ABF), not an effect. Never a model input |

The column order is fixed and tested; `snp_peak_columns(models)` returns it. With other model names, the `beta_` / `sd_beta_` / `p_local_` columns follow the config's model order.

**Why one peak column plus a region string.** `peak_id` with a single `peak_region` string keeps the table at one row per SNP–peak, and the peak is still sortable and parsable. This is common in QTL tables. The CRE's chrom / start / end are in the CRE table.

## `cre_table.tsv.gz`: one row per CRE

`peak_id`, `chrom`, `start`, `end` (source coordinates, BED), `peak_region`, `centre`, `state_hidden`, `p_state_hidden` (main model), `J` (SNPs in the window), `openness`, `resid_sd`, `in_peak_share`, `n_motif_sites`, `label_encode_raw`, `label_encode`, `label_kosoy_raw`, `label_kosoy`, `distance_to_tss`, `p_local_<model>` … (model order), `split` (train or test).

## Held-out folds: one folder per fold (`--split ho_<chr>` or `--split heldout`)

The main run has no all-data fit: its tables come from the held-out fits. `run_models.R --steps outputs --split ho_<chr>` writes every table above for one fold to `<paths.table>/<run name>/ho_<chr>/`; `--split heldout` does every fold of `heldout.chrs` in turn. Without `--model`, the tables cover the models of `outputs.models` (main run: none, encode, kosoy, semisup6, hidden6) that have a finished fit on that fold; the others are left out with a message (main run: semisup6 only on chr22 and chr16; hidden6 nowhere). The SuSiE fit is split-independent, so one fit serves every fold.

## `<model>_vs_<label>_membership.tsv.gz` (+ `_summary.tsv`): label-seeded hidden states

Written for every hidden-state model whose states start from label groups (`states.starts[i].prior_labels`; in the main run `semisup6`: states P1–P5 seeded by the five ENCODE groups, P6 free), so `semisup6_vs_encode_membership.tsv.gz`.

- **Layperson.** semisup6 was told each region's ENCODE kind only as a hint. This file shows, region by region, whether it kept the group its kind pointed to or moved to another one.
- **Bioinformatician.** "State if local" = the most likely non-null state (argmax of p_state1..K), i.e. the group the CRE belongs to if it is under local control; "map state" also allows the null state. `membership` compares the state if local with the seed state of the CRE's label.

| Column | Meaning |
|---|---|
| `peak_id`, `chrom`, `split` | the CRE; train or test in this fold |
| `label_<source>`, `label_seed_state` | its label (e.g. ENCODE group) and the state that label seeded |
| `<init>_p_local` | P(local control) in the model the fit started from (`states.init_from`; e.g. `encode_p_local`) |
| `<model>_p_null`, `<model>_p_<state>` … | the fit's state probabilities |
| `<model>_p_local` | 1 − P(null) |
| `<model>_state_if_local`, `<model>_p_that_state_given_local` | most likely non-null state, and its probability given local control |
| `<model>_map_state` | most likely state including null |
| `membership` | `same as label`, `changed`, or `no seed state` (a label no state was seeded from) |

`_summary.tsv`: label × state-if-local counts (`n`) and row percentages (`row_pct`), for all CREs and for CREs with `<model>_p_local` ≥ 0.5.

## Hand-over SNP × peak file (`--steps handover`; `<paths.table>/<run name>/<outputs.handover.dir>/`)

One file for comparisons outside the pipeline (main run: `handover_wtc11/snp_peak_betas_main_run.tsv.gz`, for the WTC11 allelic-imbalance comparison). Needs the outputs step of every fold first.

- **Layperson.** One table with every DNA letter near every switch, and each model's estimate of its effect. For letters on the five test chromosomes, it also gives the estimate from the model that never saw that chromosome while learning.
- **Bioinformatician.** All columns come from the base fold's `snp_peak_table.tsv.gz` (`outputs.handover.base_split`; main run `ho_chr22`), minus that fold's hidden-state columns, plus `chrom`, `pos`, `ref`, `alt` (parsed from `snp_key`), `post_z_<main_model>` = β / SD, and `beta_<model>_heldout`, `sd_beta_<model>_heldout` for SNPs on a held-out chromosome, taken from the fold that held that chromosome out (NA elsewhere). Doubles are rounded to 6 significant digits. Settings: `outputs.handover` (`dir`, `file`, `base_split`, `main_model`, `strong_post_z` = 3, `strong_pip` = 0.5, `top_n` = 200).

**`delta`** (also in the SNP–peak table): the motif score of the ALT sequence minus that of the REF sequence, in bits (PWM log2 odds against background base frequencies; pseudocount 0.8 in the motif.v1 scan). Each allele's score is the best over every motif position covering the SNP, on both strands, for the matrix in `motif_id` (the best-matching matrix of the SNP's TF group). Positive: ALT matches the TF word better; negative: ALT breaks it. It is 0 when `tf_group` is `none` or `other_motif`. In the model it is the "how much" of the prior mean, mean(β) = θ[state, TF group] × δ; θ is learned, so δ alone does not give the direction of the effect.

Other files of the folder: `README.txt` (column notes and the fits used); `outside_motif_outside_peak_summary.tsv` (per `snp_type`: rows, SNPs with |post_z| ≥ 3, with SuSiE PIP ≥ 0.5 and ≥ 0.9, Σ|β|, and each type's share); `top_outside_motif_outside_peak.tsv` (the `top_n` `no_motif_outside_peak` rows, strong in both models first, then by SuSiE PIP; `both_strong` = |post_z| ≥ 3 and PIP ≥ 0.5).

## `heldout_results.tsv`: held-out chromosomes (`r/scripts/run_heldout.R`)

There is one fit per model × held-out chromosome. Each fit uses every other autosome for training and scores the held-out chromosome. The models are hidden (main), encode, kosoy and the one-state baseline `none`. The chromosomes come from `heldout.chrs` (default chr22, chr16, chr11, chr6, chr1, small to large); each becomes the split `ho_<chr>`. The older splits `primary` (chr8 + chr9) and `second` (chr3 + chr5 + chr11) are retired (2026-11-25): do not use them for new results; they remain in the config only so old fits can be re-read.

| Column | Meaning |
|---|---|
| `model`, `heldout_chr` | the model and the held-out chromosome |
| `n_cre`, `n_snp` | held-out CREs and their window SNPs |
| `loglik_z` | total held-out log-likelihood on the z scale (comparable across models and z scales) |
| `loglik_fit_scale`, `z_scale` | the same on the scale the model was fitted on (`correlation` by default; equal to `loglik_z` when `z_scale` = z) |
| `loglik_z_per_cre` | mean per held-out CRE |
| `diff_z_vs_none`, `diff_lo`, `diff_hi` | Σ over CREs of (model − none) on the z scale, with a 95% paired bootstrap interval over CREs (`heldout.B` = 1000) |
| `diff_per_cre_vs_none` | the mean per CRE |
| `loglik_tfgroup_z` | TF-group-restricted held-out metric, log p(z_tfgroup \| z_other) |
| `lead_agrees_top_z` | share of held-out CREs whose lead variant (largest \|posterior mean / SD\|) is the top-\|z\| variant (needs `heldout.posteriors: true`) |
| `engine`, `mode`, `iterations`, `converged`, `fit` | the fit used (best seed by training log-likelihood) |

## `variant_summary.xlsx` (+ `variant_summary/*.tsv`)

The first sheet, README, explains every sheet. The unit is one (SNP, peak) row of the SNP–peak table; `n_unique_snps` counts each SNP once.

| Sheet | Columns |
|---|---|
| `snp_type` | `item` (the 4 snp_types, plus `total_in_windows`, `dropped_undefined_ld` = window-variant rows removed by the LD safeguard, `window_half_bp`, `n_cres`), `n_rows`, `n_unique_snps`, `share_rows` |
| `tf_group` | in-motif variants by assigned TF group (`other_motif` = hit in no TF group): `tf_group`, `n_rows`, `n_unique_snps`, `n_cres`, `share_rows` |
| `tf` | in-motif variants by assigned motif: `motif_id`, `tf_name` (TF), `tf_group`, `n_rows`, `n_unique_snps` |
| `snp_type_by_label` | `label_source` (hidden = MAP state of the main model, encode, kosoy), `label`, `snp_type`, `n`, `share_within_label` |
| `tf_group_by_label` | `label_source`, `label`, `tf_group`, `n`, `share_within_label` |
| `abs_z_by_snp_type` | `abs_z_bin` (\|caqtl_z\|: [0,1) [1,2) [2,3) [3,5) [5,10) [10,∞)), `snp_type`, `n`, `share` |
| `chromosome` | `chrom`, `snp_type`, `n`, `share` |
| `distance_to_centre` | `dist_bin` (\|SNP − CRE centre\|, bp, up to the half-width), `snp_type`, `n`, `share` |

## `motif_summary.xlsx` (+ `motif_summary/*.tsv`)

"TF" = one motif matrix (`motif_id`, `tf_name`); "TF grouping" = `tf_group` from the motif → group map, which carries `motif_id`, `tf_name` and `tf_group`.

| Sheet | Columns |
|---|---|
| `tf_group` | `tf_group`, `n_matrices`, `tfs` (from the map), `n_snps_assigned` (window SNPs whose best motif is in the group), `n_cres_with_assigned_snp`, `n_snps_any_hit` (window SNPs with any hit of the group at the cutoff); with the scan adapter also `n_sites_in_peaks`, `n_sites_in_windows`, `n_cres_with_site_in_window` |
| `tf` | `motif_id`, `tf_name`, `tf_group`, [`panel`], `n_snps_any_hit`, `n_snps_assigned`, `n_cres_with_assigned_snp` |
| `tf_group_by_label` | `label_source`, `label`, `tf_group`, `n_snps`, `n_cres_with_hit`, `n_cres_label`, `share_of_label_snps`, `share_cres_with_hit`, `share_overall`, `enrichment` |
| `tf_by_label` | `label_source`, `label`, `motif_id`, `tf_name`, `tf_group`, `n_snps`, `share_within_label` |
| `hidden_state_tf_group` | the hidden model's rows of the effects table: `model`, `state`, `tf_group`, `n_snps_soft`, `w`, `sigma2_at_median_s`, `theta`, `theta_se_complete`, `theta_signif_complete` |

## Per-fit files (`<paths.fits>/<name>_<model>_<split>_seed<s>/`)

`summary.tsv`, `params.rds` (Python: `params.pkl`), `trace.tsv` (iteration, log-likelihood), `w.tsv` (state, class, w, n_train_variants, sigma2_at_median_s), `theta.tsv` (state, tf_group, theta), `gamma.tsv`, `prior_coef.tsv`, `scale_tier.tsv`, `test_loglik_per_cre.tsv.gz` (peak, loglik, loglik_z, loglik_tfgroup, n_tfgroup), `cre_states.tsv.gz`, `snp_posteriors.tsv.gz`, `config_used.yaml`, `config_resolved.yaml`.
