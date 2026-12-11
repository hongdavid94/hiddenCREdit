# Changes

2026-12-06 notation: hidden CRE state Z_r renamed H_r (docs and comments only)

2026-12-10 docs only (no code change; every main-run fit was made with 1.0.1, commit 5beecca):
- README: the model-overview figure with modules A–H (`docs/figures/figure1-model-overview.jpg`) replaces
  `pipeline_overview.png`; the module table maps figure letters to module numbers; version 1.0.1; the held-out results
  of the main run (semisup6 now on all five folds, hidden6 on chr22); install lines name `hongdavid94/hiddenCREdit`.
- docs/running.md: what the main run on disk contains and how its second launch was made.
- README: the outdated detailed pipeline diagram is removed; the old figures (`pipeline_overview.*`, `pipeline_detailed.*`)
  are deleted from `docs/figures/`.
- docs/model.md: held-out status updated; "hide two chromosomes" corrected to the five single-chromosome folds.

## 1.0.1 (2026-11-30): every output from the pipeline itself

- **Held-out folds as output splits.** `run_models.R --steps outputs --split ho_<chr>` writes the tables of one fold to
  `<run>/ho_<chr>/`; `--split heldout` runs every fold of `heldout.chrs`. Without `--model`, the outputs step uses the
  models of the new `outputs.models` that have a finished fit (before: every config model, and it stopped on a missing fit).
  The SuSiE fit is split-independent; a fit of any split is used when the fold has none.
- **Membership tables** (`membership_tables()`): `<model>_vs_<label>_membership.tsv.gz` and `_summary.tsv` for every
  label-seeded hidden-state model (main run: `semisup6_vs_encode_membership*`). Replaces the ad-hoc script used on
  2026-11-30 (its state P6 was called `P6_free`; the tables now use the fit's own name `P6_random`).
- **Hand-over step** (`--steps handover`, `write_handover()`, settings `outputs.handover`): one SNP × peak file over all
  folds with `*_heldout` columns, a README (including what `delta` is), the per-SNP-type summary and the top SNPs outside
  every motif and outside the peak. Main run: `handover_wtc11/snp_peak_betas_main_run.tsv.gz`. Differences from the
  ad-hoc file of 2026-11-30: `sd_beta_<model>_heldout` for every model (was none only), `*_heldout` also for semisup6.
- **One launcher** `r/inst/scc/run_main.sh` (windows → fits → SuSiE → fold tables → held-out results → hand-over;
  `DRY=1` prints the jobs); `r/inst/scc/run_models.qsub` takes `SPLIT` and `MODELS`. docs/running.md, "Reproduce the main run".
- Python twin of all of the above (`hiddencredit-run-models --steps outputs,handover --split heldout`); tests in
  `test-heldout-summaries.R` and `test_pipeline_outputs.py`.

## 1.0.0 (2026-11-30): motif.v1 + model.v1; one run configuration

The development versions (0.3.0–0.5.0, engine states E1–E7, motif lists v1–v5, run configurations v4–v5f) are
collapsed into one version. What was tried, what failed and why, is recorded outside the repository in
`project_mini/project-description/20261130_log_what-we-tried.md` (David's project folder); the code as it was before this
clean-up is archived in `project_mini/backup/20261130_pre-cleanup/`.

**Names.**
- **motif.v1** (was motif list v5): 615 matrices in 324 TF groups; module file `config/modules/motif/motif_v1_fpr1e5.yaml`
  (`motif.list: motifv1`, scan files `*_motifv1.*`).
- **model.v1** (was engine state E7): engine `gaussian_em`, file `r/R/engine_em.R` (was `engine_em_v2.R`) and
  `python/src/hiddencredit/engine_em.py`.
- **The main run** `config/run_main_models.yaml` (`name: main_models`; was `run_v5f_models.yaml`).

**What model.v1 contains** (each added during 0.5.0 development, with regression tests):
- Gaussian ECM on the RSS likelihood, correlation scale, borrowed LD mixture EUR ½ / AMR ¼ / AFR ¼, λ = 0.002.
- Multi-state models: exact equal TF budgets across states with w bounds inside the solve (active set); a shared
  non-TF weight; openness and log J tied across non-null states in the state prior; ridge shrinkage of θ and log w;
  TFClass-family pooling of θ (`states.theta_family_sd`, `states.theta_family_map`).
- Monotone (safeguarded) ECM (`fit.monotone_eta`, `fit.max_backtracks`), patience stopping (`fit.patience`,
  `fit.patience_tol`); the shared-budget search never ends worse than the current budget; start from a fitted model
  (`states.init_from`).
- Data rules: the LD-consistency filter (`ld.consistency_filter`), region exclusion (`window.exclude_regions`; the MHC in
  the main run), region marking (`window.low_confidence_regions`).
- Per-state size measures (`state_sizes.tsv`, `state_*` columns of `summary.tsv`, WARNING line) and the tier alarm.

**Removed.**
- The legacy v1 engine (`v1_programs`, `engine_v1.R` / `engine_v1.py`, `r/scripts/legacy_v1/`, `config/legacy_v1/`) and
  the inputs that served only it: `ld.option: AMR_model`, `variants.source: model_v1`, `paths.amr_model_windows`.
- Motif modules for lists v1, v3, v4 and v5 (`jaspar_v*_fpr*.yaml`); `docs/motif_list_v4.md`.
- Run configurations other than the main run (`run_v4` … `run_v5f-lambda0.2`, `run_three_models`, `run_placeholder`,
  `pipeline_example`, `scc_example`, `config/runs/`, `config/tasks/`) and the CRE modules only they used (`labels5*`,
  `programs4/6/8`); the LD module with λ = 0.01.

**Renamed.** `paths.model_v1_snps` → `paths.legacy_model_snps` (the original model's SNP set, still used by the module-2
LD calibration); `paths.homer_motif_dir` → `paths.homer_known_motifs` (HOMER's `known.motifs` file).

**Scanner.** The package scanner reads the motif.v1 list format (JASPAR 2026 + HOMER known motifs; default
`--jaspar-release JASPAR2026`, new `--homer-known`) and the placeholder "fixed" format; the v2/v3 "grouped" format was
removed. Steps 2–5 are unchanged and identical to `investigation/20261123_motif-scan/script/01_motif_scan.py`.

## Source of each file (the 2026-11-23 refactor from the investigation scripts)

| Package file | Source (David's project folder) | Kind of copy |
|---|---|---|
| `R/engine_em.R` (was `engine_em_v2.R`) | `investigation/20261123_train-model/R/em_functions_v2.R` (+ the fit part of `script/02_fit.R`) | Verbatim except: `build_design` moved to `module_cre.R`; label groups are a parameter (`spec$label_groups`); `library()` calls removed |
| `R/module_ld.R` | `investigation/20261123_train-model/R/ld_mixture.R` (verbatim); `investigation/20261123_find_LD/script/01_prepare.R`, `04_calibrate.R`, `05_summarize.R` (as functions) | Loops and formulas unchanged; `dll_vs_AMR` renamed `dll_vs_ref` |
| `R/module_windows.R` | `investigation/20261123_train-model/script/01_build_windows.R` | Split into functions; paths from the config |
| `R/module_cre.R` | `01_build_windows.R` (CRE table), `em_functions_v2.R` (`build_design`), `config_v2.R` (state checks) | Label map behind a registry (`encode5`) |
| `R/config.R` | `investigation/20261123_train-model/R/config_v2.R` | Same defaults and checks; `paths:` section and `include:` added; engine names `gaussian` → `gaussian_em`, `susie` → `susie_rss` (old names accepted) |
| `R/run_pipeline.R` | `script/02_fit.R`, `script/03_summarize.R` | Same checks, split, smoke subset, tables 01–11 and heat maps; engine chosen from the registry |
| `R/engine_susie.R` | `investigation/20261123_generate-finemapped-caQTL/script/03_finemap.R` (susie_rss call, error capture) | **New engine** around the source call; per CRE window instead of per Kosoy fine-mapped peak |
| `R/benchmark.R` | `generate-finemapped-caQTL/script/04_compare.R` (metrics), `train-model/script/03_summarize.R` (bootstrap), `20261122_validation_common` (baselines) | Metrics as functions; baselines and external hook new |
| `inst/python/motif_scan.py` | `investigation/20261123_motif-scan/script/01_motif_scan.py` | Paths and switches as arguments; list format detected from columns; grouped-list rows without a panel are skipped |
| `inst/python/pwm_tools.py` | `investigation/20261104_project8/feasibility/p8/seqs.py`, `motifs.py` | Verbatim subset (`encode`, `pwm_log2`, `info_content`, `tables`, `score`) |
| `inst/python/null_extract.py` | `investigation/20261123_find_LD/script/03_null_extract.py` | Paths as arguments |
| `R/module_motif.R` | `20261123_motif-scan/script/00_tf_expression.R`, `02_cutoff_signal.R` | As functions |

## Checks that the refactor changed nothing

Run on a compute node on 2026-11-23 (script kept out of the repository, under the ignored `output/dev/`):
- **EM v2:** package vs `em_functions_v2.R` on 300 simulated windows, modes labels / programs (K = 3) / none, seeds 1–2, 12 iterations: maximum absolute difference in the trace, w, θ, γ and prior coefficients = **0**; held-out log-likelihoods per CRE identical.
- **LD:** `ld_full` identical to `ld_mixture.R::ld_full` for two weight sets.
- **Windows on real data (chr22):** the source `01_build_windows.R` (run from a private re-rooted copy) and `build_windows()` built the **same 1,891 windows** (19,267 variant rows; z, R, classes, δ, in-peak flags, ld_ok and the CRE table identical) with the chosen LD (EUR ½ / AMR ¼ / AFR ¼, λ = 0.002) and the motif smoke files.
- **Configs:** the bundled run configs resolve to the same settings as the train-model configs (with the LD choice filled).
- **Re-run after the 0.3.0 renames (2026-11-24):** all of the above are still exact (EM, ld_full: difference 0; chr22 windows, CRE table, classes and TF groups identical).
- **Generic motif contract on real data (chr22):** `scan_to_hits_map()` + `hits_map` give the same class as the scan adapter for 16,391 of 16,487 SNPs (99.42%); deltas agree to the scan's 0.001 rounding. All 96 differences are SNPs with a hit within 0.001 of the cutoff: `variant_hits_1e4` stores margins rounded to 3 decimals, so a margin of −0.0004 reads as 0 (a hit). `motif_scan.py --matrix-hits` writes unrounded hit flags and avoids this.

## Where the sources disagree (the newest, 20261123_*, version is used)

1. **LD choice.** `20261123_train-model/config/ld_choice.yaml` is still `FILL_ME`, while `20261123_find_LD/README.md` reports the full-run choice (EUR50_AMR25_AFR25, λ = 0.002) and `generate-finemapped-caQTL` already uses it. The package fills it in (`modules/ld/mix_EUR50_AMR25_AFR25_lam0.002.yaml`).
2. **Programs: supervised or not.** The train-model README configs table says the programs configs use a "semi-supervised prior", but the YAMLs set `prior.include_labels: false` and the README's "Changes 2026-11-23" says unsupervised. The YAML (unsupervised) is used.
3. **Labels: equal total variance.** The README's "What is NOT done" says equal total variance for labels is "not the default", but `config_labels_*.yaml` set it to true (README "Changes"). The configs are used; the smoke-labels config (false) is not.
4. **Variant set.** The train-model README describes the v1 set (MAF ≥ 1% in AMR) in one section and `kosoy_all` (default) in another. The code default `kosoy_all` is used.
5. **Kosoy's fine-mapping.** `20261122_validation_common/README.md` calls it "in-sample LD"; next-steps §1.8 and `generate-finemapped-caQTL` show it is a single-causal ABF on the meta z with no LD (W = 5.70). The latter is used in the docs and the `abf` baseline.
6. **Class rule.** v1 assigned the modeled family with the largest margin at 1e-5; the motif-scan v2 code assigns the passing panel-A unit with the smallest empirical p. Next-steps §1.1 still says "best modeled family wins" (by margin). The code (smallest p) is used.
7. **Top-5 table columns.** Next-steps §1.1 names columns `family`, `assigned_class_1e5`, `assigned_class_1e4`; the scan writes `unit` and one `assigned_class` per file (one file per cutoff). The scan's columns are documented.
8. **LD calibration vs model variants.** The calibration scored variants with MAF ≥ 1% in each of EUR, AMR and AFR (`each_panel`), while the model windows use `keep_all` (mixture MAF). λ = 0.002 was therefore chosen on a slightly different variant set than the model uses.
9. **R library path.** Every source script prepends `/projectnb/paxlab/.../env_R_4.5.2` (the HyperCom project's library) to `.libPaths()`, and v1 scripts use `PATH_MODEL` through the `challenge-project` symlink in that project. The generate-finemapped README says susieR lives in the cepinet library. The package hard-codes no library; the SCC examples use the cepinet library.
10. **Motif list in use.** The motif-scan README says v2/v3 are "not yet scanned", but `01_motif_scan.py` already has a v3 branch (HOMER loader, `SITES=0`), and `variant_class_v3.parquet` was written on 2026-11-23 (no `peak_unit_counts_v3`). Module 3 needs `peak_unit_counts` for the `log1p_sites_panelA` covariate, so v3 windows cannot be built until sites are counted or the covariate is dropped from the config.

## New in the package (not in the sources)

- Module registry and `include:` configs; `paths:` section (no hard-coded paths).
- Engine `susie_rss` on module-3 windows; optional class prior weights (`susie.prior_weights`, untested).
- Variant source `simulated` and `simulate_window_file()`; tests.
- Benchmark baselines as functions, `run_benchmark()`, external-dataset registry and `harmonize_alleles()`.
- `variants.chromosomes` and `variants.max_peaks` (code checks only).
