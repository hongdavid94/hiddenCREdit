<!-- Moved from the README on 2026-11-24; paths updated to the monorepo layout. -->
# Running on real data

1. Get the inputs (`docs/inputs.md`) and write a paths file from `config/paths_template.yaml`.
2. Use `config/run_main_models.yaml` (the main run: motif.v1 + model.v1, MHC excluded), or compose a config from the fragments in `config/modules/`.
3. Run the steps as batch jobs (`r/inst/scc/*.qsub` are examples for the BU SCC):

| Step | Script | What |
|---|---|---|
| 1 | `r/scripts/01_motif.R` | OPTIONAL pre-step: the motif scan is Python (`python -m hiddencredit.scanner.motif_scan`, `pip install hiddenCREdit[scan]`; hours, 8 cores). The R pipeline itself needs no Python: it starts from the scan outputs or from a hit table + motif → TF-group map (`motif.method: hits_map`) |
| 2 | `r/scripts/02_ld.R --step prepare,null,calibrate,summarize` (pure R; the null-test extraction is `ld_null_extract()`) | Choose the LD option (null far-peak calibration); genotypes via plink2 |
| 3–6 | `r/scripts/run_models.R --steps windows` · `--steps fit --model <m>` · `--steps outputs` | One window file; one fit per model of the config; the module-6 tables (`r/inst/scc/run_models.qsub`) |
| held-out | `r/scripts/run_heldout.R --steps fit --task <i>` (array, `r/inst/scc/run_heldout.qsub`), then `--steps outputs` | One fit per model (none, encode, kosoy, semisup6, hidden6) × held-out chromosome (chr22, chr16, chr11, chr6, chr1) → `heldout_results.tsv` |
| single fits | `r/scripts/03_windows.R`, `r/scripts/04_cre.R`, `05_fit.R` (`--tasks <task file>`), `05b_summarize.R`, `06_benchmark.R` | One config at a time, the held-out comparisons and the baselines |

**Expected compute** (measured on the main run, 8 cores, one held-out fold): a `none` fit 1.8–2.3 h; a label fit (encode, kosoy) 3.4–4.6 h; a hidden-state fit (semisup6, K = 6) about 28 h. The 5-fold held-out comparison of none / encode / kosoy is 15 fits, about 50 wall-clock hours if run one after another.

Every fit folder keeps `config_used.yaml` and `config_resolved.yaml`, so each result records how it was made.

## The same in Python

Every step above has a Python twin with the same configs and outputs (`hiddencredit-run-models`, `hiddencredit-run-heldout`;
`hiddencredit.build_windows`, `hiddencredit.run_fit`). Reading Kosoy's residualized ATAC `.RDa` needs `pip install hiddenCREdit[real]`
(pyreadr; no R). Window files are `windows_<id>.pkl` in Python and `windows_<id>.rds` in R; both can be exchanged through the
language-neutral folder format (`write_window_exchange()` / `read_window_exchange()`, `variants.source: exchange`).
Not available in Python: `summarize_fits()` (the R tables 01–11) and the per-state size measures (`state_sizes.tsv`).

## Status and caveats

- The TF groups are motif.v1 (324 groups). Most groups behave like SNPs in no motif; whether to merge or split groups is an open question. The model's classes are whatever the map gives.
- The Kosoy labels are positions relative to genes (ChIPseeker), not functional states.
- Borrowed LD is never the donors' LD. Even the best mixture leaves a heavy null tail (2.6% of null vectors at p < 0.001). The LD-consistency filter (`ld.consistency_filter: true`, with `ld.consistency_r_tight` / `_gap` / `_restore_flip`) restores or removes the few variants whose z contradicts a near-copy in the borrowed LD (on in `config/run_main_models.yaml`). `window.exclude_regions` drops whole regions from training and testing (the MHC in the main run); `window.low_confidence_regions` only marks them in the outputs.
- External validation datasets are not bundled; `register_external_dataset()` is the hook.
- No data, fits or outputs are in this repository.
