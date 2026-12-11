# hiddenCREdit

![The hiddenCREdit model: modules A–H](docs/figures/figure1-model-overview.jpg)

hiddenCREdit asks which common DNA variants change the openness of microglia regulatory regions (CREs), and through
which transcription factors (TFs). For each CRE it fine-maps caQTL z-scores with an RSS likelihood and a borrowed LD
panel, under a TF-informed prior: a variant that changes a TF motif may have a larger effect, in the direction the motif
change suggests.

The figure shows the parts of the pipeline: fixed inputs (**A**), the modules **B** motifs, **C** LD, **D** windows,
**F** CRE setting and **E** the EM model, the 5-fold evaluation (**G**), and the WTC11 microglia allelic-ATAC benchmark
(**H**, done outside the package from the hand-over file). The module table under [Detailed](#detailed) maps these letters
to the package's module numbers.

**Current version (1.0.1):**
- **motif.v1**: the TF vocabulary. 615 JASPAR 2026 / HOMER matrices of TFs expressed in microglia, in 324 TF groups.
  Two matrices share a group only if every pair in the group has alike words and the same DNA-binding-domain class.
- **model.v1**: the EM engine (`engine: gaussian_em`). A monotone ECM with equal effect budgets across CRE states, a
  shared non-TF weight, and an LD-consistency filter. The MHC is excluded.
- **The main run** (`config/run_main_models.yaml`) fits several CRE settings on one window file and compares them on
  five held-out chromosomes:
  - `none`: no CRE label, the baseline;
  - `encode` / `kosoy`: known CRE labels;
  - `semisup6`: label-seeded hidden states;
  - `hidden6`: label-free hidden states.

**Main-run status** (fits from commit 5beecca; `heldout_results.tsv` of 2026-12-02). Held-out log-likelihood difference
against `none`, with its 95% 5-Mb block-bootstrap interval; **bold** = the interval excludes 0:

| Model | chr22 | chr16 | chr11 | chr6 | chr1 |
|---|---|---|---|---|---|
| `encode` | +1.4 (−4.9, 7.6) | **−16.1** (−27.3, −5.1) | −5.3 (−24.5, 12.9) | −5.2 (−26.9, 18.2) | −7.6 (−29.3, 14.2) |
| `kosoy` | −1.8 (−6.7, 2.8) | −7.7 (−17.0, 2.0) | **−19.7** (−35.0, −5.8) | **−26.0** (−45.4, −6.8) | **−45.8** (−64.4, −27.5) |
| `semisup6` (seed 1) | +5.1 (−1.5, 12.5) | **−15.6** (−25.6, −4.6) | −16.8 (−33.0, 0.2) | −11.4 (−30.8, 10.0) | +13.2 (−9.2, 35.9) |
| `hidden6` (seed 1) | **+8.8** (3.5, 14.8) | not fitted | not fitted | not fitted | not fitted |

No labelled CRE grouping (`encode`, `kosoy`, `semisup6`) predicts held-out data clearly better than `none` on any fold
(semisup6 is ahead on chr22 and chr1, but within the interval).
`semisup6` still puts about two thirds of the CREs in its enhancer-seeded state on every fold. `hidden6` beats `none` on
chr22. That is one fold from a single random start without the start screen, so it needs the other folds before it
counts as a result.

## Install

One language is enough: the R and the Python versions each run the whole pipeline on their own, with the same configs
(`config/`) and the same outputs. The repository is private for now: installing from GitHub needs a GitHub token with
access to it (R: `auth_token =` or `GITHUB_PAT`; pip: a token in the URL or an SSH URL `git+ssh://git@github.com/...`).

| | Install | Needs | Optional |
|---|---|---|---|
| **R** | `remotes::install_github("hongdavid94/hiddenCREdit", subdir = "r")` | R ≥ 4.4, data.table, yaml | arrow (real inputs), susieR ≥ 0.14.2 (SuSiE engine), writexl (workbooks) |
| **Python** | `pip install "hiddenCREdit @ git+https://github.com/hongdavid94/hiddenCREdit#subdirectory=python"` | Python ≥ 3.10, numpy, scipy, pandas, pyarrow, openpyxl, pyyaml | `[rpy2]` (SuSiE via susieR), `[real]` (read Kosoy's .RDa), `[scan]` (motif scanner) |

R needs no Python (it starts from a motif hit table + motif → TF-group map); Python needs no R (SuSiE-RSS is pure Python).
The optional motif scan is Python only.

## Quickstart (simulated data)

```bash
# R
Rscript r/scripts/run_models.R  --config config/quickstart_simulated.yaml     # windows -> 3 models + SuSiE -> tables
Rscript r/scripts/run_heldout.R --config config/quickstart_simulated.yaml     # held-out chromosomes
# Python
hiddencredit-run-models  --config pkg:config/quickstart_simulated.yaml
hiddencredit-run-heldout --config pkg:config/quickstart_simulated.yaml
```
Results land in `output/quickstart/table/quickstart_sim/`.

## Outputs

- `effects_by_state_tfgroup.tsv`: how much, and in which direction, each TF group drives effects in each CRE state.
- `hidden_state_summary.tsv`: what each hidden state looks like (size, openness, top TF groups).
- `hidden_state_label_*.tsv`: how the hidden states line up with ENCODE and Kosoy labels.
- `snp_peak_table.tsv.gz`: one row per variant and CRE, with our effect, the plain fine-map and the input, on one scale.
- `cre_table.tsv.gz`: one row per CRE: coordinates, labels, hidden state, chance of a local genetic effect.
- `heldout_results.tsv`: how well each model predicts chromosomes it never saw.
- `semisup6_vs_encode_membership.tsv.gz`: which CREs the label-seeded hidden-state model moved out of their label's group.
- `handover_wtc11/snp_peak_betas_main_run.tsv.gz`: one SNP × CRE file with every model's effect, for comparisons outside the pipeline (WTC11).
- `variant_summary.xlsx`, `motif_summary.xlsx`: counts of variant types, TF groups and TFs.

---

## Detailed

![The pipeline in detail](docs/figures/pipeline_detailed.png)

| # | Figure | Module | What it does | Swap with | Default | Status |
|---|---|---|---|---|---|---|
| 1 | B | Motif → per-SNP data | each variant's TF group and motif-score change δ | `motif.method` (`hits_map` = any hit table + map), `motif.cutoff` | motif.v1 scan, FPR 1e-5 | done (scan outputs `*_motifv1.*`) |
| 2 | C | LD | the window's LD from a weighted 1000 Genomes mix; undefined LD dropped; LD-consistency filter | `ld.weights`, `ld.lambda`, `ld.option`, `ld.consistency_filter` | EUR ½ AMR ¼ AFR ¼, λ = 0.002 | chosen by null calibration |
| 3 | D | cis-caQTL windows | the tested variants within ± half-width of each CRE centre | `window.half_bp`, `variants.source` | ± 2 kb, every Kosoy-tested variant; MHC excluded (`window.exclude_regions`) | done |
| 4 | F | CRE setting | what a CRE "state" is | `models:`, `states.K`, `label_sources:` | none (baseline); encode, kosoy, semisup6, hidden6 | none / encode / kosoy / semisup6 fitted on all 5 held-out folds; hidden6 on chr22 only |
| 5 | E | Engine | the fine-mapping | `engine` | `gaussian_em` (model.v1) | fitted per held-out fold (the main run has no all-data fit); alternative `susie_rss` |
| 6 | G | Outputs | the tables above, held-out results, benchmarks | baselines, external datasets | all | written |
| — | H | WTC11 benchmark | compares the hand-over file with phased ATAC in WTC11 microglia | — | — | outside the package |
| — | — | Alternative pipeline | Kosoy fine-mapping + TF prior | — | — | planned ([docs/alternative_pipeline.md](docs/alternative_pipeline.md)) |

**Output files** (columns: [docs/outputs.md](docs/outputs.md)):
- `effects_by_state_tfgroup.tsv` → w, θ (with a complete-data SE, too narrow) per model × state × class;
- `hidden_state_summary.tsv`, `_label_enrichment.tsv`, `_label_confusion.tsv`, `_label_agreement.tsv` → hidden states vs labels (ARI, NMI);
- `snp_peak_table.tsv.gz` (+ README) → β and SD per model, SuSiE β/SD/PIP, marginal β, z, Kosoy PP (benchmark only);
- `cre_table.tsv.gz` → CRE coordinates, covariates, labels, p_local per model;
- `heldout_results.tsv` → held-out log-likelihood and paired bootstrap vs the one-state model;
- `<model>_vs_<label>_membership.tsv.gz` (+ summary) → per CRE, label-seeded hidden state vs the label's seed state;
- hand-over folder (`--steps handover`) → one SNP × peak file over all held-out folds, with `*_heldout` estimates (README inside);
- `variant_summary.xlsx`, `motif_summary.xlsx` (+ TSV copies) → count sheets with a README sheet;
- per fit (`<fits>/<run>_<model>_<split>_seed<s>/`) → `summary.tsv`, `w`, `theta`, `gamma`, `prior_coef`, `trace`, `scale_tier`, posteriors, `flags_large_effects.tsv`.
- with `ld.consistency_filter: true`, the window step also writes `windows_<id>_consistency.tsv` (every restored sign and removed variant); with `window.low_confidence_regions`, outputs carry `low_conf_region`.

**More:** [model](docs/model.md) · [modules and contracts](docs/modules.md) · [inputs](docs/inputs.md) ·
[running on real data and reproducing the main run](docs/running.md) · [tests](docs/testing.md) · [R vs Python match report](docs/cross_language.md) ·
[changes](docs/CHANGES.md) · [renaming the package](docs/renaming.md)

**Repository:** `r/` (R package) · `python/` (Python package) · `config/` (shared YAML, one source; build-time copies in
`r/inst/config` and `python/src/hiddencredit/config`, kept identical by `tools/sync_shared.{R,py}`) · `docs/` · `tests/cross/`.
No data, curated motif lists, fits or outputs are in this repository.

MIT License © 2026 David Hong. Data used by the project (not distributed): Kosoy et al. 2022 (Synapse syn26207321),
1000 Genomes, JASPAR, ENCODE cCREs.
