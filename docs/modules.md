# The six modules: contracts, defaults, and how to add an implementation

Every module is chosen by name in the config. Built-in implementations are registered when the package loads. To add one, call `register_module(kind, name, impl)` (or `register_label_source()` / `register_external_dataset()`) before running, then use `name` in the config. `list_modules()` shows what is registered.

- **Layperson.** The pipeline is a row of boxes. Each box has a fixed shape for what goes in and what comes out. You can replace a box, as long as the new one takes and gives the same shapes.
- **Bioinformatician.** Each module kind has a small function contract and a file contract. Implementations are lists of functions in a registry keyed by name.

Conventions everywhere:
- hg38. Variant id `snp_key` = `chrom:pos:REF:ALT`. Every z, β and δ is for the **ALT** allele.
- CRE id = Kosoy PeakID. Peak coordinates are BED (0-based start), see `docs/outputs.md`.
- **"TF group" (`tf_group`), never "family".** A TF group is whatever the motif → group map says. TFClass families are a separate, biological classification.

| # | Module | Default | Alternatives (config) |
|---|---|---|---|
| 1 | Motif → per-SNP data | `motif.method: jaspar_scan` (adapter for the 20261123 scan; motif.v1, `config/modules/motif/motif_v1_fpr1e5.yaml`; FPR 1e-5) | `hits_map` (any hit table + motif→group map); cutoff 1e-4 |
| 2 | LD → best LD | mixture EUR ½ + AMR ¼ + AFR ¼, λ = 0.002 | other weights / panels / λ; `ALL`; your own `ld` implementation |
| 3 | cis-caQTL windows | ±2 kb of the CRE centre (`window.half_bp: 2000`), every Kosoy-tested variant | `variants.source: exchange` (a window folder); any half-width |
| 4 | CRE setting | baseline `none`; `encode`, `kosoy` (labels mode); `semisup6`, `hidden6` (K = 6 hidden states) | any K; any comparison label source (table + collapse map) |
| 5 | Model engine | `gaussian_em` (model.v1) | `susie_rss` |
| 6 | Benchmark-friendly outputs | effects table, hidden-state interpretation, SNP–peak table (`docs/outputs.md`) | baselines and external-dataset hook |

---

## 1. Motif → per-SNP data

Nothing about the motifs is fixed: which matrices are scanned, and how motifs are grouped into TF groups, are inputs. The number of TF groups is whatever the map gives.

**Contract of a motif implementation** (registry kind `motif`), at the cutoff `motif.cutoff`:

| Function | Returns |
|---|---|
| `tf_groups(cfg)` | every TF group the implementation can assign |
| `snp_table(cfg)` | data.table(`snp_key`, `mclass`, `mdelta`, `motif_id`): `mclass` = a TF group, `other_motif` (a hit that maps to no TF group) or `no_motif`; `mdelta` = ALT − REF score of the assigned motif |
| `peak_sites(cfg, groups)` | data.table(`peak_id`, `n`): motif sites of those TF groups in each peak body, or NULL (then the covariate `log1p_motif_sites` cannot be used) |
| `controls(cfg)`, `control_hits(cfg)` | optional negative-control groups |
| `run(cfg, dry_run)` | optional: make the inputs (e.g. run a scan) |

**`hits_map` (generic).** Two input tables:

| Table (config path) | Columns |
|---|---|
| `paths.motif_hits` (TSV or parquet) | `snp_key`, `motif_id`, `delta`, and `p` (or `p_ref`/`p_alt`) and/or `score` (or `s_ref`/`s_alt`); optional `allele`, `hit_1e5`, `hit_1e4` |
| `paths.motif_group_map` | `motif_id`, `tf_group` (any names, any number; a motif absent from the map, or with an empty `tf_group`, counts as `other_motif`) |
| `paths.motif_peak_sites` (optional) | `peak_id`, `tf_group`, `n` |

Rule: keep the hits at the cutoff (`hit_<cutoff>` if the column exists). The SNP takes the TF group of its best mapped hit, by smallest p (ties broken by TF-group name, as the scan's own argmin does; without p, by largest score). If the SNP has hits but none maps → `other_motif`. If it has no hit → `no_motif`.

**`jaspar_scan` (adapter).** Reads the outputs of `python/src/hiddencredit/scanner/motif_scan.py` (optional Python pre-step) (= `20261123_motif-scan/script/01_motif_scan.py`) unchanged: `variant_class`, `matrices`, `peak_unit_counts`. Each class of the motif list is one TF group; `motif.groups` can collapse groups. Two ways to move to the generic contract:
- `scan_to_hits_map(cfg)` writes the generic hit table and map from the scan's per-(SNP, class) best-matrix hits. On chr22 it reproduces the adapter's classes (see `CHANGES.md`).
- `motif_scan.py --matrix-hits` (config `motif.scan.matrix_hits: true`) writes one row per (SNP, matrix) hit. Matrices can then be regrouped freely with any map.

Module 3 turns the per-SNP table into window classes: a modeled TF group → itself; `other_motif` or an unmodeled group → `other_motif`; `no_motif` → `peak_nomotif` or `flank_nomotif` by position.

**Adding a motif source:** write the two tables and use `hits_map`, or register a new `motif` implementation with the functions above.

## 2. LD → best LD

| | |
|---|---|
| Registry kind | `ld`: `window_ld(J, g_ok, G, panels, wts, maf_min)` → list(`R` J × J unshrunk, `ld_ok`, `defined`) |
| Default | `ld.option: mixture`, `ld.weights: {EUR: 0.5, AMR: 0.25, AFR: 0.25}`, `ld.lambda: 0.002`, `maf_rule: keep_all` |
| Formula | `cov = Σ_p w_p [C_p + (μ_p − μ̄)(μ_p − μ̄)′]`, `R = cov2cor(cov)`, `R_λ = (1 − λ)R + λI` |
| Safeguard | undefined LD (absent from the panel, or monomorphic in the mix) → variant dropped; rare in the mix → identity row/column; every window must pass `validate_window()` |
| Choosing | `r/scripts/02_ld.R` (null far-peak calibration; null Gaussian log-likelihood per vector, inflation, tails, 5-Mb block bootstrap). Result: EUR50_AMR25_AFR25 at λ = 0.002, +1.70 per vector over pure AMR |

**Swapping:** change `ld.weights` (any panels named in the `.psam` superpopulations EUR / AMR / AFR) or `ld.lambda` in `config/modules/ld/*.yaml`. Or register an `ld` implementation (e.g. in-sample LD) and set `ld.option` to its name; mark variants `defined = FALSE` when their LD cannot be computed.

## 3. cis-caQTL windows

| | |
|---|---|
| Registry kind | `variants`: `load(cfg, cres, lg)` → data.table(peak, chrom, pos, ref, alt, snp_key, offset_bp, z_alt[, class_v1]) |
| Default | `variants.source: kosoy_all` (every Kosoy-tested variant), `window.half_bp: 2000` |
| Output | the window file `<paths.work>/windows_<id>.rds`: `wins` (per CRE: peak, chrom, snp, pos, z, R, cls, delta, in_peak, offset, ld_ok), `cre` (one row per CRE), `classes`, `tf_groups`, `settings` |

**One half-width everywhere.** `window.half_bp` sets the windows, the motif scan's peak window (`--window`), the simulated windows and the SNP–peak table. There is no other window constant. If the variant input covers less than the half-width (the current `caqtl_tests_window.parquet` stops at ±2 kb), the build warns.

## 4. CRE setting

The main run (`config/run_main_models.yaml`, `r/scripts/run_models.R` and `run_heldout.R`) fits these CRE settings side by side on one window file and compares each with the baseline `none` on held-out chromosomes:

| Model | Role | Mode | Label | Groups |
|---|---|---|---|---|
| `none` | baseline | none | no label | one non-null state |
| `hidden6` | hidden states | programs (hidden, unsupervised) | **no label anywhere** (not a state, not a scale or prior covariate; a config guard stops otherwise unless `states.semi_supervised: true`). Labels only interpret the states afterwards (module 6) | K = 6 hidden states (configurable) |
| `semisup6` | hidden states, label-seeded | programs (semi-supervised) | ENCODE labels seed states 1–5 and hint membership; starts from the encode fit | K = 6 |
| `encode` | known labels | labels (observed, supervised) | ENCODE cCRE class with the largest overlap | Promoter (PLS, CA-H3K4me3), Enhancer (pELS, dELS), CTCF_bound (CA-CTCF), Other_open (CA, CA-TF, TF), Unlabeled |
| `kosoy` | known labels | labels (observed, supervised) | Kosoy `annotationSimple` (`PeakInfoDetailed_210832_OCRs.csv`; ChIPseeker) | Promoter (Promoter ≤ 3 kb + 5′ UTR), Intron, Other_genic (Exon, 3′ UTR, Downstream), Distal_intergenic |

- The Kosoy labels are **positions relative to genes, not functional states**. A distal-intergenic CRE can be an enhancer or a CTCF site.
- Counts in Kosoy's file (all 210,832 peaks): Distal Intergenic 87,042; Intron 72,276; Promoter 44,676; Exon 3,233; 3′ UTR 1,780; Downstream 1,597; 5′ UTR 228.
- In both label models, labels differ only in TF composition (equal total variance). Overall size goes through the scale s_CRE, which includes the label. Ridge shrinkage: θ SD 0.05, log w SD 0.5.
- **Reference group of a label one-hot.** The scale and prior design matrices have an intercept, so a full one-hot of the labels would be collinear with it: one group is left out and every label coefficient (γ, prior coefficient) is a contrast with it. By default (`ref: auto`, every label source) the reference is the **largest group** among the CREs being fitted; `label_sources.<name>.ref` can name another. The choice changes only how γ is read, not the fitted model: exactly so without ridge (tested: same log-likelihood), and up to the small ridge (1e-3, which shrinks contrasts toward the reference) otherwise. `summary.tsv` records it as `label_reference`.
- States must never be effect-size tiers.

**Label sources are pluggable.** A label source is a CRE → raw-label table plus a collapse map (config `label_sources:`):

```yaml
label_sources:
  kosoy:
    table: kosoy_peakinfo        # "cres" (the CRE table) | a paths key | a file (csv / tsv / parquet)
    id_column: PeakID
    column: annotationSimple
    collapse: {Promoter: Promoter, "5' UTR": Promoter, Intron: Intron, Exon: Other_genic, "3' UTR": Other_genic,
               Downstream: Other_genic, Distal Intergenic: Distal_intergenic}
    groups: [Promoter, Intron, Other_genic, Distal_intergenic]   # order = parameter rows
    ref: auto                    # reference group of the label one-hot: auto = the largest group (or name one)
    unmapped: error              # group for raw labels missing from collapse, or "error"
    missing: Distal_intergenic   # group for CREs absent from the table
```

To add a label set (cEpiNets modules, co-accessibility clusters, distance-to-TSS bins…), add an entry and a model:

```yaml
models:
  cepinets: {include: [pkg:config/modules/cre/labels_encode.yaml], states: {label_source: cepinets}}
```

The label is computed at fit time, so a new label source needs no new window file. In R: `register_label_source(name, spec, paths)`.

## 5. Model engine

| | |
|---|---|
| Registry kind | `engine`: `run(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke)` → list(summary, params, tables, test_loglik, cre_states, snp_posteriors) |
| Default | `gaussian_em` (model.v1): β_j ~ N(θ[state, tf_group] δ_j, s_CRE · w[state, class]), log s_CRE = γ′x, z ~ N(√n R β, R), n = 93, correlation scale, ridge θ SD 0.05 / log w SD 0.5 (labels) |
| Alternatives | `susie_rss` (SuSiE-RSS per window: L = 10, n = 93, `estimate_s_rss`; no TF prior unless `susie.prior_weights`) |

`run_fit()` writes the engine's outputs to `<paths.fits>/<name>_<split>_seed<s>/`. The module-6 tables are built for `gaussian_em` fits; the other engines contribute β and p_local to the SNP–peak table when they write `snp_posteriors` and `cre_states`.

## 6. Benchmark-friendly outputs

Written by `write_model_outputs()` (step `outputs` of `run_models`). The data dictionary is in `docs/outputs.md`:
- (a) `effects_by_state_tfgroup.tsv`;
- (b) the hidden-state summary, label enrichment, confusion matrices, and ARI / NMI;
- (c) `snp_peak_table.tsv.gz`;
- plus `cre_table.tsv.gz`;
- held-out chromosomes (`run_heldout()`, `heldout_results.tsv`): one fit per model × chromosome in `heldout.chrs` (default chr22, chr16, chr11, chr6, chr1) plus the one-state baseline `none`;
- count workbooks `variant_summary.xlsx` and `motif_summary.xlsx` (with TSV copies), built by `write_count_summaries()`.

Benchmark functions (`r/R/benchmark.R`):
- baselines: top |z|, top |z| inside the peak, Kosoy-style ABF (W = 5.70), SuSiE-RSS without TF prior;
- metrics: top-variant agreement with ties, rank of the reference top, credible sets, Jaccard, PIP vs PP, held-out log-likelihood difference with a 5-Mb block bootstrap;
- `run_benchmark()`;
- an external-dataset hook: `register_external_dataset(name, loader)` plus `harmonize_alleles()`. Planned datasets: Alasoo, ADASTRA / UDACHA, MiGA, WTC11 allele-specific ATAC. No data is bundled.

An external table has `snp_key` (or chrom / pos / ref / alt), a signed `effect` of `effect_allele`, and optional `p`, `lead` and `peak`. `harmonize_alleles()` flips the effect to the hg38 ALT allele and drops A/T and C/G variants.
