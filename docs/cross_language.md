# R and Python give the same results: the match report

The model was run twice, once with the R package (`r/`, the reference) and once with the Python package (`python/`), on
identical inputs and identical initial values, and every output table was compared. Run on the BU SCC on 2026-11-25
(R 4.5.2 with FlexiBLAS NETLIB, susieR 0.14.2; Python 3.12.4, numpy 2.x, scipy 1.18).

- **Layperson.** We gave the R and the Python program the same data and asked both to do the whole analysis. They
  produced the same files, with the same columns in the same order, and the same numbers up to the last few digits that
  computers round differently.
- **Bioinformatician.** Identical inputs come from one window file written once in a language-neutral format (17
  significant digits, exact round trip). Identical initial values come from a port of R's RNG (Mersenne-Twister with R's
  seeding, inversion `rnorm`, rejection `sample.int`). R's optimizers are ported statement by statement (`optim` BFGS =
  `vmmin`, `optimize` = Brent `fmin`, `uniroot` = `zeroin2`), and SuSiE-RSS is a statement-by-statement port of susieR
  0.14.2. What remains is the order of floating-point sums inside BLAS/LAPACK (R: reference BLAS; numpy: OpenBLAS).

## How it was run

`tests/cross/run_cross.sh <out_dir>` (qsub on the SCC; about 10 min on 1 core):
1. `gen_fixtures.R`: R simulates 300 CRE windows (seed 7, 3 TF groups, AR(1) LD) and writes them once to `windows/`
   (exchange format), plus a TF group → family map;
2. `run_r.R` and `run_py.py`: the full pipeline in each language on those windows: the three models
   (`hidden` K = 3 = main, `encode` with TFClass-family pooling of θ, `kosoy` with a prior-variance cap), seeds 1 and 3,
   the SuSiE-RSS `finemap` model, every module-6 table and workbook, and the held-out runner (hidden, encode, kosoy,
   none × chr2, chr3);
3. `compare.py`: every table of the R run against its Python twin;
4. `realformat_r.R` / `realformat_py.py`: the real-data code path (window build from PLINK genotypes, `.psam`, Kosoy-
   style parquet tables, an `.RDa` of residuals, the `hits_map` motif contract) on simulated inputs in the real formats;
5. `susie_backends.py`: pure-Python SuSiE vs the optional rpy2 backend (susieR itself).

`tests/cross/real_chr22.sh`: the same on the first 30 real chr22 windows (code path only; 3 EM iterations; outputs kept
under the ignored `output/dev/`, never committed).

Error measure: `|R − Py| / max(|R|, |Py|, 1e-6 × column max, 1e-12)`, a relative error with a floor for values at zero.

## Results

**Structure.** All 183 tables of the simulated run (156 per-fit tables of 19 fits, 26 module-6 tables and workbook
sheets, 2 workbooks) exist in both languages with the same columns in the same order, the same number of rows in the
same row order, and identical text in every string column. The two workbooks have the same sheets and columns. The only
string difference: the comma-separated list of SuSiE prior variances `V` (rounded to 4 digits) in 10 windows, for single
effects whose V is ~1e-7 to 1e-8 (a flat likelihood; the PIPs and credible sets of those windows agree).

**Key parameters, simulated run (300 windows, 15 iterations, 19 fits):**

| Quantity | max relative error | max absolute error |
|---|---|---|
| log-likelihood trace (every iteration of every fit) | 5.8e-10 | 2.6e-6 (on values ~ −10³) |
| held-out log-likelihood per CRE | 3.1e-8 | 5.0e-7 |
| w | 1.9e-7 | 2.0e-6 |
| θ | 5.6e-7 | 2.5e-9 |
| γ | 1.2e-6 | 9.1e-8 |
| state-prior coefficients | 2.1e-7 | 6.0e-8 |
| state probabilities | 3.7e-7 | 4.7e-8 |
| posterior mean of β | 3.3e-5 (values near 0) | 1.5e-8 |
| posterior SD of β | 2.7e-7 | 6.0e-9 |
| SuSiE PIP | 3.1e-8 | 3.7e-9 |
| SuSiE posterior mean | 4.2e-6 (values near 0) | 2.8e-9 |
| SuSiE posterior SD | 9.5e-7 | 7.7e-9 |
| module-6 tables (effects, hidden-state tables, SNP–peak, CRE, held-out, workbooks) | ≤ 2.4e-5 (differences of near-equal numbers) | ≤ 5e-7 |

**Real chr22 (30 windows, 247 variants; code path):** the window build is identical (SNPs, classes, in-peak and LD flags
identical; z, R, δ to 2.6e-15; CRE covariates to 2.2e-16). Fits (3 iterations): log-likelihood 3.5e-12, w 4.4e-9,
θ 1.6e-9, γ 2.0e-8, state probabilities 9.8e-10, β 4.7e-9, SuSiE ≤ 1.6e-8 (relative).

One string can differ on real data: the SuSiE `lead_snp` of a window where two variants are in perfect LD in the reference
panel and get the same PIP (to 1e-16); which one is "first" then depends on rounding (seen in 1 of 30 chr22 windows in one
of two runs).

**Real-format simulated inputs:** the window build from genotypes is identical in both languages (max difference
2.2e-16).

## Why not 1e-8 everywhere

The log-likelihoods, the objective both programs climb, agree to 1e-10 at every iteration, so the two programs take the
same path. Some parameters agree only to ~1e-6, for two reasons, both inherited from R:
1. **Inner optimizer tolerances.** The equal-total-variance M-step finds the shared budget T with `optimize(tol = 1e-6)`
   on log T and each state's weights with BFGS (`reltol = 1e-12`). Rounding differences of 1e-16 change where these stop
   within their tolerance, so w, γ and θ can differ by up to that tolerance; R itself would move by the same amount if its
   BLAS were swapped. The errors grow slowly with iterations (1e-8 after 3 iterations on real data, 1e-6 after 15).
2. **Values near zero.** Relative errors of near-zero posterior means and of differences between near-equal held-out
   log-likelihoods are large even when the absolute error is ~1e-8.

## Differences that are by design

- **Window files**: `windows_<id>.rds` (R) vs `windows_<id>.pkl` (Python); the hash in `<id>` differs (it hashes the
  config text). Use the exchange format to share windows between languages.
- **Fit parameters**: `params.rds` (R) vs `params.pkl` (Python); every table written from them is the same.
- **Simulator**: `simulate_window_file()` uses R's RNG in R and numpy's in Python, so one seed gives different simulated
  data in the two languages (porting R's `rpois` and weighted `sample` exactly was not worth it). Everything after the
  simulation, including random starts and bootstraps, uses R's RNG in both.
- **SuSiE warnings column** (`cre_states.tsv.gz` of SuSiE fits): free text of the warnings each program raised.
- **Not in Python**: `summarize_fits()` (the R tables 01–11 and the
  w heat maps), `susie.use_n: false`.
- **rpy2 backend** (optional): see the SuSiE section of `docs/testing.md`.

## 2026-11-25: the equal-budget fix of the w bounds (R session -53), ported to Python

**What was ported** (`python/src/hiddencredit/engine_em.py`, statement by statement from `r/R/engine_em.R`):
- `cm_w`, equal-total branch: a per-row active-set solve inside [w_min, w_max] (a class that leaves the bounds is fixed at the
  bound and the others are re-solved by softmax-BFGS with the remaining budget; `maxit = 500`, `reltol = 1e-14`); every row
  solve starts from the same eta0; T is searched by R's `optimize` (Brent) on
  [max(lt0 − 3, log Σ n·w_min), min(lt0 + 3, log Σ n·w_max)] with `tol = 1e-6`. The old post-clip + `project_w_bounded` step
  is gone (the function stays, unused);
- `states.shared_nontf_w` (one pooled w for the free non-TF classes, outside the budget; also in `init_par_v2`);
- `fit_state_prior(..., tied)` and `prior.tied_covariates`;
- label-seeded starts with `states.start_prior_strength` (the reference label favoured via intercept +s, other labels −s);
- the summary fields `tier_budget_ratio`, `tier_max_rho_openness`, `tier_max_rho_max_abs_z`, `tier_max_rho_local_h2` and
  the `WARNING: tier alarm` line.
Tests: `python/tests/test_hidden_states.py` mirrors `r/tests/testthat/test-hidden-states.R` (7 tests).

**Cross-language check** (`tests/cross/run_cross_fix.sh`, on a scratch copy of the repository with the shared configs synced;
outputs in the ignored `output/dev/cross_fix1`). New cases in `tests/cross/cross_config_fix.yaml`, all on the same 300
simulated windows: `bound` (hidden K = 3 with w_max = 5: 3 weights end at the bound), `shared` (shared non-TF w, tied
openness, θ / log-w ridges, σ² cap; 3 weights at w_max = 8), `seeded` (label-seeded starts incl. the reference label, tied
openness), `encode` (labels mode under w_max = 5, with the log-w ridge, so the bounded active-set solve runs with ρ > 0);
seeds 1 and 3 and the held-out runner on chr2.

| | max relative | max absolute |
|---|---|---|
| log-likelihood trace | 3.2e-11 | 1.3e-7 |
| held-out log-likelihood per CRE | 2.1e-8 | 1.2e-7 |
| w | 1.1e-7 | 1.0e-7 |
| θ | 5.1e-8 | 5.0e-10 |
| γ | 3.1e-7 | 7.7e-9 |
| state-prior coefficients (incl. tied rows) | 1.1e-6 | 1.4e-8 |
| state probabilities | 1.7e-7 | 3.1e-8 |
| posterior mean / SD of β | 2.0e-5 (near 0) / 1.3e-7 | 8.3e-9 / 3.2e-9 |

All 169 tables match in columns, order and strings; `tier_budget_ratio` = 1 in both languages for every fit; the same tier
alarms are printed (3 in each). One summary field differs beyond 1e-6: `tier_max_rho_openness` (≤ 4.5e-3 relative). It is
a Spearman correlation, a rank statistic: state probabilities that agree to 1e-8 can still swap the order of near-equal
values, which moves a rank correlation by ~1e-3. It is a diagnostic, not a model output.

**Reproducibility, including SuSiE.** The default cross config was run 3 times on the same inputs. Each language is
bit-for-bit deterministic (R rep 1 vs rep 2 and Python rep 1 vs rep 2: difference 0 in every table). R vs Python was the
same in all 3 runs: SuSiE PIP ≤ 3.7e-9, posterior mean ≤ 2.8e-9, SD ≤ 7.7e-9 (absolute); credible sets identical; EM as
above. The PIP difference of 0.049 seen once elsewhere did not reappear on these inputs. The largest PIP difference
(3.7e-9) was in SimPeak_0117, whose ten single effects all have small estimated prior variances (V = 2.3e-4 … 7.1e-6) and
no credible set. In 13 windows the printed `V` lists differ in the 4th digit, always for effects with V below ~1e-5 (as low
as 2.4e-8); their PIPs agree to ≤ 3.7e-9. A difference like 0.049 can arise from SuSiE's own null check (V is set to 0
when `loglik(0) >= loglik(V)`): for an effect whose likelihood gain is within rounding of 0, R and Python can land on
different sides, which switches that effect on or off and moves PIPs by that effect's weight. If it recurs, look in that
window's `V` column for an effect with V near 0 that is present in one language and absent in the other.
