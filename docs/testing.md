<!-- Moved from the README on 2026-11-24. -->
# Tests

```bash
Rscript tools/sync_shared.R --check && R CMD build r && R CMD check --no-manual hiddenCREdit_*.tar.gz   # R
cd python && pytest                                                                                    # Python
bash tests/cross/run_cross.sh <out_dir>                                                                # R vs Python (needs both)
```
Only simulated data is used (generated at run time). The cross-language test and its results: `docs/cross_language.md`.

The tests simulate windows with known effects, an AR(1) LD matrix and 2, 3 or 7 TF groups. They check that:
- the EM recovers the strong TF group, its direction and the active CREs;
- SuSiE finds the causal variant;
- the LD safeguard drops undefined variants;
- the generic motif contract assigns TF groups correctly;
- label sources, CRE settings and engines swap through the config;
- the three-model run writes the module-6 tables with the documented columns, in the documented order;
- one half-width is used everywhere.

What a one-model simulated fit gives (400 windows, `states: none`, 2026-11-23): w[FAM_A] = 34 (truth 25), w[FAM_B] = 5.1 (truth 5), θ[FAM_A] = 0.039 (truth 0.06), θ[FAM_B] = −0.003 (truth 0), γ[openness] = 0.45 (truth 0.5). Lead variant = true causal variant in 66% of active windows for the EM, 62% for SuSiE-RSS and 60% for top |z|.

The refactor was checked against the source code: on the same inputs, the EM engine and the LD functions give identical numbers, and the real chr22 window build matches the source script exactly (`docs/CHANGES.md`).

## Results (2026-11-25)

- **R:** `R CMD check` Status OK; 308 tests pass, 1 skipped (the shared-config copy check, which needs the monorepo and is
  skipped inside the built tarball; it runs with `devtools::test()` in the repository and in the cross test).
- **Python:** `pytest` 14 tests pass (engines, three-model pipeline with 3 and 7 TF groups, held-out runner, fixes,
  exchange format, shared-config copies, R's RNG and optimizers, and the pipeline with **no R**: rpy2 blocked and no R on
  PATH).
- **One language at a time:** R runs the three-model pipeline, the held-out runner and the real-data window build
  (`hits_map` contract, PLINK genotypes) with no Python on PATH (`test-fixes-0.5.R`); Python runs end to end with rpy2
  unimportable and no R on PATH (`python/tests/test_no_r.py`).
- **R vs Python:** see `docs/cross_language.md`.

## SuSiE-RSS: pure Python vs susieR 0.14.2

`hiddencredit.susie.susie_rss` follows susieR 0.14.2 statement by statement (z adjustment for n, sufficient statistics,
standardization, IBSS with the prior variance of every single effect estimated by `optim(method = "Brent")` on log V in
[−30, 15] and the "no better than V = 0" check, ELBO convergence at 1e-3, credible sets with in_CS, dedup and purity from
cov2cor(XtX), PIPs, posterior mean and SD, `estimate_s_rss` null-mle). Agreement:
- with the R package's `susie_rss` engine (which calls susieR) on 300 simulated windows (L = 10, n = 93): PIP 3.7e-9,
  posterior mean 2.8e-9, posterior SD 7.7e-9 (max absolute differences); credible sets, their sizes and purities identical;
  `s_rss` (`estimate_s_rss`) to 2.3e-6 relative (Brent tolerance 1.5e-8 on [0, 1]);
- with the optional rpy2 backend (susieR called from Python) on 100 windows: PIP 3.3e-9, posterior mean 2.7e-9,
  posterior SD 2.6e-9; identical credible sets in 100 / 100.
