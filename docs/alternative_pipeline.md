# Alternative pipeline (PLANNED, not implemented)

Deck slide 34. Status: design only. There is no code for it in this repository.

## Idea

- **Layperson.** Kosoy's team already published, for each strongly genetic switch, a short list of likely causal letters with a probability for each. Instead of redoing that from scratch with borrowed "travel together" information, start from their list and ask only one new question: does knowing the protein landing words sharpen the list?
- **Bioinformatician.** Kosoy's released caQTL fine-mapping is a single-causal approximate Bayes factor (ABF) on the microglia + macrophage meta-analysis z, with one fixed prior variance W = 5.70 on the z scale (log PP linear in z²/2, r² = 1 in every chr22 peak with ≥ 3 variants; `investigation/20261123_generate-finemapped-caQTL`). With one causal variant per CRE, LD cancels out: PP_j ∝ π_j · BF(z_j). So a TF prior can be added without any LD.

## Design

| Piece | Choice |
|---|---|
| Variants and z | Kosoy's meta-caQTL tests of each fine-mapped peak (10,179 peaks with valid PP); z = `Z_score_fixed` re-oriented to hg38 ALT |
| Bayes factor | BF_j = √(1/(1+W)) exp(z_j² W / (2(1+W))), W = 5.70 (Kosoy's value; or estimated) |
| Causal model | exactly one causal variant per CRE (no LD needed) |
| TF prior | π_j ∝ π(class_j, state_r): class = TF unit from a motif scan **rerun on the meta variants** (the current scan covers only variants within ±2 kb of a peak centre); state = the CRE label (Option 1) |
| Fitting | EM over all CREs: E-step PP_rj = π_j BF_j / Σ_k π_k BF_k; M-step π(class, state) = Σ PP / Σ (count), with a Dirichlet / ridge smoothing |
| Direction | not in the BF (unsigned); test afterwards: sign(z) vs sign(δ) among high-PP variants, per TF group |
| Output | per variant PP with and without the TF prior; per (class, state) enrichment π(class, state) / π(no motif) |
| Benchmark | module 6 as is: does the TF prior move the lead toward independent evidence (allelic imbalance, MPRA), compared with Kosoy's PP? |

## Why it is attractive, and its limits

- Attractive: no borrowed LD (the main source of failure in v1), Kosoy's meta z has much more power than the microglia-only z, and the model is small and fast.
- Limits: one causal variant per CRE; the meta z mixes microglia and macrophage cohorts; the meta sample size is unknown (so W cannot be put on a β scale); Kosoy's input variant set is not fully known (at least one chr22 peak lacks a stronger meta variant in the credible set).

## What would be needed to build it

1. Rerun module 1 on the meta-caQTL variants (positions via rsID + allele pair; the val01 rule).
2. A loader for the meta file and Kosoy's fine-mapping (`read_kosoy_finemap()` exists in `r/R/benchmark.R`).
3. A new engine, e.g. `register_module("engine", "abf_tf_prior", ...)`, on windows built from the meta tests (a new `variants` source, no LD: R = I).
