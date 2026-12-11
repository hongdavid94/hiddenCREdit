# The model (model.v1, with motif.v1)

This page explains the model twice: first in plain words, then for a bioinformatician. Sources: `project_mini/project-description/20261123_next-steps.md`, `investigation/20261123_train-model/README.md`, `model/README.md` (David Hong's project folder on the SCC).

**Current description of the model for the project:** `project_mini/project-description/20261130_model_current.md`; what was tried before model.v1 and why it changed: `project_mini/project-description/20261130_log_what-we-tried.md` (David's project folder on the SCC).

## In plain words (layperson)

**The question.** Your DNA differs from other people's at millions of single letters. Near some genes there are short stretches of DNA that act like switches: in a microglia cell (the brain's immune cell) they are either open, so proteins can reach them, or closed. For some switches, how open they are depends on which letter a person carries nearby. We want to know which letter does it, and why.

**The "why" is often a landing word.** Proteins called transcription factors (TFs) land on short DNA words. If a letter change breaks a landing word, the TF cannot land, and the switch closes. If it improves the word, the switch opens more. So the TF word gives us a guess, before we even look at the data, about which letters matter and in which direction.

**What we have.** We do not have the donors' DNA. We have, for every letter near every switch, a score of how strongly that letter goes with openness across 107 brain donors (Kosoy et al. 2022). Letters that sit close together are often inherited together, so a strong score can "leak" from the real cause to its neighbours. To undo that, we borrow information about which letters travel together from public reference people (1000 Genomes).

**What the model does.** For each switch, it asks: which nearby letters really change openness, and by how much? It combines three things:
1. the association scores;
2. the borrowed "travel together" pattern;
3. the TF-word guess: letters inside important TF words (for example PU.1) are allowed bigger effects, and the direction of the word change suggests the direction of the effect.

It learns, from all switches at once, how much each group of TF words (a "TF group") matters. That is the biology we want.

**Kinds of switches.** Promoters (switches right at a gene start), enhancers (further away) and CTCF sites (structural anchors) may use different TFs. The model can therefore be fitted with switches sorted into kinds: by known labels (ENCODE's classes, or Kosoy's position relative to genes), or by hidden kinds that the model learns itself. The kinds may differ only in *which* TFs matter, never in *how big* the effects are; how big is explained separately, by facts we know about each switch (such as how open it is). The baseline sorts no switch into any kind. **So far, no sorting predicts hidden chromosomes better than the baseline** (at 93 donors).

**How we check it.** We hide one chromosome while fitting and test how well the model predicts it, five times over (chr22, chr16, chr11, chr6, chr1). We also compare it with simple rules that need no model, such as "the letter with the strongest score", and with other methods (SuSiE, Kosoy's own fine-mapping). A model that cannot beat the simple rules is not yet useful.

## For a bioinformatician

### Data per CRE window r
- **Window:** every Kosoy-tested variant within ±2 kb of the CRE (ATAC peak) centre (`variants.source: kosoy_all`).
- **z:** Kosoy microglia caQTL z-score, re-oriented to the hg38 ALT allele.
- **R:** LD among the window's variants (ALT dosage), from a weighted mixture of unrelated 1000 Genomes EUR/AMR/AFR people:
  - `cov_mix = Σ_p w_p [C_p + (μ_p − μ̄)(μ_p − μ̄)′]`, `R = cov2cor(cov_mix)`, `R_λ = (1 − λ)R + λI`;
  - chosen: w = (½, ¼, ¼), λ = 0.002, by null far-peak calibration (module 2).
- **Safeguard:** variants with undefined LD (absent from the panel, or monomorphic in the mixture) are dropped. Variants with mixture MAF < 1% are kept with an identity row/column (`ld_ok = FALSE`). Every window must pass `validate_window()` (finite, symmetric, unit diagonal, PSD), or the run stops.
- **Class c_j:** the variant's TF group from module 1, else `other_motif` (a motif hit in no TF group), else `peak_nomotif` / `flank_nomotif` by position. TF groups come from a motif → group map, so their number and names are data-driven (motif.v1 gives 324 groups V001–V324, e.g. V014 = SPI1 / SPIB / ELF1 / GABPA, V105 = CTCF). "TF group" is used instead of "family", which is a TFClass term.
- **δ_j:** motif log2-odds score change ALT − REF of the assigned motif (0 for non-motif classes).
- **CRE covariates x_r:** openness (median log2 CPM), log residual SD of the Kosoy ATAC phenotype, log J, in-peak share (SNPs with start < pos ≤ end, BED coordinates), motif-site count of the TF groups; the label models (encode, kosoy) also use their label group (one-hot without the largest group). `none` and `hidden6` use no label. (motif.v1 was scanned without peak-window site counts, so the motif-site covariate is not used in the main run.)

### Likelihood (RSS)
- z_r | β_r ~ N(√n R_r β_r, R_r), n = 93 (107 donors − 14 covariates).
- Integrated over β in state p: z_r ~ N(√n R m_p, R + n R D_p R), m_p = θ[p, c] δ, D_p = diag(σ²_rj).
- **Correlation scale** (default, `likelihood.z_scale: correlation`): z is replaced by z* = √n z / √(n − 2 + z²) = √n × the marginal correlation. Strong caQTLs (|z| 15–19) then no longer imply β ≈ 2. Held-out log-likelihoods are also reported on the z scale (`loglik_z`, with the log-Jacobian), so z- and correlation-scale fits compare.

### Prior (engine `gaussian_em` = model.v1)
- State H_r = 0: no local genetic control (β = 0).
- Non-null state, parameter row p: β_rj ~ N(θ[p, g(c_j)] δ_j, σ²_rj) (g = TF group), with **σ²_rj = s_r · w[p, c_j]**, **log s_r = γ′x_r**, and w[p, flank_nomotif] = 1.
  - s_r carries the CRE's overall effect scale; w is relative composition. States can therefore differ only in which classes carry effects (and in θ), not in overall size.
- **CRE setting (module 4).** The main run (`config/run_main_models.yaml`) fits these settings on one window file and compares them on held-out chromosomes against `none`:
  - **`none` (baseline):** one non-null state; only null vs non-null is hidden: P(H_r ≠ 0) = logistic(x′a).
  - **`encode` (labels mode):** p = the CRE's observed ENCODE group (Promoter, Enhancer, CTCF_bound, Other_open, Unlabeled). Ridge shrinkage toward shared values (θ SD 0.05, log w SD 0.5). Equal total variance across labels; non-TF classes share one w across labels (`states.shared_nontf_w`).
  - **`kosoy` (labels mode):** the same, with Kosoy's ChIPseeker `annotationSimple` collapsed to Promoter (incl. 5′ UTR), Intron, Other_genic (Exon, 3′ UTR, Downstream), Distal_intergenic. These are positions relative to genes, not functional states.
  - **Hidden states (programs mode, `config/modules/cre/hidden_seeded.yaml`):** K hidden CRE states (K = 6) plus the null state; P(H_r = k) = softmax_k(x′a_k). How CREs are divided into states:
    - E-step: every CRE gets a probability for each state, from how well each state's effect pattern explains its z (and from the state prior);
    - M-step: each state's pattern (θ, w) is re-learned from the CREs weighted by those probabilities;
    - **rules on the states:** every state has exactly the same TF budget Σ_{c ∈ TF groups} n_c w[k, c] = T (T shared, estimated), with w ∈ [w_min, w_max] enforced inside the constrained solve (`cm_w`, active set); non-TF classes (other_motif, peak_nomotif) share one w for all states (`states.shared_nontf_w`), and w[k, flank_nomotif] = 1; openness and log J enter the state prior **tied** across non-null states (`prior.tied_covariates`), so they move a CRE between null and non-null, not between states; θ and log w are pulled toward the across-state mean (SD 0.05, 0.5);
    - **no minimum or maximum state size** is imposed. Sizes are measured instead (`state_sizes.tsv`; `state_*` columns of `summary.tsv`: share, support, distance to the nearest state) with a WARNING line when a state is tiny or a near-copy of another, and a tier alarm (`tier_budget_ratio`, `tier_max_rho_*`, `any_scale_tier_flag`) when states differ only in size;
    - **`semisup6`:** states 1–5 start from ENCODE's 5 groups through the label one-hot in the state prior (`start_prior_strength: 3`) and the fit starts from the encode fit (`states.init_from`); state 6 starts free;
    - **`hidden6`:** no label anywhere (`semi_supervised: false`; membership, starts and covariates are label-free); random starts (a 5-seed × 40-iteration screen, `hidden6screen`, picks the start).
  - Label sources are pluggable (a CRE → label table plus a collapse map), so more label sets can be added as more models.
- **TFClass-family pooling of θ** (`states.theta_family_sd`, `states.theta_family_map`; on in the main run).
  - *Plain words:* with 324 TF groups, many groups have few variants, and many come from the same protein family. Their effect sizes would be noisy if estimated alone. Pooling lets each group borrow from the other groups in its established protein family: a group with plenty of data keeps its own estimate; a group with little data is pulled toward its family's average. Groups do not have to share a value: the pull is a soft prior, set by one number (the prior SD).
  - *Model:* within every state row p, θ[p, g] ~ N(θ̄_fam[p, f(g)], τ²), τ = `theta_family_sd` (0.05 in `run_main_models.yaml`, the same SD as the label shrinkage of θ), f(g) = the TFClass family of TF group g from the map (column tf_group, family). θ̄_fam is the family mean (its MAP under a flat prior). Groups alone in their family, or without a family (HOMER-only groups), are not pooled. w (composition) is not pooled.
  - *Update (exact, per row and family):* with a_g = C_g/w_g and b_g = B_g/w_g (the θ sufficient statistics), r = 1/τ²: θ̄ = Σ_g b_g/(a_g + r) / Σ_g a_g/(a_g + r), θ_g = (b_g + r θ̄)/(a_g + r). Combined with the label ridge (ρ toward θ̄ across rows), b_g ← b_g + ρ θ̄_row and a_g ← a_g + ρ, iterated. r → 0 gives the unpooled closed form; r → ∞ gives one pooled estimate per family (Σ b / Σ a). Tested in `r/tests/testthat/test-family-pooling.R`.
  - *Map for motif.v1:* family of a TF group = the most common TFClass family among its matrices (ties alphabetical; `investigation/20261123_motif-scan/script/05_tfgroup_family_map.py`, table `output/table/motifv1_tfgroup_family.tsv`). HOMER-only groups get no family and are not pooled.

### Fitting (ECM)
- **E-step** per CRE: state posteriors, and per state β ~ N(μ, V), V = (nR + D⁻¹)⁻¹, μ = V(√n z + D⁻¹m).
- **Sufficient statistics** per (CRE, state row, class), because s_r differs between CREs.
- **M-step**, `cm_cycles` = 2 times per E-step:
  1. θ: weighted regression of E[β] on δ (ridge toward θ̄ in labels mode; optional TFClass-family pooling);
  2. w: closed form; ridge on log w (labels); equal-total-variance BFGS + 1-D search for T (programs);
  3. γ: Newton steps on a concave Gamma-GLM-type objective;
  4. state prior: softmax regression on the posteriors.
- **Monotone (safeguarded) ECM:** every CM step is accepted only if the observed-data log-likelihood does not drop (`fit.monotone_eta: 0`, up to `fit.max_backtracks` step halvings); the T search for the shared budget never ends worse than the current T.
- Convergence (main run): relative change < `fit.tol` (1e-9), or no gain above `fit.patience_tol` (1e-5) over `fit.patience` (50) iterations; at most `fit.max_iter` (1,500).
- **Data rules before fitting:** the LD-consistency filter (`ld.consistency_filter`, see Known limits) and the MHC excluded from training and testing (`window.exclude_regions: chr6:28510120-33480577`, 328 CREs). A region is excluded only if it is known a priori to have reference-LD problems **and** a model-free z-vs-LD check shows excess contradictions there; this holds for the MHC only.

### Outputs that matter
- θ (direction per TF group and state), w (relative variance), γ (scale covariates).
- Per CRE: state probabilities, s_r, local h² = E[β′Rβ], confident opposite-sign pairs in strong LD (an LD-mismatch symptom).
- Per variant (`--posteriors`): posterior mean and SD of β.
- `scale_tier.tsv`: is any state just a bigger or smaller copy of the others? Flags a state whose average relative variance (`v_design`) or realized variance (`v_total`) differs more than 2-fold from the others.

### Other engines (module 5)
- **`susie_rss`:** SuSiE-RSS (susieR 0.14.2) per window on the same z (z scale), R and n: L = min(10, J), prior variance estimated, 95% credible sets with purity ≥ 0.5, `estimate_s_rss`. A sparse prior (few causal variants) instead of a small effect on every variant. No TF prior by default; `susie.prior_weights` can map classes to prior inclusion weights (new, untested).

### Evaluation (module 6)
- Held-out evaluation: 5 single-chromosome folds (`heldout.chrs`: chr22, chr16, chr11, chr6, chr1; each fold trains on every other autosome; `run_heldout.R`); paired per-CRE log-likelihood differences with a 5-Mb genome-block bootstrap; a TF-group-restricted metric, log p(z_tfgroup | z_other). The older two-chromosome splits (`primary`, `second`) are retired and are not used for any result.
- Lead-variant agreement and credible-set overlap against baselines: top |z|, top |z| inside the peak, Kosoy's single-causal ABF (W = 5.70 on the meta z), SuSiE-RSS without TF prior, the one-state model.
- External allele-specific and QTL data through `register_external_dataset()`.

### Known limits
- Borrowed LD: even the best mixture leaves a heavy null tail (2.6% of null vectors at p < 0.001, 0.1% expected). An LD-consistency filter (`ld.consistency_filter`) removes, before fitting, the variants whose z contradicts a near-copy (|R| ≥ 0.9, z gap ≥ 3), after first restoring the sign of strand-ambiguous variants that our allele alignment flipped when that resolves the contradiction. It removes clear contradictions only; small LD errors everywhere are handled by λ (0.01 as sensitivity).
- The correlation scale fixes the mean of strong effects, not their smaller sampling variance.
- Few CREs carry clear TF-word signal (3.6% have a TF-group variant with |z| ≥ 3), so CRE-level states have little to learn from; in the main run, label models fit training data better but predict held-out data worse than `none` (no fold better; kosoy clearly worse on chr11, chr6 and chr1), `semisup6` collapsed (66–69% of CREs in its enhancer-seeded state on every fold) and is no better than `none` on any fold, and `hidden6` beats `none` on chr22 (+8.8 log-likelihood, 95% interval 3.5 to 14.8), its only fold so far, from one random start without the start screen.
- Only 19% of Kosoy's top fine-mapped variants lie within ±2 kb of the peak centre (val01). The window size is a setting for later.
