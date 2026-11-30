# Inputs: what they are and how to obtain them

No data is in this repository. Put the inputs anywhere and list their paths in a paths file (`config/paths_template.yaml`).

**Layperson.** The pipeline needs four public resources: the association scores from the brain-donor study, the human genome, the protein landing-word library, and the reference people's DNA. A few small tables are derived from them once.
**Bioinformatician.** All coordinates are hg38. All effects are re-oriented to the hg38 ALT allele. The derived tables below have fixed column contracts; any code that writes them can replace David's preparation scripts.

## Public sources

| Resource | Where | Used by |
|---|---|---|
| Kosoy et al. 2022 microglia caQTL and ATAC/RNA matrices | Synapse **syn26207321** (needs a free Synapse account and the data-use terms). Files used: per-chromosome caQTL results `combined_results_chr<N>_sorted.gz` (no header: chr, start0, pos, snp, a1, a2, peak, beta, se, z; z is for a2), peak info `PeakInfoDetailed_210832_OCRs.csv`, `Residualized_ATACseq_count_matrix_PeakInfo_DeID.RDa`, voom ATAC and RNA `.RDa`, the released caQTL fine-mapping, the microglia–macrophage meta-caQTL | modules 2, 3, 4, 6 |
| Human genome hg38 | Any GRCh38 primary assembly FASTA with `chr` names, indexed with `samtools faidx` (David used the 10x refdata GRCh38-2024-A FASTA) | module 1 |
| JASPAR 2026 CORE vertebrates; HOMER 4.10 known motifs | JASPAR: bundled with the Python package `pyjaspar` (no download). HOMER: the `known.motifs` file of a HOMER 4.10 install (`paths.homer_known_motifs`), for the HOMER rows of motif.v1 | module 1 |
| Motif list (which matrices to scan, and their TF groups) | **User-supplied** TSV (`paths.motif_list`; columns class/group, tf, matrix_id, …). No list is bundled: a curated list of motif IDs is data. Needed only for the optional scan; the pipeline itself can start from a hit table + motif → TF-group map (`motif.method: hits_map`) | module 1 |
| 1000 Genomes high-coverage GRCh38 (3,202 people) | The plink2 resource page (`all_hg38` pgen/pvar/psam, phased high-coverage release); `.psam` gives the superpopulation and trio parents (unrelated = PAT and MAT both 0: EUR 525, AMR 353, AFR 681) | module 2 |
| ENCODE cCREs (registry v4) | ENCODE SCREEN download of the human cCRE BED (classes PLS, pELS, dELS, CA-H3K4me3, CA-CTCF, CA-TF, CA, TF) | module 4 (CRE label) |

## Derived tables (one-time preparation)

These were made in David's investigations (`20261118_investigation` steps 01–04 and the `20261122_validation_common` export). The preparation code is **not** part of this package; the contracts are:

| Config key | File | Columns | How it was made |
|---|---|---|---|
| `peaks` | parquet | peak_id, chrom, start, end, centre | Kosoy peak info; centre = midpoint |
| `variant_alleles` | parquet | variant_id (chrom:pos:a1:a2), chrom, pos, ref, alt, ref_match | Kosoy-tested SNVs with a peak centre within ±2 kb; REF = the hg38 base, ALT = the other Kosoy allele; `ref_match = FALSE` when neither allele is the hg38 base (not scored, not modeled) |
| `kosoy_tests` | parquet | variant_id, chrom, pos, peak_id, z, offset_bp (pos − centre) [beta, se] | Every Kosoy test whose variant lies within ±2 kb of the **tested** peak's centre; z is for a2 (re-oriented to ALT by module 3) |
| `cres` | TSV | peak, chrom, start, end, centre, label_ENCODE, median_log2cpm | One row per CRE. `label_ENCODE` = the ENCODE cCRE class with the largest bp overlap, else "unlabeled"; `median_log2cpm` = median voom log2 CPM over the 107 samples |
| `kosoy_peakinfo` | csv | Chr, start, end, PeakID, distanceToTSS, annotationSimple, annotation, … | Kosoy's `PeakInfoDetailed_210832_OCRs.csv` as released (Synapse). `start` is 0-based, `end` exclusive (BED). Gives the `kosoy` label source and the distance to the TSS |
| `motif_hits`, `motif_group_map` (motif method `hits_map`) | TSV / parquet | snp_key, motif_id, delta, p and/or score [, allele, hit_1e5, hit_1e4]; motif_id, tf_group | Any motif scan; `scan_to_hits_map()` or `motif_scan.py --matrix-hits` make them from the 20261123 scan |
| `kosoy_resid` | .RDa | `residualizedVoomExp` (peaks × donors) | Kosoy's residualized ATAC (the caQTL phenotype); module 4 takes the per-peak SD |
| `legacy_model_snps` (optional) | TSV | peak, chrom, pos, ref, alt, snp_key, offset_bp, z_alt, class | The variants of the original 2026-11 model (before model.v1): the LD calibration windows of module 2, and a consistency check of the in-peak rule |
| `kosoy_variants` (benchmark) | parquet | snp (rsID), chrom, pos, a1, a2 | Positions for Kosoy's rsID-keyed fine-mapping |
| `ld_work/<genotypes>.{bed,bim,fam}` | PLINK 1 | — | `r/scripts/02_ld.R --step prepare`, then plink2 (`r/inst/scc/02_ld_genotypes.qsub`): unrelated people, SNVs, biallelic, autosomes, the window variants' positions |

## Sizes (for planning)

- 210,832 peaks; 1,549,499 Kosoy-tested variants near a peak with REF matching hg38.
- About 202,000 CRE windows; median 8 variants per window (v1 set).
- Genotypes of 1.55 M positions × 2,504 unrelated people: about 1 GB (PLINK 1 bed).
- Motif scan: about 12 h on 8 cores. LD calibration: one array task per chromosome, up to 24 h. One full EM fit: hours to days on 8 cores.
