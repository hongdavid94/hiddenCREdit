# A tiny SIMULATED input set in the real-data file formats (no real data): CRE table, Kosoy-style caQTL tests and allele
# tables (parquet), PLINK 1 genotypes with a 1000G-style .psam, a residualized-ATAC .RDa, and the generic motif contract
# (hit table + motif -> TF-group map + peak site counts). It drives the real-data window build (module 3 with LD from
# genotypes, module 1 through hits_map) without Python, and is the input of the cross-language window-build check.
write_realformat_inputs <- function(dir, n_peaks = 12, n_ppl = 120, seed = 11) {
  set.seed(seed); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  peaks <- sprintf("Peak_%d", seq_len(n_peaks)); chrom <- rep(c("chr1", "chr2"), length.out = n_peaks)
  centre <- 1e6 + seq_len(n_peaks) * 5e4; start <- centre - 300; end <- centre + 300
  cres <- data.table::data.table(peak = peaks, chrom = chrom, start = start, end = end, centre = centre,
                                 label_ENCODE = sample(c("PLS", "dELS", "pELS", "CA-CTCF", "unlabeled"), n_peaks, TRUE),
                                 median_log2cpm = round(rnorm(n_peaks, 4, 1), 4))
  data.table::fwrite(cres, file.path(dir, "cres.tsv"), sep = "\t")
  v <- data.table::rbindlist(lapply(seq_len(n_peaks), function(i) {
    J <- 8; off <- sort(sample(-1500:1500, J)); off[1] <- start[i] - centre[i]          # one SNP exactly at the BED start
    pos <- centre[i] + off; ref <- sample(c("A", "C"), J, TRUE); alt <- ifelse(ref == "A", "G", "T")
    data.table::data.table(peak_id = peaks[i], chrom = chrom[i], pos = pos, ref = ref, alt = alt, offset_bp = off,
                           z = round(rnorm(J, 0, 2), 4))
  }))
  v[, variant_id := paste(chrom, pos, ref, alt, sep = ":")]                             # a2 = alt: z already for ALT
  arrow::write_parquet(v[, list(variant_id, chrom, pos, peak_id, z, offset_bp)], file.path(dir, "kosoy_tests.parquet"))
  arrow::write_parquet(unique(v[, list(variant_id, ref, alt, ref_match = TRUE)]), file.path(dir, "variant_alleles.parquet"))
  # genotypes: 3 panels x n_ppl/3 people; A1 = alt for half of the variants, ref for the other half (flip check)
  sv <- unique(v[, list(chrom, pos, ref, alt)]); nv <- nrow(sv); sv <- sv[-nv]           # the last variant is absent
  pop <- rep(c("EUR", "AMR", "AFR"), each = n_ppl / 3)
  G <- t(vapply(seq_len(nrow(sv)), function(k) { f <- runif(3, 0.05, 0.6); rbinom(n_ppl, 2, f[match(pop, c("EUR", "AMR", "AFR"))]) }, numeric(n_ppl)))
  G[2, ] <- c(rep(0, 2 * n_ppl / 3), rbinom(n_ppl / 3, 2, 0.3))                         # AFR-only variant
  a1_is_alt <- seq_len(nrow(sv)) %% 2 == 0
  dos <- G; dos[!a1_is_alt, ] <- 2 - G[!a1_is_alt, ]                                    # dosage of A1
  code <- c(`0` = 3L, `1` = 2L, `2` = 0L)
  enc <- function(g) { b <- code[as.character(g)]; b <- c(b, rep(0L, (4 - length(b) %% 4) %% 4))
    as.raw(vapply(seq(1, length(b), 4), function(i) sum(b[i:(i + 3)] * c(1L, 4L, 16L, 64L)), 0L)) }
  writeBin(c(as.raw(c(0x6c, 0x1b, 0x01)), unlist(lapply(seq_len(nrow(dos)), function(k) enc(dos[k, ])))), file.path(dir, "geno.bed"))
  data.table::fwrite(data.table::data.table(sub("chr", "", sv$chrom), paste0("v", seq_len(nrow(sv))), 0, sv$pos,
                                            ifelse(a1_is_alt, sv$alt, sv$ref), ifelse(a1_is_alt, sv$ref, sv$alt)),
                     file.path(dir, "geno.bim"), sep = "\t", col.names = FALSE)
  ids <- sprintf("HG%05d", seq_len(n_ppl))
  data.table::fwrite(data.table::data.table(0, ids, 0, 0, 0, -9), file.path(dir, "geno.fam"), sep = " ", col.names = FALSE)
  data.table::fwrite(data.table::data.table(`#IID` = ids, PAT = 0, MAT = 0, SuperPop = pop), file.path(dir, "geno.psam"), sep = "\t")
  residualizedVoomExp <- as.data.frame(matrix(rnorm(n_peaks * 20), n_peaks, 20, dimnames = list(peaks, paste0("d", 1:20))))
  save(residualizedVoomExp, file = file.path(dir, "resid.RDa"))
  keys <- paste(v$chrom, v$pos, v$ref, v$alt, sep = ":")
  hk <- sample(unique(keys), 30)
  hits <- data.table::data.table(snp_key = hk, motif_id = sample(c("MA1", "MA2", "MA3", "MA9"), 30, TRUE),
                                 delta = round(rnorm(30, 0, 2), 3), p = signif(runif(30, 1e-7, 2e-5), 3))
  hits[, hit_1e5 := p <= 1e-5]
  data.table::fwrite(hits, file.path(dir, "motif_hits.tsv"), sep = "\t")
  data.table::fwrite(data.table::data.table(motif_id = c("MA1", "MA2", "MA3"), tf_name = c("SPI1", "IRF8", "CEBPB"),
                                            tf_group = c("ETS", "IRF", "CEBP")), file.path(dir, "motif_group_map.tsv"), sep = "\t")
  data.table::fwrite(data.table::data.table(peak_id = rep(peaks, each = 3), tf_group = rep(c("ETS", "IRF", "CEBP"), n_peaks),
                                            n = rpois(3 * n_peaks, 2)), file.path(dir, "motif_peak_sites.tsv"), sep = "\t")
  cfg <- list(name = "realformat", paths = list(root = dir, output = "output", cres = "cres.tsv", kosoy_tests = "kosoy_tests.parquet",
                variant_alleles = "variant_alleles.parquet", ld_work = ".", psam = "geno.psam", kosoy_resid = "resid.RDa",
                motif_hits = "motif_hits.tsv", motif_group_map = "motif_group_map.tsv", motif_peak_sites = "motif_peak_sites.tsv"),
              include = list("pkg:config/modules/motif/hits_map_fpr1e5.yaml", "pkg:config/modules/ld/mix_EUR50_AMR25_AFR25_lam0.002.yaml",
                             "pkg:config/modules/windows/kosoy_all_2kb.yaml", "pkg:config/modules/cre/none.yaml",
                             "pkg:config/modules/engine/gaussian_em.yaml"),
              ld = list(genotypes = "geno"), fit = list(max_iter = 4),
              split = list(primary = list(test_chr = "chr2")))
  f <- file.path(dir, "realformat.yaml"); yaml::write_yaml(cfg, f); f
}
