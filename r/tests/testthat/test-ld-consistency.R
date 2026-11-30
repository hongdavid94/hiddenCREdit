# LD-consistency filter (ld.consistency_filter; module 3; added 2026-11-25).
# A near-copy pair (|R| >= r_tight) must have z_i ~ R_ij z_j; a gap >= `gap` is a contradiction. Restore rule: a
# strand-ambiguous SNP whose z the allele alignment flipped gets Kosoy's sign back if that removes all its contradictions;
# otherwise the SNP in the most contradictions is removed. Cases mirror the chr6 POGK window (Peak_171436).

block_window <- function(z, snp, r = 0.998, extra_r = NULL) {
  J <- length(z); R <- matrix(r, J, J); diag(R) <- 1
  if (!is.null(extra_r)) R <- extra_r
  list(peak = "P1", chrom = "chr1", snp = snp, pos = seq_along(z) * 10L, z = z, R = R, cls = rep("flank_nomotif", J),
       delta = rep(0, J), in_peak = rep(FALSE, J), offset = seq_along(z) * 10L, ld_ok = rep(TRUE, J))
}
snps3 <- c("chr1:10:T:G", "chr1:20:C:T", "chr1:30:G:C")      # the third is strand-ambiguous (G/C)

test_that("a consistent window is left unchanged and logs nothing", {
  w <- block_window(c(-2.6, -2.7, -2.5), snps3)
  res <- ld_consistency_window(w, flipped = c(FALSE, FALSE, TRUE))
  expect_identical(res$w, w)
  expect_equal(nrow(res$log), 0)
})

test_that("a strand-ambiguous SNP flipped by the alignment gets Kosoy's sign back (the POGK case)", {
  w <- block_window(c(-2.63, -2.82, 1.94), snps3)
  res <- ld_consistency_window(w, flipped = c(FALSE, FALSE, TRUE))
  expect_equal(res$w$z, c(-2.63, -2.82, -1.94))
  expect_equal(length(res$w$snp), 3)
  expect_equal(res$log$action, "restored_sign")
  expect_equal(res$log$snp, "chr1:30:G:C")
  expect_false(any(contradictions(res$w$z, res$w$R, 0.9, 3)))
})

test_that("the same SNP is removed, not restored, when it is not strand-ambiguous, not flipped, or restore is off", {
  for (case in list(list(snp = c(snps3[1:2], "chr1:30:A:G"), fl = c(FALSE, FALSE, TRUE), rs = TRUE),   # not ambiguous
                    list(snp = snps3, fl = c(FALSE, FALSE, FALSE), rs = TRUE),                          # not flipped
                    list(snp = snps3, fl = c(FALSE, FALSE, TRUE), rs = FALSE))) {                       # restore off
    w <- block_window(c(-2.63, -2.82, 1.94), case$snp)
    res <- ld_consistency_window(w, flipped = case$fl, restore = case$rs)
    expect_equal(res$log$action, "removed")
    expect_equal(res$w$snp, case$snp[1:2])
    expect_equal(res$w$z, c(-2.63, -2.82))
    expect_equal(dim(res$w$R), c(2L, 2L))
    for (f in c("pos", "cls", "delta", "in_peak", "offset", "ld_ok")) expect_length(res$w[[f]], 2)
    expect_identical(res$w$peak, "P1")
    expect_true(validate_window(res$w))
  }
})

test_that("opposite z at moderate LD is not touched (only near-copies are tested)", {
  R <- matrix(c(1, 0.5, 0.5, 1), 2)
  w <- block_window(c(3, -3), c("chr1:10:T:G", "chr1:20:C:T"), extra_r = R)
  res <- ld_consistency_window(w)
  expect_identical(res$w, w)
})

test_that("small gaps within sampling noise are kept", {
  w <- block_window(c(2.0, 2.5, 1.6), snps3, r = 0.95)      # gaps < 3
  expect_false(any(contradictions(w$z, w$R, 0.9, 3)))
  expect_equal(nrow(ld_consistency_window(w)$log), 0)
})

test_that("two bad SNPs in a block of five: the filter stops only when no contradiction is left", {
  z <- c(-3, -3.1, -2.9, 2.5, 2.8); s <- paste0("chr1:", 1:5 * 10, ":T:G")
  w <- block_window(z, s)
  res <- ld_consistency_window(w)
  expect_equal(sort(res$log$snp), s[4:5])
  expect_true(all(res$log$action == "removed"))
  expect_false(any(contradictions(res$w$z, res$w$R, 0.9, 3)))
  expect_equal(res$w$snp, s[1:3])
})

test_that("ld_consistency_filter changes only the bad window and reads the flip flag by peak|snp", {
  good <- block_window(c(-2.6, -2.7, -2.5), snps3); good$peak <- "P_good"
  bad <- block_window(c(-2.63, -2.82, 1.94), snps3); bad$peak <- "P_bad"
  fl <- stats::setNames(c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE), c(paste0("P_good|", snps3), paste0("P_bad|", snps3)))
  cfg <- list(ld = list(consistency_filter = TRUE, consistency_r_tight = 0.9, consistency_gap = 3, consistency_restore_flip = TRUE))
  res <- ld_consistency_filter(list(good, bad), cfg, flipped = fl)
  expect_identical(res$wins[[1]], good)
  expect_equal(res$wins[[2]]$z, c(-2.63, -2.82, -1.94))
  expect_equal(res$log$peak, "P_bad"); expect_equal(res$log$action, "restored_sign")
  res0 <- ld_consistency_filter(list(good, bad), cfg, flipped = NULL)          # no flip information: remove instead
  expect_equal(res0$log$action, "removed"); expect_length(res0$wins[[2]]$z, 2)
})

test_that("in_regions marks the MHC and rejects malformed regions", {
  mhc <- "chr6:28500000-33500000"
  expect_equal(in_regions(c("chr6", "chr6", "chr6", "chr1"), c(28500000, 33500001, 30e6, 30e6), mhc), c(TRUE, FALSE, TRUE, FALSE))
  expect_error(in_regions("chr6", 1, "chr6-1-2"), "region must look like")
})

test_that("config checks: the filter settings are validated, and an absent flag means off", {
  base <- list(variants = list(source = "kosoy_all"), config_file = "x.yaml", ld_source = "x.yaml",
               ld = list(option = "mixture", weights = list(EUR = 0.5, AMR = 0.25, AFR = 0.25), lambda = 0.002))
  expect_true(check_ld_filled(base))                                         # consistency_filter absent -> false
  on <- base; on$ld$consistency_filter <- TRUE
  expect_true(check_ld_filled(on))
  bad <- on; bad$ld$consistency_r_tight <- 1.2
  expect_error(check_ld_filled(bad), "consistency_r_tight")
  bad <- on; bad$ld$consistency_gap <- 0
  expect_error(check_ld_filled(bad), "consistency_gap")
  bad <- base; bad$ld$consistency_filter <- "yes"
  expect_error(check_ld_filled(bad), "true or false")
})

test_that("window.exclude_regions drops whole CREs whose centre is in a region, and nothing else", {
  # [2026-11-26] CRE A (centre in the MHC) is dropped with all its rows, including a SNP it shares with CRE B;
  # CRE B (centre just outside) keeps that SNP; CRE C on another chromosome is untouched.
  t <- data.table::data.table(peak = c("A", "A", "B", "B", "C"), chrom = c("chr6", "chr6", "chr6", "chr6", "chr8"),
                              centre = c(30e6, 30e6, 33500001, 33500001, 30e6), snp_key = c("s1", "s2", "s2", "s3", "s4"))
  ex <- excluded_peaks(t, "chr6:28510120-33480577")
  expect_identical(ex, "A")
  kept <- t[!peak %in% ex]
  expect_identical(sort(unique(kept$peak)), c("B", "C"))
  expect_true("s2" %in% kept$snp_key)                    # the shared SNP stays in B's window
  expect_identical(excluded_peaks(t, character(0)), character(0))
  expect_error(excluded_peaks(t, "chr6:28.5Mb-33.5Mb"), "region must look like")
})
