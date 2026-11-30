# Module 2: the undefined-LD safeguard and the mixture-LD formula.

make_panels <- function() list(EUR = 1:60, AMR = 61:120, AFR = 121:180)

test_that("a variant that varies only in AFR is undefined under an EUR/AMR mix and defined once AFR is in the mix", {
  set.seed(1)
  P <- make_panels(); N <- 180
  common <- matrix(rbinom(2 * N, 2, 0.3), 2)
  afr_only <- c(rep(0, 120), rbinom(60, 2, 0.4))          # same allele in everyone of EUR and AMR
  G <- rbind(common[1, ], afr_only, common[2, ])
  # J = 4 window variants; variant 4 has no genotypes (absent from the reference)
  lf_ea <- ld_full(4, 1:3, G, P, c(EUR = 0.5, AMR = 0.5, AFR = 0), 0.01)
  expect_equal(lf_ea$defined, c(TRUE, FALSE, TRUE, FALSE))
  lf_all <- ld_full(4, 1:3, G, P, c(EUR = 0.5, AMR = 0.25, AFR = 0.25), 0.01)
  expect_equal(lf_all$defined, c(TRUE, TRUE, TRUE, FALSE))
  expect_true(all(is.finite(lf_all$R)))
  expect_equal(lf_all$R[4, ], c(0, 0, 0, 1))              # absent: identity row (and then dropped as undefined)
})

test_that("a rare-in-the-mix variant is kept with no LD (identity), ld_ok = FALSE", {
  set.seed(2)
  P <- make_panels(); N <- 180
  rare <- rep(0, N); rare[5] <- 1                         # one carrier: MAF < 1% in the mix
  G <- rbind(rbinom(N, 2, 0.3), rare, rbinom(N, 2, 0.4))
  lf <- ld_full(3, 1:3, G, P, c(EUR = 0.5, AMR = 0.25, AFR = 0.25), 0.01)
  expect_equal(lf$defined, c(TRUE, TRUE, TRUE))
  expect_equal(lf$ld_ok, c(TRUE, FALSE, TRUE))
  expect_equal(unname(lf$R[2, ]), c(0, 1, 0))
})

test_that("the per-window genotype step drops undefined variants (build_windows path)", {
  set.seed(3)
  P <- make_panels(); N <- 180
  G0 <- rbind(rbinom(N, 2, 0.3), c(rep(0, 120), rbinom(60, 2, 0.4)), rbinom(N, 2, 0.2))
  rownames(G0) <- c("1", "2", "3")
  g <- data.table::data.table(peak = "P1", chrom = "chr1", snp_key = c("chr1:10:A:G", "chr1:20:C:T", "chr1:30:G:A", "chr1:40:T:C"),
                              pos = c(10, 20, 30, 40), alt = c("G", "T", "A", "C"), A1 = c("G", "T", "A", NA),
                              row = c(1L, 2L, 3L, NA), z_alt = c(1, 2, 3, 4), cls = "flank_nomotif", delta = 0,
                              in_peak = FALSE, offset_bp = c(-30, -20, -10, 0))
  mk_win <- function(g, R, ld_ok = rep(TRUE, nrow(g))) list(peak = g$peak[1], snp = g$snp_key, z = g$z_alt,
                                                            R = shrink_ld(R, 0.002), ld_ok = ld_ok)
  cfg <- list(ld = list(option = "mixture", maf_rule = "keep_all", maf_min = 0.01))
  w_ea <- ld_window_from_genotypes(g, G0, P, c(EUR = 0.5, AMR = 0.5, AFR = 0), cfg, mk_win)
  expect_equal(w_ea$snp, c("chr1:10:A:G", "chr1:30:G:A"))          # AFR-only and absent variants dropped
  w_all <- ld_window_from_genotypes(g, G0, P, c(EUR = 0.5, AMR = 0.25, AFR = 0.25), cfg, mk_win)
  expect_equal(w_all$snp, c("chr1:10:A:G", "chr1:20:C:T", "chr1:30:G:A"))
  expect_true(validate_window(w_all))
})

test_that("validate_window rejects undefined or invalid LD", {
  ok <- list(z = c(1, 2), R = matrix(c(1, 0.5, 0.5, 1), 2))
  expect_true(validate_window(ok))
  expect_false(validate_window(list(z = c(1, 2), R = matrix(c(1, NaN, NaN, 1), 2))))
  expect_false(validate_window(list(z = c(1, NA), R = diag(2))))
  expect_false(validate_window(list(z = c(1, 2, 3), R = diag(2))))
  expect_false(validate_window(list(z = c(1, 2), R = matrix(c(1, 1.5, 1.5, 1), 2))))   # not PSD
})

test_that("mixture LD keeps the between-panel mean term (law of total covariance)", {
  set.seed(4)
  P <- make_panels(); N <- 180
  f <- c(0.1, 0.5, 0.9)                                   # strong frequency differences between panels
  G <- rbind(unlist(lapply(f, function(p) rbinom(60, 2, p))), unlist(lapply(rev(f), function(p) rbinom(60, 2, p))))
  w <- c(EUR = 1/3, AMR = 1/3, AFR = 1/3)
  R <- mixture_ld(G, P, w, 0.01, "mixture")$R
  st <- lapply(P, function(ix) list(mu = rowMeans(G[, ix]), C = cov(t(G[, ix]))))
  mb <- Reduce(`+`, Map(function(s, x) x * s$mu, st, w))
  S <- Reduce(`+`, Map(function(s, x) x * (s$C + tcrossprod(s$mu - mb)), st, w))
  expect_equal(R, cov2cor(S))
  avg <- Reduce(`+`, Map(function(s, x) x * cov2cor(s$C), st, w))   # averaging R's misses the mean term
  expect_gt(abs(R[1, 2]), abs(avg[1, 2]) + 0.3)
})

test_that("read_bed_rows reads PLINK 1 genotypes", {
  # 2 variants x 5 people, A1 dosage: v1 = 0 1 2 NA 2 ; v2 = 2 2 0 1 0
  code <- c(`0` = 3L, `1` = 2L, `2` = 0L, `NA` = 1L)     # PLINK: 00 = hom A1, 01 = missing, 10 = het, 11 = hom A2
  enc <- function(g) { b <- code[ifelse(is.na(g), "NA", as.character(g))]; b <- c(b, rep(0L, (4 - length(b) %% 4) %% 4))
    as.raw(vapply(seq(1, length(b), 4), function(i) sum(b[i:(i + 3)] * c(1L, 4L, 16L, 64L)), 0L)) }
  f <- tempfile(fileext = ".bed")
  writeBin(c(as.raw(c(0x6c, 0x1b, 0x01)), enc(c(0, 1, 2, NA, 2)), enc(c(2, 2, 0, 1, 0))), f)
  G <- read_bed_rows(f, c(2L, 1L), 5)                     # rows in the order asked: variant 2, then variant 1
  expect_equal(G[1, ], c(2L, 2L, 0L, 1L, 0L))
  expect_equal(G[2, ], c(0L, 1L, 2L, NA, 2L))
})

test_that("run_fit stops before fitting when a window has invalid LD", {
  f <- sim_config(n_windows = 60)
  cfg <- sim_ready(f)
  d <- readRDS(windows_file(cfg))
  d$wins[[1]]$R[1, 2] <- NaN
  saveRDS(d, windows_file(cfg))
  expect_error(run_fit(cfg, "primary", 1), "LD safeguard")
})

test_that("LD option weights parse from calibration option names", {
  expect_equal(unname(ld_weights_from_option("EUR50_AMR25_AFR25")), c(0.5, 0.25, 0.25))
  expect_equal(unname(ld_weights_from_option("EUR33_AMR33_AFR33")), rep(1/3, 3))
  expect_equal(nrow(ld_options_default()), 9)
})
