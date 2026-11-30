# TFClass-family pooling of theta (states.theta_family_sd + states.theta_family_map), added 2026-11-24.
test_that("family pooling: off = closed form; strong = groups equal within a family; groups without variants borrow", {
  P <- 2; cls <- c("g1", "g2", "g3", "g4", "other_motif", "flank_nomotif"); C <- length(cls)
  B  <- matrix(c(10, 4, 8, 0.5, 0, 0,  9, 3, 7, 0.4, 0, 0), P, C, byrow = TRUE)
  Cm <- matrix(c(100, 20, 100, 0, 0, 0,  100, 20, 100, 0, 0, 0), P, C, byrow = TRUE)   # g4: no variants
  ag <- list(B1 = B, C1 = Cm)
  base <- list(theta = matrix(0, P, C), theta_on = TRUE, grp_cols = 1:4, theta_rho = 0, w = matrix(1, P, C))
  fam <- c("F1", "F1", "F2", "F2", NA, NA)
  t0 <- cm_theta(ag, base)
  expect_equal(t0[, 1], B[, 1] / Cm[, 1]); expect_equal(t0[, 4], c(0, 0))
  expect_equal(cm_theta(ag, c(base, list(theta_fam_rho = 0, fam_of_class = fam))), t0)
  t1 <- cm_theta(ag, c(base, list(theta_fam_rho = 1 / 0.05^2, fam_of_class = fam)))
  expect_true(all(t1[, 4] > 0))                                   # g4 borrows from its family (g3)
  expect_true(all(abs(t1[, 2] - t1[, 1]) < abs(t0[, 2] - t0[, 1])))   # pulled together
  t2 <- cm_theta(ag, c(base, list(theta_fam_rho = 1 / 1e-4^2, fam_of_class = fam)))
  expect_lt(max(abs(t2[, 1] - t2[, 2])), 1e-3); expect_lt(max(abs(t2[, 3] - t2[, 4])), 1e-3)
  expect_equal(t2[, 1], (B[, 1] + B[, 2]) / (Cm[, 1] + Cm[, 2]), tolerance = 1e-3)   # strong limit = pooled estimate
})

test_that("family map: unknown and single-group families are not pooled", {
  f <- tempfile(fileext = ".tsv")
  data.table::fwrite(data.table::data.table(tf_group = c("g1", "g2", "g3"), family = c("A", "A", "B")), f, sep = "\t")
  expect_equal(family_of_class(f, c("g1", "g2", "g3", "g4", "other_motif"), c("g1", "g2", "g3", "g4")),
               c("A", "A", NA, NA, NA))
  expect_true(all(is.na(family_of_class("none", c("g1", "g2"), c("g1", "g2")))))
})
