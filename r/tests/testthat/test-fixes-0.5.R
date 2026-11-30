# 0.5.0 fixes: BED in-peak rule, automatic reference group, label-free hidden model, theta SE naming, site-count check,
# shared config copies, the exchange format, and the R pipeline with no Python on PATH.

test_that("in-peak rule follows BED: start < pos <= end", {
  expect_equal(in_peak_bed(c(100, 101, 150, 200, 201), 100, 200), c(FALSE, TRUE, TRUE, TRUE, FALSE))
})

test_that("reference group of a label one-hot: the largest group by default, overridable", {
  lab <- list(groups = c("A", "B", "C"), ref = "auto")
  expect_equal(label_reference(lab, c("A", "B", "B", "C", "B")), "B")
  expect_equal(label_reference(lab, c("A", "C", "C", "A")), "A")             # tie: first in group order
  expect_equal(label_reference(list(groups = c("A", "B"), ref = "A"), c("B", "B")), "A")
  X <- build_design(data.frame(openness = 1:5, label = c("A", "B", "B", "C", "B")), "openness", TRUE, c("A", "B", "C"), "auto")
  expect_equal(colnames(X), c("intercept", "openness", "label_A", "label_C"))
  expect_equal(LABEL_SOURCE_DEFAULTS$kosoy$ref, "auto"); expect_equal(LABEL_SOURCE_DEFAULTS$encode$ref, "auto")
})

test_that("the reference choice changes only how gamma is read: same fit without ridge", {
  f <- sim_config(mode = "labels", n_windows = 150, max_iter = 6,
                  extra = list(scale = list(covariates = c("openness", "label"), ridge = 0), prior = list(ridge = 0)))
  cfg <- sim_ready(f)
  fits <- lapply(c("Unlabeled", "Enhancer"), function(r)
    run_fit(read_config(f, overrides = list(name = paste0("ref_", r), label_sources = list(encode = list(ref = r)))), "primary", 1))
  s <- lapply(fits, function(o) data.table::fread(file.path(o, "summary.tsv")))
  expect_equal(s[[1]]$loglik_train, s[[2]]$loglik_train, tolerance = 1e-6)
  expect_equal(c(s[[1]]$label_reference, s[[2]]$label_reference), c("Unlabeled", "Enhancer"))
  g <- lapply(fits, function(o) data.table::fread(file.path(o, "gamma.tsv")))
  expect_true("label_Unlabeled" %in% g[[2]]$covariate && !"label_Unlabeled" %in% g[[1]]$covariate)
  invisible(read_config(f))                                          # re-register the default (auto) reference
})

test_that("the hidden-state model uses no known label: config guard, and its fit ignores the labels", {
  dir <- tempfile("hid_"); dir.create(dir); f <- file.path(dir, "x.yaml")
  yaml::write_yaml(list(name = "x", paths = list(root = dir), include = "pkg:config/modules/cre/hidden.yaml",
                        scale = list(covariates = c("openness", "label"))), f)
  expect_error(read_config(f), "must not use known CRE labels")
  cfg_ok <- read_config(f, overrides = list(states = list(semi_supervised = TRUE)))
  expect_true(cfg_ok$states$semi_supervised)
  h <- read_config(pkg_file("config/run_main_models.yaml"), model = "hidden6")
  expect_false("label" %in% h$scale$covariates); expect_false("label" %in% h$prior$covariates); expect_false(isTRUE(h$prior$include_labels))
  # permuting the labels leaves the hidden fit unchanged
  fp <- sim_config(mode = "programs", n_windows = 120, max_iter = 4)
  cfg <- sim_ready(fp); o1 <- run_fit(cfg, "primary", 1)
  d <- readRDS(windows_file(cfg)); d$cre$label_ENCODE <- rev(d$cre$label_ENCODE); saveRDS(d, windows_file(cfg))
  o2 <- run_fit(read_config(fp, overrides = list(name = "perm")), "primary", 1)
  w1 <- data.table::fread(file.path(o1, "w.tsv")); w2 <- data.table::fread(file.path(o2, "w.tsv"))
  expect_equal(w1$w, w2$w)
})

test_that("theta SE is named as complete-data; the bootstrap switch is a TODO", {
  dir <- tempfile("tb_"); dir.create(dir); f <- file.path(dir, "x.yaml")
  yaml::write_yaml(list(name = "x", paths = list(root = dir), outputs = list(theta_bootstrap = TRUE)), f)
  expect_false(isTRUE(read_config(f, overrides = list(outputs = list(theta_bootstrap = FALSE)))$outputs$theta_bootstrap))
  expect_error(theta_bootstrap_todo(read_config(f)), "not implemented")
})

test_that("implausibly few motif sites per CRE trigger a warning", {
  expect_warning(check_site_counts(c(0, 0, 1, 0), list(motif = list(min_sites_per_cre = 0.5))), "implausibly low")
  expect_silent(check_site_counts(c(3, 4, 2, 5), list(motif = list(min_sites_per_cre = 0.5))))
})

test_that("the window exchange format round-trips exactly", {
  d <- simulate_window_file(n_windows = 20, seed = 4)
  dir <- tempfile("exch_"); write_window_exchange(d, dir); e <- read_window_exchange(dir)
  for (k in c("z", "R", "cls", "delta", "in_peak", "pos", "snp")) expect_identical(lapply(e$wins, `[[`, k), lapply(d$wins, function(w) if (k == "pos") as.double(w[[k]]) else w[[k]]))
  expect_equal(e$cre$openness, d$cre$openness); expect_equal(e$truth$variants$beta, d$truth$variants$beta)
  expect_equal(e$tf_groups, d$tf_groups)
})

test_that("the copies of the shared config/ are identical to it (monorepo checkout only)", {
  root <- normalizePath(file.path(testthat::test_path(), "..", "..", ".."), mustWork = FALSE)
  skip_if_not(dir.exists(file.path(root, "config")) && dir.exists(file.path(root, "r", "inst", "config")), "not in the monorepo")
  src <- list.files(file.path(root, "config"), recursive = TRUE)
  for (d in c("r/inst/config", "python/src/hiddencredit/config")) {
    expect_setequal(setdiff(list.files(file.path(root, d), recursive = TRUE), "__init__.py"), src)
    expect_equal(unname(tools::md5sum(file.path(root, d, src))), unname(tools::md5sum(file.path(root, "config", src))))
  }
})

test_that("the R pipeline runs end to end with no Python on PATH", {
  old <- Sys.getenv("PATH"); on.exit(Sys.setenv(PATH = old))
  keep <- Filter(function(p) !length(list.files(p, pattern = "^python[0-9.]*$")), strsplit(old, ":")[[1]])
  Sys.setenv(PATH = paste(keep, collapse = ":"))
  expect_equal(unname(Sys.which(c("python", "python3"))), c("", ""))
  f <- sim_models_config(n_windows = 80, max_iter = 3)
  cfgs <- run_models(f, steps = c("windows", "fit", "outputs"))
  expect_true(file.exists(file.path(cfgs[[1]]$paths$table, cfgs[[1]]$run_name, "snp_peak_table.tsv.gz")))
  res <- run_heldout(f, steps = c("fit", "outputs"))
  expect_true(nrow(res) > 0)
})

test_that("real-data path without Python: hits_map motif contract, genotype LD, BED in-peak rule", {
  skip_if_not_installed("arrow")
  old <- Sys.getenv("PATH"); on.exit(Sys.setenv(PATH = old))
  Sys.setenv(PATH = paste(Filter(function(p) !length(list.files(p, pattern = "^python[0-9.]*$")), strsplit(old, ":")[[1]]), collapse = ":"))
  f <- write_realformat_inputs(tempfile("realfmt_"))
  cfg <- read_config(f, paths_file = "")
  d <- build_windows(cfg, verbose = FALSE)
  expect_gt(length(d$wins), 5)
  expect_equal(d$tf_groups, c("ETS", "IRF", "CEBP"))
  # the SNP placed exactly at each BED start is NOT in the peak
  cr <- data.table::fread(file.path(dirname(f), "cres.tsv"))
  at_start <- unlist(lapply(d$wins, function(w) w$in_peak[w$pos == cr$start[match(w$peak, cr$peak)]]))
  expect_true(length(at_start) > 0 && !any(at_start))
  expect_true(all(vapply(d$wins, validate_window, TRUE)))
  save_windows(d, cfg); out <- run_fit(cfg, "primary", 1, posteriors = TRUE)
  expect_true(file.exists(file.path(out, "snp_posteriors.tsv.gz")))
})
