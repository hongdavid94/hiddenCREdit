# Configs, includes and module swapping through the registry.

test_that("bundled module fragments compose through include:", {
  dir <- tempfile("cfg_"); dir.create(dir)
  f <- file.path(dir, "run.yaml")
  yaml::write_yaml(list(name = "inc_test",
                        include = c("pkg:config/modules/motif/motif_v1_fpr1e5.yaml", "pkg:config/modules/ld/mix_EUR50_AMR25_AFR25_lam0.002.yaml",
                                    "pkg:config/modules/windows/kosoy_all_2kb.yaml", "pkg:config/modules/cre/labels_encode.yaml",
                                    "pkg:config/modules/engine/gaussian_em.yaml"),
                        paths = list(root = dir)), f)
  cfg <- read_config(f)
  expect_equal(cfg$ld$option, "mixture")
  expect_equal(unname(ld_weights(cfg)), c(0.5, 0.25, 0.25))
  expect_equal(as.numeric(cfg$ld$lambda), 0.002)
  expect_equal(cfg$states$mode, "labels")
  expect_equal(cfg$states$theta_shrink_sd, 0.05)
  expect_true(isTRUE(cfg$states$equal_total_variance))
  expect_equal(cfg$engine, "gaussian_em")
  expect_equal(cfg$motif$cutoff, "1e5")
  # swap one module by overriding one field
  # (switching to the hidden-state model must also drop the labels: it may not use known CRE labels)
  cfg2 <- read_config(f, overrides = list(engine = "susie", states = list(mode = "programs", K = 6),
                                          scale = list(covariates = c("openness", "resid_sd", "log_J", "in_peak_share")),
                                          prior = list(include_labels = FALSE)))
  expect_error(read_config(f, overrides = list(states = list(mode = "programs", K = 6))), "must not use known CRE labels")
  expect_equal(cfg2$engine, "susie_rss")
  expect_false(identical(windows_id(cfg), windows_id(read_config(f, overrides = list(motif = list(cutoff = "1e4"))))))
  expect_identical(windows_id(cfg), windows_id(cfg2))   # same windows, different model
})

test_that("an unfilled LD choice stops the run loudly", {
  dir <- tempfile("cfg_"); dir.create(dir); f <- file.path(dir, "x.yaml")
  yaml::write_yaml(list(name = "x", paths = list(root = dir)), f)
  expect_error(check_ld_filled(read_config(f)), "not chosen yet")
})

test_that("unknown module names are rejected with the list of registered ones", {
  dir <- tempfile("cfg_"); dir.create(dir); f <- file.path(dir, "x.yaml")
  yaml::write_yaml(list(name = "x", paths = list(root = dir), states = list(mode = "tiers")), f)
  expect_error(read_config(f), "Registered: labels, programs, none")
})

test_that("the engines run on the same window file, chosen only by the config", {
  f <- sim_config(n_windows = 150, max_iter = 8)
  cfg <- sim_ready(f)
  engines <- c("gaussian_em", if (requireNamespace("susieR", quietly = TRUE)) "susie_rss")
  for (e in engines) {
    ce <- read_config(f, overrides = list(engine = e, name = paste0("swap_", e)))
    out <- run_fit(ce, "primary", 1)
    expect_true(file.exists(file.path(out, "summary.tsv")))
    expect_equal(data.table::fread(file.path(out, "summary.tsv"))$engine, e)
  }
  best <- summarize_fits(cfg)
  expect_true(all(paste0("swap_", engines) %in% best$config))
})

test_that("a new engine can be dropped in with register_module()", {
  register_module("engine", "always_null", list(
    description = "test engine: no local genetic control anywhere",
    run = function(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke) {
      ll <- vapply(d$wins[te], function(w) { ch <- chol(w$R)
        -0.5 * (length(w$z) * log(2 * pi) + 2 * sum(log(diag(ch))) + sum(backsolve(ch, w$z, transpose = TRUE)^2)) }, 0)
      list(summary = list(loglik_test_z = sum(ll)), params = list(), tables = list(),
           test_loglik = data.table::data.table(peak = d$cre$peak[te], loglik = ll, loglik_z = ll, loglik_fam = 0, n_family = 0),
           cre_states = NULL, snp_posteriors = NULL)
    }))
  cfg <- sim_ready(sim_config(engine = "always_null", n_windows = 80))
  out <- run_fit(cfg, "primary", 1)
  expect_equal(data.table::fread(file.path(out, "summary.tsv"))$engine, "always_null")
})

test_that("a new CRE label source can be dropped in", {
  register_module("labels", "two_groups", list(
    description = "test: promoter vs the rest", groups = c("Promoter", "Other"), ref = "Other",
    assign = function(cre) ifelse(cre$label_ENCODE == "PLS", "Promoter", "Other")))
  cfg <- sim_ready(sim_config(mode = "labels", n_windows = 150, max_iter = 5,
                              extra = list(states = list(label_source = "two_groups"))))
  out <- run_fit(cfg, "primary", 1)
  w <- data.table::fread(file.path(out, "w.tsv"))
  expect_equal(sort(unique(w$state)), c("Other", "Promoter"))
})

test_that("a changed window setting is caught before fitting", {
  f <- sim_config(n_windows = 60)
  cfg <- sim_ready(f)
  d <- readRDS(windows_file(cfg)); d$settings$fingerprint <- "something else"
  saveRDS(d, windows_file(cfg))
  expect_error(run_fit(cfg, "primary", 1), "differ from those the window file was built with")
})
