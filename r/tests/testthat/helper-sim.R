# Helpers for the tests: a config on simulated windows, written to a temporary folder.
sim_config <- function(dir = tempfile("pkgtest_"), engine = "gaussian_em", mode = "none", extra = list(),
                       n_windows = 300, J = 12, seed = 1, max_iter = 40) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  cfg <- list(name = paste0("sim_", engine, "_", mode), engine = engine,
              paths = list(root = dir, output = "output"),
              variants = list(source = "simulated"),
              simulation = list(n_windows = n_windows, J = J, seed = seed),
              likelihood = list(z_scale = "z"),
              states = list(mode = mode, K = 2, label_source = "encode"),
              label_sources = list(kosoy = list(table = "cres", id_column = "peak", column = "annotationSimple")),
              scale = list(covariates = c("openness")),
              prior = list(covariates = c("openness"), include_labels = FALSE),
              fit = list(max_iter = max_iter, tol = 1e-8),
              v1 = list(model = "M2s", K = 2, seeds = 1, max_iter = max_iter),
              split = list(primary = list(test_chr = c("chr8", "chr9"))))
  cfg <- merge_cfg(cfg, extra)
  f <- file.path(dir, paste0(cfg$name, ".yaml"))
  yaml::write_yaml(cfg, f)
  f
}

# build (once per config) and save the simulated window file; returns the config
sim_ready <- function(f) {
  cfg <- read_config(f)
  if (!file.exists(windows_file(cfg))) save_windows(build_windows(cfg, verbose = FALSE), cfg)
  cfg
}

auc <- function(score, truth) {
  r <- rank(score); n1 <- sum(truth); n0 <- sum(!truth)
  (sum(r[truth]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# a three-model config (hidden = main; encode / kosoy = comparisons) on simulated windows
sim_models_config <- function(dir = tempfile("pkgmodels_"), n_groups = 2, n_windows = 200, max_iter = 8, K = 2, half_bp = 2000) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  lab <- function(src) list(include = list(paste0("pkg:config/modules/cre/labels_", src, ".yaml")),
                            scale = list(covariates = c("openness", "label")), prior = list(covariates = "openness", include_labels = TRUE))
  cfg <- list(name = paste0("sim3_g", n_groups), engine = "gaussian_em", paths = list(root = dir, output = "output"),
              variants = list(source = "simulated"), window = list(half_bp = half_bp),
              simulation = list(n_windows = n_windows, J = 12, seed = 2, n_groups = n_groups),
              likelihood = list(z_scale = "correlation"), fit = list(max_iter = max_iter),
              label_sources = list(kosoy = list(table = "cres", id_column = "peak", column = "annotationSimple")),
              models = list(hidden = list(include = list("pkg:config/modules/cre/hidden.yaml"), states = list(K = K),
                                          scale = list(covariates = "openness"), prior = list(covariates = "openness", include_labels = FALSE)),
                            encode = lab("encode"), kosoy = lab("kosoy")),
              heldout = list(chrs = c("chr2", "chr3"), B = 200),
              split = list(primary = list(test_chr = c("chr8", "chr9"))))
  f <- file.path(dir, "three.yaml"); yaml::write_yaml(cfg, f); f
}
