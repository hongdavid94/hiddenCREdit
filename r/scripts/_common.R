# _common.R -- sourced by every runner script: argument parsing and package loading.
# Arguments are --name value pairs (or bare flags); see each script's header.
#   --config <yaml>   run config (a path, or pkg:config/<name>.yaml for a bundled one, e.g. pkg:config/run_main_models.yaml)
#   --paths <yaml>    paths file merged over the config's paths (default: env CRE_MODEL_PATHS)
#   --model <name>    one model of a multi-model config (models: section), e.g. encode | kosoy | hidden
# The package is loaded with library() when installed, else with pkgload::load_all() on this repository
# (set CRE_MODEL_DEV=1 to force load_all).
parse_args <- function(a = commandArgs(trailingOnly = TRUE)) {
  out <- list(); i <- 1
  while (i <= length(a)) {
    if (startsWith(a[i], "--")) {
      k <- sub("^--", "", a[i])
      if (i < length(a) && !startsWith(a[i + 1], "--")) { out[[k]] <- a[i + 1]; i <- i + 2 } else { out[[k]] <- TRUE; i <- i + 1 }
    } else { out$positional <- c(out$positional, a[i]); i <- i + 1 }
  }
  out
}
script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
}
REPO <- normalizePath(file.path(script_dir(), ".."))
PKG <- unname(read.dcf(file.path(REPO, "DESCRIPTION"), "Package")[1, 1])   # the package name, read once
if (Sys.getenv("CRE_MODEL_DEV") != "1" && requireNamespace(PKG, quietly = TRUE)) {
  suppressPackageStartupMessages(library(PKG, character.only = TRUE))
} else {
  if (!requireNamespace("pkgload", quietly = TRUE)) stop("install the package (R CMD INSTALL ", REPO, ") or the pkgload package")
  pkgload::load_all(REPO, quiet = TRUE, export_all = FALSE)
}
NS <- asNamespace(PKG)                                                   # internal helpers: NS$windows_file(cfg)
suppressPackageStartupMessages(library(data.table))
ARGS <- parse_args()
resolve_config_arg <- function(x) {
  if (startsWith(x, "pkg:")) { p <- system.file(sub("^pkg:", "", x), package = PKG); if (!nzchar(p)) stop("not found: ", x); return(p) }
  if (!file.exists(x) && file.exists(file.path(REPO, x))) return(file.path(REPO, x))
  if (!file.exists(x) && file.exists(file.path(REPO, "..", x))) return(normalizePath(file.path(REPO, "..", x)))   # monorepo root (config/...)
  x
}
paths_arg <- function() if (!is.null(ARGS$paths)) resolve_config_arg(ARGS$paths) else Sys.getenv("CRE_MODEL_PATHS", "")
load_cfg <- function(config = ARGS$config, overrides = NULL, model = ARGS$model) {
  if (is.null(config)) stop("give --config <yaml>")
  read_config(resolve_config_arg(config), paths_file = paths_arg(), overrides = overrides, model = model)
}
NCORES <- as.integer(if (!is.null(ARGS$cores)) ARGS$cores else Sys.getenv("NSLOTS", "1"))
