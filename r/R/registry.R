# ==========================================================================================================
# registry.R -- the module registry: every swappable piece of the pipeline is a named implementation.
#
# Module kinds (see docs/modules.md for the input/output contract of each):
#   motif      module 1  motif scan             (built in: "jaspar_scan")
#   ld         module 2  LD for one window      (built in: "mixture", "ALL")
#   variants   module 3  which variants enter a window (built in: "kosoy_all", "simulated", "exchange")
#   labels     module 4  CRE label source       (built in: "encode5")
#   states     module 4  CRE-state setting      (built in: "labels", "programs", "none")
#   engine     module 5  effect engine          (built in: "gaussian_em" = model.v1, "susie_rss")
#   baseline   module 6  benchmark baselines    (built in: "top_z", "top_z_in_peak", "abf", "susie_noprior")
#   external   module 6  external datasets      (none built in; register a loader, see register_external_dataset)
#
# A config selects an implementation by name. To add one, call register_module() (for example in a script, before
# run_pipeline()); nothing else in the package has to change.
# ==========================================================================================================

.registry <- new.env(parent = emptyenv())

MODULE_KINDS <- c("motif", "ld", "variants", "labels", "states", "engine", "baseline", "external")

#' Register a module implementation
#'
#' Adds (or replaces) one implementation of a pipeline module. A config then selects it by name.
#'
#' @param kind Module kind: one of "motif", "ld", "variants", "labels", "states", "engine", "baseline", "external".
#' @param name Name used in the config (for example \code{engine: my_engine}).
#' @param impl A list of functions and fields. The required fields depend on the kind; see \code{docs/modules.md}.
#'   Every implementation should carry a one-line \code{description}.
#' @param overwrite Replace an existing implementation of the same name (default TRUE).
#' @return Invisibly, the implementation.
#' @export
register_module <- function(kind, name, impl, overwrite = TRUE) {
  kind <- match.arg(kind, MODULE_KINDS)
  if (!is.list(impl)) stop("impl must be a list (of functions and fields)")
  req <- MODULE_REQUIRED[[kind]]
  miss <- setdiff(req, names(impl))
  if (length(miss)) stop("a '", kind, "' implementation needs: ", paste(miss, collapse = ", "))
  if (is.null(.registry[[kind]])) .registry[[kind]] <- list()
  if (!overwrite && !is.null(.registry[[kind]][[name]])) stop(kind, " '", name, "' is already registered")
  reg <- .registry[[kind]]; reg[[name]] <- impl; .registry[[kind]] <- reg
  invisible(impl)
}

# required fields per kind (the contract; documented in docs/modules.md)
MODULE_REQUIRED <- list(
  motif    = c("run", "files"),                 # run(cfg, dry_run) ; files(cfg) -> named file paths of the outputs
  ld       = c("window_ld"),                    # window_ld(J, g_ok, G, panels, wts, maf_min) -> list(R, ld_ok, defined)
  variants = c("load"),                         # load(cfg) -> data.table of window variants
  labels   = c("groups", "ref", "assign"),      # assign(cre) -> label per CRE (one of groups)
  states   = c("check"),                        # check(cfg) -> cfg (validated, defaults resolved)
  engine   = c("run"),                          # run(d, cfg, tr, te, seed, cores, max_iter, posteriors) -> list (see run_fit)
  baseline = c("lead"),                         # lead(snps, ...) -> data.table(peak, snp, score, is_lead)
  external = c("load"))                         # load(...) -> data.table in the external schema

#' Get a registered module implementation
#' @param kind Module kind (see \code{register_module}).
#' @param name Implementation name.
#' @return The implementation (a list).
#' @export
get_module <- function(kind, name) {
  kind <- match.arg(kind, MODULE_KINDS)
  impl <- .registry[[kind]][[name]]
  if (is.null(impl))
    stop("no ", kind, " implementation named '", name, "'. Registered: ",
         paste(names(.registry[[kind]]), collapse = ", "), call. = FALSE)
  impl
}

#' List registered module implementations
#' @param kind Optional module kind; NULL lists every kind.
#' @return A data.frame with columns kind, name, description.
#' @export
list_modules <- function(kind = NULL) {
  kinds <- if (is.null(kind)) MODULE_KINDS else match.arg(kind, MODULE_KINDS)
  rows <- lapply(kinds, function(k) {
    reg <- .registry[[k]]
    if (!length(reg)) return(NULL)
    data.frame(kind = k, name = names(reg),
               description = vapply(reg, function(x) if (is.null(x$description)) "" else x$description, ""),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) data.frame(kind = character(0), name = character(0), description = character(0)) else out
}
