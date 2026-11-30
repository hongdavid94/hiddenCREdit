<!-- Moved from the README on 2026-11-24. -->
# Renaming the package later

The package name is written in only a few places, so a rename is one find-and-replace over these files:
- `r/DESCRIPTION` (`Package:`) and `python/pyproject.toml` (`name`; the import name `hiddencredit` would change in `python/src/` too);
- `r/tests/testthat.R` (`library()` and `test_check()`);
- `README.md` (title, examples) and `docs/CHANGES.md`;
- the SCC example paths that contain the repository folder name: `config/paths_scc_example.yaml`, `r/inst/scc/*.qsub` (then re-sync the copies: `Rscript tools/sync_shared.R`).

Everything else is name-free:
- R code finds its own files with `pkg_file()` (`utils::packageName()`).
- Scripts read the name from `r/DESCRIPTION` once (`r/scripts/_common.R`).
- Environment variables use the neutral prefix `CRE_MODEL_` (`CRE_MODEL_PATHS`, `CRE_MODEL_DEV`).
- Configs refer to bundled files as `pkg:<path>`.
- No output file, column, class or option name contains the package name.

After the replace, run `roxygen2::roxygenise()` (it renames `man/<name>-package.Rd`) and rename the repository folder.
