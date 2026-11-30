# hiddenCREdit (Python)

The Python version of hiddenCREdit: same model, same configs (the shared `config/` of the repository), same outputs and
the same numbers as the R package in `../r` (the reference). No R is needed.

```bash
pip install "hiddenCREdit @ git+https://github.com/<user>/hiddenCREdit#subdirectory=python"
hiddencredit-run-models --config pkg:config/quickstart_simulated.yaml
```

Optional extras: `[rpy2]` (SuSiE via susieR), `[real]` (read Kosoy's .RDa), `[scan]` (the motif scanner).
See the top-level README and `docs/`.
