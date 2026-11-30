"""pipeline.py -- the runner: one fit per (config, split, seed), written to <paths.fits>/<name>_<split>_seed<s>/
(Python port of run_fit() / run_pipeline() in r/R/run_pipeline.R; same files, same columns)."""
import math
import os
import pickle
import shutil
import time

import numpy as np
import pandas as pd

from .config import check_ld_filled, ensure_dirs, in_test, read_config, windows_file, windows_fingerprint, write_yaml
from .ld import validate_window
from .rcompat import RRandom
from .registry import get_module
from .tableio import fwrite
from .windows import build_windows, load_windows, save_windows


def fit_name(cfg, split, seed, smoke):
    return f"{cfg['name']}_{split}_seed{seed}{'_smoke' if smoke else ''}"


def run_fit(cfg, split="primary", seed=1, smoke=False, posteriors=False, cores=1):
    get_module("engine", cfg["engine"])
    check_ld_filled(cfg)
    ensure_dirs(cfg)
    impl = get_module("engine", cfg["engine"])
    if split not in cfg["split"]:
        raise ValueError(f"split '{split}' not defined in {cfg['config_file']}")
    name = fit_name(cfg, split, seed, smoke)
    out = os.path.join(cfg["paths"]["fits"], name)
    os.makedirs(out, exist_ok=True)
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {name} | engine {cfg['engine']} | cores {cores}", flush=True)
    shutil.copyfile(cfg["config_file"], os.path.join(out, "config_used.yaml"))
    write_yaml(cfg, os.path.join(out, "config_resolved.yaml"))
    wf = windows_file(cfg)
    if not os.path.exists(wf):
        raise FileNotFoundError(f"window file missing: {wf}; run the windows step first")
    d = load_windows(cfg)
    bad = [w["peak"] for w in d["wins"] if not validate_window(w)]
    if bad:
        raise ValueError(f"LD safeguard: {len(bad)} window(s) have undefined or invalid LD (first: {bad[0]}). Rebuild the windows.")
    if d["settings"].get("fingerprint") != windows_fingerprint(cfg):
        raise ValueError(f"the motif / ld / window / variants settings of {cfg['config_file']} differ from those the window "
                         "file was built with; rebuild it")
    te_all = in_test(d["cre"]["chrom"], d["cre"]["centre"], cfg["split"][split])
    tr = np.where(~te_all)[0]
    te = np.where(te_all)[0]
    if not len(te):
        raise ValueError(f"no test windows for split {split}")
    if smoke:
        rng = RRandom(1)                                   # R: set.seed(1); sort(sample(tr, ...)); sort(sample(te, ...))
        tr = np.sort(tr[rng.sample_int(len(tr), min(3000, len(tr))) - 1]) if len(tr) > 1 else tr
        te = np.sort(te[rng.sample_int(len(te), min(1000, len(te))) - 1]) if len(te) > 1 else te
    max_iter = 5 if smoke else int(cfg["fit"]["max_iter"])
    want_po = posteriors or bool(impl.get("always_posteriors"))
    t0 = time.time()
    r = impl["run"](d, cfg, list(tr), list(te), te_all, seed, cores, max_iter, want_po, smoke)
    mins = (time.time() - t0) / 60
    summ = dict(name=name, config=cfg["name"], config_file=cfg["config_file"], windows_id=d["settings"].get("windows_id"),
                split=split, test_chr=",".join(cfg["split"][split]["test_chr"]), seed=seed, smoke=smoke, engine=cfg["engine"],
                motif_cutoff=cfg["motif"]["cutoff"], ld=d["settings"].get("ld_tag"), **{"lambda": d["settings"].get("lambda")},
                n_train=len(tr), n_test=len(te))
    summ.update(r["summary"])
    summ["minutes"] = round(mins, 1)
    fwrite(pd.DataFrame([summ]), os.path.join(out, "summary.tsv"))
    params = r["params"]
    if isinstance(params, dict):
        params = dict(params, config=cfg, windows_id=d["settings"].get("windows_id"), windows_settings=d["settings"])
    with open(os.path.join(out, "params.pkl"), "wb") as fh:
        pickle.dump(params, fh)
    for nm, tab in r["tables"].items():
        fwrite(tab, os.path.join(out, f"{nm}.tsv"))
    if r.get("test_loglik") is not None:
        fwrite(r["test_loglik"], os.path.join(out, "test_loglik_per_cre.tsv.gz"))
    if r.get("cre_states") is not None:
        fwrite(r["cre_states"], os.path.join(out, "cre_states.tsv.gz"))
    sp = r.get("snp_posteriors")
    if sp is not None:
        fwrite(sp, os.path.join(out, "snp_posteriors.tsv.gz"))
        if "post_mean_beta" in sp.columns:                # |E[beta]| > 1 is impossible on the correlation scale
            fwrite(sp[np.abs(sp["post_mean_beta"]) > 1], os.path.join(out, "flags_large_effects.tsv"))
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] done", flush=True)
    return out


def run_pipeline(cfg, steps=("windows", "fit", "benchmark"), splits=("primary",), seeds=(1,), posteriors=True, **kw):
    if isinstance(cfg, str):
        cfg = read_config(cfg)
    if "motif" in steps:
        from .motif import run_motif_module
        run_motif_module(cfg)
    if "windows" in steps:
        save_windows(build_windows(cfg), cfg)
    if "fit" in steps:
        for sp in splits:
            for s in seeds:
                run_fit(cfg, sp, s, posteriors=posteriors, **kw)
    if "benchmark" in steps:
        from .benchmark import run_benchmark
        run_benchmark(cfg)
    return cfg
