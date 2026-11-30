"""heldout.py -- MODULE 6: held-out chromosome results (Python port of r/R/heldout.R). One fit per model (hidden =
main, encode, kosoy, and the one-state baseline "none") x held-out chromosome (heldout.chrs), then heldout_results.tsv
with a paired bootstrap over CREs (R's RNG, so the intervals equal R's)."""
import math
import os

import numpy as np
import pandas as pd

from .config import read_config
from .outputs import best_fit_dir
from .rcompat import RRandom, quantile7, rsum
from .tableio import fread, fwrite
from .windows import load_windows

HELDOUT_COLS = ["model", "heldout_chr", "n_cre", "n_snp", "loglik_z", "loglik_fit_scale", "z_scale", "loglik_z_per_cre",
                "diff_z_vs_none", "diff_lo", "diff_hi", "diff_per_cre_vs_none", "loglik_tfgroup_z", "lead_agrees_top_z",
                "engine", "mode", "iterations", "converged", "fit"]


def heldout_tasks(config, paths_file=None, overrides=None, include_baseline=True):
    base = read_config(config, paths_file, overrides)
    models = list(base["model_names"]) + (["none"] if include_baseline and "none" not in base["model_names"] else [])
    chrs = [str(c) for c in base["heldout"]["chrs"]]
    rows = [dict(model=m, heldout_chr=c) for m in models for c in chrs]
    g = pd.DataFrame(rows)
    g.insert(0, "task", np.arange(1, len(g) + 1))
    g["split"] = "ho_" + g["heldout_chr"]
    return g


def boot_ci(x, B=1000, seed=1):
    x = np.asarray(x, float)
    if not len(x):
        return (math.nan, math.nan)
    rng = RRandom(seed)
    b = [rsum(x[rng.sample_int(len(x), len(x), replace=True) - 1]) for _ in range(B)]
    q = quantile7(b, [0.025, 0.975])
    return (q[0], q[1])


def run_heldout(config, tasks=None, steps=("fit", "outputs"), seeds=(1,), smoke=False, paths_file=None, overrides=None, cores=1):
    from .pipeline import run_fit
    g = heldout_tasks(config, paths_file, overrides)
    if "fit" in steps:
        todo = g if tasks is None else g[g["task"].isin(list(tasks))]
        for _, r in todo.iterrows():
            cfg = read_config(config, paths_file, overrides, model=r["model"])
            for s in seeds:
                run_fit(cfg, r["split"], s, smoke=smoke, posteriors=bool(cfg["heldout"].get("posteriors", True)), cores=cores)
    if "outputs" in steps:
        return heldout_results(config, g, smoke, paths_file, overrides)
    return g


def heldout_results(config, g, smoke=False, paths_file=None, overrides=None):
    import warnings
    cfgs = {m: read_config(config, paths_file, overrides, model=m) for m in dict.fromkeys(g["model"])}
    c1 = next(iter(cfgs.values()))
    d = load_windows(c1)
    od = os.path.join(c1["paths"]["table"], c1["run_name"] + ("_smoke" if smoke else ""))
    os.makedirs(od, exist_ok=True)
    J = dict(zip(d["cre"]["peak"], d["cre"]["J"]))
    topz = {w["peak"]: w["snp"][int(np.argmax(np.abs(w["z"])))] for w in d["wins"]}
    rows, tl = [], {}
    for _, r in g.iterrows():
        m = r["model"]
        cfg = cfgs[m]
        f = best_fit_dir(cfg, r["split"], smoke)
        if f is None or not os.path.exists(os.path.join(f, "test_loglik_per_cre.tsv.gz")):
            warnings.warn(f"no held-out fit for {m} / {r['heldout_chr']}")
            continue
        x = fread(os.path.join(f, "test_loglik_per_cre.tsv.gz"))
        x["peak"] = x["peak"].astype(str)
        s = fread(os.path.join(f, "summary.tsv"))
        tl[(m, r["heldout_chr"])] = x[["peak", "loglik", "loglik_z"]]
        lead = math.nan
        spf = os.path.join(f, "snp_posteriors.tsv.gz")
        if os.path.exists(spf):
            po = fread(spf)
            po["peak"] = po["peak"].astype(str)
            po = po[po["peak"].isin(set(x["peak"]))].copy()
            po["sc"] = po["pip"] if "pip" in po.columns else np.abs(po["post_mean_beta"] / np.maximum(po["post_sd_beta"], 1e-12))
            po = po.assign(_s=-po["sc"]).sort_values(["peak", "_s"], kind="stable")
            ld = po[~po["peak"].duplicated()]
            ok = [p in topz for p in ld["peak"]]
            lead = float(np.mean([l == topz[p] for p, l in zip(ld["peak"], ld["snp"]) if p in topz])) if any(ok) else math.nan
        rows.append(dict(model=m, heldout_chr=r["heldout_chr"], fit=os.path.basename(f), engine=cfg["engine"],
                         mode=cfg["states"]["mode"], z_scale=cfg["likelihood"]["z_scale"], n_cre=len(x),
                         n_snp=float(np.nansum([J.get(p, np.nan) for p in x["peak"]])), loglik_z=rsum(x["loglik_z"]),
                         loglik_fit_scale=rsum(x["loglik"]), loglik_z_per_cre=float(np.mean(x["loglik_z"])),
                         loglik_tfgroup_z=rsum(x["loglik_tfgroup"]) if "loglik_tfgroup" in x.columns else math.nan,
                         iterations=s["iterations"].iloc[0] if "iterations" in s.columns else None,
                         converged=s["converged"].iloc[0] if "converged" in s.columns else None, lead_agrees_top_z=lead))
    res = pd.DataFrame(rows)
    B, sd_ = int(c1["heldout"]["B"]), int(c1["heldout"].get("seed", 1))
    diffs = []
    for _, r in res.iterrows():
        r0, r1 = tl.get(("none", r["heldout_chr"])), tl.get((r["model"], r["heldout_chr"]))
        if r0 is not None and r1 is not None:
            mm = r1[["peak", "loglik_z"]].rename(columns={"loglik_z": "l1"}).merge(
                r0[["peak", "loglik_z"]].rename(columns={"loglik_z": "l0"}), on="peak").sort_values("peak", kind="stable")
            dd = (mm["l1"] - mm["l0"]).to_numpy()
            lo, hi = boot_ci(dd, B, sd_)
            diffs.append((rsum(dd), lo, hi, float(np.mean(dd))))
        else:
            diffs.append((math.nan,) * 4)
    res["diff_z_vs_none"], res["diff_lo"], res["diff_hi"], res["diff_per_cre_vs_none"] = (list(v) for v in zip(*diffs)) if diffs else ([], [], [], [])
    res = res[HELDOUT_COLS]
    fwrite(res, os.path.join(od, "heldout_results.tsv"))
    print("held-out results written to", os.path.join(od, "heldout_results.tsv"))
    return res
