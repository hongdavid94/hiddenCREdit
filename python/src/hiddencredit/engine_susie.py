"""engine_susie.py -- MODULE 5, engine "susie_rss": SuSiE-RSS per window on the same z, R and n as the Gaussian EM
(Python port of r/R/engine_susie.R). Backend: pure Python (susie.py, default; no R) or susieR via rpy2
(susie.backend: rpy2)."""
import math
import warnings

import numpy as np
import pandas as pd

from .ld import validate_window
from .susie import estimate_s_rss, fit_susie_rss
from .tableio import r_num2str, signif


def fit_susie_window(w, n=93, L=10, coverage=0.95, min_abs_corr=0.5, max_iter=100, estimate_s=True, prior_weights=None,
                     backend="python"):
    z = np.asarray(w["z"], float)
    R = np.asarray(w["R"], float)
    J = len(z)
    ok = validate_window(w)
    s_rss = math.nan
    if ok and estimate_s:
        try:
            s_rss = estimate_s_rss(z, R, n)
        except Exception:
            s_rss = math.nan
    err = ""
    warn = []
    fit = None
    if ok:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            try:
                fit = fit_susie_rss(z, R, n, backend=backend, L=min(L, J), coverage=coverage, min_abs_corr=min_abs_corr,
                                    max_iter=max_iter, prior_weights=prior_weights)
            except Exception as e:
                err = str(e)
            warn = list(dict.fromkeys(str(x.message)[:80] for x in wl))
    else:
        err = "validate_window failed"
    bad = fit is None
    pip = np.full(J, np.nan) if bad else np.asarray(fit["pip"], float)
    pm = np.full(J, np.nan) if bad else np.asarray(fit["post_mean"], float)
    psd = np.full(J, np.nan) if bad else np.asarray(fit["post_sd"], float)
    cs = [] if bad else fit["sets"]["cs"]
    csi = np.full(J, np.nan)
    for i, c in enumerate(cs):
        for j in c:
            if np.isnan(csi[j]):
                csi[j] = i + 1
    null_fit = (not bad) and float(np.max(pip)) < 1e-6
    lead = None if (bad or null_fit) else int(np.argmax(pip))
    V = None if bad else np.asarray(fit["V"], float)
    cre = dict(peak=w["peak"], chrom=w["chrom"], J=J, valid=ok, error=err, warnings=" | ".join(warn), null_fit=null_fit,
               lead_snp=None if lead is None else w["snp"][lead], lead_pip=math.nan if bad else float(np.max(pip)),
               n_cs=len(cs), cs_sizes=",".join(str(len(c)) for c in cs),
               cs_purity_min=",".join(r_num2str(signif(p[0], 3)) for p in fit["sets"]["purity"]) if (not bad and cs) else "",
               converged=None if bad else bool(fit["converged"]), niter=None if bad else int(fit["niter"]),
               V=None if bad else ",".join(r_num2str(signif(v, 4)) for v in V[V > 0]), s_rss=s_rss, max_abs_z=float(np.max(np.abs(z))))
    snp = pd.DataFrame(dict(peak=w["peak"], snp=w["snp"], **{"class": w["cls"]}, delta=w["delta"], z=z, pip=pip, cs=csi,
                            post_mean_beta=pm, post_sd_beta=psd))
    return cre, snp


def susie_prior_weights(cfg, w):
    pw = cfg["susie"].get("prior_weights")
    if pw is None or pw == "none":
        return None
    return np.array([float(pw.get(c, 1.0)) for c in w["cls"]])


def engine_susie_run(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke):
    sc = cfg["susie"]
    if cfg["states"]["mode"] != "none":
        print(f"engine susie_rss: states.mode = {cfg['states']['mode']} is ignored (SuSiE has no CRE states)")
    ia = sorted(list(tr) + list(te))
    n = float(cfg["likelihood"]["n_eff"]) if sc.get("use_n", True) else None
    if n is None:
        raise NotImplementedError("susie.use_n = false (z only) is not ported; give n")
    rows, snps = [], []
    for i in ia:
        w = d["wins"][i]
        c, s = fit_susie_window(w, n=n, L=int(sc["L"]), coverage=float(sc["coverage"]), min_abs_corr=float(sc["min_abs_corr"]),
                                max_iter=min(10, int(sc["max_iter"])) if smoke else int(sc["max_iter"]),
                                estimate_s=bool(sc.get("estimate_s_rss", True)), prior_weights=susie_prior_weights(cfg, w),
                                backend=sc.get("backend", "python"))
        rows.append(c)
        snps.append(s)
    cre = pd.DataFrame(rows)
    cre["split"] = ["test" if te_all[i] else "train" for i in ia]
    snp = pd.concat(snps, ignore_index=True)
    summ = dict(n_windows=len(cre), n_errors=int((cre["error"] != "").sum()), share_null_fit=float(cre["null_fit"].mean()),
                share_ge1_cs=float((cre["n_cs"] >= 1).mean()), share_ge2_cs=float((cre["n_cs"] >= 2).mean()),
                median_s_rss=float(np.nanmedian(cre["s_rss"])), L=int(sc["L"]), use_n=bool(sc.get("use_n", True)),
                prior_weights="none" if sc.get("prior_weights", "none") == "none" else "class")
    return dict(summary=summ, params=dict(susie=sc, n=n), tables={}, test_loglik=None, cre_states=cre, snp_posteriors=snp)


def register_builtin_susie():
    from .registry import register_module
    register_module("engine", "susie_rss", {"description": "SuSiE-RSS per window (L = 10, n = 93, estimate_s_rss); pure Python",
                                            "run": engine_susie_run, "always_posteriors": True})
