"""ld.py -- MODULE 2 (LD): the R matrix of one window from 1000 Genomes genotypes, the undefined-LD safeguard, and the
null far-peak calibration that chooses the LD option. Python port of r/R/module_ld.R (same formulas and rules).

  cov_mix = sum_p w_p [C_p + (mu_p - mu_bar)(mu_p - mu_bar)'],  R = cov2cor(cov_mix),  R_lambda = (1 - lambda) R + lambda I
"""
import gzip
import math
import re

import numpy as np
import pandas as pd

from .rcompat import RRandom, quantile7
from .registry import register_module


def read_bed_rows(bed_file, rows, n):
    """Genotypes of 1-based .bim rows from a PLINK 1 .bed (SNP-major): variants x people, A1 dosage (NaN = missing)."""
    bpr = math.ceil(n / 4)
    lut = np.array([2.0, np.nan, 1.0, 0.0])
    out = np.full((len(rows), n), np.nan)
    with open(bed_file, "rb") as fh:
        for i, r in enumerate(rows):
            fh.seek(3 + (int(r) - 1) * bpr)
            b = np.frombuffer(fh.read(bpr), dtype=np.uint8).astype(int)
            g = np.stack([b % 4, (b // 4) % 4, (b // 16) % 4, (b // 64) % 4], axis=1).ravel()
            out[i, :] = lut[g[:n]]
    return out


def _cov_rows(X):
    """R's cov(t(X)): covariance between rows (n - 1 denominator)."""
    if X.shape[1] < 2:
        return np.full((X.shape[0], X.shape[0]), np.nan)
    return np.cov(X, ddof=1)


def cov2cor(S):
    Is = np.sqrt(1.0 / np.diag(S))
    r = Is[:, None] * S * Is[None, :]
    np.fill_diagonal(r, 1.0)
    return r


def _panel_freqs(G, panels, use):
    return np.column_stack([G[:, panels[p]].mean(axis=1) / 2 for p in use]).reshape(G.shape[0], len(use))


def maf_keep(G, panels, wts, maf_min, rule):
    use = [p for p in wts if wts[p] > 0]
    f = _panel_freqs(G, panels, use)
    if rule == "each_panel":
        return np.all(np.minimum(f, 1 - f) >= maf_min, axis=1)
    fm = f @ np.array([wts[p] for p in use])
    return np.minimum(fm, 1 - fm) >= maf_min


def mixture_ld(G, panels, wts, maf_min=0.01, rule="each_panel"):
    keep = maf_keep(G, panels, wts, maf_min, rule)
    if not keep.any():
        return dict(keep=keep, R=None)
    G = G[keep]
    use = [p for p in wts if wts[p] > 0]
    st = {p: (G[:, panels[p]].mean(axis=1), np.atleast_2d(_cov_rows(G[:, panels[p]]))) for p in use}
    mb = sum(wts[p] * st[p][0] for p in use)
    S = sum(wts[p] * (st[p][1] + np.outer(st[p][0] - mb, st[p][0] - mb)) for p in use)
    ok = np.diag(S) > 1e-12
    if not ok.all():
        idx = np.where(keep)[0]
        keep[idx[~ok]] = False
        S = S[np.ix_(ok, ok)]
    if not ok.any():
        return dict(keep=keep, R=None)
    return dict(keep=keep, R=cov2cor(S))


def all_ld(G, maf_min=0.01):
    f = G.mean(axis=1) / 2
    keep = np.minimum(f, 1 - f) >= maf_min
    if not keep.any():
        return dict(keep=keep, R=None)
    G = G[keep]
    return dict(keep=keep, R=np.ones((1, 1)) if G.shape[0] == 1 else np.corrcoef(G))


def shrink_ld(R, lam):
    return (1 - lam) * R + lam * np.eye(R.shape[0])


def ld_full(J, g_ok, G, panels, wts, maf_min, all_people=False):
    """LD of one window under the keep_all rule (g_ok: 0-based indices of the variants with genotypes)."""
    R = np.eye(J)
    ld_ok = np.zeros(J, bool)
    defined = np.zeros(J, bool)
    g_ok = np.asarray(g_ok, int)
    if len(g_ok):
        if all_people:
            fm = G.mean(axis=1) / 2
        else:
            use = [p for p in wts if wts[p] > 0]
            fm = _panel_freqs(G, panels, use) @ np.array([wts[p] for p in use])
        defined[g_ok] = (fm > 1e-9) & (fm < 1 - 1e-9)
        ld = all_ld(G, maf_min) if all_people else mixture_ld(G, panels, wts, maf_min, "mixture")
        if ld["R"] is not None:
            k = g_ok[ld["keep"]]
            R[np.ix_(k, k)] = ld["R"]
            ld_ok[k] = True
    return dict(R=R, ld_ok=ld_ok, defined=defined)


def validate_window(w):
    """The LD safeguard: R is J x J, finite, symmetric, unit diagonal, PSD (min eigenvalue > -1e-8); z finite."""
    R = w.get("R")
    z = np.asarray(w.get("z"), float)
    J = len(z)
    if J < 1 or R is None:
        return False
    R = np.asarray(R, float)
    if R.ndim != 2 or R.shape != (J, J) or not np.all(np.isfinite(R)) or not np.all(np.isfinite(z)):
        return False
    if not _is_symmetric(R, 1e-8):
        return False
    if np.any(np.abs(np.diag(R) - 1) > 1e-6):
        return False
    return J == 1 or float(np.linalg.eigvalsh(R).min()) > -1e-8


def _is_symmetric(R, tol):
    """R's isSymmetric(R, tol): all.equal(R, t(R), tolerance = tol) (mean relative difference)."""
    xy = float(np.mean(np.abs(R - R.T)))
    xn = float(np.mean(np.abs(R)))
    if math.isfinite(xn) and xn > tol:
        xy = xy / xn
    return xy <= tol


def ld_window_from_genotypes(g, G0, panels, wts, cfg, mk_win, window_ld=None):
    """The per-window genotype step of the window build. g: the window's rows (DataFrame with snp_key, alt, row, A1);
    G0: dict row -> dosage vector."""
    opt = cfg["ld"]["option"]
    keep_all = cfg["ld"]["maf_rule"] == "keep_all"
    g = g[~g["snp_key"].duplicated()].reset_index(drop=True)
    gi = np.where(g["row"].notna())[0]
    G = np.array([G0[int(r)] for r in g["row"].iloc[gi]], float).reshape(len(gi), -1) if len(gi) else np.zeros((0, 0))
    if len(gi):
        mu = np.nanmean(G, axis=1)
        mi = np.where(np.isnan(G))
        G[mi] = mu[mi[0]]
        flip = (g["A1"].iloc[gi].to_numpy() != g["alt"].iloc[gi].to_numpy())
        G[flip] = 2 - G[flip]
    if keep_all:
        lf = (window_ld or (lambda *a: ld_full(*a, all_people=(opt == "ALL"))))(len(g), gi, G, panels, wts, cfg["ld"]["maf_min"])
        k = np.where(lf["defined"])[0]
        if not len(k):
            return None
        return mk_win(g.iloc[k].reset_index(drop=True), lf["R"][np.ix_(k, k)], lf["ld_ok"][k])
    ld = all_ld(G, cfg["ld"]["maf_min"]) if opt == "ALL" else mixture_ld(G, panels, wts, cfg["ld"]["maf_min"], cfg["ld"]["maf_rule"])
    if ld["R"] is None:
        return None
    return mk_win(g[ld["keep"]].reset_index(drop=True), ld["R"], np.ones(int(ld["keep"].sum()), bool))


def register_builtin_ld():
    register_module("ld", "mixture", {"description": "weighted EUR/AMR/AFR cohort LD with the between-panel mean term",
                                      "window_ld": lambda J, g_ok, G, panels, wts, maf_min: ld_full(J, g_ok, G, panels, wts, maf_min, False)})
    register_module("ld", "ALL", {"description": "plain correlation over every unrelated 1000 Genomes person",
                                  "window_ld": lambda J, g_ok, G, panels, wts, maf_min: ld_full(J, g_ok, G, panels, wts, maf_min, True)})


# ================================================================================================ LD selection
def ld_options_default():
    opts = pd.DataFrame(dict(option=["AMR100", "EUR50_AMR50", "EUR50_AFR50", "AMR50_AFR50", "EUR33_AMR33_AFR33",
                                     "EUR50_AMR25_AFR25", "EUR25_AMR50_AFR25", "EUR25_AMR25_AFR50"],
                             w_EUR=[0, 1 / 2, 1 / 2, 0, 1 / 3, 1 / 2, 1 / 4, 1 / 4],
                             w_AMR=[1, 1 / 2, 0, 1 / 2, 1 / 3, 1 / 4, 1 / 2, 1 / 4],
                             w_AFR=[0, 0, 1 / 2, 1 / 2, 1 / 3, 1 / 4, 1 / 4, 1 / 2]))
    return pd.concat([opts, pd.DataFrame(dict(option=["IDENTITY"], w_EUR=[np.nan], w_AMR=[np.nan], w_AFR=[np.nan]))],
                     ignore_index=True)


LD_LAMBDAS_DEFAULT = [0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1]


def ld_weights_from_option(option):
    w = {"EUR": 0.0, "AMR": 0.0, "AFR": 0.0}
    for p in w:
        m = re.search(p + r"([0-9]+)", option)
        if m:
            w[p] = 1 / 3 if m.group(1) == "33" else float(m.group(1)) / 100
    s = sum(w.values())
    if s <= 0:
        raise ValueError(f"not a mixture option: {option}")
    return {k: v / s for k, v in w.items()}


def ld_calib_window(G, z, panels, opts=None, lambdas=None):
    """Null log-likelihood statistics of one window for every LD option and lambda (z: J x P null vectors)."""
    from scipy.stats import chi2
    opts = ld_options_default() if opts is None else opts
    lambdas = LD_LAMBDAS_DEFAULT if lambdas is None else lambdas
    st = {p: (G[:, ix].mean(axis=1), np.atleast_2d(_cov_rows(G[:, ix]))) for p, ix in panels.items()}
    res = []
    for o in range(len(opts)):
        if opts["option"].iloc[o] == "IDENTITY":
            R = np.eye(G.shape[0])
        else:
            wv = {"EUR": opts["w_EUR"].iloc[o], "AMR": opts["w_AMR"].iloc[o], "AFR": opts["w_AFR"].iloc[o]}
            mb = sum(wv[p] * st[p][0] for p in st)
            S = sum(wv[p] * (st[p][1] + np.outer(st[p][0] - mb, st[p][0] - mb)) for p in st)
            R = cov2cor(S)
        ev, vec = np.linalg.eigh(R)
        ev, vec = ev[::-1], vec[:, ::-1]
        pr = (vec.T @ z) ** 2
        for lam in lambdas:
            dd = (1 - lam) * ev + lam
            k = ev > 1e-6 if lam == 0 else np.ones(len(dd), bool)
            T = (pr[k] / dd[k][:, None]).sum(axis=0)
            df = int(k.sum())
            p = chi2.sf(T, df)
            ll = -0.5 * (T + np.log(dd[k]).sum() + df * math.log(2 * math.pi))
            res.append(pd.DataFrame(dict(o=o + 1, **{"lambda": lam}, T=T, df=df, ll=ll, p05=p < 0.05, p001=p < 0.001)))
    return pd.concat(res, ignore_index=True)


def ld_null_extract(chromosome, windows_snps, far_pairs, caqtl_file, chunk=5_000_000):
    """Null tests (window variants vs far peaks) of one chromosome from Kosoy's caQTL file (z oriented to ALT)."""
    CHR = str(chromosome).replace("chr", "")
    ws = windows_snps[windows_snps["chrom"] == f"chr{CHR}"][["peak", "pos", "ref", "alt", "snp_key"]].rename(columns={"peak": "window"})
    far = far_pairs[far_pairs["window"].isin(set(ws["window"]))][["window", "far_peak", "bin"]]
    pos = set(ws["pos"]); farset = set(far["far_peak"])
    out = []
    cols = ["chr", "start0", "pos", "snp", "a1", "a2", "peak", "beta", "se", "z"]
    for ch in pd.read_csv(caqtl_file, sep="\t", header=None, names=cols, usecols=["pos", "a1", "a2", "peak", "z"],
                          chunksize=chunk, dtype={"pos": np.int64, "a1": str, "a2": str, "peak": str, "z": np.float64}):
        ch = ch[ch["pos"].isin(pos) & ch["peak"].isin(farset)]
        if not len(ch):
            continue
        m = ch.merge(ws, on="pos")
        m = m[((m.a1 == m.ref) & (m.a2 == m.alt)) | ((m.a1 == m.alt) & (m.a2 == m.ref))]
        m = m.merge(far, left_on=["window", "peak"], right_on=["window", "far_peak"])
        m["z_alt"] = np.where(m.a2 == m.alt, m.z, -m.z)
        out.append(m[["window", "far_peak", "bin", "snp_key", "z_alt"]])
    if not out:
        return pd.DataFrame(columns=["window", "far_peak", "bin", "snp_key", "z_alt"])
    return pd.concat(out, ignore_index=True).drop_duplicates(["window", "far_peak", "snp_key"])


def ld_summarize_calibration(d, B=500, ref="AMR100", seed=1):
    """Summary of the calibration rows; block bootstrap with R's RNG (sample(blocks, replace = TRUE))."""
    d = pd.DataFrame(d)
    by = ["option", "w_EUR", "w_AMR", "w_AFR", "lambda"]
    tot = d.groupby(by, sort=False, dropna=False).apply(lambda x: pd.Series(dict(
        n_vec=x.n_vec.sum(), inflation=x.sum_T.sum() / x.sum_df.sum(), p05=x.n_p05.sum() / x.n_vec.sum(),
        p001=x.n_p001.sum() / x.n_vec.sum(), ll_per_vec=x.sum_ll.sum() / x.n_vec.sum())), include_groups=False).reset_index()
    blk = d.groupby(["block", "option", "lambda"], sort=False).agg(T=("sum_T", "sum"), df=("sum_df", "sum"),
                                                                  ll=("sum_ll", "sum"), n=("n_vec", "sum")).reset_index()
    bl = list(dict.fromkeys(blk["block"]))
    rng = RRandom(seed)
    reps = []
    for i in range(B):
        s = [bl[j - 1] for j in rng.sample_int(len(bl), len(bl), replace=True)]
        cnt = pd.Series(s).value_counts().rename("N").rename_axis("block").reset_index()
        x = blk.merge(cnt, on="block")
        x["Tn"] = x["T"] * x["N"]; x["dfn"] = x["df"] * x["N"]; x["lln"] = x["ll"] * x["N"]; x["nn"] = x["n"] * x["N"]
        g = x.groupby(["option", "lambda"], sort=False).agg(Tn=("Tn", "sum"), dfn=("dfn", "sum"), lln=("lln", "sum"), nn=("nn", "sum")).reset_index()
        g["infl"] = g.Tn / g.dfn
        g["llv"] = g.lln / g.nn
        g["rep"] = i + 1
        reps.append(g[["option", "lambda", "infl", "llv", "rep"]])
    bt = pd.concat(reps, ignore_index=True)
    rf = bt[bt.option == ref][["lambda", "rep", "llv"]].rename(columns={"llv": "ref_llv"})
    bt = bt.merge(rf, on=["lambda", "rep"], how="left")
    bt["dd"] = bt.llv - bt.ref_llv
    ci = bt.groupby(["option", "lambda"], sort=False).apply(lambda x: pd.Series(dict(
        infl_lo=quantile7(x.infl, 0.025)[0], infl_hi=quantile7(x.infl, 0.975)[0], dll_vs_ref=float(np.median(x.dd)),
        dll_lo=quantile7(x.dd, 0.025)[0], dll_hi=quantile7(x.dd, 0.975)[0])), include_groups=False).reset_index()
    tot = tot.merge(ci, on=["option", "lambda"], how="left")
    tot = tot[["option", "w_EUR", "w_AMR", "w_AFR", "lambda", "n_vec", "ll_per_vec", "dll_vs_ref", "dll_lo", "dll_hi",
               "inflation", "infl_lo", "infl_hi", "p05", "p001"]]
    cand = tot[(tot["lambda"] > 0) & (tot.option != "IDENTITY")]
    overall = cand.loc[cand.ll_per_vec.idxmax()]
    return dict(all=tot.sort_values(["lambda", "ll_per_vec"], ascending=[True, False]).reset_index(drop=True), overall=overall)
