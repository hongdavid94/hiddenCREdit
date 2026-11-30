"""benchmark.py -- MODULE 6 (benchmark): baselines, metrics, external-dataset hook and run_benchmark(). Python port of
r/R/benchmark.R (same definitions; the block bootstrap uses R's RNG)."""
import math
import os

import numpy as np
import pandas as pd

from .config import ensure_dirs, need_path
from .rcompat import RRandom, quantile7, rsum
from .registry import get_module, register_module
from .tableio import fread, fwrite


def lead_variants(pred, tol=1e-10):
    p = pd.DataFrame(pred)
    p = p[np.isfinite(p["score"])]
    mx = p.groupby("peak", sort=False)["score"].transform("max")
    return p[p["score"] >= mx - tol][["peak", "snp"]].reset_index(drop=True)


def top_variant_agreement(pred_leads, ref_leads, universe=None):
    pl, rl = pd.DataFrame(pred_leads), pd.DataFrame(ref_leads)
    rows = []
    for pk in dict.fromkeys(rl["peak"]):
        l = list(pl[pl.peak == pk]["snp"])
        r = set(rl[rl.peak == pk]["snp"])
        ev = True if universe is None else bool(r & set(universe[universe.peak == pk]["snp"]))
        rows.append(dict(peak=pk, n_lead=len(l), top_hit=float(np.mean([x in r for x in l])) if l else math.nan, evaluable=ev))
    per = pd.DataFrame(rows)
    per["top_hit_all"] = per["top_hit"].fillna(0.0)
    e = per[per.evaluable & per.top_hit.notna()]
    return dict(per_window=per, top_hit_all=float(per.top_hit_all.mean()), top_hit_evaluable=float(e.top_hit.mean()) if len(e) else math.nan,
                n_evaluable=len(e))


def rank_of_reference(pred, ref_leads):
    p = pd.DataFrame(pred).copy()
    p["rk"] = p.groupby("peak", sort=False)["score"].rank(method="min", ascending=False)
    m = pd.DataFrame(ref_leads).merge(p[["peak", "snp", "rk"]], on=["peak", "snp"], how="left")
    return m.groupby("peak", sort=True)["rk"].min().rename("rank").reset_index()


def credible_set(pip, coverage=0.95):
    pip = np.asarray(pip, float)
    o = np.argsort(-pip, kind="stable")
    k = int(np.where(np.cumsum(pip[o]) >= coverage)[0][0]) + 1
    return o[:k] + 1


def cs_jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if a else 0.0


def pip_vs_pp(pred, ref):
    m = pd.DataFrame(pred)[["peak", "snp", "pip"]].merge(pd.DataFrame(ref)[["peak", "snp", "PP"]], on=["peak", "snp"])
    if len(m) > 2:
        return pd.DataFrame(dict(n_pairs=[len(m)], pearson=[m.pip.corr(m.PP)], spearman=[m.pip.corr(m.PP, method="spearman")]))
    return pd.DataFrame(dict(n_pairs=[len(m)], pearson=[math.nan], spearman=[math.nan]))


def abf_pp(z, W=5.70):
    z = np.asarray(z, float)
    r = W / (W + 1)
    l = r * z ** 2 / 2
    e = np.exp(l - l.max())
    return e / e.sum()


def implied_abf_W(z, pp):
    z, pp = np.asarray(z, float), np.asarray(pp, float)
    ok = np.isfinite(z) & (pp > 0)
    if ok.sum() < 3 or np.var(z[ok] ** 2) == 0:
        return dict(W=math.nan, r2=math.nan)
    x = z[ok] ** 2 / 2
    y = np.log(pp[ok])
    r, a = np.polyfit(x, y, 1)
    r2 = 1 - np.sum((y - (a + r * x)) ** 2) / np.sum((y - y.mean()) ** 2)
    return dict(W=r / (1 - r), r2=r2)


def direction_concordance(pred_sign, obs_sign):
    a, b = np.asarray(pred_sign, float), np.asarray(obs_sign, float)
    ok = np.isfinite(a) & np.isfinite(b) & (a != 0) & (b != 0)
    return dict(n=int(ok.sum()), concordance=float(np.mean(np.sign(a[ok]) == np.sign(b[ok]))) if ok.any() else math.nan)


def heldout_difference(ll_fit, ll_ref, cre, block=5e6, B=500, rng=None):
    rng = rng or RRandom(1)
    x = pd.DataFrame(ll_fit)[["peak", "loglik_z", "loglik_tfgroup"]].rename(columns={"loglik_z": "l1", "loglik_tfgroup": "f1"}).merge(
        pd.DataFrame(ll_ref)[["peak", "loglik_z", "loglik_tfgroup"]].rename(columns={"loglik_z": "l0", "loglik_tfgroup": "f0"}), on="peak")
    x = x.sort_values("peak", kind="stable")
    c = pd.DataFrame(cre).set_index("peak")
    x["block"] = [f"{c.loc[p, 'chrom']}:{int(math.floor(c.loc[p, 'centre'] / block))}" for p in x["peak"]]
    bl = x.assign(d=x.l1 - x.l0, df=x.f1 - x.f0).groupby("block", sort=False)[["d", "df"]].sum().reset_index()
    bt = []
    for _ in range(B):
        i = rng.sample_int(len(bl), len(bl), replace=True) - 1
        bt.append((rsum(bl.d.to_numpy()[i]), rsum(bl.df.to_numpy()[i])))
    bt = np.array(bt)
    q = lambda v, p: math.nan if np.any(~np.isfinite(v)) else quantile7(v, p)[0]
    return pd.DataFrame([dict(n_test=len(x), loglik_test_z=rsum(x.l1), loglik_tfgroup_test_z=rsum(x.f1),
                              diff_vs_ref=rsum(x.l1 - x.l0), diff_lo=q(bt[:, 0], 0.025), diff_hi=q(bt[:, 0], 0.975),
                              diff_tfgroup_vs_ref=rsum(x.f1 - x.f0), diff_tfgroup_lo=q(bt[:, 1], 0.025), diff_tfgroup_hi=q(bt[:, 1], 0.975))])


def register_builtin_baselines():
    def _df(s):
        return pd.DataFrame(s)
    register_module("baseline", "top_z", dict(description="largest |z| in the window",
                                              lead=lambda s, **k: _df(s).assign(score=lambda x: np.abs(x.z))[["peak", "snp", "score"]]))
    register_module("baseline", "top_z_in_peak", dict(description="largest |z| inside the peak body",
                                                      lead=lambda s, **k: _df(s).assign(score=lambda x: np.where(x.in_peak, np.abs(x.z), -np.inf))[["peak", "snp", "score"]]))

    def abf(s, W=5.70, **k):
        x = _df(s)
        out = []
        for pk, g in x.groupby("peak", sort=False):
            pp = abf_pp(g.z, W)
            out.append(pd.DataFrame(dict(peak=pk, snp=g.snp.to_numpy(), score=pp, pip=pp)))
        return pd.concat(out, ignore_index=True)
    register_module("baseline", "abf", dict(description="single-causal ABF (W = 5.70)", lead=abf))
    register_module("baseline", "susie_noprior", dict(description="SuSiE-RSS without a TF prior (from a susie_rss fit)",
                                                      lead=lambda s, **k: _df(s).assign(score=lambda x: x.pip)[["peak", "snp", "score", "pip"]]))


def register_external_dataset(name, loader, description=""):
    return register_module("external", name, dict(load=loader, description=description))


def harmonize_alleles(ext, snps, keep_ambiguous=False):
    e = pd.DataFrame(ext).copy()
    if not {"chrom", "pos", "ref", "alt"} <= set(e.columns):
        e[["chrom", "pos", "ref", "alt"]] = e["snp_key"].str.split(":", expand=True)
    e["pos"] = e["pos"].astype(int)
    pair = lambda a, b: np.where(a < b, a + ":" + b, b + ":" + a)
    s = pd.DataFrame(dict(snp=pd.unique(pd.DataFrame(snps)["snp"])))
    s[["chrom", "pos", "m_ref", "m_alt"]] = s["snp"].str.split(":", expand=True)
    s["key"] = s.chrom + ":" + s.pos + ":" + pair(s.m_ref.to_numpy(), s.m_alt.to_numpy())
    e["key"] = e.chrom + ":" + e.pos.astype(str) + ":" + pair(e.ref.to_numpy(), e.alt.to_numpy())
    m = e.merge(s[["key", "snp", "m_ref", "m_alt"]], on="key")
    if not keep_ambiguous:
        m = m[~(m.m_ref + m.m_alt).isin(["AT", "TA", "CG", "GC"])]
    ea = m["effect_allele"] if "effect_allele" in m.columns else m["alt"]
    m["effect_alt"] = np.where(ea == m.m_alt, m.effect, np.where(ea == m.m_ref, -m.effect, np.nan))
    return m[m.effect_alt.notna()].reset_index(drop=True)


def benchmark_external(pred, ext):
    p = pd.DataFrame(pred).copy()
    if "beta" not in p.columns:
        p["beta"] = np.nan
    ld = lead_variants(p).assign(is_lead=True)
    p = p.merge(ld, on=["peak", "snp"], how="left")
    p["is_lead"] = p["is_lead"].fillna(False).astype(bool)
    e = pd.DataFrame(ext)
    m = p.merge(e[["snp", "effect_alt"]].assign(ext_lead=e["lead"] if "lead" in e.columns else np.nan), on="snp")
    dl = direction_concordance(m[m.is_lead].beta, m[m.is_lead].effect_alt)
    da = direction_concordance(m.beta, m.effect_alt)
    return pd.DataFrame([dict(n_variants_matched=len(m), n_leads_matched=int(m.is_lead.sum()), lead_direction_n=dl["n"],
                              lead_direction_concordance=dl["concordance"], all_direction_n=da["n"], all_direction_concordance=da["concordance"],
                              lead_is_external_lead=math.nan if m.ext_lead.isna().all() else float((m[m.is_lead].ext_lead == True).mean()))])  # noqa: E712


def read_kosoy_finemap(file, variants):
    fm = pd.read_csv(file, sep=r"\s+", na_values=["NA", "nan", "-nan"])
    fm.columns = ["chr", "peak", "order", "rsid", "nea", "ea", "direction", "PP"]
    bad = set(fm[fm.PP.isna()].peak)
    fm = fm[~fm.peak.isin(bad)].copy()
    va = pd.read_parquet(variants, columns=["snp", "chrom", "pos", "a1", "a2"]) if isinstance(variants, str) else pd.DataFrame(variants)
    pair = lambda a, b: np.where(a < b, a + ":" + b, b + ":" + a)
    va["ap"] = pair(va.a1.to_numpy(), va.a2.to_numpy())
    va = va[~va.duplicated(["snp", "ap"], keep=False)]
    fm["ap"] = pair(fm.nea.astype(str).to_numpy(), fm.ea.astype(str).to_numpy())
    fm = fm.merge(va[["snp", "ap", "pos", "chrom"]].rename(columns={"snp": "rsid"}), on=["rsid", "ap"], how="left")
    fm["key"] = [None if pd.isna(p) else f"{c}:{int(p)}:{a}" for c, p, a in zip(fm.chrom, fm.pos, fm.ap)]
    return fm[["peak", "rsid", "key", "PP"]]


def run_benchmark(cfg, fits=None):
    from .outputs import pair_key
    from .windows import load_windows, window_snps
    ensure_dirs(cfg)
    d = load_windows(cfg)
    snps = window_snps(d)
    methods = {}
    for b in cfg["benchmark"]["baselines"]:
        if b == "susie_noprior":
            continue
        methods[b] = get_module("baseline", b)["lead"](snps, W=float(cfg["benchmark"]["abf_W"]))
    fd = cfg["paths"]["fits"]
    dirs = fits if fits is not None else sorted(os.path.join(fd, x) for x in os.listdir(fd))
    for f in dirs:
        sf, sm = os.path.join(f, "snp_posteriors.tsv.gz"), os.path.join(f, "summary.tsv")
        if not (os.path.exists(sf) and os.path.exists(sm)):
            continue
        if str(fread(sm)["windows_id"].iloc[0]) != d["settings"]["windows_id"]:
            continue
        po = fread(sf)
        po["peak"] = po["peak"].astype(str)
        if "pip" in po.columns:
            methods[os.path.basename(f)] = pd.DataFrame(dict(peak=po.peak, snp=po.snp, score=po.pip, pip=po.pip, beta=po.post_mean_beta))
        else:
            methods[os.path.basename(f)] = pd.DataFrame(dict(peak=po.peak, snp=po.snp, beta=po.post_mean_beta,
                                                            score=np.abs(po.post_mean_beta / np.maximum(po.post_sd_beta, 1e-12))))
    ref, ref_name, ref_pp = None, None, None
    if d.get("truth") is not None:
        tv = d["truth"]["variants"]
        tv = tv[tv.active == True]  # noqa: E712
        mx = tv.groupby("peak", sort=False)["beta"].transform(lambda v: np.max(np.abs(v)))
        ref = tv[np.abs(tv.beta) >= mx - 1e-12][["peak", "snp"]]
        ref_name = "simulation truth (largest |beta|)"
    elif cfg["benchmark"].get("kosoy_finemap"):
        fm = read_kosoy_finemap(need_path(cfg, "kosoy_finemap"), need_path(cfg, "kosoy_variants"))
        snps["key"] = pair_key(snps.snp)
        fm = fm[fm.key.notna()].merge(snps[["peak", "key", "snp"]].drop_duplicates(), on=["peak", "key"])
        mx = fm.groupby("peak", sort=False)["PP"].transform("max")
        ref = fm[fm.PP >= mx * (1 - 1e-9)][["peak", "snp"]]
        ref_name = "Kosoy released fine-mapping (top PP)"
        ref_pp = fm[["peak", "snp", "PP"]]
    rows = []
    for m, p in methods.items():
        ld = lead_variants(p)
        row = dict(method=m, n_windows=p.peak.nunique(), n_with_lead=ld.peak.nunique())
        if ref is not None:
            a = top_variant_agreement(ld, ref, universe=p[["peak", "snp"]])
            rk = rank_of_reference(p, ref)
            row.update(reference=ref_name, n_reference=ref.peak.nunique(), top_hit_all=a["top_hit_all"],
                       top_hit_evaluable=a["top_hit_evaluable"], n_evaluable=a["n_evaluable"], median_rank_reference=float(np.nanmedian(rk["rank"])))
            if "pip" in p.columns and ref_pp is not None:
                row.update(pip_vs_pp(p, ref_pp).iloc[0].to_dict())
        rows.append(row)
    tab = pd.DataFrame(rows)
    ext = {}
    for e in cfg["benchmark"].get("external") or []:
        et = harmonize_alleles(get_module("external", e)["load"](cfg), snps)
        parts = []
        for m, p in methods.items():
            if "beta" not in p.columns:
                p = p.merge(snps[["peak", "snp", "z"]].rename(columns={"z": "beta"}), on=["peak", "snp"])
            parts.append(pd.concat([pd.DataFrame(dict(dataset=[e], method=[m])), benchmark_external(p, et)], axis=1))
        ext[e] = pd.concat(parts, ignore_index=True)
    tag = d["settings"]["windows_id"]
    fwrite(tab, os.path.join(cfg["paths"]["table"], f"benchmark_{tag}.tsv"))
    if ext:
        fwrite(pd.concat(ext.values(), ignore_index=True), os.path.join(cfg["paths"]["table"], f"benchmark_external_{tag}.tsv"))
    return dict(methods=tab, external=ext)
