"""outputs.py -- MODULE 6 (benchmark-friendly outputs) for a multi-model run (hidden = main; encode / kosoy =
comparisons) and run_models(), the runner that fits every model of one config side by side. Python port of
r/R/outputs.R: the same files, columns, column order and row order. Data dictionary: docs/outputs.md.
"""
import math
import os
import pickle
import re

import numpy as np
import pandas as pd

from .config import in_test, read_config, windows_id
from .registry import get_module
from .tableio import fread, fwrite
from .windows import build_windows, load_windows, save_windows, window_snps


# ---- run several models of one config -----------------------------------------------------------------------
def model_configs(config, models=None, paths_file=None, overrides=None):
    base = read_config(config, paths_file, overrides)
    models = list(models) if models else base["model_names"]
    if not models:
        raise ValueError(f"the config has no models: section: {config}")
    cfgs = {m: read_config(config, paths_file, overrides, model=m) for m in models}
    if len(set(windows_id(c) for c in cfgs.values())) > 1:
        raise ValueError("the models of one run must share the motif / ld / window / variants settings (one window file)")
    return cfgs


def finemap_config(config, paths_file=None, overrides=None):
    base = read_config(config, paths_file, overrides)
    fm = base["outputs"].get("finemap")
    if fm is False or fm is None:
        return None
    return read_config(config, paths_file, overrides, model="finemap")


def run_models(config, models=None, steps=("windows", "fit", "outputs"), split="primary", seeds=(1,), smoke=False,
               paths_file=None, overrides=None, cores=1):
    from .pipeline import run_fit
    fit_fm = models is None or "finemap" in models
    cfgs = model_configs(config, [m for m in (models or []) if m != "finemap"] or None, paths_file, overrides)
    cfg_fm = finemap_config(config, paths_file, overrides)
    first = next(iter(cfgs.values()))
    if "windows" in steps:
        save_windows(build_windows(first), first)
    if "fit" in steps:
        if not (models is not None and list(models) == ["finemap"]):
            for m, c in cfgs.items():
                for s in seeds:
                    run_fit(c, split, s, smoke=smoke, posteriors=True, cores=cores)
        if fit_fm and cfg_fm is not None:
            run_fit(cfg_fm, split, 1, smoke=smoke, posteriors=True, cores=cores)
    if "outputs" in steps:
        write_model_outputs(cfgs, split=split, smoke=smoke, finemap_cfg=cfg_fm)
    return cfgs


def best_fit_dir(cfg, split, smoke=False):
    pat = re.compile("^" + re.escape(cfg["name"]) + "_" + re.escape(split) + "_seed[0-9]+" + ("_smoke" if smoke else "") + "$")
    fd = cfg["paths"]["fits"]
    if not os.path.isdir(fd):
        return None
    dd = sorted(os.path.join(fd, x) for x in os.listdir(fd) if pat.match(x) and os.path.exists(os.path.join(fd, x, "summary.tsv")))
    if not dd:
        return None
    ll = []
    for x in dd:
        s = fread(os.path.join(x, "summary.tsv"))
        ll.append(float(s["loglik_train"].iloc[0]) if "loglik_train" in s.columns and pd.notna(s["loglik_train"].iloc[0]) else -math.inf)
    return dd[int(np.argsort(-np.array(ll), kind="stable")[0])]


def _load_params(f):
    with open(os.path.join(f, "params.pkl"), "rb") as fh:
        return pickle.load(fh)


# ---- (a) state x TF-group effects ------------------------------------------------------------------------------
def effects_table(model, par, cre_states, d, tr_peaks):
    """theta_se_complete: the complete-data SE. It ignores the uncertainty in the CRE states and in beta, so it is too
    narrow (a refit-based block bootstrap is a TODO: outputs.theta_bootstrap)."""
    P = par["P"]
    cls = par["classes"]
    W, TH = par["w"], par["theta"]
    med_s = float(np.median(par["s_train"]))
    rho = par["theta_rho"] if math.isfinite(par["theta_rho"]) else 0.0
    rows = []
    for p in range(P):
        for c in range(len(cls)):
            isg = cls[c] in par["tf_groups"]
            w = W[p, c]
            info = par["C1_pc"][p, c] if par.get("C1_pc") is not None else math.nan
            se = 1 / math.sqrt(info / w + rho) if (isg and info > 0) else math.nan
            rows.append(dict(state=par["state_names"][p], **{"class": cls[c]}, w=w, theta=TH[p, c] if isg else math.nan,
                             theta_se_complete=se, state_type={"labels": "label", "programs": "hidden"}.get(par["mode"], "nonnull"),
                             is_grp=isg, n_snps_soft=par["N_pc"][p, c] if par.get("N_pc") is not None else math.nan))
    cnt = {}
    trs = set(tr_peaks)
    pcol = "p_null" if "p_null" in cre_states.columns else "p_state0"
    p0 = dict(zip(cre_states["peak"], cre_states[pcol]))
    for w in d["wins"]:
        if w["peak"] not in trs or w["peak"] not in p0:
            continue
        for c in w["cls"]:
            cnt[c] = cnt.get(c, 0.0)
        u, k = np.unique(np.asarray(w["cls"], dtype=object), return_counts=True)
        for c, n in zip(u, k):
            cnt[c] += n * p0[w["peak"]]
    null = [dict(state="null", **{"class": c}, w=0.0, theta=math.nan, theta_se_complete=math.nan, state_type="null",
                 is_grp=c in par["tf_groups"], n_snps_soft=cnt.get(c, 0.0)) for c in cls]
    out = pd.DataFrame(null + rows)
    out["model"] = model
    out["class_type"] = np.where(out["is_grp"], "tf_group", "non_motif")
    out["is_reference_class"] = out["class"] == par["ref_class"]
    nc = dict(zip(cls, par["n_c"]))
    out["n_snps_train"] = [nc[c] for c in out["class"]]
    out["sigma2_at_median_s"] = out["w"] * med_s
    out["median_s_cre"] = med_s
    out["theta_lo_complete"] = out["theta"] - 1.96 * out["theta_se_complete"]
    out["theta_hi_complete"] = out["theta"] + 1.96 * out["theta_se_complete"]
    out["theta_sign"] = [None if pd.isna(t) else int(np.sign(t)) for t in out["theta"]]
    out["theta_signif_complete"] = out["theta_se_complete"].notna() & (np.abs(out["theta"] / out["theta_se_complete"]) > 1.96)
    out["theta_se_method"] = "complete-data (ignores state and beta uncertainty: too narrow)"
    out = out.rename(columns={"class": "tf_group"})
    return out[["model", "state", "state_type", "tf_group", "class_type", "is_reference_class", "n_snps_soft", "n_snps_train", "w",
                "sigma2_at_median_s", "median_s_cre", "theta", "theta_se_complete", "theta_lo_complete", "theta_hi_complete",
                "theta_sign", "theta_signif_complete", "theta_se_method"]]


# ---- agreement measures --------------------------------------------------------------------------------------
def cluster_agreement(a, b):
    a = pd.Series(a, dtype=object)
    b = pd.Series(b, dtype=object)
    ok = a.notna().to_numpy() & b.notna().to_numpy()
    a, b = a[ok].astype(str).to_numpy(), b[ok].astype(str).to_numpy()
    n = len(a)
    if n < 2:
        return dict(ari=math.nan, nmi=math.nan)
    tab = pd.crosstab(a, b).to_numpy().astype(float)
    ch2 = lambda x: float(np.sum(x * (x - 1) / 2))
    sij, sa, sb = ch2(tab), ch2(tab.sum(axis=1)), ch2(tab.sum(axis=0))
    tot = n * (n - 1) / 2
    ex = sa * sb / tot
    mx = (sa + sb) / 2
    ari = math.nan if mx == ex else (sij - ex) / (mx - ex)
    p = tab / n
    pa, pb = p.sum(axis=1), p.sum(axis=0)
    nz = p > 0
    mi = float(np.sum(p[nz] * np.log(p[nz] / np.outer(pa, pb)[nz])))
    h = lambda q: -float(np.sum(q[q > 0] * np.log(q[q > 0])))
    den = (h(pa) + h(pb)) / 2
    return dict(ari=ari, nmi=mi / den if den > 0 else math.nan)


def cre_annotation(cfg, cre):
    import warnings
    out = pd.DataFrame(dict(peak=cre["peak"].to_numpy()))
    for src in ("encode", "kosoy"):
        try:
            lab = get_module("labels", src)
        except ValueError:
            continue
        try:
            raw, grp = lab["raw"](cre), lab["assign"](cre)
        except Exception as e:
            warnings.warn(f"label source {src}: {e}")
            raw = grp = [None] * len(cre)
        out[f"label_{src}_raw"] = raw
        out[f"label_{src}"] = grp
    if "distanceToTSS" in cre.columns:
        tss = cre["distanceToTSS"].astype(float).to_numpy()
    elif cfg["paths"].get("kosoy_peakinfo") and os.path.exists(cfg["paths"]["kosoy_peakinfo"]):
        pi = pd.read_csv(cfg["paths"]["kosoy_peakinfo"], usecols=["PeakID", "distanceToTSS"])
        m = dict(zip(pi.PeakID.astype(str), pi.distanceToTSS))
        tss = np.array([m.get(p, np.nan) for p in cre["peak"]], float)
    else:
        tss = np.full(len(cre), np.nan)
    out["distance_to_tss"] = tss
    return out


# ---- (b) hidden-state interpretation -------------------------------------------------------------------------
def _top(v, nm, k=3, abs_=False):
    key = -(np.abs(v) if abs_ else v)
    o = np.argsort(key, kind="stable")[:min(k, len(v))]
    from .tableio import r_num2str, signif
    return "; ".join(f"{nm[i]} ({r_num2str(signif(float(v[i]), 3))})" for i in o)


def hidden_state_tables(model, par, cs, ann, cre):
    pc = [c for c in cs.columns if re.fullmatch(r"p_state[0-9]+", c)]
    K = len(pc) - 1
    Pm = cs[pc].to_numpy(float)
    mapv = np.argmax(Pm, axis=1)
    sn = ["null"] + list(par["state_names"])
    x = cs[["peak", "s_r"] + pc].merge(cre[["peak", "openness", "in_peak_share"]], on="peak")
    x = x.merge(ann, on="peak", how="left")
    x = x.sort_values("peak", kind="stable").reset_index(drop=True)     # data.table merge sorts by the key
    Px = x[pc].to_numpy(float)
    mapx = np.argmax(Px, axis=1)
    grp = list(par["tf_groups"])
    gi = [par["classes"].index(g) for g in grp]
    summ = []
    dist = x["distance_to_tss"].to_numpy(float)
    for k in range(K + 1):
        p = Px[:, k]
        h = mapx == k

        def wm(v):
            v = np.asarray(v, float)
            ok = ~np.isnan(v)
            return float(np.nansum(p * v) / np.sum(p[ok]))
        summ.append(dict(model=model, state=k, state_name=sn[k], n_cre_soft=float(p.sum()), n_cre_hard=int(h.sum()),
                         mean_s_cre=wm(x["s_r"]), mean_openness=wm(x["openness"]), mean_log10_abs_dist_tss=wm(np.log10(1 + np.abs(dist))),
                         median_abs_dist_tss_hard=float(np.nanmedian(np.abs(dist[h]))) if h.any() and np.any(~np.isnan(dist[h])) else math.nan,
                         mean_in_peak_snp_share=wm(x["in_peak_share"]),
                         top_tf_groups_w=None if k == 0 else _top(par["w"][k - 1, gi], grp),
                         top_tf_groups_theta=None if k == 0 else _top(par["theta"][k - 1, gi], grp, abs_=True)))
    enr, conf, agr = [], [], []
    for src in ("encode", "kosoy"):
        lc = f"label_{src}"
        if lc not in x.columns or x[lc].isna().all():
            continue
        L = x[lc].to_numpy(dtype=object)
        labs = sorted(set(v for v in L if v is not None and not (isinstance(v, float) and np.isnan(v))))
        for k in range(K + 1):
            for l in labs:
                p = Px[:, k]
                isl = L == l
                h = mapx == k
                a = (h & isl).sum() + 0.5
                b = (h & ~isl).sum() + 0.5
                c_ = (~h & isl).sum() + 0.5
                d_ = (~h & ~isl).sum() + 0.5
                enr.append(dict(model=model, state=k, state_name=sn[k], label_source=src, label=l, n_soft=float(p[isl].sum()),
                                share_of_state_soft=float(p[isl].sum() / p.sum()), share_overall=float(isl.mean()),
                                enrichment=float((p[isl].sum() / p.sum()) / isl.mean()), n_hard=int((h & isl).sum()),
                                odds_ratio_hard=float((a * d_) / (b * c_))))
        for sub in ("all", "nonnull_map"):
            keep = np.ones(len(L), bool) if sub == "all" else mapx != 0
            rows = []
            for l in labs:                                  # as.data.frame(table(state, label)): state varies fastest
                for k in range(K + 1):
                    rows.append(dict(state=k, label=l, n=int(np.sum(keep & (mapx == k) & (L == l)))))
            tb = pd.DataFrame(rows)
            tb["row_prop"] = tb["n"] / tb.groupby("state")["n"].transform(lambda v: max(v.sum(), 1))
            tb["col_prop"] = tb["n"] / tb.groupby("label")["n"].transform(lambda v: max(v.sum(), 1))
            conf.append(pd.DataFrame(dict(model=model, label_source=src, subset=sub, state=tb["state"],
                                          state_name=[sn[s] for s in tb["state"]], label=tb["label"], n=tb["n"],
                                          row_prop=tb["row_prop"], col_prop=tb["col_prop"])))
            Lk = pd.Series(L[keep], dtype=object)
            ag = cluster_agreement(mapx[keep], Lk)
            agr.append(dict(model=model, label_source=src, subset=sub, n_cre=int(np.sum(keep & pd.notna(L))),
                            n_states=len(set(mapx[keep])), n_labels=len(labs), adjusted_rand_index=ag["ari"],
                            normalized_mutual_information=ag["nmi"]))
    return dict(summary=pd.DataFrame(summ), enrichment=pd.DataFrame(enr),
                confusion=pd.concat(conf, ignore_index=True) if conf else pd.DataFrame(), agreement=pd.DataFrame(agr),
                map=pd.DataFrame(dict(peak=cs["peak"], state_hidden=mapv, p_state_hidden=Pm[np.arange(len(Pm)), mapv])))


# ---- (c) the SNP-peak table ------------------------------------------------------------------------------------
def snp_peak_columns(models=("hidden", "encode", "kosoy")):
    out = ["snp_id", "peak_id", "peak_region", "snp_key", "dist_to_peak_centre", "snp_type", "tf_group", "motif_id", "delta",
           "state_hidden", "p_state_hidden", "label_encode", "label_kosoy"]
    for m in models:
        out += [f"beta_{m}", f"sd_beta_{m}"]
    return out + ["beta_finemap", "sd_beta_finemap", "pip_finemap", "beta_marginal"] + [f"p_local_{m}" for m in models] + \
        ["caqtl_z", "kosoy_finemap_pp"]


def _snp_motif_ids(cfg, d):
    if d.get("truth") is not None:
        v = d["truth"]["variants"]
        return dict(zip(v["snp"], v["motif_id"]))
    try:
        t = get_module("motif", cfg["motif"]["method"])["snp_table"](cfg)
        return dict(zip(t["snp_key"], t["motif_id"]))
    except Exception:
        return None


def pair_key(snp):
    out = []
    for s in snp:
        c, p, r, a = s.split(":")
        out.append(f"{c}:{p}:{r}:{a}" if r < a else f"{c}:{p}:{a}:{r}")
    return out


def _rsid_lookup(cfg, keys):
    f = cfg["paths"].get("kosoy_variants")
    if not f or not os.path.exists(f):
        return None
    va = pd.read_parquet(f, columns=["snp", "chrom", "pos", "a1", "a2"])
    va["key"] = va.chrom + ":" + va.pos.astype(str) + ":" + np.where(va.a1 < va.a2, va.a1 + ":" + va.a2, va.a2 + ":" + va.a1)
    va = va[~va.key.duplicated(keep=False)]
    va = va[va.key.isin(set(keys))]
    return dict(zip(va.key, va.snp))


def _ints(v):
    return [str(int(x)) for x in v]


def write_model_outputs(cfgs, split="primary", smoke=False, finemap_cfg=None):
    from .summaries import write_count_summaries
    names = list(cfgs.keys())
    c1 = cfgs[names[0]]
    if c1["outputs"].get("theta_bootstrap"):
        raise NotImplementedError("outputs.theta_bootstrap = true is not implemented yet (TODO: 5-Mb block bootstrap with "
                                  "warm-started refits and Hungarian matching of hidden states by w profile)")
    d = load_windows(c1)
    od = os.path.join(c1["paths"]["table"], c1["run_name"] + ("_smoke" if smoke else ""))
    if split != "primary":                                  # [2026-11-30] tables of one held-out fold
        od = os.path.join(od, split)
    os.makedirs(od, exist_ok=True)
    fits = {m: best_fit_dir(c, split, smoke) for m, c in cfgs.items()}
    miss = [m for m, f in fits.items() if f is None]
    if miss:
        raise ValueError("no finished fit for model(s): " + ", ".join(miss))
    cre = d["cre"]
    ann = cre_annotation(c1, cre)
    te_all = in_test(cre["chrom"], cre["centre"], c1["split"][split])
    tr_peaks = list(cre["peak"][~te_all])
    eff, cs_all, po_all, hid = [], {}, {}, None
    for m in names:
        f = fits[m]
        cs = fread(os.path.join(f, "cre_states.tsv.gz"))
        cs["peak"] = cs["peak"].astype(str)
        cs_all[m] = cs
        sp = os.path.join(f, "snp_posteriors.tsv.gz")
        if os.path.exists(sp):
            po_all[m] = fread(sp)
        if cfgs[m]["engine"] != "gaussian_em":
            continue
        par = _load_params(f)
        eff.append(effects_table(m, par, cs, d, tr_peaks))
        if par["mode"] == "programs" and hid is None:
            hid = hidden_state_tables(m, par, cs, ann, cre)
    fwrite(pd.concat(eff, ignore_index=True), os.path.join(od, "effects_by_state_tfgroup.tsv"))
    if hid is not None:
        fwrite(hid["summary"], os.path.join(od, "hidden_state_summary.tsv"))
        fwrite(hid["enrichment"], os.path.join(od, "hidden_state_label_enrichment.tsv"))
        fwrite(hid["confusion"], os.path.join(od, "hidden_state_label_confusion.tsv"))
        fwrite(hid["agreement"], os.path.join(od, "hidden_state_label_agreement.tsv"))
    pl = pd.DataFrame(dict(peak=cre["peak"].to_numpy()))
    for m, cs in cs_all.items():
        if "p_null" in cs.columns:
            v = 1 - cs["p_null"]
        elif "p_state0" in cs.columns:
            v = 1 - cs["p_state0"]
        else:
            v = pd.Series(np.nan, index=cs.index)
        mm = dict(zip(cs["peak"], v))
        pl[f"p_local_{m}"] = [mm.get(p, np.nan) for p in pl["peak"]]
    # CRE table
    ct = pd.DataFrame(dict(peak_id=cre["peak"], chrom=cre["chrom"], start=cre["start"], end=cre["end"],
                           peak_region=[f"{c}:{int(s) + 1}-{int(e)}" for c, s, e in zip(cre["chrom"], cre["start"], cre["end"])],
                           centre=cre["centre"], J=cre["J"], openness=cre["openness"], resid_sd=cre["resid_sd"],
                           in_peak_share=cre["in_peak_share"], n_motif_sites=cre["n_motif_sites"]))
    ct = ct.merge(ann.rename(columns={"peak": "peak_id"}), on="peak_id", how="left")
    ct = ct.merge(pl.rename(columns={"peak": "peak_id"}), on="peak_id", how="left")
    if hid is not None:
        ct = ct.merge(hid["map"].rename(columns={"peak": "peak_id"}), on="peak_id", how="left")
    ct["split"] = np.where(ct["peak_id"].isin(set(tr_peaks)), "train", "test")
    lead = [c for c in ("peak_id", "chrom", "start", "end", "peak_region", "centre", "state_hidden", "p_state_hidden") if c in ct.columns]
    ct = ct[lead + [c for c in ct.columns if c not in lead]]
    fwrite(ct, os.path.join(od, "cre_table.tsv.gz"))
    # SNP-peak table
    sp = window_snps(d)
    cinfo = pd.DataFrame(dict(peak=cre["peak"], centre=cre["centre"], chrom_c=cre["chrom"], start=cre["start"], end=cre["end"]))
    sp = sp.merge(cinfo, on="peak", how="left")
    grp = list(d["tf_groups"])
    sp["peak_region"] = [f"{c}:{int(s) + 1}-{int(e)}" for c, s, e in zip(sp["chrom_c"], sp["start"], sp["end"])]
    sp["dist_to_peak_centre"] = sp["pos"] - sp["centre"]
    in_motif = sp["class"].isin(grp + ["other_motif"])
    sp["snp_type"] = np.where(in_motif, "in_motif", "no_motif") + "_" + np.where(sp["in_peak"], "in_peak", "outside_peak")
    sp["tf_group"] = np.where(sp["class"].isin(grp), sp["class"], np.where(sp["class"] == "other_motif", "other_motif", "none"))
    mi = _snp_motif_ids(c1, d)
    sp["motif_id"] = [None if mi is None else mi.get(s) for s in sp["snp"]]
    sp.loc[~in_motif, "motif_id"] = ""
    sp["key"] = pair_key(sp["snp"])
    rs = _rsid_lookup(c1, set(sp["key"]))
    sp["snp_id"] = sp["snp"] if rs is None else [rs.get(k, s) for k, s in zip(sp["key"], sp["snp"])]
    sp["kosoy_finemap_pp"] = np.nan
    fmf, kvf = c1["paths"].get("kosoy_finemap"), c1["paths"].get("kosoy_variants")
    if fmf and os.path.exists(fmf) and kvf and os.path.exists(kvf):
        from .benchmark import read_kosoy_finemap
        fm = read_kosoy_finemap(fmf, kvf)
        fm = fm[fm.key.notna()].groupby(["peak", "key"], sort=False)["PP"].max()
        sp["kosoy_finemap_pp"] = [fm.get((p, k), np.nan) for p, k in zip(sp["peak"], sp["key"])]
    am = ann.set_index("peak")
    for lc in ("label_encode", "label_kosoy"):
        sp[lc] = [am[lc].get(p) for p in sp["peak"]] if lc in am.columns else None
    if hid is not None:
        hm = hid["map"].set_index("peak")
        sp["state_hidden"] = [hm["state_hidden"].get(p) for p in sp["peak"]]
        sp["p_state_hidden"] = [hm["p_state_hidden"].get(p) for p in sp["peak"]]
    else:
        sp["state_hidden"] = None
        sp["p_state_hidden"] = np.nan
    out = pd.DataFrame(dict(snp_id=sp["snp_id"], peak_id=sp["peak"], peak_region=sp["peak_region"], snp_key=sp["snp"],
                            dist_to_peak_centre=sp["dist_to_peak_centre"], snp_type=sp["snp_type"], tf_group=sp["tf_group"],
                            motif_id=sp["motif_id"], delta=sp["delta"], state_hidden=sp["state_hidden"],
                            p_state_hidden=sp["p_state_hidden"], label_encode=sp["label_encode"], label_kosoy=sp["label_kosoy"]))
    keys = list(zip(out["peak_id"], out["snp_key"]))
    import warnings
    for m in names:
        po = po_all.get(m)
        if cfgs[m]["likelihood"]["z_scale"] != "correlation":
            warnings.warn(f"model {m} was fitted with likelihood.z_scale = {cfgs[m]['likelihood']['z_scale']}: its beta is z / sqrt(n)")
        if po is None:
            out[f"beta_{m}"] = np.nan
            out[f"sd_beta_{m}"] = np.nan
        else:
            pm = dict(zip(zip(po["peak"].astype(str), po["snp"]), zip(po["post_mean_beta"], po["post_sd_beta"])))
            vals = [pm.get(k, (np.nan, np.nan)) for k in keys]
            out[f"beta_{m}"] = [v[0] for v in vals]
            out[f"sd_beta_{m}"] = [v[1] for v in vals]
    fm = None
    if finemap_cfg is not None:
        ff = best_fit_dir(finemap_cfg, split, smoke)
        if ff is None:   # [2026-11-30] SuSiE fits are split-independent: use a fit of any split
            fd = finemap_cfg["paths"]["fits"]
            pat = re.compile("^" + re.escape(finemap_cfg["name"]) + "_[A-Za-z0-9_]+_seed[0-9]+" + ("_smoke" if smoke else "") + "$")
            dd = sorted(os.path.join(fd, x) for x in os.listdir(fd) if pat.match(x)) if os.path.isdir(fd) else []
            ff = dd[0] if dd else None
        if ff is not None and os.path.exists(os.path.join(ff, "snp_posteriors.tsv.gz")):
            fm = fread(os.path.join(ff, "snp_posteriors.tsv.gz"))
        else:
            warnings.warn("no finemap (SuSiE-RSS) fit found: beta_finemap columns are NA")
    if fm is None:
        out["beta_finemap"] = np.nan
        out["sd_beta_finemap"] = np.nan
        out["pip_finemap"] = np.nan
    else:
        fmm = dict(zip(zip(fm["peak"].astype(str), fm["snp"]), zip(fm["post_mean_beta"], fm["post_sd_beta"], fm["pip"])))
        vals = [fmm.get(k, (np.nan,) * 3) for k in keys]
        out["beta_finemap"] = [v[0] for v in vals]
        out["sd_beta_finemap"] = [v[1] for v in vals]
        out["pip_finemap"] = [v[2] for v in vals]
    n_eff = float(c1["likelihood"]["n_eff"])
    z = sp["z"].to_numpy(float)
    out["beta_marginal"] = z / np.sqrt(n_eff - 2 + z ** 2)
    plm = pl.set_index("peak")
    for m in names:
        out[f"p_local_{m}"] = [plm[f"p_local_{m}"].get(p) for p in out["peak_id"]]
    out["caqtl_z"] = z
    out["kosoy_finemap_pp"] = sp["kosoy_finemap_pp"].to_numpy()
    with open(os.path.join(od, "snp_peak_table.README.txt"), "w") as fh:
        fh.write("\n".join([
            "snp_peak_table.tsv.gz: one row per (SNP, peak); data dictionary: docs/outputs.md of the R package",
            "UNIT of every beta_* and sd_beta_* column and of beta_marginal: the correlation scale = the genotype-openness correlation per ALT allele",
            "  beta_marginal = z / sqrt(n - 2 + z^2), n = %g; beta_<model> and beta_finemap are joint (LD-adjusted) effects on that scale" % n_eff,
            "  beta_finemap = SuSiE-RSS on the same z, LD, n and window, WITHOUT the TF prior (susieR posterior mean / SD; pip_finemap = PIP)",
            "caqtl_z = the input marginal z (ALT); kosoy_finemap_pp (last) = Kosoy's released fine-mapping PP: BENCHMARK ONLY, a probability,",
            "  from a different dataset (microglia + macrophage meta-analysis, unknown n), so it cannot be put on the beta scale",
            "window half-width: %g bp; peak_region is UCSC 1-based inclusive (chrom:start+1-end of Kosoy's BED coordinates)" % float(c1["window"]["half_bp"])]) + "\n")
    fwrite(out, os.path.join(od, "snp_peak_table.tsv.gz"))
    with open(os.path.join(od, "fits_used.tsv"), "w") as fh:
        fh.write("model\tfit\n" + "".join(f"{m}\t{os.path.basename(f)}\n" for m, f in fits.items()))
    write_count_summaries(cfgs, od)
    print(f"module-6 outputs written to {od}")
    return od
