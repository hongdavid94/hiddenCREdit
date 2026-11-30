"""windows.py -- MODULE 3 (cis-caQTL windows): the window file (one window per CRE: z, R, classes, deltas, in-peak
flags), built from the motif module, the LD module and the CRE annotation. Python port of r/R/module_windows.R, plus the
simulator (r/R/simulate.R) and the language-neutral exchange format shared with the R package.

In-peak rule: Kosoy peaks are BED (0-based start, exclusive end) and SNP positions are 1-based, so a SNP is in the peak
iff start < pos <= end.
"""
import math
import os
import pickle

import numpy as np
import pandas as pd
import yaml

from .config import (check_ld_filled, ensure_dirs, ld_tag, ld_weights, need_path, windows_file, windows_fingerprint,
                     windows_id)
from .ld import ld_window_from_genotypes, read_bed_rows, shrink_ld, validate_window
from .registry import get_module, register_module


def in_peak_bed(pos, start, end):
    pos = np.asarray(pos, float)
    return (pos > np.asarray(start, float)) & (pos <= np.asarray(end, float))


# ============================================================================================ simulation
def simulate_window_file(n_windows=400, J=12, seed=1, n=93, p_active=0.3, log_s0=math.log(0.01), gamma_open=0.5,
                         n_groups=None, w=None, theta=None, class_prob=None, rho_max=0.7, lambda_=0.002, n_chrom=10,
                         half_bp=2000, **kw):
    """Simulated window file with known effects: the same model and defaults as the R simulator (r/R/simulate.R).
    It uses numpy's RNG, so for one seed the draws differ from R's; cross-language tests share windows through the
    exchange format instead."""
    if "lambda" in kw:
        lambda_ = kw.pop("lambda")
    rng = np.random.default_rng(seed)
    w = dict(w or {"TG_A": 25, "TG_B": 5, "other_motif": 1.5, "peak_nomotif": 3, "flank_nomotif": 1})
    theta = dict(theta or {"TG_A": 0.06, "TG_B": 0})
    class_prob = dict(class_prob or {"TG_A": 0.08, "TG_B": 0.08, "other_motif": 0.15})
    if n_groups is not None and n_groups != 2:
        g = [f"TG_{i + 1}" for i in range(n_groups)]
        theta = dict(zip(g, np.round(rng.normal(0, 0.03, n_groups), 4)))
        w = dict(zip(g, np.round(np.exp(rng.uniform(0, math.log(25), n_groups)), 3)))
        w.update(other_motif=1.5, peak_nomotif=3, flank_nomotif=1)
        class_prob = dict(zip(g, [0.16 / n_groups] * n_groups))
        class_prob["other_motif"] = 0.15
    tf_groups = list(theta.keys())
    classes = tf_groups + ["other_motif", "peak_nomotif", "flank_nomotif"]
    labs = ["PLS", "dELS", "pELS", "CA-CTCF", "CA", "unlabeled"]
    kos = ["Promoter", "5' UTR", "Intron", "Exon", "3' UTR", "Downstream", "Distal Intergenic"]
    openness = rng.normal(size=n_windows)
    lo = math.log(p_active / (1 - p_active))
    active = rng.uniform(size=n_windows) < 1 / (1 + np.exp(-(lo + 0.5 * openness)))
    s_r = np.exp(log_s0 + gamma_open * openness)
    chrom = [f"chr{(i % n_chrom) + 1}" for i in range(n_windows)]
    centre = 1e6 + (np.arange(n_windows) + 1) * 1e5
    hb = int(half_bp)
    wins, beta_all = [], []
    cp_names = list(class_prob.keys())
    cp = np.cumsum([class_prob[k] for k in cp_names])
    for i in range(n_windows):
        Ji = max(3, J + int(rng.integers(-4, 5)))
        off = np.sort(rng.choice(np.arange(-hb, hb + 1), Ji, replace=False)).astype(float)
        in_peak = np.abs(off) <= 250
        u = rng.uniform(size=Ji)
        cls = np.array([None] * Ji, dtype=object)
        for k, nm in enumerate(cp_names):
            sel = (cls == None) & (u < cp[k])  # noqa: E711
            cls[sel] = nm
        rest = cls == None  # noqa: E711
        cls[rest] = np.where(in_peak[rest], "peak_nomotif", "flank_nomotif")
        cls = cls.astype(str)
        isg = np.isin(cls, tf_groups)
        delta = np.where(isg, np.round(rng.normal(0, 3, Ji), 3), 0.0)
        rho = rng.uniform(0.2, rho_max)
        idx = np.arange(Ji)
        R = shrink_ld(rho ** np.abs(idx[:, None] - idx[None, :]), lambda_)
        beta = np.zeros(Ji)
        if active[i]:
            th = np.array([theta.get(c, 0.0) if c in tf_groups else 0.0 for c in cls])
            beta = rng.normal(th * delta, np.sqrt(s_r[i] * np.array([w[c] for c in cls])))
        z = math.sqrt(n) * (R @ beta) + np.linalg.cholesky(R) @ rng.normal(size=Ji)
        pos = centre[i] + off
        snp = [f"{chrom[i]}:{int(p)}:A:G" for p in pos]
        mid = np.where(isg, [f"MOTIF_{c}_{k}" for c, k in zip(cls, rng.integers(1, 4, Ji))],
                       np.where(cls == "other_motif", [f"MOTIF_bg_{k}" for k in rng.integers(1, 6, Ji)], ""))
        peak = "SimPeak_%04d" % (i + 1)
        wins.append(dict(peak=peak, chrom=chrom[i], snp=snp, pos=pos, z=z, R=R, cls=list(cls), delta=delta, in_peak=in_peak,
                         offset=off, ld_ok=np.ones(Ji, bool)))
        beta_all.append(pd.DataFrame(dict(peak=peak, snp=snp, beta=beta, **{"class": cls}, delta=delta, z=z, in_peak=in_peak,
                                          active=bool(active[i]), motif_id=mid)))
    lab = rng.choice(labs, n_windows, replace=True, p=[0.1, 0.35, 0.15, 0.05, 0.1, 0.25])
    cre = pd.DataFrame(dict(peak=[x["peak"] for x in wins], chrom=chrom, centre=centre, start=centre - 251, end=centre + 250,
                            label_ENCODE=lab))
    cre["label5"] = get_module("labels", "encode")["assign"](cre)
    cre["openness"] = openness
    cre["resid_sd"] = np.exp(rng.normal(0, 0.2, n_windows))
    cre["J"] = [len(x["z"]) for x in wins]
    cre["in_peak_share"] = [float(np.mean(x["in_peak"])) for x in wins]
    cre["n_motif_sites"] = rng.poisson(2, n_windows).astype(float)
    cre["annotationSimple"] = rng.choice(kos, n_windows, replace=True, p=[0.21, 0.01, 0.34, 0.02, 0.01, 0.01, 0.40])
    cre["distanceToTSS"] = np.round(rng.normal(0, 3e4, n_windows))
    truth = dict(active=active, s_r=s_r, w=w, theta=theta, log_s0=log_s0, gamma_open=gamma_open,
                 variants=pd.concat(beta_all, ignore_index=True))
    return dict(wins=wins, cre=cre, classes=classes, tf_groups=tf_groups,
                settings=dict(simulated=True, seed=seed, n=n, lambda_sim=lambda_, half_bp=half_bp), truth=truth)


# ============================================================================================ exchange format
def _fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NA"
    if isinstance(v, (float, np.floating)):
        return "%.17g" % v
    return str(v)


def _write_tsv17(df, f):
    with open(f, "w") as fh:
        fh.write("\t".join(df.columns) + "\n")
        for row in df.itertuples(index=False):
            fh.write("\t".join(_fmt(v) for v in row) + "\n")


def _read_tsv17(f):
    df = pd.read_csv(f, sep="\t", quoting=3, keep_default_na=False, na_values=["NA"], dtype={"peak": str})
    for c in df.columns:
        if df[c].dtype == object and set(df[c].dropna().unique()) <= {"TRUE", "FALSE"} and df[c].notna().any():
            df[c] = df[c] == "TRUE"
    return df


def write_window_exchange(d, dirpath):
    os.makedirs(dirpath, exist_ok=True)
    st = {k: d["settings"][k] for k in ("simulated", "seed", "n", "lambda_sim", "half_bp") if k in d["settings"]}
    tr = None
    if d.get("truth") is not None:
        t = d["truth"]
        tr = dict(w={k: float(v) for k, v in t["w"].items()}, theta={k: float(v) for k, v in t["theta"].items()},
                  log_s0=float(t["log_s0"]), gamma_open=float(t["gamma_open"]))
    with open(os.path.join(dirpath, "meta.yaml"), "w") as fh:
        yaml.safe_dump(dict(classes=list(d["classes"]), tf_groups=list(d["tf_groups"]),
                            settings={k: (v.item() if hasattr(v, "item") else v) for k, v in st.items()}, truth=tr), fh, sort_keys=False)
    _write_tsv17(d["cre"], os.path.join(dirpath, "cre.tsv"))
    rows, ld = [], []
    for i, w in enumerate(d["wins"]):
        J = len(w["z"])
        rows.append(pd.DataFrame(dict(win=i + 1, peak=w["peak"], chrom=w["chrom"], snp=w["snp"], pos=np.asarray(w["pos"], float),
                                      z=np.asarray(w["z"], float), cls=w["cls"], delta=np.asarray(w["delta"], float),
                                      in_peak=np.asarray(w["in_peak"], bool), offset=np.asarray(w["offset"], float),
                                      ld_ok=np.asarray(w["ld_ok"], bool))))
        ii, jj = np.where(np.tril(np.ones((J, J), bool)))
        o = np.lexsort((ii, jj))                           # R's which(lower.tri, arr.ind): column-major order
        R = np.asarray(w["R"], float)
        ld.append(pd.DataFrame(dict(win=i + 1, i=ii[o] + 1, j=jj[o] + 1, r=R[ii[o], jj[o]])))
    _write_tsv17(pd.concat(rows, ignore_index=True), os.path.join(dirpath, "variants.tsv"))
    _write_tsv17(pd.concat(ld, ignore_index=True), os.path.join(dirpath, "ld.tsv"))
    if d.get("truth") is not None:
        _write_tsv17(d["truth"]["variants"], os.path.join(dirpath, "truth_variants.tsv"))
        _write_tsv17(pd.DataFrame(dict(peak=d["cre"]["peak"], active=d["truth"]["active"], s_r=d["truth"]["s_r"])),
                     os.path.join(dirpath, "truth_cre.tsv"))
    return dirpath


def read_window_exchange(dirpath):
    with open(os.path.join(dirpath, "meta.yaml")) as fh:
        meta = yaml.safe_load(fh)
    cre = _read_tsv17(os.path.join(dirpath, "cre.tsv"))
    v = _read_tsv17(os.path.join(dirpath, "variants.tsv"))
    ld = _read_tsv17(os.path.join(dirpath, "ld.tsv"))
    vg = {k: g for k, g in v.groupby("win", sort=False)}
    lg = {k: g for k, g in ld.groupby("win", sort=False)}
    wins = []
    for i in range(len(cre)):
        g = vg[i + 1]
        l = lg[i + 1]
        J = len(g)
        R = np.zeros((J, J))
        R[l["i"].to_numpy() - 1, l["j"].to_numpy() - 1] = l["r"].to_numpy()
        R[l["j"].to_numpy() - 1, l["i"].to_numpy() - 1] = l["r"].to_numpy()
        wins.append(dict(peak=str(g["peak"].iloc[0]), chrom=str(g["chrom"].iloc[0]), snp=list(g["snp"]),
                         pos=g["pos"].to_numpy(float), z=g["z"].to_numpy(float), R=R, cls=list(g["cls"]),
                         delta=g["delta"].to_numpy(float), in_peak=g["in_peak"].to_numpy(bool),
                         offset=g["offset"].to_numpy(float), ld_ok=g["ld_ok"].to_numpy(bool)))
    d = dict(wins=wins, cre=cre, classes=[str(x) for x in meta["classes"]], tf_groups=[str(x) for x in meta["tf_groups"]],
             settings=dict(meta.get("settings") or {}))
    tvf = os.path.join(dirpath, "truth_variants.tsv")
    if os.path.exists(tvf):
        tv = _read_tsv17(tvf)
        tv["motif_id"] = tv["motif_id"].fillna("").astype(str)
        tc = _read_tsv17(os.path.join(dirpath, "truth_cre.tsv"))
        t = meta.get("truth") or {}
        d["truth"] = dict(active=tc["active"].to_numpy(bool), s_r=tc["s_r"].to_numpy(float), w=t.get("w"), theta=t.get("theta"),
                          log_s0=t.get("log_s0"), gamma_open=t.get("gamma_open"), variants=tv)
    return d


# ============================================================================================ variant sources
def _read_parquet(f, cols=None):
    return pd.read_parquet(f, columns=cols)


def register_builtin_variants():
    def kosoy_all(cfg, cres, lg=lambda k, v: None):
        kt = _read_parquet(need_path(cfg, "kosoy_tests"), ["variant_id", "chrom", "pos", "peak_id", "z", "offset_bp"])
        va = _read_parquet(need_path(cfg, "variant_alleles"), ["variant_id", "ref", "alt", "ref_match"])
        kt = kt.merge(va[va.ref_match == True], on="variant_id", how="inner")  # noqa: E712
        kt["pos"] = kt["pos"].astype(np.int64)            # R prints whole doubles without ".0" (snp_key, LD keys)
        a2 = kt["variant_id"].str.split(":", expand=True)[3]
        kt["z_alt"] = np.where(a2 == kt["alt"], kt["z"], -kt["z"])
        t = kt[kt.peak_id.isin(set(cres["peak"]))]
        t = pd.DataFrame(dict(peak=t.peak_id, chrom=t.chrom, pos=t.pos, ref=t.ref, alt=t.alt,
                              snp_key=t.chrom + ":" + t.pos.astype(str) + ":" + t.ref + ":" + t.alt, offset_bp=t.offset_bp,
                              z_alt=t.z_alt)).reset_index(drop=True)
        t["class_v1"] = None
        f = cfg["paths"].get("legacy_model_snps")
        if f and os.path.exists(f):
            v1 = pd.read_csv(f, sep="\t", usecols=["peak", "snp_key", "class"]).rename(columns={"class": "class_v1"})
            t = t.drop(columns="class_v1").merge(v1, on=["peak", "snp_key"], how="left")
        lg("window-variant rows (Kosoy, filter 1 only)", len(t))
        return t

    def _no(cfg, cres, lg=None):
        raise RuntimeError("these windows are built by simulate_window_file() / read_window_exchange()")
    register_module("variants", "kosoy_all", dict(description="every Kosoy-tested variant within +-half_bp", load=kosoy_all))
    register_module("variants", "simulated", dict(description="a simulated window file with known effects", load=_no))
    register_module("variants", "exchange", dict(description="a window folder in the language-neutral exchange format", load=_no))


# ============================================================================================ build
def check_site_counts(n, cfg, lg=lambda k, v: None):
    import warnings
    n = np.asarray(n, float)
    if not len(n) or np.all(np.isnan(n)):
        return math.nan
    m = float(np.nanmean(n))
    thr = float(cfg["motif"].get("min_sites_per_cre", 0.5))
    lg("motif sites per CRE (mean, TF groups, in peak)", round(m, 3))
    if math.isfinite(thr) and m < thr:
        warnings.warn("motif sites per CRE look implausibly low: mean %.3f in-peak sites of the TF groups per CRE (threshold %g; "
                      "%d of %d CREs have none). Is the peak_unit_counts / motif_peak_sites file stale or truncated (e.g. an "
                      "old smoke file)? See motif.peak_counts." % (m, thr, int(np.sum(n == 0)), len(n)))
    return m


def assign_variant_classes(t, cfg, lg=lambda k, v: None):
    impl = get_module("motif", cfg["motif"]["method"])
    avail = list(impl["tf_groups"](cfg))
    controls = list(impl["controls"](cfg))
    sel = cfg["motif"]["tf_groups"]
    sel = [sel] if isinstance(sel, str) else list(sel or [])
    grps = avail if (not sel or sel == ["all"] or sel == ["all_panelA"]) else [str(x) for x in sel]
    bad = [g for g in grps if g not in avail]
    if bad:
        raise ValueError(f"motif.tf_groups not provided by the motif module: {', '.join(bad)}")
    vc = impl["snp_table"](cfg)
    if cfg["motif"].get("smoke"):
        chr_ok = sorted(set(vc["snp_key"].str.replace(r":.*$", "", regex=True)))
        t = t[t.chrom.isin(chr_ok)]
        lg("smoke: chromosomes kept", ",".join(chr_ok))
    t = t.merge(vc[["snp_key", "mclass", "mdelta"]], on="snp_key", how="left").sort_values("snp_key", kind="stable").reset_index(drop=True)
    lg("variants without a motif-module row (-> no motif)", int(t.mclass.isna().sum()))
    t.loc[t.mclass.isna(), "mdelta"] = 0.0
    t["mclass"] = t["mclass"].fillna("no_motif")
    cls = np.where(t.mclass.isin(grps), t.mclass,
                   np.where(t.mclass.isin(avail) | (t.mclass == "other_motif"), "other_motif",
                            np.where(t.in_peak, "peak_nomotif", "flank_nomotif")))
    t["cls"] = cls
    t["delta"] = np.where(t.cls.isin(grps), t.mdelta.astype(float), 0.0)
    tf_groups = list(grps)
    gm = cfg["motif"].get("groups") or {}
    if gm:
        bad = [g for g in gm if g not in grps]
        if bad:
            raise ValueError(f"motif.groups names TF groups that are not modeled: {', '.join(bad)}")
        t["cls"] = [gm.get(c, c) for c in t.cls]
        tf_groups = list(dict.fromkeys(list(gm.values()) + [g for g in grps if g not in gm]))
    if cfg["motif"].get("negative_controls_as_classes") and controls:
        h = impl["control_hits"](cfg)
        h = h[h.unit.isin(controls) & (h.margin >= 0)].sort_values(["snp_key", "margin"], ascending=[True, False], kind="stable")
        h = h[~h.snp_key.duplicated()].set_index("snp_key")
        hit = t.snp_key.isin(h.index) & (t.cls == "other_motif")
        t.loc[hit, "delta"] = h.loc[t.snp_key[hit], "delta"].to_numpy()
        t.loc[hit, "cls"] = h.loc[t.snp_key[hit], "unit"].to_numpy()
        tf_groups += controls
    classes = tf_groups + ["other_motif", "peak_nomotif", "flank_nomotif"]
    lg("modeled classes (TF groups)", len(tf_groups))
    return dict(t=t, tf_groups=tf_groups, classes=classes, available=avail, controls=controls)


def compute_ld_windows(t, cfg, lg=lambda k, v: None, chunk=1000):
    lam = float(cfg["ld"]["lambda"])
    opt = cfg["ld"]["option"]
    t = t.sort_values(["chrom", "centre", "peak", "pos"], kind="stable").reset_index(drop=True)

    def mk_win(g, R, ld_ok):
        return dict(peak=g["peak"].iloc[0], chrom=g["chrom"].iloc[0], snp=list(g["snp_key"]), pos=g["pos"].to_numpy(float),
                    z=g["z_alt"].to_numpy(float), R=shrink_ld(R, lam), cls=list(g["cls"]), delta=g["delta"].to_numpy(float),
                    in_peak=g["in_peak"].to_numpy(bool), offset=g["offset_bp"].to_numpy(float), ld_ok=np.asarray(ld_ok, bool))
    pre = cfg["ld"]["genotypes"]
    if not pre.startswith("/"):
        pre = os.path.join(cfg["paths"]["ld_work"], pre)
    if not os.path.exists(pre + ".bed"):
        raise FileNotFoundError(f"genotypes not found: {pre}.bed (run module 2 genotype extraction first)")
    bim = pd.read_csv(pre + ".bim", sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "A1", "A2"], dtype={"chr": str, "A1": str, "A2": str})
    fam = pd.read_csv(pre + ".fam", sep=r"\s+", header=None, dtype=str)
    nppl = len(fam)
    ps = pd.read_csv(need_path(cfg, "psam"), sep="\t", dtype=str)
    ps = ps.rename(columns={ps.columns[0]: "IID"})
    spm = dict(zip(ps.IID, ps.SuperPop))
    sp = np.array([spm.get(x) for x in fam[1]])
    panels = {p: np.where(sp == p)[0] for p in ("EUR", "AMR", "AFR")}
    lg("people in genotype file", nppl)
    lg("EUR / AMR / AFR", " / ".join(str(len(panels[p])) for p in ("EUR", "AMR", "AFR")))
    wts = ld_weights(cfg) if opt == "mixture" else None

    def pair(a, b):
        return np.where(a < b, a + b, b + a)
    bim["row"] = np.arange(1, len(bim) + 1)
    bim["key"] = "chr" + bim.chr.str.replace("^chr", "", regex=True) + ":" + bim.pos.astype(str) + ":" + pair(bim.A1.to_numpy(), bim.A2.to_numpy())
    bim = bim[~bim.key.duplicated(keep=False)]
    t["key"] = t.chrom + ":" + t.pos.astype(str) + ":" + pair(t.ref.to_numpy(), t.alt.to_numpy())
    t = t.merge(bim[["key", "row", "A1"]], on="key", how="left")
    lg("window-variant rows not in the genotype file", int(t.row.isna().sum()))
    if cfg["ld"]["maf_rule"] != "keep_all":
        t = t[t.row.notna()]
    window_ld = get_module("ld", opt)["window_ld"]
    peaks = list(dict.fromkeys(t.peak))
    groups = {k: g for k, g in t.groupby("peak", sort=False)}
    wins = []
    for c0 in range(0, len(peaks), chunk):
        pk = peaks[c0:c0 + chunk]
        rows = sorted(set(int(r) for p in pk for r in groups[p]["row"].dropna()))
        G = read_bed_rows(pre + ".bed", rows, nppl)
        G0 = {r: G[i] for i, r in enumerate(rows)}
        for p in pk:
            w = ld_window_from_genotypes(groups[p].reset_index(drop=True), G0, panels, wts, cfg, mk_win, window_ld)
            if w is not None:
                wins.append(w)
    return wins


def build_windows(cfg, verbose=True):
    check_ld_filled(cfg)
    wid = windows_id(cfg)
    LOG = {}

    def lg(k, v):
        LOG[k] = v
        if verbose:
            print(f"  {k:<45} {v}")
    src = cfg["variants"]["source"]
    if src in ("simulated", "exchange"):
        if src == "exchange":
            d = read_window_exchange(need_path(cfg, "window_exchange"))
        else:
            sim = dict(cfg["simulation"])
            sim.setdefault("half_bp", float(cfg["window"]["half_bp"]))
            d = simulate_window_file(**sim)
        okw = [validate_window(w) for w in d["wins"]]
        lg("exchange windows" if src == "exchange" else "simulated windows", len(d["wins"]))
        lg("windows failing the LD safeguard (dropped)", int(len(okw) - sum(okw)))
        keep = np.where(okw)[0]
        d["wins"] = [d["wins"][i] for i in keep]
        d["cre"] = d["cre"].iloc[keep].reset_index(drop=True)
        d["settings"] = dict(d["settings"], windows_id=wid, fingerprint=windows_fingerprint(cfg), config_file=cfg["config_file"],
                             motif_cutoff=cfg["motif"]["cutoff"], ld_tag=ld_tag(cfg), **{"lambda": math.nan})
        d["log"] = LOG
        return d
    cres = pd.read_csv(need_path(cfg, "cres"), sep="\t", usecols=["peak", "chrom", "start", "end", "centre", "label_ENCODE", "median_log2cpm"],
                       dtype={"peak": str, "label_ENCODE": str})
    t = get_module("variants", src)["load"](cfg, cres, lg)
    if "class_v1" not in t.columns:
        t["class_v1"] = None
    chroms = cfg["variants"].get("chromosomes")
    if chroms:
        t = t[t.chrom.isin(list(chroms))]
        lg("restricted to chromosomes", ",".join(chroms))
    hb = float(cfg["window"]["half_bp"])
    cover = float(np.nanmax(np.abs(t.offset_bp)))
    if hb > cover + 1:
        import warnings
        warnings.warn(f"window.half_bp = {hb} but the variant input only reaches +-{cover} bp from the CRE centre")
    t = t[np.abs(t.offset_bp) <= hb]
    t = t.merge(cres[["peak", "start", "end", "centre"]], on="peak", how="left")
    t["in_peak"] = in_peak_bed(t.pos, t.start, t.end)
    if cfg["variants"].get("max_peaks") is not None:
        keep_pk = list(dict.fromkeys(t.sort_values(["chrom", "centre", "peak"], kind="stable").peak))[: int(cfg["variants"]["max_peaks"])]
        t = t[t.peak.isin(keep_pk)]
        lg("code check: peaks kept (max_peaks)", len(keep_pk))
    chk = t[t.class_v1.isin(["peak_nomotif", "flank_nomotif"])]
    if len(chk):
        agr = float(np.mean(chk.in_peak == (chk.class_v1 == "peak_nomotif")))
        lg("in_peak agreement with v1 peak/flank classes", round(agr, 4))
    cl = assign_variant_classes(t, cfg, lg)
    t = cl["t"]
    wins = compute_ld_windows(t, cfg, lg)
    n_in = len(t)
    n_kept = sum(len(w["z"]) for w in wins)
    lg("window-variant rows in", n_in)
    lg("window-variant rows kept (defined LD)", n_kept)
    lg("window-variant rows dropped (undefined LD: not in reference / same allele in everyone of the mix)", n_in - n_kept)
    okw = [validate_window(w) for w in wins]
    lg("windows failing the LD safeguard (dropped)", int(len(okw) - sum(okw)))
    wins = [w for w, ok in zip(wins, okw) if ok]
    from .cre import build_cre_table, peak_resid_sd
    rs = peak_resid_sd(need_path(cfg, "kosoy_resid")).to_dict()
    wpk = [w["peak"] for w in wins]
    ns = get_module("motif", cfg["motif"]["method"])["peak_sites"](cfg, cl["available"], wpk)
    cre = build_cre_table(wins, cres, rs, ns, get_module("labels", "encode"), lg)
    check_site_counts(cre["n_motif_sites"], cfg, lg)
    cls_all = [c for w in wins for c in w["cls"]]
    cc = pd.DataFrame(dict(**{"class": cl["classes"]}, n_variants=[cls_all.count(c) for c in cl["classes"]]))
    cc["share"] = np.round(cc.n_variants / cc.n_variants.sum(), 5)
    lg("windows", len(wins))
    settings = dict(windows_id=wid, fingerprint=windows_fingerprint(cfg), config_file=cfg["config_file"],
                    motif_cutoff=cfg["motif"]["cutoff"], motif_smoke=bool(cfg["motif"].get("smoke")), ld_option=cfg["ld"]["option"],
                    ld_tag=ld_tag(cfg), **{"lambda": float(cfg["ld"]["lambda"])}, half_bp=cfg["window"]["half_bp"],
                    tf_groups_available=cl["available"], motif_method=cfg["motif"]["method"])
    return dict(wins=wins, cre=cre, classes=cl["classes"], tf_groups=cl["tf_groups"], settings=settings, log=LOG, class_counts=cc)


def save_windows(d, cfg):
    ensure_dirs(cfg)
    out = windows_file(cfg)
    with open(out, "wb") as fh:
        pickle.dump({k: d[k] for k in ("wins", "cre", "classes", "tf_groups", "settings", "truth") if k in d}, fh)
    if d.get("class_counts") is not None:
        d["class_counts"].to_csv(out.replace(".pkl", "_classes.tsv"), sep="\t", index=False)
    if d.get("log"):
        pd.DataFrame(dict(item=list(d["log"].keys()), value=[str(v) for v in d["log"].values()])).to_csv(
            out.replace(".pkl", "_log.tsv"), sep="\t", index=False)
    return out


def load_windows(cfg):
    with open(windows_file(cfg), "rb") as fh:
        return pickle.load(fh)


def window_snps(d):
    return pd.concat([pd.DataFrame(dict(peak=w["peak"], chrom=w["chrom"], snp=w["snp"], pos=w["pos"], z=w["z"],
                                        **{"class": w["cls"]}, delta=w["delta"], in_peak=w["in_peak"])) for w in d["wins"]],
                     ignore_index=True)
