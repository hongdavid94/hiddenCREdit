"""cre.py -- MODULE 4 (CRE setting): state modes, label sources (CRE -> label table + collapse map), the reference
group of the label one-hot, the CRE covariate table and the design matrices. Python port of r/R/module_cre.R.

The main model (states.mode = programs, "hidden") uses no known CRE label anywhere; labels only interpret its states
afterwards (outputs.py). The comparison models (mode = labels: encode, kosoy) use the observed label as the state.
"""
import os

import numpy as np
import pandas as pd

from .registry import get_module, register_module

LABEL_GROUPS = ["Promoter", "Enhancer", "CTCF_bound", "Other_open", "Unlabeled"]
LABEL_MAP_ENCODE5 = {"PLS": "Promoter", "CA-H3K4me3": "Promoter", "pELS": "Enhancer", "dELS": "Enhancer",
                     "CA-CTCF": "CTCF_bound", "CA": "Other_open", "CA-TF": "Other_open", "TF": "Other_open",
                     "unlabeled": "Unlabeled"}
LABEL_SOURCE_DEFAULTS = {
    "encode": {"table": "cres", "id_column": "peak", "column": "label_ENCODE", "collapse": dict(LABEL_MAP_ENCODE5),
               "groups": list(LABEL_GROUPS), "ref": "auto", "unmapped": "Unlabeled", "missing": "Unlabeled",
               "description": "ENCODE cCRE class (largest overlap), 5 groups"},
    "kosoy": {"table": "kosoy_peakinfo", "id_column": "PeakID", "column": "annotationSimple",
              "collapse": {"Promoter": "Promoter", "5' UTR": "Promoter", "Intron": "Intron", "Exon": "Other_genic",
                           "3' UTR": "Other_genic", "Downstream": "Other_genic", "Distal Intergenic": "Distal_intergenic"},
              "groups": ["Promoter", "Intron", "Other_genic", "Distal_intergenic"], "ref": "auto",
              "unmapped": "error", "missing": "Distal_intergenic",
              "description": "Kosoy peak annotation (ChIPseeker annotationSimple; position-based), 4 groups"},
}


def _read_label_table(f, cols):
    if f.endswith(".parquet"):
        return pd.read_parquet(f, columns=cols)
    sep = "," if f.endswith(".csv") or f.endswith(".csv.gz") else "\t"
    return pd.read_csv(f, sep=sep, usecols=cols, dtype=str, keep_default_na=False, na_values=[""])


def register_label_source(name, spec, paths=None):
    from .config import merge_cfg
    paths = paths or {}
    base = LABEL_SOURCE_DEFAULTS.get(name)
    spec = dict(spec) if base is None else merge_cfg(base, spec)
    spec.setdefault("table", "cres")
    if spec.get("id_column") is None:
        spec["id_column"] = "peak" if spec["table"] == "cres" else "peak_id"
    if spec.get("column") is None:
        raise ValueError(f"label source {name}: give `column`")
    col = spec.get("collapse")
    groups = [str(g) for g in (spec.get("groups") or [])]
    unm = spec.get("unmapped") or "Other"
    if not groups:
        groups = list(dict.fromkeys(list((col or {}).values()) + [unm]))
    ref = str(spec.get("ref") or "auto")
    if ref != "auto" and ref not in groups:
        raise ValueError(f"label source {name}: ref '{ref}' is not one of the groups (or auto)")
    mis = spec.get("missing") or (groups[-1] if unm == "error" else unm)
    tab_file = None if spec["table"] == "cres" else (paths.get(spec["table"]) or spec["table"])
    cache = {}

    def raw_fun(cre):
        if tab_file is None:
            if spec["column"] not in cre.columns:
                raise ValueError(f"label source {name}: column '{spec['column']}' is not in the CRE table")
            return [None if (isinstance(v, float) and np.isnan(v)) else str(v) for v in cre[spec["column"]]]
        if "t" not in cache:
            if not os.path.exists(tab_file):
                raise FileNotFoundError(f"label source {name}: table not found: {tab_file}")
            t = _read_label_table(tab_file, [spec["id_column"], spec["column"]])
            cache["t"] = dict(zip(t[spec["id_column"]].astype(str), t[spec["column"]]))
        return [cache["t"].get(str(p)) for p in cre["peak"]]

    def assign_fun(cre):
        r = raw_fun(cre)
        out = []
        bad = []
        for v in r:
            if v is None or (isinstance(v, float) and np.isnan(v)) or v == "":
                out.append(mis)
                continue
            g = v if col is None else col.get(v)
            if g is None:
                if unm == "error":
                    bad.append(v)
                g = unm
            out.append(g)
        if bad:
            raise ValueError(f"label source {name}: labels not in the collapse map: {', '.join(list(dict.fromkeys(bad))[:5])}")
        odd = sorted(set(out) - set(groups))
        if odd:
            raise ValueError(f"label source {name}: groups not declared in `groups`: {', '.join(odd)}")
        return out

    return register_module("labels", name, {"description": spec.get("description", f"label source {name}"),
                                            "groups": groups, "ref": ref, "assign": assign_fun, "raw": raw_fun,
                                            "spec": spec})


def label_reference(lab, labels):
    """Reference group of a label one-hot: the largest group among `labels` (ties: first in group order), unless the
    label source names one (label_sources.<name>.ref). With an intercept in the design, a full one-hot would be
    collinear, so one group is left out; the label coefficients are contrasts with it. The choice changes how they
    are read, not the fit (exactly so without the small ridge penalty)."""
    if lab.get("ref") not in (None, "auto"):
        return lab["ref"]
    idx = {g: i for i, g in enumerate(lab["groups"])}
    n = np.zeros(len(lab["groups"]), int)
    for v in labels:
        if v in idx:
            n[idx[v]] += 1
    return lab["groups"][int(np.argmax(n))]


def check_no_labels(cfg):
    st = cfg["states"]
    if st["mode"] != "programs" or st.get("semi_supervised"):
        return True
    bad = []
    if "label" in (cfg["scale"].get("covariates") or []):
        bad.append("scale.covariates contains label")
    if "label" in (cfg["prior"].get("covariates") or []):
        bad.append("prior.covariates contains label")
    if cfg["prior"].get("include_labels") is True:
        bad.append("prior.include_labels is true")
    if bad:
        raise ValueError("the hidden-state model (states.mode = programs) must not use known CRE labels: " + "; ".join(bad)
                         + ". Labels are used only afterwards, to interpret the hidden states. Remove them, or set "
                           "states.semi_supervised: true on purpose.")
    return True


def _chk_common(cfg):
    get_module("labels", cfg["states"]["label_source"])
    if cfg["states"]["equal_total_variance"] == "auto":
        cfg["states"]["equal_total_variance"] = cfg["states"]["mode"] == "programs"
    return cfg


def _chk_programs(cfg):
    cfg = _chk_common(cfg)
    if int(cfg["states"]["K"]) < 1:
        raise ValueError("states.K must be >= 1")
    check_no_labels(cfg)
    return cfg


def register_builtin_cre():
    register_label_source("encode", {})
    register_label_source("encode5", LABEL_SOURCE_DEFAULTS["encode"])
    register_module("states", "labels", {"description": "comparison: observed CRE label picks the parameter row",
                                         "check": _chk_common})
    register_module("states", "programs", {"description": "main model (hidden): K hidden states, no known label",
                                           "check": _chk_programs})
    register_module("states", "none", {"description": "one non-null state: the reference for held-out gains",
                                       "check": _chk_common})


def label_source(cfg):
    return get_module("labels", cfg["states"]["label_source"])


def _r_sd(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if len(x) < 2:
        return np.nan
    return float(np.std(x, ddof=1))


def build_design(cre, covs, include_labels=False, label_groups=LABEL_GROUPS, ref_label="Unlabeled"):
    """Design matrix of CRE covariates (z-scored over all rows) with an intercept; returns (X, column names)."""
    covs = [str(c) for c in (covs if isinstance(covs, (list, tuple)) else [covs])]
    if "label" in covs:
        include_labels = True
        covs = [c for c in covs if c != "label"]
    if ref_label == "auto":
        ref_label = label_reference({"groups": label_groups, "ref": "auto"}, list(cre["label"]))

    def zs(x):
        x = np.asarray(x, float)
        m = np.nanmean(x)
        s = _r_sd(x)
        if not np.isfinite(s) or s == 0:
            s = 1.0
        return (x - m) / s
    cols = {"intercept": np.ones(len(cre))}
    for v in covs:
        if v == "openness":
            cols[v] = zs(cre["openness"])
        elif v == "resid_sd":
            cols[v] = zs(np.log(np.asarray(cre["resid_sd"], float)))
        elif v == "log_J":
            cols[v] = zs(np.log(np.asarray(cre["J"], float)))
        elif v == "in_peak_share":
            cols[v] = zs(cre["in_peak_share"])
        elif v in ("log1p_motif_sites", "log1p_sites_panelA"):
            ns = cre["n_motif_sites"] if "n_motif_sites" in cre else None
            if ns is None or pd.isna(ns).all():
                raise ValueError("covariate log1p_motif_sites needs motif-site counts per peak (motif module peak_sites)")
            cols[v] = zs(np.log1p(np.asarray(ns, float)))
        else:
            raise ValueError(f"unknown covariate: {v}")
    if include_labels:
        lab = np.asarray(cre["label"], dtype=object)
        for g in label_groups:
            if g != ref_label:
                cols[f"label_{g}"] = (lab == g).astype(float)
    names = list(cols.keys())
    X = np.column_stack([cols[k] for k in names])
    X[np.isnan(X)] = 0.0
    return X, names


def peak_resid_sd(rda):
    """Residual SD per peak of Kosoy's residualized ATAC (.RDa). Needs the optional package pyreadr (no R)."""
    try:
        import pyreadr
    except ImportError as e:
        raise ImportError("reading Kosoy's .RDa needs `pip install pyreadr` (pure Python; no R needed)") from e
    res = pyreadr.read_r(rda)
    key = "residualizedVoomExp" if "residualizedVoomExp" in res else list(res.keys())[0]
    m = res[key]
    a = m.to_numpy(float)
    n = a.shape[1]
    mu = a.mean(axis=1)
    sd = np.sqrt(np.maximum((a ** 2).sum(axis=1) - n * mu ** 2, 0) / (n - 1))
    return pd.Series(sd, index=m.index.astype(str))


def build_cre_table(wins, cres, rs, ns, labels_impl, lg=lambda k, v: None):
    wp = [w["peak"] for w in wins]
    cres = cres.set_index("peak", drop=False)
    cre = cres.loc[wp].reset_index(drop=True)
    cre["label5"] = labels_impl["assign"](cre)
    cre["openness"] = cre["median_log2cpm"].astype(float)
    cre["J"] = [len(w["z"]) for w in wins]
    cre["in_peak_share"] = [float(np.mean(w["in_peak"])) for w in wins]
    cre["resid_sd"] = [rs.get(p, np.nan) for p in cre["peak"]]
    lg("CREs without a residual SD (set to median)", int(cre["resid_sd"].isna().sum()))
    cre.loc[cre["resid_sd"].isna(), "resid_sd"] = float(np.nanmedian(cre["resid_sd"]))
    if ns is None:
        cre["n_motif_sites"] = np.nan
    else:
        m = dict(zip(ns["peak_id"], ns["n"]))
        cre["n_motif_sites"] = [float(m.get(p, 0)) for p in cre["peak"]]
    return cre[["peak", "chrom", "centre", "start", "end", "label_ENCODE", "label5", "openness", "resid_sd", "J",
                "in_peak_share", "n_motif_sites"]]
