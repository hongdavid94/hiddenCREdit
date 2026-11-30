"""summaries.py -- MODULE 6: the two count workbooks of a run (variant_summary.xlsx, motif_summary.xlsx; openpyxl) and
the same sheets as TSVs. Python port of r/R/summaries.R: same sheet names, columns and row order.
"""
import math
import os

import numpy as np
import pandas as pd

from .config import windows_file
from .registry import get_module
from .tableio import fread, fwrite
from .windows import load_windows

LABSETS = {"hidden": "state_hidden", "encode": "label_encode", "kosoy": "label_kosoy"}


def _lab_str(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return None
    if isinstance(v, (float, np.floating)) and float(v).is_integer():
        return str(int(v))
    return str(v)


def motif_map_hits(cfg, d):
    if d.get("truth") is not None:
        v = d["truth"]["variants"]
        v = v[v["motif_id"].astype(str) != ""]
        grp = set(d["tf_groups"])
        mp = pd.DataFrame(dict(motif_id=v["motif_id"].to_numpy(), tf_name=v["motif_id"].to_numpy(),
                               tf_group=[c if c in grp else None for c in v["class"]])).drop_duplicates().reset_index(drop=True)
        g = dict(zip(mp.motif_id, mp.tf_group))
        hits = pd.DataFrame(dict(snp_key=v["snp"].to_numpy(), motif_id=v["motif_id"].to_numpy(),
                                 tf_group=[g.get(m) for m in v["motif_id"]])).drop_duplicates().reset_index(drop=True)
        return mp, hits
    impl = get_module("motif", cfg["motif"]["method"])
    try:
        mp = impl["motif_map"](cfg)
    except Exception:
        mp = None
    try:
        hits = impl["hits"](cfg)
    except Exception:
        hits = None
    return mp, hits


def sheet_readme(title, rows):
    return pd.DataFrame(dict(sheet=[title] + list(rows.keys()), description=[""] + list(rows.values())))


def write_book(sheets, xlsx, tsv_dir):
    os.makedirs(tsv_dir, exist_ok=True)
    for nm, df in sheets.items():
        fwrite(df, os.path.join(tsv_dir, f"{nm}.tsv"))
    from openpyxl import Workbook
    wb = Workbook()
    wb.remove(wb.active)
    for nm, df in sheets.items():
        ws = wb.create_sheet(nm)
        ws.append([str(c) for c in df.columns])
        for row in df.itertuples(index=False, name=None):
            vals = []
            for v in row:
                if v is None or (isinstance(v, float) and math.isnan(v)):
                    vals.append(None)
                elif isinstance(v, (np.bool_, bool)):
                    vals.append(bool(v))
                elif isinstance(v, np.integer):
                    vals.append(int(v))
                elif isinstance(v, np.floating):
                    vals.append(float(v))
                else:
                    vals.append(v)
            ws.append(vals)
    wb.save(xlsx)
    return xlsx


def _cut_labels(br, right, include_lowest, fmt):
    lab = []
    for i in range(len(br) - 1):
        a, b = fmt(br[i]), fmt(br[i + 1])
        if right:
            lab.append(("[" if (include_lowest and i == 0) else "(") + f"{a},{b}]")
        else:
            lab.append(f"[{a},{b}" + ("]" if (include_lowest and i == len(br) - 2) else ")"))
    return lab


def _cut(x, br, right, include_lowest=False, fmt=lambda v: "Inf" if math.isinf(v) else "%.15g" % v):
    x = np.asarray(x, float)
    labs = _cut_labels(br, right, include_lowest, fmt)
    code = np.full(len(x), -1)
    for i in range(len(br) - 1):
        lo, hi = br[i], br[i + 1]
        if right:
            sel = (x > lo) & (x <= hi)
            if include_lowest and i == 0:
                sel |= x == lo
        else:
            sel = (x >= lo) & (x < hi)
            if include_lowest and i == len(br) - 2:
                sel |= x == hi
        code[sel] = i
    return code, labs


def write_count_summaries(cfgs, od):
    names = list(cfgs.keys())
    c1 = cfgs[names[0]]
    d = load_windows(c1)
    sp = fread(os.path.join(od, "snp_peak_table.tsv.gz"))
    cre = fread(os.path.join(od, "cre_table.tsv.gz"))
    for cc in ("state_hidden", "label_encode", "label_kosoy"):   # [2026-11-30] runs without a hidden-state model
        if cc not in cre.columns:
            cre[cc] = None
        if cc not in sp.columns:
            sp[cc] = None
    ef = os.path.join(od, "effects_by_state_tfgroup.tsv")
    eff = fread(ef) if os.path.exists(ef) else None
    hb = float(c1["window"]["half_bp"])
    logf = windows_file(c1).replace(".pkl", "_log.tsv")
    dropped = math.nan
    if os.path.exists(logf):
        lg = pd.read_csv(logf, sep="\t", dtype=str)
        r = lg[lg["item"].str.contains("dropped \\(undefined LD", regex=True)]
        if len(r):
            dropped = float(str(r["value"].iloc[0]).replace(",", ""))
    if math.isnan(dropped) and d.get("truth") is not None:
        dropped = 0.0
    sp["motif_id"] = sp["motif_id"].astype(object).where(sp["motif_id"].notna(), None)
    sp["chrom"] = sp["snp_key"].str.replace(r":.*$", "", regex=True)
    sp["in_motif"] = sp["snp_type"].str.startswith("in_motif")

    def long_by_label(x, what):
        out = []
        for ls, col in LABSETS.items():
            if col not in x.columns or x[col].isna().all():
                continue
            y = x.groupby([col, what], sort=False, dropna=False).size().rename("n").reset_index()
            y.columns = ["label", what, "n"]
            y["label"] = [_lab_str(v) for v in y["label"]]
            y["label_source"] = ls
            y["share_within_label"] = y["n"] / y.groupby("label", dropna=False)["n"].transform("sum")
            out.append(y[["label_source", "label", what, "n", "share_within_label"]])
        return pd.concat(out, ignore_index=True) if out else pd.DataFrame()

    # ---------------------------------------------------------------- variant_summary.xlsx
    st = sp.groupby("snp_type", sort=True).agg(n_rows=("snp_key", "size"), n_unique_snps=("snp_key", "nunique")).reset_index()
    st["share_rows"] = st["n_rows"] / st["n_rows"].sum()
    st = pd.concat([st.rename(columns={"snp_type": "item"})[["item", "n_rows", "n_unique_snps", "share_rows"]],
                    pd.DataFrame(dict(item=["total_in_windows", "dropped_undefined_ld", "window_half_bp", "n_cres"],
                                      n_rows=[len(sp), dropped, hb, sp["peak_id"].nunique()],
                                      n_unique_snps=[sp["snp_key"].nunique(), np.nan, np.nan, np.nan],
                                      share_rows=[1, np.nan, np.nan, np.nan]))], ignore_index=True)
    im = sp[sp["in_motif"]].copy()
    mp, hits = motif_map_hits(c1, d)
    by_grp = im.groupby("tf_group", sort=False).agg(n_rows=("snp_key", "size"), n_unique_snps=("snp_key", "nunique"),
                                                    n_cres=("peak_id", "nunique")).reset_index()
    by_grp = by_grp.sort_values("n_rows", ascending=False, kind="stable").reset_index(drop=True)
    by_grp["share_rows"] = by_grp["n_rows"] / by_grp["n_rows"].sum()
    imt = im[im["motif_id"].notna() & (im["motif_id"].astype(str) != "")]
    by_tf = imt.groupby(["motif_id", "tf_group"], sort=False).agg(n_rows=("snp_key", "size"), n_unique_snps=("snp_key", "nunique")).reset_index()
    tfn = {} if mp is None else dict(zip(mp.motif_id, mp.tf_name))
    by_tf["tf_name"] = [tfn.get(m) for m in by_tf["motif_id"]]
    by_tf = by_tf[["motif_id", "tf_name", "tf_group", "n_rows", "n_unique_snps"]].sort_values("n_rows", ascending=False, kind="stable").reset_index(drop=True)
    zc, zl = _cut(np.abs(sp["caqtl_z"]), [0, 1, 2, 3, 5, 10, math.inf], right=False,
                  fmt=lambda v: "Inf" if math.isinf(v) else "%g" % v)
    zb = pd.DataFrame(dict(code=zc, snp_type=sp["snp_type"])).groupby(["code", "snp_type"], sort=True).size().rename("n").reset_index()
    zb.insert(0, "abs_z_bin", [zl[c] for c in zb["code"]])
    zb = zb.drop(columns="code")
    zb["share"] = zb["n"] / zb.groupby("abs_z_bin")["n"].transform("sum")
    chr_ = sp.groupby(["chrom", "snp_type"], sort=False).size().rename("n").reset_index()
    chr_["share"] = chr_["n"] / chr_.groupby("chrom")["n"].transform("sum")
    num = pd.to_numeric(chr_["chrom"].str.replace("chr", ""), errors="coerce")
    chr_ = chr_.assign(_k=num.fillna(np.inf)).sort_values(["_k", "chrom", "snp_type"], kind="stable").drop(columns="_k").reset_index(drop=True)
    brk = sorted(set([0, 250, 500, 1000] + list(np.arange(2000, max(2000, hb) + 1, 1000)) + [hb, math.inf]))
    brk = [b for b in brk if b <= hb or math.isinf(b)]
    dc, dl = _cut(np.abs(sp["dist_to_peak_centre"]), brk, right=True, include_lowest=True,
                  fmt=lambda v: "Inf" if math.isinf(v) else "%.6g" % v)
    db = pd.DataFrame(dict(code=dc, snp_type=sp["snp_type"])).groupby(["code", "snp_type"], sort=True).size().rename("n").reset_index()
    db.insert(0, "dist_bin", [dl[c] for c in db["code"]])
    db = db.drop(columns="code")
    db["share"] = db["n"] / db.groupby("dist_bin")["n"].transform("sum")
    vsheets = dict(snp_type=st, tf_group=by_grp, tf=by_tf, snp_type_by_label=long_by_label(sp, "snp_type"),
                   tf_group_by_label=long_by_label(im, "tf_group"), abs_z_by_snp_type=zb, chromosome=chr_, distance_to_centre=db)
    vread = sheet_readme("variant_summary.xlsx: one row of the SNP-peak table = one (SNP, peak) pair; n_unique_snps counts SNPs once", dict(
        snp_type="item = snp_type (in/out motif x in/out peak) or a run fact; n_rows = (SNP, peak) pairs; n_unique_snps; share_rows. "
                 "dropped_undefined_ld = window-variant rows dropped by the LD safeguard; window_half_bp = the half-width used (bp)",
        tf_group="in-motif variants by assigned TF group (other_motif = a motif hit in no TF group): n_rows, n_unique_snps, n_cres, share_rows",
        tf="in-motif variants by assigned motif (motif_id, tf_name = TF, tf_group): n_rows, n_unique_snps",
        snp_type_by_label="label_source (hidden = MAP hidden state of the main model, encode, kosoy), label, snp_type, n, share_within_label",
        tf_group_by_label="in-motif variants: label_source, label, tf_group, n, share_within_label",
        abs_z_by_snp_type="abs_z_bin (|caqtl_z|, left-closed), snp_type, n, share (within the bin)",
        chromosome="chrom, snp_type, n, share (within the chromosome)",
        distance_to_centre="dist_bin (|SNP - CRE centre| in bp), snp_type, n, share (within the bin)"))
    vx = os.path.join(od, "variant_summary.xlsx")
    write_book(dict(README=vread, **vsheets), vx, os.path.join(od, "variant_summary"))

    # ---------------------------------------------------------------- motif_summary.xlsx
    win_snps = set(sp["snp_key"])
    if hits is not None:
        hits = hits[hits["snp_key"].isin(win_snps)]
    if mp is not None:
        m2 = mp[mp["tf_group"].notna()]
        grp_rows = m2.groupby("tf_group", sort=False).agg(n_matrices=("motif_id", "size"),
                                                          tfs=("tf_name", lambda v: ",".join(dict.fromkeys(v)))).reset_index()
    else:
        grp_rows = pd.DataFrame(dict(tf_group=d["tf_groups"]))
    try:
        impl = get_module("motif", c1["motif"]["method"])
        ps_grp = impl["peak_sites_by_group"](c1, list(cre["peak_id"])) if impl.get("peak_sites_by_group") else None
    except Exception:
        ps_grp = None
    a1 = im.groupby("tf_group", sort=False).agg(n_snps_assigned=("snp_key", "nunique"), n_cres_with_assigned_snp=("peak_id", "nunique")).reset_index()
    g1 = grp_rows.merge(a1, on="tf_group", how="outer").sort_values("tf_group", kind="stable")
    if hits is not None:
        hh = hits[hits["tf_group"].notna()].groupby("tf_group", sort=False)["snp_key"].nunique().rename("n_snps_any_hit").reset_index()
        g1 = g1.merge(hh, on="tf_group", how="left").sort_values("tf_group", kind="stable")
    if ps_grp is not None:
        g1 = g1.merge(ps_grp, on="tf_group", how="left").sort_values("tf_group", kind="stable")
    g1 = g1.sort_values("n_snps_assigned", ascending=False, kind="stable", na_position="last").reset_index(drop=True)
    if hits is not None and mp is not None:
        x = hits.groupby("motif_id", sort=False)["snp_key"].nunique().rename("n_snps_any_hit").reset_index()
        x = mp.merge(x, on="motif_id", how="outer").sort_values("motif_id", kind="stable")
        y = imt.groupby("motif_id", sort=False).agg(n_snps_assigned=("snp_key", "nunique"), n_cres_with_assigned_snp=("peak_id", "nunique")).reset_index()
        t1 = x.merge(y, on="motif_id", how="left")
        t1 = t1.assign(_n=-t1["n_snps_any_hit"]).sort_values(["tf_group", "_n"], kind="stable", na_position="last").drop(columns="_n").reset_index(drop=True)
    else:
        t1 = by_tf
    cre_lab = cre[["peak_id", "state_hidden", "label_encode", "label_kosoy"]]
    gl = []
    for ls, col in LABSETS.items():
        if cre_lab[col].isna().all():
            continue
        x = im[["peak_id", "snp_key", "tf_group"]].merge(cre_lab[["peak_id", col]], on="peak_id").sort_values("peak_id", kind="stable")
        x = x.rename(columns={col: "label"})
        x["label"] = [_lab_str(v) for v in x["label"]]
        ncl = cre_lab.groupby(col, sort=False).size().rename("n_cres_label").reset_index().rename(columns={col: "label"})
        ncl["label"] = [_lab_str(v) for v in ncl["label"]]
        y = x.groupby(["label", "tf_group"], sort=False).agg(n_snps=("snp_key", "size"), n_cres_with_hit=("peak_id", "nunique")).reset_index()
        y = y.merge(ncl, on="label")
        y["label_source"] = ls
        y["share_of_label_snps"] = y["n_snps"] / y.groupby("label")["n_snps"].transform("sum")
        y["share_cres_with_hit"] = y["n_cres_with_hit"] / y["n_cres_label"]
        ov = x.groupby("tf_group", sort=False).size().rename("N").reset_index()
        ov["share_overall"] = ov["N"] / ov["N"].sum()
        y = y.merge(ov[["tf_group", "share_overall"]], on="tf_group")
        y["enrichment"] = y["share_of_label_snps"] / y["share_overall"]
        y = y[["label_source", "label", "tf_group", "n_snps", "n_cres_with_hit", "n_cres_label", "share_of_label_snps",
               "share_cres_with_hit", "share_overall", "enrichment"]]
        y = y.assign(_n=-y["n_snps"]).sort_values(["label", "_n", "tf_group"], kind="stable").drop(columns="_n")
        gl.append(y)
    g_by_lab = pd.concat(gl, ignore_index=True) if gl else pd.DataFrame()
    tf_by_lab = None
    if mp is not None:
        tl = []
        tfg = dict(zip(mp.motif_id, mp.tf_group))
        for ls, col in LABSETS.items():
            if cre_lab[col].isna().all():
                continue
            x = imt[["peak_id", "motif_id"]].merge(cre_lab[["peak_id", col]], on="peak_id").sort_values("peak_id", kind="stable")
            x = x.rename(columns={col: "label"})
            x["label"] = [_lab_str(v) for v in x["label"]]
            y = x.groupby(["label", "motif_id"], sort=False).size().rename("n_snps").reset_index()
            y["share_within_label"] = y["n_snps"] / y.groupby("label")["n_snps"].transform("sum")
            y["label_source"] = ls
            y["tf_name"] = [tfn.get(m) for m in y["motif_id"]]
            y["tf_group"] = [tfg.get(m) for m in y["motif_id"]]
            y = y[["label_source", "label", "motif_id", "tf_name", "tf_group", "n_snps", "share_within_label"]]
            y = y.assign(_n=-y["n_snps"]).sort_values(["label", "_n"], kind="stable").drop(columns="_n")
            tl.append(y)
        tf_by_lab = pd.concat(tl, ignore_index=True) if tl else None
    hid = None
    if eff is not None:
        prog = [m for m in names if cfgs[m]["states"]["mode"] == "programs"]
        hid = eff[eff["state_type"].isin(["hidden", "null"]) & eff["model"].isin(prog) & (eff["class_type"] == "tf_group")]
        hid = hid[["model", "state", "tf_group", "n_snps_soft", "w", "sigma2_at_median_s", "theta", "theta_se_complete", "theta_signif_complete"]]
    msheets = dict(tf_group=g1, tf=t1, tf_group_by_label=g_by_lab)
    if tf_by_lab is not None:
        msheets["tf_by_label"] = tf_by_lab
    if hid is not None and len(hid):
        msheets["hidden_state_tf_group"] = hid
    mread = sheet_readme("motif_summary.xlsx: TF = a motif matrix (motif_id, tf_name); TF grouping = tf_group from the motif -> group map", dict(
        tf_group="per TF group: n_matrices and tfs (from the map), n_snps_assigned (window SNPs whose best motif is in the group), "
                 "n_cres_with_assigned_snp, n_snps_any_hit (window SNPs with any hit of the group at the cutoff), and, if the motif module gives them, motif sites in the windows",
        tf="per motif: motif_id, tf_name, tf_group, n_snps_any_hit, n_snps_assigned, n_cres_with_assigned_snp",
        tf_group_by_label="label_source (hidden = MAP state of the main model, encode, kosoy), label, tf_group: n_snps (assigned), n_cres_with_hit, n_cres_label, "
                          "share_of_label_snps, share_cres_with_hit, share_overall (of all in-motif SNPs), enrichment = share_of_label_snps / share_overall",
        tf_by_label="label_source, label, motif_id, tf_name, tf_group, n_snps (assigned), share_within_label",
        hidden_state_tf_group="the hidden model's state x TF group rows of effects_by_state_tfgroup.tsv: n_snps_soft, w, sigma2 at the median s_CRE, theta (+ complete-data SE, too narrow, and significance)"))
    mread = mread[mread["sheet"].isin([mread["sheet"].iloc[0]] + list(msheets.keys()))].reset_index(drop=True)
    mx = os.path.join(od, "motif_summary.xlsx")
    write_book(dict(README=mread, **msheets), mx, os.path.join(od, "motif_summary"))
    return vx, mx
