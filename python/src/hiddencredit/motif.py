"""motif.py -- MODULE 1 (motif -> per-SNP data). Python port of r/R/module_motif.R.

Contract (what module 3 needs): tf_groups(cfg); snp_table(cfg) -> DataFrame(snp_key, mclass, mdelta, motif_id);
peak_sites(cfg, groups, peaks) -> DataFrame(peak_id, n) or None; optional motif_map(cfg), hits(cfg),
peak_sites_by_group(cfg, peaks). No motif list is bundled (it is data): the list file is paths.motif_list.
  hits_map     generic: per-SNP hit table + motif -> TF-group map (best mapped hit by smallest p; ties by TF-group name)
  jaspar_scan  adapter for the scanner's outputs (hiddencredit.scanner.motif_scan; optional [scan] extra)
"""
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

from .config import need_path
from .registry import get_module, register_module


def read_any(f, cols=None):
    if f.endswith(".parquet"):
        return pd.read_parquet(f, columns=cols)
    return pd.read_csv(f, sep="\t", usecols=cols, keep_default_na=True, na_values=[""])


def motif_suffix(cfg):
    lst = str(cfg["motif"]["list"])
    base = "" if lst in ("", "NA", "None") else "_" + os.path.splitext(os.path.basename(lst))[0]
    return base + ("_smoke" if cfg["motif"].get("smoke") else "")


def motif_files(cfg):
    suf = motif_suffix(cfg)
    wk, tb = cfg["paths"]["motif_work"], cfg["paths"]["motif_table"]
    pc_suf = suf if cfg["motif"].get("peak_counts", "full") == "same" else re.sub("_smoke$", "", suf)
    return dict(matrices=os.path.join(wk, f"matrices{suf}.tsv"), variant_class=os.path.join(wk, f"variant_class{suf}.parquet"),
                peak_unit_counts=os.path.join(wk, f"peak_unit_counts{pc_suf}.parquet"),
                variant_hits=os.path.join(wk, f"variant_hits_1e4{suf}.parquet"),
                top5_1e5=os.path.join(tb, f"snp_motif_top5_fpr1e5{suf}.tsv.gz"), top5_1e4=os.path.join(tb, f"snp_motif_top5_fpr1e4{suf}.tsv.gz"),
                matrix_hits=os.path.join(wk, f"variant_hits_matrix_1e4{suf}.parquet"), group_map=os.path.join(wk, f"motif_group_map{suf}.tsv"))


def motif_list_file(lst):
    if lst is not None and os.path.exists(str(lst)):
        return os.path.abspath(str(lst))
    raise FileNotFoundError(f"motif list not found: {lst}. No motif list is bundled; set paths.motif_list to your list (TSV).")


def _hit_col(h, cutoff, hit_column):
    if hit_column == "auto":
        x = f"hit_{cutoff}"
        return x if x in h.columns else None
    return hit_column


def _as_bool(v):
    return v.astype(str).str.upper().isin(["TRUE", "T", "1", "1.0"])


def hits_map_snp_table(hits, mp, cutoff, hit_column="auto"):
    h = pd.DataFrame(hits).copy()
    m = pd.DataFrame(mp)[["motif_id", "tf_group"]].astype({"motif_id": str})
    if m["motif_id"].duplicated().any():
        raise ValueError("motif group map: a motif_id appears more than once")
    hc = _hit_col(h, cutoff, hit_column)
    if hc is not None:
        if hc not in h.columns:
            raise ValueError(f"motif hit table has no column {hc}")
        h = h[_as_bool(h[hc])]
    if "p" not in h.columns:
        h["p"] = np.minimum(h["p_ref"], h["p_alt"]) if {"p_ref", "p_alt"} <= set(h.columns) else np.nan
    if "score" not in h.columns:
        h["score"] = np.maximum(h["s_ref"], h["s_alt"]) if {"s_ref", "s_alt"} <= set(h.columns) else np.nan
    if h["p"].isna().all() and h["score"].isna().all():
        raise ValueError("motif hit table needs p (or p_ref/p_alt) or score (or s_ref/s_alt) to rank hits")
    h["motif_id"] = h["motif_id"].astype(str)
    gm = dict(zip(m["motif_id"], m["tf_group"]))
    h["tf_group"] = [gm.get(x) for x in h["motif_id"]]
    h.loc[h["tf_group"].isna() | (h["tf_group"].astype(str) == "") | (h["tf_group"].astype(str) == "nan"), "tf_group"] = None
    h["rk"] = h["p"] if h["p"].notna().any() else -h["score"]
    hb = h[h["tf_group"].notna()].sort_values(["snp_key", "rk", "tf_group"], kind="stable")
    best = hb[~hb["snp_key"].duplicated()]
    out = pd.DataFrame(dict(snp_key=best["snp_key"].to_numpy(), mclass=best["tf_group"].to_numpy(),
                            mdelta=best["delta"].astype(float).to_numpy(), motif_id=best["motif_id"].to_numpy()))
    oth = [k for k in dict.fromkeys(h["snp_key"]) if k not in set(out["snp_key"])]
    return pd.concat([out, pd.DataFrame(dict(snp_key=oth, mclass="other_motif", mdelta=0.0, motif_id=""))], ignore_index=True)


def _run_scan(cfg, dry_run=False):
    sc = cfg["motif"]["scan"]
    lf = motif_list_file(cfg["paths"].get("motif_list") or cfg["motif"]["list"])
    a = ["-m", "hiddencredit.scanner.motif_scan", "--fasta", need_path(cfg, "genome_fasta"), "--peaks", need_path(cfg, "peaks"),
         "--variants", need_path(cfg, "variant_alleles"), "--list", lf]
    if cfg["paths"].get("homer_known_motifs"):
        a += ["--homer-known", cfg["paths"]["homer_known_motifs"]]
    a += ["--out-work", cfg["paths"]["motif_work"], "--out-table", cfg["paths"]["motif_table"], "--suffix", motif_suffix(cfg),
          "--bg-n", str(sc["bg_n"]), "--bg-len", str(sc["bg_len"]), "--bg-seed", str(sc["bg_seed"]),
          "--window", str(int(cfg["window"]["half_bp"]))]
    if cfg["motif"].get("smoke"):
        a.append("--smoke")
    if not sc.get("sites", True):
        a.append("--no-sites")
    if sc.get("matrix_hits"):
        a.append("--matrix-hits")
    cmd = [sys.executable] + a
    if dry_run:
        return " ".join(cmd)
    os.makedirs(cfg["paths"]["motif_work"], exist_ok=True)
    os.makedirs(cfg["paths"]["motif_table"], exist_ok=True)
    subprocess.run(cmd, check=True)
    return " ".join(cmd)


def register_builtin_motif():
    def mt(cfg):
        return pd.read_csv(motif_files(cfg)["matrices"], sep="\t")

    def js_snp_table(cfg):
        cut = cfg["motif"]["cutoff"]
        vc = pd.read_parquet(motif_files(cfg)["variant_class"], columns=["snp_key", f"class_{cut}", f"delta_{cut}", f"matrix_{cut}"])
        vc.columns = ["snp_key", "mclass", "mdelta", "motif_id"]
        return vc

    def js_control_hits(cfg):
        mcol = "margin5" if cfg["motif"]["cutoff"] == "1e5" else "margin4"
        h = pd.read_parquet(motif_files(cfg)["variant_hits"], columns=["snp_key", "unit", mcol, "delta"])
        return h.rename(columns={mcol: "margin"})

    def js_motif_map(cfg):
        m = mt(cfg)
        return pd.DataFrame(dict(motif_id=m.matrix_id, tf_name=m.name, tf_group=np.where(m.panel == "A", m.unit, None), panel=m.panel))

    def js_hits(cfg):
        mcol = "margin5" if cfg["motif"]["cutoff"] == "1e5" else "margin4"
        h = pd.read_parquet(motif_files(cfg)["variant_hits"], columns=["snp_key", "unit", "matrix_id", mcol])
        A = set(mt(cfg).query("panel == 'A'").unit)
        h = h[h[mcol] >= 0]
        return pd.DataFrame(dict(snp_key=h.snp_key, motif_id=h.matrix_id, tf_group=[u if u in A else None for u in h.unit]))

    def js_peak_sites(cfg, groups, peaks=None):
        if not os.path.exists(motif_files(cfg)["peak_unit_counts"]):
            return None                                   # scan run with sites off (e.g. motif.v1): no site counts
        pu = pd.read_parquet(motif_files(cfg)["peak_unit_counts"])
        if peaks is not None:
            pu = pu[pu.peak_id.isin(set(peaks))]
        col = f"n_peak_{cfg['motif']['cutoff']}"
        pu = pu[pu.unit.isin(groups)]
        return pu.groupby("peak_id", sort=False)[col].sum().rename("n").reset_index()

    def js_peak_sites_by_group(cfg, peaks):
        if not os.path.exists(motif_files(cfg)["peak_unit_counts"]):
            return None
        pu = pd.read_parquet(motif_files(cfg)["peak_unit_counts"])
        cut = cfg["motif"]["cutoff"]
        A = set(mt(cfg).query("panel == 'A'").unit)
        pu = pu[pu.peak_id.isin(set(peaks)) & pu.unit.isin(A)]
        g = pu.groupby("unit", sort=False)
        return pd.DataFrame(dict(tf_group=list(g.groups.keys()), n_sites_in_peaks=g[f"n_peak_{cut}"].sum().to_numpy(),
                                 n_sites_in_windows=g[f"n_window_{cut}"].sum().to_numpy(),
                                 n_cres_with_site_in_window=g[f"n_window_{cut}"].apply(lambda v: int((v > 0).sum())).to_numpy()))

    register_module("motif", "jaspar_scan", dict(
        description="adapter: the 20261123 JASPAR scan outputs (panel A = TF groups; panel B = other_motif)",
        files=motif_files, tf_groups=lambda cfg: sorted(set(mt(cfg).query("panel == 'A'").unit)),
        controls=lambda cfg: sorted(set(mt(cfg).query("panel == 'control'").unit)), snp_table=js_snp_table,
        control_hits=js_control_hits, motif_map=js_motif_map, hits=js_hits, peak_sites=js_peak_sites,
        peak_sites_by_group=js_peak_sites_by_group, run=_run_scan))

    def hm_groups(cfg):
        m = read_any(need_path(cfg, "motif_group_map"))
        g = [str(x) for x in m["tf_group"] if isinstance(x, str) and x]
        return list(dict.fromkeys(g))

    def hm_hits(cfg):
        h = read_any(need_path(cfg, "motif_hits"))
        m = read_any(need_path(cfg, "motif_group_map"))
        hc = _hit_col(h, cfg["motif"]["cutoff"], cfg["motif"]["hit_column"])
        if hc is not None:
            h = h[_as_bool(h[hc])]
        gm = dict(zip(m["motif_id"].astype(str), m["tf_group"]))
        return pd.DataFrame(dict(snp_key=h["snp_key"].to_numpy(), motif_id=h["motif_id"].astype(str).to_numpy(),
                                 tf_group=[gm.get(x) if isinstance(gm.get(x), str) and gm.get(x) else None for x in h["motif_id"].astype(str)]))

    def hm_map(cfg):
        m = read_any(need_path(cfg, "motif_group_map"))
        if "tf_name" not in m.columns:
            m["tf_name"] = m["motif_id"]
        return pd.DataFrame(dict(motif_id=m.motif_id.astype(str), tf_name=m.tf_name.astype(str),
                                 tf_group=[x if isinstance(x, str) and x else None for x in m.tf_group]))

    def hm_peak_sites(cfg, groups, peaks=None):
        f = cfg["paths"].get("motif_peak_sites")
        if not f or not os.path.exists(f):
            return None
        ps = read_any(f)
        if peaks is not None:
            ps = ps[ps.peak_id.isin(set(peaks))]
        ps = ps[ps.tf_group.isin(groups)]
        return ps.groupby("peak_id", sort=False)["n"].sum().reset_index()

    def hm_by_group(cfg, peaks):
        f = cfg["paths"].get("motif_peak_sites")
        if not f or not os.path.exists(f):
            return None
        ps = read_any(f)
        ps = ps[ps.peak_id.isin(set(peaks))]
        g = ps.groupby("tf_group", sort=False)["n"]
        return pd.DataFrame(dict(tf_group=list(g.groups.keys()), n_sites_in_peaks=g.sum().to_numpy(),
                                 n_cres_with_site_in_peak=g.apply(lambda v: int((v > 0).sum())).to_numpy()))

    register_module("motif", "hits_map", dict(
        description="generic: per-SNP motif hit table + motif -> TF-group map (any grouping, any number of groups)",
        files=lambda cfg: dict(hits=cfg["paths"].get("motif_hits"), group_map=cfg["paths"].get("motif_group_map"),
                               peak_sites=cfg["paths"].get("motif_peak_sites")),
        tf_groups=hm_groups, controls=lambda cfg: [],
        snp_table=lambda cfg: hits_map_snp_table(read_any(need_path(cfg, "motif_hits")), read_any(need_path(cfg, "motif_group_map")),
                                                 cfg["motif"]["cutoff"], cfg["motif"]["hit_column"]),
        control_hits=lambda cfg: None, motif_map=hm_map, hits=hm_hits, peak_sites=hm_peak_sites, peak_sites_by_group=hm_by_group,
        run=lambda cfg, dry_run=False: print("motif method hits_map: nothing to run; supply paths.motif_hits and paths.motif_group_map")))


def run_motif_module(cfg, dry_run=False):
    return get_module("motif", cfg["motif"]["method"])["run"](cfg, dry_run)
