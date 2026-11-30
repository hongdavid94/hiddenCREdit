import os

import numpy as np
import pandas as pd
import pytest

import hiddencredit as hc
from hiddencredit.tableio import fread
from conftest import models_config, ready, sim_config, write_cfg

EFFECTS_COLS = ["model", "state", "state_type", "tf_group", "class_type", "is_reference_class", "n_snps_soft", "n_snps_train",
                "w", "sigma2_at_median_s", "median_s_cre", "theta", "theta_se_complete", "theta_lo_complete", "theta_hi_complete",
                "theta_sign", "theta_signif_complete", "theta_se_method"]
HELDOUT_COLS = ["model", "heldout_chr", "n_cre", "n_snp", "loglik_z", "loglik_fit_scale", "z_scale", "loglik_z_per_cre",
                "diff_z_vs_none", "diff_lo", "diff_hi", "diff_per_cre_vs_none", "loglik_tfgroup_z", "lead_agrees_top_z",
                "engine", "mode", "iterations", "converged", "fit"]


@pytest.mark.parametrize("G", [3, 7])
def test_three_models_end_to_end(tmp_path, G):
    f = models_config(tmp_path, n_groups=G, n_windows=140, max_iter=4)
    cfgs = hc.run_models(f)
    assert list(cfgs) == ["hidden", "encode", "kosoy"]
    c1 = cfgs["hidden"]
    d = hc.load_windows(c1)
    assert len(d["tf_groups"]) == G
    od = os.path.join(c1["paths"]["table"], c1["run_name"])
    eff = fread(os.path.join(od, "effects_by_state_tfgroup.tsv"))
    assert list(eff.columns) == EFFECTS_COLS
    assert list(dict.fromkeys(eff.model)) == ["hidden", "encode", "kosoy"]
    for m, ns in dict(hidden=2, encode=5, kosoy=4).items():
        assert (eff.model == m).sum() == (ns + 1) * (G + 3)
    sp = fread(os.path.join(od, "snp_peak_table.tsv.gz"))
    assert list(sp.columns) == hc.snp_peak_columns(["hidden", "encode", "kosoy"])
    assert len(sp) == sum(len(w["z"]) for w in d["wins"])
    assert np.allclose(sp.beta_marginal, sp.caqtl_z / np.sqrt(91 + sp.caqtl_z ** 2))
    assert not sp.pip_finemap.isna().any()
    from openpyxl import load_workbook
    assert load_workbook(os.path.join(od, "variant_summary.xlsx")).sheetnames == [
        "README", "snp_type", "tf_group", "tf", "snp_type_by_label", "tf_group_by_label", "abs_z_by_snp_type", "chromosome", "distance_to_centre"]
    assert load_workbook(os.path.join(od, "motif_summary.xlsx")).sheetnames == [
        "README", "tf_group", "tf", "tf_group_by_label", "tf_by_label", "hidden_state_tf_group"]


def test_heldout_runner(tmp_path):
    f = models_config(tmp_path, n_windows=120, max_iter=3)
    hc.run_models(f, steps=("windows",))
    g = hc.heldout_tasks(f)
    assert len(g) == 8 and list(dict.fromkeys(g.model)) == ["hidden", "encode", "kosoy", "none"]
    res = hc.run_heldout(f)
    assert list(res.columns) == HELDOUT_COLS and len(res) == 8
    assert (res[res.model == "none"].diff_z_vs_none == 0).all()
    assert ((res.diff_lo <= res.diff_z_vs_none + 1e-9) & (res.diff_hi >= res.diff_z_vs_none - 1e-9)).all()


def test_fixes_in_peak_reference_hidden_labels(tmp_path):
    assert list(hc.in_peak_bed([100, 101, 200, 201], 100, 200)) == [False, True, True, False]
    lab = dict(groups=["A", "B", "C"], ref="auto")
    assert hc.label_reference(lab, ["A", "B", "B", "C"]) == "B"
    assert hc.label_reference(lab, ["A", "C", "C", "A"]) == "A"
    f = write_cfg(tmp_path, dict(name="x", paths=dict(root=str(tmp_path)), include=["pkg:config/modules/cre/hidden.yaml"],
                                 scale=dict(covariates=["openness", "label"])))
    with pytest.raises(ValueError, match="must not use known CRE labels"):
        hc.read_config(f)
    h = hc.read_config(hc.config.pkg_file("config/run_main_models.yaml"), model="hidden6")
    assert "label" not in h["scale"]["covariates"] and h["prior"]["include_labels"] is False


def test_window_exchange_roundtrip(tmp_path):
    d = hc.simulate_window_file(n_windows=15, seed=3)
    hc.write_window_exchange(d, tmp_path / "ex")
    e = hc.read_window_exchange(tmp_path / "ex")
    for a, b in zip(d["wins"], e["wins"]):
        assert np.array_equal(a["z"], b["z"]) and np.array_equal(a["R"], b["R"]) and a["cls"] == b["cls"]


def test_shared_config_copy_identical():
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    if not os.path.isdir(os.path.join(root, "config")):
        pytest.skip("not in the monorepo")
    import filecmp
    src = os.path.join(root, "config")
    for dst in (os.path.join(root, "python", "src", "hiddencredit", "config"), os.path.join(root, "r", "inst", "config")):
        for dp, _, fs in os.walk(src):
            for fn in fs:
                rel = os.path.relpath(os.path.join(dp, fn), src)
                assert filecmp.cmp(os.path.join(src, rel), os.path.join(dst, rel), shallow=False), rel


def test_heldout_split_outputs_and_handover(tmp_path):
    """[2026-11-30] split 'heldout': per-fold tables of the fitted models, then the hand-over SNP x peak file"""
    f = models_config(tmp_path, n_windows=120, max_iter=3)
    hc.run_models(f, steps=("windows",))
    hc.run_heldout(f, steps=("fit",))
    hc.run_models(f, steps=("outputs", "handover"), split="heldout")
    cfg = hc.read_config(f)
    T = os.path.join(cfg["paths"]["table"], cfg["run_name"])
    for ch in ("chr2", "chr3"):
        u = pd.read_csv(os.path.join(T, "ho_" + ch, "fits_used.tsv"), sep="\t")
        assert list(u.model) == ["none", "hidden", "encode", "kosoy"]
    od = os.path.join(T, "handover")
    assert sorted(os.listdir(od)) == ["README.txt", "outside_motif_outside_peak_summary.tsv", "snp_peak_betas.tsv.gz",
                                      "top_outside_motif_outside_peak.tsv"]
    b = pd.read_csv(os.path.join(od, "snp_peak_betas.tsv.gz"), sep="\t")
    base = pd.read_csv(os.path.join(T, "ho_chr2", "snp_peak_table.tsv.gz"), sep="\t")
    assert len(b) == len(base) and list(b.columns[:6]) == ["snp_id", "snp_key", "chrom", "pos", "ref", "alt"]
    assert "state_hidden" not in b.columns and "post_z_none" in b.columns
    assert b.loc[~b.chrom.isin(["chr2", "chr3"]), "beta_none_heldout"].isna().all()
    x = b[b.chrom == "chr2"]
    assert np.allclose(x.beta_none_heldout, x.beta_none, equal_nan=True)
    s = pd.read_csv(os.path.join(od, "outside_motif_outside_peak_summary.tsv"), sep="\t")
    assert list(s.columns[:4]) == ["snp_type", "rows", "post_z_none_ge3", "pip_finemap_ge0_5"] and s.rows.sum() == len(b)


def test_membership_tables():
    par = dict(state_names=["P1_a", "P2_b", "P3_free"])
    cfg = dict(states=dict(label_source="encode", init_from=dict(model="encode"),
                           starts=[dict(name="a", prior_labels=["A"]), dict(name="b", prior_labels=["B"])]))
    P = np.array([[0.1, 0.8, 0.05, 0.05], [0.7, 0.1, 0.15, 0.05], [0.2, 0.1, 0.1, 0.6], [0.3, 0.3, 0.3, 0.1]])
    cs = pd.DataFrame(dict(peak=[f"p{i}" for i in range(1, 5)], chrom="chr1", split="train", label=["A", "B", "B", "C"]))
    for k in range(4):
        cs[f"p_state{k}"] = P[:, k]
    pl = pd.DataFrame(dict(peak=cs.peak, p_local_encode=[0.9, 0.2, 0.5, 0.4]))
    m = hc.membership_tables("semi", cfg, par, cs, None, pl)
    o = m["per_cre"]
    assert list(o.label_seed_state[:3]) == ["P1_a", "P2_b", "P2_b"] and pd.isna(o.label_seed_state[3])
    assert list(o.semi_state_if_local) == ["P1_a", "P2_b", "P3_free", "P1_a"]
    assert list(o.semi_map_state) == ["P1_a", "null", "P3_free", "null"]
    assert list(o.membership) == ["same as label", "same as label", "changed", "no seed state"]
    assert list(o.encode_p_local) == [0.9, 0.2, 0.5, 0.4]
    s = m["summary"]
    assert list(s.columns) == ["subset", "label_encode", "seed_state", "semi_state", "n", "row_pct"]
    a = s[(s.subset == "all CREs (state if local)") & (s.label_encode == "B")]
    assert list(a.n) == [0, 1, 1] and list(a.row_pct) == [0, 50, 50]
    assert hc.membership_tables("h", dict(states=dict(label_source="encode", starts=[dict(name="x", up=["AP-1"])])), par, cs, None) is None
