import os

import numpy as np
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
