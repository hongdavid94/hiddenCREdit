import os

import numpy as np
import pandas as pd

import hiddencredit as hc
from hiddencredit.config import windows_file
from hiddencredit.tableio import fread
from conftest import ready, sim_config


def _auc(score, truth):
    r = pd.Series(score).rank().to_numpy()
    t = np.asarray(truth, bool)
    n1, n0 = t.sum(), (~t).sum()
    return (r[t].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def test_em_none_recovers_strong_group_direction_and_active(tmp_path):
    cfg = ready(sim_config(tmp_path, mode="none", n_windows=400, max_iter=60))
    out = hc.run_fit(cfg, "primary", 1, posteriors=True)
    w = fread(os.path.join(out, "w.tsv")).set_index("class")["w"]
    th = fread(os.path.join(out, "theta.tsv")).set_index("tf_group")["theta"]
    assert w["TG_A"] > 5 * w["flank_nomotif"] and w["TG_A"] > w["TG_B"]
    assert th["TG_A"] > 0.02 and abs(th["TG_B"]) < th["TG_A"]
    d = hc.load_windows(cfg)
    cs = fread(os.path.join(out, "cre_states.tsv.gz"))
    act = pd.Series(d["truth"]["active"], index=d["cre"]["peak"]).loc[cs["peak"].astype(str)].to_numpy()
    assert _auc(1 - cs["p_state0"], act) > 0.8
    assert fread(os.path.join(out, "gamma.tsv")).set_index("covariate")["gamma"]["openness"] > 0


def test_labels_and_programs_keep_their_constraints(tmp_path):
    cfg = ready(sim_config(tmp_path, mode="labels", n_windows=250, max_iter=10,
                           extra=dict(states=dict(theta_shrink_sd=0.05, logw_shrink_sd=0.5))))
    w = fread(os.path.join(hc.run_fit(cfg, "primary", 1), "w.tsv"))
    assert sorted(set(w.state)) == sorted(["Promoter", "Enhancer", "CTCF_bound", "Other_open", "Unlabeled"])
    assert (w[w["class"] == "flank_nomotif"]["w"] == 1).all()
    cfg2 = ready(sim_config(tmp_path / "p", mode="programs", n_windows=250, max_iter=10))
    w2 = fread(os.path.join(hc.run_fit(cfg2, "primary", 1), "w.tsv"))
    tot = w2[w2["class"] != "flank_nomotif"].assign(t=lambda x: x.w * x.n_train_variants).groupby("state")["t"].sum()
    assert len(tot) == 2 and abs(tot.iloc[0] - tot.iloc[1]) / tot.mean() < 1e-4


def test_susie_engine_runs(tmp_path):
    cfg = ready(sim_config(tmp_path, engine="susie_rss", n_windows=120))
    po = fread(os.path.join(hc.run_fit(cfg, "primary", 1), "snp_posteriors.tsv.gz"))
    assert po["pip"].between(0, 1).all()


def test_single_snp_unit_correlation_scale():
    from hiddencredit.engine_em import state_loglik_post
    n = 93
    for z in (3.0, 6.0, 10.0):
        r = z / np.sqrt(n - 2 + z ** 2)
        po = state_loglik_post(dict(z=np.array([np.sqrt(n) * r]), R=np.eye(1)), np.zeros(1), np.array([1e6]), n)
        assert abs(po["mu"][0] - r) < 1e-4
        if z >= 6:
            c, s = hc.fit_susie_window(dict(peak="P", chrom="chr1", snp=["chr1:1:A:G"], z=np.array([z]), R=np.eye(1),
                                            cls=["flank_nomotif"], delta=np.zeros(1)), n=n, L=1)
            assert abs(s.pip[0] - 1) < 0.05 and abs(s.post_mean_beta[0] - r) < 0.06 and s.post_mean_beta[0] < r + 1e-9
