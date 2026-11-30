"""Mirror of r/tests/testthat/test-hidden-states.R: hidden states differ by TF composition, not by size (R 2026-11-25)."""
import math
import os

import numpy as np

import hiddencredit as hc
from hiddencredit.engine_em import cm_w, fit_state_prior, init_par_v2, project_w_bounded
from hiddencredit.tableio import fread
from conftest import ready, sim_config

CLS8 = ["G1", "G2", "G3", "G4", "G5", "other_motif", "peak_nomotif", "flank_nomotif"]
N8 = np.array([400, 900, 700, 300, 500, 2000, 1500, 2e4], float)


def make_par(P, shared=False, w_max=1e4):
    return dict(n_c=N8.copy(), ref=7, grp_cols=np.arange(5), w=np.ones((P, 8)), logw_rho=0.0, w_min=1e-4, w_max=w_max,
                equal_total=True, shared_nontf_w=shared, T_free=float(N8[:5].sum() if shared else N8[:7].sum()))


def budgets(out, cols):
    return out["w"][:, cols] @ out["n_c"][cols]


def test_budgets_equal_when_one_state_pushes_a_group_to_w_max():
    P = 3
    N = np.tile(N8, (P, 1)) * 0.3
    A = N * 1
    A[1, 0] = N[1, 0] * 1e8                    # state 2 alone wants G1 enormous
    A[2, 3] = N[2, 3] * 8                      # state 3: a moderate preference
    out = make_par(P)
    for _ in range(20):
        out = cm_w(out, A, N)
        b = budgets(out, list(range(7)))
        assert b.max() / b.min() - 1 < 1e-8
        assert np.all(out["w"] <= 1e4 * (1 + 1e-9)) and np.all(out["w"] >= 1e-4 * (1 - 1e-9))
    assert out["w"][1, 0] == 1e4
    assert abs(b[0] - out["T_free"]) <= 1e-8 * out["T_free"]
    assert out["w"][2, 3] > out["w"][2, 1]
    assert np.all(out["w"][:, 7] == 1)


def test_old_rule_left_budgets_unequal():
    W = np.array([[1, 1, 1], [5e5, 1, 1]], float)
    n = np.array([100, 100, 100], float)
    Wc = np.minimum(np.maximum(W, 1e-4), 1e4)
    Tp = float(np.mean(Wc @ n))
    old = np.vstack([project_w_bounded(r, n, Tp, 1e-4, 1e4) for r in Wc])
    b = old @ n
    assert b.max() / b.min() > 10


def test_shared_nontf_w():
    P = 3
    N = np.tile(N8, (P, 1)) * 0.3
    A = N * 1
    A[1, 5:7] = N[1, 5:7] * 4000
    A[0, 1] = N[0, 1] * 5
    out = make_par(P, shared=True)
    for _ in range(15):
        out = cm_w(out, A, N)
    assert len(set(np.round(out["w"][:, 5], 10))) == 1 and len(set(np.round(out["w"][:, 6], 10))) == 1
    b = budgets(out, list(range(5)))
    assert b.max() / b.min() - 1 < 1e-8
    assert abs(out["w"][0, 5] - A[:, 5].sum() / N[:, 5].sum()) < 1e-8 * out["w"][0, 5]
    assert out["w"][0, 1] > out["w"][1, 1]


def test_no_bound_reached():
    P = 2
    N = np.tile(N8, (P, 1)) * 0.3
    A = N * 1
    A[0, 2] = N[0, 2] * 3
    A[1, 4] = N[1, 4] * 3
    out = make_par(P)
    for _ in range(10):
        out = cm_w(out, A, N)
    b = budgets(out, list(range(7)))
    assert b.max() / b.min() - 1 < 1e-8
    assert out["w"][0, 2] > out["w"][1, 2] and out["w"][1, 4] > out["w"][0, 4]
    assert np.all((out["w"] < 1e4) & (out["w"] > 1e-4))


def test_tied_prior_covariates():
    rng = np.random.default_rng(3)
    n = 600
    X = np.column_stack([np.ones(n), rng.normal(size=n), rng.binomial(1, 0.3, n)])
    v = np.column_stack([np.zeros(n), 0.8 * X[:, 1], 2 * X[:, 2], -np.ones(n)])
    G = np.exp(v) / np.exp(v).sum(axis=1, keepdims=True)
    A0 = np.zeros((3, 3))
    At = fit_state_prior(X, G, A0, 1e-3, tied=[1])
    assert len(set(np.round(At[1], 10))) == 1
    assert len(set(np.round(At[2], 6))) > 1
    Au = fit_state_prior(X, G, A0, 1e-3)
    assert len(set(np.round(Au[1], 6))) > 1


def test_label_seeded_starts():
    spec = dict(mode="programs", K=3, P=3, classes=CLS8, tf_groups=CLS8[:5], ref_class="flank_nomotif",
                label_groups=["Promoter", "Enhancer", "CTCF_bound"], equal_total=True, theta_on=True, theta_rho=0.0,
                logw_rho=0.0, theta_fam_rho=0.0, fam_of_class=[None] * 8, shared_nontf_w=True,
                starts=[dict(name="promoter", prior_labels=["Promoter"]), dict(name="enhancer", prior_labels=["Enhancer"])],
                informative_seeds=2, start_fold=4.0, start_jitter_sd=0.3, random_sd=0.7, start_prior_strength=3.0,
                w_min=1e-4, w_max=1e4, n=93.0, z_scale="correlation", sigma2_floor=1e-6, sigma2_cap=math.inf,
                scale_ridge=1e-3, init_log_s=math.log(0.01), prior_ridge=1e-3)
    pn = ["intercept", "label_Promoter", "label_CTCF_bound"]
    par = init_par_v2(spec, N8, ["intercept"], pn, seed=1)
    assert par["A"][1, 0] == 3
    assert par["A"][1, 1] == -3 and par["A"][2, 1] == -3
    assert par["A"][0, 1] > par["A"][0, 2]
    assert np.all(par["w"][:, 5] == 1)
    b = par["w"][:, :5] @ N8[:5]
    assert b.max() / b.min() - 1 < 1e-10


def test_short_fit_reports_tier_alarm(tmp_path):
    f = sim_config(tmp_path, mode="programs", n_windows=120, max_iter=4,
                   extra=dict(likelihood=dict(sigma2_cap=1), states=dict(shared_nontf_w=True, theta_shrink_sd=0.05, logw_shrink_sd=0.5),
                              prior=dict(tied_covariates=["openness"])))
    cfg = ready(f)
    s = fread(os.path.join(hc.run_fit(cfg, "primary", 1), "summary.tsv"))
    assert {"tier_budget_ratio", "tier_max_rho_openness", "tier_max_rho_max_abs_z", "tier_max_rho_local_h2"} <= set(s.columns)
    assert s["tier_budget_ratio"].iloc[0] < 1.001
