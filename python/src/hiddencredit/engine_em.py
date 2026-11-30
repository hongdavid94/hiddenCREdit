"""engine_em.py -- MODULE 5, engine "gaussian_em": the v2 Gaussian EM with CRE states. Python port of
r/R/engine_em.R; the formulas, defaults, initial values (R's RNG) and the order of every M-step are the same, and the
optimizers are R's own (rcompat.py), so both languages give the same numbers.

Model (see docs/model.md):  beta_rj | state p ~ N(theta[p, tf_group(j)] delta_j, s_r w[p, class(j)]),  log s_r = gamma'x_r,
z_r | beta ~ N(sqrt(n) R beta, R); state 0 = no local genetic control. ECM: E-step per CRE, M-step theta -> w -> gamma
(cm_cycles times), then the state prior (softmax regression).
"""
import math
import re
import time

import numpy as np
import pandas as pd
import scipy.linalg as sla

from .config import num_or_inf
from .rcompat import RRandom, optim_bfgs, optimize_brent, uniroot, rsum

LOG2PI = math.log(2 * math.pi)


# ------------------------------------------------------------------------------------------------- z scale
def z_to_corr(z, n):
    return math.sqrt(n) * z / np.sqrt(n - 2 + z ** 2)


def log_jac_corr(z, n):
    return 0.5 * math.log(n) + math.log(n - 2) - 1.5 * np.log(n - 2 + z ** 2)


def _chol_upper(S):
    return sla.cholesky(S, lower=False, check_finite=False)


def _ll_from_chol(U, r):
    x = sla.solve_triangular(U, r, trans="T", lower=False, check_finite=False)
    J = len(r)
    return -0.5 * (J * LOG2PI + 2 * rsum(np.log(np.diag(U))) + rsum(x ** 2))


def gauss_ll(x, mu, S):
    return _ll_from_chol(_chol_upper(S), x - mu)


def chol2inv(U):
    inv, info = sla.lapack.dpotri(U, lower=0)
    if info != 0:
        raise np.linalg.LinAlgError("dpotri failed")
    inv = np.triu(inv)
    return inv + np.triu(inv, 1).T


# ------------------------------------------------------------------------------------------------- spec
def make_spec(cfg, d, label_groups):
    st = cfg["states"]
    mode = st["mode"]
    K = int(st["K"]) if mode == "programs" else 1
    return dict(mode=mode, K=K, P=len(label_groups) if mode == "labels" else K, label_groups=list(label_groups),
                classes=list(d["classes"]), tf_groups=list(d["tf_groups"]), ref_class=st["ref_class"],
                equal_total=st["equal_total_variance"] is True, theta_on=st["theta_on"] is True,
                theta_rho=1 / num_or_inf(st["theta_shrink_sd"]) ** 2, logw_rho=1 / num_or_inf(st["logw_shrink_sd"]) ** 2,
                theta_fam_rho=1 / num_or_inf(st.get("theta_family_sd", "none")) ** 2,
                fam_of_class=family_of_class(st.get("theta_family_map", "none"), d["classes"], d["tf_groups"]),
                starts=st.get("starts") or [], informative_seeds=int(st["informative_seeds"]), start_fold=float(st["start_fold"]),
                start_jitter_sd=float(st["start_jitter_sd"]), random_sd=float(st["random_sd"]), w_min=float(st["w_min"]),
                w_max=float(st["w_max"]),
                # [R 2026-11-25] states differ by TF composition only (cm_w); label-seeded starts; tied prior covariates
                shared_nontf_w=st.get("shared_nontf_w") is True,
                start_prior_strength=float(st.get("start_prior_strength", 1) if st.get("start_prior_strength") is not None else 1),
                prior_tied=[str(x) for x in (cfg["prior"].get("tied_covariates") or [])],
                scale_tier_tol=float(st["scale_tier_tol"]),
                n=float(cfg["likelihood"]["n_eff"]), z_scale=cfg["likelihood"]["z_scale"],
                sigma2_floor=float(cfg["likelihood"]["sigma2_floor"]), sigma2_cap=num_or_inf(cfg["likelihood"]["sigma2_cap"]),
                scale_ridge=float(cfg["scale"]["ridge"]), init_log_s=float(cfg["scale"]["init_log_s"]),
                prior_ridge=float(cfg["prior"]["ridge"]), cm_cycles=int(cfg["fit"]["cm_cycles"]))


def family_of_class(mp, classes, tf_groups):
    """TFClass family of each class for theta pooling (None = not pooled: not a TF group, not in the map, or alone in
    its family). mp = "none" or a TSV with columns tf_group, family."""
    out = [None] * len(classes)
    if mp is None or str(mp) == "none":
        return out
    import os
    if not os.path.exists(mp):
        raise FileNotFoundError(f"states.theta_family_map not found: {mp}")
    m = pd.read_csv(mp, sep="\t", dtype=str, keep_default_na=False)
    if not {"tf_group", "family"} <= set(m.columns):
        raise ValueError("theta_family_map needs columns tf_group, family")
    if m["tf_group"].duplicated().any():
        raise ValueError("theta_family_map: a tf_group appears more than once")
    fm = dict(zip(m["tf_group"], m["family"]))
    f = [fm.get(c) if (c in tf_groups and fm.get(c)) else None for c in classes]
    cnt = {}
    for x in f:
        if x is not None:
            cnt[x] = cnt.get(x, 0) + 1
    return [x if (x is not None and cnt[x] >= 2) else None for x in f]


def project_w_bounded(w, n, Tp, lo, hi):
    """w within [lo, hi] with sum(n * w) = Tp held when feasible (r/R/engine_em.R)."""
    w = np.array(w, float)
    n = np.asarray(n, float)
    fixed = np.zeros(len(w), bool)
    for _ in range(len(w) + 1):
        over = ~fixed & (w > hi)
        under = ~fixed & (w < lo)
        if not (over | under).any():
            break
        w[over] = hi
        w[under] = lo
        fixed = fixed | over | under
        rest = Tp - rsum(n[fixed] * w[fixed])
        fr = ~fixed
        if not fr.any() or rest <= 0:
            break
        w[fr] = w[fr] * rest / rsum(n[fr] * w[fr])
    return np.minimum(np.maximum(w, lo), hi)


# ------------------------------------------------------------------------------------------------- windows
def prepare_windows_v2(wins, spec, label_idx):
    n = spec["n"]
    cidx = {c: i for i, c in enumerate(spec["classes"])}
    out = []
    for w, li in zip(wins, label_idx):
        w = dict(w)
        z = np.asarray(w["z"], float)
        J = len(z)
        w["z_raw"] = z
        if spec["z_scale"] == "correlation":
            w["z"] = z_to_corr(z, n)
            w["logjac_j"] = log_jac_corr(z, n)
        else:
            w["z"] = z
            w["logjac_j"] = np.zeros(J)
        try:
            w["ci"] = np.array([cidx[c] for c in w["cls"]], dtype=np.int64)
        except KeyError:
            raise ValueError(f"unknown class in window {w['peak']}")
        w["is_grp"] = np.isin(np.asarray(w["cls"], dtype=object), spec["tf_groups"])
        w["label_idx"] = li
        R = np.asarray(w["R"], float)
        try:
            U = _chol_upper(R)
        except np.linalg.LinAlgError:
            R = R + np.diag(np.full(J, 1e-4))
            U = _chol_upper(R)
            w["jittered"] = True
        w["R"] = R
        w["delta"] = np.asarray(w["delta"], float)
        w["ll0"] = _ll_from_chol(U, w["z"])
        out.append(w)
    return out


def state_rows(par, w):
    return [w["label_idx"]] if par["mode"] == "labels" else list(range(par["P"]))


def prior_var(par, w, p, s):
    return np.minimum(np.maximum(s * par["w"][p, w["ci"]], par["sigma2_floor"]), par["sigma2_cap"])


def prior_mean(par, w, p):
    return par["theta"][p, w["ci"]] * w["delta"]


def state_loglik_post(w, m, d, n, need_post=True):
    Rs = w["R"]
    J = len(w["z"])
    Sigma = Rs + n * (Rs @ (d[:, None] * Rs))
    U = _chol_upper(Sigma)
    mean = math.sqrt(n) * (Rs @ m)
    r = w["z"] - mean
    ll = _ll_from_chol(U, r)
    if not need_post:
        return dict(ll=ll, Sigma=Sigma, mean=mean)
    P = n * Rs + np.diag(1.0 / d)
    V = chol2inv(_chol_upper(P))
    mu = V @ (math.sqrt(n) * w["z"] + m / d)
    return dict(ll=ll, mu=mu, vjj=np.diag(V).copy(), V=V)


def softmax_rows(eta):
    e = np.exp(eta - eta.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


def state_prior(X, A):
    return softmax_rows(np.column_stack([np.zeros(X.shape[0]), X @ A]))


def _lse_rows(lw):
    mx = lw.max(axis=1)
    return mx + np.log(np.exp(lw - mx[:, None]).sum(axis=1))


def mixture_loglik(LL, prior):
    return _lse_rows(np.log(prior) + LL)


def state_post(LL, prior):
    lw = np.log(prior) + LL
    G = np.exp(lw - lw.max(axis=1, keepdims=True))
    return G / G.sum(axis=1, keepdims=True)


def fit_state_prior(X, G, A0, ridge=1e-3, tied=()):
    """Softmax regression of the state posteriors G on X (R: fit_state_prior). tied: 0-based rows of A whose coefficient
    is the same for every non-null state (a tied covariate moves CREs between null and non-null only); the intercept
    (row 0) is never tied. tied empty: the v1 function exactly."""
    p, K = A0.shape
    nX = X.shape[0]
    tied = [t for t in dict.fromkeys(int(x) for x in tied) if t != 0]

    def fval(A):
        P = state_prior(X, A)
        return -rsum((G * np.log(np.maximum(P, 1e-300))).ravel()) / nX + ridge * rsum((A[1:, :] ** 2).ravel()) / 2

    def gmat(A):
        P = state_prior(X, A)
        gr = X.T @ (P - G)[:, 1:] / nX
        gr[1:, :] = gr[1:, :] + ridge * A[1:, :]
        return gr
    if not tied or K < 2:
        par, _, _ = optim_bfgs(A0.ravel(order="F"), lambda a: fval(a.reshape((p, K), order="F")),
                               lambda a: gmat(a.reshape((p, K), order="F")).ravel(order="F"), maxit=200)
        return par.reshape((p, K), order="F")
    un = [r for r in range(p) if r not in tied]
    nu = len(un) * K

    def unpack(a):
        A = np.zeros((p, K))
        A[un, :] = a[:nu].reshape((len(un), K), order="F")
        A[tied, :] = a[nu:nu + len(tied)][:, None]
        return A

    def g(a):
        gr = gmat(unpack(a))
        return np.concatenate([gr[un, :].ravel(order="F"), gr[tied, :].sum(axis=1)])
    a0 = np.concatenate([A0[un, :].ravel(order="F"), A0[tied, :].mean(axis=1)])
    par, _, _ = optim_bfgs(a0, lambda a: fval(unpack(a)), g, maxit=200)
    return unpack(par)


# ------------------------------------------------------------------------------------------------- E-step
def e_step_v2(wins, par, prior, s, need_post=True):
    Kp = prior.shape[1] - 1
    LL = np.full((len(wins), Kp + 1), np.nan)
    blocks = []
    n = par["n"]
    C = len(par["classes"])
    for i, w in enumerate(wins):
        LL[i, 0] = w["ll0"]
        rows = state_rows(par, w)
        posts = []
        for q, p in enumerate(rows):
            po = state_loglik_post(w, prior_mean(par, w, p), prior_var(par, w, p, s[i]), n, need_post)
            posts.append(po)
            LL[i, q + 1] = po["ll"]
        if not need_post:
            continue
        lw = np.log(prior[i, :]) + LL[i, :]
        g = np.exp(lw - lw.max())
        g = g / g.sum()
        ci = w["ci"]
        present = np.unique(ci)                           # rowsum groups: sorted class indices
        for q, p in enumerate(rows):
            if g[q + 1] > 1e-10:
                po = posts[q]
                cols = np.column_stack([np.ones(len(ci)), po["mu"] ** 2 + po["vjj"], w["delta"] * po["mu"], w["delta"] ** 2])
                M = np.zeros((C, 4))
                np.add.at(M, ci, cols)
                M = M[present]
                blk = np.column_stack([np.full(len(present), i), np.full(len(present), p), present, g[q + 1] * M])
                blocks.append(blk)
    S = np.vstack(blocks) if blocks else np.zeros((0, 7))
    return LL, S                                           # S columns: r, p, c (0-based), n, a, b, cc


# ------------------------------------------------------------------------------------------------- M-step
def agg_pc(S, s, P, C):
    r = S[:, 0].astype(int)
    p = S[:, 1].astype(int)
    c = S[:, 2].astype(int)
    inv = 1.0 / s[r]
    out = {}
    for name, v in (("N", S[:, 3]), ("A1", S[:, 4] * inv), ("B1", S[:, 5] * inv), ("C1", S[:, 6] * inv)):
        m = np.zeros((P, C))
        np.add.at(m, (p, c), v)
        out[name] = m
    return out


def cm_theta(ag, par):
    th = par["theta"].copy()
    if not par["theta_on"]:
        return th * 0
    fc = par["grp_cols"]
    if not len(fc):
        return th
    B = ag["B1"][:, fc]
    Cm = ag["C1"][:, fc]
    rf = par.get("theta_fam_rho", 0.0) or 0.0
    famall = par.get("fam_of_class") or [None] * len(par["classes"])
    fam = [famall[c] for c in fc]
    pooled = np.array([f is not None for f in fam])
    if not pooled.any():
        rf = 0.0
    if par["theta_rho"] == 0 and rf == 0:
        with np.errstate(divide="ignore", invalid="ignore"):
            th[:, fc] = np.where(Cm > 0, B / np.maximum(Cm, 1e-300), 0.0)
    else:
        W = par["w"][:, fc]
        rho = par["theta_rho"]
        cur = th[:, fc].copy()
        a = Cm / W
        b = B / W
        fams = sorted(set(f for f in fam if f is not None))
        fl = [np.array([i for i, f in enumerate(fam) if f == ff]) for ff in fams]
        for _ in range(200):
            tb = np.tile(cur.mean(axis=0), (cur.shape[0], 1)) if rho > 0 else np.zeros_like(cur)
            bb = b + rho * tb
            aa = a + rho
            with np.errstate(divide="ignore", invalid="ignore"):
                new = bb / aa
                if rf > 0:
                    for g in fl:
                        den = aa[:, g] + rf
                        m = (bb[:, g] / den).sum(axis=1) / np.maximum((aa[:, g] / den).sum(axis=1), 1e-300)
                        new[:, g] = (bb[:, g] + rf * m[:, None]) / den
            new[~np.isfinite(new)] = 0.0
            done = np.max(np.abs(new - cur)) < 1e-12
            cur = new
            if done or rho == 0:
                break
        th[:, fc] = cur
    return th


def cm_w(par, Amat, N):
    P = Amat.shape[0]
    n_c = par["n_c"]
    ref = par["ref"]
    free = [c for c in range(len(n_c)) if n_c[c] > 0 and c != ref]
    W = par["w"].copy()
    rho = par["logw_rho"]
    lo = math.log(par["w_min"])
    hi = math.log(par["w_max"])
    Amat = np.maximum(Amat, 0)
    m = np.log(W).mean(axis=0)
    if not (par["equal_total"] and P > 1):
        for _ in range(10 if rho > 0 else 1):
            for p in range(P):
                for c in free:
                    a = Amat[p, c]
                    nn = N[p, c]
                    if rho == 0:
                        if nn > 1e-8:
                            W[p, c] = math.exp(min(max(math.log(max(a, 1e-300) / nn), lo), hi))
                    else:
                        mc = m[c]

                        def f(u, nn=nn, a=a, mc=mc):
                            return -0.5 * nn + 0.5 * a * math.exp(-u) - rho * (u - mc)
                        if f(lo) <= 0:
                            u = lo
                        elif f(hi) >= 0:
                            u = hi
                        else:
                            u = uniroot(f, lo, hi, tol=1e-10)
                        W[p, c] = math.exp(u)
            if rho > 0:
                m = np.log(W).mean(axis=0)
    else:
        # equal total variance [R fix 2026-11-25]: per-row active-set solve inside [w_min, w_max]; every row solve starts
        # from the same eta0; T searched by optimize where every row can meet it; states.shared_nontf_w: the free non-TF
        # classes get ONE pooled w for all rows, outside the budget.
        grp = set(int(x) for x in par["grp_cols"])
        shared = [c for c in free if c not in grp] if par.get("shared_nontf_w") else []
        for c in shared:
            a = rsum(Amat[:, c])
            nn = rsum(N[:, c])
            if nn > 1e-8:
                W[:, c] = math.exp(min(max(math.log(max(a, 1e-300) / nn), lo), hi))
        cons = np.array([c for c in free if c not in shared], dtype=int)
        nF = n_c[cons].astype(float)
        Ntot = rsum(N[:, cons].ravel()) + 1e-12
        wlo, whi = par["w_min"], par["w_max"]
        eta0 = np.log(W[:, cons] * nF[None, :])
        mc = m[cons]

        def qval(p, wv):
            lw = np.log(wv)
            return rsum(-0.5 * N[p, cons] * lw - 0.5 * Amat[p, cons] / wv - 0.5 * rho * (lw - mc) ** 2) / Ntot

        def row_fit(p, Tp):
            F = len(cons)
            fixed = np.full(F, np.nan)
            wv = np.full(F, wlo)
            for _ in range(F):
                fr = np.where(np.isnan(fixed))[0]
                fx = np.where(~np.isnan(fixed))[0]
                Tr = Tp - rsum(nF[fx] * fixed[fx])
                if not len(fr) or Tr <= rsum(nF[fr]) * wlo:
                    wv[fr] = wlo
                    break
                Nf, Af, mf, nf = N[p, cons[fr]], Amat[p, cons[fr]], mc[fr], nF[fr]

                def obj(e, Tr=Tr, Nf=Nf, Af=Af, mf=mf, nf=nf):
                    with np.errstate(all="ignore"):
                        q = np.exp(e - e.max())
                        q = q / rsum(q)
                        w1 = Tr * q / nf
                        lw = np.log(w1)
                        h = (-0.5 * Nf + 0.5 * Af / w1 - rho * (lw - mf)) / Ntot
                        return rsum(-0.5 * Nf * lw - 0.5 * Af / w1 - 0.5 * rho * (lw - mf) ** 2) / Ntot, h - q * rsum(h)
                e0 = eta0[p, fr]
                if len(fr) == 1:
                    ep = e0.copy()
                else:
                    ep, _, _ = optim_bfgs(e0, lambda e: -obj(e)[0], lambda e: -obj(e)[1], maxit=500, reltol=1e-14)
                q = np.exp(ep - ep.max())
                q = q / rsum(q)
                w1 = Tr * q / nf
                over = w1 > whi * (1 + 1e-12)
                under = w1 < wlo * (1 - 1e-12)
                wv[fr] = w1
                if not (over | under).any():
                    break
                fixed[fr[over]] = whi
                fixed[fr[under]] = wlo
            fx = np.where(~np.isnan(fixed))[0]
            wv[fx] = fixed[fx]
            return wv, qval(p, wv)
        lt0 = math.log(par["T_free"])
        lr = (max(lt0 - 3, math.log(rsum(nF) * wlo) + 1e-9), min(lt0 + 3, math.log(rsum(nF) * whi) - 1e-9))
        lt_best, _ = optimize_brent(lambda lt: rsum([row_fit(p, math.exp(lt))[1] for p in range(P)]),
                                    lr[0], lr[1], maximum=True, tol=1e-6)
        Tp = math.exp(lt_best)
        for p in range(P):
            W[p, cons] = row_fit(p, Tp)[0]
        par["T_free"] = Tp
    W[:, ref] = 1.0
    par["w"] = W
    return par


def _rowsum_sorted(v, key, nkeys):
    out = np.zeros(nkeys)
    np.add.at(out, key, v)
    return out


def cm_scale(S, par, Xs):
    p = S[:, 1].astype(int)
    c = S[:, 2].astype(int)
    r = S[:, 0].astype(int)
    th = par["theta"][p, c]
    wl = par["w"][p, c]
    e = (S[:, 4] - 2 * th * S[:, 5] + th ** 2 * S[:, 6]) / wl
    present = np.unique(r)
    Mr = _rowsum_sorted(S[:, 3], r, Xs.shape[0])[present]
    Er = _rowsum_sorted(np.maximum(e, 0), r, Xs.shape[0])[present]
    if rsum(Mr) < 1e-8:
        return par["gamma"].copy()
    X = Xs[present, :]
    M, E = Mr, Er
    k = X.shape[1]
    lam = par["scale_ridge"] * Xs.shape[0]
    pen = np.concatenate([[0.0], np.ones(k - 1)])

    def obj(g):
        eta = X @ g
        return rsum(-0.5 * M * eta - 0.5 * E * np.exp(-eta)) - 0.5 * lam * rsum(pen * g ** 2)
    g = par["gamma"].copy()
    f0 = obj(g)
    for _ in range(50):
        eta = X @ g
        u = E * np.exp(-eta)
        grad = X.T @ (0.5 * (u - M)) - lam * pen * g
        H = -0.5 * (X.T @ (X * u[:, None])) - lam * np.diag(pen)
        try:
            step = np.linalg.solve(H, grad)
        except np.linalg.LinAlgError:
            step = -grad * 1e-3
        a = 1.0
        while True:
            gn = g - a * step
            fn = obj(gn)
            if math.isfinite(fn) and fn >= f0 - 1e-10:
                break
            a = a / 2
            if a < 1e-8:
                gn = g
                fn = f0
                break
        conv = np.max(np.abs(gn - g)) < 1e-9
        g = gn
        f0 = fn
        if conv:
            break
    return g


# ------------------------------------------------------------------------------------------------- init
def init_par_v2(spec, n_c, scale_names, prior_names, seed):
    rng = RRandom(seed)
    P = spec["P"]
    classes = spec["classes"]
    C = len(classes)
    if spec["ref_class"] not in classes:
        raise ValueError(f"states.ref_class not a class: {spec['ref_class']}")
    ref = classes.index(spec["ref_class"])
    starts = spec["starts"]
    informative = spec["mode"] == "programs" and seed <= spec["informative_seeds"] and len(starts) > 0
    if spec["mode"] == "labels":
        snames = list(spec["label_groups"])
    elif spec["mode"] == "none":
        snames = ["nonnull"]
    else:
        snames = [f"P{k + 1}_" + (starts[k]["name"] if informative and k < len(starts) else "random") for k in range(P)]
    W = np.ones((P, C))
    Kp = 1 if spec["mode"] == "labels" else spec["K"]
    A = np.zeros((len(prior_names), Kp))
    A[0, :] = math.log(0.1 / Kp / 0.9)
    if spec["mode"] == "programs":
        for k in range(P):
            if informative and k < len(starts):
                ups = [str(u) for u in (starts[k].get("up") or [])]
                up = [u for u in dict.fromkeys(ups) if u in classes]
                for u in up:
                    W[k, classes.index(u)] = spec["start_fold"]
                if seed > 1:
                    W[k, :] = W[k, :] * np.exp(rng.rnorm(C, 0, spec["start_jitter_sd"]))
                for l in [str(x) for x in (starts[k].get("prior_labels") or [])]:   # label-seeded state
                    s0 = spec.get("start_prior_strength", 1.0)
                    rn = f"label_{l}"
                    lc = [i for i, nm in enumerate(prior_names) if nm.startswith("label_")]
                    if rn in prior_names:
                        A[prior_names.index(rn), k] = s0
                    elif l in spec["label_groups"] and lc:                     # the reference label has no column:
                        A[0, k] = A[0, k] + s0                                 # intercept up, every other label down
                        A[lc, k] = A[lc, k] - s0
                    else:
                        print(f"start {starts[k]['name']}: prior label not in the design, ignored: {l}")
            else:
                W[k, :] = np.exp(rng.rnorm(C, 0, spec["random_sd"]))
    elif seed > 1:
        W = np.exp(rng.rnorm(P * C, 0, spec["start_jitter_sd"])).reshape((P, C), order="F")
    W[:, ref] = 1.0
    free = [c for c in range(C) if n_c[c] > 0 and c != ref]
    grp = set(i for i, c in enumerate(classes) if c in spec["tf_groups"])
    shared = [c for c in free if c not in grp] if spec.get("shared_nontf_w") else []
    if shared:
        W[:, shared] = 1.0                                   # one w for all rows (outside the budget)
    cons = [c for c in free if c not in shared]
    T_free = rsum(n_c[cons])
    if spec["equal_total"] and P > 1:
        for k in range(P):
            W[k, cons] = W[k, cons] * T_free / rsum(n_c[cons] * W[k, cons])
    gamma = np.concatenate([[spec["init_log_s"]], np.zeros(len(scale_names) - 1)])
    par = {k: spec[k] for k in ("mode", "K", "P", "classes", "tf_groups", "ref_class", "equal_total", "theta_on",
                                "theta_rho", "logw_rho", "theta_fam_rho", "fam_of_class", "shared_nontf_w", "w_min", "w_max", "n", "z_scale", "sigma2_floor",
                                "sigma2_cap", "scale_ridge", "prior_ridge")}
    par.update(ref=ref, grp_cols=np.array([i for i, c in enumerate(classes) if c in spec["tf_groups"]], dtype=int),
               state_names=snames, n_c=n_c, T_free=T_free, w=W, theta=np.zeros((P, C)), gamma=gamma, A=A,
               seed=seed, informative_start=informative, scale_names=list(scale_names), prior_names=list(prior_names),
               A_colnames=["nonnull"] if spec["mode"] == "labels" else snames)
    return par


# ------------------------------------------------------------------------------------------------- fit
def fit_em_v2(wins, Xs, Xp, spec, scale_names, prior_names, seed=1, max_iter=400, tol=1e-7, verbose=True):
    C = len(spec["classes"])
    n_c = np.bincount(np.concatenate([w["ci"] for w in wins]), minlength=C).astype(float)
    par = init_par_v2(spec, n_c, scale_names, prior_names, seed)
    trace = []
    t0 = time.time()
    it = 0
    for it in range(1, max_iter + 1):
        s = np.exp(Xs @ par["gamma"])
        prior = state_prior(Xp, par["A"])
        LL, S = e_step_v2(wins, par, prior, s)
        ll = rsum(mixture_loglik(LL, prior))
        trace.append(ll)
        G = state_post(LL, prior)
        for _ in range(spec["cm_cycles"]):
            ag = agg_pc(S, s, par["P"], C)
            par["theta"] = cm_theta(ag, par)
            Amat = ag["A1"] - 2 * par["theta"] * ag["B1"] + par["theta"] ** 2 * ag["C1"]
            par = cm_w(par, Amat, ag["N"])
            par["gamma"] = cm_scale(S, par, Xs)
            s = np.exp(Xs @ par["gamma"])
        par["A"] = fit_state_prior(Xp, G, par["A"], spec["prior_ridge"],
                                   tied=[i for i, nm in enumerate(prior_names) if nm in spec["prior_tied"]])
        if verbose:
            print("  iter %3d  loglik %.3f  P(non-null) %.4f  log s0 %.3f  T %.4g  [%.1f min]"
                  % (it, ll, float(np.mean(1 - G[:, 0])), par["gamma"][0], par["T_free"], (time.time() - t0) / 60), flush=True)
        if it > 2 and abs(trace[-1] - trace[-2]) < tol * abs(trace[-1]):
            break
    s = np.exp(Xs @ par["gamma"])
    ag = agg_pc(S, s, par["P"], C)
    par["trace"] = np.array(trace)
    par["loglik_train"] = trace[-1]
    par["iterations"] = len(trace)
    par["converged"] = len(trace) < max_iter
    par["G_train"] = G
    label_idx = np.array([w["label_idx"] if w["label_idx"] is not None else -1 for w in wins])
    par["state_mass"] = state_mass(par, G, label_idx)
    par["scale_tier"] = scale_tier_table(par, ag, S, s, spec["scale_tier_tol"])
    par["N_pc"] = ag["N"]
    par["C1_pc"] = ag["C1"]
    par["s_train"] = s
    return par


def state_mass(par, G, label_idx):
    if par["mode"] == "labels":
        return np.array([G[label_idx == p, 1].sum() for p in range(par["P"])])
    return G[:, 1:].sum(axis=0)


def scale_tier_table(par, ag, S, s, tol=2):
    P = par["P"]
    W = par["w"]
    n_c = par["n_c"]
    v_design = (W @ n_c) / n_c.sum()
    v_member = (ag["N"] * W).sum(axis=1) / np.maximum(ag["N"].sum(axis=1), 1e-12)
    p = S[:, 1].astype(int)
    c = S[:, 2].astype(int)
    r = S[:, 0].astype(int)
    wl = W[p, c]
    num = _rowsum_sorted(S[:, 3] * s[r] * wl, p, P)
    den = _rowsum_sorted(S[:, 3], p, P)
    present = np.unique(p)
    v_total = np.full(P, np.nan)
    v_total[present] = num[present] / den[present]

    def rel(v):
        if P < 2:
            return np.full(P, np.nan)
        return np.array([v[k] / np.nanmedian(np.delete(v, k)) for k in range(P)])
    out = pd.DataFrame(dict(state=par["state_names"], mass=par.get("state_mass", np.full(P, np.nan)),
                            v_design=v_design, v_member=v_member, v_total=v_total,
                            ratio_design=rel(v_design), ratio_member=rel(v_member), ratio_total=rel(v_total)))
    lt = math.log(tol)
    rd = out["ratio_design"].to_numpy()
    rt = out["ratio_total"].to_numpy()
    with np.errstate(invalid="ignore", divide="ignore"):
        out["flag_scale_tier"] = (~np.isnan(rd) & (np.abs(np.log(rd)) > lt)) | (~np.isnan(rt) & (np.abs(np.log(rt)) > lt))
    out["mode"] = par["mode"]
    return out


# ------------------------------------------------------------------------------------------------- scoring
def _lse(v):
    m = max(v)
    return m + math.log(rsum(math.exp(x - m) for x in v))


def loglik_v2(wins, Xs, Xp, par):
    s_all = np.exp(Xs @ par["gamma"])
    prior_all = state_prior(Xp, par["A"])
    rows_out = []
    for i, w in enumerate(wins):
        rows = state_rows(par, w)
        nf = np.where(~w["is_grp"])[0]
        hasf = bool(w["is_grp"].any())
        llf = [w["ll0"]]
        if hasf and len(nf):
            lls = [gauss_ll(w["z"][nf], 0.0, w["R"][np.ix_(nf, nf)])]
        elif hasf:
            lls = [0.0]
        else:
            lls = [w["ll0"]]
        for p in rows:
            po = state_loglik_post(w, prior_mean(par, w, p), prior_var(par, w, p, s_all[i]), par["n"], need_post=False)
            llf.append(po["ll"])
            if hasf and len(nf):
                lls.append(gauss_ll(w["z"][nf], po["mean"][nf], po["Sigma"][np.ix_(nf, nf)]))
            elif hasf:
                lls.append(0.0)
            else:
                lls.append(po["ll"])
        lp = np.log(prior_all[i, :])
        full = _lse(list(lp + np.array(llf)))
        sub = _lse(list(lp + np.array(lls)))
        sj = rsum(w["logjac_j"])
        rows_out.append((w["peak"], full, full + sj,
                         full - sub + rsum(w["logjac_j"][w["is_grp"]]) if hasf else 0.0, float(w["is_grp"].sum())))
    return pd.DataFrame(rows_out, columns=["peak", "loglik", "loglik_z", "loglik_tfgroup", "n_tfgroup"])


# ------------------------------------------------------------------------------------------------- posteriors
def posteriors_v2(wins, Xs, Xp, par, want_snp=False):
    s_all = np.exp(Xs @ par["gamma"])
    prior_all = state_prior(Xp, par["A"])
    pn = ["p_null", "p_nonnull"] if par["mode"] == "labels" else [f"p_state{k}" for k in range(par["P"] + 1)]
    cre, snp = [], []
    for i, w in enumerate(wins):
        rows = state_rows(par, w)
        ll = [w["ll0"]]
        mus, Vs = [], []
        for p in rows:
            po = state_loglik_post(w, prior_mean(par, w, p), prior_var(par, w, p, s_all[i]), par["n"])
            ll.append(po["ll"])
            mus.append(po["mu"])
            Vs.append(po["V"])
        lw = np.log(prior_all[i, :]) + np.array(ll)
        g = np.exp(lw - lw.max())
        g = g / g.sum()
        Eb = g[1] * mus[0]
        Eb2 = g[1] * (mus[0] ** 2 + np.diag(Vs[0]))
        for k in range(1, len(rows)):
            Eb = Eb + g[k + 1] * mus[k]
            Eb2 = Eb2 + g[k + 1] * (mus[k] ** 2 + np.diag(Vs[k]))
        R = w["R"]
        h2 = rsum(g[1:] * np.array([float(mus[k] @ R @ mus[k]) + rsum((R * Vs[k]).ravel()) for k in range(len(rows))]))
        sdb = np.sqrt(np.maximum(Eb2 - Eb ** 2, 0))
        tt = Eb / np.maximum(sdb, 1e-12)
        J = len(w["z"])
        opp = 0
        if J > 1:
            iu, ju = np.where(np.triu(np.ones((J, J), bool), 1) & (R > 0.5))
            if len(iu):
                opp = int(np.sum((np.abs(tt[iu]) > 2) & (np.abs(tt[ju]) > 2) & (np.sign(Eb[iu]) != np.sign(Eb[ju]))))
        row = dict(peak=w["peak"], chrom=w["chrom"], J=J, max_abs_z=float(np.max(np.abs(w["z_raw"]))), s_r=s_all[i])
        row.update(dict(zip(pn, g)))
        row.update(local_h2=h2, max_abs_post_beta=float(np.max(np.abs(Eb))), n_opp_sign_pairs=opp)
        cre.append(row)
        if want_snp:
            snp.append(pd.DataFrame(dict(peak=w["peak"], snp=w["snp"], **{"class": w["cls"]}, delta=w["delta"], z=w["z_raw"],
                                         post_mean_beta=Eb, post_sd_beta=sdb)))
    return pd.DataFrame(cre), (pd.concat(snp, ignore_index=True) if snp else None)


# ------------------------------------------------------------------------------------------------- tables
def param_tables(par):
    P, C = par["w"].shape
    sn, cl = par["state_names"], par["classes"]
    st = [sn[p] for c in range(C) for p in range(P)]           # as.table: column-major (state varies fastest)
    cc = [cl[c] for c in range(C) for p in range(P)]
    w = pd.DataFrame(dict(state=st, **{"class": cc}, w=par["w"].ravel(order="F")))
    nc = dict(zip(cl, par["n_c"]))
    w["n_train_variants"] = [nc[c] for c in w["class"]]
    w["sigma2_at_median_s"] = w["w"] * math.exp(par["gamma"][0])
    th = pd.DataFrame(dict(state=st, tf_group=cc, theta=par["theta"].ravel(order="F")))
    th = th[th["tf_group"].isin(par["tf_groups"])].reset_index(drop=True)
    ga = pd.DataFrame(dict(covariate=par["scale_names"], gamma=par["gamma"]))
    pr = pd.DataFrame(par["A"], columns=par["A_colnames"])
    pr.insert(0, "covariate", par["prior_names"])
    tr = pd.DataFrame(dict(iteration=np.arange(1, len(par["trace"]) + 1), loglik=par["trace"]))
    return dict(w=w, theta=th, gamma=ga, prior=pr, trace=tr)


# ------------------------------------------------------------------------------------------------- engine run
def engine_gaussian_em_run(d, cfg, tr, te, te_all, seed, cores, max_iter, posteriors, smoke):
    from .cre import build_design, label_reference, label_source
    lab = label_source(cfg)
    cre = d["cre"].copy()
    cre["label"] = lab["assign"](cre)                     # programs mode: annotation only (never in the fit)
    ref = label_reference(lab, list(cre["label"]))
    spec = make_spec(cfg, d, lab["groups"])
    Xs_all, s_names = build_design(cre, cfg["scale"]["covariates"], False, lab["groups"], ref)
    Xp_all, p_names = build_design(cre, cfg["prior"]["covariates"],
                                   cfg["prior"].get("include_labels") is True and spec["mode"] != "none", lab["groups"], ref)
    gidx = {g: i for i, g in enumerate(lab["groups"])}
    lab_all = [gidx.get(v) for v in cre["label"]]
    w_tr = prepare_windows_v2([d["wins"][i] for i in tr], spec, [lab_all[i] for i in tr])
    w_te = prepare_windows_v2([d["wins"][i] for i in te], spec, [lab_all[i] for i in te])
    print("windows", d["settings"].get("windows_id"), "| mode", spec["mode"], "| states", spec["P"], "| z scale",
          spec["z_scale"], "| train", len(w_tr), "| test", len(w_te))
    print("scale covariates:", " ".join(s_names), "\nprior covariates:", " ".join(p_names))
    par = fit_em_v2(w_tr, Xs_all[tr], Xp_all[tr], spec, s_names, p_names, seed=seed, max_iter=max_iter,
                    tol=float(cfg["fit"]["tol"]))
    ll_te = loglik_v2(w_te, Xs_all[te], Xp_all[te], par)
    st = par["scale_tier"]
    uses_labels = any(n.startswith("label_") for n in s_names + p_names)
    summ = dict(mode=spec["mode"], K=spec["K"], n_state_rows=spec["P"], z_scale=spec["z_scale"],
                informative_start=par["informative_start"], iterations=par["iterations"], converged=par["converged"],
                last_step=float(np.diff(par["trace"][-2:])[0]) if par["iterations"] > 1 else math.nan,
                loglik_train=par["loglik_train"], loglik_test=rsum(ll_te["loglik"]),
                loglik_test_z=rsum(ll_te["loglik_z"]), loglik_test_z_per_cre=float(np.mean(ll_te["loglik_z"])),
                loglik_tfgroup_test_z=rsum(ll_te["loglik_tfgroup"]), n_test_with_tfgroup=int((ll_te["n_tfgroup"] > 0).sum()),
                share_nonnull_train=float(np.mean(1 - par["G_train"][:, 0])), any_scale_tier_flag=bool(st["flag_scale_tier"].any()),
                label_reference=ref if uses_labels else None)
    free = [c for c in range(len(par["n_c"])) if par["n_c"][c] > 0 and c != par["ref"]]
    fw = par["w"][:, free]
    summ["n_w_at_max"] = int((fw >= spec["w_max"] * (1 - 1e-9)).sum())
    summ["n_w_at_min"] = int((fw <= spec["w_min"] * (1 + 1e-9)).sum())
    summ["max_w"] = float(fw.max())
    pt = param_tables(par)
    ia = sorted(list(tr) + list(te))
    order = np.argsort(np.concatenate([tr, te]), kind="stable")
    w_all = [(w_tr + w_te)[k] for k in order]
    cs, snp = posteriors_v2(w_all, Xs_all[ia], Xp_all[ia], par, want_snp=posteriors)
    cs["label"] = [cre["label"][i] for i in ia]
    cs["openness"] = [cre["openness"][i] for i in ia]
    cs["split"] = ["test" if te_all[i] else "train" for i in ia]
    print("CREs with local h2 > 1:", int((cs["local_h2"] > 1).sum()), "| with >= 1 opposite-sign LD pair:",
          int((cs["n_opp_sign_pairs"] > 0).sum()))
    summ["n_cre_local_h2_gt1"] = int((cs["local_h2"] > 1).sum())
    summ["n_cre_opp_sign_pairs"] = int((cs["n_opp_sign_pairs"] > 0).sum())
    if snp is not None:
        summ["n_snp_abs_beta_gt1"] = int((np.abs(snp["post_mean_beta"]) > 1).sum())
    # [R tier alarm 2026-11-25] are the states differences of SIZE rather than of TF composition?
    free_c = [c for c in range(len(par["n_c"])) if par["n_c"][c] > 0 and c != par["ref"]]
    grp = set(int(x) for x in par["grp_cols"])
    cons_c = [c for c in free_c if c in grp] if par.get("shared_nontf_w") else free_c
    bud = par["w"][:, cons_c] @ par["n_c"][cons_c]
    summ["tier_budget_ratio"] = float(bud.max() / bud.min()) if spec["P"] > 1 else 1.0
    pcols = [c for c in cs.columns if re.fullmatch(r"p_state[1-9][0-9]*", c)]

    def rho_max(v):
        if not pcols:
            return math.nan
        vals = [abs(pd.Series(cs[c].to_numpy(float)).corr(pd.Series(np.asarray(v, float)), method="spearman")) for c in pcols]
        vals = [x for x in vals if not math.isnan(x)]
        return max(vals) if vals else -math.inf
    if spec["mode"] == "programs":
        summ["tier_max_rho_openness"] = rho_max(cs["openness"])
        summ["tier_max_rho_max_abs_z"] = rho_max(cs["max_abs_z"])
        summ["tier_max_rho_local_h2"] = rho_max(cs["local_h2"])
    if summ["any_scale_tier_flag"] or summ["tier_budget_ratio"] > 1.001:
        from .tableio import r_num2str, signif
        print("WARNING: tier alarm -- a state differs in SIZE from the others (scale_tier.tsv flag_scale_tier; budget ratio "
              + r_num2str(signif(summ["tier_budget_ratio"], 4)) + "). Do not interpret the states before checking.")
    params = {k: v for k, v in par.items() if k != "G_train"}
    return dict(summary=summ, params=params,
                tables=dict(w=pt["w"], theta=pt["theta"], gamma=pt["gamma"], prior_coef=pt["prior"], scale_tier=st,
                            trace=pt["trace"]),
                test_loglik=ll_te, cre_states=cs, snp_posteriors=snp if posteriors else None)


def register_builtin_em_v2():
    from .registry import register_module
    register_module("engine", "gaussian_em", {
        "description": "v2 Gaussian EM: beta ~ N(theta[state,tf_group] delta, s_r w[state,class]), RSS likelihood",
        "run": engine_gaussian_em_run})
