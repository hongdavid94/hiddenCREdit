"""susie.py -- SuSiE-RSS in pure Python, a statement-by-statement port of susieR 0.14.2 for the path the package uses:

  susie_rss(z, R, n, L, coverage, min_abs_corr, max_iter[, prior_weights])
    -> z adjusted by sqrt((n - 1) / (n - 2 + z^2)); XtX = (n - 1) R, Xty = sqrt(n - 1) z, yty = n - 1
    -> susie_suff_stat: standardize, IBSS (update_each_effect_ss) with the prior variance of every single effect
       estimated by optim(method = "Brent") on log V in [-30, 15] (= R's optimize, ported exactly in rcompat.py), the
       check "V = 0 if it does not beat V = 0", ELBO convergence (tol 1e-3), residual variance fixed at 1
    -> credible sets (in_CS, dedup, purity from cov2cor(XtX), min |r| >= min_abs_corr), PIP, posterior mean and SD
  estimate_s_rss(z, R, n) (method "null-mle")

Optional backend: fit_susie_rss(..., backend = "rpy2") calls susieR itself through rpy2 (pip install hiddenCREdit[rpy2]).
The pure-Python backend is the default and needs no R.
"""
import math

import numpy as np

from .rcompat import optimize_brent, rsum

M_LN_SQRT_2PI = 0.918938533204672741780329736406
SQRT_EPS = math.sqrt(2.220446049250313e-16)


def _dnorm_log(x, sd):
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.abs(x / sd)
        return -(M_LN_SQRT_2PI + 0.5 * u * u + np.log(sd))


def _lbf(V, betahat, shat2):
    return _dnorm_log(betahat, np.sqrt(V + shat2)) - _dnorm_log(betahat, np.sqrt(shat2))


def loglik(V, betahat, shat2, prior_weights):
    lbf = _lbf(V, betahat, shat2)
    lpo = lbf + np.log(prior_weights + SQRT_EPS)
    inf = np.isinf(shat2)
    lbf[inf] = 0
    lpo[inf] = 0
    maxlpo = np.max(lpo)
    w = np.exp(lpo - maxlpo)
    return math.log(rsum(w)) + maxlpo


def optimize_prior_variance(betahat, shat2, prior_weights, V_init, check_null_threshold=0.0):
    nll = lambda lV: -loglik(math.exp(lV), betahat, shat2, prior_weights)
    lV, _ = optimize_brent(nll, -30.0, 15.0, tol=1.490116119384765625e-08)
    if nll(lV) > -loglik(V_init, betahat, shat2, prior_weights):
        lV = math.log(V_init) if V_init > 0 else -math.inf
    V = math.exp(lV)
    if loglik(0.0, betahat, shat2, prior_weights) + check_null_threshold >= loglik(V, betahat, shat2, prior_weights):
        V = 0.0
    return V


def single_effect_regression_ss(Xty, dXtX, V, residual_variance, prior_weights, estimate_V=True):
    betahat = (1 / dXtX) * Xty
    shat2 = residual_variance / dXtX
    if estimate_V:
        V = optimize_prior_variance(betahat, shat2, prior_weights, V)
    lbf = _lbf(V, betahat, shat2)
    lpo = lbf + np.log(prior_weights + SQRT_EPS)
    inf = np.isinf(shat2)
    lbf[inf] = 0
    lpo[inf] = 0
    maxlpo = np.max(lpo)
    w = np.exp(lpo - maxlpo)
    wsum = rsum(w)
    alpha = w / wsum
    invV = math.inf if V == 0 else 1.0 / V                # R: 1/0 = Inf, so post_var = 0 when V = 0
    with np.errstate(divide="ignore"):
        post_var = (invV + dXtX / residual_variance) ** (-1)
    post_mean = (1 / residual_variance) * post_var * Xty
    post_mean2 = post_var + post_mean ** 2
    return dict(alpha=alpha, mu=post_mean, mu2=post_mean2, lbf=lbf, V=V, lbf_model=maxlpo + math.log(wsum))


def _ser_eloglik(dXtX, Xty, s2, Eb, Eb2):
    return -0.5 / s2 * (-2 * rsum(Eb * Xty) + rsum(dXtX * Eb2))


def _get_ER2(XtX, d, Xty, s, yty):
    B = s["alpha"] * s["mu"]
    XB2 = rsum(((B @ XtX) * B).ravel())
    betabar = B.sum(axis=0)
    postb2 = s["alpha"] * s["mu2"]
    return yty - 2 * rsum(betabar * Xty) + rsum(betabar * (XtX @ betabar)) - XB2 + rsum((d[None, :] * postb2).ravel())


def _objective(XtX, d, Xty, s, yty, n):
    return (-n / 2 * math.log(2 * math.pi * s["sigma2"]) - 1 / (2 * s["sigma2"]) * _get_ER2(XtX, d, Xty, s, yty)
            - rsum(s["KL"]))


def _cov2cor(S):
    Is = np.sqrt(1.0 / np.diag(S))
    r = Is[:, None] * S * Is[None, :]
    np.fill_diagonal(r, 1.0)
    return r


def _in_cs_x(x, coverage):
    srt = -np.sort(-x, kind="stable")
    k = int(np.sum(np.cumsum(srt) < coverage)) + 1
    o = np.argsort(-x, kind="stable")
    res = np.zeros(len(x))
    res[o[:k]] = 1
    return res


def _purity(pos, Xcorr):
    if len(pos) == 1:
        return (1.0, 1.0, 1.0)
    sub = Xcorr[np.ix_(pos, pos)]
    iu = np.triu_indices(len(pos), 1)
    jj, ii = iu[1], iu[0]
    # R's R[upper.tri(R)] is column-major: order by column, then row
    o = np.lexsort((ii, jj))
    v = np.abs(sub[ii[o], jj[o]])
    return (float(np.min(v)), rsum(v) / len(v), float(np.median(v)))


def susie_get_cs(alpha, V, Xcorr, coverage=0.95, min_abs_corr=0.5):
    include = V > 1e-9
    status = np.array([_in_cs_x(alpha[i], coverage) for i in range(alpha.shape[0])])
    cs = [np.where(status[i] != 0)[0] for i in range(alpha.shape[0])]
    claimed = [rsum(alpha[i][cs[i]]) for i in range(len(cs))]
    include = include & np.array([len(c) > 0 for c in cs])
    seen = []
    dup = []
    for c in cs:
        key = tuple(c.tolist())
        dup.append(key in seen)
        seen.append(key)
    include = include & ~np.array(dup)
    if include.sum() == 0:
        return dict(cs=[], purity=[], cs_index=[], coverage=[])
    idx = np.where(include)[0]
    cs = [cs[i] for i in idx]
    claimed = [claimed[i] for i in idx]
    purity = [_purity(c, Xcorr) for c in cs]
    is_pure = [k for k, p in enumerate(purity) if p[0] >= min_abs_corr]
    if not is_pure:
        return dict(cs=[], purity=[], cs_index=[], coverage=[])
    cs = [cs[k] for k in is_pure]
    purity = [purity[k] for k in is_pure]
    cs_index = [int(idx[k]) for k in is_pure]
    claimed = [claimed[k] for k in is_pure]
    order = np.argsort(-np.array([p[0] for p in purity]), kind="stable")
    return dict(cs=[cs[k] for k in order], purity=[purity[k] for k in order], cs_index=[cs_index[k] for k in order],
                coverage=[claimed[k] for k in order])


def susie_rss(z, R, n, L=10, coverage=0.95, min_abs_corr=0.5, max_iter=100, prior_weights=None, tol=1e-3,
              scaled_prior_variance=0.2, check_prior=True, prior_tol=1e-9):
    """SuSiE-RSS with a sample size (susieR 0.14.2 defaults: estimate prior variance by optim/Brent, residual
    variance fixed). Returns a dict with alpha, mu, mu2, V, pip, sets, niter, converged, elbo, posterior mean / SD."""
    z = np.array(z, float)
    R = np.asarray(R, float)
    p = len(z)
    if R.shape != (p, p):
        raise ValueError("The dimension of R does not agree with z")
    if n <= 1:
        raise ValueError("n must be greater than 1")
    z[np.isnan(z)] = 0
    adj = (n - 1) / (z ** 2 + n - 2)
    z = np.sqrt(adj) * z
    XtX = (n - 1) * R
    Xty = math.sqrt(n - 1) * z
    yty = (n - 1) * 1.0
    # susie_suff_stat
    if np.mean(np.abs(XtX - XtX.T)) / max(np.mean(np.abs(XtX)), 1e-300) > 100 * 2.220446049250313e-16:   # Matrix::isSymmetric
        XtX = (XtX + XtX.T) / 2
    dXtX = np.diag(XtX).copy()
    csd = np.sqrt(dXtX / (n - 1))
    csd[csd == 0] = 1
    XtX = ((1 / csd)[:, None] * XtX) / csd[None, :]
    Xty = Xty / csd
    d = np.diag(XtX).copy()
    varY = yty / (n - 1)
    if prior_weights is None:
        pw = np.full(p, 1.0 / p)
    else:
        pw = np.asarray(prior_weights, float)
        if np.all(pw == 0):
            raise ValueError("Prior weight should greater than 0 for at least one variable.")
        pw = pw / rsum(pw)
    L = min(L, p)
    s = dict(alpha=np.full((L, p), 1.0 / p), mu=np.zeros((L, p)), mu2=np.zeros((L, p)), KL=np.full(L, np.nan),
             lbf=np.full(L, np.nan), lbf_variable=np.full((L, p), np.nan), sigma2=varY, V=np.full(L, scaled_prior_variance * varY),
             pi=pw)
    XtXr = np.zeros(p)
    elbo = [-math.inf]
    bhat = (1 / d) * Xty
    shat = np.sqrt(s["sigma2"] / d)
    zz = bhat / shat
    zm = np.max(np.abs(zz[~np.isnan(zz)]))
    converged = False
    it = 0
    for it in range(1, max_iter + 1):
        for l in range(L):
            XtXr = XtXr - XtX @ (s["alpha"][l] * s["mu"][l])
            XtR = Xty - XtXr
            res = single_effect_regression_ss(XtR, d, s["V"][l], s["sigma2"], s["pi"], True)
            s["mu"][l] = res["mu"]
            s["alpha"][l] = res["alpha"]
            s["mu2"][l] = res["mu2"]
            s["V"][l] = res["V"]
            s["lbf"][l] = res["lbf_model"]
            s["lbf_variable"][l] = res["lbf"]
            s["KL"][l] = -res["lbf_model"] + _ser_eloglik(d, XtR, s["sigma2"], res["alpha"] * res["mu"], res["alpha"] * res["mu2"])
            XtXr = XtXr + XtX @ (s["alpha"][l] * s["mu"][l])
        if check_prior and np.any(s["V"] > 100 * zm ** 2):
            raise ValueError("The estimated prior variance is unreasonably large. This is usually caused by mismatch "
                             "between the summary statistics and the LD matrix.")
        e = _objective(XtX, d, Xty, s, yty, n)
        if math.isinf(e):
            raise ValueError("The objective becomes infinite. Please check the input.")
        elbo.append(e)
        if elbo[-1] - elbo[-2] < tol:
            converged = True
            break
    s["elbo"] = np.array(elbo[1:])
    s["niter"] = it
    s["converged"] = converged
    s["X_column_scale_factors"] = csd
    Xcorr = _cov2cor(XtX) if np.any(~np.isin(np.diag(XtX), [0.0, 1.0])) else XtX
    s["sets"] = susie_get_cs(s["alpha"], s["V"], Xcorr, coverage, min_abs_corr)
    inc = np.where(s["V"] > prior_tol)[0]
    a = s["alpha"][inc] if len(inc) else np.zeros((1, p))
    s["pip"] = 1 - np.prod(1 - a, axis=0)
    if len(inc):
        s["post_mean"] = (s["alpha"] * s["mu"])[inc].sum(axis=0) / csd
        s["post_sd"] = np.sqrt((s["alpha"] * s["mu2"] - (s["alpha"] * s["mu"]) ** 2)[inc].sum(axis=0)) / csd
    else:
        s["post_mean"] = np.zeros(p)
        s["post_sd"] = np.zeros(p)
    if not converged:
        import warnings
        warnings.warn(f"IBSS algorithm did not converge in {max_iter} iterations!")
    return s


def estimate_s_rss(z, R, n, r_tol=1e-8):
    z = np.array(z, float)
    z[np.isnan(z)] = 0
    ev, vec = np.linalg.eigh(np.asarray(R, float))
    ev = ev.copy()
    ev[ev < r_tol] = 0
    sigma2 = (n - 1) / (z ** 2 + n - 2)
    z = np.sqrt(sigma2) * z
    ztv = z @ vec

    def nll(s):
        dd = (1 - s) * ev + s
        return 0.5 * rsum(np.log(dd)) + 0.5 * rsum(ztv ** 2 / dd)
    v, _ = optimize_brent(nll, 0.0, 1.0, tol=1.490116119384765625e-08)
    return v


# ------------------------------------------------------------------------------------------------- optional rpy2
def susie_rss_rpy2(z, R, n, L=10, coverage=0.95, min_abs_corr=0.5, max_iter=100, prior_weights=None):
    """The same fit by susieR itself (needs rpy2 and the R package susieR)."""
    import rpy2.robjects as ro
    from rpy2.robjects import numpy2ri
    from rpy2.robjects.conversion import localconverter
    from rpy2.robjects.packages import importr
    susieR = importr("susieR")
    with localconverter(ro.default_converter + numpy2ri.converter):
        args = dict(z=np.asarray(z, float), R=np.asarray(R, float), n=float(n), L=int(min(L, len(z))), coverage=coverage,
                    min_abs_corr=min_abs_corr, max_iter=int(max_iter))
        if prior_weights is not None:
            args["prior_weights"] = np.asarray(prior_weights, float)
        fit = susieR.susie_rss(**args)
        pm = np.asarray(susieR.susie_get_posterior_mean(fit))
        psd = np.asarray(susieR.susie_get_posterior_sd(fit))
    names = list(fit.names())
    get = lambda k: fit[names.index(k)]
    sets = get("sets")
    sn = list(sets.names())
    cs_r = sets[sn.index("cs")]
    cs = [] if cs_r is ro.NULL else [np.asarray(c, int) - 1 for c in cs_r]
    purity = []
    if cs:
        pur = sets[sn.index("purity")]
        names_ = ("min.abs.corr", "mean.abs.corr", "median.abs.corr")
        try:                                               # numpy converter: a record array
            cols = [np.atleast_1d(np.asarray(pur[k], float)) for k in names_]
        except (KeyError, ValueError, IndexError, TypeError):
            cols = [np.atleast_1d(np.asarray(pur.rx2(k), float)) for k in names_]
        purity = list(zip(*cols))
    return dict(pip=np.asarray(get("pip")), post_mean=pm, post_sd=psd, V=np.asarray(get("V")), niter=int(get("niter")[0]),
                converged=bool(get("converged")[0]), alpha=np.asarray(get("alpha")),
                sets=dict(cs=cs, purity=purity, cs_index=[], coverage=[]))


def fit_susie_rss(z, R, n, backend="python", **kw):
    if backend == "rpy2":
        return susie_rss_rpy2(z, R, n, **kw)
    return susie_rss(z, R, n, **kw)
