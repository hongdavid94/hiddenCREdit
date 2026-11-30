"""rcompat.py -- the few pieces of R's numerics that the model's results depend on, ported exactly, so the Python
package gives the same numbers as the R package (the reference):

  RRandom          R's default RNG: Mersenne-Twister with R's set.seed() scrambling, unif_rand(), rnorm() by
                   INVERSION (qnorm of a 2^27-refined uniform), runif(), sample.int() with "Rejection" sampling (R >= 3.6)
  qnorm            R's qnorm5 (Wichura AS 241)
  optim_bfgs       R's optim(method = "BFGS") = vmmin() in src/appl/optim.c (same line search, restarts, tolerances)
  optimize_brent   R's optimize() = Brent_fmin() in src/library/stats/src/optimize.c
  uniroot          R's uniroot() = R_zeroin2() in src/library/stats/src/zeroin.c
  quantile7        R's quantile(type = 7)

The algorithms are transcribed statement by statement (including the order of floating-point operations where it
matters). Remaining differences to R are in BLAS/LAPACK summation order only (about 1e-16 relative).
"""
import math

import numpy as np

DBL_EPSILON = 2.220446049250313e-16
_M = 2.3283064365386963e-10            # 2^-32
_I2_32M1 = 2.328306437080797e-10       # 1 / (2^32 - 1)


# ----------------------------------------------------------------------------------------------------- qnorm (AS 241)
def qnorm(p, mu=0.0, sigma=1.0):
    """R's qnorm(p, mu, sigma) for lower tail, non-log p (scalar)."""
    if p <= 0:
        return -math.inf
    if p >= 1:
        return math.inf
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        val = q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                         + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) / \
            (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
                 + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
              + 42.313330701600911252) * r + 1.0)
    else:
        lp = math.log(1.0 - p if q > 0 else p)
        r = math.sqrt(-lp)
        if r <= 5.0:
            r += -1.6
            val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                       + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                    + 4.6303378461565452959) * r + 1.42343711074968357734) / \
                (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                     + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                  + 2.05319162663775882187) * r + 1.0)
        elif r >= 816:
            val = r * math.sqrt(2.0)
        else:
            r += -5.0
            val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                       + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                    + 5.4637849111641143699) * r + 6.6579046435011037772) / \
                (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                     + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                  + 0.59983220655588793769) * r + 1.0)
        if q < 0.0:
            val = -val
    return mu + sigma * val


# ----------------------------------------------------------------------------------------------------- R's RNG
class RRandom:
    """R's default random number generator ("Mersenne-Twister", "Inversion", "Rejection")."""

    def __init__(self, seed=None):
        self._bg = np.random.MT19937(0)
        if seed is not None:
            self.set_seed(seed)

    def set_seed(self, seed):
        s = int(seed) & 0xFFFFFFFF
        for _ in range(50):                              # initial scrambling (RNG_Init)
            s = (69069 * s + 1) & 0xFFFFFFFF
        key = np.empty(625, dtype=np.uint32)
        for j in range(625):                             # dummy[0] = mti, dummy[1..624] = mt
            s = (69069 * s + 1) & 0xFFFFFFFF
            key[j] = s
        st = self._bg.state
        st["state"]["key"] = key[1:].copy()
        st["state"]["pos"] = 624                          # FixupSeeds: mti = N -> regenerate on the first draw
        self._bg.state = st
        return self

    def unif_rand(self):
        v = int(self._bg.random_raw()) * _M
        if v <= 0.0:
            return 0.5 * _I2_32M1
        if 1.0 - v <= 0.0:
            return 1.0 - 0.5 * _I2_32M1
        return v

    def norm_rand(self):
        big = 134217728.0                                 # 2^27
        u = self.unif_rand()
        u = int(big * u) + self.unif_rand()
        return qnorm(u / big)

    def rnorm(self, n, mean=0.0, sd=1.0):
        mean = np.broadcast_to(np.asarray(mean, float), (n,))
        sd = np.broadcast_to(np.asarray(sd, float), (n,))
        out = np.empty(n)
        for i in range(n):
            if sd[i] == 0.0 or not math.isfinite(mean[i]):
                out[i] = mean[i]                          # R draws nothing here
            else:
                out[i] = mean[i] + sd[i] * self.norm_rand()
        return out

    def runif(self, n, a=0.0, b=1.0):
        return np.array([a + (b - a) * self.unif_rand() for _ in range(n)])

    def _rbits(self, bits):
        v = 0
        for _ in range(0, bits + 1, 16):
            v1 = int(math.floor(self.unif_rand() * 65536))
            v = 65536 * v + v1
        return float(v & ((1 << bits) - 1))

    def unif_index(self, dn):
        if dn <= 0:
            return 0.0
        bits = int(math.ceil(math.log2(dn)))
        while True:
            dv = self._rbits(bits)
            if dn > dv:
                return dv

    def sample_int(self, n, size=None, replace=False):
        """R's sample.int(n, size, replace) without prob (1-based results)."""
        size = n if size is None else size
        if replace or size < 2:
            return np.array([int(self.unif_index(n)) + 1 for _ in range(size)], dtype=np.int64)
        x = list(range(n))
        out = []
        m = n
        for _ in range(size):
            j = int(self.unif_index(m))
            out.append(x[j] + 1)
            m -= 1
            x[j] = x[m]
        return np.array(out, dtype=np.int64)


# ----------------------------------------------------------------------------------------------------- optim BFGS
def optim_bfgs(par, fn, gr, maxit=100, reltol=1.490116119384765625e-08, abstol=-math.inf):
    """R's optim(par, fn, gr, method = "BFGS", control = list(maxit, reltol)) (vmmin). Returns (par, value, fail)."""
    stepredn, acctol, reltest = 0.2, 0.0001, 10.0
    b = [float(v) for v in np.asarray(par, float).ravel()]
    n = len(b)
    if maxit <= 0:
        return np.array(b), fn(np.array(b)), 0
    f = fn(np.array(b))
    if not math.isfinite(f):
        raise ValueError("initial value in 'vmmin' is not finite")
    Fmin = f
    funcount = gradcount = 1
    g = [float(v) for v in gr(np.array(b))]
    it = 1
    ilast = gradcount
    B = [[0.0] * n for _ in range(n)]
    t = [0.0] * n
    X = [0.0] * n
    c = [0.0] * n
    while True:
        if ilast == gradcount:
            for i in range(n):
                for j in range(i):
                    B[i][j] = 0.0
                B[i][i] = 1.0
        for i in range(n):
            X[i] = b[i]
            c[i] = g[i]
        gradproj = 0.0
        for i in range(n):
            s = 0.0
            for j in range(i + 1):
                s -= B[i][j] * g[j]
            for j in range(i + 1, n):
                s -= B[j][i] * g[j]
            t[i] = s
            gradproj += s * g[i]
        if gradproj < 0.0:
            steplength = 1.0
            accpoint = False
            while True:
                count = 0
                for i in range(n):
                    b[i] = X[i] + steplength * t[i]
                    if reltest + X[i] == reltest + b[i]:
                        count += 1
                if count < n:
                    f = fn(np.array(b))
                    funcount += 1
                    accpoint = math.isfinite(f) and (f <= Fmin + gradproj * steplength * acctol)
                    if not accpoint:
                        steplength *= stepredn
                if count == n or accpoint:
                    break
            enough = (f > abstol) and abs(f - Fmin) > reltol * (abs(Fmin) + reltol)
            if not enough:
                count = n
                Fmin = f
            if count < n:
                Fmin = f
                g = [float(v) for v in gr(np.array(b))]
                gradcount += 1
                it += 1
                D1 = 0.0
                for i in range(n):
                    t[i] = steplength * t[i]
                    c[i] = g[i] - c[i]
                    D1 += t[i] * c[i]
                if D1 > 0:
                    D2 = 0.0
                    for i in range(n):
                        s = 0.0
                        for j in range(i + 1):
                            s += B[i][j] * c[j]
                        for j in range(i + 1, n):
                            s += B[j][i] * c[j]
                        X[i] = s
                        D2 += s * c[i]
                    D2 = 1.0 + D2 / D1
                    for i in range(n):
                        for j in range(i + 1):
                            B[i][j] += (D2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / D1
                else:
                    ilast = gradcount
            else:
                if ilast < gradcount:
                    count = 0
                    ilast = gradcount
        else:
            count = 0
            if ilast == gradcount:
                count = n
            else:
                ilast = gradcount
        if it >= maxit:
            break
        if gradcount - ilast > 2 * n:
            ilast = gradcount
        if not (count != n or ilast != gradcount):
            break
    return np.array(b), Fmin, 0 if it < maxit else 1


# ----------------------------------------------------------------------------------------------------- optimize (Brent)
def _brent_fmin(ax, bx, f, tol):
    c = (3.0 - math.sqrt(5.0)) * 0.5
    eps = math.sqrt(DBL_EPSILON)
    a, b = ax, bx
    v = a + c * (b - a)
    w = v
    x = v
    d = 0.0
    e = 0.0
    fx = f(x)
    fv = fx
    fw = fx
    tol3 = tol / 3.0
    while True:
        xm = (a + b) * 0.5
        tol1 = eps * abs(x) + tol3
        t2 = tol1 * 2.0
        if abs(x - xm) <= t2 - (b - a) * 0.5:
            break
        p = 0.0
        q = 0.0
        r = 0.0
        if abs(e) > tol1:
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            if q > 0.0:
                p = -p
            else:
                q = -q
            r = e
            e = d
        if abs(p) >= abs(q * 0.5 * r) or p <= q * (a - x) or p >= q * (b - x):
            e = (b - x) if x < xm else (a - x)
            d = c * e
        else:
            d = p / q
            u = x + d
            if u - a < t2 or b - u < t2:
                d = tol1
                if x >= xm:
                    d = -d
        if abs(d) >= tol1:
            u = x + d
        elif d > 0.0:
            u = x + tol1
        else:
            u = x - tol1
        fu = f(u)
        if fu <= fx:
            if u < x:
                b = x
            else:
                a = x
            v = w
            w = x
            x = u
            fv = fw
            fw = fx
            fx = fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v = w
                fv = fw
                w = u
                fw = fu
            elif fu <= fv or v == x or v == w:
                v = u
                fv = fu
    return x


def optimize_brent(f, lower, upper, maximum=False, tol=DBL_EPSILON ** 0.25):
    """R's optimize(): returns (argument, objective). Like R, f is evaluated once more at the result."""
    if maximum:
        val = _brent_fmin(lower, upper, lambda x: -f(x), tol)
    else:
        val = _brent_fmin(lower, upper, f, tol)
    return val, f(val)


# ----------------------------------------------------------------------------------------------------- uniroot
def uniroot(f, lower, upper, tol=DBL_EPSILON ** 0.25, maxiter=1000):
    """R's uniroot(f, c(lower, upper), tol): the root (R_zeroin2)."""
    fa = f(lower)
    fb = f(upper)
    if fa * fb > 0:
        raise ValueError("f() values at end points not of opposite sign")
    a, b = lower, upper
    c, fc = a, fa
    maxit = maxiter + 1
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    while maxit:
        maxit -= 1
        prev_step = b - a
        if abs(fc) < abs(fb):
            a = b
            b = c
            c = a
            fa = fb
            fb = fc
            fc = fa
        tol_act = 2 * DBL_EPSILON * abs(b) + tol / 2
        new_step = (c - b) / 2
        if abs(new_step) <= tol_act or fb == 0.0:
            return b
        if abs(prev_step) >= tol_act and abs(fa) > abs(fb):
            cb = c - b
            if a == c:
                t1 = fb / fa
                p = cb * t1
                q = 1.0 - t1
            else:
                q = fa / fc
                t1 = fb / fc
                t2 = fb / fa
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0))
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0)
            if p > 0.0:
                q = -q
            else:
                p = -p
            if p < (0.75 * cb * q - abs(tol_act * q) / 2) and p < abs(prev_step * q / 2):
                new_step = p / q
        if abs(new_step) < tol_act:
            new_step = tol_act if new_step > 0.0 else -tol_act
        a = b
        fa = fb
        b += new_step
        fb = f(b)
        if (fb > 0 and fc > 0) or (fb < 0 and fc < 0):
            c = a
            fc = fa
    return b


# ----------------------------------------------------------------------------------------------------- small helpers
def quantile7(x, probs):
    """R's quantile(x, probs, type = 7, names = FALSE)."""
    x = np.sort(np.asarray(x, float))
    n = len(x)
    out = []
    for p in np.atleast_1d(probs):
        index = 1 + max(n - 1, 0) * p
        lo = math.floor(index)
        hi = math.ceil(index)
        qs = x[lo - 1]
        if index > lo and x[hi - 1] != qs:
            h = index - lo
            qs = (1 - h) * qs + h * x[hi - 1]
        out.append(qs)
    return np.array(out)


def r_median(x):
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    return float(np.median(x)) if len(x) else math.nan


def which_max(v):
    """R's which.max: first index of the maximum (NaN ignored)."""
    v = np.asarray(v, float)
    return int(np.nanargmax(v))


def rsum(x):
    """sum() as R does it for doubles (accumulated in extended precision): math.fsum, or a plain sum if any value is
    not finite (fsum cannot add +Inf and -Inf)."""
    a = np.asarray(list(x) if not isinstance(x, np.ndarray) else x, float).ravel()
    if np.all(np.isfinite(a)):
        return math.fsum(a)
    return float(np.sum(a))
