"""compare.py <r_out> <py_out> [report.json] -- compare every output table of the R run and the Python run.

For each table written by R (fits/*/*.tsv[.gz], table/<run>/*.tsv[.gz], the workbook TSVs) the Python twin must exist and
have the same columns in the same order and the same rows in the same order. Numbers are compared with
    err = |r - py| / max(|r|, |py|, 1e-6 * max|column|)     (a relative error, with a floor for values near zero)
and strings must be identical; strings holding rounded numbers (e.g. "TG_1 (25.3)", "0.988,0.91") must have the same text
around the numbers and numbers within one unit of their last printed digit. The workbooks must have the same sheets and
columns. Prints one line per table and writes a JSON report.
"""
import glob
import json
import math
import os
import re
import sys

import numpy as np
import pandas as pd

SKIP_COLS = {"summary.tsv": {"minutes", "config_file", "windows_id"}, "cre_states.tsv.gz": {"warnings"}}
NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def fread(p):
    df = pd.read_csv(p, sep="\t", keep_default_na=False, na_values=[""], quoting=3, low_memory=False, dtype=str)
    return df


def _num(s):
    try:
        v = pd.to_numeric(s.replace({"TRUE": "1", "FALSE": "0", "Inf": "inf", "-Inf": "-inf"}), errors="raise")
        return v.astype(float)
    except (ValueError, TypeError):
        return None


def _rounded_close(a, b):
    ta, tb = NUM.split(a), NUM.split(b)
    na, nb = NUM.findall(a), NUM.findall(b)
    if ta != tb or len(na) != len(nb):
        return False
    for x, y in zip(na, nb):
        fx, fy = float(x), float(y)
        mant = x.split("e")[0].split("E")[0]
        dec = len(mant.split(".")[1]) if "." in mant else 0
        ex = int(x.lower().split("e")[1]) if "e" in x.lower() else 0
        if abs(fx - fy) > 1.01 * 10 ** (ex - dec) + 1e-12 * max(abs(fx), abs(fy)):
            return False
    return True


def compare_table(pr, pp, name):
    r, p = fread(pr), fread(pp)
    res = dict(table=name, rows_r=len(r), rows_py=len(p), cols_equal=list(r.columns) == list(p.columns),
               max_err=0.0, worst_col=None, max_abs=0.0, col_err={}, n_string_diff=0, n_rounded_diff=0, problems=[])
    if not res["cols_equal"]:
        res["problems"].append(f"columns differ: R {list(r.columns)} vs Py {list(p.columns)}")
    if len(r) != len(p):
        res["problems"].append("row counts differ")
        return res
    skip = SKIP_COLS.get(os.path.basename(name), set())
    for c in r.columns:
        if c in skip or c not in p.columns:
            continue
        a, b = r[c], p[c]
        na, nb = _num(a), _num(b)
        if na is not None and nb is not None:
            x, y = na.to_numpy(), nb.to_numpy()
            nan_mismatch = np.isnan(x) != np.isnan(y)
            if nan_mismatch.any():
                res["problems"].append(f"{c}: NA pattern differs in {int(nan_mismatch.sum())} rows")
            ok = ~np.isnan(x) & ~np.isnan(y)
            inf = ok & (np.isinf(x) | np.isinf(y))
            if inf.any() and np.any(x[inf] != y[inf]):
                res["problems"].append(f"{c}: infinite values differ")
            ok &= ~inf
            if ok.any():
                scale = max(np.max(np.abs(x[ok])), np.max(np.abs(y[ok])))
                den = np.maximum(np.maximum(np.abs(x[ok]), np.abs(y[ok])), max(1e-6 * scale, 1e-12))
                e = float(np.max(np.abs(x[ok] - y[ok]) / den))
                res["col_err"][c] = (e, float(np.max(np.abs(x[ok] - y[ok]))))
                res["max_abs"] = max(res["max_abs"], float(np.max(np.abs(x[ok] - y[ok]))))
                if e > res["max_err"]:
                    res["max_err"], res["worst_col"] = e, c
        else:
            sa, sb = a.fillna("NA").astype(str).to_numpy(), b.fillna("NA").astype(str).to_numpy()
            diff = sa != sb
            if diff.any():
                rd = [_rounded_close(u, v) for u, v in zip(sa[diff], sb[diff])]
                res["n_rounded_diff"] += int(sum(rd))
                bad = int(len(rd) - sum(rd))
                if bad:
                    res["n_string_diff"] += bad
                    i = np.where(diff)[0][[k for k, v in enumerate(rd) if not v][0]]
                    res["problems"].append(f"{c}: {bad} string rows differ (first: R '{sa[i]}' vs Py '{sb[i]}')")
    return res


def compare_trees(rdir, pdir):
    out = []
    files = sorted(glob.glob(os.path.join(rdir, "output", "fits", "*", "*.tsv*")) +
                   glob.glob(os.path.join(rdir, "output", "table", "*", "*.tsv*")) +
                   glob.glob(os.path.join(rdir, "output", "table", "*", "*", "*.tsv")))
    for f in files:
        rel = os.path.relpath(f, rdir)
        g = os.path.join(pdir, rel)
        if not os.path.exists(g):
            out.append(dict(table=rel, problems=["missing in Python output"], max_err=math.nan))
            continue
        out.append(compare_table(f, g, rel))
    py_only = sorted(set(os.path.relpath(f, pdir) for f in glob.glob(os.path.join(pdir, "output", "fits", "*", "*.tsv*")) +
                         glob.glob(os.path.join(pdir, "output", "table", "*", "*.tsv*")))
                     - set(os.path.relpath(f, rdir) for f in files))
    for rel in py_only:
        out.append(dict(table=rel, problems=["only in Python output"], max_err=math.nan))
    for x in sorted(glob.glob(os.path.join(rdir, "output", "table", "*", "*.xlsx"))):
        rel = os.path.relpath(x, rdir)
        from openpyxl import load_workbook
        wr, wp = load_workbook(x, read_only=True), load_workbook(os.path.join(pdir, rel), read_only=True)
        prob = []
        if wr.sheetnames != wp.sheetnames:
            prob.append(f"sheets differ: {wr.sheetnames} vs {wp.sheetnames}")
        for s in wr.sheetnames:
            if s in wp.sheetnames:
                hr = [c.value for c in next(wr[s].iter_rows(max_row=1))]
                hp = [c.value for c in next(wp[s].iter_rows(max_row=1))]
                if hr != hp:
                    prob.append(f"{s}: columns differ")
        out.append(dict(table=rel, problems=prob, max_err=0.0, sheets=wr.sheetnames))
    return out


KEY = {"w": ("w.tsv", ["w"]), "theta": ("theta.tsv", ["theta"]), "gamma": ("gamma.tsv", ["gamma"]),
       "state-prior coefficients": ("prior_coef.tsv", None), "log-likelihood trace": ("trace.tsv", ["loglik"]),
       "held-out log-likelihood per CRE": ("test_loglik_per_cre.tsv.gz", ["loglik", "loglik_z", "loglik_tfgroup"]),
       "state probabilities": ("cre_states.tsv.gz", "p_"), "posterior mean of beta": ("snp_posteriors.tsv.gz", ["post_mean_beta"]),
       "posterior SD of beta": ("snp_posteriors.tsv.gz", ["post_sd_beta"])}


def key_parameters(res):
    out = {}
    for k, (fn, cols) in KEY.items():
        e = a = 0.0
        for x in res:
            if "finemap" in x["table"] or not x["table"].endswith("/" + fn):
                continue
            for c, (ee, aa) in x.get("col_err", {}).items():
                if cols is None and c != "covariate" or (isinstance(cols, list) and c in cols) or (isinstance(cols, str) and c.startswith(cols)):
                    e, a = max(e, ee), max(a, aa)
        out[k] = dict(max_rel=e, max_abs=a)
    fm = [x for x in res if "finemap" in x["table"] and x["table"].endswith("snp_posteriors.tsv.gz")]
    for c in ("pip", "post_mean_beta", "post_sd_beta"):
        out[f"SuSiE {c}"] = dict(max_rel=max([x["col_err"].get(c, (0, 0))[0] for x in fm] or [0]),
                                 max_abs=max([x["col_err"].get(c, (0, 0))[1] for x in fm] or [0]))
    return out


def category(t):
    if "finemap" in t:
        return "susie"
    if "/fits/" in "/" + t:
        return "em_fit"
    return "module6"


def main(rdir, pdir, report=None):
    res = compare_trees(rdir, pdir)
    for x in res:
        flag = "OK " if not x["problems"] else "BAD"
        print(f"{flag} {x['table']:<95} err {x.get('max_err', float('nan')):.2e} ({x.get('worst_col')})"
              + ("" if not x.get("n_rounded_diff") else f" rounded-number diffs {x['n_rounded_diff']}")
              + ("" if not x["problems"] else "  " + " | ".join(x["problems"][:3])))
    summ = {}
    for x in res:
        c = category(x["table"])
        s = summ.setdefault(c, dict(n_tables=0, n_bad=0, max_err=0.0))
        s["n_tables"] += 1
        s["n_bad"] += bool(x["problems"])
        if x.get("max_err") is not None and not math.isnan(x["max_err"]):
            s["max_err"] = max(s["max_err"], x["max_err"])
    kp = key_parameters(res)
    print(json.dumps(summ, indent=1))
    print("key parameters (R vs Python):")
    for k, v in kp.items():
        print(f"  {k:<34} max rel {v['max_rel']:.1e}   max abs {v['max_abs']:.1e}")
    if report:
        with open(report, "w") as fh:
            json.dump(dict(summary=summ, key_parameters=kp, tables=res), fh, indent=1, default=str)
    return summ, res


if __name__ == "__main__":
    main(*sys.argv[1:])
