"""tableio.py -- read and write tables the way the R package does (data.table::fwrite / fread), so the files of both
languages look alike: tab-separated, TRUE/FALSE, NA written as an empty field, numbers with up to 15 significant
digits, .gz compressed when the name ends in .gz."""
import gzip
import math

import numpy as np
import pandas as pd


def _cell(v):
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return "TRUE" if v else "FALSE"
    if isinstance(v, (float, np.floating)):
        if math.isnan(v):
            return ""
        if math.isinf(v):
            return "Inf" if v > 0 else "-Inf"
        if v == int(v) and abs(v) < 1e15:
            return str(int(v))
        return "%.15g" % v
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    s = str(v)
    if isinstance(v, str) and s == "":
        return '""'                                        # data.table::fwrite writes an empty string as "" (NA as nothing)
    return "" if s == "nan" and not isinstance(v, str) else s


def fwrite(df, path):
    df = pd.DataFrame(df)
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "wt") as fh:
        fh.write("\t".join(str(c) for c in df.columns) + "\n")
        for row in df.itertuples(index=False, name=None):
            fh.write("\t".join(_cell(v) for v in row) + "\n")
    return path


def fread(path):
    df = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""], low_memory=False)
    for c in df.columns:
        if df[c].dtype == object:
            u = set(df[c].dropna().unique())
            if u and u <= {"TRUE", "FALSE"}:
                df[c] = df[c].map({"TRUE": True, "FALSE": False})
    return df


def r_num2str(x):
    """as.character() of a double in R (15 significant digits; fixed unless scientific is shorter)."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    if x == 0:
        return "0"
    sci = "%.14e" % x
    mant, ex = sci.split("e")
    mant = mant.rstrip("0").rstrip(".")
    e = int(ex)
    sci_s = f"{mant}e{'-' if e < 0 else '+'}{abs(e):02d}"
    fixed = ("%.15g" % x)
    if "e" in fixed:
        digits = len(mant.replace("-", "").replace(".", ""))
        dec = max(0, digits - 1 - e)
        fixed = ("%." + str(dec) + "f") % x
    return fixed if len(fixed) <= len(sci_s) else sci_s


def signif(x, d):
    if x == 0 or not math.isfinite(x):
        return x
    return round(x, d - int(math.floor(math.log10(abs(x)))) - 1)
