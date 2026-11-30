"""realformat_py.py <out_dir> -- build the same windows in Python from the inputs written by realformat_r.R and write them in
the exchange format, then compare with R's (z, R, classes, deltas, in-peak flags, LD flags, the CRE table)."""
import os
import sys

import numpy as np

import hiddencredit as hc


def main(out):
    cfg = hc.read_config(os.path.join(out, "inputs", "realformat.yaml"), paths_file="")
    d = hc.build_windows(cfg, verbose=False)
    hc.write_window_exchange(d, os.path.join(out, "windows_py"))
    r = hc.read_window_exchange(os.path.join(out, "windows_r"))
    p = hc.read_window_exchange(os.path.join(out, "windows_py"))
    assert [w["peak"] for w in r["wins"]] == [w["peak"] for w in p["wins"]], "window order differs"
    mx = 0.0
    for a, b in zip(r["wins"], p["wins"]):
        assert a["snp"] == b["snp"] and a["cls"] == b["cls"], a["peak"]
        assert np.array_equal(a["in_peak"], b["in_peak"]) and np.array_equal(a["ld_ok"], b["ld_ok"])
        mx = max(mx, float(np.max(np.abs(a["R"] - b["R"]))), float(np.max(np.abs(a["z"] - b["z"]))),
                 float(np.max(np.abs(a["delta"] - b["delta"]))))
    cols = [c for c in r["cre"].columns if c in p["cre"].columns]
    for c in ("openness", "resid_sd", "J", "in_peak_share", "n_motif_sites"):
        mx = max(mx, float(np.max(np.abs(r["cre"][c].to_numpy(float) - p["cre"][c].to_numpy(float)))))
    print(f"real-format window build R vs Python: {len(r['wins'])} windows, classes/flags identical, max |diff| {mx:.2e}; "
          f"CRE columns R {list(r['cre'].columns)} / Py {list(p['cre'].columns)}")
    assert mx < 1e-10


if __name__ == "__main__":
    main(sys.argv[1])
