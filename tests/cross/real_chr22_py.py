"""real_chr22_py.py <out_dir> <paths.yaml>: the same 30 real chr22 windows built in Python, compared with R's."""
import os
import sys

import numpy as np

import hiddencredit as hc


def main(out, paths):
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    cfg = hc.read_config(os.path.join(root, "tests", "cross", "real_chr22_config.yaml"), paths_file=paths,
                         overrides={"paths": {"root": out, "output": "output_py"}})
    d = hc.build_windows(cfg, verbose=False)
    hc.write_window_exchange(d, os.path.join(out, "windows_py"))
    r = hc.read_window_exchange(os.path.join(out, "windows_r"))
    p = hc.read_window_exchange(os.path.join(out, "windows_py"))
    assert [w["peak"] for w in r["wins"]] == [w["peak"] for w in p["wins"]], "window order differs"
    mx, n = 0.0, 0
    for a, b in zip(r["wins"], p["wins"]):
        assert a["snp"] == b["snp"] and a["cls"] == b["cls"], a["peak"]
        assert np.array_equal(a["in_peak"], b["in_peak"]) and np.array_equal(a["ld_ok"], b["ld_ok"]), a["peak"]
        mx = max(mx, float(np.max(np.abs(a["R"] - b["R"]))), float(np.max(np.abs(a["z"] - b["z"]))), float(np.max(np.abs(a["delta"] - b["delta"]))))
        n += len(a["z"])
    cmx = max(float(np.nanmax(np.abs(r["cre"][c].to_numpy(float) - p["cre"][c].to_numpy(float)))) for c in
              ("openness", "resid_sd", "J", "in_peak_share", "n_motif_sites"))
    print(f"real chr22 window build R vs Python: {len(r['wins'])} windows, {n} variant rows; SNPs, classes, in-peak and LD flags "
          f"identical; max |diff| z/R/delta {mx:.2e}; CRE covariates {cmx:.2e}")


if __name__ == "__main__":
    main(*sys.argv[1:])
