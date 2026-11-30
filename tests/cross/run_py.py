"""run_py.py <out_dir> <config> <window_exchange_dir> [seeds] -- the Python side of the cross-language test."""
import os
import sys
import time

import hiddencredit as hc


def main(out, config, ex, seeds="1"):
    out = os.path.abspath(out)
    os.makedirs(out, exist_ok=True)
    ov = {"paths": {"root": out, "output": "output", "window_exchange": os.path.abspath(ex)},
          "states": {"theta_family_map": os.path.join(os.path.abspath(ex), "family_map.tsv")}}
    seeds = [int(s) for s in str(seeds).split(",")]
    t0 = time.time()
    hc.run_models(config, steps=("windows", "fit", "outputs"), seeds=seeds, overrides=ov, paths_file="")
    hc.run_heldout(config, steps=("fit", "outputs"), overrides=ov, paths_file="")
    print("Python side done in %.2f min" % ((time.time() - t0) / 60))


if __name__ == "__main__":
    main(*sys.argv[1:])
