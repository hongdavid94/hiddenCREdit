"""susie_backends.py <window_exchange_dir> [n] -- pure-Python SuSiE-RSS vs the optional rpy2 backend (susieR itself) on
the same windows: PIP, posterior mean / SD, credible sets. Skips (exit 0) when rpy2 or R is not available."""
import sys

import numpy as np

import hiddencredit as hc
from hiddencredit.susie import susie_rss


def main(ex, n=60):
    try:
        from hiddencredit.susie import susie_rss_rpy2
        import rpy2.robjects  # noqa: F401
    except Exception as e:
        print("rpy2 backend not available:", str(e).splitlines()[0])
        return
    d = hc.read_window_exchange(ex)
    mx = dict(pip=0.0, post_mean=0.0, post_sd=0.0)
    cs_same = 0
    for w in d["wins"][: int(n)]:
        a = susie_rss(w["z"], w["R"], 93, L=min(10, len(w["z"])))
        b = susie_rss_rpy2(w["z"], w["R"], 93, L=10)
        for k in mx:
            mx[k] = max(mx[k], float(np.max(np.abs(a[k] - b[k]))))
        cs_same += [list(c) for c in a["sets"]["cs"]] == [list(c) for c in b["sets"]["cs"]]
    print(f"SuSiE pure Python vs rpy2/susieR on {int(n)} windows: max |diff| pip {mx['pip']:.2e}, post_mean {mx['post_mean']:.2e}, "
          f"post_sd {mx['post_sd']:.2e}; identical credible sets in {cs_same} / {int(n)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
