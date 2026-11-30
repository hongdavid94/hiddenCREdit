"""null_extract.py -- MODULE 2 (LD selection): pull the null tests (window variants vs far peaks) for one chromosome
from Kosoy's caQTL file.

Source: investigation/20261123_find_LD/script/03_null_extract.py (logic unchanged; paths are arguments).
Input : --windows-snps  windows_snps.tsv.gz (peak, chrom, pos, ref, alt, snp_key)
        --far-pairs     far_pairs.tsv.gz (window, far_peak, dist, bin) from ld_null_pairs() of the R package
        --caqtl         combined_results_chr<N>_sorted.gz (no header: chr start0 pos snp a1 a2 peak beta se z; z = beta/se for a2)
Output: --out           null_chr<N>.tsv.gz: window, far_peak, bin, snp_key, z_alt (z re-oriented to the hg38 ALT allele;
        a row is kept only when Kosoy's allele pair equals the model's REF/ALT pair)
Run   : python -u null_extract.py --chrom 22 --windows-snps ... --far-pairs ... --caqtl ... --out ...
"""
import argparse, time
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--chrom", required=True, help="chromosome number, e.g. 22")
ap.add_argument("--windows-snps", required=True)
ap.add_argument("--far-pairs", required=True)
ap.add_argument("--caqtl", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
CHR = str(args.chrom).replace("chr", "")
t0 = time.time()
def log(*a): print(*a, f"[{time.time() - t0:.0f}s]", flush=True)

ws = pd.read_csv(args.windows_snps, sep="\t")
ws = ws[ws.chrom == f"chr{CHR}"][["peak", "pos", "ref", "alt", "snp_key"]].rename(columns={"peak": "window"})
far = pd.read_csv(args.far_pairs, sep="\t")
far = far[far.window.isin(set(ws.window))][["window", "far_peak", "bin"]]            # windows on this chromosome
pos = np.unique(ws.pos.values); farset = set(far.far_peak)
log("chr", CHR, "| window-variant rows", len(ws), "| far pairs", len(far))

out = []
cols = ["chr", "start0", "pos", "snp", "a1", "a2", "peak", "beta", "se", "z"]
for k, ch in enumerate(pd.read_csv(args.caqtl, sep="\t", header=None, names=cols, usecols=["pos", "a1", "a2", "peak", "z"],
                                   chunksize=5_000_000, dtype={"pos": np.int64, "a1": str, "a2": str, "peak": str, "z": np.float64})):
    ch = ch[ch.pos.isin(pos) & ch.peak.isin(farset)]
    if len(ch) == 0: continue
    m = ch.merge(ws, on="pos")                                          # one row per window holding this variant
    m = m[((m.a1 == m.ref) & (m.a2 == m.alt)) | ((m.a1 == m.alt) & (m.a2 == m.ref))]
    m = m.merge(far, left_on=["window", "peak"], right_on=["window", "far_peak"])
    m["z_alt"] = np.where(m.a2 == m.alt, m.z, -m.z)
    out.append(m[["window", "far_peak", "bin", "snp_key", "z_alt"]])
    if k % 5 == 0: log("chunk", k, "| kept so far", sum(len(o) for o in out))
res = pd.concat(out, ignore_index=True).drop_duplicates(["window", "far_peak", "snp_key"])
res.to_csv(args.out, sep="\t", index=False)
log("null rows", len(res), "| (window, far peak) vectors", res.groupby(["window", "far_peak"]).ngroups)
