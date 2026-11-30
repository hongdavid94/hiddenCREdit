"""motif_scan.py -- MODULE 1 (motif): a fixed list of important microglia TF matrices (panel A) plus a background set
(panel B), scanned around every peak and scored on both alleles of every tested variant, at FPR 1e-5 AND 1e-4.

Source: investigation/20261123_motif-scan/script/01_motif_scan.py (logic unchanged). Changes: every path and switch is a
command-line argument (no hard-coded paths); the list format is detected from the list's columns.

List format "motif.v1" (motif_list_motifv1.tsv: columns group, tf, matrix_id, source, include, note, ...): JASPAR 2026
         CORE matrices and HOMER 4.10 known motifs. unit = first word of `group` (TF group V###); include=yes ->
         modeled ("A"), negative_control -> "control", drop_not_expressed -> "B" (scanned, counts as other_motif; unit =
         bg:<JASPAR cluster>). HOMER matrices (matrix_id HOMER_known_###, by order in known.motifs) need --homer-known.
List format "fixed" (e.g. config/examples/placeholder_motifs.tsv): one unit ("class") per first-column value; units
         starting with "control_" are negative controls. Panel B: every other JASPAR CORE vertebrate TFClass family that
         holds no panel-A TF; single-TF matrices only; at most 3 per family (human first, then highest information
         content). Unit = "bg:<family>". Used for "other motif" and for the top-5 ranking, never as a modeled class.
Cutoffs: per matrix, the score reached by 1e-4 / 1e-5 of positions (either strand) in --bg-n random autosomal 4,001-bp
         stretches (seed 7; < 1% N). Empirical p-value of any score = share of those background positions scoring at
         least as high (from the saved tail and quantile grid).
Steps    1 matrices; 2 calibration (cutoffs, tail scores, quantiles); 3 sites in every peak window (+-2 kb), merged per
         unit, counted per peak (inside the peak body and in the window) at both cutoffs; 4 every tested variant near a
         peak (hg38 REF/ALT): best REF and ALT score of every matrix over all positions covering the variant, both
         strands -> per unit the best matrix (smallest p on either allele); 5 class assignment at each cutoff (best
         panel-A class that passes, by p; else other_motif if any panel-B/control unit passes; else no_motif) and the
         top-5 units per variant.
Outputs (<out-work>/ unless stated; every name gets --suffix):
  [--matrix-hits: variant_hits_matrix_1e4.parquet (snp_key, motif_id, unit, s_ref, s_alt, p_ref, p_alt, hit_1e4, hit_1e5,
   delta, p, allele: the generic hit table of the R package's motif.method hits_map) and motif_group_map.tsv (motif_id, tf_group
   = the list's class)], matrices.tsv, calibration.npz, sites_panelA.parquet, peak_unit_counts.parquet, variant_hits_1e4.parquet,
  variant_class.parquet, <out-table>/snp_motif_top5_fpr1e5.tsv.gz, snp_motif_top5_fpr1e4.tsv.gz, summary_*.tsv
Inputs:
  --peaks     parquet: peak_id, chrom, start, end, centre
  --variants  parquet: chrom, pos, ref, alt, ref_match (hg38; only ref_match rows are scored)
  --fasta     hg38 genome FASTA (indexed)
Run: python motif_scan.py --fasta ... --peaks ... --variants ... --list motif_list_motifv1.tsv --homer-known <HOMER>/data/knownTFs/vertebrates/known.motifs --out-work ... --out-table ...
     (--smoke: chr22 only and 300 background stretches -- a quick code check)
"""
import argparse, os, sys, time
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd, pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pwm_tools as M  # noqa: E402

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--fasta", required=True)
ap.add_argument("--peaks", required=True)
ap.add_argument("--variants", required=True)
ap.add_argument("--list", required=True, help="motif list TSV (motif.v1: group,tf,matrix_id,source,include,note,...; fixed: class,tf,matrix_id,...)")
ap.add_argument("--homer-known", default=None, help="HOMER known.motifs file (lists with HOMER4.10 rows)")
ap.add_argument("--out-work", required=True)
ap.add_argument("--out-table", required=True)
ap.add_argument("--suffix", default="", help="added to every output name (e.g. _motifv1, _smoke)")
ap.add_argument("--smoke", action="store_true", help="chr22 only, 300 background stretches")
ap.add_argument("--no-sites", action="store_true", help="skip step 3 (peak-window sites)")
ap.add_argument("--matrix-hits", action="store_true", help="also write the generic per-(SNP, matrix) hit table and motif -> group map")
ap.add_argument("--bg-n", type=int, default=3000)
ap.add_argument("--bg-len", type=int, default=4001)
ap.add_argument("--bg-seed", type=int, default=7)
ap.add_argument("--window", type=int, default=2000, help="half width of the peak window (bp)")
ap.add_argument("--jaspar-release", default="JASPAR2026")
ap.add_argument("--cores", type=int, default=int(os.environ.get("NSLOTS", "8")))
args = ap.parse_args()

from pyjaspar import jaspardb  # noqa: E402

FA = args.fasta
WK, TB = Path(args.out_work), Path(args.out_table)
WK.mkdir(parents=True, exist_ok=True); TB.mkdir(parents=True, exist_ok=True)
W, PSEUDO, PAD, TAIL = args.window, 0.8, 40, 1e-3
FPR = {"1e4": 1e-4, "1e5": 1e-5}
SMOKE = args.smoke
BG_N, BG_LEN, BG_SEED = (300 if SMOKE else args.bg_n), args.bg_len, args.bg_seed
NB_PER_FAM = 3
NCORE = args.cores
SITES = not args.no_sites
MATRIX_HITS = args.matrix_hits
SUF = args.suffix
t0 = time.time()
def log(*a): print(*a, f"[{time.time() - t0:.0f}s]", flush=True)

# ============================================================ 1. matrices
jdb = jaspardb(release=args.jaspar_release)
lst = pd.read_csv(args.list, sep="\t")
GROUPED = "include" in lst.columns and "group" in lst.columns
if GROUPED:
    # motif.v1 format (investigation/20261123_motif-scan/script/04_build_motif_list.py): include=yes -> modeled "A"
    # (unit = TF group V###); negative_control -> "control" (unit = C##); drop_not_expressed -> background "B"
    # (unit = bg:<JASPAR cluster>, counts as other_motif); any other include value -> not scanned. HOMER matrices are
    # read from HOMER's known.motifs by their order in that file (matrix_id HOMER_known_###).
    PANEL = {"yes": "A", "negative_control": "control", "drop_not_expressed": "B"}
    skip = lst[~lst.include.isin(PANEL)]
    if len(skip): log("not scanned:", len(skip), "rows with include =", sorted(skip.include.unique()))
    lst = lst[lst.include.isin(PANEL)]
    HM = {}
    if (lst.source == "HOMER4.10").any():
        if not args.homer_known: sys.exit("the list has HOMER4.10 rows: give --homer-known (HOMER's known.motifs file)")
        k = 0
        for l in open(args.homer_known):
            if l.startswith(">"): k += 1; HM[f"HOMER_known_{k:03d}"] = []
            elif l.strip(): HM[f"HOMER_known_{k:03d}"].append([float(x) for x in l.split()])
    rows = []
    for r in lst.itertuples():
        clus = r.note.split("JASPAR cluster: ")[1].split(";")[0] if "JASPAR cluster: " in str(r.note) else "other"
        unit = r.group.split(" ")[0] if r.include != "drop_not_expressed" else f"bg:{clus}"
        if r.source == "HOMER4.10":
            P = np.array(HM[r.matrix_id]); c, name, sp, fam = 100 * P / P.sum(1, keepdims=True), r.tf, "HOMER", ""
        else:
            m = jdb.fetch_motif_by_id(r.matrix_id)
            if m.name != r.tf: log("WARNING: name mismatch", r.matrix_id, m.name, r.tf)
            c = np.array([m.counts[b] for b in "ACGT"], float).T
            name, sp, fam = m.name, (m.species[0] if m.species else ""), (m.tf_family[0] if m.tf_family else "")
        rows.append(dict(unit=unit, group=r.group, panel=PANEL[r.include], tf=r.tf, matrix_id=r.matrix_id,
                         name=name, species=sp, tfclass_family=fam, counts=c))
    mt = pd.DataFrame(rows)
else:
    rows = []
    for r in lst.itertuples():
        m = jdb.fetch_motif_by_id(r.matrix_id)
        if m.name.upper() != r.tf.upper(): log("WARNING: name mismatch", r.matrix_id, m.name, r.tf)
        rows.append(dict(unit=r[1], panel="A" if not r[1].startswith("control_") else "control", tf=r.tf,
                         matrix_id=r.matrix_id, name=m.name, species=(m.species[0] if m.species else ""),
                         tfclass_family=(m.tf_family[0] if m.tf_family else ""), counts=np.array([m.counts[b] for b in "ACGT"], float).T))
    famA = {x["tfclass_family"] for x in rows} | {"Fos-related", "Jun-related"}
    tfA = {x["tf"].upper() for x in rows}
    cand = []
    for m in jdb.fetch_motifs(collection="CORE", tax_group=["vertebrates"]):
        if "::" in m.name or not m.tf_family: continue
        fam = m.tf_family[0].strip()
        if fam in famA or m.name.upper() in tfA: continue
        c = np.array([m.counts[b] for b in "ACGT"], float).T
        cand.append(dict(unit="bg:" + fam, panel="B", tf=m.name.upper(), matrix_id=m.matrix_id, name=m.name,
                         species=(m.species[0] if m.species else ""), tfclass_family=fam, counts=c,
                         human=(m.species[0] == "9606") if m.species else False, ic=M.info_content(c, PSEUDO)))
    cb = pd.DataFrame(cand).sort_values(["unit", "human", "ic"], ascending=[True, False, False]).groupby("unit").head(NB_PER_FAM)
    mt = pd.concat([pd.DataFrame(rows), cb.drop(columns=["human", "ic"])], ignore_index=True)
mt["ic"] = [round(M.info_content(c, PSEUDO), 3) for c in mt.counts]
mt["width"] = [c.shape[0] for c in mt.counts]
PWMS = [M.pwm_log2(c, PSEUDO) for c in mt.counts]
UNITS = np.asarray(sorted(mt.unit.unique())); UIDX = {u: i for i, u in enumerate(UNITS)}
MU = np.array([UIDX[u] for u in mt.unit])                                  # unit index of each matrix
MODELED = np.array([(mt.panel[mt.unit == u].iloc[0] == "A") for u in UNITS])
log("matrices: panel A", int((mt.panel == "A").sum()), "| controls", int((mt.panel == "control").sum()),
    "| panel B", int((mt.panel == "B").sum()), "| units", len(UNITS))

# ============================================================ 2. calibration
fa = pysam.FastaFile(FA)
auto = [f"chr{i}" for i in range(1, 23)]
lens = {c: l for c, l in zip(fa.references, fa.lengths) if c in auto}
cs_ = list(lens); wts = np.array([lens[c] for c in cs_], float); wts /= wts.sum()
rng = np.random.default_rng(BG_SEED); half = BG_LEN // 2; bg = []
while len(bg) < BG_N:
    c = rng.choice(cs_, p=wts); x = int(rng.integers(half, lens[c] - half - 1))
    e = M.encode(fa.fetch(c, x - half, x + half + 1))
    if (e == 4).mean() < 0.01: bg.append(e)
bg = np.stack(bg)
QG = np.linspace(0, 1, 1001)


def calib(j):
    f, r = M.tables(PWMS[j])
    s = np.concatenate([M.score(bg, f).ravel(), M.score(bg, r).ravel()])
    thr = {k: float(np.quantile(s, 1 - v)) for k, v in FPR.items()}
    tail = np.sort(s[s >= np.quantile(s, 1 - TAIL)]).astype(np.float32)
    return thr["1e4"], thr["1e5"], tail, np.quantile(s, QG).astype(np.float32), len(s)


with Pool(NCORE) as pool:
    cal = pool.map(calib, range(len(PWMS)))
mt["thr4"] = [c[0] for c in cal]; mt["thr5"] = [c[1] for c in cal]
TAILS = [c[2] for c in cal]; QGRID = [c[3] for c in cal]; NBG = cal[0][4]
THR4 = mt.thr4.values.astype(np.float32); THR5 = mt.thr5.values.astype(np.float32)
np.savez_compressed(WK / f"calibration{SUF}.npz", matrix_id=mt.matrix_id.values, n_positions=NBG,
                    **{f"tail_{i}": t for i, t in enumerate(TAILS)}, qgrid=np.stack(QGRID), qprob=QG)
mt.drop(columns="counts").to_csv(WK / f"matrices{SUF}.tsv", sep="\t", index=False)
log("calibration done |", NBG, "background positions per matrix")


def pval(j, s):
    """Empirical p of scores s for matrix j: share of background positions scoring >= s."""
    s = np.asarray(s, np.float32); t = TAILS[j]; p = np.empty(s.shape, np.float64)
    hi = s >= t[0]
    p[hi] = np.maximum(len(t) - np.searchsorted(t, s[hi], "left"), 0.5) / NBG
    p[~hi] = 1 - np.interp(s[~hi], QGRID[j], QG)
    return np.clip(p, 0.5 / NBG, 1)


# ============================================================ 3. sites in the peak windows
def scan(codes):
    out, c2 = [], codes[None, :]
    for j, pw in enumerate(PWMS):
        f, r = M.tables(pw); w = pw.shape[0]
        s = np.maximum(M.score(c2, f)[0], M.score(c2, r)[0]); k = np.where(s >= THR4[j])[0]
        if len(k): out.append(pd.DataFrame({"start": k, "end": k + w, "j": j, "score": s[k]}))
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["start", "end", "j", "score"])


def merge_sites(h):
    """Overlapping hits of one unit -> one site keeping the hit with the smallest p."""
    if len(h) == 0: return h
    h = h.copy(); h["p"] = 0.0
    for j, ix in h.groupby("j").groups.items(): h.loc[ix, "p"] = pval(j, h.loc[ix, "score"].values)
    h["u"] = MU[h.j.values]; h = h.sort_values(["u", "start"]).reset_index(drop=True)
    prev_end = h.groupby("u").end.cummax().groupby(h.u).shift(1)       # running max end WITHIN the unit (resets per unit)
    new = (h.u != h.u.shift(1)) | (h.start >= prev_end)
    h["site"] = np.cumsum(new.values) - 1
    best = h.loc[h.groupby("site").p.idxmin()].copy()
    ext = h.groupby("site").agg(s0=("start", "min"), e0=("end", "max"))
    best["start"] = ext.loc[best.site, "s0"].values; best["end"] = ext.loc[best.site, "e0"].values
    best["pass5"] = best.score.values >= THR5[best.j.values]
    return best.drop(columns=["site"])


def scan_job(job):
    chrom, ivs = job
    f = pysam.FastaFile(FA); codes, gpos = [], []
    for s, e in ivs:
        codes += [M.encode(f.fetch(chrom, int(s), int(e))), np.full(PAD, 4, np.int8)]
        gpos += [np.arange(int(s), int(e), dtype=np.int64), np.full(PAD, -1, np.int64)]
    codes, gpos = np.concatenate(codes), np.concatenate(gpos)
    h = merge_sites(scan(codes))
    if len(h): h["end"] = gpos[h.start.values] + (h.end.values - h.start.values); h["start"] = gpos[h.start.values]; h["chrom"] = chrom
    return h


if not SITES: log("--no-sites: step 3 (peak-window sites) skipped")
else:
    peaks = pd.read_parquet(args.peaks)[["peak_id", "chrom", "start", "end", "centre"]]
    if SMOKE: peaks = peaks[peaks.chrom == "chr22"]
    peaks = peaks.sort_values(["chrom", "centre"]).reset_index(drop=True)
    jobs = []
    for c, g in peaks.groupby("chrom", sort=False):
        s = np.maximum((g.centre - W - 1).values, 0); e = np.minimum((g.centre + W).values, fa.get_reference_length(c))
        ivs, cs, ce = [], s[0], e[0]
        for a, b in zip(s[1:], e[1:]):
            if a <= ce: ce = max(ce, b)
            else: ivs.append((cs, ce)); cs, ce = a, b
        ivs.append((cs, ce)); cur, tot = [], 0
        for iv in ivs:
            cur.append(iv); tot += iv[1] - iv[0]
            if tot > 2_000_000: jobs.append((c, cur)); cur, tot = [], 0
        if cur: jobs.append((c, cur))
    log("scan batches:", len(jobs))
    parts = []
    with Pool(NCORE) as pool:
        for k, h in enumerate(pool.imap_unordered(scan_job, jobs)):
            if len(h): parts.append(h)
            if k % 50 == 0: log("batch", k, "of", len(jobs))
    sites = pd.concat(parts, ignore_index=True)
    sites["unit"] = UNITS[sites.u.values]; sites["matrix_id"] = mt.matrix_id.values[sites.j.values]
    sites["mid"] = (sites.start + sites.end) // 2
    sites[sites.unit.isin(mt.unit[mt.panel != "B"])][["chrom", "start", "end", "unit", "matrix_id", "score", "p", "pass5"]] \
        .to_parquet(WK / f"sites_panelA{SUF}.parquet", index=False)
    log("sites (1e-4 or stronger):", len(sites), "| passing 1e-5:", int(sites.pass5.sum()))

    cnt = []                                                                    # sites per peak: body and +-W window
    for (c, u), g in sites.groupby(["chrom", "unit"]):
        pk = peaks[peaks.chrom == c]
        if len(pk) == 0: continue
        for lab, gg in (("1e4", g), ("1e5", g[g.pass5])):
            m = np.sort(gg.mid.values)
            nb = np.searchsorted(m, pk.end.values, "left") - np.searchsorted(m, pk.start.values, "left")
            nw = np.searchsorted(m, (pk.centre + W).values, "right") - np.searchsorted(m, (pk.centre - W).values, "left")
            cnt.append(pd.DataFrame({"peak_id": pk.peak_id.values, "unit": u, "cutoff": lab, "n_peak": nb, "n_window": nw}))
    cnt = pd.concat(cnt); cnt = cnt[(cnt.n_peak > 0) | (cnt.n_window > 0)]
    cnt.pivot_table(index=["peak_id", "unit"], columns="cutoff", values=["n_peak", "n_window"], fill_value=0).pipe(
        lambda d: d.set_axis([f"{a}_{b}" for a, b in d.columns], axis=1)).reset_index().to_parquet(WK / f"peak_unit_counts{SUF}.parquet", index=False)
    log("peak x unit counts written")

# ============================================================ 4. variants: both alleles, every matrix
va = pd.read_parquet(args.variants)
va = va[va.ref_match].reset_index(drop=True)
if SMOKE: va = va[va.chrom == "chr22"].reset_index(drop=True)
va["snp_key"] = va.chrom + ":" + va.pos.astype(str) + ":" + va.ref + ":" + va.alt
WMAX = max(pw.shape[0] for pw in PWMS)
CTX = np.full((len(va), 2 * WMAX - 1), 4, np.int8)
for c, idx in va.groupby("chrom").indices.items():
    sq = M.encode(fa.fetch(c)); p0 = va.pos.values[idx] - 1
    CTX[idx] = sq[np.clip(p0[:, None] + np.arange(-(WMAX - 1), WMAX)[None, :], 0, len(sq) - 1)]
BASE = {"A": 0, "C": 1, "G": 2, "T": 3}
REF_C = va.ref.map(BASE).values.astype(np.int64); ALT_C = va.alt.map(BASE).values.astype(np.int64)
assert (CTX[:, WMAX - 1] == REF_C).all()


def unit_scores(ui):
    """For one unit: per variant, its best matrix (smallest p on either allele) and that matrix's REF/ALT scores and p."""
    js = np.where(MU == ui)[0]; n = len(va); mh = []
    bp = np.full(n, 2.0); bj = np.full(n, -1, np.int16)
    sr = np.zeros(n, np.float32); sa = np.zeros(n, np.float32); pr = np.ones(n, np.float32); pa = np.ones(n, np.float32)
    for j in js:
        pw = PWMS[j]; w = pw.shape[0]; f, r = M.tables(pw); jpos = (w - 1) - np.arange(w)
        for lo in range(0, n, 500_000):
            hi = min(lo + 500_000, n); ctx = CTX[lo:hi, WMAX - w: WMAX - 1 + w]; rc, ac = REF_C[lo:hi], ALT_C[lo:hi]
            br = np.full(hi - lo, -1e9, np.float32); ba = br.copy()
            for tab in (f, r):
                S = M.score(ctx, tab); d = tab[jpos][:, ac].T - tab[jpos][:, rc].T
                br = np.maximum(br, S.max(1)); ba = np.maximum(ba, (S + d).max(1))
            p1, p2 = pval(j, br), pval(j, ba); pm = np.minimum(p1, p2); better = pm < bp[lo:hi]
            if MATRIX_HITS:                                        # every matrix hit at 1e-4 (generic hit table)
                k = np.where(np.maximum(br, ba) >= THR4[j])[0]
                if len(k): mh.append((j, lo + k, br[k], ba[k], p1[k], p2[k]))
            sl = slice(lo, hi)
            bp[sl] = np.where(better, pm, bp[sl]); bj[sl] = np.where(better, j, bj[sl])
            sr[sl] = np.where(better, br, sr[sl]); sa[sl] = np.where(better, ba, sa[sl])
            pr[sl] = np.where(better, p1, pr[sl]); pa[sl] = np.where(better, p2, pa[sl])
    return ui, bp.astype(np.float32), bj, sr, sa, pr, pa, mh


with Pool(NCORE) as pool:
    res = sorted(pool.map(unit_scores, range(len(UNITS))), key=lambda x: x[0])
BP = np.stack([x[1] for x in res], 1)                                     # variants x units: best p
BJ = np.stack([x[2] for x in res], 1); SR = np.stack([x[3] for x in res], 1); SA = np.stack([x[4] for x in res], 1)
PR = np.stack([x[5] for x in res], 1); PA = np.stack([x[6] for x in res], 1)
TH4 = np.where(BJ >= 0, THR4[np.maximum(BJ, 0)], np.inf); TH5 = np.where(BJ >= 0, THR5[np.maximum(BJ, 0)], np.inf)
SMAX = np.maximum(SR, SA); M4 = SMAX - TH4; M5 = SMAX - TH5
log("variants scored:", len(va), "| units:", len(UNITS))

# hits table at 1e-4 (any unit)
iv, iu = np.where(M4 >= 0)
hits = pd.DataFrame({"snp_key": va.snp_key.values[iv], "unit": UNITS[iu], "matrix_id": mt.matrix_id.values[BJ[iv, iu]],
                     "s_ref": SR[iv, iu].round(3), "s_alt": SA[iv, iu].round(3), "p_ref": PR[iv, iu], "p_alt": PA[iv, iu],
                     "margin4": M4[iv, iu].round(3), "margin5": M5[iv, iu].round(3)})
hits["delta"] = (hits.s_alt - hits.s_ref).round(3)
hits.to_parquet(WK / f"variant_hits_1e4{SUF}.parquet", index=False)

if MATRIX_HITS:   # generic module-1 inputs (R package motif.method hits_map): one row per (SNP, matrix) hit at 1e-4
    rows = [x for r in res for x in r[7]]
    J_ = np.concatenate([np.full(len(x[1]), x[0]) for x in rows]); V_ = np.concatenate([x[1] for x in rows])
    BR_ = np.concatenate([x[2] for x in rows]); BA_ = np.concatenate([x[3] for x in rows])
    P1_ = np.concatenate([x[4] for x in rows]); P2_ = np.concatenate([x[5] for x in rows])
    mhits = pd.DataFrame({"snp_key": va.snp_key.values[V_], "motif_id": mt.matrix_id.values[J_], "unit": mt.unit.values[J_],
                          "s_ref": BR_.round(3), "s_alt": BA_.round(3), "p_ref": P1_, "p_alt": P2_,
                          "hit_1e4": np.maximum(BR_, BA_) >= THR4[J_], "hit_1e5": np.maximum(BR_, BA_) >= THR5[J_]})
    mhits["delta"] = (BA_ - BR_).round(3); mhits["p"] = np.minimum(P1_, P2_)
    mhits["allele"] = np.where(BA_ > BR_, "ALT", "REF")
    mhits.to_parquet(WK / f"variant_hits_matrix_1e4{SUF}.parquet", index=False)
    mt[mt.panel == "A"][["matrix_id", "name", "unit"]].rename(columns={"matrix_id": "motif_id", "name": "tf_name", "unit": "tf_group"}) \
        .to_csv(WK / f"motif_group_map{SUF}.tsv", sep="\t", index=False)
    log("per-matrix hits (generic table):", len(mhits))

# ============================================================ 5. class at each cutoff, and the top-5 table
CTRL = np.array([(mt.panel[mt.unit == u].iloc[0] == "control") for u in UNITS])
vc = pd.DataFrame({"snp_key": va.snp_key.values})
for lab, MM in (("1e5", M5), ("1e4", M4)):
    hitm = MM >= 0
    bpA = np.where(hitm & MODELED[None, :], BP, np.inf)
    best = bpA.argmin(1); hasA = np.isfinite(bpA.min(1)); anyO = (hitm & ~MODELED[None, :]).any(1)
    cls = np.where(hasA, UNITS[best], np.where(anyO, "other_motif", "no_motif"))
    rr = np.arange(len(va))
    vc[f"class_{lab}"] = cls
    vc[f"delta_{lab}"] = np.where(hasA, (SA[rr, best] - SR[rr, best]).round(3), 0.0)
    vc[f"matrix_{lab}"] = np.where(hasA, mt.matrix_id.values[np.maximum(BJ[rr, best], 0)], "")
    vc[f"n_units_hit_{lab}"] = hitm.sum(1)
    vc[f"control_hit_{lab}"] = (hitm & CTRL[None, :]).any(1)
vc.to_parquet(WK / f"variant_class{SUF}.parquet", index=False)

K = 5
top = np.argsort(BP, 1)[:, :K]; rr = np.repeat(np.arange(len(va)), K); uu = top.ravel()
t5 = pd.DataFrame({"snp_key": va.snp_key.values[rr], "chrom": va.chrom.values[rr], "pos": va.pos.values[rr],
                   "ref": va.ref.values[rr], "alt": va.alt.values[rr], "rank": np.tile(np.arange(1, K + 1), len(va)),
                   "unit": UNITS[uu], "modeled": MODELED[uu], "matrix_id": mt.matrix_id.values[np.maximum(BJ[rr, uu], 0)],
                   "tf_name": mt.name.values[np.maximum(BJ[rr, uu], 0)], "s_ref": SR[rr, uu].round(3), "s_alt": SA[rr, uu].round(3),
                   "p_ref": PR[rr, uu], "p_alt": PA[rr, uu], "margin4": M4[rr, uu].round(3), "margin5": M5[rr, uu].round(3)})
t5["delta"] = (t5.s_alt - t5.s_ref).round(3)
t5["best_allele"] = np.where(t5.s_alt > t5.s_ref, "ALT", "REF")
t5["forced"] = t5.unit.isin(mt.unit[mt.panel != "B"])
t5["hit_1e4"] = t5.margin4 >= 0; t5["hit_1e5"] = t5.margin5 >= 0
for lab in ("1e5", "1e4"):
    out = t5.merge(vc[["snp_key", f"class_{lab}"]].rename(columns={f"class_{lab}": "assigned_class"}), on="snp_key")
    out.to_csv(TB / f"snp_motif_top5_fpr{lab}{SUF}.tsv.gz", sep="\t", index=False)
log("top-5 tables written:", len(t5), "rows each")

# ============================================================ summaries
cc = pd.concat([vc[f"class_{l}"].value_counts().rename(f"variants_{l}") for l in ("1e5", "1e4")], axis=1).fillna(0).astype(int)
cc["pct_1e5"] = (100 * cc.variants_1e5 / len(vc)).round(2); cc["pct_1e4"] = (100 * cc.variants_1e4 / len(vc)).round(2)
cc.sort_values("variants_1e5", ascending=False).to_csv(TB / f"summary_class_counts{SUF}.tsv", sep="\t")
r1 = t5[t5["rank"] == 1]; r2 = t5[t5["rank"] == 2]
lp = lambda x: -np.log10(np.minimum(x.p_ref.values, x.p_alt.values))  # noqa: E731
summ = pd.DataFrame({
    "item": ["variants", "rank-1 unit is a panel-B (unmodeled) family", "median -log10 p gap rank1 - rank2",
             "assigned class (1e-5) is a modeled class but not rank 1", "assigned class (1e-4) is a modeled class but not rank 1"],
    "value": [len(vc), round(float((~r1.modeled.values).mean()), 4), round(float(np.median(lp(r1) - lp(r2))), 3),
              round(float(((vc.class_1e5.values != r1.unit.values) & np.isin(vc.class_1e5.values, UNITS[MODELED])).mean()), 4),
              round(float(((vc.class_1e4.values != r1.unit.values) & np.isin(vc.class_1e4.values, UNITS[MODELED])).mean()), 4)]})
summ.to_csv(TB / f"summary_top5{SUF}.tsv", sep="\t", index=False)
r1.unit.value_counts().rename("n_rank1").to_csv(TB / f"summary_rank1_unit{SUF}.tsv", sep="\t")
print(cc.head(30).to_string()); print(summ.to_string(index=False))
log("done")
