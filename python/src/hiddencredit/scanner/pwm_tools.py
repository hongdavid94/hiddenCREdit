"""pwm_tools.py -- DNA encoding and position-weight-matrix scoring used by motif_scan.py.

Copied unchanged (functions encode, pwm_log2, info_content, tables, score) from the validated Project 8 scanner
(investigation/20261104_project8/feasibility/p8/seqs.py and motifs.py). Nothing else from that package is needed.
"""
import numpy as np

_LUT = np.full(256, 4, dtype=np.int8)
for i, b in enumerate("ACGT"):
    _LUT[ord(b)] = i
    _LUT[ord(b.lower())] = i


def encode(seq: str) -> np.ndarray:
    """String -> int8 codes (A=0, C=1, G=2, T=3, other=4). Lower case (soft-masked repeats) is treated like upper case."""
    return _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]


def pwm_log2(counts, pseudo=0.8):
    """Log2 odds against a uniform background, pseudocount spread evenly over the 4 bases."""
    n = counts.sum(1, keepdims=True)
    p = (counts + pseudo / 4) / (n + pseudo)
    return np.log2(p / 0.25)


def info_content(counts, pseudo=0.8):
    n = counts.sum(1, keepdims=True)
    p = (counts + pseudo / 4) / (n + pseudo)
    return float((2 + (p * np.log2(p)).sum(1)).sum())


def tables(pwm, n_pen=-50.0):
    """Lookup tables (w, 5) for forward and reverse-complement scoring; column 4 = N gets a large penalty."""
    w = pwm.shape[0]
    f = np.full((w, 5), n_pen, dtype=np.float32); f[:, :4] = pwm
    r = np.full((w, 5), n_pen, dtype=np.float32); r[:, :4] = pwm[::-1, ::-1]   # reverse positions, complement bases
    return f, r


def score(codes, tab):
    """Score every start position of every window: (n, L) codes -> (n, L - w + 1) log2 scores."""
    w = tab.shape[0]; P = codes.shape[1] - w + 1
    S = np.zeros((codes.shape[0], P), dtype=np.float32)
    for j in range(w):
        S += tab[j][codes[:, j:j + P]]
    return S
