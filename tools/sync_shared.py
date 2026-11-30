#!/usr/bin/env python3
"""sync_shared.py -- keep the build-time copies of the shared files identical to their single source.

One source of truth (config/), two build-time copies (an R package and a Python wheel can only ship files inside
themselves):
  config/  ->  r/inst/config/   and   python/src/hiddencredit/config/
(tools/sync_shared.R does the same in R, for an R-only checkout.)

  python3 tools/sync_shared.py           copy (and delete stale files in the copies)
  python3 tools/sync_shared.py --check   only compare; exit 1 if any copy differs (used by the tests)
Standard library only.
"""
import filecmp
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# (source dir, destination dir, file filter or None = every file, recursively)
PAIRS = [
    (ROOT / "config", ROOT / "r" / "inst" / "config", None),
    (ROOT / "config", ROOT / "python" / "src" / "hiddencredit" / "config", None),
]


def files_of(src, only):
    if only is not None:
        return sorted(only)
    return sorted(str(p.relative_to(src)) for p in src.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def compare(src, dst, only):
    bad = []
    want = files_of(src, only)
    for f in want:
        d = dst / f
        if not d.is_file() or not filecmp.cmp(src / f, d, shallow=False):
            bad.append(f"differs or missing: {d.relative_to(ROOT)}")
    if only is None and dst.is_dir():
        have = sorted(str(p.relative_to(dst)) for p in dst.rglob("*") if p.is_file() and "__pycache__" not in p.parts)
        bad += [f"extra file (not in {src.relative_to(ROOT)}): {(dst / f).relative_to(ROOT)}" for f in have if f not in want
                and f != "__init__.py"]
    return bad


def sync(src, dst, only):
    want = files_of(src, only)
    if only is None and dst.is_dir():                     # remove stale copies (keep an __init__.py marker)
        for p in sorted(dst.rglob("*"), reverse=True):
            rel = str(p.relative_to(dst))
            if p.is_file() and rel not in want and rel != "__init__.py":
                p.unlink()
            elif p.is_dir() and not any(p.iterdir()):
                p.rmdir()
    for f in want:
        (dst / f).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src / f, dst / f)


def main(argv):
    check = "--check" in argv
    problems = []
    for src, dst, only in PAIRS:
        if check:
            problems += compare(src, dst, only)
        else:
            sync(src, dst, only)
    if check:
        if problems:
            print("shared copies are out of date (run: python3 tools/sync_shared.py):")
            print("\n".join("  " + p for p in problems))
            return 1
        print("shared copies identical to their sources")
        return 0
    print("synced:", ", ".join(f"{s.relative_to(ROOT)} -> {d.relative_to(ROOT)}" for s, d, _ in PAIRS))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
