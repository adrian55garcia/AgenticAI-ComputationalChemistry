#!/usr/bin/env python3
"""In-house WHAM input from the ASM umbrella-sampling output (PMF stage).

For every node i ASM writes results/<i>_final.dat(.gz): line 1 = K_s s0 K_z z0, then one
line per MD step whose first column is the path CV s. Writes <out>/<i>.dat with
    line 1        K_s  s0          (umbrella 1/2 K_s (s - s0)^2, as in ASM)
    other lines   s, one per MD step (one every --stride steps)
Then, from <out>/:  ../../scripts/wham.exe > PMF
--first/--last keep only PMF-stage steps first..last (convergence check with two halves).
Adapted from scripts/prepare_wham.py of ASM-tutorial-amber24.

Usage: python scripts/prepare_wham_asm.py --results asm_5cv/results --out asm_5cv/wham [--first N --last M]
"""
import argparse, gzip
from pathlib import Path

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--results", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--stride", type=int, default=1)
ap.add_argument("--first", type=int, default=1)
ap.add_argument("--last", type=int, default=10**12)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
n = 0
for i in range(1, 10000):
    f = Path(a.results) / f"{i}_final.dat"
    fh = open(f) if f.exists() else (gzip.open(str(f) + ".gz", "rt") if Path(str(f) + ".gz").exists() else None)
    if fh is None:
        break
    with fh:
        k, s0 = fh.readline().split()[:2]
        s = [line.split()[0] for step, line in enumerate(fh, start=1)
             if a.first <= step <= a.last and (step - a.first) % a.stride == 0 and line.strip()]
    with open(out / f"{i}.dat", "w") as w:
        w.write(f"{k} {s0}\n"); w.writelines(f"{v}\n" for v in s)
    n = i
print(f"wrote {n} windows to {out}/ ({len(s)} samples in the last one)")
