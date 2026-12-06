#!/usr/bin/env python3
"""In-house WHAM input from the umbrella sampling along xi = CV4 - CV3 - CV1.

us_xi/data/w<i>/prod.dumpave.gz: one line per MD step, columns
    step  xi  CV1 CV2 CV3 CV4 CV5 CV6  d(Mg-Ow) x3
The umbrella is an Amber NMR restraint, E = RK2 (xi - xi0)^2 (no 1/2 factor), while the
in-house WHAM uses 1/2 K (x - x0)^2, so K = 2*RK2 (RK2 and xi0 from us_xi/setup/windows.dat).
Writes <out>/<i>.dat:  line 1 "K xi0", then xi, one per step. Then, from <out>/:
    ../../scripts/wham_xi.exe > PMF          (bin width 0.02 A, see scripts/build_wham.sh)
--first/--last select production steps (convergence check with the two halves).

Usage: python scripts/prepare_wham_us.py --data us_xi/data --windows us_xi/setup/windows.dat --out us_xi/wham
"""
import argparse, gzip
from pathlib import Path
import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--data", required=True)
ap.add_argument("--windows", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--first", type=int, default=1)
ap.add_argument("--last", type=int, default=10**12)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
win = np.loadtxt(a.windows, ndmin=2)
for i, x0, rk2 in win[:, :3]:
    i = int(i)
    with gzip.open(Path(a.data) / f"w{i:02d}" / "prod.dumpave.gz", "rt") as fh:
        xi = [line.split()[1] for n, line in enumerate(fh, start=1) if a.first <= n <= a.last and line.strip()]
    with open(out / f"{i}.dat", "w") as w:
        w.write(f"{2 * rk2:.4f} {x0:.4f}\n"); w.writelines(f"{v}\n" for v in xi)
print(f"wrote {len(win)} windows to {out}/ ({len(xi)} samples in the last one, K = 2*RK2 = {2*win[0,2]:.1f})")
