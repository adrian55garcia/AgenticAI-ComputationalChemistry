#!/usr/bin/env python3
"""CV7 (PPLANE: signed distance of PG to the plane O1G, O2G, O3G, as in the ASM CV file) from the
production trajectories w<i>/prod.nc (one frame every 50 steps). The sign follows ASM:
n = (r_O2G - r_O1G) x (r_O3G - r_O1G);  CV7 = (r_PG - r_O1G) . n/|n|   (R ~ -0.3, INT ~ +0.3 A)
Writes w<i>/prod_cv7.dat: "<step> <CV7>". Needs numpy + scipy.  Run from the US folder.
"""
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file

PG, O1G, O2G, O3G = 7075, 7074, 7076, 7077          # 1-based
NTWX = 50
for d in sorted(Path(".").glob("w[0-9][0-9]")):
    f = d / "prod.nc"
    if not f.exists():
        continue
    with netcdf_file(f, "r", mmap=True) as nc:
        x = np.array(nc.variables["coordinates"][:, [PG-1, O1G-1, O2G-1, O3G-1], :], float)
    n = np.cross(x[:, 2] - x[:, 1], x[:, 3] - x[:, 1])
    cv7 = np.einsum("ij,ij->i", x[:, 0] - x[:, 1], n / np.linalg.norm(n, axis=1)[:, None])
    steps = NTWX * np.arange(1, len(cv7) + 1)
    np.savetxt(d / "prod_cv7.dat", np.column_stack([steps, cv7]), fmt="%d %.4f")
    print(f"{d}: {len(cv7)} frames, <CV7> = {cv7.mean():+.3f}")
