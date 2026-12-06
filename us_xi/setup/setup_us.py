#!/usr/bin/env python3
"""Generate the umbrella-sampling windows along xi = CV4 - CV3 - CV1
       xi = d(PG-O3B) - d(Ow-PG) - d(OE1_Glu286-H2w)        (Angstrom)
from reactants (xi ~ -2.95) to the intermediate INT (xi ~ +0.34).

For every window w<i>/:  start.rst7 (closest final structure of the 7-CV ASM run),
restr (DISANG: umbrella + zero-force monitors of CV1-CV6 + Mg-water walls),
eq.in (5 ps) and prod.in (20 ps). Also groupfile_eq, groupfile_prod and windows.dat.

Usage: python setup_us.py <tutorial repo> <sorted structures dir>
"""
import sys, shutil
from pathlib import Path
import numpy as np

REPO, SORTED = Path(sys.argv[1]), Path(sys.argv[2])
HERE = Path(__file__).resolve().parent
NWIN, XI_FIRST, DXI = 36, -3.05, 0.10
RK2 = 100.0                     # Amber: E = RK2 (xi - xi0)^2   [kcal mol-1 A-2]  -> WHAM k = 2*RK2
MAX_NODE = 68                   # only structures of the R -> INT part of the path
PRMTOP = "ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop"

# atoms (1-based, as in setup/CVs of the tutorial)
CV_ATOMS = {1: (1900, 53453), 2: (53453, 53451), 3: (53451, 7075),
            4: (7075, 7078), 5: (7117, 7077), 6: (53453, 7077)}
CV_NAMES = {1: "GLU119@OE1 - WAT15896@H2", 2: "WAT15896@H2 - WAT15896@O",
            3: "WAT15896@O - ATP451@PG", 4: "ATP451@PG - ATP451@O3B",
            5: "MG452 - ATP451@O3G", 6: "WAT15896@H2 - ATP451@O3G"}

QMMM = """&qmmm
  qmmask    = '@479-494, 501-508, 1893-1901, 4548-4565, 4598-4615, 7074-7117, 53451-53453, 7542-7550',
  qmcharge  = 0,
  qmshake   = 0,
  qm_theory = DFTB3,
  dftb_slko_path = '{slko}',
  qm_ewald  = 1,
  qm_pme    = 1,
  writepdb  = 0,
  qmcut     = 10.0
/"""

MDIN = """{title}
&cntrl
  imin      = 0,        ! molecular dynamics
  ntx       = 5,        ! read coordinates and velocities
  irest     = 1,        ! continue the dynamics with those velocities
  ntf       = 1, ntc = 1,   ! no SHAKE (proton transfer)
  ntt       = 3, gamma_ln = 5.0, temp0 = 300.0,   ! Langevin, 300 K
  ntb       = 1, cut = 10.0,                      ! NVT, PME
  nstlim    = {nstlim}, dt = 0.001,              ! 1 fs
  ntpr      = 100, ntwr = 1000, ntwx = {ntwx}, ntxo = 1,
  ifqnt     = 1,
  nmropt    = 1,
  ig        = -1,       ! random seed from the clock
/
{qmmm}
&wt type='DUMPFREQ', istep1 = 1, /
&wt type='END', /
DISANG={wdir}/restr
DUMPAVE={wdir}/{stage}.dumpave
LISTIN=POUT
LISTOUT=POUT
"""

def xi_of(cv):          # cv = (CV1..CV7)
    return cv[3] - cv[2] - cv[0]

# actual CVs of the final structures (extract_structures.py of the tutorial)
chk = np.loadtxt(REPO / "structures" / "node_cv_check.dat")
nodes = chk[:, 0].astype(int)
cvs = chk[:, 4:11]
sel = nodes <= MAX_NODE
nodes, xis = nodes[sel], np.array([xi_of(c) for c in cvs[sel]])

slko = HERE / "dftb3_par_OPhyd"
qmmm = QMMM.format(slko=slko)
centers = XI_FIRST + DXI * np.arange(NWIN)
geq, gprod = [], []
with open(HERE / "windows.dat", "w") as fw:
    fw.write("# window  xi0(A)  RK2_amber(kcal/mol/A2)  k_wham=2*RK2  start_structure(node of the 7-CV run)  xi_start(A)\n")
    for i, x0 in enumerate(centers, start=1):
        k = int(np.argmin(np.abs(xis - x0)))
        wd = f"w{i:02d}"
        d = HERE / wd
        d.mkdir(exist_ok=True)
        shutil.copy(SORTED / f"{nodes[k]}.rst", d / "start.rst7")
        fw.write(f"{i:4d} {x0:8.3f} {RK2:8.1f} {2*RK2:8.1f} {nodes[k]:6d} {xis[k]:8.3f}\n")
        # ---- DISANG
        a = CV_ATOMS
        r = [f"""# window {i}: xi0 = {x0:.3f} A
# restraint 1 = umbrella on xi = CV4 - CV3 - CV1 (generalized distance, E = rk2 (xi - xi0)^2)
&rst
  iat = {a[4][0]},{a[4][1]}, {a[3][0]},{a[3][1]}, {a[1][0]},{a[1][1]},
  rstwt = 1.0, -1.0, -1.0,
  r1 = {x0-10:.3f}, r2 = {x0:.3f}, r3 = {x0:.3f}, r4 = {x0+10:.3f},
  rk2 = {RK2}, rk3 = {RK2},
/
# restraints 2-7 = monitors (zero force) of CV1 ... CV6"""]
        for c in range(1, 7):
            r.append(f"""&rst   ! CV{c}: {CV_NAMES[c]}
  iat = {a[c][0]}, {a[c][1]},
  r1 = 0.0, r2 = 0.0, r3 = 99.0, r4 = 100.0, rk2 = 0.0, rk3 = 0.0,
/""")
        r.append("# restraints 8-10 = flat-bottom walls keeping the 3 waters on Mg (as in the ASM run)")
        for o in (7542, 7545, 7548):
            r.append(f"""&rst
  iat = 7117, {o},
  r1 = 1.0, r2 = 2.0, r3 = 2.4, r4 = 10.0, rk2 = 0.0, rk3 = 30.0,
/""")
        (d / "restr").write_text("\n".join(r) + "\n")
        # ---- MD inputs
        (d / "eq.in").write_text(MDIN.format(title=f"US window {i} xi0={x0:.3f}: equilibration 5 ps",
                                 nstlim=5000, ntwx=500, qmmm=qmmm, wdir=wd, stage="eq"))
        (d / "prod.in").write_text(MDIN.format(title=f"US window {i} xi0={x0:.3f}: production 20 ps",
                                   nstlim=20000, ntwx=50, qmmm=qmmm, wdir=wd, stage="prod"))
        geq.append(f"-O -i {wd}/eq.in -o {wd}/eq.out -p {PRMTOP} -c {wd}/start.rst7 -r {wd}/eq.rst7 -x {wd}/eq.nc -inf {wd}/eq.mdinfo")
        gprod.append(f"-O -i {wd}/prod.in -o {wd}/prod.out -p {PRMTOP} -c {wd}/eq.rst7 -r {wd}/prod.rst7 -x {wd}/prod.nc -inf {wd}/prod.mdinfo")
(HERE / "groupfile_eq").write_text("\n".join(geq) + "\n")
(HERE / "groupfile_prod").write_text("\n".join(gprod) + "\n")
print((HERE / "windows.dat").read_text())
