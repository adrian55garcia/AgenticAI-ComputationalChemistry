# Reactants → intermediate of ATP hydrolysis in the ZIKV NS3 helicase: reduced-CV string and umbrella sampling (DFTB3/MM)

Two QM/MM free-energy calculations of the **first half** of ATP hydrolysis in the Zika virus NS3 helicase
(ZIKV NS3h + ssRNA), from the reactants (R) to the intermediate INT (ADP + HPO₄²⁻ + protonated Glu286).
Both are compared with the full 7-CV Adaptive String Method (ASM) calculation of
[ASM-tutorial-amber24](https://github.com/adrian55garcia/ASM-tutorial-amber24), which is the reference here.

1. **`asm_5cv/`**: ASM string with **5 collective variables** (the two that do not change between R and INT
   removed), 36 nodes.
2. **`us_xi/`**: classical **umbrella sampling** along a linear combination of three distances,
   **ξ = CV4 − CV3 − CV1**, 36 windows.

All free-energy profiles (both calculations and the reference) are integrated with the **in-house WHAM program**
(`scripts/wham.f90`, the same file as in ASM-tutorial-amber24).

These calculations were set up, launched, monitored and analysed by an AI agent (Claude Code) working on the
cluster with the author, as a test of agent-driven QM/MM workflows.

<p align="center"><img src="figures/pmf_comparison.png" width="1000"></p>

**Figure 1.** (a) ASM free energy profiles, 5 CVs (this work) and 7 CVs (reference), on a common coordinate
RC = (s − s<sub>R</sub>)/(s<sub>INT</sub> − s<sub>R</sub>); shaded: range spanned by the profiles of the two
halves of the sampling. (b) Umbrella sampling along ξ; shaded grey: windows where the proton ends up on a
γ-phosphate oxygen instead of Glu286 (see Section 2.3). (c) Activation free energy (TS1) and free energy of INT;
error bars: half the difference between the two halves of the sampling.

## Results at a glance

| | ASM, 7 CVs (reference) | **ASM, 5 CVs** | **US along ξ** |
|---|---|---|---|
| Path | R → P (full) | R → INT | R → INT |
| Nodes / windows | 90 | 36 | 36 |
| Sampling per window | 71.9 ps | 85.3 ps | 5 ps eq. + 20 ps |
| ΔG‡ (TS1), kcal/mol | 11.2 ± 0.0 | **10.9 ± 0.1** | **10.7 ± 0.1** |
| ΔG (INT), kcal/mol | 4.0 ± 0.1 | **3.4 ± 0.2** | 5.0 ± 0.6 (*mixed states, see 2.3*) |
| Metaphosphate shoulder, kcal/mol | ~8.5 | ~8.5 | ~7.8 |

In-house WHAM, all the sampling; ± = |half1 − half2|/2. ΔG‡ is the "Barrier height" printed by the WHAM program.
Full table: `figures/summary.dat`.

- Removing the two CVs that do not change between R and INT (Mg–O<sub>γ</sub> and H<sub>w</sub>–O<sub>γ</sub>)
  **does not change the path or the barrier**: the 5-CV string lies on top of the 7-CV one (Figure 2) and
  ΔG‡ differs by 0.3 kcal/mol, with 2.5 times fewer nodes.
- The **umbrella sampling along ξ = CV4 − CV3 − CV1 reproduces the barrier** (10.7 kcal/mol) at a fraction of the
  cost, but **ξ does not fix where the proton goes**: in the INT region some windows transfer it to a γ-phosphate
  oxygen instead of Glu286, so the INT free energy from US is not reliable.
- The mechanism is the same in the three calculations: dissociative Pγ–Oβγ cleavage → planar metaphosphate-like
  PO₃ (shoulder) → rate-limiting nucleophilic attack of the water (TS1) → proton transfer to Glu286 downhill (INT).

| CVs at the stationary points (Å) | CV1 O<sub>Glu</sub>–H<sub>w</sub> | CV2 H<sub>w</sub>–O<sub>w</sub> | CV3 O<sub>w</sub>–Pγ | CV4 Pγ–Oβγ | CV7 Pγ pyram. |
|---|---|---|---|---|---|
| R: 7 CVs / 5 CVs / US | 1.79 / 1.75 / 1.80 | 0.99 / 0.99 / 0.99 | 3.02 / 2.84 / 3.01 | 1.76 / 1.82 / 1.76 | −0.32 / −0.28 / −0.31 |
| TS1 | 1.54 / 1.53 / 1.52 | 1.02 / 1.03 / 1.03 | 2.18 / 2.19 / 2.25 | 2.61 / 2.65 / 2.70 | 0.06 / 0.07 / 0.06 |
| INT | 1.00 / 1.01 / 1.01 | 1.68 / 1.72 / 1.70 | 1.71 / 1.71 / 1.72 | 3.11 / 3.14 / 2.99 | 0.31 / 0.31 / 0.30 |

7 CVs: nodes 3, 31, 50 of the reference string. 5 CVs: converged string interpolated at the stationary points.
US: mean of the window closest to each stationary point (ξ₀ = −3.05, −1.05, +0.25).

---

## System and level of theory

Same system, topology, QM region and level as the reference (see its tutorial): ZIKV NS3h + 9-nt ssRNA +
ATP·Mg²⁺ (88 448 atoms), QM region of 125 atoms + 5 link atoms (ATP, Mg²⁺ and its three waters, nucleophilic
water, side chains of Lys200, Thr201, Glu286, Arg459, Arg462), DFTB3/3OB-OPhyd / ff14SB + OL3 + TIP3P, PME,
1 fs, 300 K (Langevin), transferred proton with the mass of deuterium, flat-bottom walls keeping the three
waters on Mg²⁺ (`restr`). The topology is `ZikaNS3h-ssRNA-ATP-protonmassedited.prmtop` of the reference
repository (not duplicated here).

<p align="center"><img src="figures/cv_definition.png" width="820"></p>

**Figure.** The seven CVs of the reference string (from ASM-tutorial-amber24). CV1: O<sub>Glu286</sub>–H<sub>w</sub>,
CV2: H<sub>w</sub>–O<sub>w</sub>, CV3: O<sub>w</sub>–Pγ, CV4: Pγ–Oβγ, CV5: Mg–O<sub>γ</sub>,
CV6: H<sub>w</sub>–O<sub>γ</sub>, CV7: Pγ pyramidalization (signed distance to the plane of the three γ-oxygens).

## 1. ASM with 5 CVs (`asm_5cv/`)

### 1.1 Which CVs can be removed for R → INT?

Change of every CV between R and INT along the reference string (nodes 3 → 50):

| CV | Range R → INT (Å) | Decision |
|---|---|---|
| CV1 O<sub>Glu</sub>–H<sub>w</sub> | 1.79 → 1.00 (0.79) | kept |
| CV2 H<sub>w</sub>–O<sub>w</sub> | 0.99 → 1.68 (0.70) | kept |
| CV3 O<sub>w</sub>–Pγ | 3.02 → 1.71 (1.30) | kept |
| CV4 Pγ–Oβγ | 1.76 → 3.11 (1.35) | kept |
| **CV5 Mg–O<sub>γ</sub>** | 2.06–2.11 (0.05) | **removed**: spectator, Mg²⁺ stays bound |
| **CV6 H<sub>w</sub>–O<sub>γ</sub>** | 2.54–2.75 (0.20, fluctuation) | **removed**: proton transfer to the phosphate happens in INT → P |
| CV7 Pγ pyramidalization | −0.32 → +0.31 (0.63) | kept (CV5 of this run): distinguishes the planar metaphosphate |

### 1.2 Setup (`asm_5cv/setup/`)

| File | Content |
|---|---|
| `CVs` | the 5 CVs (CV1–CV4 and the PPLANE coordinate; `box = 1.0, 3.5` on O<sub>w</sub>–Pγ) |
| `guess` | 36 points equally spaced (in the mass-weighted 5-CV metric) along the R → INT part of a converged 7-CV DFTB3/MM string of this system, extended ~1 kcal/mol beyond INT so that INT is an interior minimum |
| `build_guess_36.py` | how `guess` and the node → starting-structure map were made: arc length with the 5-CV inverse metric inv(M[5×5]), M = inverse of the stored M⁻¹ of the 7-CV string |
| `node_structure_map.dat` | starting structure of every node: the final node structure of that 7-CV string whose CVs are closest to the node (distance 0.05–0.21 amu<sup>1/2</sup> Å) |
| `STRING` | ASM options: `fix_ends = .true.`, `preparation_steps = 500` |
| `template`, `restr`, `in.sh`, `string.cmd` | MD input (restart with velocities, `ntx = 5, irest = 1`), Mg–water walls, inputs/groupfile writer, SLURM script (36 cores) |

The run used the string-amber implementation of ASM in sander (ASM switched on by the `STRING` file).
With Amber 24 the same options go into an `&asm` namelist, as in the reference repository.

### 1.3 Run and convergence

Preparation 0.5 ps, **35 ps of string optimisation**, `STOP_STRING` with the average over the last part, then
**85.3 ps of umbrella sampling along s per node** (120 800 MD steps per replica, ~2.3 s/step on one core).
No replica crashed and no `vlimit` warning was printed. Because the guess was already a converged path, the
string RMSD stayed at its fluctuation level (0.06–0.1 amu<sup>1/2</sup> Å) from the start; the nodes stayed
equally spaced and the umbrella windows overlap along the whole path.

<p align="center"><img src="figures/asm_5cv_string.png" width="1000"></p>

**Figure 2.** 5-CV string. Top left: string RMSD. CV panels: converged 5-CV string (black, dots = nodes)
and the 7-CV reference string (blue), on RC (R = 0, INT = 1). Bottom right: node positions along the
optimisation and the distribution of s sampled by each window in the PMF stage.

## 2. Umbrella sampling along ξ = CV4 − CV3 − CV1 (`us_xi/`)

### 2.1 Coordinate and windows

ξ = d(Pγ–Oβγ) − d(O<sub>w</sub>–Pγ) − d(O<sub>Glu286</sub>–H<sub>w</sub>), in Å: R ≈ −3.0, TS1 ≈ −1.0, INT ≈ +0.3.

- 36 windows, ξ₀ = −3.05 … +0.45 every 0.10 Å (`us_xi/setup/windows.dat`).
- Bias: Amber generalized-distance NMR restraint (`iat` = 3 atom pairs, `rstwt = 1.0, −1.0, −1.0`),
  E = RK2 (ξ − ξ₀)², RK2 = 100 kcal mol⁻¹ Å⁻². Amber does not use the ½ factor (checked against the restraint
  energy printed by sander), so the in-house WHAM, which uses ½K(x − x₀)², gets **K = 2·RK2 = 200**.
- Starting structure of every window: the final node structure (with velocities) of the 7-CV string whose ξ is
  closest to ξ₀ (|ξ − ξ₀| ≤ 0.06 Å, no structure used twice).
- 5 ps equilibration + 20 ps production per window, all 36 windows in one 36-core job (~16 h).

### 2.2 What is stored for every window (`us_xi/data/w<i>/`)

| File | Content |
|---|---|
| `prod.dumpave.gz`, `eq.dumpave.gz` | every MD step: `step  ξ  CV1  CV2  CV3  CV4  CV5  CV6  d(Mg–O_w)×3`. CV1–CV6 are zero-force monitor restraints; ξ is the umbrella restraint itself |
| `prod_cv7.dat` | CV7 (Pγ pyramidalization) every 50 steps, computed from the production trajectory with `us_xi/setup/cv7_from_nc.py` (same sign convention as the ASM PPLANE CV) |

Inputs of every window: `us_xi/setup/windows/w<i>/` (`restr`, `eq.in`, `prod.in`), generated by
`us_xi/setup/setup_us.py`; launch script `us_xi/setup/us.cmd`; example output in `us_xi/example_window/`.

### 2.3 What the sampling shows

<p align="center"><img src="figures/us_xi_sampling.png" width="1000"></p>

**Figure 3.** Left: ξ sampled in every window (neighbouring windows overlap everywhere). Middle: mean value of
every CV in each window. Right: chemical state in each window: where the transferred proton is, and whether the
Pγ–Oβγ bond is broken.

- **R → TS1** behaves as in the strings. Pγ–Oβγ breaks abruptly between ξ₀ = −2.05 and −1.85 (the window at
  −1.95 samples both states, 44 % broken): before that, ξ grows mostly because the Glu286···H<sub>w</sub>
  hydrogen bond (CV1) shortens. The shoulder at ~7.8 kcal/mol (ξ ≈ −1.9 to −1.6) is the metaphosphate-like state.
- **TS1 → INT**: the proton moves from the water to Glu286 in the windows ξ₀ = −0.65 … −0.25, as expected.
- **INT region (ξ₀ ≥ −0.15)**: ξ does not contain CV6, and the state with the proton on the γ-phosphate oxygen
  O3G (the product of the full mechanism, CV1 ≈ 1.6 Å, CV6 ≈ 1.0 Å, Pγ–Oβγ ≈ 3.2 Å) has the same ξ. Windows
  ξ₀ = −0.15, −0.05 and +0.15 sampled it 89–100 % of the time, ξ₀ = +0.05 half of the time, ξ₀ ≥ +0.25 mostly
  have the proton on Glu286 again. The INT part of the US profile therefore mixes two chemical states, and its
  two halves differ by ~1.2 kcal/mol. A coordinate that fixes the acceptor, e.g. ξ₄ = CV4 − CV3 + CV2 − CV1 or
  adding +CV6, would be needed for INT.

## 3. Reproducing the profiles and figures

Only `gfortran`, `numpy`, `matplotlib` and (for CV7 from trajectories) `scipy` are needed.

```bash
pip install -r requirements.txt
bash scripts/make_all_figures.sh     # = the three steps below
bash scripts/build_wham.sh           # compiles scripts/wham.f90 -> wham.exe (bin 0.1) and wham_xi.exe (bin 0.02)
bash scripts/run_wham.sh             # WHAM input + profiles: all the sampling and its two halves
python scripts/plot_results.py       # figures/*.png and figures/summary.dat
```

`scripts/wham.f90` is used unchanged. Its bin width is a compile-time parameter (0.1): this is used for the
path CV s (amu<sup>1/2</sup> Å), as in the reference. For ξ (windows every 0.1 Å) `build_wham.sh` compiles a
second executable from the same source with `bin_width = 0.02`; nothing else differs.

| Step | Script | Input format of the in-house WHAM (`<i>.dat`) |
|---|---|---|
| ASM 5 CVs | `scripts/prepare_wham_asm.py` (from `asm_5cv/results/<i>_final.dat.gz`) | line 1: `K_s  s0`; then s, one per MD step |
| US along ξ | `scripts/prepare_wham_us.py` (from `us_xi/data/w<i>/prod.dumpave.gz`) | line 1: `2·RK2  ξ0`; then ξ, one per MD step |

Halves used for the error estimate: PMF-stage steps 1–42 671 / 42 672–85 342 (ASM), production steps
1–10 000 / 10 001–20 000 (US). The reference profiles (`reference/asm_7cv_amber24/PMF`, `half1/`, `half2/`)
are the in-house WHAM output distributed with ASM-tutorial-amber24, together with its converged string
(`0_final_CV.string`) and window parameters.

## Repository layout

```
├── asm_5cv/
│   ├── setup/             CVs, guess, STRING, MD template, restraints, launch scripts, guess/structure builder
│   ├── example_replica/   input, output and mdinfo of replica 1, qmmm_region.pdb
│   ├── results/           ASM output: *.string, *.PMF (umbrella integration on the fly), *.force, convergence.dat,
│   │                      node_positions.dat, force_constants.dat, *.REX, final_parameters.dat,
│   │                      and the umbrella-sampling data of every window (<node>_final.dat.gz)
│   └── wham/              in-house WHAM output (PMF) of all the sampling and of its two halves
├── us_xi/
│   ├── setup/             windows.dat, setup_us.py, us.cmd, groupfiles, inputs of every window, cv7_from_nc.py
│   ├── example_window/    input and output of window 21 (TS1 region)
│   ├── data/w<i>/         prod/eq DUMPAVE (ξ and CV1-CV6 every step), CV7 every 50 steps
│   └── wham/              in-house WHAM output (PMF) of all the sampling and of its two halves
├── reference/asm_7cv_amber24/   reference 7-CV ASM: WHAM PMFs, converged string, window parameters
├── scripts/               wham.f90 (in-house WHAM), WHAM input preparation, run_wham.sh, plot_results.py
└── figures/               figures and summary.dat
```

## Raw data (GitHub Release)

Heavy files are attached to the GitHub Release of this repository; extract them in the repository root.

| Archive | Content | Size |
|---|---|---|
| `asm_5cv_sorted_node_structures.tar.gz` | `asm_5cv/sorted/<node>.rst`: full-system structure of every node at the end of the PMF stage (replicas sorted with the last line of `plot_final.REX`) | 98 MB |
| `asm_5cv_string_stage_sampling.tar.gz` | `asm_5cv/results/<node>.dat`: CV samples of the string optimisation | 59 MB |
| `us_xi_window_final_structures.tar.gz` | `us_xi/final_structures/w<i>.rst7`: last structure of every window | 98 MB |
| `md_outputs.tar.gz` | sander inputs/outputs of every ASM replica and US window | 6 MB |

```bash
sha256sum -c SHA256SUMS.txt
```

Trajectories (`.nc`) are not included, nor the starting structures of the ASM nodes and US windows (final node
structures of the 7-CV string used to build the guess; see `node_structure_map.dat` and `windows.dat`).

## Citation

If you use these files, please cite the paper and the ASM method:

> A. García-Martínez, J. J. Ruiz-Pernía, I. Tuñón. *Tuning the ZIKV NS3 Helicase Motor Activity through Magnesium Coordination and RNA-Driven Allostery.* J. Am. Chem. Soc. **2026**, 148, 37154–37166. [doi:10.1021/jacs.6c11584](https://doi.org/10.1021/jacs.6c11584)

> K. Zinovjev, I. Tuñón. *Adaptive Finite Temperature String Method in Collective Variables.* J. Phys. Chem. A **2017**, 121, 9764–9772. [doi:10.1021/acs.jpca.7b10842](https://doi.org/10.1021/acs.jpca.7b10842)

## License

Scripts: MIT (see [LICENSE](LICENSE)). Data, figures and text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
