#!/usr/bin/env python3
"""Figures and summary table of the R -> INT calculations, compared with the 7-CV ASM strings.

Free energy profiles: in-house WHAM output (asm_5cv/wham, us_xi/wham, reference/*), all the
sampling and its two halves. Conventions of the WHAM program are kept: the first 9 and last 10
bins are ignored (as in its barrier search) (not plotted) and the profile is zeroed at its reactant minimum.

Writes figures/pmf_comparison.png, figures/asm_5cv_string.png, figures/us_xi_sampling.png
and figures/summary.dat. Run from anywhere:  python scripts/plot_results.py
"""
import gzip
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

import asm_plot_style as st

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
KCAL = st.KCAL

# name -> folder with PMF (+ half1/PMF, half2/PMF), window (lo, hi) where INT is searched,
# label, colour. INT windows are in the coordinate of each profile.
PROFILES = {
    "asm5":  dict(dir=ROOT / "asm_5cv/wham", int_win=(5.0, 99), label="ASM, 5 CVs, R→INT (this work)",
                  color="#191919", coord="s"),
    "us":    dict(dir=ROOT / "us_xi/wham", int_win=(-0.6, 99), label="US along ξ = CV4−CV3−CV1 (this work)",
                  color="#ee7fac", coord="xi"),
    "asm24": dict(dir=ROOT / "reference/asm_7cv_amber24", int_win=(5.5, 8.5),
                  label="ASM, 7 CVs, full path (reference, ASM-tutorial-amber24)", color=st.ACCENT, coord="s"),
}
CV_LAB = ["CV1  d(O$_{Glu286}$–H$_w$)", "CV2  d(H$_w$–O$_w$)", "CV3  d(O$_w$–P$_\\gamma$)",
          "CV4  d(P$_\\gamma$–O$_{\\beta\\gamma}$)", "CV5  d(Mg–O$_\\gamma$)", "CV6  d(H$_w$–O$_\\gamma$)",
          "CV7  P$_\\gamma$ pyramidalization"]


def read_pmf(f):
    """In-house WHAM output -> (x, F, core, barrier). x, F: every non-empty bin; core: mask of the
    bins used by the barrier search of wham.f90, PMF(10:nbins-10) (1-based)."""
    x, F, barrier = [], [], np.nan
    for line in open(f):
        if line.startswith("#Barrier"):
            barrier = float(line.split()[-1])
        if line.startswith("#"):
            continue
        p = line.split()
        try:
            n, xv, fv = int(p[0]), float(p[1]), float(p[2])
        except (ValueError, IndexError):
            continue
        x.append(xv); F.append(fv if n > 0 else np.inf)
    x, F = np.array(x), np.array(F)
    core = np.zeros(len(x), bool); core[9:len(x) - 10] = True
    ok = np.isfinite(F) & (F < 1e5)
    return x[ok], F[ok], core[ok], barrier


def stationary(x, F, core, int_win):
    """R and TS1 exactly as wham.f90 (TS1 = maximum of the core bins, R = minimum of the core bins
    before it = zero of the output); INT = minimum in int_win after TS1 over all bins but the last 3."""
    idx = np.where(core)[0]
    its = idx[np.argmax(F[idx])]
    pre = idx[idx < its]
    ir = pre[np.argmin(F[pre])]
    m = (x > max(x[its], int_win[0])) & (x < int_win[1]) & (np.arange(len(x)) < len(x) - 3)
    ii = np.where(m)[0][np.argmin(F[m])]
    return dict(R=(x[ir], F[ir]), TS1=(x[its], F[its]), INT=(x[ii], F[ii]))


def load_all():
    out = {}
    for k, p in PROFILES.items():
        x, F, core, b = read_pmf(p["dir"] / "PMF")
        sp = stationary(x, F, core, p["int_win"])
        halves = []
        for h in ("half1", "half2"):
            xh, Fh, ch, _ = read_pmf(p["dir"] / h / "PMF")
            halves.append((xh, Fh, stationary(xh, Fh, ch, p["int_win"])))
        out[k] = dict(x=x, F=F, barrier=b, sp=sp, halves=halves)
    return out


def dG(sp, a):
    return sp[a][1] - sp["R"][1]


def window_data():
    """Production data of every US window: list of arrays (step xi CV1..CV6 ...)."""
    win = np.loadtxt(ROOT / "us_xi/setup/windows.dat", ndmin=2)
    data = []
    for i in win[:, 0].astype(int):
        with gzip.open(ROOT / f"us_xi/data/w{i:02d}/prod.dumpave.gz", "rt") as fh:
            d = np.loadtxt(fh)
        cv7 = np.loadtxt(ROOT / f"us_xi/data/w{i:02d}/prod_cv7.dat", ndmin=2)[:, 1]
        data.append((d, cv7))
    return win, data


# --------------------------------------------------------------------------- figure 1
def fig_pmf(P, win, data):
    fig = plt.figure(figsize=(15, 4.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.25, 0.9])
    ax1, ax2, ax3 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])

    # (a) ASM profiles on a common normalized coordinate R = 0 -> INT = 1
    for k in ("asm24", "asm5"):
        p, q = P[k], PROFILES[k]
        sR, sI = p["sp"]["R"][0], p["sp"]["INT"][0]
        rc = lambda s: (s - sR) / (sI - sR)
        m = rc(p["x"]) <= 1.25
        lo = np.minimum.reduce([np.interp(p["x"], h[0], h[1] - h[2]["R"][1]) for h in p["halves"]])
        hi = np.maximum.reduce([np.interp(p["x"], h[0], h[1] - h[2]["R"][1]) for h in p["halves"]])
        ax1.fill_between(rc(p["x"][m]), lo[m], hi[m], color=q["color"], alpha=0.15, lw=0)
        ax1.plot(rc(p["x"][m]), p["F"][m] - p["sp"]["R"][1], color=q["color"],
                 lw=2.4 if k == "asm5" else 1.6, label=q["label"])
    ax1.set_xlabel("RC = (s − s$_R$) / (s$_{INT}$ − s$_R$)")
    ax1.set_ylabel(f"PMF ({KCAL})")
    ax1.set_title("a  ASM: 5 CVs vs 7 CVs", loc="left")
    ax1.set_xlim(-0.12, 1.25)
    ax1.legend(loc="lower center", fontsize=7.6)
    ax1.set_ylim(-0.5, 12.8)

    # (b) US along xi
    p, q = P["us"], PROFILES["us"]
    x0 = win[:, 1]
    on_o3g = np.array([np.mean(d[:, 7] < 1.3) for d, _ in data])
    sel = x0[on_o3g > 0.5]
    if len(sel):
        ax2.axvspan(sel.min() - 0.05, sel.max() + 0.05, color=st.NEUTRAL, alpha=0.25, lw=0)
        ax2.text(sel.mean(), 1.0, "H on O$_\\gamma$\n(not GluH)", ha="center", fontsize=8, color=st.TEXT2)
    lo = np.minimum.reduce([np.interp(p["x"], h[0], h[1] - h[2]["R"][1]) for h in p["halves"]])
    hi = np.maximum.reduce([np.interp(p["x"], h[0], h[1] - h[2]["R"][1]) for h in p["halves"]])
    ax2.fill_between(p["x"], lo, hi, color=q["color"], alpha=0.25, lw=0, label="halves of the sampling")
    ax2.plot(p["x"], p["F"] - p["sp"]["R"][1], color="#c2185b", lw=2.2, label="all (20 ps / window)")
    for lab, (xv, fv) in p["sp"].items():
        ax2.annotate(f"{lab}\n{fv - p['sp']['R'][1]:.1f}", (xv, fv - p["sp"]["R"][1]), textcoords="offset points",
                     xytext=(0, 7), ha="center", fontsize=8.5)
    ax2.set_xlabel("ξ = CV4 − CV3 − CV1  (Å)")
    ax2.set_ylabel(f"PMF ({KCAL})")
    ax2.set_title("b  Umbrella sampling along ξ", loc="left")
    ax2.legend(loc="upper left", fontsize=8)
    ax2.set_ylim(-0.5, 12.8)

    # (c) barrier and INT for every method, error bar = half the difference between halves
    keys = ["asm24", "asm5", "us"]
    short = ["ASM 7 CVs\n(reference)", "ASM 5 CVs", "US ξ"]
    w = 0.38
    for j, (a, lab, alpha) in enumerate((("TS1", "ΔG$^‡$ (TS1)", 1.0), ("INT", "ΔG (INT)", 0.45))):
        val = [dG(P[k]["sp"], a) for k in keys]
        err = [abs(dG(P[k]["halves"][0][2], a) - dG(P[k]["halves"][1][2], a)) / 2 for k in keys]
        xs = np.arange(len(keys)) + (j - 0.5) * w
        ax3.bar(xs, val, w, yerr=err, color=[PROFILES[k]["color"] for k in keys], alpha=alpha,
                capsize=3, label=lab, edgecolor="white")
        for xv, v, e in zip(xs, val, err):
            ax3.text(xv, v + e + 0.25, f"{v:.1f}", ha="center", fontsize=7.8)
    ax3.set_xticks(range(len(keys)))
    ax3.set_xticklabels(short, fontsize=8)
    ax3.set_ylabel(KCAL)
    ax3.set_ylim(0, 12.8)
    ax3.set_title("c  ΔG$^‡$ (dark) and ΔG$_{INT}$ (light)", loc="left")
    ax3.grid(axis="x", visible=False)
    fig.tight_layout()
    st.savefig(fig, "pmf_comparison.png", FIG)


# --------------------------------------------------------------------------- figure 2
def fig_asm(P):
    R = ROOT / "asm_5cv/results"
    fig, axes = plt.subplots(2, 4, figsize=(17, 7.4))
    ax = axes.flat
    conv = np.loadtxt(R / "convergence.dat")[:-1]
    ax[0].plot(conv[:, 0] / 1000, conv[:, 1], color=st.ACCENT, lw=1.3)
    ax[0].axhline(0.1, ls="--", color=st.NEUTRAL)
    ax[0].set_xlabel("string optimisation (ps)")
    ax[0].set_ylabel("RMSD (amu$^{1/2}$ Å)")
    ax[0].set_title("String RMSD", loc="left")

    strings = {"asm5": (np.loadtxt(R / "0_final_CV.string")[:36], [1, 2, 3, 4, None, None, 5]),
               "asm24": (np.loadtxt(ROOT / "reference/asm_7cv_amber24/0_final_CV.string")[:90], list(range(1, 8)))}
    for j, cv in enumerate([0, 1, 2, 3, 6]):
        a = ax[1 + j]
        for k in ("asm24", "asm5"):
            s, cols = strings[k]
            sR, sI = P[k]["sp"]["R"][0], P[k]["sp"]["INT"][0]
            rc = (s[:, 0] - sR) / (sI - sR)
            m = rc <= 1.25
            a.plot(rc[m], s[m, cols[cv]], color=PROFILES[k]["color"], lw=2.2 if k == "asm5" else 1.4,
                   marker="o" if k == "asm5" else None, ms=2.5)
        a.axvline(0, color=st.NEUTRAL, lw=0.8, ls=":")
        a.axvline(1, color=st.NEUTRAL, lw=0.8, ls=":")
        a.set_title(CV_LAB[cv], loc="left", color=st.CV_COLORS[cv])
        a.set_xlabel("RC (R = 0, INT = 1)")
    ax[1].set_ylabel("Å")

    npos = np.loadtxt(R / "node_positions.dat")
    ax[6].plot(npos, lw=0.6, color=st.ACCENT)
    ax[6].set_title("Node positions (36 nodes)", loc="left")
    ax[6].set_xlabel("output step (×100 MD steps)")
    ax[6].set_ylabel("position along the path")

    edges = None
    for i in range(1, 37):
        with gzip.open(R / f"{i}_final.dat.gz", "rt") as fh:
            fh.readline()
            s = np.loadtxt(fh, usecols=(0,))[::5]
        if edges is None:
            edges = np.linspace(-0.6, 7.9, 300)
        h, _ = np.histogram(s, bins=edges)
        ax[7].plot(0.5 * (edges[1:] + edges[:-1]), h, color=plt.cm.viridis(i / 36), lw=0.8)
    ax[7].set_title("Sampling of s in each window", loc="left")
    ax[7].set_xlabel(st.S_LABEL)
    ax[7].set_ylabel("frequency")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=PROFILES[k]["color"], lw=2) for k in ("asm5", "asm24")]
    fig.legend(handles, ["5 CVs, R→INT (this work)", "7 CVs, full path (reference, ASM-tutorial-amber24)"],
               loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    st.savefig(fig, "asm_5cv_string.png", FIG)


# --------------------------------------------------------------------------- figure 3
def fig_us(win, data):
    x0 = win[:, 1]
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(17, 5.6), gridspec_kw=dict(width_ratios=[1.3, 1.1, 0.9]))
    edges = np.linspace(x0.min() - 0.3, x0.max() + 0.3, 260)
    mid = 0.5 * (edges[1:] + edges[:-1])
    for k, (d, _) in enumerate(data):
        h, _ = np.histogram(d[:, 1], bins=edges)
        a1.plot(mid, h, color=plt.cm.viridis(k / (len(data) - 1)), lw=0.9)
    a1.set_xlabel("ξ = CV4 − CV3 − CV1  (Å)")
    a1.set_ylabel("frequency (samples per bin)")
    a1.set_title("ξ sampled in each window (20 ps)", loc="left")
    for j in range(7):
        m = [d[:, 2 + j].mean() if j < 6 else c7.mean() for d, c7 in data]
        a2.plot(x0, m, "o-", ms=3, lw=1.3, color=st.CV_COLORS[j], label=CV_LAB[j])
    a2.set_xlabel("window centre ξ$_0$ (Å)")
    a2.set_ylabel("mean CV in the window (Å)")
    a2.set_title("CVs along ξ", loc="left")
    a2.legend(fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.17))
    glu = [np.mean(d[:, 2] < 1.3) for d, _ in data]
    o3g = [np.mean(d[:, 7] < 1.3) for d, _ in data]
    wat = [np.mean(d[:, 3] < 1.3) for d, _ in data]
    pob = [np.mean(d[:, 5] > 2.2) for d, _ in data]
    a3.plot(x0, wat, "o-", ms=3, color=st.CV_COLORS[1], label="H on water (CV2 < 1.3)")
    a3.plot(x0, glu, "o-", ms=3, color=st.CV_COLORS[0], label="H on Glu286 (CV1 < 1.3)")
    a3.plot(x0, o3g, "o-", ms=3, color=st.CV_COLORS[5], label="H on O$_\\gamma$ (CV6 < 1.3)")
    a3.plot(x0, pob, "s--", ms=3, color=st.CV_COLORS[3], label="P$_\\gamma$–O$_{\\beta\\gamma}$ > 2.2 Å")
    a3.set_xlabel("window centre ξ$_0$ (Å)")
    a3.set_ylabel("fraction of the samples")
    a3.set_title("Chemical state in each window", loc="left")
    a3.legend(fontsize=7.5, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.17))
    fig.tight_layout()
    st.savefig(fig, "us_xi_sampling.png", FIG)


def summary(P, win, data):
    rows = ["# profile  dG_TS1  err  dG_INT  err  coord_R  coord_TS1  coord_INT   (kcal/mol; coord = s or xi)",
            "# err = |half1 - half2| / 2 ; in-house WHAM, R/TS1 as its barrier search, INT over the whole profile"]
    for k in PROFILES:
        sp, h = P[k]["sp"], P[k]["halves"]
        e1 = abs(dG(h[0][2], "TS1") - dG(h[1][2], "TS1")) / 2
        e2 = abs(dG(h[0][2], "INT") - dG(h[1][2], "INT")) / 2
        rows.append(f"{k:6s} {dG(sp,'TS1'):6.2f} {e1:5.2f} {dG(sp,'INT'):6.2f} {e2:5.2f} "
                    f"{sp['R'][0]:8.3f} {sp['TS1'][0]:8.3f} {sp['INT'][0]:8.3f}")
    # CVs at the stationary points: 5-CV string (interpolated at s) and US windows (closest xi0)
    s5 = np.loadtxt(ROOT / "asm_5cv/results/0_final_CV.string")[:36]
    rows.append("# CVs at the stationary points: CV1 CV2 CV3 CV4 CV5 CV6 CV7 (A); nan = not a CV of that run")
    for lab in ("R", "TS1", "INT"):
        sv = P["asm5"]["sp"][lab][0]
        v = [np.interp(sv, s5[:, 0], s5[:, c]) for c in (1, 2, 3, 4)]
        v = v + [np.nan, np.nan, np.interp(sv, s5[:, 0], s5[:, 5])]
        rows.append(f"asm5 {lab:4s} " + " ".join(f"{x:6.2f}" for x in v))
    for lab in ("R", "TS1", "INT"):
        xv = P["us"]["sp"][lab][0]
        k = int(np.argmin(abs(win[:, 1] - xv)))
        d, c7 = data[k]
        v = list(d[:, 2:8].mean(0)) + [c7.mean()]
        rows.append(f"us   {lab:4s} " + " ".join(f"{x:6.2f}" for x in v) + f"   (window {k+1}, xi0 = {win[k,1]:+.2f})")
    (FIG / "summary.dat").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))


def main():
    st.apply_style()
    P = load_all()
    win, data = window_data()
    fig_pmf(P, win, data)
    fig_asm(P)
    fig_us(win, data)
    summary(P, win, data)


if __name__ == "__main__":
    main()
