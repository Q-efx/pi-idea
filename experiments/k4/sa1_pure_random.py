"""K4.sa1 / H1 task 1: random pure states under random Hamiltonians vs speed limits.

hbar = 1. For each sample: Haar-random state, random H (GUE, Poisson-like iid
uniform levels, or equally spaced levels), exact evolution in the eigenbasis.
Measure the FIRST time tau(F*) at which the fidelity F(t) = |<psi0|psi_t>|^2
reaches a target F*, and the refined global minimum of F in a long window.
Compare with
  MT-gen : tau >= arccos(sqrt F) / dE
  ML-gen : tau >= alpha(F) / <E - E0>     (Hoernedal-Soennerborn alpha)
  unified: tau >= max(MT-gen, ML-gen)
Run: .venv/bin/python experiments/k4/sa1_pure_random.py
"""
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

from common import SERIES, save, style  # noqa: E402
from sa1_qsl import (alpha_ml, first_time_to, fidelity, global_min, haar_state,  # noqa: E402
                     moments, spectrum, time_grid)

SEED = 20261130
DIMS = [2, 3, 4, 8, 16, 32, 64]
KINDS = ["GUE", "Poisson", "equal"]
NSAMP = 400                 # per (d, kind)  -> 8400 samples
TARGETS = [0.9, 0.5, 0.1, 0.01, 0.001]
TWIN = 400.0                # window length in units of 1/dE
TOL = 1e-9                  # numerical tolerance for "violation"


def run():
    rng = np.random.default_rng(SEED)
    rows = []
    t0 = time.time()
    for d in DIMS:
        for kind in KINDS:
            for _ in range(NSAMP):
                E, V = spectrum(kind, d, rng)
                psi = haar_state(d, rng)
                p = np.abs(V.conj().T @ psi) ** 2
                p /= p.sum()
                E0 = E.min()
                Em, dE = moments(E, p)
                Eab = Em - E0
                W = E.max() - E.min()
                T = TWIN / dE
                if d == 2:
                    T = min(T, 1.02 * 2 * np.pi / W)          # periodic
                elif kind == "equal":
                    T = min(T, 2 * np.pi * 1.0001)            # spacing 1 -> period 2pi
                t = time_grid(E, p, T, nper=48)
                Fg = fidelity(t, E, p)
                tmin, Fmin = global_min(E, p, t, Fg)
                row = dict(d=d, kind=kind, pmax=p.max(), ipr=np.sum(p ** 2), dE=dE, Eab=Eab,
                           Fmin=Fmin, tmin=tmin, W=W)
                for Fs in TARGETS:
                    tau = first_time_to(E, p, Fs, t, Fg) if Fmin <= Fs else None
                    row[f"tau_{Fs}"] = np.nan if tau is None else tau
                rows.append(row)
        print(f"  d={d:3d} done ({time.time() - t0:.1f}s)", flush=True)
    return rows


def ratios(rows, Fs):
    """Arrays of tau/MT, tau/ML, tau/max for target Fs (Fs=None: global minimum)."""
    out = []
    for r in rows:
        if Fs is None:
            F, tau = r["Fmin"], r["tmin"]
        else:
            F, tau = Fs, r[f"tau_{Fs}"]
            if not np.isfinite(tau):
                continue
        mt = np.arccos(np.sqrt(min(max(F, 0.0), 1.0))) / r["dE"]
        ml = alpha_ml(F) / r["Eab"]
        out.append((tau / mt, tau / ml, tau / max(mt, ml), r["d"], r["kind"], r["pmax"], tau, mt, ml,
                    r["W"]))
    return out


def summarize(rows):
    print("\n=== H1 random pure states: tau / bound  (hbar = 1) ===")
    print(f"samples: {len(rows)}  (d in {DIMS}, spectra {KINDS}, {NSAMP} each)")
    hdr = (f"{'target':>8} {'n':>5} | {'min MT':>8} {'med MT':>7} | {'min ML':>8} {'med ML':>7} |"
           f" {'min max':>8} {'med max':>7} | viol MT/ML")
    print(hdr)
    allres = {}
    for Fs in TARGETS + [None]:
        R = ratios(rows, Fs)
        a = np.array([x[:3] for x in R])
        allres[Fs] = R
        nv_mt = int(np.sum(a[:, 0] < 1 - TOL))
        nv_ml = int(np.sum(a[:, 1] < 1 - TOL))
        lab = "Fmin" if Fs is None else f"{Fs:g}"
        print(f"{lab:>8} {len(a):5d} | {a[:, 0].min():8.5f} {np.median(a[:, 0]):7.3f} |"
              f" {a[:, 1].min():8.5f} {np.median(a[:, 1]):7.3f} | {a[:, 2].min():8.5f}"
              f" {np.median(a[:, 2]):7.3f} | {nv_mt}/{nv_ml}")
    # where are the minima?
    print("\nminimising samples (target: bound, ratio, d, spectrum, p_max):")
    for Fs in [0.5, 0.01, None]:
        R = allres[Fs]
        for k, name in [(0, "MT"), (1, "ML")]:
            i = int(np.argmin([x[k] for x in R]))
            x = R[i]
            print(f"  F*={'Fmin' if Fs is None else Fs}: {name} ratio {x[k]:.6f}  d={x[3]} {x[4]} pmax={x[5]:.3f}")
    # per-dimension medians at selected targets
    print("\nmedian ratios per d (GUE only):  target 0.5 MT | 0.01 MT | 0.01 ML | Fmin MT | Fmin ML | med Fmin")
    for d in DIMS:
        sub = [r for r in rows if r["d"] == d and r["kind"] == "GUE"]
        cells = []
        for Fs, k in [(0.5, 0), (0.01, 0), (0.01, 1), (None, 0), (None, 1)]:
            R = ratios(sub, Fs)
            cells.append(f"{np.median([x[k] for x in R]):6.3f}({len(R):3d})" if R else "   -      ")
        print(f"  d={d:3d}: " + " | ".join(cells) + f" | {np.median([r['Fmin'] for r in sub]):.2e}")
    print("\nmedian ratios per spectrum (all d >= 8): target 0.1  MT | ML")
    for kind in KINDS:
        sub = [r for r in rows if r["d"] >= 8 and r["kind"] == kind]
        R = ratios(sub, 0.1)
        print(f"  {kind:8s}: n={len(R)}  MT {np.median([x[0] for x in R]):.3f}  ML {np.median([x[1] for x in R]):.3f}"
              f"  min MT {min(x[0] for x in R):.4f}  min ML {min(x[1] for x in R):.4f}")
    print("\nminimum ratios per d (all spectra):  F*=0.1 MT | F*=0.1 ML | F*=0.01 MT | F*=0.01 ML")
    for d in DIMS:
        sub = [r for r in rows if r["d"] == d]
        cells = []
        for Fs, k in [(0.1, 0), (0.1, 1), (0.01, 0), (0.01, 1)]:
            R = ratios(sub, Fs)
            cells.append(f"{min(x[k] for x in R):7.4f}" if R else "   -   ")
        print(f"  d={d:3d}: " + " | ".join(cells))
    print("\nratio <E-E0>/dE (GUE, d=64): median "
          f"{np.median([r['Eab'] / r['dE'] for r in rows if r['d'] == 64 and r['kind'] == 'GUE']):.3f}")
    nort = sum(1 for r in rows if r["Fmin"] < 1e-8)
    print(f"\nsamples with Fmin < 1e-8 (numerically orthogonal) in window: {nort} / {len(rows)}")
    print(f"smallest Fmin by d: " + ", ".join(
        f"d={d}: {min(r['Fmin'] for r in rows if r['d'] == d):.1e}" for d in DIMS))
    return allres


def figure(allres, rows):
    """tau vs bound, log-log. Times in units of hbar/W (W = spectral width of H),
    so that the three spectrum families share one scale."""
    style()
    W = {id(r): r["W"] for r in rows}
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8))
    for ax, (k, name) in zip(axes, [(7, "Mandelstam–Tamm-type bound  arccos√F* · ħ/ΔE"),
                                    (8, "Margolus–Levitin-type bound  α(F*) · ħ/⟨E−E₀⟩")]):
        blo, bhi, thi = np.inf, 0, 0
        for Fs, col in [(0.01, SERIES[2]), (0.1, SERIES[1]), (0.5, SERIES[0])]:
            R = allres[Fs]
            w = np.array([x[9] for x in R])
            tau = np.array([x[6] for x in R]) * w
            b = np.array([x[k] for x in R]) * w
            ax.scatter(b, tau, s=4, alpha=0.3, color=col, lw=0,
                       label=f"F* = {Fs:g}  ({100 * (1 - Fs):.0f}% change, n = {len(R)})")
            blo, bhi = min(blo, b.min()), max(bhi, np.percentile(b, 99.9))
            thi = max(thi, np.percentile(tau, 99.5))
        xlo, xhi = blo * 0.8, bhi * 1.3
        ylo, yhi = blo * 0.8, thi * 1.3
        ax.plot([xlo, xhi], [xlo, xhi], color="#191919", lw=1.2, label="τ = bound (saturation)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(ylo, yhi)
        ticks = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(FixedLocator(ticks))
            axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            axis.set_minor_formatter(NullFormatter())
        ax.set_xlabel(name + "   [ħ/W]")
        ax.set_ylabel("measured first time τ to reach F*   [ħ/W]")
        ax.legend(loc="upper left", markerscale=3)
    axes[0].set_title("energy spread: tight for small changes")
    axes[1].set_title("mean energy above ground: looser")
    fig.suptitle(f"No point below the line: {len(rows)} random pure states, d = 2…64 "
                 f"(GUE, Poisson, equally spaced)", fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k4/sa1_tau_vs_bound.png")


if __name__ == "__main__":
    rows = run()
    res = summarize(rows)
    figure(res, rows)
