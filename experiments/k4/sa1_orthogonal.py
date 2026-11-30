"""K4.sa1 / H1 tasks 2-4: states that DO become exactly orthogonal, and the "pi line".

hbar = 1. Families:
  (A) two-level, weights (1-p, p); equal weights reach orthogonality at t = pi/omega.
      Also: equal-weight pair whose lower level is NOT the ground state (offset eps).
  (B) uniform N-level "clock": E_k = k*Delta, weights 1/N -> orthogonal at 2*pi/(N*Delta).
  (C) random-weight N-level states (N = 3..8) whose levels are tuned so that the
      survival amplitude has an exact zero at t = 1 (closed phasor polygon).
Each first-orthogonality time tau_perp is compared with
  MT: pi/(2 dE),  ML: pi/(2 <E - E0>),  unified: max(MT, ML).
Then the headline figure: Fubini-Study angle vs accumulated dE*t and <E-E0>*t.
Run: .venv/bin/python experiments/k4/sa1_orthogonal.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402
from sa1_qsl import (alpha_argmin_p, alpha_ml, fidelity, fs_angle, haar_state,  # noqa: E402
                     ml_curve_angle, moments, spectrum, time_grid)

SEED = 7
HP = 0.5 * np.pi


def _F(t, E, p):
    A = np.dot(p, np.exp(-1j * E * t))
    return float(abs(A) ** 2)


def first_zero(E, p, T, ztol=1e-10, nper=96):
    """First time where F(t) has a (numerically exact) zero; None if none in [0, T]."""
    t = time_grid(E, p, T, nper=nper)
    Fg = fidelity(t, E, p)
    mid = Fg[1:-1]
    idx = np.nonzero((mid <= Fg[:-2]) & (mid <= Fg[2:]) & (mid < 1e-3))[0] + 1
    for j in idx:
        r = minimize_scalar(_F, bounds=(t[j - 1], t[j + 1]), args=(E, p), method="bounded",
                            options={"xatol": 1e-14})
        if r.fun < ztol:
            return float(r.x), float(r.fun)
    return None


def bounds_perp(E, p, E0=None):
    Em, dE = moments(E, p)
    E0 = E.min() if E0 is None else E0
    mt = HP / dE
    ml = HP / (Em - E0)
    return mt, ml, dE, Em - E0


# ---------------------------------------------------------------- (A) two-level
def two_level():
    print("=== (A) two-level states, omega = 1 ===")
    E = np.array([0.0, 1.0])
    for p in [0.5]:
        w = np.array([1 - p, p])
        tz, Fz = first_zero(E, w, 4 * np.pi)
        mt, ml, dE, Eab = bounds_perp(E, w)
        print(f"  p={p}: tau_perp={tz:.12f} (pi={np.pi:.12f})  tau/MT={tz / mt:.12f}  tau/ML={tz / ml:.12f}"
              f"  F at zero={Fz:.1e}")
    for p in [0.3, 0.45, 0.49]:
        w = np.array([1 - p, p])
        print(f"  p={p}: min F = {1 - 4 * p * (1 - p):.4f} > 0 -> never orthogonal")
    print("  equal-weight pair on levels (eps, eps+1) with an unoccupied ground level at 0:")
    for eps in [0.0, 0.1, 0.5, 1.0, 5.0]:
        E3 = np.array([0.0, eps, eps + 1.0])
        w = np.array([0.0, 0.5, 0.5])
        tz, _ = first_zero(E3, w, 4 * np.pi)
        mt, ml, dE, Eab = bounds_perp(E3, w, E0=0.0)
        print(f"    eps={eps:4.1f}: tau/MT={tz / mt:.6f}  tau/ML={tz / ml:.6f}  (predicted 1+2eps = {1 + 2 * eps:.6f})")


# ---------------------------------------------------------------- (B) clocks
def clocks():
    print("\n=== (B) uniform clock states: E_k = k (Delta = 1), weights 1/N ===")
    print(f"{'N':>4} {'tau_perp':>10} {'2pi/N':>10} {'tau/ML':>9} {'2(N-1)/N':>9} {'tau/MT':>9}"
          f" {'pred MT':>9} {'tau/max':>9}  larger bound")
    table = []
    for N in [2, 3, 4, 5, 6, 8, 10, 16, 32, 64, 128]:
        E = np.arange(N, dtype=float)
        w = np.full(N, 1.0 / N)
        tz, _ = first_zero(E, w, 2 * np.pi)
        mt, ml, dE, Eab = bounds_perp(E, w)
        predmt = 2 * np.sqrt((N ** 2 - 1) / 3) / N
        big = "MT" if mt > ml + 1e-12 else ("equal" if abs(mt - ml) < 1e-12 else "ML")
        table.append((N, tz, tz / ml, tz / mt, tz / max(mt, ml), dE * tz, Eab * tz))
        print(f"{N:4d} {tz:10.6f} {2 * np.pi / N:10.6f} {tz / ml:9.5f} {2 * (N - 1) / N:9.5f} {tz / mt:9.5f}"
              f" {predmt:9.5f} {tz / max(mt, ml):9.5f}  {big}")
    print(f"  N -> inf: tau/ML -> 2, tau/MT -> 2/sqrt(3) = {2 / np.sqrt(3):.5f}")
    return table


# ---------------------------------------------------------------- (C) tuned zeros
def tuned_state(N, rng, max_m=1):
    """Random weights (max p <= 1/2) and levels in [0, 2pi*(max_m+1)) with A(1) = 0."""
    while True:
        p = rng.dirichlet(np.ones(N))
        if p.max() > 0.5:
            continue
        order = rng.permutation(N)
        a, b = order[0], order[1]
        th = rng.uniform(0, 2 * np.pi, N)
        rest = [k for k in range(N) if k not in (a, b)]
        S = np.sum(p[rest] * np.exp(1j * th[rest]))
        R = abs(S)
        if not (abs(p[a] - p[b]) <= R <= p[a] + p[b]):
            continue
        # p_a e^{i x} + p_b e^{i y} = -S: law of cosines for the angle of p_a relative to -S
        base = np.angle(-S)
        cosg = (p[a] ** 2 + R ** 2 - p[b] ** 2) / (2 * p[a] * R)
        g = np.arccos(np.clip(cosg, -1, 1)) * rng.choice([-1, 1])
        th[a] = base + g
        vb = -S - p[a] * np.exp(1j * th[a])
        th[b] = np.angle(vb)
        assert abs(np.sum(p * np.exp(1j * th))) < 1e-10
        E = np.mod(-th, 2 * np.pi) + 2 * np.pi * rng.integers(0, max_m + 1, N)
        return E - E.min(), p


def tuned(rng):
    print("\n=== (C) random weights, levels tuned for an exact zero of A(t) at t = 1 ===")
    out = []
    for N in [3, 4, 6, 8]:
        rat = []
        for _ in range(400):
            E, p = tuned_state(N, rng, max_m=1)
            z = first_zero(E, p, 1.05, nper=200)
            if z is None:   # numerical safety: should not happen
                continue
            tz = z[0]
            mt, ml, dE, Eab = bounds_perp(E, p)
            rat.append((tz / mt, tz / ml, tz / max(mt, ml), Eab / dE, tz * dE, tz * Eab, tz))
        a = np.array(rat)
        out.append((N, a))
        early = np.mean(a[:, 6] < 1 - 1e-6)
        print(f"  N={N}: n={len(a)}  min tau/MT={a[:, 0].min():.4f} (median {np.median(a[:, 0]):.3f})"
              f"  min tau/ML={a[:, 1].min():.4f} (median {np.median(a[:, 1]):.3f})"
              f"  min tau/max={a[:, 2].min():.4f}  [zero earlier than t=1 in {100 * early:.0f}%]")
    allr = np.vstack([a for _, a in out])
    print(f"  all tuned: violations MT {np.sum(allr[:, 0] < 1 - 1e-9)}, ML {np.sum(allr[:, 1] < 1 - 1e-9)}")
    # lower envelope of tau/max vs <E-E0>/dE (Levitin-Toffoli: unified bound tight only in the limit)
    bins = [0.5, 0.8, 0.95, 1.05, 1.25, 1.6, 2.0, 3.0]
    r = allr[:, 3]
    print("  lower envelope of tau_perp / max(MT,ML) vs <E-E0>/dE:")
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (r >= lo) & (r < hi)
        if m.any():
            print(f"    {lo:4.2f}-{hi:4.2f}: n={m.sum():4d}  min {allr[m, 2].min():.4f}")
    return out


# ---------------------------------------------------------------- Levitin-Toffoli families
def lt_families():
    """Explicit 3-level families whose tau_perp / max(MT, ML) -> 1 while <E-E0>/dE != 1.

    I : levels 0, 1, E_h, weights (1-e)/2, (1-e)/2, e with e*E_h^2 ~ c  -> dE^2 -> 1/4 + c
    II: levels 0, a, a+1, weights e, (1-e)/2, (1-e)/2, a = (2m+1) pi / t* - 1/2 -> ratio -> 2(2m+1)
    In both, t* = 2 arccos(e/(1-e)) and the phasor sum vanishes exactly at t*.
    (Constructed here to illustrate the Levitin-Toffoli 2009 tightness statement.)
    """
    print("\n=== Levitin-Toffoli-type families: unified bound approached, never reached ===")
    for c in [0.25, 1.0]:
        for eps in [1e-2, 1e-3, 1e-4, 1e-5]:
            ts = 2 * np.arccos(eps / (1 - eps))
            target = np.sqrt(c / eps)
            m = np.round((target * ts - ts / 2 - np.pi) / (2 * np.pi))
            Eh = (ts / 2 + np.pi + 2 * np.pi * m) / ts
            E = np.array([0.0, 1.0, Eh])
            w = np.array([(1 - eps) / 2, (1 - eps) / 2, eps])
            tz = first_zero(E, w, 1.05 * ts, nper=64)[0]
            mt, ml, dE, Eab = bounds_perp(E, w)
            print(f"  I  c={c:4.2f} eps={eps:.0e}: <E-E0>/dE={Eab / dE:.4f}  tau/MT={tz / mt:.4f}"
                  f"  tau/ML={tz / ml:.5f}  tau/max={tz / max(mt, ml):.5f}  (t*={ts:.5f}, zero at {tz:.5f})")
    for mm in [0, 1]:
        for eps in [1e-2, 1e-3, 1e-4, 1e-5]:
            ts = 2 * np.arccos(eps / (1 - eps))
            a = (2 * mm + 1) * np.pi / ts - 0.5
            E = np.array([0.0, a, a + 1])
            w = np.array([eps, (1 - eps) / 2, (1 - eps) / 2])
            tz = first_zero(E, w, 1.05 * ts, nper=64)[0]
            mt, ml, dE, Eab = bounds_perp(E, w)
            print(f"  II m={mm}   eps={eps:.0e}: <E-E0>/dE={Eab / dE:.4f}  tau/MT={tz / mt:.5f}"
                  f"  tau/ML={tz / ml:.4f}  tau/max={tz / max(mt, ml):.5f}")


# ---------------------------------------------------------------- figure
def pi_line(clock_table, rng):
    style()
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.0))
    groups = [(2, SERIES[0], "random state, d = 2"), (4, SERIES[2], "random state, d = 4"),
              (64, SERIES[1], "random state, d = 64 (GUE)")]
    xmax = 4.2
    for d, col, lab in groups:
        for i in range(15):
            E, V = spectrum("GUE", d, rng)
            psi = haar_state(d, rng)
            p = np.abs(V.conj().T @ psi) ** 2
            Em, dE = moments(E, p)
            Eab = Em - E.min()
            for ax, scale in [(axes[0], dE), (axes[1], Eab)]:
                t = np.linspace(0, xmax / scale, 700)
                L = fs_angle(fidelity(t, E, p))
                ax.plot(t * scale, L, color=col, lw=0.6, alpha=0.4, label=lab if i == 0 else None)
    # tuned states and clocks: trajectories that END at exact orthogonality
    def ortho_traj(E, p, tz, col, lab, marker, ms):
        Em, dE = moments(E, p)
        Eab = Em - E.min()
        t = np.linspace(0, tz, 400)
        L = fs_angle(fidelity(t, E, p))
        for ax, scale in [(axes[0], dE), (axes[1], Eab)]:
            ax.plot(t * scale, L, color=col, lw=1.0, alpha=0.8)
            ax.scatter([tz * scale], [HP], s=ms, marker=marker, color=col, zorder=5, label=lab)
    for i in range(12):
        N = [3, 4, 6][i % 3]
        E, p = tuned_state(N, rng, max_m=1)
        tz = first_zero(E, p, 1.05, nper=200)[0]
        ortho_traj(E, p, tz, SERIES[3], "tuned 3–6 level state: exact 100% change" if i == 0 else None, "o", 22)
    for k, N in enumerate([3, 8, 64]):
        E = np.arange(N, dtype=float)
        p = np.full(N, 1.0 / N)
        ortho_traj(E, p, 2 * np.pi / N, SERIES[6], "uniform clock state (N = 3, 8, 64)" if k == 0 else None, "D", 36)
    # saturating two-level trajectory (equal weights, lower level = ground): L = x up to pi/2
    x = np.linspace(0, xmax, 600)
    L2 = np.arccos(np.abs(np.cos(x)))
    for ax in axes:
        ax.plot(x, L2, color="#191919", lw=2.6,
                label="two-level, equal weights (saturates both bounds)" if ax is axes[0] else None)
    # ML-optimal two-level state for F* = 0.1: touches the ML curve at L = arccos(sqrt(0.1))
    pst = alpha_argmin_p(0.1)
    E2 = np.array([0.0, 1.0])
    w2 = np.array([1 - pst, pst])
    Em2, dE2 = moments(E2, w2)
    t2 = np.linspace(0, xmax / min(dE2, Em2), 2000)
    L2b = fs_angle(fidelity(t2, E2, w2))
    for ax, scale in [(axes[0], dE2), (axes[1], Em2)]:
        m = t2 * scale <= xmax
        ax.plot(t2[m] * scale, L2b[m], color=SERIES[5], lw=1.8,
                label=f"two-level, p = {pst:.2f} (ML-optimal for F = 0.1)" if ax is axes[0] else None)
    axes[1].scatter([alpha_ml(0.1)], [fs_angle(0.1)], s=40, facecolor="none", edgecolor=SERIES[5], lw=1.5,
                    zorder=6)
    # bounds
    axes[0].plot([0, HP, xmax], [0, HP, HP], color=SERIES[7], lw=1.5, ls="--",
                 label="bound, left: L ≤ ΔE·t/ħ (the π line);  right: α(cos²L) ≤ ⟨E−E₀⟩·t/ħ")
    xs = np.linspace(0, xmax, 400)
    axes[1].plot(xs, [ml_curve_angle(v) for v in xs], color=SERIES[7], lw=1.5, ls="--")
    for ax, xl, tt in [(axes[0], "accumulated  ΔE·t/ħ   (energy spread × time)",
                        "Mandelstam–Tamm plane: the π line"),
                       (axes[1], "accumulated  ⟨E−E₀⟩·t/ħ   (mean energy above ground × time)",
                        "Margolus–Levitin plane")]:
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 1.72)
        ax.set_yticks([0, np.pi / 8, np.pi / 4, 3 * np.pi / 8, HP])
        ax.set_yticklabels(["0", "π/8", "π/4", "3π/8", "π/2"])
        ax.set_xticks([0, np.pi / 4, HP, 3 * np.pi / 4, np.pi, 5 * np.pi / 4])
        ax.set_xticklabels(["0", "π/4", "π/2", "3π/4", "π", "5π/4"])
        ax.set_xlabel(xl)
        ax.set_ylabel("Fubini–Study angle L = arccos√F  (Bloch angle = 2L)")
        ax.set_title(tt)
        ax.text(0.04, HP + 0.05, "π/2 = orthogonal = 100% change (Bloch angle π)", fontsize=7.5,
                color="#666666")
        ax.text(0.1, 1.3, "forbidden", fontsize=9, color=SERIES[7], fontweight="bold")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    save(fig, "k4/sa1_pi_line.png")


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    two_level()
    table = clocks()
    tout = tuned(rng)
    lt_families()
    pi_line(table, rng)
