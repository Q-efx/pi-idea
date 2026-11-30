"""K1.sa4 H5.1 -- cold collapse of a uniform sphere: violent relaxation.

N equal masses, uniform in a sphere R = 1, at rest; G = M = 1. Free-fall time
t_ff = (pi/2) sqrt(R^3 / (2 G M)) = 1.1107. KDK leapfrog, Plummer softening eps.
Tracks the virial ratio 2K/|U| (and 2K/|W|, W = Clausius virial, which is the
quantity the virial theorem really uses when eps > 0), Lagrangian radii
(10/50/90 % of mass, about the density centre) and the unbound mass fraction.

Run:  .venv/bin/python experiments/k1/sa4_h5_collapse.py
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa4_nbody import accel, run_block, energies, virial_W, lagrangian_radii, density_centre, unbound  # noqa: E402

T_FF = np.pi / 2 / np.sqrt(2.0)


def uniform_sphere(n, rng):
    pts = []
    while len(pts) < n:
        p = rng.uniform(-1, 1, 3)
        if p @ p < 1:
            pts.append(p)
    x = np.array(pts)
    return x - x.mean(0)


def collapse(n, eps, dt, t_end, seed, dt_out=0.05):
    rng = np.random.default_rng(seed)
    x = uniform_sphere(n, rng)
    v = np.zeros_like(x)
    m = np.full(n, 1.0 / n)
    a = np.zeros_like(x); accel(x, m, eps * eps, a)
    K, U = energies(x, v, m, eps); E0 = K + U
    nout = int(round(t_end / dt_out)); per = int(round(dt_out / dt))
    rec = {k: np.empty(nout + 1) for k in ("t", "Q", "QW", "Qb", "QWb", "r10", "r50", "r90", "E", "unb")}

    def record(j, t):
        K, U = energies(x, v, m, eps)
        W = virial_W(x, m, eps * eps)
        c = density_centre(x, m, nmin=len(m) // 4)
        r10, r50, r90 = lagrangian_radii(x, m, c)
        e = unbound(x, v, m, eps)
        far = np.sqrt(np.sum((x - c) ** 2, axis=1)) > 2.0   # beyond twice the initial radius
        b = e < 0                                           # bound subset: its own K and U
        Kb, Ub = energies(x[b], v[b] - np.average(v[b], axis=0, weights=m[b]), m[b], eps)
        rec["t"][j] = t; rec["Q"][j] = 2 * K / abs(U); rec["QW"][j] = 2 * K / abs(W)
        rec["Qb"][j] = 2 * Kb / abs(Ub)
        rec["QWb"][j] = 2 * Kb / abs(virial_W(x[b], m[b], eps * eps))
        rec["r10"][j], rec["r50"][j], rec["r90"][j] = r10, r50, r90
        rec["E"][j] = K + U; rec["unb"][j] = m[(e > 0) & far].sum()

    record(0, 0.0)
    for j in range(1, nout + 1):
        run_block(x, v, m, a, eps * eps, dt, per, True, 0.0, 0, 1.0)
        record(j, j * per * dt)
    rec["dE"] = np.abs(rec["E"] - E0) / abs(E0)
    rec["E0"] = E0
    return rec


def main():
    t0 = time.time()
    runs = {}
    for (n, eps, dt) in [(256, 0.03, 5e-4), (256, 0.015, 2.5e-4)]:
        r = collapse(n, eps, dt, t_end=25.0, seed=1)
        runs[(n, eps)] = r
        t = r["t"] / T_FF
        late = t > 10
        i_pk = np.argmax(r["Q"])
        print(f"N={n} eps={eps} dt={dt}:  E0={r['E0']:.4f}  max |dE/E| = {r['dE'].max():.2e}")
        print(f"   peak 2K/|U| = {r['Q'][i_pk]:.2f} at t = {t[i_pk]:.2f} t_ff ; "
              f"min r10 = {r['r10'].min():.3f} at t = {t[np.argmin(r['r10'])]:.2f} t_ff")
        print(f"   t > 10 t_ff: bound particles only <2K/|U|> = {r['Qb'][late].mean():.3f} +/- {r['Qb'][late].std():.3f};  "
              f"<2K/|W|> = {r['QWb'][late].mean():.3f} +/- {r['QWb'][late].std():.3f}")
        print(f"   t > 10 t_ff: all particles <2K/|U|> = {r['Q'][late].mean():.3f} +/- {r['Q'][late].std():.3f};  "
              f"<2K/|W|> = {r['QW'][late].mean():.3f} +/- {r['QW'][late].std():.3f}")
        print(f"   Lagrangian radii start (r10,r50,r90) = ({r['r10'][0]:.3f}, {r['r50'][0]:.3f}, {r['r90'][0]:.3f})"
              f" -> mean over t>10 t_ff ({r['r10'][late].mean():.3f}, {r['r50'][late].mean():.3f}, "
              f"{r['r90'][late].mean():.3f})")
        print(f"   ratio r90/r10: start {r['r90'][0]/r['r10'][0]:.2f}  end {r['r90'][-1]/r['r10'][-1]:.2f};"
              f"  unbound & far mass fraction at end = {r['unb'][-1]:.3f}")
    print(f"wall time {time.time()-t0:.0f} s")

    style()
    r = runs[(256, 0.03)]; t = r["t"] / T_FF
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.3))
    ax = axs[0]
    ax.plot(t, r["Q"], color=SERIES[0], lw=1.2, label="2K/|U|, all particles (escapers included)")
    ax.plot(t, r["Qb"], color=SERIES[1], lw=1.2, label="2K/|U|, bound particles only")
    ax.plot(t, r["QWb"], color=SERIES[2], lw=1.0, ls="--", label="2K/|W|, bound only (W = softened virial)")
    ax.axhline(1, color=INK2, lw=0.8)
    ax.set_xlabel("time  [free-fall times t_ff = 1.11]"); ax.set_ylabel("virial ratio")
    ax.set_title("Cold collapse: virial ratio 0 → overshoot → 1")
    ax.legend(loc="upper right")
    ax = axs[1]
    for key, lab, c in (("r90", "90% of mass", SERIES[2]), ("r50", "50% of mass", SERIES[0]),
                        ("r10", "10% of mass", SERIES[1])):
        ax.plot(t, r[key], color=c, label=lab)
    ax.set_yscale("log"); ax.set_xlabel("time  [t_ff]"); ax.set_ylabel("Lagrangian radius  [initial radius = 1]")
    ax.set_title("Core shrinks, halo expands: no even spread")
    ax.legend(loc="center right")
    ax = axs[2]
    ax.plot(t, 100 * r["unb"], color=SERIES[3])
    ax.set_xlabel("time  [t_ff]"); ax.set_ylabel("unbound mass beyond r = 2  [% of total]")
    ax.set_title("Violent relaxation ejects mass")
    fig.suptitle(f"H5.1  N = 256, softening ε = 0.03 R, KDK leapfrog, max |ΔE/E| = {r['dE'].max():.1e}",
                 fontsize=10, color=INK2)
    save(fig, "k1/sa4_collapse.png")


if __name__ == "__main__":
    main()
