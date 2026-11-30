"""K1.sa4 H5.3 -- clumping versus spreading: gravity on / gravity off.

N = 256 equal masses (total M = 1, G = 1) start uniformly at random in the unit
cube [0,1]^3 with small random velocities (2K/|U| = 0.1 of the gravitating
system). Walls reflect. Three runs per seed, same initial state:
  (a) gravity ON                -> clumps
  (b) gravity OFF (ideal gas)   -> stays even (Poisson)
  (c) gravity OFF, restarted from the clumped end state of (a) -> spreads back
Clumpiness from counts in 4x4x4 = 64 cells (mean 4 per cell):
  * normalised cell entropy  S = -sum p ln p / ln 64     (1 = perfectly even)
  * index of dispersion      sigma^2 / mean               (1 = Poisson)
  * mass fraction in the densest 10% of cells (6 of 64)
Poisson reference values come from 20,000 uniform random draws.
Free-fall time of the uniform cube (rho = 1): t_ff = sqrt(3 pi / 32) = 0.543.

Run:  .venv/bin/python experiments/k1/sa4_h5_clump.py
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from common import style, save, SERIES, INK2, GRID  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa4_nbody import accel, run_block, energies  # noqa: E402

NC = 4
T_FF = np.sqrt(3 * np.pi / 32)


def cell_stats(x):
    idx = np.clip((x * NC).astype(int), 0, NC - 1)
    flat = idx[:, 0] * NC * NC + idx[:, 1] * NC + idx[:, 2]
    c = np.bincount(flat, minlength=NC ** 3).astype(float)
    p = c / c.sum()
    nz = p[p > 0]
    S = -np.sum(nz * np.log(nz)) / np.log(NC ** 3)
    D = c.var() / c.mean()
    top = np.sort(c)[::-1][: int(round(0.1 * NC ** 3))].sum() / c.sum()
    return S, D, top


def run(x, v, m, eps, dt, t_end, gravity, dt_out=0.05):
    x = x.copy(); v = v.copy(); a = np.zeros_like(x)
    if gravity:
        accel(x, m, eps * eps, a)
    K, U = energies(x, v, m, eps, gravity); E0 = K + U
    nout = int(round(t_end / dt_out)); per = int(round(dt_out / dt))
    t = np.zeros(nout + 1); st = np.zeros((nout + 1, 3)); dE = 0.0
    st[0] = cell_stats(x)
    for j in range(1, nout + 1):
        run_block(x, v, m, a, eps * eps, dt, per, gravity, 0.0, 1, 1.0)
        t[j] = j * per * dt; st[j] = cell_stats(x)
        K, U = energies(x, v, m, eps, gravity)
        dE = max(dE, abs(K + U - E0) / abs(E0))
    return t, st, x, v, dE


def main():
    t0 = time.time()
    n, eps, dt, t_end = 256, 0.02, 5e-4, 5.0
    m = np.full(n, 1.0 / n)
    rng0 = np.random.default_rng(123)
    ref = np.array([cell_stats(rng0.random((n, 3))) for _ in range(20000)])
    pm, ps = ref.mean(0), ref.std(0)
    print(f"Poisson reference (N={n}, 64 cells): entropy {pm[0]:.4f} +/- {ps[0]:.4f};  "
          f"sigma^2/mean {pm[1]:.3f} +/- {ps[1]:.3f};  densest-10% mass {pm[2]:.3f} +/- {ps[2]:.3f}")
    print(f"   (finite-N bias of the entropy: Miller-Madow style estimate 1 - (M-1)/(2 N ln M) = "
          f"{1 - 63 / (2 * n * np.log(64)):.4f})")
    res = {"on": [], "off": [], "back": []}
    keep = None
    dE_max = 0.0
    for seed in range(4):
        rng = np.random.default_rng(seed)
        x = rng.random((n, 3))
        v = rng.normal(size=(n, 3)); v -= v.mean(0)
        K, U = energies(x, v, m, eps)
        v *= np.sqrt(0.1 * abs(U) / (2 * K))
        ton, son, xon, von, dEon = run(x, v, m, eps, dt, t_end, True)
        toff, soff, xoff, _, dEoff = run(x, v, m, eps, dt, t_end, False)
        tb, sb, _, _, dEb = run(xon, von, m, eps, dt, t_end, False)
        dE_max = max(dE_max, dEon)
        res["on"].append(son); res["off"].append(soff); res["back"].append(sb)
        print(f"seed {seed}: start S={son[0,0]:.3f} D={son[0,1]:.2f} | gravity ON end S={son[-1,0]:.3f} "
              f"D={son[-1,1]:.1f} top10%={son[-1,2]:.2f} (max |dE/E| {dEon:.1e}) | OFF end S={soff[-1,0]:.3f} "
              f"D={soff[-1,1]:.2f} (|dE/E| {dEoff:.0e}) | OFF from clump: end S={sb[-1,0]:.3f} D={sb[-1,1]:.2f}")
        if seed == 0:
            keep = (x, xon, xoff)
    t = ton / T_FF
    for k in res:
        res[k] = np.array(res[k])
    late = t > 4
    for k, lab in (("on", "gravity ON"), ("off", "gravity OFF"), ("back", "OFF, restarted from clump")):
        r = res[k]
        print(f"{lab:28s} mean over 4 seeds, t > 4 t_ff:  entropy {r[:, late, 0].mean():.3f}  "
              f"sigma^2/mean {r[:, late, 1].mean():.2f}  densest-10% mass {r[:, late, 2].mean():.3f}")
    i_half = np.argmax(res["back"][:, :, 0].mean(0) > pm[0] - 2 * ps[0])
    print(f"restarted gas reaches the Poisson band (entropy > mean - 2 sigma) after {t[i_half]:.2f} t_ff")
    print(f"max |dE/E| over all gravity-ON runs = {dE_max:.1e}; gravity-OFF runs conserve E exactly")
    print(f"wall time {time.time()-t0:.0f} s")

    style()
    fig = plt.figure(figsize=(13, 9))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05])
    x0, xon, xoff = keep
    for j, (xx, title) in enumerate(((x0, "start (both runs): random, nearly even"),
                                     (xoff, f"gravity OFF, t = {t_end/T_FF:.0f} t_ff: still even"),
                                     (xon, f"gravity ON, t = {t_end/T_FF:.0f} t_ff: clumped"))):
        ax = fig.add_subplot(gs[0, j])
        ax.scatter(xx[:, 0], xx[:, 1], s=6, color=SERIES[0] if j < 2 else SERIES[1], lw=0)
        for g in np.linspace(0, 1, NC + 1):
            ax.axvline(g, color=GRID, lw=0.6); ax.axhline(g, color=GRID, lw=0.6)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); ax.grid(False)
        ax.set_xlabel("x"); ax.set_ylabel("y"); ax.set_title(title, fontsize=9.5)
    ax = fig.add_subplot(gs[1, 0:2])
    for k, lab, c in (("off", "gravity OFF (ideal gas, reflecting walls)", SERIES[0]),
                      ("on", "gravity ON", SERIES[1]),
                      ("back", "gravity OFF, restarted from the clumped state", SERIES[2])):
        r = res[k][:, :, 0] * 100
        for rr in r:
            ax.plot(t, rr, color=c, lw=0.5, alpha=0.35)
        ax.plot(t, r.mean(0), color=c, lw=2.0, label=lab + " (mean of 4 seeds)")
    ax.axhspan(100 * (pm[0] - 2 * ps[0]), 100 * (pm[0] + 2 * ps[0]), color=INK2, alpha=0.15,
               label=f"random (Poisson) placement: {100*pm[0]:.1f}% ± 2σ")
    ax.axhline(100, color=INK2, lw=0.8, ls=":")
    ax.set_xlabel("time  [free-fall times, t_ff = 0.54]")
    ax.set_ylabel("spatial evenness  = cell entropy / max   [%]")
    ax.set_title("How evenly spread? 100% = every cell equally full")
    ax.legend(loc="lower left", fontsize=8)
    ax = fig.add_subplot(gs[1, 2])
    for k, lab, c in (("off", "gravity OFF", SERIES[0]), ("on", "gravity ON", SERIES[1]),
                      ("back", "OFF from clump", SERIES[2])):
        ax.plot(t, res[k][:, :, 1].mean(0), color=c, lw=1.8, label=lab)
    ax.axhline(1, color=INK2, lw=0.8, ls="--", label="Poisson = 1")
    ax.set_yscale("log")
    ax.set_xlabel("time  [t_ff]"); ax.set_ylabel("count-in-cells variance / mean")
    ax.set_title("Clumping index (mean of 4 seeds)")
    ax.legend(loc="center right", fontsize=8)
    fig.suptitle(f"H5.3  N = {n}, unit cube, 64 cells, ε = {eps}; gravity clumps, the gas stays even "
                 f"(max |ΔE/E| gravity runs {dE_max:.0e})", fontsize=10, color=INK2)
    save(fig, "k1/sa4_clumping.png")


if __name__ == "__main__":
    main()
