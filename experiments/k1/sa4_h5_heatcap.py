"""K1.sa4 H5.2 -- negative heat capacity of a self-gravitating cluster.

Start: virialised Plummer sphere (Henon units G = M = 1, E = -1/4, crossing time
t_cr = 2 sqrt 2), N = 256, softening eps. Energy is removed slowly by a weak
linear drag a = -gamma v (dE/dt = -2 gamma K), with 1/(2 gamma) >> t_cr.
Measured: kinetic energy K versus total energy E. Prediction P5: dK/dE = -1.

Control: the SAME particles (same positions and velocities) without gravity, in
a reflecting sphere (an ideal gas), cooled by the same drag: E = K, dK/dE = +1.

The drag run is not conservative, but the energy removed by the drag is
book-kept exactly, so  E(t) + E_removed(t) - E(0)  measures the integrator error.

Run:  .venv/bin/python experiments/k1/sa4_h5_heatcap.py
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa4_nbody import accel, run_block, energies, virial_W, plummer, lagrangian_radii, density_centre  # noqa: E402


def cool(x, v, m, eps, gamma, dt, t_end, gravity, wall, L, dt_out=0.5):
    x = x.copy(); v = v.copy()
    a = np.zeros_like(x)
    if gravity:
        accel(x, m, eps * eps, a)
    K, U = energies(x, v, m, eps, gravity); E0 = K + U
    nout = int(round(t_end / dt_out)); per = int(round(dt_out / dt))
    out = {k: np.zeros(nout + 1) for k in ("t", "K", "U", "E", "ledger", "QW", "r50")}
    removed = 0.0

    def rec(j, t):
        K, U = energies(x, v, m, eps, gravity)
        out["t"][j] = t; out["K"][j] = K; out["U"][j] = U; out["E"][j] = K + U
        out["ledger"][j] = abs(K + U + removed - E0) / abs(E0)
        if gravity:
            out["QW"][j] = 2 * K / abs(virial_W(x, m, eps * eps))
            out["r50"][j] = lagrangian_radii(x, m, density_centre(x, m, nmin=len(m) // 4))[1]
    rec(0, 0.0)
    for j in range(1, nout + 1):
        removed += run_block(x, v, m, a, eps * eps, dt, per, gravity, gamma, wall, L)
        rec(j, j * per * dt)
    return out


def slope(E, K):
    p = np.polyfit(E, K, 1)
    return p[0]


def smooth(y, w=10):
    k = np.ones(w) / w
    return np.convolve(y, k, mode="valid")


def run_cluster(n, eps, gamma, dt, t_end, seed=7):
    rng = np.random.default_rng(seed)
    x, v = plummer(n, rng)
    m = np.full(n, 1.0 / n)
    # exact virial start for the softened system: rescale v so that 2K = |W|
    K, U = energies(x, v, m, eps)
    W = virial_W(x, m, eps * eps)
    v *= np.sqrt(abs(W) / (2 * K))
    g = cool(x, v, m, eps, gamma, dt, t_end, True, 0, 1.0)
    print(f"N={n} eps={eps} gamma={gamma} dt={dt}: cooling time 1/(2 gamma) = {1/(2*gamma):.0f} "
          f"= {1/(2*gamma)/(2*np.sqrt(2)):.0f} initial crossing times, t_end = {t_end}")
    print(f"   gravity: E {g['E'][0]:.4f} -> {g['E'][-1]:.4f};  K {g['K'][0]:.4f} -> {g['K'][-1]:.4f};"
          f"  r50 {g['r50'][0]:.3f} -> {g['r50'][-1]:.3f}")
    print(f"   integrator ledger error max |E + E_removed - E0|/|E0| = {g['ledger'].max():.2e}")
    s_all = slope(g["E"], g["K"])
    h = len(g["E"]) // 2
    s1, s2 = slope(g["E"][:h], g["K"][:h]), slope(g["E"][h:], g["K"][h:])
    print(f"   dK/dE (linear fit, whole run) = {s_all:+.3f};  first half {s1:+.3f};  second half {s2:+.3f}")
    print(f"   2K/|W| mean = {g['QW'].mean():.3f} +/- {g['QW'].std():.3f} (virial equilibrium throughout)")
    Ks, Es = smooth(g["K"]), smooth(g["E"])
    print(f"   chord dK/dE between 5-unit averages at start and end = {(Ks[-1]-Ks[0])/(Es[-1]-Es[0]):+.3f}")
    UW = g["U"] / (-2 * g["K"] / g["QW"])
    Kpred = -g["E"] / (2 * UW - 1)        # 2K = |W| exactly, with the measured U/W
    print(f"   softened-virial expectation K = -E/(2U/W - 1): fit slope {slope(g['E'], Kpred):+.3f} "
          f"(first half {slope(g['E'][:h], Kpred[:h]):+.3f}, second half {slope(g['E'][h:], Kpred[h:]):+.3f})")
    print(f"   heat capacity C = dE/dT with (3/2)N k T = K:  C/(N k) = 1.5 / (dK/dE) = {1.5/s_all:+.2f}")
    # with 2K = -W exactly:  K/E = -W/(2U - W)  -> -1 when U = W (no softening)
    print(f"   U/W at start {g['U'][0]/(-2*g['K'][0]/g['QW'][0]):.3f}, at end "
          f"{g['U'][-1]/(-2*g['K'][-1]/g['QW'][-1]):.3f}  (=1 without softening)")
    return x, v, m, g, s_all


def main():
    t0 = time.time()
    n, gamma, t_end = 256, 0.005, 110.0
    t_cr = 2 * np.sqrt(2)
    _ = run_cluster(n, 0.005, gamma, 5e-4, t_end)            # softening check (printed only)
    x, v, m, g, s_all = run_cluster(n, 0.01, gamma, 1e-3, t_end)
    eps = 0.01
    R = 6.0
    inside = np.sqrt(np.sum(x * x, axis=1)) < R
    gas = cool(x, v, m, eps, gamma, 1e-3, t_end, False, 2, R)
    print(f"ideal gas (no gravity, reflecting sphere R={R}, {inside.sum()}/{n} start inside): "
          f"E {gas['E'][0]:.4f} -> {gas['E'][-1]:.4f}; dK/dE = {slope(gas['E'], gas['K']):+.3f};"
          f"  ledger error {gas['ledger'].max():.1e}")
    print(f"wall time {time.time()-t0:.0f} s")

    style()
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    ax = axs[0]
    ax.plot(g["E"], g["K"], color=SERIES[0], lw=0.6, alpha=0.35)
    ax.plot(smooth(g["E"]), smooth(g["K"]), color=SERIES[0], lw=2.0,
            label=f"self-gravitating cluster: dK/dE = {s_all:+.2f}  (thick: 5-unit average)")
    ax.plot(gas["E"], gas["K"], color=SERIES[1], lw=1.8, label=f"same particles, no gravity (gas in a box): dK/dE = {slope(gas['E'], gas['K']):+.2f}")
    Eg = np.linspace(g["E"].min(), g["E"].max(), 2)
    ax.plot(Eg, -Eg, color=INK2, lw=0.8, ls=":", label="K = −E  (virial theorem, slope −1)")
    for d, c in ((g, SERIES[0]), (gas, SERIES[1])):
        ax.annotate("", xy=(d["E"][-1], d["K"][-1]), xytext=(d["E"][-3], d["K"][-3]),
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=1.5))
        ax.plot(d["E"][0], d["K"][0], "o", color=c, ms=5)
    ax.annotate("cluster start", (g["E"][0], g["K"][0]), xytext=(8, -14), textcoords="offset points",
                color=INK2, fontsize=8)
    ax.annotate("gas start (same velocities,\nno potential energy)", (gas["E"][0], gas["K"][0]), xytext=(-120, 30),
                textcoords="offset points", color=INK2, fontsize=8)
    ax.set_ylim(0, 0.98)
    ax.set_xlabel("total energy E   (energy is removed → moves left)")
    ax.set_ylabel("kinetic energy K  ( = 'temperature' × 3N/2 )")
    ax.set_title("Remove energy: the gas cools, the star cluster heats up")
    ax.legend(loc="upper right", fontsize=7.5)
    ax = axs[1]
    tt = g["t"] / t_cr
    ax.plot(tt, g["QW"], color=SERIES[2], lw=1.0, label="2K/|W|  (virial ratio, = 1 in equilibrium)")
    ax.plot(tt, g["r50"] / g["r50"][0], color=SERIES[0], lw=1.4, label="half-mass radius / initial")
    ax.plot(smooth(tt), smooth(g["K"]) / g["K"][0], color=SERIES[3], lw=1.8, label="kinetic energy / initial (5-unit average)")
    ax.plot(smooth(tt), smooth(g["E"]) / g["E"][0], color=SERIES[6], lw=1.4, ls="--", label="|E| / |E(0)|  (energy removed → |E| grows)")
    ax.set_xlabel("time  [initial crossing times]"); ax.set_ylabel("ratio")
    ax.set_title("While cooling: stays virialised, shrinks, gets hotter")
    ax.set_ylim(0, 4.2)
    ax.legend(loc="upper left")
    fig.suptitle(f"H5.2  N = {n}, ε = {eps}, drag γ = {gamma} (cooling time {1/(2*gamma)/t_cr:.0f} t_cr); "
                 f"ledger error {g['ledger'].max():.0e}", fontsize=10, color=INK2)
    save(fig, "k1/sa4_heat_capacity.png")


if __name__ == "__main__":
    main()
