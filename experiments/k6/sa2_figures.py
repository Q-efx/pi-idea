"""K6.sa2 / T3 -- figures for the ring clock.

Run (after sa2_tur_scan.py and sa2_gillespie.py):
  .venv/bin/python experiments/k6/sa2_figures.py          (from the project root; ~5 s)
Writes figures/k6/sa2_tur.png, figures/k6/sa2_trajectories.png, figures/k6/sa2_lap_tails.png.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK, INK2  # noqa: E402

HERE = Path(__file__).resolve().parent
(ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)


def fig_tur():
    R = np.genfromtxt(HERE / "sa2_tur_scan.csv", delimiter=",", names=True)
    G = np.load(HERE / "sa2_gillespie.npz")
    fig, ax = plt.subplots(figsize=(7.2, 5.0))
    x = np.logspace(-2, 2, 400)
    ax.fill_between(x, x / 2, 200, color="#f4f4f4", lw=0, zorder=0)
    ax.text(0.03, 8, "forbidden by the TUR\n(precision > entropy/2)", color=INK2, fontsize=8)
    rng = np.random.default_rng(0)
    sel = rng.choice(len(R), 6000, replace=False)
    ax.scatter(R["Sigma_per_tick"][sel], R["prec_per_tick"][sel], s=3, color="#b8b8b8", lw=0,
               label="random rings, N = 2…50 (6000 of 20000, exact)", zorder=1)
    ax.plot(x, x / 2, color=INK, lw=1.4, ls="--", label="TUR bound: precision = Σ/2", zorder=3)
    ax.plot(x, np.tanh(x / 2), color=SERIES[7], lw=1.4, ls=":", zorder=2,
            label="tanh(Σ/2): one-step ring = floor of all rings found")
    for c, N in zip(SERIES, (2, 10, 50)):
        ax.plot(x, N * np.tanh(x / (2 * N)), color=c, lw=1.8, label=f"uniform ring, N = {N}", zorder=2)
    uni = G["lap_rows_uniform"]
    ax.scatter(G["lap_rows_A"][uni], G["lap_rows_acc"][uni], s=36, marker="o", facecolor="white",
               edgecolor=INK, lw=1.2, zorder=4, label="Gillespie lap accuracy (uniform, N = 3, 10, 10)")
    ax.scatter(G["lap_rows_A"][~uni], G["lap_rows_acc"][~uni], s=40, marker="D", facecolor="white",
               edgecolor=SERIES[6], lw=1.2, zorder=4, label="Gillespie lap accuracy (random, N = 8, 20, 5)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-2, 1e2)
    ax.set_ylim(2e-3, 80)
    ax.set_xlabel("entropy produced per tick, Σ / k_B  (= affinity A per lap)")
    ax.set_ylabel("precision per tick, ⟨n⟩ / Var(n)\n(ticks counted before the spread reaches ±1 tick)")
    ax.set_title("A ring clock: every tick costs entropy, and N caps the precision")
    ax.legend(loc="lower right", fontsize=7.5)
    save(fig, "k6/sa2_tur.png")


def fig_traj():
    G = np.load(HERE / "sa2_gillespie.npz")
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    N = 10
    specs = ((0.0, (31, 32, 33, 34, 35), SERIES[0], "A = 0 (reversible circle): Σ = 0, no forward ticks"),
             (2.0, (41, 42, 43), SERIES[1], "A = 2 k_BT per lap: Σ = 2 k_B per tick"),
             (20.0, (51, 52, 53), SERIES[2], "A = 20 k_BT per lap: Σ = 20 k_B per tick"))
    for A, seeds, c, lab in specs:
        kp = N / (1 + np.exp(-A / N))
        km = N / (1 + np.exp(A / N))
        for j, sd in enumerate(seeds):
            t = G[f"path_A{A:g}_s{sd}_t"]
            n = G[f"path_A{A:g}_s{sd}_n"]
            ax.step(t, n, where="post", color=c, lw=0.9, alpha=0.85, label=lab if j == 0 else None)
        tt = np.linspace(0, 60, 2)
        ax.plot(tt, (kp - km) / N * tt, color=c, lw=1.4, ls="--")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlim(0, 60)
    ax.set_xlabel("time (N = 10 states, k₊ + k₋ = 10 jumps per unit; a fully driven lap takes ≈ 1 unit)")
    ax.set_ylabel("net winding n(t)  (ticks = completed laps)")
    ax.set_title("Only a driven ring ticks forward (dashed: mean ⟨n⟩ = J t)")
    ax.legend(loc="upper left", fontsize=8)
    save(fig, "k6/sa2_trajectories.png")


def fig_tails():
    G = np.load(HERE / "sa2_gillespie.npz")
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    s = np.logspace(-1, 5, 300)
    for laps, c, lab in ((G["a0_laps"], SERIES[0], "A = 0: tail ∝ s^(−1/2), mean lap time = ∞"),
                         (G["a4_laps"], SERIES[1],
                          f"A = 4 k_BT: mean lap {10 / (10 * np.tanh(0.2)):.2f}, accuracy {10 * np.tanh(0.2):.2f}")):
        lv = np.where(np.isfinite(laps), laps, np.inf)
        surv = np.array([np.mean(lv > x) for x in s])
        ax.plot(s, np.where(surv > 0, surv, np.nan), color=c, lw=1.8, label=lab)
    ref = 0.2497 * np.sqrt(1e2 / s)
    m = s > 10
    ax.plot(s[m], ref[m], color=INK2, lw=1.0, ls=":", label="s^(−1/2) reference")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(3e-5, 1.2)
    ax.set_xlabel("time s (same units as the trajectory figure; N = 10)")
    ax.set_ylabel("P(first lap takes longer than s)")
    ax.set_title("Waiting for the first tick: reversible vs driven ring (20000 runs each)")
    ax.legend(loc="lower left", fontsize=8)
    save(fig, "k6/sa2_lap_tails.png")


if __name__ == "__main__":
    style()
    fig_tur()
    fig_traj()
    fig_tails()
