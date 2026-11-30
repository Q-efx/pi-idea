"""K1.sa4 H6 -- the Kac ring (a circle that also equalises) and a numerical check
of Kac's lemma (mean return time = 1/mu(A)) on the Ehrenfest urn.

Kac ring: N sites on a circle, one ball per site (black = +1, white = -1); m of
the N edges are marked. Each step every ball moves one site clockwise and flips
its colour when it crosses a marked edge. The dynamics is deterministic and
reversible. Imbalance Delta(t) = (#black - #white)/N.
  * after N steps every ball is home and has crossed every marker once:
    colour factor (-1)^m  ->  exact return at t = N (m even) or 2N (m odd).
  * Boltzmann-like (Stosszahlansatz) prediction: Delta(t) = (1 - 2 mu)^t, mu = m/N.
  * plateau fluctuation (derived in the scratchpad before running):
    std ~ sqrt((1 + r^2)/(1 - r^2)) / sqrt(N), r = 1 - 2 mu.

Ehrenfest urn (Kac 1947 discusses it): R balls in two urns, each step a random
ball changes urn. Stationary law binomial(R, 1/2) -> Kac: mean return time to k
balls in urn A = 2^R / C(R, k) steps.

Run:  .venv/bin/python experiments/k1/sa4_h6_kacring.py
"""
import sys
import time
from math import comb
from pathlib import Path

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402


def kac_ring(eps, steps):
    """eps[i] = -1 if the edge i -> i+1 is marked. Start all black."""
    eta = np.ones(len(eps), dtype=np.int8)
    eta0 = eta.copy()
    D = np.empty(steps + 1); D[0] = 1.0
    exact = []
    for t in range(1, steps + 1):
        eta = np.roll(eps * eta, 1)
        D[t] = eta.mean()
        if np.array_equal(eta, eta0):
            exact.append(t)
    return D, exact


@njit(cache=True)
def ehrenfest_returns(R, steps, seed, targets):
    np.random.seed(seed)
    k = R  # start with all balls in urn A
    nt = len(targets)
    last = np.full(nt, -1, dtype=np.int64)
    tot = np.zeros(nt); cnt = np.zeros(nt, dtype=np.int64)
    for s in range(steps):
        if np.random.random() < k / R:
            k -= 1
        else:
            k += 1
        for j in range(nt):
            if k == targets[j]:
                if last[j] >= 0:
                    tot[j] += s - last[j]; cnt[j] += 1
                last[j] = s
    return tot, cnt


def main():
    t0 = time.time()
    N, mu = 2000, 0.1
    rng = np.random.default_rng(2026)
    m_even = int(mu * N)                       # 200 markers
    pos = rng.choice(N, m_even + 1, replace=False)
    eps_even = np.ones(N, dtype=np.int8); eps_even[pos[:m_even]] = -1
    eps_odd = eps_even.copy(); eps_odd[pos[m_even]] = -1      # 201 markers
    D_e, ex_e = kac_ring(eps_even, 2 * N)
    D_o, ex_o = kac_ring(eps_odd, 2 * N)
    r = 1 - 2 * mu
    t = np.arange(2 * N + 1)
    plateau = (t > 100) & (t < N - 100)
    pred_std = np.sqrt((1 + r * r) / (1 - r * r) / N)
    print(f"Kac ring N={N}, m={m_even} (even) and {m_even+1} (odd), mu={mu}")
    print(f"   exact returns of the full colour state (even m): t = {ex_e}")
    print(f"   exact returns (odd m): t = {ex_o};  Delta(N) = {D_o[N]:+.0f}, Delta(2N) = {D_o[2*N]:+.0f}")
    print(f"   plateau (100 < t < N-100): mean Delta = {D_e[plateau].mean():+.4f}, std = {D_e[plateau].std():.4f};"
          f"  predicted std {pred_std:.4f}  (1/sqrt(N) = {1/np.sqrt(N):.4f})")
    # ensemble over marker placements (m fixed): mean follows (1-2mu)^t for t << N
    n_ens, t_short = 300, 60
    Dens = np.empty((n_ens, t_short + 1))
    stds = []
    for k in range(n_ens):
        e = np.ones(N, dtype=np.int8); e[rng.choice(N, m_even, replace=False)] = -1
        d, _ = kac_ring(e, N // 2) if k < 20 else kac_ring(e, t_short)
        Dens[k] = d[: t_short + 1]
        if k < 20:
            stds.append(d[100:].std())
    print(f"   ensemble of {n_ens} marker sets: max |<Delta(t)> - (1-2mu)^t| for t <= {t_short} = "
          f"{np.max(np.abs(Dens.mean(0) - r ** np.arange(t_short + 1))):.4f}")
    print(f"   plateau std over 20 marker sets: {np.mean(stds):.4f} +/- {np.std(stds):.4f}")
    for NN in (500, 8000):
        e = np.ones(NN, dtype=np.int8); e[rng.choice(NN, int(mu * NN), replace=False)] = -1
        d, ex = kac_ring(e, NN)
        print(f"   N={NN}: plateau std {d[100:NN-100].std():.4f}, predicted {np.sqrt((1+r*r)/(1-r*r)/NN):.4f};"
              f" exact return at t = {ex}")
    # what Kac's lemma would give if the ring were ergodic over all 2^N colourings
    print(f"   if the ring were ergodic on all 2^N colour states: Kac return time to 'all black' = 2^N = "
          f"10^{N*np.log10(2):.0f} steps; the actual return takes {ex_e[0]} steps (the ring is integrable, not ergodic)")

    # Ehrenfest urn, Kac's lemma check
    R = 20
    targets = np.array([R, 15, 10])
    tot, cnt = ehrenfest_returns(R, 400_000_000, 11, targets)
    print(f"Ehrenfest urn R={R}, 4e8 steps:")
    for k, T, c in zip(targets, tot, cnt):
        mean = T / c
        pred = 2 ** R / comb(R, int(k))
        se = mean / np.sqrt(c)            # return times ~ geometric-like: sd ~ mean
        print(f"   k={k:2d} in urn A: measured mean return time {mean:12.2f} ({c} returns, ~+/-{se:.2g}); "
              f"Kac 1/mu(A) = 2^R/C(R,k) = {pred:12.2f};  ratio {mean/pred:.3f}")
    print(f"wall time {time.time()-t0:.0f} s")

    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.6, 1]})
    ax = axs[0]
    ax.plot(t, D_o, color=SERIES[1], lw=0.7, label=f"{m_even+1} markers (odd): all colours swapped at N, home at 2N")
    ax.plot(t, D_e, color=SERIES[0], lw=0.7, label=f"{m_even} markers (even): exact return at t = N")
    ax.axhspan(-pred_std, pred_std, color=INK2, alpha=0.18, label=f"predicted plateau ±1σ = ±{pred_std:.3f}")
    ax.axvline(N, color=INK2, lw=0.6, ls=":"); ax.axvline(2 * N, color=INK2, lw=0.6, ls=":")
    ax.set_xlabel(f"step  (N = {N} sites, marker density μ = {mu})")
    ax.set_ylabel("colour imbalance  (black − white)/N")
    ax.set_title("Kac ring: equalises fast, then returns exactly")
    ax.set_ylim(-1.08, 1.3)
    ax.legend(loc="upper center", ncol=1, fontsize=7.5)
    ax = axs[1]
    tt = np.arange(t_short + 1)
    ax.plot(tt, D_e[: t_short + 1], color=SERIES[0], lw=1.2, label="one ring (200 markers)")
    ax.plot(tt, Dens.mean(0), color=SERIES[2], lw=2.0, label=f"average over {n_ens} rings")
    ax.plot(tt, r ** tt, color=INK2, lw=1.0, ls="--", label="Boltzmann-type law (1 − 2μ)^t")
    ax.axhspan(-pred_std, pred_std, color=INK2, alpha=0.18)
    ax.set_xlabel("step"); ax.set_ylabel("colour imbalance")
    ax.set_title("Early steps: the 'arrow' is an average")
    ax.legend(loc="upper right")
    fig.suptitle("H6  Kac ring: deterministic, reversible, periodic, and yet it equalises (for a while)",
                 fontsize=10, color=INK2)
    save(fig, "k1/sa4_kac_ring.png")


if __name__ == "__main__":
    main()
