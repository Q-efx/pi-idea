"""K6.sa2 / T3 -- Gillespie simulations of ring clocks, checked against the exact results.

Run:  OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_gillespie.py
(from the project root; ~1 min incl. numba compilation).  Writes experiments/k6/sa2_gillespie.npz
(used by sa2_figures.py).

Checks (predictions P-a, P-d in the scratchpad entry [K6.sa2] 14:50):
  1. finite-time precision S(t) = <n>^2/Var n vs the exact value (uniform ring: Skellam, any t;
     random ring: stationary start (closed form) and fixed start in state 0 (block expm));
  2. lap accuracy <tau>^2/Var tau of the first-passage laps vs the exact recursion, and vs the
     long-time precision per tick;
  3. the reversible ring (A = 0): <n(t)> = 0, Var n = t/N (rate_sum = N), lap times heavy-tailed
     (P(tau > s) ~ s^{-1/2}), so the sample mean of the lap time never settles.
Time unit: kp + km = N at every state of the uniform ring (N jumps per unit time).
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sa2_ring import (uniform_ring, random_ring, finite_time_moments,  # noqa: E402
                      finite_time_var_stationary, lap_stats_stable, long_time_stats, stationary,
                      generator, precision_uniform)

OUT = Path(__file__).resolve().parent / "sa2_gillespie.npz"


@njit(cache=True)
def sim_counts(kp, km, tgrid, ntraj, p0cum, seed):
    """Net forward-jump count X at the grid times, for ntraj runs; start drawn from p0."""
    np.random.seed(seed)
    N = kp.shape[0]
    nt = tgrid.shape[0]
    X = np.zeros((ntraj, nt), dtype=np.int64)
    for r in range(ntraj):
        u = np.random.random()
        s = 0
        while p0cum[s] < u:
            s += 1
        t = 0.0
        x = 0
        g = 0
        while g < nt:
            rate = kp[s] + km[s]
            t += -np.log(np.random.random()) / rate
            while g < nt and tgrid[g] < t:
                X[r, g] = x
                g += 1
            if np.random.random() * rate < kp[s]:
                x += 1
                s = (s + 1) % N
            else:
                x -= 1
                s = (s - 1) % N
    return X


@njit(cache=True)
def sim_laps(kp, km, nlaps, ntraj, tmax, seed):
    """First-passage lap times: lap k ends when the lifted position first reaches k*N.

    Start in state 0 at lifted position 0.  Returns the lap durations (NaN if not reached by tmax)."""
    np.random.seed(seed)
    N = kp.shape[0]
    out = np.full((ntraj, nlaps), np.nan)
    for r in range(ntraj):
        s = 0
        x = 0
        t = 0.0
        tlast = 0.0
        k = 0
        while k < nlaps and t < tmax:
            rate = kp[s] + km[s]
            t += -np.log(np.random.random()) / rate
            if np.random.random() * rate < kp[s]:
                x += 1
                s = (s + 1) % N
                if x == (k + 1) * N:          # a new winding record: one more lap
                    out[r, k] = t - tlast
                    tlast = t
                    k += 1
            else:
                x -= 1
                s = (s - 1) % N
    return out


@njit(cache=True)
def sim_path(kp, km, tmax, seed):
    """One full trajectory (jump times and net count) up to tmax, start in state 0."""
    np.random.seed(seed)
    N = kp.shape[0]
    cap = 4000000
    ts = np.empty(cap)
    xs = np.empty(cap, dtype=np.int64)
    s, x, t, n = 0, 0, 0.0, 0
    ts[0] = 0.0
    xs[0] = 0
    n = 1
    while t < tmax and n < cap:
        rate = kp[s] + km[s]
        t += -np.log(np.random.random()) / rate
        if np.random.random() * rate < kp[s]:
            x += 1
            s = (s + 1) % N
        else:
            x -= 1
            s = (s - 1) % N
        ts[n] = t
        xs[n] = x
        n += 1
    return ts[:n], xs[:n]


def zscore_S(Ssim, Sth, M):
    """Approximate z-score of a sample precision S = mean^2/var (delta method, Gaussian approx.):
    rel. s.e.^2 = 4/(M S) (from the mean) + 2/M (from the variance)."""
    return (Ssim / Sth - 1) / np.sqrt((4.0 / Sth + 2.0) / M)


def main():
    t0 = time.time()
    res = {}
    M = 20000
    print("[1] finite-time precision S(t) = <n>^2/Var n: Gillespie vs exact  (M = %d runs)" % M)
    # uniform ring
    N, A = 10, 4.0
    kp, km = uniform_ring(N, A, rate_sum=N)
    tg = np.array([0.1, 0.3, 1, 3, 10, 30, 100.0])
    X = sim_counts(kp, km, tg, M, np.cumsum(np.full(N, 1.0 / N)), 1)
    n = X / N
    Ssim = n.mean(0) ** 2 / n.var(0)
    Sth = (kp[0] - km[0]) ** 2 * tg / (kp[0] + km[0])
    print(f"    uniform N={N}, A={A}: max |z| = {np.max(np.abs(zscore_S(Ssim, Sth, M))):.2f};"
          f" S(t)/t sim at t=100: {Ssim[-1] / tg[-1]:.4f}, exact {Sth[-1] / tg[-1]:.4f}")
    res.update(u_t=tg, u_Ssim=Ssim, u_Sth=Sth)
    # random ring, stationary start and fixed start
    rng = np.random.default_rng(11)
    N, A = 8, 6.0
    kp, km = random_ring(N, A, rng, decades=0.8)
    J, V, p = long_time_stats(kp, km)
    lap = 1 / J
    tg = lap * np.array([0.1, 0.3, 1, 3, 10, 30, 100.0])
    for label, p0 in (("stationary", p), ("state 0", np.eye(N)[0])):
        X = sim_counts(kp, km, tg, M, np.cumsum(p0), 2)
        n = X / N
        Ssim = n.mean(0) ** 2 / n.var(0)
        if label == "stationary":
            Sth = np.array([m**2 / v for m, v in (finite_time_var_stationary(kp, km, t) for t in tg)])
        else:
            Sth = np.array([m**2 / v for m, v in (finite_time_moments(kp, km, t, p0) for t in tg)])
        print(f"    random N={N}, A={A}, start {label:10s}: max |z| = "
              f"{np.max(np.abs(zscore_S(Ssim, Sth, M))):.2f};  S(t)/(J t) at 100 laps: sim"
              f" {Ssim[-1] / (J * tg[-1]):.4f}, exact {Sth[-1] / (J * tg[-1]):.4f},"
              f" long-time J/V {J / V:.4f}")
        res.update({f"r_{label[:4]}_t": tg / lap, f"r_{label[:4]}_Ssim": Ssim, f"r_{label[:4]}_Sth": Sth})
    res.update(r_prec=J / V, r_N=N, r_A=A)

    print("\n[2] lap (first-passage) accuracy <tau>^2/Var tau vs exact, and vs precision per tick")
    rows = []
    for (N, A, kind, seed) in ((10, 4.0, "uniform", 3), (10, 40.0, "uniform", 4), (3, 1.0, "uniform", 5),
                               (8, 6.0, "random", 11), (20, 10.0, "random", 12), (5, 50.0, "random", 13)):
        if kind == "uniform":
            kp, km = uniform_ring(N, A, rate_sum=N)
        else:
            kp, km = random_ring(N, A, np.random.default_rng(seed), decades=1.0)
        laps = sim_laps(kp, km, 20, 4000, 1e12, seed).ravel()
        acc = laps.mean() ** 2 / laps.var()
        lm, lv, prec = lap_stats_stable(kp, km)
        se = acc * np.sqrt(2.0 / laps.size) * 1.5   # rough (heavier tails than Gaussian)
        rows.append((kind, N, A, acc, prec, precision_uniform(N, A), (acc - prec) / se))
        print(f"    {kind:7s} N={N:2d} A={A:5.1f}: sim lap accuracy {acc:7.4f}   exact {prec:7.4f}"
              f"   uniform bound N tanh(A/2N) {precision_uniform(N, A):7.4f}   (z ~ {rows[-1][-1]:+.1f})")
    res.update(lap_rows_N=np.array([r[1] for r in rows]), lap_rows_A=np.array([r[2] for r in rows]),
               lap_rows_acc=np.array([r[3] for r in rows]), lap_rows_exact=np.array([r[4] for r in rows]),
               lap_rows_uniform=np.array([r[0] == "uniform" for r in rows]))
    # successive laps are independent (renewal): lag-1 correlation of lap times
    kp, km = random_ring(8, 6.0, np.random.default_rng(11), decades=0.8)
    L = sim_laps(kp, km, 40, 2000, 1e12, 21)
    c = np.corrcoef(L[:, :-1].ravel(), L[:, 1:].ravel())[0, 1]
    print(f"    renewal check (random N=8): lag-1 correlation of successive lap times = {c:+.4f}"
          f" (s.e. ~ {1 / np.sqrt(L[:, :-1].size):.4f})")

    print("\n[3] the reversible circle, A = 0 (uniform N = 10, kp = km = 5)")
    N = 10
    kp, km = uniform_ring(N, 0.0, rate_sum=N)
    tg = np.array([1, 10, 100, 1000.0])
    X = sim_counts(kp, km, tg, M, np.cumsum(np.full(N, 1.0 / N)), 7)
    n = X / N
    for j, t in enumerate(tg):
        print(f"    t={t:6.0f}: <n> = {n[:, j].mean():+.4f} +- {n[:, j].std() / np.sqrt(M):.4f},"
              f"  Var n = {n[:, j].var():8.3f} (exact t/N = {t / N:8.3f})")
    laps = sim_laps(kp, km, 1, 20000, 1e5, 8)[:, 0]
    fin = laps[np.isfinite(laps)]
    print(f"    first lap (first passage to winding +1), 20000 runs capped at t = 1e5:")
    print(f"      reached: {fin.size / laps.size:.4f}; median {np.median(fin):.1f};"
          f" mean of the reached ones {fin.mean():.0f}, max {fin.max():.3g}")
    for cap in (1e1, 1e2, 1e3, 1e4, 1e5):
        f = laps[laps <= cap]
        print(f"      tail: P(tau > {cap:7.0e}) = {np.mean(~(laps <= cap)):.4f}"
              f"   (s^-1/2 law from the 1e2 value: {np.mean(~(laps <= 1e2)) * np.sqrt(1e2 / cap):.4f});"
              f"  sample mean of laps <= cap: {f.mean():9.1f}")
    res.update(a0_laps=laps)
    # comparison lap times at A = 4 for the same ring size and rate_sum
    kp4, km4 = uniform_ring(N, 4.0, rate_sum=N)
    res.update(a4_laps=sim_laps(kp4, km4, 1, 20000, 1e5, 9)[:, 0])

    print("\n[4] sample trajectories for the figure (uniform N = 10, rate_sum = 10)")
    for A, seeds in ((0.0, (31, 32, 33, 34, 35)), (2.0, (41, 42, 43)), (20.0, (51, 52, 53))):
        kp, km = uniform_ring(N, A, rate_sum=N)
        for sd in seeds:
            ts, xs = sim_path(kp, km, 60.0, sd)
            res[f"path_A{A:g}_s{sd}_t"] = ts
            res[f"path_A{A:g}_s{sd}_n"] = xs / N
        print(f"    A={A:5.1f}: drift {(kp[0] - km[0]) / N:.4f} laps/time, precision/tick"
              f" {precision_uniform(N, A):.3f}, entropy/tick {A} k_B")
    np.savez_compressed(OUT, **res)
    print(f"\n  data -> {OUT}\nruntime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
