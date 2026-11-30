"""K6.sa2 / T3 -- thermodynamic uncertainty relation over many random ring clocks.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_tur_scan.py
(from the project root; ~1.5 min).  Writes experiments/k6/sa2_tur_scan.csv.
Optional part:  ... sa2_tur_scan.py floor   (~1-2 min): adversarial minimisation, floor tanh(A/2).

For each ring: N uniform in 2..50, affinity A log-uniform in [0.01, 100] (k_B T per lap),
log10 rates uniform in [-d, d] with d uniform in [0, 3] decades, then rescaled to affinity A.
A quarter of the rings are "bottleneck" rings: one forward/backward rate pair is slowed by
10^2..10^4, to probe the Poisson-like corner.
Quantities (all dimensionless):
  prec  = J/V             precision per tick  (= lim <n>/Var n)
  Sigma = A               entropy per tick in k_B (checked against the Schnakenberg rate)
  tur   = prec/(Sigma/2)  TUR ratio; the TUR says tur <= 1
  unif  = prec/(N tanh(A/2N))  ratio to the uniform ring with the same N and A
Primary method: the lap (first-passage) recursion in log space, lap_stats_stable(), which has
only positive terms and stays exact at any disorder.  By the renewal theorem it equals the
long-time J/V of the tilted generator; this is checked (a) in float64 on well-conditioned rings
and (b) in 80-200 digit mpmath on the 40 most disordered rings.  Entropy per tick = A exactly
(single cycle); the Schnakenberg rate is checked in float64 where p is well conditioned.
Part 2: finite-time TUR S(t) <= sigma t/2 from the stationary start (exact block expm).
Part 3: adversarial optimisation of prec over all rates at fixed (N, A).
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sa2_ring import (long_time_stats, random_ring, entropy_rate, lap_stats_stable,  # noqa: E402
                      long_time_stats_mp, precision_uniform, finite_time_moments, affinity,
                      finite_time_var_stationary)

OUT = Path(__file__).resolve().parent / "sa2_tur_scan.csv"


def well_conditioned(kp, km, p):
    """float64 generator results are trusted only if min p > 1e-6 and cond(p 1^T - L0) < 1e6."""
    from sa2_ring import generator
    if p.min() <= 1e-6:
        return False
    L0 = generator(kp, km)[0]
    return np.linalg.cond(np.outer(p, np.ones(len(p))) - L0) < 1e6


def sample_ring(rng):
    N = int(rng.integers(2, 51))
    A = float(10 ** rng.uniform(-2, 2))
    d = float(rng.uniform(0, 3))
    kp, km = random_ring(N, A, rng, decades=d)
    kind = 0
    if rng.random() < 0.25:
        j = int(rng.integers(N))
        slow = 10 ** rng.uniform(2, 4)
        kp[j] /= slow
        km[(j + 1) % N] /= slow     # slow the whole edge j <-> j+1: affinity unchanged
        kind = 1
    return N, A, d, kind, kp, km


def main():
    t0 = time.time()
    rng = np.random.default_rng(6203)
    M = 20000   # rings
    rows = []
    rings = []
    for _ in range(M):
        N, A, d, kind, kp, km = sample_ring(rng)
        _, _, prec = lap_stats_stable(kp, km)
        # float64 generator check, meaningful only where the stationary state is well conditioned
        with np.errstate(all="ignore"):
            J, V, p = long_time_stats(kp, km)
            gen_ok = well_conditioned(kp, km, p) and np.isfinite(J) and np.isfinite(V)
            genchk = (J / V) / prec - 1 if gen_ok else np.nan
            sigchk = entropy_rate(kp, km, p) / (J * A) - 1 if gen_ok else np.nan
        rows.append((N, A, d, kind, prec, A, prec / (A / 2), prec / precision_uniform(N, A),
                     genchk, sigchk, affinity(kp, km) / A - 1))
        rings.append((kp, km))
    R = np.array(rows)
    hdr = ("N,A,decades,bottleneck,prec_per_tick,Sigma_per_tick,tur_ratio,ratio_to_uniform,"
           "gen_check,sigma_check,aff_check")
    np.savetxt(OUT, R, delimiter=",", header=hdr, comments="", fmt="%.10g")
    tur = R[:, 6]
    print(f"[1] {M} random rings (N=2..50, A=0.01..100, 0-3 decades disorder, 25% bottlenecks)")
    ok = np.isfinite(R[:, 8])
    print(f"    float64 generator check on {ok.sum()} well-conditioned rings: max|J/V / lap accuracy - 1| ="
          f" {np.nanmax(np.abs(R[:, 8])):.1e}; max|sigma/(J A) - 1| = {np.nanmax(np.abs(R[:, 9])):.1e};"
          f" max|affinity err| = {np.max(np.abs(R[:, 10])):.1e}")
    gdev = np.where(ok, np.abs(R[:, 8]), 0.0)
    print(f"    (float64 agrees to < 1e-8 on {np.sum(gdev[ok] < 1e-8)} of {ok.sum()}; the rest are small-A"
          f" rings where J is a small difference of large fluxes -> cancellation)")
    hard = np.unique(np.concatenate([np.argsort(R[:, 2] * np.sqrt(R[:, 0]))[-40:],
                                     np.argsort(gdev)[-10:]]))
    dev = 0.0
    for i in hard:
        kp, km = rings[i]
        Jm, Vm = long_time_stats_mp(kp, km, dps=200)
        dev = max(dev, abs(float(Jm / Vm) / R[i, 4] - 1))
    print(f"    mpmath (200 digits) tilted-generator check on the 40 most disordered rings"
          f" + the 10 worst float64 cases:"
          f" max rel. dev. {dev:.1e}")
    print(f"    TUR ratio  prec/(Sigma/2): min {tur.min():.4f}, max {tur.max():.10f},"
          f" violations (>1+1e-9): {(tur > 1 + 1e-9).sum()}")
    i = np.argmin(tur)
    print(f"    min-ratio ring: N={R[i,0]:.0f} A={R[i,1]:.2f} decades={R[i,2]:.2f}"
          f" bottleneck={R[i,3]:.0f} prec={R[i,4]:.3f}")
    print(f"    ratio to uniform ring (same N, A): max {R[:, 7].max():.10f}"
          f" (>1+1e-9: {(R[:, 7] > 1 + 1e-9).sum()}), min {R[:, 7].min():.4f}")
    print(f"    max precision per tick / N: {np.max(R[:, 4] / R[:, 0]):.4f}")
    print("    saturation: fraction of rings with TUR ratio > 0.99, binned by A:")
    for lo, hi in ((0.01, 0.1), (0.1, 1), (1, 10), (10, 100)):
        m = (R[:, 1] >= lo) & (R[:, 1] < hi)
        print(f"      A in [{lo:>5}, {hi:>4}): n={m.sum():5d}  frac>0.99 = {np.mean(tur[m] > 0.99):.3f}"
              f"  median ratio {np.median(tur[m]):.4f}  min {tur[m].min():.4f}")
    # linear-response gap: 1 - ratio vs A^2 for small A
    m = R[:, 1] < 0.1
    c = (1 - tur[m]) / R[m, 1] ** 2
    print(f"    small A (<0.1): (1-ratio)/A^2 ranges {c.min():.3e} .. {c.max():.3e};"
          f" uniform-ring value 1/(12 N^2) ranges {1/(12*50**2):.3e} .. {1/48:.3e}")

    print("\n[2] finite-time TUR from the stationary start: S(t) / (sigma t / 2), 300 rings")
    worst = 0.0
    nchk = 0
    lt_dev = 0.0
    xdev = 0.0
    wdet = None
    nring = 0
    while nring < 300:
        N = int(rng.integers(2, 21))
        A = float(10 ** rng.uniform(-2, 2))
        kp, km = random_ring(N, A, rng, decades=float(rng.uniform(0, 1)))
        J, V, p = long_time_stats(kp, km)
        if not well_conditioned(kp, km, p):
            continue
        nring += 1
        sig = entropy_rate(kp, km, p)
        for tt in (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0):
            t = tt / J      # in units of the mean lap time
            m1, var = finite_time_var_stationary(kp, km, t)
            S = m1**2 / var
            r = S / (sig * t / 2)
            if r > worst:
                worst, wdet = r, (N, A, tt)
            nchk += 1
            if tt <= 10.0 and A > 0.1:   # cross-check against the block-Toeplitz expm (accurate there)
                m1b, varb = finite_time_moments(kp, km, t)
                xdev = max(xdev, abs(varb / var - 1))
        lt_dev = max(lt_dev, abs((S / (J * t)) / lap_stats_stable(kp, km)[2] - 1))
    print(f"    {nchk} (ring, t) pairs (N=2..20, <=1 decade, well conditioned), t = 0.01..1000 mean lap times:"
          f" max S(t)/(sigma t/2) = {worst:.9f} at (N, A, t/lap) = {wdet}")
    print(f"    closed form vs block expm (t <= 10 laps, A > 0.1): max rel. dev. of Var = {xdev:.1e}")
    print(f"    consistency: at t = 1000 laps, (S/<n>) / lap accuracy - 1 is at most {lt_dev:.1e}"
          f" (finite-t correction O(1/t))")

    print("\n[3] adversarial search: maximise precision per tick over all 2N log-rates at fixed (N, A)")
    print("    (Nelder-Mead, 4 random starts, log-rates clipped to [-12, 12]; optimum re-checked in mpmath)")
    for N in (2, 3, 5, 8):
        for A in (0.5, 5.0, 50.0):
            best = 0.0
            for start in range(4):
                x0 = rng.normal(0, 1.5, 2 * N)

                def rates(x):
                    lkp, lkm = np.clip(x[:N], -12, 12), np.clip(x[N:], -12, 12)
                    sh = (A - np.sum(lkp - lkm)) / N
                    return np.exp(lkp + sh / 2), np.exp(lkm - sh / 2)

                def negprec(x):
                    return -lap_stats_stable(*rates(x))[2]    # cancellation-free objective

                res = minimize(negprec, x0, method="Nelder-Mead",
                               options=dict(maxiter=4000 * N, xatol=1e-9, fatol=1e-12))
                if -res.fun > best:
                    best, xbest = -res.fun, res.x
            Jm, Vm = long_time_stats_mp(*rates(xbest), dps=60)     # independent re-check of the optimum
            assert abs(float(Jm / Vm) / best - 1) < 1e-9
            u = precision_uniform(N, A)
            print(f"    N={N} A={A:5.1f}: best found {best:.8f}, uniform N tanh(A/2N) = {u:.8f},"
                  f" ratio {best / u:.8f}, TUR A/2 = {A / 2:.3f}")
    print(f"\nruntime {time.time() - t0:.1f} s")


def floor_search():
    """Adversarial MINIMISATION of the precision per tick at fixed (N, A): is tanh(A/2) the floor?"""
    t0 = time.time()
    rng = np.random.default_rng(3)
    print("[4] adversarial minimisation of precision per tick (Nelder-Mead, 4 starts, log-rates in [-12, 12])")
    for N in (2, 3, 5, 8):
        for A in (0.5, 3.0, 10.0, 40.0):
            best = np.inf
            for _ in range(4):
                def rates(x):
                    lkp, lkm = np.clip(x[:N], -12, 12), np.clip(x[N:], -12, 12)
                    sh = (A - np.sum(lkp - lkm)) / N
                    return np.exp(lkp + sh / 2), np.exp(lkm - sh / 2)
                r = minimize(lambda x: lap_stats_stable(*rates(x))[2], rng.normal(0, 2, 2 * N),
                             method="Nelder-Mead", options=dict(maxiter=3000 * N, xatol=1e-9, fatol=1e-13))
                best = min(best, r.fun)
            print(f"    N={N} A={A:5.1f}: min found {best:.12f}, tanh(A/2) = {np.tanh(A / 2):.12f},"
                  f" ratio {best / np.tanh(A / 2):.12f}")
    print(f"runtime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "floor":
        floor_search()
    else:
        main()
