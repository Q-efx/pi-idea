"""K6.sa2 / T3 -- exact counting statistics of an N-state ring clock.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/k6/sa2_ring.py
(from the project root; ~5 s).

Model
-----
Continuous-time Markov jump process on states 0..N-1 arranged on a ring.
  kp[i] : rate i -> i+1 (forward),   km[i] : rate i -> i-1 (backward), indices mod N.
Affinity per lap (units of k_B T):  A = sum_i ln(kp[i]/km[i])   (forward cycle / backward cycle).
Tick counter: the net winding n(t) = X(t)/N, X = (# forward jumps) - (# backward jumps),
i.e. n is measured in laps ("ticks").  An integer counter (net crossings of the edge 0->1)
has the same long-time statistics; both are provided.

Exact long-time statistics come from the tilted generator
  L(s) = L0 + (e^{s/N}-1) K+ + (e^{-s/N}-1) K-,
whose largest eigenvalue lambda(s) is the scaled cumulant generating function of n:
  J = lambda'(0)   (laps per unit time),  V = lambda''(0)  (variance rate, laps^2 per time).
Precision per tick  = <n>/Var(n) -> J/V ;   entropy per tick = A k_B (exact, any ring).
Finite-time moments from an arbitrary initial distribution come from a block-Toeplitz
matrix exponential (exact Taylor coefficients of exp(L(s) t) up to s^2).
Lap (first-passage) statistics: tau_i = time from first reaching lifted site i to first
reaching i+1; laps tau = sum_{i=0}^{N-1} tau_i with independent tau_i (skip-free walk +
strong Markov property).  Periodic linear recursions give their exact mean and variance.
"""
import numpy as np
from scipy.linalg import expm


# ----------------------------------------------------------------------------- rings
def uniform_ring(N, A, rate_sum=1.0):
    """Uniform ring with kp/km = e^{A/N} and kp+km = rate_sum at every state."""
    a = A / N
    kp = rate_sum / (1.0 + np.exp(-a))
    km = rate_sum / (1.0 + np.exp(a))
    return np.full(N, kp), np.full(N, km)


def random_ring(N, A, rng, decades=2.0):
    """Random log-uniform rates (spread `decades` decades), rescaled so that the affinity is A.

    The free part of the rate ratios is drawn at random, then a constant is added to every
    ln(kp/km) so that sum ln(kp/km) = A exactly (local detailed balance for one cycle)."""
    lkp = rng.uniform(-decades, decades, N) * np.log(10)
    lkm = rng.uniform(-decades, decades, N) * np.log(10)
    shift = (A - np.sum(lkp - lkm)) / N
    lkp += shift / 2
    lkm -= shift / 2
    return np.exp(lkp), np.exp(lkm)


def affinity(kp, km):
    return float(np.sum(np.log(kp) - np.log(km)))


# ----------------------------------------------------------------------------- generators
def _jump_matrices(kp, km):
    """Kp[j,i] = rate i->j for forward jumps, Km likewise for backward jumps (column convention)."""
    N = len(kp)
    Kp = np.zeros((N, N))
    Km = np.zeros((N, N))
    for i in range(N):
        Kp[(i + 1) % N, i] += kp[i]
        Km[(i - 1) % N, i] += km[i]
    return Kp, Km


def generator(kp, km):
    Kp, Km = _jump_matrices(kp, km)
    L0 = Kp + Km
    L0 -= np.diag(L0.sum(axis=0))
    return L0, Kp, Km


def stationary(L0):
    N = L0.shape[0]
    M = np.vstack([L0, np.ones((1, N))])
    b = np.zeros(N + 1)
    b[-1] = 1.0
    p, *_ = np.linalg.lstsq(M, b, rcond=None)
    return p


def tilt_terms(kp, km, counter="winding"):
    """Return L0, L1, L2 with L(s) = L0 + s L1 + s^2/2 L2 + O(s^3).

    counter='winding': n = X/N (every jump counts +-1/N lap)
    counter='edge'   : n = net crossings of the edge between state 0 and state 1."""
    L0, Kp, Km = generator(kp, km)
    N = len(kp)
    if counter == "winding":
        L1 = (Kp - Km) / N
        L2 = (Kp + Km) / N**2
    elif counter == "edge":
        Ep = np.zeros((N, N))
        Em = np.zeros((N, N))
        Ep[1 % N, 0] = kp[0]          # forward jump 0 -> 1 across the marked edge
        Em[0, 1 % N] = km[1 % N]      # backward jump 1 -> 0 across the same edge
        L1 = Ep - Em
        L2 = Ep + Em
    else:
        raise ValueError(counter)
    return L0, L1, L2


def long_time_stats(kp, km, counter="winding"):
    """Exact J = lambda'(0) and V = lambda''(0) by Rayleigh-Schroedinger perturbation theory."""
    L0, L1, L2 = tilt_terms(kp, km, counter)
    N = L0.shape[0]
    p = stationary(L0)
    one = np.ones(N)
    J = one @ L1 @ p
    b = (J * np.eye(N) - L1) @ p            # L0 r1 = (J - L1) p,  1.r1 = 0
    Z = np.linalg.inv(np.outer(p, one) - L0)
    r1 = -Z @ b
    V = one @ L2 @ p + 2.0 * one @ L1 @ r1
    return J, V, p


def tilted_lambda(kp, km, s, counter="winding"):
    """Largest real eigenvalue of the tilted generator (for finite-difference checks)."""
    L0, Kp, Km = generator(kp, km)
    N = len(kp)
    if counter == "winding":
        Ls = L0 + (np.exp(s / N) - 1) * Kp + (np.exp(-s / N) - 1) * Km
    else:
        L0_, L1, L2 = tilt_terms(kp, km, "edge")
        Ep, Em = (L2 + L1) / 2, (L2 - L1) / 2
        Ls = L0 + (np.exp(s) - 1) * Ep + (np.exp(-s) - 1) * Em
    return np.max(np.linalg.eigvals(Ls).real)


def entropy_rate(kp, km, p):
    """Schnakenberg entropy production rate (units k_B per time), summed over the N edges."""
    N = len(kp)
    sig = 0.0
    for i in range(N):
        j = (i + 1) % N
        f = kp[i] * p[i]
        b = km[j] * p[j]
        sig += (f - b) * np.log(f / b)
    return sig


def finite_time_moments(kp, km, t, p0=None, counter="winding"):
    """Exact <n(t)> and Var n(t) from initial distribution p0 (default: stationary)."""
    L0, L1, L2 = tilt_terms(kp, km, counter)
    N = L0.shape[0]
    if p0 is None:
        p0 = stationary(L0)
    Z0 = np.zeros((N, N))
    M = np.block([[L0, L1, L2 / 2], [Z0, L0, L1], [Z0, Z0, L0]])
    E = expm(M * t)
    C1 = E[:N, N:2 * N]
    C2 = E[:N, 2 * N:]
    one = np.ones(N)
    m1 = one @ C1 @ p0
    m2 = 2.0 * one @ C2 @ p0
    return m1, m2 - m1**2


def finite_time_var_stationary(kp, km, t, counter="winding"):
    """Exact Var n(t) from the stationary start, in a form that stays accurate at large t:
      <n(t)> = J t,   Var n(t) = V t + 2 1.L1 (Q#)^2 (e^{L0 t} - I) b,   b = (L1 - J) p,
    with Q# the group inverse of L0 (Q# b = -Z b for 1.b = 0)."""
    L0, L1, L2 = tilt_terms(kp, km, counter)
    N = L0.shape[0]
    J, V, p = long_time_stats(kp, km, counter)
    one = np.ones(N)
    Z = np.linalg.inv(np.outer(p, one) - L0)
    b = (L1 - J * np.eye(N)) @ p
    w = expm(L0 * t) @ b - b
    w = -Z @ (-Z @ w)            # (Q#)^2 w   (1.w = 0 is preserved)
    return J * t, V * t + 2.0 * one @ L1 @ w


def lap_moments(kp, km):
    """Exact mean and variance of the lap time (first passage from lifted site 0 to site N).

    T_i = E tau_i,  S_i = E tau_i^2 satisfy the periodic recursions (r_i = kp_i + km_i)
      kp_i T_i = 1 + km_i T_{i-1}
      kp_i S_i = 2/r_i + km_i [ 2 (T_{i-1}+T_i)/r_i + S_{i-1} + 2 T_{i-1} T_i ]
    (finite only for A > 0)."""
    N = len(kp)
    Mx = np.zeros((N, N))
    for i in range(N):
        Mx[i, i] = kp[i]
        Mx[i, (i - 1) % N] -= km[i]
    T = np.linalg.solve(Mx, np.ones(N))
    r = kp + km
    rhs = np.array([2.0 / r[i] + km[i] * (2 * (T[i - 1] + T[i]) / r[i] + 2 * T[i - 1] * T[i])
                    for i in range(N)])
    S = np.linalg.solve(Mx, rhs)
    Var = S - T**2
    return T.sum(), Var.sum()


def _cyclic_positive_solve_log(lkp, lrho, lb, A):
    """Solve kp_i x_i - km_i x_{i-1} = b_i (b_i > 0, A > 0) on a ring, in log space.

    x_i = [sum_{m=0}^{N-1} (prod_{j<m} rho_{i-j}) b_{i-m}/kp_{i-m}] / (1 - e^{-A}),
    rho = km/kp.  Every term is positive, so there is no cancellation at any rate disorder."""
    from scipy.special import logsumexp
    N = len(lkp)
    idx = (np.arange(N)[:, None] - np.arange(N)[None, :]) % N     # row i: i, i-1, ..., i-N+1
    lprod = np.zeros((N, N))
    lprod[:, 1:] = np.cumsum(lrho[idx][:, :-1], axis=1)
    lx = -np.log(-np.expm1(-A)) + logsumexp(lprod + lb[idx] - lkp[idx], axis=1)
    return lx


def lap_stats_stable(kp, km):
    """Exact lap-time mean and variance, and the precision per tick, without cancellation.

    Mean recursion:     kp_i T_i - km_i T_{i-1} = 1
    Variance recursion: kp_i v_i - km_i v_{i-1} = 1/r_i + (kp_i km_i / r_i) (T_{i-1} + T_i)^2
    (law of total variance for tau_i = W + B (tau'_{i-1} + tau''_i); W ~ Exp(r_i), B ~ Bernoulli(km_i/r_i)).
    Returns (log <tau>, log Var tau, precision per tick = <tau>^2 / Var tau)."""
    from scipy.special import logsumexp
    lkp, lkm = np.log(kp), np.log(km)
    A = float(np.sum(lkp - lkm))
    lrho = lkm - lkp
    lT = _cyclic_positive_solve_log(lkp, lrho, np.zeros(len(kp)), A)
    lr = np.logaddexp(lkp, lkm)
    lTsum = np.logaddexp(np.roll(lT, 1), lT)               # log(T_{i-1} + T_i)
    lb = np.logaddexp(-lr, lkp + lkm - lr + 2 * lTsum)
    lv = _cyclic_positive_solve_log(lkp, lrho, lb, A)
    lmean, lvar = logsumexp(lT), logsumexp(lv)
    return lmean, lvar, float(np.exp(2 * lmean - lvar))


def long_time_stats_mp(kp, km, dps=80):
    """Tilted-generator perturbation theory in mpmath (independent high-precision check)."""
    import mpmath as mp
    mp.mp.dps = dps
    N = len(kp)
    kp = [mp.mpf(float(x)) for x in kp]
    km = [mp.mpf(float(x)) for x in km]
    L0 = mp.zeros(N, N)
    L1 = mp.zeros(N, N)
    L2 = mp.zeros(N, N)
    for i in range(N):
        f, b = (i + 1) % N, (i - 1) % N
        L0[f, i] += kp[i]
        L0[b, i] += km[i]
        L0[i, i] -= kp[i] + km[i]
        L1[f, i] += kp[i] / N
        L1[b, i] -= km[i] / N
        L2[f, i] += kp[i] / N**2
        L2[b, i] += km[i] / N**2
    M = mp.zeros(N + 1, N)
    for i in range(N):
        for j in range(N):
            M[i, j] = L0[i, j]
        M[N, i] = 1
    rhs = mp.zeros(N + 1, 1)
    rhs[N] = 1
    p = mp.lu_solve(M.T * M, M.T * rhs)
    one = mp.ones(1, N)
    J = (one * L1 * p)[0]
    Pm = p * one
    Z = mp.inverse(Pm - L0)
    b = J * p - L1 * p
    r1 = -(Z * b)
    V = (one * L2 * p)[0] + 2 * (one * L1 * r1)[0]
    return J, V


def precision_uniform(N, A):
    return N * np.tanh(A / (2.0 * N))


# ----------------------------------------------------------------------------- self-test
def main():
    rng = np.random.default_rng(20261130)
    print("K6.sa2 ring clock: exact checks")
    print("\n[1] uniform ring: generator vs closed form N tanh(A/2N); entropy per tick vs A")
    worst = 0.0
    for N in (2, 3, 5, 10, 50):
        for A in (0.01, 0.1, 1.0, 10.0, 100.0):
            kp, km = uniform_ring(N, A)
            J, V, p = long_time_stats(kp, km)
            prec = J / V
            th = precision_uniform(N, A)
            sig = entropy_rate(kp, km, p)
            worst = max(worst, abs(prec / th - 1), abs(sig / J / A - 1))
    print(f"    max rel. deviation over 25 (N, A) pairs: {worst:.2e}")

    print("\n[2] random rings: SCGF perturbation theory vs finite-difference eigenvalue,")
    print("    winding counter vs edge counter, lap moments vs J/V, sigma/J vs A")
    rows = []
    for trial in range(12):
        N = int(rng.integers(2, 13))
        A = float(10 ** rng.uniform(-1, 2))
        kp, km = random_ring(N, A, rng, decades=1.5)
        J, V, p = long_time_stats(kp, km)
        Je, Ve, _ = long_time_stats(kp, km, "edge")
        h = 1e-3
        lp, l0, lm = (tilted_lambda(kp, km, x) for x in (h, 0.0, -h))
        Jfd = (lp - lm) / (2 * h)
        Vfd = (lp - 2 * l0 + lm) / h**2
        mt, vt = lap_moments(kp, km)
        sig = entropy_rate(kp, km, p)
        rows.append((N, A, J / V, Jfd / Vfd, Je / Ve, mt**2 / vt, 1 / mt / J, sig / J / A))
    print("    N      A     J/V(PT)   J/V(FD)   edge      lap mu^2/var  1/(<tau> J)  sigma/(J A)")
    for r in rows:
        print("   %2d %7.3f  %9.5f %9.5f %9.5f %9.5f    %9.6f   %9.6f" % r)

    print("\n[3] finite-time moments (block expm) vs long-time rates, stationary start")
    kp, km = random_ring(6, 5.0, rng, decades=1.0)
    J, V, p = long_time_stats(kp, km)
    for t in (0.1, 1.0, 10.0, 100.0):
        m, v = finite_time_moments(kp, km, t)
        print(f"    t={t:7.1f}: <n>/(Jt) = {m / (J * t):.10f}   Var/(Vt) = {v / (V * t):.6f}")

    print("\n[4] uniform ring, finite t: Skellam exactness (Var = (k+ + k-) t / N^2 for all t)")
    kp, km = uniform_ring(7, 3.0)
    for t in (0.01, 1.0, 50.0):
        m, v = finite_time_moments(kp, km, t)
        print(f"    t={t:6.2f}: <n>={m:.8e} (exact {(kp[0] - km[0]) * t / 7:.8e}),"
              f" Var={v:.8e} (exact {(kp[0] + km[0]) * t / 49:.8e})")

    print("\n[5] A -> infinity limit: precision -> (sum 1/k)^2 / sum 1/k^2 <= N")
    for N in (3, 10):
        kfw = np.exp(rng.uniform(-1, 1, N) * np.log(10))
        kbw = 1e-12 * np.ones(N)
        J, V, p = long_time_stats(kfw, kbw)
        cs = np.sum(1 / kfw) ** 2 / np.sum(1 / kfw**2)
        print(f"    N={N}: J/V = {J / V:.8f}, Cauchy-Schwarz formula = {cs:.8f}, cap N = {N}")


if __name__ == "__main__":
    main()
