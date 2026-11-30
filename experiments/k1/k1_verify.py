"""K1 lead: independent re-verification of the subagents' headline numbers.

Written from scratch: no code is imported from the sa*_ scripts or from fput.py,
so agreement is a real cross-check, not the same code run twice.

  A  H1  odd-harmonic weight A_odd of the energy split (scipy DOP853 / exact piecewise solution)
  B  H4  virial shares <K>/E by quadrature (J/2T), pendulum at 90 deg
  C  H2  linear chain: frozen mode shares, time-averaged site shares, xi of the average
  D  H3  FPUT: historic recurrence (own leapfrog), thermal snapshot xi vs Dirichlet(1)
  E  --  energy shell of N harmonic modes = share simplex x phase circles (Monte Carlo)
  F  H5  negative heat capacity of a small self-gravitating cluster (own numpy N-body)
  G  H6  Kac ring exact return; log10 of the recurrence time of 1 m^3 of air

Run from the project root (about 1-2 min, single thread):
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k1/k1_verify.py
"""
import time

import numpy as np
from numba import njit
from scipy.integrate import quad, solve_ivp
from scipy.special import ellipe, ellipk

RNG = np.random.default_rng(20261130)
ROWS = []


def check(label, ref, mine, tol, rel=False):
    err = abs(mine - ref) / (abs(ref) if rel else 1.0)
    ok = err <= tol
    ROWS.append((label, ref, mine, ok))
    print(f"  {'PASS' if ok else 'FAIL'}  {label:58s} ref {ref:<12.6g} mine {mine:<12.6g}")
    return ok


# ---------------------------------------------------------------- A: H1
def a_odd_from_samples(s):
    c = np.fft.rfft(s - s.mean()) / len(s)
    p = np.abs(c[1:]) ** 2
    n = np.arange(1, len(p) + 1)
    return p[n % 2 == 1].sum() / p.sum()


def split_of_smooth_well(V, dV, E, xL, M=4096):
    """Start at the left turning point, integrate one period, sample s=K/E uniformly in t."""
    f = lambda t, y: [y[1], -dV(y[0])]
    sol = solve_ivp(f, [0, 1e3], [xL, 0.0], method="DOP853", rtol=1e-12, atol=1e-13,
                    events=lambda t, y: y[1], dense_output=True)
    tz = sol.t_events[0]
    tz = tz[tz > 1e-9]
    T = tz[1]                  # zeros of p: T/2 (right turning point), T (back at x_L)
    t = np.linspace(0, T, M, endpoint=False)
    x, p = sol.sol(t)
    return 0.5 * p**2 / E, T


def part_A():
    print("A  H1: odd-harmonic weight of the energy split")
    from scipy.optimize import brentq
    E = 0.5
    wells = {
        "harmonic": (lambda x: 0.5 * x**2, lambda x: x),
        "quartic": (lambda x: 0.25 * x**4, lambda x: x**3),
        "Morse": (lambda x: (1 - np.exp(-x))**2, lambda x: 2 * (1 - np.exp(-x)) * np.exp(-x)),
        "Toda": (lambda x: np.exp(x) - 1 - x, lambda x: np.exp(x) - 1),
    }
    res = {}
    for name, (V, dV) in wells.items():
        xL = brentq(lambda x: V(x) - E, -20, 0)
        s, T = split_of_smooth_well(V, dV, E, xL)
        res[name] = a_odd_from_samples(s)
    # piecewise harmonic k1=1 (x<0), k2=4 (x>0): exact solution
    w1, w2, M = 1.0, 2.0, 1 << 14
    T = np.pi / w2 + np.pi / w1
    t = np.linspace(0, T, M, endpoint=False)
    s = np.where(t < np.pi / w2, np.cos(w2 * t)**2, np.cos(w1 * (t - np.pi / w2))**2)
    res["piecewise"] = a_odd_from_samples(s)
    check("A_odd harmonic (symmetric -> 0)", 0.0, res["harmonic"], 1e-12)
    check("A_odd quartic (symmetric -> 0)", 0.0, res["quartic"], 1e-12)
    check("A_odd Morse, E=0.5   (sa1: 0.729)", 0.729, res["Morse"], 2e-3)
    check("A_odd Toda,  E=0.5   (sa1: 0.194)", 0.194, res["Toda"], 2e-3)
    check("A_odd piecewise k=1|4 (sa1: 0.252426)", 0.252426, res["piecewise"], 1e-5)


# ---------------------------------------------------------------- B: H4
def mean_K_share(V, E, xL, xR):
    v = lambda x: np.sqrt(max(2 * (E - V(x)), 0.0))
    J2 = quad(v, xL, xR, limit=400)[0]                         # = J/2
    T2 = quad(lambda x: 1 / v(x), xL, xR, limit=400)[0]        # = T/2 (integrable singularities)
    return J2 / (2 * T2) / E


def part_B():
    print("B  H4: virial shares by quadrature  <K> = J/(2T)")
    for n in (1, 2, 4, 6):
        sh = mean_K_share(lambda x: abs(x)**n, 1.0, -1.0, 1.0)
        check(f"<K>/E for U=|x|^{n}  (virial n/(n+2))", n / (n + 2), sh, 1e-6)
    th0 = np.pi / 2
    E = 1 - np.cos(th0)
    sh = mean_K_share(lambda x: 1 - np.cos(x), E, -th0, th0)
    k2 = np.sin(th0 / 2)**2
    formula = (ellipe(k2) / ellipk(k2) - (1 - k2)) / k2
    agm = np.pi / 2 / ellipk(0.5)                                # AGM(1, sqrt2)/sqrt2 ... see below
    agm_1_sqrt2 = np.sqrt(2) * agm
    check("pendulum 90 deg <K>/E, quadrature vs (E/K-(1-k^2))/k^2", formula, sh, 1e-9)
    check("pendulum 90 deg <K>/E = AGM(1,sqrt2)^2/pi (sa1)", 0.456946581044, agm_1_sqrt2**2 / np.pi, 1e-11)


# ---------------------------------------------------------------- C: H2
def chain_matrices(N, w0, kap):
    K = np.diag(np.full(N, w0**2 + 2 * kap)) - kap * (np.eye(N, k=1) + np.eye(N, k=-1))
    return K


def site_energies(x, p, w0, kap):
    """Site energy: kinetic + on-site + half of each internal spring + the whole wall spring."""
    N = x.shape[-1]
    E = 0.5 * p**2 + 0.5 * w0**2 * x**2
    d = np.diff(x, axis=-1)
    half = 0.25 * kap * d**2
    E[..., :-1] += half
    E[..., 1:] += half
    E[..., 0] += 0.5 * kap * x[..., 0]**2
    E[..., -1] += 0.5 * kap * x[..., -1]**2
    return E


def part_C():
    print("C  H2: linear chain (own eigen-solution)")
    for N, ref_weak, ref_k01 in ((3, 0.9837, 0.9857), (8, 0.9828, 0.9837), (32, 0.9939, 0.9942)):
        w0, kap = 1.0, 0.1
        K = chain_matrices(N, w0, kap)
        w2, U = np.linalg.eigh(K)
        w = np.sqrt(w2)
        x0 = np.zeros(N); x0[0] = 1.0
        Q0 = U.T @ x0
        t = RNG.uniform(0, 1e6, 40000)
        Q = Q0[None, :] * np.cos(np.outer(t, w))
        P = -Q0[None, :] * w * np.sin(np.outer(t, w))
        x, p = Q @ U.T, P @ U.T
        Es = site_energies(x, p, w0, kap)
        H = Es.sum(1)
        Em = 0.5 * (P**2 + w2 * Q**2)
        frozen = np.max(np.abs(Em - Em[0]) / H[0])
        s_avg = (Es / H[:, None]).mean(0)
        xi = np.exp(-(s_avg * np.log(s_avg)).sum()) / N
        # weak-coupling closed form 1.5/(N+1) at ends, 1/(N+1) elsewhere
        sw = np.full(N, 1 / (N + 1)); sw[0] = sw[-1] = 1.5 / (N + 1)
        if N == 2:
            sw = np.array([0.5, 0.5])
        xi_w = np.exp(-(sw * np.log(sw)).sum()) / N
        print(f"     N={N:2d}: mode-share drift {frozen:.1e}, sum of site shares-1 {abs(H/H[0]-1).max():.1e}")
        check(f"N={N} weak-limit xi of time-avg (P3)", ref_weak, xi_w, 1e-4)
        check(f"N={N} kappa=0.1 xi of time-avg (sa2), MC time avg", ref_k01, xi, 1.5e-3)


# ---------------------------------------------------------------- D: H3 FPUT
@njit(cache=True)
def fput_force(q, alpha, beta):
    N = q.shape[0]
    f = np.empty(N)
    for j in range(N):
        left = q[j] - (q[j - 1] if j > 0 else 0.0)
        right = (q[j + 1] if j < N - 1 else 0.0) - q[j]
        f[j] = (right + alpha * right**2 + beta * right**3) - (left + alpha * left**2 + beta * left**3)
    return f


@njit(cache=True)
def leapfrog_mode_energies(q, p, alpha, beta, dt, nsteps, every, S, w):
    nout = nsteps // every
    out = np.empty((nout, q.shape[0]))
    f = fput_force(q, alpha, beta)
    for i in range(nout):
        for _ in range(every):
            p += 0.5 * dt * f
            q += dt * p
            f = fput_force(q, alpha, beta)
            p += 0.5 * dt * f
        Q = S @ q
        P = S @ p
        out[i] = 0.5 * (P**2 + (w * Q)**2)
    return out


def fput_H(q, p, alpha, beta):
    r = np.diff(np.concatenate(([0.0], q, [0.0])))
    return 0.5 * (p**2).sum() + (r**2 / 2 + alpha * r**3 / 3 + beta * r**4 / 4).sum()


def part_D():
    print("D  H3: FPUT with an independent leapfrog")
    N = 32
    j = np.arange(1, N + 1)
    k = np.arange(1, N + 1)
    S = np.sqrt(2 / (N + 1)) * np.sin(np.outer(k, j) * np.pi / (N + 1))
    w = 2 * np.sin(k * np.pi / (2 * (N + 1)))
    T1 = 2 * np.pi / w[0]
    # historic run
    q = np.sin(j * np.pi / (N + 1)).astype(float)
    p = np.zeros(N)
    dt, every = 0.05, 20
    H0 = fput_H(q, p, 0.25, 0.0)
    nsteps = int(170 * T1 / dt) // every * every
    Ek = leapfrog_mode_energies(q, p, 0.25, 0.0, dt, nsteps, every, S, w)
    e1 = Ek[:, 0] / Ek.sum(1)
    t = (np.arange(len(e1)) + 1) * dt * every / T1
    win = (t > 100) & (t < 170)
    i = np.argmax(np.where(win, e1, 0))
    print(f"     energy {H0:.4f}, eps {H0/N:.2e}, rel. energy error {abs(fput_H(q, p, 0.25, 0)/H0-1):.1e}")
    check("historic FPU: closest return of mode-1 share (sa3 0.9810)", 0.9810, e1[i], 2e-3)
    check("historic FPU: recurrence time / T1 (sa3 153.4)", 153.4, t[i], 1.0)
    # thermalised beta-FPUT, eps = 0.1: instantaneous xi
    rng = np.random.default_rng(3)
    Eps = 0.1 * N
    Qa = np.zeros(N); Qa[0] = np.sqrt(2 * Eps) / w[0]
    Qa += 1e-4 * rng.standard_normal(N) / w
    q = S.T @ Qa
    p = np.zeros(N)
    from scipy.optimize import brentq
    scale = brentq(lambda s: fput_H(s * q, p, 0.0, 1.0) - Eps, 1e-3, 10.0)   # exact total energy eps*N
    q = scale * q
    H0 = fput_H(q, p, 0.0, 1.0)
    dt = 0.02
    # NB: the low modes exchange energy slowly; a short window (8e4) biases xi low by ~0.008.
    _ = leapfrog_mode_energies(q, p, 0.0, 1.0, dt, int(1e5 / dt), int(1e5 / dt), S, w)   # burn-in
    Ek = leapfrog_mode_energies(q, p, 0.0, 1.0, dt, 8000 * 10000, 10000, S, w)          # 8000 snapshots, 200 apart
    e = Ek / Ek.sum(1, keepdims=True)
    xi = np.exp(-(e * np.log(e)).sum(1)) / N
    pr = 1 / (e**2).sum(1) / N
    blocks = xi.reshape(40, -1).mean(1)
    print(f"     beta-FPUT eps=0.1: rel. energy error {abs(fput_H(q, p, 0, 1)/H0-1):.1e}, "
          f"snapshot xi {xi.mean():.4f} +- {blocks.std(ddof=1)/np.sqrt(40):.4f}")
    E_ = RNG.exponential(size=(200000, N))
    ed = E_ / E_.sum(1, keepdims=True)
    xi_d = (np.exp(-(ed * np.log(ed)).sum(1)) / N).mean()
    check("Dirichlet(1) E[xi], N=32 (P4: 0.669)", 0.6682, xi_d, 1.5e-3)
    check("thermal beta-FPUT snapshot xi vs Dirichlet (sa3 0.6681)", xi_d, xi.mean(), 4e-3)
    check("thermal beta-FPUT PR/N vs Dirichlet 0.5274 (sa3 0.5275)", 0.5274, pr.mean(), 4e-3)
    tavg = Ek.mean(0) / Ek.mean(0).sum()
    check("time-averaged shares -> xi ~ 1 (equipartition)", 1.0, np.exp(-(tavg * np.log(tavg)).sum()) / N, 1e-2)


# ---------------------------------------------------------------- E: shell geometry
def part_E():
    print("E  energy shell of N harmonic modes: shares uniform on the simplex, phases uniform")
    for N in (2, 3, 32):
        z = RNG.standard_normal((200000, N)) + 1j * RNG.standard_normal((200000, N))
        z /= np.linalg.norm(z, axis=1, keepdims=True)          # uniform on S^(2N-1)
        e = np.abs(z)**2
        # marginal of one share on the uniform simplex is Beta(1, N-1): mean 1/N, P(e1 > 1/2) = 2^-(N-1)
        check(f"N={N}: P(e1>1/2) on the shell vs simplex 2^-(N-1)", 0.5**(N - 1), (e[:, 0] > 0.5).mean(), 4e-3)
        if N == 2:
            # Archimedes-type: e1 uniform on [0,1] -> variance 1/12
            check("N=2: Var(e1) = 1/12 (uniform share)", 1 / 12, e[:, 0].var(), 1e-3)
        ph = np.angle(z[:, 0])
        check(f"N={N}: phase uniform on the circle, <cos phase> = 0", 0.0, np.cos(ph).mean(), 1e-2)
    # one harmonic mode: area of {p^2/2 + w^2 q^2/2 <= E} is 2 pi E / w = E * T
    w, E = 2.7, 1.3
    area = np.pi * np.sqrt(2 * E) * np.sqrt(2 * E) / w
    check("area of one mode's energy ellipse = E*T", E * 2 * np.pi / w, area, 1e-12)


# ---------------------------------------------------------------- F: H5
@njit(cache=True)
def nbody_acc(x, m, eps2):
    n = x.shape[0]
    a = np.zeros_like(x)
    U = 0.0
    W = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = x[j, 0] - x[i, 0]; dy = x[j, 1] - x[i, 1]; dz = x[j, 2] - x[i, 2]
            r2 = dx * dx + dy * dy + dz * dz + eps2
            inv = 1.0 / np.sqrt(r2)
            inv3 = inv * inv * inv
            a[i, 0] += m[j] * dx * inv3; a[i, 1] += m[j] * dy * inv3; a[i, 2] += m[j] * dz * inv3
            a[j, 0] -= m[i] * dx * inv3; a[j, 1] -= m[i] * dy * inv3; a[j, 2] -= m[i] * dz * inv3
            U -= m[i] * m[j] * inv
            W -= m[i] * m[j] * (r2 - eps2) * inv3          # Clausius virial sum_i m_i x_i . a_i
    return a, U, W


@njit(cache=True)
def nbody_drag_run(x, v, m, eps2, dt, gamma, nout, every):
    rec = np.empty((nout, 4))
    a, U, W = nbody_acc(x, m, eps2)
    damp = np.exp(-gamma * dt)
    for k in range(nout):
        for _ in range(every):
            v += 0.5 * dt * a
            v *= damp
            x += dt * v
            a, U, W = nbody_acc(x, m, eps2)
            v += 0.5 * dt * a
        K = 0.5 * np.sum(m * np.sum(v * v, axis=1))
        rec[k, 0] = K; rec[k, 1] = K + U; rec[k, 2] = U; rec[k, 3] = W
    return rec


def part_F():
    print("F  H5: negative heat capacity, own numba N-body (N=256, eps=0.01, Plummer, weak drag)")
    N, eps, gamma, dt, t_end = 256, 0.01, 0.005, 0.001, 110.0
    rng = np.random.default_rng(11)
    a = 3 * np.pi / 16                                    # Henon units: G = M = 1, E = -1/4
    m = np.full(N, 1.0 / N)
    r = a / np.sqrt(rng.uniform(0, 1, N)**(-2 / 3) - 1)
    r = np.minimum(r, 10 * a)
    def iso(n):
        u = rng.standard_normal((n, 3)); return u / np.linalg.norm(u, axis=1, keepdims=True)
    pos = r[:, None] * iso(N)
    q = np.empty(N)
    for i in range(N):                                    # speeds: rejection from q^2 (1-q^2)^(7/2)
        while True:
            x1, x2 = rng.uniform(0, 1), rng.uniform(0, 0.1)
            if x2 < x1**2 * (1 - x1**2)**3.5:
                q[i] = x1; break
    vel = (q * np.sqrt(2) * (r**2 + a**2)**(-0.25))[:, None] * iso(N)
    pos -= pos.mean(0); vel -= vel.mean(0)
    every = 500                                           # record every 0.5 time units
    rec = nbody_drag_run(pos, vel, m, eps**2, dt, gamma, int(t_end / (dt * every)), every)
    K, E, U, W = rec.T
    h = len(K) // 2
    s_all = np.polyfit(E, K, 1)[0]
    s_half = np.polyfit(E[:h], K[:h], 1)[0]
    qW = 2 * K / np.abs(W)
    print(f"     E {E[0]:.3f} -> {E[-1]:.3f}, K {K[0]:.3f} -> {K[-1]:.3f}, 2K/|W| = {qW.mean():.3f} +- {qW.std():.3f},"
          f" U/W end {U[-1]/W[-1]:.3f}")
    check("dK/dE first half (sa4 -0.984; virial -1)", -0.98, s_half, 0.1)
    check("dK/dE whole run (sa4 -0.918; softening lowers it)", -0.92, s_all, 0.1)
    check("virial equilibrium kept: mean 2K/|W| (sa4 1.000)", 1.0, qW.mean(), 0.03)


# ---------------------------------------------------------------- G: H6
def part_G():
    print("G  H6: Kac ring and 1 m^3 of air")
    rng = np.random.default_rng(5)
    for n_mark_parity in (0, 1):
        N = 2000
        marks = rng.uniform(size=N) < 0.1
        if (marks.sum() % 2) != n_mark_parity:
            marks[np.flatnonzero(~marks)[0] if n_mark_parity else np.flatnonzero(marks)[0]] ^= True
        col0 = rng.integers(0, 2, N) * 2 - 1
        col = col0.copy()
        back = None
        for tstep in range(1, 2 * N + 1):
            col = np.roll(col * np.where(marks, -1, 1), 1)
            if back is None and np.array_equal(col, col0):
                back = tstep
        expect = N if marks.sum() % 2 == 0 else 2 * N
        check(f"Kac ring N=2000, {marks.sum()} markers: first exact return", expect, back, 0)
    # air: n = p V / (k T); S from CODATA standard entropies + T, p and mixing corrections
    kB, R = 1.380649e-23, 8.314462618
    T, p = 293.15, 101325.0
    n = p / (kB * T)
    mol = n / 6.02214076e23
    x = {"N2": 0.7808, "O2": 0.2095, "Ar": 0.0093}            # dry air, mole fractions (rounded)
    S0 = {"N2": 191.609, "O2": 205.152, "Ar": 154.846}         # J/(K mol), 298.15 K, 1 bar (CODATA key values)
    cp = {"N2": 29.12, "O2": 29.38, "Ar": 20.79}               # J/(K mol), approx.
    Sm = sum(x[g] * (S0[g] - cp[g] * np.log(298.15 / T) - R * np.log(p / 1e5) - R * np.log(x[g])) for g in x)
    S = Sm * mol
    log10tau = S / kB / np.log(10)
    check("entropy of 1 m^3 air incl. mixing [J/K] (sa4 8236)", 8236, S, 10)
    check("log10(recurrence time) / 1e26 (sa4 2.6)", 2.6, log10tau / 1e26, 0.05)


def main():
    t0 = time.time()
    for part in (part_A, part_B, part_C, part_D, part_E, part_F, part_G):
        part()
    n_ok = sum(r[3] for r in ROWS)
    print(f"\nK1 independent re-verification: {n_ok}/{len(ROWS)} PASS  ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
