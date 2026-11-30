"""Fixed-end Fermi-Pasta-Ulam-Tsingou (FPUT) chain: fast symplectic integrator + mode-energy tools.

H = sum_j p_j^2/2 + sum_{j=0}^{N} [ r^2/2 + alpha r^3/3 + beta r^4/4 ],  r = q_{j+1} - q_j,
q_0 = q_{N+1} = 0 (N moving particles, N+1 springs).

Normal modes  Q_k = sqrt(2/(N+1)) sum_j q_j sin(j k pi/(N+1)),  omega_k = 2 sin(k pi/(2(N+1))),
harmonic mode energies  E_k = (P_k^2 + omega_k^2 Q_k^2)/2.

Integrator: 4th-order Yoshida (triple-jump) composition of the leapfrog (drift-kick-drift),
explicit and symplectic; 3 force evaluations per step.

Scaling (exact): alpha-FPUT at (alpha, eps) == alpha=1 at alpha^2*eps;
                 beta-FPUT  at (beta, eps)  == beta=1  at beta*eps     (rescale q).

Public API
----------
run_fput(N, alpha, beta, energy, mode=1, t_max=2e4, dt=0.1, n_samples=2000, seed=0, noise=0.0,
         amp=None, state0=None, full=False)
    -> (t, Ek, rel_err)                     t: (n_samples,), Ek: (n_samples, N), rel_err: float
    -> (t, Ek, rel_err, info) if full=True  info: dict(H0, min_r, max_r, escaped, q, p, T1, omega)
group_shares(Ek, groups) -> (n_samples, len(groups)) energy shares; groups are lists of 1-based modes.
run_fput_log(...) -> (t, Ek, wts, rel_err, info): same physics, log-spaced chunks (for t_max >> T_1);
    use weighted_running_mean(Ek, wts) for the cumulative time average.
shares(Ek), xi(e), pr(e), running_mean(Ek), omegas(N), mode_matrix(N), T1(N), dirichlet_xi(N)

Speed (one core, unloaded): ~0.1 us per Yoshida step at N=32 (0.16 us at N=64); the first call
JIT-compiles (~1 s). N=32, t_max=2e4, dt=0.1: ~0.02 s after compilation.
"""
import numpy as np
from numba import njit
from scipy.optimize import brentq

_CBRT2 = 2.0 ** (1.0 / 3.0)
_W1 = 1.0 / (2.0 - _CBRT2)
_W0 = -_CBRT2 / (2.0 - _CBRT2)
# drift coefficients c1..c4 and kick coefficients d1..d3
_C = np.array([_W1 / 2, (_W0 + _W1) / 2, (_W0 + _W1) / 2, _W1 / 2])
_D = np.array([_W1, _W0, _W1])


def omegas(N):
    k = np.arange(1, N + 1)
    return 2.0 * np.sin(k * np.pi / (2.0 * (N + 1)))


def T1(N):
    """Period of the lowest harmonic mode."""
    return 2.0 * np.pi / omegas(N)[0]


def mode_matrix(N):
    """S[k-1, j-1] = sqrt(2/(N+1)) sin(j k pi/(N+1)); symmetric and orthogonal (S @ S = I)."""
    j = np.arange(1, N + 1)
    return np.sqrt(2.0 / (N + 1)) * np.sin(np.outer(j, j) * np.pi / (N + 1))


@njit(cache=False)
def _force(q, alpha, beta, f):
    """f_j = V'(r_j) - V'(r_{j-1}); returns (min r, max r) over the N+1 bonds."""
    N = q.size
    r = q[0]  # r_0 = q_1 - q_0
    dprev = r + alpha * r * r + beta * r * r * r
    rmin = r
    rmax = r
    for j in range(N):
        qn = q[j + 1] if j + 1 < N else 0.0
        r = qn - q[j]
        if r < rmin:
            rmin = r
        if r > rmax:
            rmax = r
        d = r + alpha * r * r + beta * r * r * r
        f[j] = d - dprev
        dprev = d
    return rmin, rmax


@njit(cache=False)
def _hamiltonian(q, p, alpha, beta):
    N = q.size
    h = 0.0
    for j in range(N):
        h += 0.5 * p[j] * p[j]
    for j in range(N + 1):
        ql = q[j - 1] if j >= 1 else 0.0
        qr = q[j] if j < N else 0.0
        r = qr - ql
        r2 = r * r
        h += 0.5 * r2 + alpha * r2 * r / 3.0 + beta * r2 * r2 / 4.0
    return h


@njit(cache=False)
def _integrate(q, p, alpha, beta, dt, n_samples, steps_per_sample, S, w, C, D):
    """Yoshida-4 integration; records harmonic mode energies and H at n_samples times (first = t0)."""
    N = q.size
    Ek = np.empty((n_samples, N))
    H = np.empty(n_samples)
    f = np.empty(N)
    rmin_all = 1e300
    rmax_all = -1e300
    for s in range(n_samples):
        if s > 0:
            for _ in range(steps_per_sample):
                for i in range(N):
                    q[i] += C[0] * dt * p[i]
                for stage in range(3):
                    rmin, rmax = _force(q, alpha, beta, f)
                    if rmin < rmin_all:
                        rmin_all = rmin
                    if rmax > rmax_all:
                        rmax_all = rmax
                    for i in range(N):
                        p[i] += D[stage] * dt * f[i]
                    for i in range(N):
                        q[i] += C[stage + 1] * dt * p[i]
        # record
        for k in range(N):
            Qk = 0.0
            Pk = 0.0
            for j in range(N):
                Qk += S[k, j] * q[j]
                Pk += S[k, j] * p[j]
            Ek[s, k] = 0.5 * (Pk * Pk + w[k] * w[k] * Qk * Qk)
        H[s] = _hamiltonian(q, p, alpha, beta)
    return Ek, H, rmin_all, rmax_all


def _initial_state(N, alpha, beta, energy, mode, seed, noise, amp):
    S = mode_matrix(N)
    w = omegas(N)
    Q = np.zeros(N)
    P = np.zeros(N)
    if amp is not None:  # historic FPU style: q_j = amp * sin(j*mode*pi/(N+1)), p = 0
        j = np.arange(1, N + 1)
        q = amp * np.sin(j * mode * np.pi / (N + 1))
        return q, np.zeros(N)
    # unit-energy harmonic template: (1-noise) in `mode` (displacement, P=0),
    # noise spread equally over all other modes with random phases.
    Q[mode - 1] = np.sqrt(2.0 * (1.0 - noise)) / w[mode - 1]
    if noise > 0:
        rng = np.random.default_rng(seed)
        others = [k for k in range(N) if k != mode - 1]
        ek = noise / len(others)
        ph = rng.uniform(0, 2 * np.pi, len(others))
        for k, phi in zip(others, ph):
            a = np.sqrt(2.0 * ek)
            Q[k] = a * np.cos(phi) / w[k]
            P[k] = a * np.sin(phi)
    q1, p1 = S @ Q, S @ P
    # scale amplitudes so that the full nonlinear H equals `energy` exactly
    g = lambda s: _hamiltonian(s * q1, s * p1, alpha, beta) - energy
    s0 = np.sqrt(energy)
    hi = 2.0 * s0
    while g(hi) < 0:
        hi *= 1.5
    s = brentq(g, 0.0, hi, xtol=1e-15, rtol=1e-14)
    return s * q1, s * p1


def run_fput(N, alpha, beta, energy=None, mode=1, t_max=2e4, dt=0.1, n_samples=2000, seed=0,
             noise=0.0, amp=None, state0=None, full=False):
    """Integrate the fixed-end FPUT chain.

    energy : total H (nonlinear, exact) put initially in `mode` (displacement, P=0).
    noise  : fraction of `energy` given to all other modes (equal shares, random phases, seeded).
             Use e.g. 1e-8 for beta-FPUT to break the odd-mode parity manifold.
    amp    : if given, ignore `energy` and start from q_j = amp*sin(j*mode*pi/(N+1)), p=0.
    state0 : (q, p) to continue a previous run (overrides energy/amp/noise).
    Samples are taken at t = 0, Δ, 2Δ, ... with Δ = round(t_max/(n_samples-1)/dt)*dt.
    Returns (t, Ek, rel_err) with rel_err = max_s |H(s)-H(0)|/H(0); with full=True also an info dict.
    """
    if state0 is not None:
        q, p = (np.array(x, dtype=float).copy() for x in state0)
    else:
        q, p = _initial_state(N, alpha, beta, energy, mode, seed, noise, amp)
    steps = max(1, int(round(t_max / (n_samples - 1) / dt)))
    S = mode_matrix(N)
    w = omegas(N)
    Ek, H, rmin, rmax = _integrate(q, p, float(alpha), float(beta), float(dt), int(n_samples),
                                   steps, S, w, _C, _D)
    t = np.arange(n_samples) * steps * dt
    H0 = H[0]
    rel_err = float(np.max(np.abs(H - H0)) / abs(H0)) if np.all(np.isfinite(H)) else np.inf
    if not full:
        return t, Ek, rel_err
    # alpha-FPUT escape: bond beyond the cubic barrier at r = -1/alpha (alpha>0)
    escaped = (not np.all(np.isfinite(Ek))) or (alpha > 0 and beta == 0 and rmin < -1.0 / alpha)
    info = dict(H0=H0, H=H, min_r=rmin, max_r=rmax, escaped=bool(escaped), q=q, p=p,
                T1=T1(N), omega=w, steps_per_sample=steps)
    return t, Ek, rel_err, info


def run_fput_log(N, alpha, beta, energy=None, mode=1, t_max=1e7, dt=0.1, n_per_chunk=400,
                 t_first=100.0, seed=0, noise=0.0, amp=None):
    """Log-spaced sampling: chunks [0,t_first], [t_first,10 t_first], ... up to t_max, each with
    n_per_chunk uniform samples (state carried over exactly). Returns (t, Ek, wts, rel_err, info);
    wts = time weight of each sample, so a time average is (wts[:,None]*Ek).sum(0)/wts.sum().
    rel_err is relative to the initial H over the whole run."""
    bounds = [0.0, t_first]
    while bounds[-1] < t_max:
        bounds.append(min(bounds[-1] * 10.0, t_max))
    ts, Es, ws = [], [], []
    state, t0, H0, err, rmin, rmax = None, 0.0, None, 0.0, np.inf, -np.inf
    for a, b in zip(bounds[:-1], bounds[1:]):
        t, Ek, _, info = run_fput(N, alpha, beta, energy, mode=mode, t_max=b - a, dt=dt,
                                  n_samples=n_per_chunk + 1, seed=seed, noise=noise, amp=amp,
                                  state0=state, full=True)
        if H0 is None:
            H0 = info["H0"]
        err = max(err, float(np.max(np.abs(info["H"] - H0)) / abs(H0)))
        rmin, rmax = min(rmin, info["min_r"]), max(rmax, info["max_r"])
        sl = slice(0 if not ts else 1, None)
        ts.append(t0 + t[sl])
        Es.append(Ek[sl])
        ws.append(np.full(len(t[sl]), t[1] - t[0]))
        t0 += t[-1]
        state = (info["q"], info["p"])
        if not np.isfinite(err):
            break
    t, Ek, wts = np.concatenate(ts), np.concatenate(Es), np.concatenate(ws)
    escaped = (not np.isfinite(err)) or (alpha > 0 and beta == 0 and rmin < -1.0 / alpha)
    return t, Ek, wts, err, dict(H0=H0, min_r=rmin, max_r=rmax, escaped=bool(escaped),
                                 q=state[0], p=state[1])


def weighted_running_mean(Ek, wts):
    """Cumulative time average of E_k with sample weights (from run_fput_log)."""
    cw = np.cumsum(wts)
    return np.cumsum(Ek * wts[:, None], axis=0) / cw[:, None]


# ---------------- measures ----------------

def shares(Ek):
    Ek = np.atleast_2d(Ek)
    return Ek / Ek.sum(axis=1, keepdims=True)


def group_shares(Ek, groups):
    """groups: list of lists of 1-based mode numbers, e.g. [[1], [2, 3], list(range(4, N+1))]."""
    Ek = np.atleast_2d(Ek)
    tot = Ek.sum(axis=1)
    return np.stack([Ek[:, np.asarray(g) - 1].sum(axis=1) / tot for g in groups], axis=1)


def xi(e):
    """Normalised spectral entropy measure e^S/N (rows of e are share vectors)."""
    e = np.atleast_2d(e)
    N = e.shape[1]
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(e > 0, np.log(np.where(e > 0, e, 1.0)), 0.0)
    return np.exp(-(e * lg).sum(axis=1)) / N


def pr(e):
    """Participation ratio / N = 1/(N sum e^2)."""
    e = np.atleast_2d(e)
    return 1.0 / (e.shape[1] * (e ** 2).sum(axis=1))


def running_mean(Ek):
    """Cumulative time average of the mode energies from the first sample."""
    return np.cumsum(Ek, axis=0) / np.arange(1, len(Ek) + 1)[:, None]


def dirichlet_xi(N, n=200000, seed=1):
    """Monte-Carlo E[xi] and E[PR/N] for shares uniform on the simplex (Dirichlet(1,...,1))."""
    rng = np.random.default_rng(seed)
    x = rng.exponential(size=(n, N))
    e = x / x.sum(axis=1, keepdims=True)
    return xi(e).mean(), pr(e).mean()


if __name__ == "__main__":
    import time
    for N in (32,):
        t0 = time.time()
        t, Ek, err = run_fput(N, 0.25, 0.0, amp=1.0, t_max=2e4, dt=0.1, n_samples=2001)
        print(f"N={N} alpha-FPUT amp=1 t_max=2e4: rel_err={err:.2e}  wall={time.time()-t0:.2f}s"
              f" (incl. JIT)  E1/E(t_end)={shares(Ek)[-1,0]:.3f}")
        t0 = time.time()
        t, Ek, err = run_fput(N, 0.25, 0.0, amp=1.0, t_max=2e4, dt=0.1, n_samples=2001)
        print(f"  second call wall={time.time()-t0:.2f}s")
