"""K1.sa2 - exact solution of a fixed-end harmonic chain and its energy shares.

H = sum p_i^2/2 + sum w0_i^2 x_i^2/2 + kappa/2 sum_{s=0}^{N} (x_{s+1}-x_s)^2,  x_0 = x_{N+1} = 0.

Site energy ("energy form" i):
    E_i = p_i^2/2 + w0_i^2 x_i^2/2 + 1/2 of each internal spring attached to i
          + ALL of a wall spring (sites 1 and N), so that sum_i E_i = H exactly.
Shares s_i = E_i/H >= 0, share vector a_i = sqrt(s_i) on the unit sphere S^(N-1).

Everything is exact: eigendecomposition K = Phi diag(w^2) Phi^T, no integrator.

Importable API (used by the K1 lead):
    linear_share_path(N=3, omega0=1.0, kappa=0.1, t_max=2000.0, n_samples=20000,
                      init="site1", seed=0) -> (t, a),  a.shape == (n_samples, N)

Run as a script: quick self-test (sum rule, mode-energy constancy, timing).
"""
import time

import numpy as np


# ----------------------------------------------------------------------------- model
def chain(N, omega0=1.0, kappa=0.1):
    """Return a dict with stiffness matrix, normal modes and site potential matrices."""
    om0 = np.broadcast_to(np.asarray(omega0, dtype=float), (N,)).copy()
    K = np.diag(om0**2 + 2.0 * kappa)
    if N > 1:
        K -= kappa * (np.eye(N, k=1) + np.eye(N, k=-1))
    w2, Phi = np.linalg.eigh(K)
    if np.any(w2 <= 0):
        raise ValueError("non-positive mode frequency")
    # site potential matrices M[i]: E_i = p_i^2/2 + x^T M[i] x / 2,  sum_i M[i] = K
    M = np.zeros((N, N, N))
    for i in range(N):
        M[i, i, i] = om0[i] ** 2
    for s in range(N + 1):  # spring s joins site s and s+1 (1-based); 0 and N+1 are walls
        lft, rgt = s - 1, s  # 0-based indices
        d = np.zeros(N)
        if lft >= 0:
            d[lft] = -1.0
        if rgt <= N - 1:
            d[rgt] = 1.0
        dd = kappa * np.outer(d, d)
        if lft >= 0 and rgt <= N - 1:
            M[lft] += 0.5 * dd
            M[rgt] += 0.5 * dd
        elif lft >= 0:
            M[lft] += dd
        else:
            M[rgt] += dd
    assert np.allclose(M.sum(axis=0), K)
    return dict(N=N, om0=om0, kappa=float(kappa), K=K, w=np.sqrt(w2), Phi=Phi, M=M)


def initial_state(ch, init="site1", seed=0):
    """x0, p0. 'site1': x_1=1, rest 0, p=0. 'site<j>': x_j=1.  'random': Gibbs-like
    sample (mode amplitudes Gaussian, so mode energies are Exp and mode shares
    Dirichlet(1)); 'eqmodes': equal mode energies, random phases; deterministic via seed.
    Or pass a tuple (x0, p0)."""
    N = ch["N"]
    if isinstance(init, tuple):
        return np.asarray(init[0], float), np.asarray(init[1], float)
    if isinstance(init, str) and init.startswith("site"):
        j = int(init[4:])
        x0 = np.zeros(N)
        x0[j - 1] = 1.0
        return x0, np.zeros(N)
    if init == "eqmodes":  # equal normal-mode energies, random phases (a generic, p != 0 start)
        rng = np.random.default_rng(seed)
        ph = rng.uniform(0, 2 * np.pi, N)
        R = np.sqrt(2.0 / N) / ch["w"]
        return ch["Phi"] @ (R * np.cos(ph)), ch["Phi"] @ (-ch["w"] * R * np.sin(ph))
    if init == "random":
        rng = np.random.default_rng(seed)
        g, h = rng.standard_normal(N), rng.standard_normal(N)
        return ch["Phi"] @ (g / ch["w"]), ch["Phi"] @ h
    raise ValueError(init)


def mode_coeffs(ch, x0, p0):
    """A_k = phi_k.x0, B_k = phi_k.p0 ; q_k(t) = A cos wt + (B/w) sin wt."""
    return ch["Phi"].T @ x0, ch["Phi"].T @ p0


def evolve(ch, x0, p0, t):
    """Exact x(t), p(t) for an array of times; shapes (len(t), N)."""
    A, B = mode_coeffs(ch, x0, p0)
    w = ch["w"]
    wt = np.outer(np.asarray(t, float), w)
    c, s = np.cos(wt), np.sin(wt)
    q = A * c + (B / w) * s
    pq = -A * w * s + B * c
    return q @ ch["Phi"].T, pq @ ch["Phi"].T


def site_energies(ch, x, p):
    """E_i for arrays x, p of shape (T, N)."""
    x = np.atleast_2d(x)
    p = np.atleast_2d(p)
    T, N = x.shape
    xpad = np.zeros((T, N + 2))
    xpad[:, 1:-1] = x
    U = 0.5 * ch["kappa"] * np.diff(xpad, axis=1) ** 2  # (T, N+1) spring energies
    E = 0.5 * p**2 + 0.5 * ch["om0"] ** 2 * x**2 + 0.5 * U[:, :-1] + 0.5 * U[:, 1:]
    E[:, 0] += 0.5 * U[:, 0]  # wall spring fully to site 1
    E[:, -1] += 0.5 * U[:, -1]  # wall spring fully to site N
    return E


def mode_energies(ch, x, p):
    """eps_k(t) = (pi_k^2 + w_k^2 q_k^2)/2 from the state (projection, not from A,B)."""
    q = np.atleast_2d(x) @ ch["Phi"]
    pq = np.atleast_2d(p) @ ch["Phi"]
    return 0.5 * pq**2 + 0.5 * ch["w"] ** 2 * q**2


def energy(ch, x0, p0):
    return 0.5 * p0 @ p0 + 0.5 * x0 @ ch["K"] @ x0


# ----------------------------------------------------------------------------- averages
def exact_time_average_shares(ch, x0, p0):
    """Infinite-time average of s_i (valid for non-degenerate w_k):
    <E_i> = sum_k (eps_k/2) [phi_k(i)^2 + phi_k^T M_i phi_k / w_k^2]."""
    A, B = mode_coeffs(ch, x0, p0)
    w, Phi = ch["w"], ch["Phi"]
    eps = 0.5 * (B**2 + w**2 * A**2)
    kin = Phi**2  # [i, k]
    pot = np.einsum("ik,nij,jk->nk", Phi, ch["M"], Phi) / w**2  # [n, k]
    Ebar = 0.5 * (kin + pot) @ eps
    return Ebar / eps.sum(), eps / eps.sum()


def running_average_shares(ch, x0, p0, Tgrid):
    """Exact (analytic) running mean (1/T) int_0^T s_i(t) dt for each T in Tgrid."""
    A, B = mode_coeffs(ch, x0, p0)
    w, Phi, N = ch["w"], ch["Phi"], ch["N"]
    c = A + 1j * B / w
    U = Phi * c  # column k = c_k phi_k  (x = Re sum_k U[:,k] e^{-i w_k t})
    V = Phi * (-1j * w * c)  # p = Re sum_k V[:,k] e^{-i w_k t}
    S = np.einsum("ik,nij,jl->nkl", U, ch["M"], U) + V[:, :, None] * V[:, None, :]
    D = np.einsum("ik,nij,jl->nkl", U, ch["M"], U.conj()) + V[:, :, None] * V.conj()[:, None, :]
    Wsum = w[:, None] + w[None, :]
    Wdif = w[:, None] - w[None, :]
    H = energy(ch, x0, p0)
    out = np.empty((len(Tgrid), N))
    for j, T in enumerate(Tgrid):
        fs = (1 - np.exp(-1j * Wsum * T)) / (1j * Wsum * T)
        with np.errstate(divide="ignore", invalid="ignore"):
            fd = (1 - np.exp(-1j * Wdif * T)) / (1j * Wdif * T)
        fd[np.abs(Wdif) * T < 1e-12] = 1.0
        Ebar = 0.25 * np.real(np.einsum("nkl,kl->n", S, fs) + np.einsum("nkl,kl->n", D, fd))
        out[j] = Ebar / H
    return out


# ----------------------------------------------------------------------------- measures
def xi(s):
    """e^S / N with S = -sum s ln s (0 ln 0 = 0). Works on (..., N)."""
    s = np.asarray(s, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.where(s > 0, s * np.log(s), 0.0)
    return np.exp(-t.sum(axis=-1)) / s.shape[-1]


def pr_over_n(s):
    s = np.asarray(s, float)
    return 1.0 / (s.shape[-1] * (s**2).sum(axis=-1))


# ----------------------------------------------------------------------------- lead API
def linear_share_path(N=3, omega0=1.0, kappa=0.1, t_max=2000.0, n_samples=20000,
                      init="site1", seed=0):
    """Exact share-vector path a(t) = sqrt(E_i(t)/H) of the fixed-end chain.

    Returns (t, a) with t.shape == (n_samples,), a.shape == (n_samples, N),
    sum_i a_i^2 == 1 to round-off. init: 'site1' | 'site<j>' | 'random' | (x0, p0).
    """
    ch = chain(N, omega0, kappa)
    x0, p0 = initial_state(ch, init, seed)
    t = np.linspace(0.0, float(t_max), int(n_samples))
    x, p = evolve(ch, x0, p0, t)
    E = site_energies(ch, x, p)
    s = E / energy(ch, x0, p0)
    return t, np.sqrt(np.clip(s, 0.0, None))


if __name__ == "__main__":
    t0 = time.perf_counter()
    t, a = linear_share_path()
    dt = time.perf_counter() - t0
    print(f"linear_share_path(): a.shape={a.shape}, max|sum a^2 - 1| = "
          f"{np.max(np.abs((a**2).sum(1) - 1)):.2e}, time {dt*1e3:.1f} ms")
    for N, om, ka in [(3, 1.0, 0.1), (32, 0.0, 1.0)]:
        ch = chain(N, om, ka)
        x0, p0 = initial_state(ch, "site1")
        x, p = evolve(ch, x0, p0, np.linspace(0, 1e4, 5001))
        H = energy(ch, x0, p0)
        eps = mode_energies(ch, x, p)
        print(f"N={N} w0={om} kappa={ka}: max|sum E_i/H - 1| = "
              f"{np.max(np.abs(site_energies(ch, x, p).sum(1) / H - 1)):.1e}; "
              f"max|eps_k(t)-eps_k(0)|/H = {np.max(np.abs(eps - eps[0])) / H:.1e}")
