"""K1.sa1 shared tools: symplectic integrators (numba) and 1D potentials.

Integrators: Strang/Verlet S2 composed by the Yoshida/Suzuki triple jump
  S4(h) = S2(w1 h) S2(w0 h) S2(w1 h),     w1 = 1/(2-2^(1/3)),  w0 = 1-2 w1
  S6(h) = S4(z1 h) S4(z0 h) S4(z1 h),     z1 = 1/(2-2^(1/5)),  z0 = 1-2 z1
(Yoshida 1990, Phys. Lett. A 150, 262 -- the triple-jump construction; order
checked numerically in __main__ below rather than trusted).

Potential codes (mass 1):
  0 harmonic      V = k x^2/2                       par = (k,)
  1 pendulum      V = 1 - cos x                     par = ()
  2 power law     V = c |x|^n                       par = (n, c)
  3 Morse         V = (1 - e^{-x})^2                par = ()
  4 Toda          V = e^x - 1 - x                   par = ()
  5 piecewise     V = k1 x^2/2 (x<0), k2 x^2/2 (x>0) par = (k1, k2)
  6 tanh^2 well   V = tanh(x)^2  (symmetric partner of Morse: same width function, same T(E))

Run `python experiments/k1/sa1_integrators.py` for the order check.
"""
import numpy as np
from numba import njit

HARM, PEND, POW, MORSE, TODA, PIECE, TANH2 = 0, 1, 2, 3, 4, 5, 6


def coefs(order):
    """Sub-step weights of S2 for a symmetric composition of given order."""
    if order == 2:
        return np.array([1.0])
    w1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    w0 = 1.0 - 2.0 * w1
    s4 = np.array([w1, w0, w1])
    if order == 4:
        return s4
    if order == 6:
        z1 = 1.0 / (2.0 - 2.0 ** (1.0 / 5.0))
        z0 = 1.0 - 2.0 * z1
        return np.concatenate([z1 * s4, z0 * s4, z1 * s4])
    raise ValueError(order)


@njit(cache=True)
def V(kind, x, par):
    if kind == 0:
        return 0.5 * par[0] * x * x
    if kind == 1:
        sh = np.sin(0.5 * x)          # 1 - cos x without cancellation near x = 0
        return 2.0 * sh * sh
    if kind == 2:
        return par[1] * np.abs(x) ** par[0]
    if kind == 3:
        u = -np.expm1(-x)
        return u * u
    if kind == 4:
        return np.expm1(x) - x
    if kind == 5:
        k = par[0] if x < 0.0 else par[1]
        return 0.5 * k * x * x
    if kind == 6:
        th = np.tanh(x)
        return th * th
    return np.nan


@njit(cache=True)
def F(kind, x, par):
    """Force -V'(x)."""
    if kind == 0:
        return -par[0] * x
    if kind == 1:
        return -np.sin(x)
    if kind == 2:
        n = par[0]
        if x == 0.0:
            return 0.0
        return -par[1] * n * np.abs(x) ** (n - 1.0) * np.sign(x)
    if kind == 3:
        ex = np.exp(-x)
        return 2.0 * np.expm1(-x) * ex
    if kind == 4:
        return -np.expm1(x)
    if kind == 5:
        k = par[0] if x < 0.0 else par[1]
        return -k * x
    if kind == 6:
        th = np.tanh(x)
        return -2.0 * th * (1.0 - th * th)
    return np.nan


@njit(cache=True)
def run1d(kind, par, x0, p0, h, nsteps, cs, every):
    """Integrate nsteps of size h; return samples every `every` steps (incl. t=0)."""
    nout = nsteps // every + 1
    xs = np.empty(nout)
    ps = np.empty(nout)
    x, p = x0, p0
    xs[0], ps[0] = x, p
    j = 1
    for i in range(1, nsteps + 1):
        for c in cs:
            p += 0.5 * c * h * F(kind, x, par)
            x += c * h * p
            p += 0.5 * c * h * F(kind, x, par)
        if i % every == 0:
            xs[j], ps[j] = x, p
            j += 1
    return xs, ps


@njit(cache=True)
def energy1d(kind, par, xs, ps):
    out = np.empty(xs.size)
    for i in range(xs.size):
        out[i] = 0.5 * ps[i] * ps[i] + V(kind, xs[i], par)
    return out


@njit(cache=True)
def run_kepler(q0, p0, h, nsteps, cs, every):
    """2D Kepler, H = |p|^2/2 - 1/|q| (GM = m = 1)."""
    nout = nsteps // every + 1
    Q = np.empty((nout, 2))
    P = np.empty((nout, 2))
    qx, qy = q0[0], q0[1]
    px, py = p0[0], p0[1]
    Q[0, 0], Q[0, 1], P[0, 0], P[0, 1] = qx, qy, px, py
    j = 1
    for i in range(1, nsteps + 1):
        for c in cs:
            r3 = (qx * qx + qy * qy) ** 1.5
            px -= 0.5 * c * h * qx / r3
            py -= 0.5 * c * h * qy / r3
            qx += c * h * px
            qy += c * h * py
            r3 = (qx * qx + qy * qy) ** 1.5
            px -= 0.5 * c * h * qx / r3
            py -= 0.5 * c * h * qy / r3
        if i % every == 0:
            Q[j, 0], Q[j, 1], P[j, 0], P[j, 1] = qx, qy, px, py
            j += 1
    return Q, P


def max_rel_energy_error(E):
    return float(np.max(np.abs(E - E[0])) / abs(E[0]))


if __name__ == "__main__":
    # Order check on the pendulum at theta0 = 2.5 against the exact Jacobi solution.
    from scipy.special import ellipj, ellipk
    th0 = 2.5
    k = np.sin(th0 / 2)
    m = k * k
    T = 4 * ellipk(m)
    print("order check: pendulum theta0=2.5, one period, max|theta - theta_exact| over the orbit")
    for order in (2, 4, 6):
        errs = []
        Ns = (64, 128, 256, 512)
        for N in Ns:
            xs, ps = run1d(PEND, np.zeros(1), th0, 0.0, T / N, N, coefs(order), 1)
            sn, cn, dn, ph = ellipj(np.arange(N + 1) * T / N, m)
            errs.append(np.max(np.abs(xs - 2 * np.arcsin(k * cn / dn))))
        rates = [np.log2(errs[i] / errs[i + 1]) for i in range(len(errs) - 1)]
        print(f"  S{order}: N={Ns} errors {['%.2e' % e for e in errs]}  observed order {['%.2f' % r for r in rates]}")
    # exact trajectory spot check (S6, N=4096)
    N = 4096
    xs, ps = run1d(PEND, np.zeros(1), th0, 0.0, T / N, N, coefs(6), 1)
    t = np.arange(N + 1) * T / N
    sn, cn, dn, ph = ellipj(t, m)
    # sin(theta/2) = k cd(t) = k cn/dn, starting at the turning point
    th_ex = 2 * np.arcsin(k * cn / dn)
    print(f"  S6 N={N}: max|theta - theta_exact| over one period = {np.max(np.abs(xs - th_ex)):.2e}")
    E = energy1d(PEND, np.zeros(1), xs, ps)
    print(f"  S6 N={N}: max rel energy error = {max_rel_energy_error(E):.2e}")
