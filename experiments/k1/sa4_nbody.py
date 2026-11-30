"""K1.sa4 shared N-body kernels (library, no main).

Direct O(N^2) self-gravity with Plummer softening, G = 1, numba-compiled.
Integrator: kick-drift-kick leapfrog (symplectic for the pure gravity case).
Optional extras (not symplectic, but energy is book-kept exactly):
  * linear drag  a = -gamma v, applied as an exact factor exp(-gamma dt/2)
    before and after each KDK step (symmetric splitting); the kinetic
    energy removed is accumulated so E + E_removed is checked for drift.
  * reflecting walls: cube [0, L]^3 or sphere |x| < R (speed preserved).
"""
import numpy as np
from numba import njit


@njit(cache=True, fastmath=False)
def accel(x, m, eps2, a):
    n = x.shape[0]
    for i in range(n):
        a[i, 0] = 0.0
        a[i, 1] = 0.0
        a[i, 2] = 0.0
    for i in range(n):
        xi0 = x[i, 0]; xi1 = x[i, 1]; xi2 = x[i, 2]
        for j in range(i + 1, n):
            dx0 = x[j, 0] - xi0
            dx1 = x[j, 1] - xi1
            dx2 = x[j, 2] - xi2
            r2 = dx0 * dx0 + dx1 * dx1 + dx2 * dx2 + eps2
            inv = 1.0 / (r2 * np.sqrt(r2))
            fi = m[j] * inv
            fj = m[i] * inv
            a[i, 0] += fi * dx0; a[i, 1] += fi * dx1; a[i, 2] += fi * dx2
            a[j, 0] -= fj * dx0; a[j, 1] -= fj * dx1; a[j, 2] -= fj * dx2


@njit(cache=True)
def potentials(x, m, eps2):
    """phi_i = -sum_j m_j / sqrt(r_ij^2 + eps^2)   (per unit mass)"""
    n = x.shape[0]
    phi = np.zeros(n)
    for i in range(n):
        for j in range(i + 1, n):
            dx0 = x[j, 0] - x[i, 0]
            dx1 = x[j, 1] - x[i, 1]
            dx2 = x[j, 2] - x[i, 2]
            r = np.sqrt(dx0 * dx0 + dx1 * dx1 + dx2 * dx2 + eps2)
            phi[i] -= m[j] / r
            phi[j] -= m[i] / r
    return phi


@njit(cache=True)
def virial_W(x, m, eps2):
    """Clausius virial W = sum_i m_i x_i . a_i  (= U only for eps -> 0)."""
    n = x.shape[0]
    W = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx0 = x[j, 0] - x[i, 0]
            dx1 = x[j, 1] - x[i, 1]
            dx2 = x[j, 2] - x[i, 2]
            r2u = dx0 * dx0 + dx1 * dx1 + dx2 * dx2
            r2 = r2u + eps2
            W -= m[i] * m[j] * r2u / (r2 * np.sqrt(r2))
    return W


@njit(cache=True)
def _reflect(x, v, wall, L):
    n = x.shape[0]
    if wall == 1:  # cube [0, L]^3
        for i in range(n):
            for k in range(3):
                if x[i, k] < 0.0:
                    x[i, k] = -x[i, k]
                    v[i, k] = -v[i, k]
                elif x[i, k] > L:
                    x[i, k] = 2.0 * L - x[i, k]
                    v[i, k] = -v[i, k]
    elif wall == 2:  # sphere of radius L about the origin
        for i in range(n):
            r = np.sqrt(x[i, 0] ** 2 + x[i, 1] ** 2 + x[i, 2] ** 2)
            if r > L:
                nx = x[i, 0] / r; ny = x[i, 1] / r; nz = x[i, 2] / r
                vn = v[i, 0] * nx + v[i, 1] * ny + v[i, 2] * nz
                if vn > 0.0:
                    v[i, 0] -= 2 * vn * nx; v[i, 1] -= 2 * vn * ny; v[i, 2] -= 2 * vn * nz
                s = (2.0 * L - r) / r
                x[i, 0] *= s; x[i, 1] *= s; x[i, 2] *= s


@njit(cache=True)
def _kin(v, m):
    K = 0.0
    for i in range(v.shape[0]):
        K += 0.5 * m[i] * (v[i, 0] ** 2 + v[i, 1] ** 2 + v[i, 2] ** 2)
    return K


@njit(cache=True)
def run_block(x, v, m, a, eps2, dt, nsteps, gravity, gamma, wall, L):
    """Advance nsteps KDK steps in place. Returns kinetic energy removed by drag.
    a must hold the acceleration at the current x on entry (kept up to date)."""
    removed = 0.0
    f = np.exp(-0.5 * gamma * dt)
    n = x.shape[0]
    for s in range(nsteps):
        if gamma > 0.0:
            K0 = _kin(v, m)
            for i in range(n):
                for k in range(3):
                    v[i, k] *= f
            removed += K0 - _kin(v, m)
        for i in range(n):
            for k in range(3):
                v[i, k] += 0.5 * dt * a[i, k]
                x[i, k] += dt * v[i, k]
        if wall > 0:
            _reflect(x, v, wall, L)
        if gravity:
            accel(x, m, eps2, a)
        for i in range(n):
            for k in range(3):
                v[i, k] += 0.5 * dt * a[i, k]
        if gamma > 0.0:
            K0 = _kin(v, m)
            for i in range(n):
                for k in range(3):
                    v[i, k] *= f
            removed += K0 - _kin(v, m)
    return removed


# ----------------------------------------------------------------- helpers
def energies(x, v, m, eps, gravity=True):
    K = 0.5 * np.sum(m * np.sum(v * v, axis=1))
    if not gravity:
        return K, 0.0
    phi = potentials(x, m, eps * eps)
    return K, 0.5 * np.sum(m * phi)


def plummer(n, rng):
    """Plummer sphere in Henon units (G = M = 1, E = -1/4), Aarseth, Henon &
    Wielen (1974) sampling; centred, zero net momentum. Radii capped at 10 a."""
    a_s = 3 * np.pi / 16
    x = np.empty((n, 3)); v = np.empty((n, 3))
    i = 0
    while i < n:
        q = rng.random()
        r = 1.0 / np.sqrt(q ** (-2.0 / 3.0) - 1.0)
        if r > 10.0:
            continue
        ct = 2 * rng.random() - 1; ph = 2 * np.pi * rng.random(); st = np.sqrt(1 - ct * ct)
        x[i] = r * np.array([st * np.cos(ph), st * np.sin(ph), ct])
        while True:
            qq = rng.random(); g = 0.1 * rng.random()
            if g < qq * qq * (1 - qq * qq) ** 3.5:
                break
        ve = np.sqrt(2.0) * (1 + r * r) ** -0.25
        vv = qq * ve
        ct = 2 * rng.random() - 1; ph = 2 * np.pi * rng.random(); st = np.sqrt(1 - ct * ct)
        v[i] = vv * np.array([st * np.cos(ph), st * np.sin(ph), ct])
        i += 1
    x *= a_s; v /= np.sqrt(a_s)
    x -= x.mean(0); v -= v.mean(0)
    return x, v


def lagrangian_radii(x, m, centre, fracs=(0.1, 0.5, 0.9)):
    r = np.sqrt(np.sum((x - centre) ** 2, axis=1))
    o = np.argsort(r)
    cm = np.cumsum(m[o]) / m.sum()
    return [r[o][np.searchsorted(cm, f)] for f in fracs]


def density_centre(x, m, shrink=0.8, nmin=None):
    """shrinking-sphere centre (Power et al. style), robust against escapers"""
    n = len(x)
    nmin = nmin or max(8, n // 10)
    c = np.average(x, axis=0, weights=m)
    r = np.sqrt(np.sum((x - c) ** 2, axis=1)).max()
    sel = np.ones(n, bool)
    while sel.sum() > nmin:
        d = np.sqrt(np.sum((x - c) ** 2, axis=1))
        sel = d < r
        if sel.sum() < nmin:
            break
        c = np.average(x[sel], axis=0, weights=m[sel])
        r *= shrink
    return c


def unbound(x, v, m, eps):
    """specific energy e_i = v_i^2/2 + phi_i (phi from all others); e_i > 0 -> unbound"""
    phi = potentials(x, m, eps * eps)
    vc = np.average(v, axis=0, weights=m)
    return 0.5 * np.sum((v - vc) ** 2, axis=1) + phi
