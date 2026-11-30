"""K4.sa1 shared helpers: quantum speed limits (QSL) for pure states.

Units: hbar = 1 throughout the numerics. Then E*t is dimensionless (a phase in
radians), exactly like E*t/hbar in SI units.

Definitions
- survival amplitude  A(t) = <psi0|psi_t> = sum_k p_k exp(-i E_k t),  p_k = |<k|psi0>|^2
- fidelity            F(t) = |A(t)|^2
- Fubini-Study angle  L(t) = arccos sqrt(F) in [0, pi/2]   (orthogonal <=> L = pi/2,
                      which is the Bloch-sphere angle pi for a qubit)

Bounds (time to reach fidelity F, i.e. any t with F(t) = F):
- MT-gen  (Mandelstam-Tamm 1945; Anandan-Aharonov 1990; Bhattacharyya 1983):
          t >= arccos(sqrt F) / dE,          dE = energy standard deviation
- ML-gen  (Margolus-Levitin 1998 for F = 0; Hoernedal-Soennerborn 2023 for any F):
          t >= alpha(F) / <E - E0>,          E0 = ground energy of H
          alpha(F) = min_{z^2 <= F} (1+z)/2 * arccos((2F - 1 - z^2)/(1 - z^2))
  alpha(0) = pi/2 recovers ML.  alpha is the minimum of p*phi over two-level
  states (excited weight p = (1+z)/2, phase phi = (E1-E0) t) that reach F at
  the first dip, phi in [0, pi].
"""
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq, minimize_scalar

HALF_PI = 0.5 * np.pi


# --------------------------------------------------------------------- bounds
def _alpha_obj(z, F):
    den = 1.0 - z * z
    c = (2.0 * F - 1.0 - z * z) / den
    return 0.5 * (1.0 + z) * np.arccos(np.clip(c, -1.0, 1.0))


def _zgrid(zmax):
    g = np.geomspace(1e-13, 0.5, 600)
    s = np.unique(np.concatenate([g, 1.0 - g, np.linspace(0, 1, 801)]))
    s = s[(s > 0) & (s < 1)]
    return -zmax + 2.0 * zmax * s


@lru_cache(maxsize=200000)
def _alpha_cached(F):
    if F <= 0.0:
        return HALF_PI
    if F >= 1.0:
        return 0.0
    zmax = np.sqrt(F)
    # scan (dense near both ends, where the optimum sits for F -> 1), then a
    # bounded refinement between the neighbours of the best grid point
    zs = _zgrid(zmax)
    vals = _alpha_obj(zs, F)
    i = int(np.argmin(vals))
    lo = zs[max(i - 1, 0)]
    hi = zs[min(i + 1, len(zs) - 1)]
    res = minimize_scalar(_alpha_obj, bounds=(lo, hi), args=(F,), method="bounded",
                          options={"xatol": 1e-13})
    # endpoint z = +-sqrt(F) gives arccos(-1) = pi: value (1 +- zmax)/2 * pi
    ends = min(0.5 * (1 - zmax) * np.pi, 0.5 * (1 + zmax) * np.pi)
    return float(min(res.fun, vals[i], ends))


def alpha_ml(F):
    """Hoernedal-Soennerborn alpha(F); scalar or array."""
    F = np.asarray(F, dtype=float)
    if F.ndim == 0:
        return _alpha_cached(round(float(F), 15))
    return np.array([_alpha_cached(round(float(f), 15)) for f in F.ravel()]).reshape(F.shape)


def alpha_argmin_p(F):
    """Excited-state weight p* = (1+z*)/2 of the optimal two-level state."""
    if F <= 0:
        return 0.5
    zmax = np.sqrt(F)
    zs = _zgrid(zmax)
    i = int(np.argmin(_alpha_obj(zs, F)))
    lo, hi = zs[max(i - 1, 0)], zs[min(i + 1, len(zs) - 1)]
    res = minimize_scalar(_alpha_obj, bounds=(lo, hi), args=(F,), method="bounded",
                          options={"xatol": 1e-15})
    return 0.5 * (1 + res.x)


def mt_bound(F, dE):
    return np.arccos(np.sqrt(np.clip(F, 0.0, 1.0))) / dE


def ml_bound(F, Emean_above_ground):
    return alpha_ml(F) / Emean_above_ground


def fs_angle(F):
    return np.arccos(np.sqrt(np.clip(F, 0.0, 1.0)))


def ml_curve_angle(x):
    """Largest Fubini-Study angle allowed by ML-gen after x = <E-E0> t (hbar=1)."""
    if x <= 0:
        return 0.0
    if x >= HALF_PI:
        return HALF_PI
    # alpha decreasing in F: solve alpha(F) = x
    Fs = brentq(lambda F: alpha_ml(F) - x, 0.0, 1.0 - 1e-15, xtol=1e-14)
    return float(fs_angle(Fs))


# ----------------------------------------------------------------- dynamics
def moments(E, p):
    Em = float(np.dot(p, E))
    var = float(np.dot(p, (E - Em) ** 2))
    return Em, np.sqrt(max(var, 0.0))


def fidelity(t, E, p):
    t = np.atleast_1d(np.asarray(t, dtype=float))
    A = np.exp(-1j * np.outer(t, E)) @ p
    return np.abs(A) ** 2


def _F_scalar(t, E, p):
    A = np.dot(p, np.exp(-1j * E * t))
    return float(A.real ** 2 + A.imag ** 2)


def time_grid(E, p, T, nper=64):
    occ = p > 1e-14
    W = float(E[occ].max() - E[occ].min())
    dt = 2 * np.pi / (max(W, 1e-12) * nper)
    n = int(np.ceil(T / dt)) + 1
    return np.linspace(0.0, T, n)


def first_time_to(E, p, Ftarget, t, Fgrid, margin=0.05):
    """First t with F(t) <= Ftarget (exact to root-finding precision), or None.

    Grid local minima that come within `margin` of the target before the first
    grid crossing are refined, so dips narrower than the grid are not missed.
    """
    below = np.nonzero(Fgrid <= Ftarget)[0]
    jcross = below[0] if len(below) else len(t)
    # candidate earlier dips
    jmax = min(jcross, len(t) - 1)
    if jmax >= 2:
        mid = Fgrid[1:jmax]
        is_min = (mid <= Fgrid[0:jmax - 1]) & (mid <= Fgrid[2:jmax + 1])
        cand = np.nonzero(is_min & (mid < Ftarget + margin))[0] + 1
        for j in cand:
            res = minimize_scalar(_F_scalar, bounds=(t[j - 1], t[j + 1]), args=(E, p),
                                  method="bounded", options={"xatol": 1e-13})
            if res.fun <= Ftarget:
                a = t[j - 1]
                b = res.x
                if _F_scalar(a, E, p) <= Ftarget:  # should not happen
                    return a
                return brentq(lambda s: _F_scalar(s, E, p) - Ftarget, a, b, xtol=1e-14)
    if jcross >= len(t):
        return None
    if jcross == 0:
        return 0.0
    a, b = t[jcross - 1], t[jcross]
    fa, fb = _F_scalar(a, E, p) - Ftarget, _F_scalar(b, E, p) - Ftarget
    if fa <= 0:          # rounding difference between vectorised and scalar F
        return a
    if fb > 0:
        return b
    return brentq(lambda s: _F_scalar(s, E, p) - Ftarget, a, b, xtol=1e-14)


def global_min(E, p, t, Fgrid):
    """Refined global minimum of F on the window: (t_min, F_min)."""
    j = int(np.argmin(Fgrid[1:])) + 1
    lo = t[max(j - 1, 0)]
    hi = t[min(j + 1, len(t) - 1)]
    res = minimize_scalar(_F_scalar, bounds=(lo, hi), args=(E, p), method="bounded",
                          options={"xatol": 1e-13})
    if res.fun < Fgrid[j]:
        return float(res.x), float(res.fun)
    return float(t[j]), float(Fgrid[j])


# ----------------------------------------------------------------- ensembles
def haar_state(d, rng):
    v = rng.normal(size=d) + 1j * rng.normal(size=d)
    return v / np.linalg.norm(v)


def gue(d, rng):
    X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    return (X + X.conj().T) / 2.0


def spectrum(kind, d, rng):
    """Eigenvalues and eigenvectors of a random Hamiltonian of the given kind."""
    if kind == "GUE":
        E, V = np.linalg.eigh(gue(d, rng))
        return E, V
    if kind == "Poisson":  # iid uniform levels (no level repulsion), random eigenbasis
        E = np.sort(rng.uniform(0.0, 1.0, size=d))
    elif kind == "equal":  # equally spaced ("picket fence"), spacing 1
        E = np.arange(d, dtype=float)
    else:
        raise ValueError(kind)
    # random (Haar) eigenbasis via QR of a complex Ginibre matrix
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = np.linalg.qr(Z)
    Q = Q * (np.diag(R) / np.abs(np.diag(R)))
    return E, Q
