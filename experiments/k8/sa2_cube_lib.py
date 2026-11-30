"""K8.sa2 (B1) library: renormalised local vacuum energy density of the EM field inside a
perfectly conducting (PEC) rectangular box, by the method of images, evaluated with an
Ewald split.  Also: an independent cavity mode sum with an exp(-lambda*omega) cutoff.

Units: hbar = c = 1, Heaviside-Lorentz (energy density = (E^2 + B^2)/2); lengths in units
of the box side L (cube) or as given.  Densities come out in units of hbar c / L^4.

Derivation (posted to the scratchpad before any numerics, K8.sa2 19:21):
  free equal-time correlator  <E_i(x)E_j(x')> = <B_i B_j> = G_ij(r),  r = x - x',
      G_ij(r) = (2 r_i r_j - delta_ij r^2) / (pi^2 r^6)
            = (1/2)[-delta_ij Lap + d_i d_j] h,   h = 1/(2 pi^2 r^2)  (FT of 1/k).
  image of a field under one wall reflection R:  E -> -R E(Rx),  B -> +R B(Rx).
  The reflection group of the box: g x = sigma*x + 2 a*n  (sigma in {+-1}^3, n in Z^3),
  E picks up det(sigma), B does not.  So
      <E^2(x)>_ren = sum_{g != e} det(sigma) Tr[G(x - g x) sigma],
      <B^2(x)>_ren = sum_{g != e}            Tr[G(x - g x) sigma],
  with x - g x = (1 - sigma)*x - 2 a*n.  T00 = (E^2 + B^2)/2 keeps only det(sigma) = +1.

Ewald split of h:  1/r^2 = e^{-alpha^2 r^2}/r^2  +  (1 - e^{-alpha^2 r^2})/r^2
  short range, real space:
      G^SR_ii = e^{-a r^2}/(4 pi^2) [ -4(1/r^4 + a/r^2 + a^2) + (8/r^4 + 8a/r^2 + 4a^2) r_i^2/r^2 ],
      a = alpha^2
  long range, reciprocal space (Poisson, image lattice 2a_i, cell volume 8 a1 a2 a3):
      G~^LR_ii(k) = (1/2)(k^2 - k_i^2) erfc(k/(2 alpha)) / k,    k = pi m / a
  self term of the identity image (free part) removed:  G^LR_ij(0) = alpha^4/(2 pi^2) delta_ij.
"""
import itertools

import numpy as np
from scipy.special import erfc

PI = np.pi
CLASSES = [np.array(s, dtype=float) for s in itertools.product((1, -1), repeat=3)]


def _box_vectors(nmax):
    rng = np.arange(-nmax, nmax + 1)
    return np.array(list(itertools.product(rng, rng, rng)), dtype=float)


def lattice_diag_sum(s, sides=(1.0, 1.0, 1.0), alpha=None, nr=None, mr=None,
                     exclude_origin=False, chunk=2000):
    """sum_n G_ii(s - 2 a*n) for i = 1..3, points s of shape (N,3).

    exclude_origin=True drops the n = 0 term (only meaningful when s = 0: the free part)."""
    sides = np.asarray(sides, dtype=float)
    s = np.atleast_2d(np.asarray(s, dtype=float))
    amin, amax = sides.min(), sides.max()
    if alpha is None:
        alpha = 0.9 / amin
    a = alpha * alpha
    # real space: keep |r| up to ~ 6.6/alpha (e^{-a r^2} < 1e-19)
    rcut = 6.6 / alpha
    if nr is None:
        nr = [int(np.ceil(rcut / (2 * si))) + 1 for si in sides]
    if mr is None:
        kcut = 13.2 * alpha
        mr = [int(np.ceil(kcut * si / PI)) + 1 for si in sides]
    nr = np.broadcast_to(nr, 3)
    mr = np.broadcast_to(mr, 3)
    T = np.array(list(itertools.product(*[np.arange(-nr[i], nr[i] + 1) for i in range(3)])),
                 dtype=float) * (2 * sides)
    M = np.array(list(itertools.product(*[np.arange(-mr[i], mr[i] + 1) for i in range(3)])),
                 dtype=float)
    M = M[np.any(M != 0, axis=1)]
    K = PI * M / sides
    k2 = (K * K).sum(1)
    k = np.sqrt(k2)
    keep = erfc(k / (2 * alpha)) > 1e-22
    K, k2, k = K[keep], k2[keep], k[keep]
    vimg = 8.0 * sides.prod()
    coef = 0.5 * (k2[:, None] - K * K) * (erfc(k / (2 * alpha)) / k)[:, None] / vimg   # (M,3)
    out = np.empty_like(s)
    for i0 in range(0, len(s), chunk):
        sc = s[i0:i0 + chunk]
        r = sc[:, None, :] - T[None, :, :]                      # (P,T,3)
        r2 = (r * r).sum(2)
        with np.errstate(divide="ignore", invalid="ignore"):
            inv2 = 1.0 / r2
            ex = np.exp(-a * r2)
            base = -4.0 * (inv2 * inv2 + a * inv2 + a * a)
            ang = (8.0 * inv2 * inv2 + 8.0 * a * inv2 + 4.0 * a * a) * inv2
            gsr = ex[:, :, None] / (4 * PI * PI) * (base[:, :, None] + ang[:, :, None] * r * r)
        if exclude_origin:
            gsr[r2 == 0.0] = 0.0
        real = gsr.sum(1)
        rec = np.cos(sc @ K.T) @ coef                           # (P,3)
        out[i0:i0 + chunk] = real + rec
    if exclude_origin:
        out -= a * a / (2 * PI * PI)
    return out


def local_densities(x, sides=(1.0, 1.0, 1.0), alpha=None, by_class=False):
    """Renormalised <E^2>, <B^2> at points x (N,3) inside the box [0,a1]x[0,a2]x[0,a3].

    Returns dict with E2, B2, uE = E2/2, uB = B2/2, T00 = uE + uB, and the class traces
    tr[sigma] (so that E2 = sum det*tr, B2 = sum tr)."""
    x = np.atleast_2d(np.asarray(x, dtype=float))
    E2 = np.zeros(len(x))
    B2 = np.zeros(len(x))
    T00 = np.zeros(len(x))   # det = +1 classes only: no cancellation of the 1/z^4 face terms
    tr = {}
    for sig in CLASSES:
        det = sig.prod()
        if np.all(sig > 0):
            S = lattice_diag_sum(np.zeros((1, 3)), sides, alpha, exclude_origin=True)
            S = np.repeat(S, len(x), axis=0)
        else:
            S = lattice_diag_sum((1.0 - sig) * x, sides, alpha)
        t = S @ sig
        tr[tuple(int(v) for v in sig)] = t
        E2 += det * t
        B2 += t
        if det > 0:
            T00 += t
    out = dict(E2=E2, B2=B2, uE=E2 / 2, uB=B2 / 2, T00=T00)
    if by_class:
        out["tr"] = tr
    return out


def edge_class_trace(x1, x2, sides=(1.0, 1.0, 1.0), alpha=None, n3_zero_only=None):
    """Tr[G sigma] summed over the edge class sigma = (-,-,+) (edges parallel to z),
    as a function of (x1, x2).  n3_zero_only: None = all images; True = only n3 = 0 images
    (the 2D 'waveguide' self-images of the edges); False = only n3 != 0."""
    x1 = np.asarray(x1, dtype=float).ravel()
    x2 = np.asarray(x2, dtype=float).ravel()
    s = np.stack([2 * x1, 2 * x2, np.zeros_like(x1)], axis=1)
    sig = np.array([-1.0, -1.0, 1.0])
    if n3_zero_only is None:
        return lattice_diag_sum(s, sides, alpha) @ sig
    # brute-force split by n3 is not Ewald-friendly; use the 2D-lattice Ewald for n3 = 0:
    t0 = waveguide_edge_trace(x1, x2, sides[:2])
    if n3_zero_only:
        return t0
    return lattice_diag_sum(s, sides, alpha) @ sig - t0


def waveguide_edge_trace(x1, x2, sides2=(1.0, 1.0), nmax=None):
    """n3 = 0 part of the edge class: sum over (n1,n2) in Z^2 of -1/(pi^2 rho^4),
    rho = |(2x1 - 2a n1, 2x2 - 2b n2)| (for r3 = 0 the trace of G sigma is exactly
    -1/(pi^2 r^4)).  2D lattice sum of 1/rho^4 converges absolutely (like 1/R^2); done
    by direct summation over |n| <= nmax plus the continuum tail -(1/(4ab))*2pi/(2 R^2)/pi^2."""
    a, b = sides2
    if nmax is None:
        nmax = 400
    x1 = np.asarray(x1, dtype=float)
    x2 = np.asarray(x2, dtype=float)
    out = np.zeros(x1.shape)
    n = np.arange(-nmax, nmax + 1, dtype=float)
    for n1 in n:
        d1 = 2 * x1 - 2 * a * n1
        d2 = 2 * x2[:, None] - 2 * b * n[None, :]
        rho2 = d1[:, None] ** 2 + d2 ** 2
        out += (1.0 / rho2 ** 2).sum(1)
    R = 2 * min(a, b) * (nmax + 0.5)
    # tail of the 1/rho^4 sum over a 2D lattice of cell area 4ab beyond a square of half-side R
    # (approximated by a disc of equal area); this is a tiny correction (~1e-7 at nmax = 400)
    Req = R * 2 / np.sqrt(PI)
    tail = (2 * PI / (2 * Req ** 2)) / (4 * a * b)
    return -(out + tail) / PI ** 2


def mode_sum(x, lam, kind="E", L=1.0):
    """Cavity mode sum <E^2(x)>_lam or <B^2(x)>_lam with cutoff exp(-lam*omega), cube side L.

    E-field mode (l,m,n): components (cos sin sin, sin cos sin, sin sin cos) * e_i;
    B-field: (sin cos cos, cos sin cos, cos cos sin) * b_i;  sum over polarisations of
    e_i e_j (or b_i b_j) = delta_ij - khat_i khat_j; normalisation 8/V with weight 1/2 if
    exactly one index is zero (one polarisation, 4/V) and 0 if two or more are zero."""
    x = np.asarray(x, dtype=float)
    nmax = int(np.ceil(42.0 / (PI * lam / L))) + 2
    idx = np.arange(0, nmax + 1, dtype=float)
    kx = PI * idx / L
    c = [np.cos(kx * xi) ** 2 for xi in x]
    s = [np.sin(kx * xi) ** 2 for xi in x]
    if kind == "E":
        f = [(c[0], s[1], s[2]), (s[0], c[1], s[2]), (s[0], s[1], c[2])]
    else:
        f = [(s[0], c[1], c[2]), (c[0], s[1], c[2]), (c[0], c[1], s[2])]
    tot = 0.0
    k2b = kx[None, :] ** 2 + kx[:, None] ** 2          # (m, n) grid  [rows: index m]
    zero_b = (idx[:, None] == 0).astype(int) + (idx[None, :] == 0).astype(int)
    for il, k1 in enumerate(kx):
        k2 = k1 * k1 + k2b
        w = np.sqrt(k2)
        nz = zero_b + (il == 0)
        weight = np.where(nz == 0, 1.0, np.where(nz == 1, 0.5, 0.0))
        with np.errstate(divide="ignore", invalid="ignore"):
            pref = np.where(w > 0, weight * 0.5 * w * np.exp(-lam * w), 0.0)
            kh = [np.where(w > 0, k1 * k1 / k2, 0.0),
                  np.where(w > 0, (kx[:, None] ** 2 + 0 * k2b) / k2, 0.0),
                  np.where(w > 0, (kx[None, :] ** 2 + 0 * k2b) / k2, 0.0)]
        acc = np.zeros_like(k2)
        for i in range(3):
            fi = f[i][0][il] * f[i][1][:, None] * f[i][2][None, :]
            acc += (1.0 - kh[i]) * fi
        tot += np.sum(pref * acc)
    return tot * 8.0 / L ** 3


def brute_image_sum(x, nmax, sides=(1.0, 1.0, 1.0)):
    """Plain truncated image sum (spherical cut |r| <= 2*nmax*L) plus the continuum tail
    -(sum sigma_i)/(6 pi R) per class (angular average of Tr[G sigma] = -(sum sigma)/(3 pi^2 r^4)).
    Returns (E2, B2) without and with the tail correction.  Cube only."""
    x = np.asarray(x, dtype=float)
    n = _box_vectors(nmax + 1)
    R = 2.0 * nmax
    E2 = B2 = E2t = B2t = 0.0
    for sig in CLASSES:
        r = (1 - sig) * x - 2.0 * n
        r2 = (r * r).sum(1)
        m = (r2 <= R * R) & (r2 > 0)
        rr = r[m]
        q2 = r2[m]
        tr = ((2 * rr * rr - q2[:, None]) @ sig / (PI ** 2 * q2 ** 3)).sum()
        tail = -sig.sum() / (6 * PI * R)
        det = sig.prod()
        E2 += det * tr
        B2 += tr
        E2t += det * (tr + tail)
        B2t += tr + tail
    return E2, B2, E2t, B2t
