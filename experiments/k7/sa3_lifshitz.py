"""K7.sa3 -- Lifshitz library: Casimir pressure and free energy between two planar
half-spaces (materials 1, 2) across a gap filled with medium 3, at temperature T
(Matsubara sum) or at T = 0 (frequency integral).  SI units throughout.

Formulas (ESTABLISHED: Lifshitz 1956; e.g. Bordag, Klimchitskaya, Mohideen &
Mostepanenko, "Advances in the Casimir Effect", OUP 2009 -- chapter/eq. numbers to verify):

  xi_n = 2 pi n k_B T / hbar,   kappa_j = sqrt(k^2 + eps_j(i xi) xi^2 / c^2)
  r_TM^(j) = (eps_j kappa_3 - eps_3 kappa_j) / (eps_j kappa_3 + eps_3 kappa_j)
  r_TE^(j) = (kappa_3 - kappa_j) / (kappa_3 + kappa_j) = -(eps_j - eps_3) xi^2/c^2 / (kappa_3 + kappa_j)^2
  R_a = r_a^(1) r_a^(2)                                  (a = TM, TE)

  free energy per area  F(d) = (k_B T / 2 pi) sum'_n int_0^inf k dk sum_a ln(1 - R_a e^{-2 kappa_3 d})
  pressure              P(d) = -dF/dd
                             = -(k_B T / pi) sum'_n int_0^inf k dk kappa_3 sum_a R_a e^{-2 kappa_3 d} / (1 - R_a e^{-2 kappa_3 d})
  (prime: the n = 0 term has weight 1/2).  P < 0 means attraction.

Substituting y = 2 kappa_3 d (k dk = kappa_3 d kappa_3 at fixed xi):
  P = -(k_B T / (8 pi d^3)) sum'_n int_{y_n}^inf y^2 dy sum_a R_a e^{-y} / (1 - R_a e^{-y})
  F = +(k_B T / (8 pi d^2)) sum'_n int_{y_n}^inf y   dy sum_a ln(1 - R_a e^{-y}),
  y_n = 2 sqrt(eps_3(i xi_n)) xi_n d / c.
  Dimensions: k_B T [J] / d^3 [m^3] -> Pa;  k_B T / d^2 -> J/m^2.

T = 0 (vacuum gap): k_B T sum'_n -> (hbar / 2 pi) int_0^inf d xi; with y = 2 q d, xi = c q u (u in [0,1]):
  P0 = -(hbar c / (32 pi^2 d^4)) int_0^inf y^3 dy int_0^1 du sum_a R_a e^{-y}/(1 - R_a e^{-y})
  F0 = +(hbar c / (32 pi^2 d^3)) int_0^inf y^2 dy int_0^1 du sum_a ln(1 - R_a e^{-y})
  Ideal metal (R = 1): P0 = -pi^2 hbar c / (240 d^4), F0 = -pi^2 hbar c / (720 d^3).

The n = 0 (xi = 0) reflection coefficients are taken as limits:
  r_TE(0) = (k - sqrt(k^2 + D_j - D_3)) / (k + sqrt(k^2 + D_j - D_3)),  D = lim_{xi->0} eps xi^2 / c^2
            (D = (omega_p/c)^2 for the plasma model, 0 for Drude and dielectrics)
  r_TM(0) = 1 if eps_j(0) = inf (any local conductor), else (eps_j(0) - eps_3(0)) / (eps_j(0) + eps_3(0)).
An "ideal" body has r_TM = +1, r_TE = -1 at every frequency (incl. xi = 0).
"""
import numpy as np
from numpy.polynomial.laguerre import laggauss
from numpy.polynomial.legendre import leggauss
from scipy import constants as K

hbar, c, kB, G = K.hbar, K.c, K.k, K.G
EV = K.e / K.hbar          # rad/s per eV  (1 eV <-> 1.519e15 rad/s)
HBARC = hbar * c           # J m

# ----------------------------------------------------------------------------- materials


class Material:
    """eps(xi) for xi > 0 (array, rad/s); eps_static = eps(0) (np.inf for conductors);
    D0 = lim_{xi->0} eps(i xi) xi^2 / c^2 (m^-2)."""

    def __init__(self, name, eps_fn, eps_static, D0=0.0, ideal=False):
        self.name, self._eps, self.eps_static, self.D0, self.ideal = name, eps_fn, eps_static, D0, ideal

    def eps(self, xi):
        return self._eps(np.asarray(xi, dtype=float))

    def __repr__(self):
        return f"Material({self.name})"


def vacuum():
    return Material("vacuum", lambda xi: np.ones_like(xi), 1.0)


def ideal():
    return Material("ideal", lambda xi: np.full_like(xi, np.inf), np.inf, ideal=True)


def plasma(wp_eV):
    wp = wp_eV * EV
    return Material(f"plasma(wp={wp_eV} eV)", lambda xi: 1.0 + wp**2 / xi**2, np.inf, D0=(wp / c) ** 2)


def drude(wp_eV, gamma_eV):
    wp, g = wp_eV * EV, gamma_eV * EV
    if g == 0:
        return plasma(wp_eV)
    return Material(f"drude(wp={wp_eV} eV, g={gamma_eV} eV)",
                    lambda xi: 1.0 + wp**2 / (xi * (xi + g)), np.inf, D0=0.0)


def constant_eps(eps0):
    return Material(f"const(eps={eps0})", lambda xi: np.full_like(xi, float(eps0)), float(eps0))


def lorentz1(name, eps_inf, eps0, w0):
    """eps(i xi) = eps_inf + (eps0 - eps_inf) w0^2 / (xi^2 + w0^2), w0 in rad/s."""
    return Material(name, lambda xi: eps_inf + (eps0 - eps_inf) * w0**2 / (xi**2 + w0**2), float(eps0))


def oscillators(name, terms, static_extra=0.0):
    """Toy: eps(i xi) = 1 + sum_j C_j / (1 + (xi/w_j)^2), w_j in eV; static_extra is added only at xi = 0
    (an orientational / very-low-frequency contribution that only the n = 0 term sees)."""
    tt = [(C, w * EV) for C, w in terms]
    f = lambda xi: 1.0 + sum(C / (1.0 + (xi / w) ** 2) for C, w in tt)
    return Material(name, f, 1.0 + sum(C for C, _ in tt) + static_extra)


# Gold: omega_p = 9.0 eV, gamma = 35 meV (Lambrecht & Reynaud, EPJ D 8, 309 (2000), arXiv:quant-ph/9907105:
# omega_p from solid-state estimates, gamma fitted to low-energy Palik data).
AU_WP, AU_G = 9.0, 0.035
# Aluminium: omega_p = 11.5 eV, gamma = 50 meV (same paper).
AL_WP, AL_G = 11.5, 0.050
# Intrinsic Si: eps_inf = 1.035, eps0 = 11.87, w0 = 6.6e15 rad/s (Pirozhenko & Lambrecht, PRA 77, 013811 (2008),
# arXiv:0801.3392, eq. 6, attributed there to Bergstrom, Adv. Colloid Interface Sci. 70, 125 (1997)).
SI_EINF, SI_E0, SI_W0 = 1.035, 11.87, 6.6e15


def gold(model):
    return {"drude": drude(AU_WP, AU_G), "plasma": plasma(AU_WP), "ideal": ideal()}[model]


def aluminium(model):
    return {"drude": drude(AL_WP, AL_G), "plasma": plasma(AL_WP)}[model]


def silicon():
    return lorentz1("Si (Lorentz, intrinsic)", SI_EINF, SI_E0, SI_W0)


# ----------------------------------------------------------------------------- reflection


def refl(body, gap, xi, kap3, eps3):
    """r_TM, r_TE of the gap/body interface. xi: (N,1) array (>0), kap3: (N,M), eps3: (N,1)."""
    if body.ideal:
        return np.ones_like(kap3), -np.ones_like(kap3)
    ej = body.eps(xi)
    D = (ej - eps3) * xi**2 / c**2                    # (N,1)
    kj = np.sqrt(kap3**2 + D)
    rTM = (ej * kap3 - eps3 * kj) / (ej * kap3 + eps3 * kj)
    rTE = -D / (kap3 + kj) ** 2
    return rTM, rTE


def refl0(body, gap, k):
    """xi = 0 limits (k = kappa_3 = in-plane wave number)."""
    if body.ideal:
        return np.ones_like(k), -np.ones_like(k)
    D = body.D0 - gap.D0
    kj = np.sqrt(k**2 + D)
    rTE = -D / (k + kj) ** 2
    if np.isinf(body.eps_static) and not np.isinf(gap.eps_static):
        rTM = np.ones_like(k)
    else:
        e1, e3 = body.eps_static, gap.eps_static
        rTM = np.full_like(k, (e1 - e3) / (e1 + e3))
    return rTM, rTE


# ----------------------------------------------------------------------------- quadrature

_EDGES = np.array([0.0, 0.5, 1.0, 2.0, 4.0, 7.0, 11.0, 16.0, 23.0, 32.0, 44.0, 60.0, 85.0])


def t_rule(kind="leg", n=16):
    """Nodes/weights for int_0^inf g(t) e^{-t} dt.  'leg': composite Gauss-Legendre on [0, 85]
    (weights include e^{-t}; truncation error e^{-85}); 'lag': Gauss-Laguerre with n nodes."""
    if kind == "lag":
        return laggauss(n)
    x, w = leggauss(n)
    T, W = [], []
    for a, b in zip(_EDGES[:-1], _EDGES[1:]):
        T.append(0.5 * (b - a) * x + 0.5 * (b + a))
        W.append(0.5 * (b - a) * w)
    T, W = np.concatenate(T), np.concatenate(W)
    return T, W * np.exp(-T)


def u_rule(n=24):
    """Composite Gauss-Legendre on [0,1], panels refined geometrically towards u = 0."""
    edges = np.concatenate([[0.0], np.logspace(-8, 0, 17)])
    x, w = leggauss(n)
    U, W = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        U.append(0.5 * (b - a) * x + 0.5 * (b + a))
        W.append(0.5 * (b - a) * w)
    return np.concatenate(U), np.concatenate(W)


# ----------------------------------------------------------------------------- finite T


def lifshitz_T(d, T, m1, m2, gap=None, quad=("leg", 16), ycut=80.0, nmax=None, chunk=1500,
               what="P", split=False):
    """Pressure (what='P', Pa) or free energy per area (what='F', J/m^2) at temperature T > 0.
    split=True returns a dict with the TM/TE parts and the n = 0 parts as well."""
    gap = gap or vacuum()
    t, w = t_rule(*quad)
    xi1 = 2 * np.pi * kB * T / hbar
    if nmax is None:
        nmax = int(np.ceil(ycut * c / (2 * xi1 * d))) + 1   # y_n >= 2 xi_n d / c (eps_3 >= 1)
    parts = {"TM": 0.0, "TE": 0.0, "TM0": 0.0, "TE0": 0.0}

    def kernel(R, y, yn):
        if what == "P":   # y^2 R e^{-yn} / (1 - R e^{-y})      (weight e^{-t} in w)
            return y**2 * R * np.exp(-yn) / (1.0 - R * np.exp(-y))
        x = R * np.exp(-y)  # F: y ln(1 - R e^{-y}) e^{t} = y R e^{-yn} * ln(1-x)/x
        with np.errstate(invalid="ignore", divide="ignore"):
            q = np.where(np.abs(x) > 1e-300, np.log1p(-x) / np.where(x == 0, 1, x), -1.0)
        return y * R * np.exp(-yn) * q

    # n = 0
    y = t[None, :]
    k = y / (2 * d)
    a1 = refl0(m1, gap, k)
    a2 = refl0(m2, gap, k)
    for name, R in (("TM", a1[0] * a2[0]), ("TE", a1[1] * a2[1])):
        v = 0.5 * np.sum(kernel(R, y, 0.0) * w)
        parts[name] += v
        parts[name + "0"] += v
    # n >= 1, in chunks
    for n0 in range(1, nmax + 1, chunk):
        n = np.arange(n0, min(nmax, n0 + chunk - 1) + 1, dtype=float)[:, None]
        xi = n * xi1
        e3 = gap.eps(xi)
        yn = 2 * np.sqrt(e3) * xi * d / c
        y = yn + t[None, :]
        kap3 = y / (2 * d)
        r1 = refl(m1, gap, xi, kap3, e3)
        r2 = refl(m2, gap, xi, kap3, e3)
        parts["TM"] += np.sum(kernel(r1[0] * r2[0], y, yn) * w)
        parts["TE"] += np.sum(kernel(r1[1] * r2[1], y, yn) * w)
    pref = -kB * T / (8 * np.pi * d**3) if what == "P" else kB * T / (8 * np.pi * d**2)
    out = {kk: pref * v for kk, v in parts.items()}
    out["total"] = out["TM"] + out["TE"]
    out["nmax"] = nmax
    return out if split else out["total"]


# ----------------------------------------------------------------------------- T = 0


def lifshitz_T0(d, m1, m2, quad=("leg", 16), nu=24, what="P", split=False):
    """T = 0, vacuum gap. Pressure (Pa) or free energy (J/m^2)."""
    gap = vacuum()
    t, w = t_rule(*quad)
    u, wu = u_rule(nu)
    y = t[None, :]
    q = y / (2 * d)                                  # (1, Ny)
    xi = (c * q * u[:, None])                        # (Nu, Ny)
    out = {}
    for name, idx in (("TM", 0), ("TE", 1)):
        acc = 0.0
        # evaluate row by row in u to keep shapes simple (xi varies along both axes)
        for i in range(len(u)):
            xr = xi[i:i + 1, :].T                    # (Ny,1)
            kr = q.T                                 # (Ny,1)
            e3 = np.ones_like(xr)
            ra = refl(m1, gap, xr, kr, e3)[idx]
            rb = refl(m2, gap, xr, kr, e3)[idx]
            R = (ra * rb)[:, 0]
            yy = t
            if what == "P":
                g = yy**3 * R / (1.0 - R * np.exp(-yy))
            else:
                x = R * np.exp(-yy)
                with np.errstate(invalid="ignore", divide="ignore"):
                    qq = np.where(np.abs(x) > 1e-300, np.log1p(-x) / np.where(x == 0, 1, x), -1.0)
                g = yy**2 * R * qq
            acc += wu[i] * np.sum(g * w)
        out[name] = acc
    pref = -HBARC / (32 * np.pi**2 * d**4) if what == "P" else HBARC / (32 * np.pi**2 * d**3)
    out = {kk: pref * v for kk, v in out.items()}
    out["total"] = out["TM"] + out["TE"]
    return out if split else out["total"]


# ----------------------------------------------------------------------------- closed forms


def P_ideal_T0(d):
    return -np.pi**2 * HBARC / (240 * d**4)


def F_ideal_T0(d):
    return -np.pi**2 * HBARC / (720 * d**3)


def lambda_T(T):
    return HBARC / (kB * T)
