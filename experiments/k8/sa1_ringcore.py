"""K8.sa1 / A1 core: a 2D Dirac particle on an annulus (a "spinor ring").

Model (natural units hbar = c = 1; lengths in lambda_bar_C = hbar/(m c) when m = 1; charge q = +1):

    H = sigma_x Pi_x + sigma_y Pi_y + m(r) sigma_z,     Pi = p - q A,

with m(r) = m inside r1 < r < r2 and m(r) = M -> +infinity outside (same sign as m, so there are
no domain-wall states). The flux of the hole is an Aharonov-Bohm flux Phi: q A_phi = alpha / r,
alpha = q Phi / (2 pi hbar)  (alpha = 1/2  <=>  Phi = Phi_0 / 2 = h / (2 q)).

Rotation generator (exact, fixes the spin): J_z = L_z + sigma_z / 2 (canonical). Eigenstates

    psi = ( f(r) e^{i (j - 1/2) phi},  i g(r) e^{i (j + 1/2) phi} ),   j in Z + 1/2,

and the kinetic (gauge-invariant) angular momentum r x (p - qA) + sigma_z/2 has the sharp value
nu = j - alpha. Radial equations (derived in sa1_report.md):

    g' + (nu + 1/2) g / r = (E - m) f,        f' - (nu - 1/2) f / r = -(E + m) g.

Inside (constant m, E > m, k = sqrt(E^2 - m^2), a = nu - 1/2, eta = k/(E+m)):
    f = A J_a(kr) + B Y_a(kr),   g = eta [A J_{a+1}(kr) + B Y_{a+1}(kr)].
Infinite-mass walls (limit M -> +inf of a mass step, checked in sa1_checks.py):
    g = -f at r1 (inner wall),   g = +f at r2 (outer wall)
(= Berry & Mondragon's psi_2/psi_1 = i e^{i theta_n} with theta_n the outward-normal angle).

Observables per normalised state (2 pi int (f^2 + g^2) r dr = 1):
    current        j_phi = q psi^dag sigma_phi psi = 2 q f g
    moment         mu = 1/2 int r j_phi d^2r = 2 pi q int r^2 f g dr
    J_kin = nu,  J_can = nu + alpha,  <sigma_z> = 2 pi int (f^2 - g^2) r dr
    g_rest = 2 m mu / (q J),   g_E = 2 E mu / (q J)       (mu_B = q/(2m))
"""
import numpy as np
from scipy import sparse
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh
from scipy.special import ive, jv, kve, yv

Q = 1.0


def gl_nodes(a, b, n=200):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


# ----------------------------------------------------------------------------------------------
# 1. exact solution, infinite-mass walls
# ----------------------------------------------------------------------------------------------
def _wall_matrix(k, m, r1, r2, nu, rho1=-1.0, rho2=1.0):
    """2x2 matrix whose null vector (A, B) satisfies g = rho1 f at r1 and g = rho2 f at r2."""
    E = np.sqrt(k * k + m * m)
    eta = k / (E + m)
    a = nu - 0.5
    rows = []
    for r, rho in ((r1, rho1), (r2, rho2)):
        x = k * r
        rows.append([eta * jv(a + 1, x) - rho * jv(a, x), eta * yv(a + 1, x) - rho * yv(a, x)])
    return np.array(rows)


def _det(k, m, r1, r2, nu, rho1=-1.0, rho2=1.0):
    Mx = _wall_matrix(k, m, r1, r2, nu, rho1, rho2)
    return Mx[0, 0] * Mx[1, 1] - Mx[0, 1] * Mx[1, 0]


def lowest_k(m, r1, r2, nu, nroots=1, kmax=None, npts=6000, rho=(-1.0, 1.0)):
    """Lowest positive roots k of the infinite-mass quantisation condition (E = sqrt(k^2+m^2) > m)."""
    w = r2 - r1
    if kmax is None:
        kmax = (nroots + 1.5) * np.pi / w + 3.0 * abs(nu) / r2 + 2.0
    ks = np.linspace(kmax * 1e-6, kmax, npts)
    d = _det(ks, m, r1, r2, nu, *rho)          # vectorised over k
    roots = []
    for i in range(len(ks) - 1):
        if np.sign(d[i]) != np.sign(d[i + 1]) and np.isfinite(d[i]) and np.isfinite(d[i + 1]):
            kr = brentq(_det, ks[i], ks[i + 1], args=(m, r1, r2, nu, *rho), xtol=1e-15, rtol=1e-14)
            # reject sign changes through poles (none expected: J, Y finite for k r > 0)
            if abs(_det(kr, m, r1, r2, nu, *rho)) < 1e-6 * (abs(d[i]) + abs(d[i + 1])):
                roots.append(kr)
            if len(roots) == nroots:
                break
    if len(roots) < nroots:
        return lowest_k(m, r1, r2, nu, nroots, kmax * 2, npts * 2, rho)
    return roots


def state_from_k(k, m, r1, r2, nu, alpha=0.0, n=240, rho=(-1.0, 1.0)):
    """Normalised radial functions and observables for the state with wavenumber k."""
    E = np.sqrt(k * k + m * m)
    eta = k / (E + m)
    a = nu - 0.5
    Mx = _wall_matrix(k, m, r1, r2, nu, *rho)
    _, _, vh = np.linalg.svd(Mx)
    A, B = vh[-1]
    r, wr = gl_nodes(r1, r2, n)
    f = A * jv(a, k * r) + B * yv(a, k * r)
    g = eta * (A * jv(a + 1, k * r) + B * yv(a + 1, k * r))
    N = 2 * np.pi * np.sum((f * f + g * g) * r * wr)
    f, g = f / np.sqrt(N), g / np.sqrt(N)
    mu = 2 * np.pi * Q * np.sum(r * r * f * g * wr)
    sz = 2 * np.pi * np.sum((f * f - g * g) * r * wr)
    inv_r_current = 4 * np.pi * np.sum(f * g * wr)          # <sigma_phi / r>  (= -dE/d alpha)
    rmean = 2 * np.pi * np.sum((f * f + g * g) * r * r * wr)
    J = nu
    out = dict(E=E, k=k, nu=nu, J_kin=J, J_can=nu + alpha, mu=mu, sz=sz, rmean=rmean,
               sigphi_over_r=inv_r_current, mu_over_muB=2 * m * mu / Q if m != 0 else np.nan,
               r=r, f=f, g=g, wr=wr)
    if J != 0:
        out["g_E"] = 2 * E * mu / (Q * J)
        out["g_rest"] = 2 * m * mu / (Q * J)
    else:
        out["g_E"] = out["g_rest"] = np.nan
    return out


def annulus_level(m, r1, r2, nu, alpha=0.0, radial=0):
    k = lowest_k(m, r1, r2, nu, nroots=radial + 1)[radial]
    return state_from_k(k, m, r1, r2, nu, alpha)


def annulus_ground(m, r1, r2, alpha=0.0, jmax=6):
    """Scan the half-integer canonical j (nu = j - alpha) and return all lowest-radial levels sorted by E."""
    levels = []
    for j in np.arange(-jmax + 0.5, jmax + 0.5, 1.0):
        nu = j - alpha
        levels.append(annulus_level(m, r1, r2, nu, alpha))
    levels.sort(key=lambda s: s["E"])
    return levels


# ----------------------------------------------------------------------------------------------
# 2. finite mass step M outside (exact Bessel I/K continuation), to derive/check the wall BC
# ----------------------------------------------------------------------------------------------
def step_ratios(E, M, r1, r2, nu):
    """g/f of the decaying massive solutions at r1 (inside the hole, regular at 0) and r2 (outside)."""
    kap = np.sqrt(M * M - E * E)
    a = nu - 0.5
    x1, x2 = kap * r1, kap * r2
    if a >= 0:
        rho1 = -kap / (E + M) * ive(a + 1, x1) / ive(a, x1)
    elif a <= -1:
        rho1 = -kap / (E + M) * ive(-a - 1, x1) / ive(-a, x1)
    else:   # -1 < a < 0 (half-integer flux case): self-adjoint-extension choice at r = 0;
        rho1 = -kap / (E + M) * ive(a + 1, x1) / ive(a, x1)   # irrelevant once M r1 >> 1
    rho2 = kap / (E + M) * kve(a + 1, x2) / kve(a, x2)
    return rho1, rho2


def lowest_k_step(m, M, r1, r2, nu, kguess):
    """Root of the finite-step condition near kguess (the infinite-mass root)."""
    def d(k):
        E = np.sqrt(k * k + m * m)
        rho1, rho2 = step_ratios(E, M, r1, r2, nu)
        return _det(k, m, r1, r2, nu, rho1, rho2)
    ks = np.linspace(0.5 * kguess, 1.2 * kguess, 800)
    dv = np.array([d(k) for k in ks])
    idx = np.where(np.sign(dv[:-1]) != np.sign(dv[1:]))[0]
    # the root closest to kguess
    best = None
    for i in idx:
        kr = brentq(d, ks[i], ks[i + 1], xtol=1e-14)
        if best is None or abs(kr - kguess) < abs(best - kguess):
            best = kr
    return best


# ----------------------------------------------------------------------------------------------
# 3. independent method: staggered finite differences in r with a finite mass step M
# ----------------------------------------------------------------------------------------------
def fd_hamiltonian(m, M, r1, r2, nu, B=0.0, h=1e-3, pad=None):
    """Sparse Hermitian H for (F, G) = sqrt(r) (f, g):  E F = m F + G' + w G,  E G = -m G - F' + w F,
    w(r) = nu / r - q B r / 2 (uniform field B along z adds A_phi = B r / 2).
    F on r_i = r0 + i h, G on r_i + h/2; staggered differences (no fermion doubling)."""
    if pad is None:
        pad = min(25.0 / abs(M), 0.95 * r1)
    r0 = r1 - pad
    rend = r2 + 25.0 / abs(M)
    N = int(np.ceil((rend - r0) / h))
    rF = r0 + h * np.arange(N)
    rG = rF + 0.5 * h
    mF = np.where((rF > r1) & (rF < r2), m, M)
    mG = np.where((rG > r1) & (rG < r2), m, M)

    def wfun(r):
        return nu / r - Q * B * r / 2

    c_same = wfun(rF + 0.25 * h)          # F_i <-> G_i
    c_prev = wfun(rF[1:] - 0.25 * h)      # F_{i+1} <-> G_i
    # blocks: [[diag mF, C], [C^T, -diag mG]], C[i, i] = 1/h + c_same/2, C[i+1, i] = -1/h + c_prev/2
    C = sparse.diags([1.0 / h + 0.5 * c_same, -1.0 / h + 0.5 * c_prev], [0, -1], shape=(N, N))
    H = sparse.bmat([[sparse.diags(mF), C], [C.T, sparse.diags(-mG)]], format="csc")
    return H, rF, rG, h


def fd_levels(m, M, r1, r2, nu, B=0.0, h=1e-3, sigma=None, nev=3):
    H, rF, rG, hh = fd_hamiltonian(m, M, r1, r2, nu, B, h)
    if sigma is None:
        sigma = m
    vals, vecs = eigsh(H, k=nev, sigma=sigma, which="LM")
    order = np.argsort(vals)
    return vals[order], vecs[:, order], rF, rG, hh


def fd_state(m, M, r1, r2, nu, Eguess, B=0.0, h=1e-3):
    vals, vecs, rF, rG, hh = fd_levels(m, M, r1, r2, nu, B, h, sigma=Eguess, nev=2)
    i = np.argmin(abs(vals - Eguess))
    v = vecs[:, i]
    N = len(rF)
    F, G = v[:N], v[N:]
    norm = 2 * np.pi * hh * np.sum(F * F + G * G)
    F, G = F / np.sqrt(norm), G / np.sqrt(norm)
    # mu = 2 pi q int r F G dr ; G averaged onto the F grid
    Gav = 0.5 * (G + np.r_[0.0, G[:-1]])
    mu = 2 * np.pi * Q * hh * np.sum(rF * F * Gav)
    return vals[i], mu, rF, F, G


# ----------------------------------------------------------------------------------------------
# 4. thin-ring theory (straight strip of width w with infinite-mass walls)
# ----------------------------------------------------------------------------------------------
def strip_mode(m, w):
    """Transverse mode of the strip: tan(k w) = -k/m (kappa-independent), E_perp = sqrt(m^2 + k^2).
    Returns k, M_eff = E_perp, and s = M_eff <y sigma_x>_0 = 2 M_eff mu_int / q."""
    if m == 0:
        k = np.pi / (2 * w)
    else:
        # root in (pi/2, pi)/w of m sin(kw) + k cos(kw) = 0
        k = brentq(lambda k: m * np.sin(k * w) + k * np.cos(k * w), (0.5 * np.pi + 1e-12) / w,
                   (np.pi - 1e-12) / w)
    Mf = np.sqrt(m * m + k * k)
    eta = k / (Mf + m)
    yFG = eta * (np.sin(k * w) / (4 * k * k) - w * np.cos(k * w) / (4 * k))
    norm = (1 + eta**2) * w / 2 + (1 - eta**2) * np.sin(k * w) / (2 * k)
    s = Mf * 2 * yFG / norm
    return k, Mf, s


# ----------------------------------------------------------------------------------------------
# 5. reference rings
# ----------------------------------------------------------------------------------------------
def kg_annulus_k(m, r1, r2, lkin):
    """Lowest k of a Klein-Gordon / Schroedinger particle, Dirichlet walls, order |l - alpha|."""
    n = abs(lkin)

    def d(k):
        return jv(n, k * r1) * yv(n, k * r2) - jv(n, k * r2) * yv(n, k * r1)
    kmax = 2.5 * np.pi / (r2 - r1) + 3 * n / r2 + 2
    ks = np.linspace(kmax * 1e-6, kmax, 6000)
    dv = d(ks)
    i = np.where(np.sign(dv[:-1]) != np.sign(dv[1:]))[0][0]
    return brentq(d, ks[i], ks[i + 1], xtol=1e-15)


def dirac_1d_ring(Mmass, R, nu):
    """Intrinsic 1D Dirac ring H = sigma_1 (nu / R) + M sigma_3 (tangent frame, nu = J_kin):
    E = sqrt(M^2 + nu^2/R^2), velocity <sigma_1> = (nu/R)/E, mu = q R <v> / 2."""
    E = np.sqrt(Mmass**2 + (nu / R) ** 2)
    mu = Q * R * (nu / R) / E / 2
    return E, mu
