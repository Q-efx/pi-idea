"""Core numerics for K5.sa3: charge and momentum circulation inside free 3D Dirac wave packets.

Units: hbar = m = c = e = 1  ->  lambda_C-bar = 1, mu_B = e*hbar/(2m) = 1/2, J in units of hbar.
Dirac representation, H = alpha.p + beta. Charge density rho = psi^dag psi, current j = psi^dag alpha psi
(charge +1; the sign of e only flips mu, not g).

Two independent routes:
  * Grid3D / densities(): periodic 3D FFT grid (spectral derivatives), everything computed pointwise.
  * radial.py: semi-analytic radial form psi = (f(r) chi_up, i sigma.rhat g(r) chi_up) of the same packet.

Densities used (derivations in NOTES.md):
  Gordon (Hamiltonian form, uses the Dirac equation i d_t psi = H psi):
      psi^dag alpha psi = Re(psi^dag beta p psi)              convection   j_conv
                        + 1/2 curl(psi^dag beta Sigma psi)    spin         j_spin
                        + 1/2 d_t(psi^dag (-i beta alpha) psi) polarisation j_pol
  Belinfante (symmetric) momentum density:
      P = 1/2 Re[psi^dag p psi + psi^dag alpha H psi]    (mean of canonical momentum density and energy flux)
        = Re(psi^dag p psi) + 1/4 curl(psi^dag Sigma psi)
  energy density eps = Re(psi^dag H psi).
"""
import numpy as np
from scipy import fft as sfft

S0 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
Z2 = np.zeros((2, 2), dtype=complex)
ALPHA = [np.block([[Z2, s], [s, Z2]]) for s in (SX, SY, SZ)]
BETA = np.block([[S0, Z2], [Z2, -S0]])
SIGMA = [np.block([[s, Z2], [Z2, s]]) for s in (SX, SY, SZ)]
I4 = np.eye(4, dtype=complex)
BSIGMA = [BETA @ S for S in SIGMA]                  # beta Sigma (magnetisation matrix)
QPOL = [-1j * BETA @ A for A in ALPHA]              # -i beta alpha (Hermitian; polarisation matrix)


def fftn(a):
    return sfft.fftn(a, axes=(-3, -2, -1), workers=1)


def ifftn(a):
    return sfft.ifftn(a, axes=(-3, -2, -1), workers=1)


def matvec(M, psi):
    """Apply a constant 4x4 matrix to a spinor field psi[4, ...] (skips zero entries)."""
    out = np.zeros_like(psi)
    for i in range(4):
        for j in range(4):
            if M[i, j] != 0:
                out[i] += M[i, j] * psi[j]
    return out


def bil(a, M, b):
    """Pointwise bilinear a^dag M b for spinor fields a[4,...], b[4,...]."""
    out = np.zeros(a.shape[1:], dtype=complex)
    for i in range(4):
        for j in range(4):
            if M[i, j] != 0:
                out += M[i, j] * np.conj(a[i]) * b[j]
    return out


def dens(a, b=None):
    """Pointwise a^dag b (identity matrix)."""
    b = a if b is None else b
    return np.einsum("i...,i...->...", np.conj(a), b)


class Grid3D:
    """Periodic N^3 grid on [-L/2, L/2)^3, arrays kept in FFT order (index 0 = origin)."""

    def __init__(self, N, L):
        self.N, self.L = int(N), float(L)
        self.dx = self.L / self.N
        self.dV = self.dx**3
        x = np.fft.fftfreq(self.N, d=1.0 / self.L)          # 0, dx, ..., -dx
        k = 2 * np.pi * np.fft.fftfreq(self.N, d=self.dx)
        self.ktrue = k.copy()
        k[self.N // 2] = 0.0                                 # drop Nyquist mode for odd derivatives
        self.nyq_mask = (np.arange(self.N) != self.N // 2).astype(float)
        self.x1, self.k1 = x, k
        self.X, self.Y, self.Z = x[:, None, None], x[None, :, None], x[None, None, :]
        self.KX, self.KY, self.KZ = k[:, None, None], k[None, :, None], k[None, None, :]
        self.K2 = self.KX**2 + self.KY**2 + self.KZ**2
        self.E = np.sqrt(1.0 + self.K2)
        self.K = (self.KX, self.KY, self.KZ)
        self.R = (self.X, self.Y, self.Z)

    # ---------------------------------------------------------------- spinors in k-space
    def spinor(self, kind):
        """Free spinors on the k-grid, shape (4,N,N,N).
        u_up/u_dn: positive energy, canonical (Newton-Wigner) spin chi_up/chi_dn;
        w_up/w_dn: negative energy, lower 2-spinor chi_up/chi_dn (Sigma_z = +1/-1 at rest)."""
        KX, KY, KZ, E = self.KX, self.KY, self.KZ, self.E
        n = np.sqrt((E + 1) / (2 * E))
        a = 1.0 / (E + 1)
        kp, km = (KX + 1j * KY) * a, (KX - 1j * KY) * a
        kz = KZ * a
        one = np.ones_like(E)
        zero = np.zeros_like(E)
        if kind == "u_up":       # (chi_up, sigma.k chi_up/(E+1)),  sigma.k chi_up = (kz, k+)
            comps = (one, zero, kz * one, kp * one)
        elif kind == "u_dn":     # sigma.k chi_dn = (k-, -kz)
            comps = (zero, one, km * one, -kz * one)
        elif kind == "w_up":     # (-sigma.k chi_up/(E+1), chi_up)
            comps = (-kz * one, -kp * one, one, zero)
        elif kind == "w_dn":
            comps = (-km * one, kz * one, zero, one)
        else:
            raise ValueError(kind)
        return np.array([n * c for c in comps], dtype=complex)

    def gauss(self, sigma):
        """Isotropic Gaussian amplitude phi(k) = exp(-k^2 sigma^2): position std sigma per axis.
        Uses the true k (not the Nyquist-zeroed one) and sets the Nyquist planes to exactly 0."""
        kt, m = self.ktrue, self.nyq_mask
        return (np.exp(-kt[:, None, None]**2 * sigma**2) * np.exp(-kt[None, :, None]**2 * sigma**2)
                * np.exp(-kt[None, None, :]**2 * sigma**2) * m[:, None, None] * m[None, :, None] * m[None, None, :])

    # ---------------------------------------------------------------- operators
    def H_k(self, pk):
        out = matvec(BETA, pk)
        for a in range(3):
            out += self.K[a] * matvec(ALPHA[a], pk)
        return out

    def proj_k(self, pk, sign):
        """Energy projector Lambda_(+/-) = (1 +/- H/E)/2 in k-space."""
        return 0.5 * (pk + sign * self.H_k(pk) / self.E)

    def evolve_k(self, pk, t):
        pp, pm = self.proj_k(pk, +1), self.proj_k(pk, -1)
        return pp * np.exp(-1j * self.E * t) + pm * np.exp(1j * self.E * t)

    def to_x(self, pk):
        return ifftn(pk)

    def to_k(self, px):
        return fftn(px)

    def deriv(self, px, a):
        """-i d/dx_a psi (momentum operator p_a) of a spinor (or scalar) field."""
        return ifftn(self.K[a] * fftn(px))

    def curl(self, F):
        """Spectral curl of a real vector field F[3,N,N,N]."""
        Fk = fftn(F)
        kx, ky, kz = self.K
        ck = 1j * np.array([ky * Fk[2] - kz * Fk[1], kz * Fk[0] - kx * Fk[2], kx * Fk[1] - ky * Fk[0]])
        return ifftn(ck).real

    def integ(self, f):
        return float(np.real(f.sum()) * self.dV)


def make_state(g, sigma, mix=None):
    """k-space state. mix: list of (weight_amplitude, kind). Default: pure u_up. Normalised in x-space."""
    mix = mix or [(1.0, "u_up")]
    phi = g.gauss(sigma)
    pk = sum(c * phi * g.spinor(kind) for c, kind in mix)
    px = g.to_x(pk)
    nrm = np.sqrt(g.integ(dens(px).real))
    return pk / nrm, px / nrm


def mu_z_of(g, j):
    """mu_z = 1/2 int (x j_y - y j_x) d^3x."""
    return 0.5 * g.integ(g.X * j[1] - g.Y * j[0])


def Lz_moment(g, F):
    """int (x F_y - y F_x) d^3x."""
    return g.integ(g.X * F[1] - g.Y * F[0])


def densities(g, pk, px=None, want_fields=False, huang=False):
    """All densities and integrals for one state at one time.
    Returns dict of scalars (and fields if want_fields)."""
    if px is None:
        px = g.to_x(pk)
    out = {}
    Hx = g.to_x(g.H_k(pk))                               # H psi;  d_t psi = -i H psi
    rho = dens(px).real
    eps = dens(px, Hx).real
    out["norm"] = g.integ(rho)
    out["H"] = g.integ(eps)
    out["Sz"] = g.integ(bil(px, SIGMA[2], px).real)
    out["bSz"] = g.integ(bil(px, BSIGMA[2], px).real)
    out["r_perp"] = g.integ(np.sqrt(g.X**2 + g.Y**2) * rho)
    out["r"] = g.integ(np.sqrt(g.X**2 + g.Y**2 + g.Z**2) * rho)
    out["xmean"] = [g.integ(R * rho) for R in g.R]
    # current and Gordon parts
    j = np.array([bil(px, ALPHA[a], px).real for a in range(3)])
    jconv = np.empty_like(j)
    Pcan = np.empty_like(j)
    Lz = 0.0
    for a in range(3):
        pa = g.deriv(px, a)
        jconv[a] = bil(px, BETA, pa).real
        Pcan[a] = dens(px, pa).real
        if a == 0:
            Lz -= g.integ(dens(px, g.Y * pa).real)       # -y p_x
        elif a == 1:
            Lz += g.integ(dens(px, g.X * pa).real)       # +x p_y
        del pa
    Mag = np.array([bil(px, BSIGMA[b], px).real for b in range(3)])
    jspin = 0.5 * g.curl(Mag)
    # j_pol = 1/2 d_t(psi^dag Q psi) = Re(psi^dag Q d_t psi) = Re(-i psi^dag Q H psi) = Im(psi^dag Q H psi)
    jpol = np.array([bil(px, QPOL[a], Hx).imag for a in range(3)])
    out["Lz"] = Lz
    out["Jz"] = Lz + 0.5 * out["Sz"]
    out["gordon_resid"] = float(np.abs(j - jconv - jspin - jpol).max() / np.abs(j).max())
    out["mu"] = mu_z_of(g, j)
    out["mu_conv"] = mu_z_of(g, jconv)
    out["mu_spin"] = mu_z_of(g, jspin)
    out["mu_pol"] = mu_z_of(g, jpol)
    out["alpha_mean"] = [g.integ(c) for c in j]
    # Belinfante momentum density, two forms
    Sden = np.array([bil(px, SIGMA[b], px).real for b in range(3)])
    PB = Pcan + 0.25 * g.curl(Sden)
    PB2 = np.array([0.5 * (Pcan[a] + bil(px, ALPHA[a], Hx).real) for a in range(3)])
    out["belinf_resid"] = float(np.abs(PB - PB2).max() / np.abs(PB).max())
    del PB2
    out["P_tot"] = [g.integ(c) for c in PB]
    out["J_belinf"] = Lz_moment(g, PB)
    out["J_can_orbital"] = Lz_moment(g, Pcan)
    out["J_spinterm"] = Lz_moment(g, 0.25 * g.curl(Sden))
    # canonical energy flux moment (not J: gives L + 2S)
    out["J_energyflux_can"] = Lz_moment(g, np.array([bil(px, ALPHA[a], Hx).real for a in range(3)]))
    if huang:
        # <r x alpha>_z split into intraband (Lambda+ r Lambda+ x Lambda+ alpha Lambda+) and interband parts
        tot = 0.0 + 0.0j
        inter = 0.0 + 0.0j
        for a, (R, sgn) in ((1, (g.X, +1)), (0, (g.Y, -1))):
            ca = matvec(ALPHA[a], px)
            cm = g.to_x(g.proj_k(g.to_k(ca), -1))
            tot += sgn * np.sum(dens(px, R * ca)) * g.dV
            inter += sgn * np.sum(dens(px, R * cm)) * g.dV
        out["mu_huang_total"] = 0.5 * tot
        out["mu_huang_inter"] = 0.5 * inter
        out["mu_huang_intra"] = 0.5 * (tot - inter)
    # z = 0 plane (index 0 in FFT order): azimuthal components for the circulation analysis
    X2, Y2 = np.broadcast_arrays(g.X[:, :, 0], g.Y[:, :, 0])
    rp = np.sqrt(X2**2 + Y2**2)
    with np.errstate(invalid="ignore", divide="ignore"):
        az = lambda F: (X2 * F[1][:, :, 0] - Y2 * F[0][:, :, 0]) / rp   # noqa: E731
        out["plane"] = dict(r_perp=rp, rho=rho[:, :, 0], eps=eps[:, :, 0], j_phi=az(j), P_phi=az(PB),
                            jconv_phi=az(jconv), jspin_phi=az(jspin), jpol_phi=az(jpol),
                            j_rad=(X2 * j[0][:, :, 0] + Y2 * j[1][:, :, 0]) / rp, j_z=j[2][:, :, 0].copy())
    if want_fields:
        out["fields"] = dict(rho=rho, eps=eps, j=j, jconv=jconv, jspin=jspin, jpol=jpol, PB=PB, Pcan=Pcan)
    return out


def kspace_predictions(sigma, nk=20000):
    """Pencil predictions as 1D k-integrals over |phi|^2 ~ exp(-2 k^2 sigma^2) k^2 dk."""
    kmax = 9.0 / sigma
    k = np.linspace(0, kmax, nk)
    w = k**2 * np.exp(-2 * k**2 * sigma**2)
    E = np.sqrt(1 + k**2)

    def avg(f):
        return np.trapezoid(w * f, k) / np.trapezoid(w, k)

    return dict(
        H=avg(E), Sz=avg((E + 2) / (3 * E)), bSz=avg((2 * E + 1) / (3 * E)),
        mu=avg((2 * E + 1) / (6 * E**2)), mu_conv=-avg((E - 1) / (6 * E)),
        mu_spin=avg((2 * E + 1) / (6 * E)), mu_pol=-avg(k**2 / (6 * E**2)),
        Lz=avg((E - 1) / (3 * E)), invE=avg(1 / E))
