"""Core numerics for the Dirac Zitterbewegung (ZB) study, K5.sa1 (hypothesis H1: "ZB is the pi ring").

Natural units hbar = m = c = 1:
    reduced Compton wavelength  lambda_C-bar = hbar/(m c)      = 1
    pi-ring radius              R_pi = hbar/(2 m c)            = 1/2
    ZB angular frequency        2 m c^2 / hbar                 = 2
    ZB period                   pi hbar / (m c^2)              = pi

1D model: H = sigma_x p + sigma_z  (alpha = sigma_x, beta = sigma_z), velocity operator v = sigma_x.
For a single momentum p:  H_p = E_p (n_p . sigma), n_p = (p, 0, 1)/E_p, E_p = sqrt(1 + p^2).
Heisenberg: d sigma/dt = 2 E_p n_p x sigma, so the Bloch vector s precesses about n_p at rate 2 E_p:
    s(t) = (s.n) n + (s - (s.n) n) cos(2Et) + (n x s) sin(2Et).
Because v = sigma_x commutes with p, <v>(t) = sum_p |psi_p|^2 s_x^(p)(t) exactly, and
<x>(t) = <x>(0) + int_0^t <v> dt' (Ehrenfest), so
    <x>(t) = x0 + c_off + v_d t + sum_p w_p [ B_p sin(2E t) - C_p cos(2E t) ] / (2E_p)
with v_d = sum w (s.n) n_x,  B = s_x - (s.n) n_x,  C = (n x s)_x,  c_off = sum w C/(2E).
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "experiments"))
from common import SERIES, save, style  # noqa: E402,F401

R_PI = 0.5
T_ZB = np.pi
OMEGA_ZB = 2.0

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)


def si_units():
    """Key numbers in SI (CODATA via scipy.constants)."""
    from scipy import constants as K
    lam = K.hbar / (K.m_e * K.c)
    return dict(lambda_C_bar=lam, R_pi=lam / 2, omega_ZB=2 * K.m_e * K.c**2 / K.hbar,
                T_ZB=np.pi * K.hbar / (K.m_e * K.c**2), f_ZB=K.m_e * K.c**2 / (np.pi * K.hbar),
                t_unit=K.hbar / (K.m_e * K.c**2), tau_perp=np.pi * K.hbar / (2 * K.m_e * K.c**2))


def chi(theta, phi=0.0):
    """2-spinor with Bloch angles (theta, phi): (cos th/2, e^{i phi} sin th/2)."""
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])


# ----------------------------------------------------------------------------------------------
# 1D grid, initial state, propagators
# ----------------------------------------------------------------------------------------------
class Grid1D:
    def __init__(self, L, N):
        self.L, self.N = float(L), int(N)
        self.dx = self.L / self.N
        self.x = (np.arange(self.N) - self.N // 2) * self.dx
        self.k = 2 * np.pi * np.fft.fftfreq(self.N, d=self.dx)
        self.E = np.sqrt(1 + self.k**2)

    @classmethod
    def for_packet(cls, sigma, p0, t_max, dx_max=0.25, k_factor=12.0, pad=12.0):
        """Grid that resolves momenta up to |p0| + k_factor*sigma_p and holds the packet until t_max
        (every component moves at |group velocity| <= v_max < 1)."""
        sp = 1 / (2 * sigma)
        pmax = abs(p0) + k_factor * sp
        dx = min(dx_max, np.pi / (1.5 * pmax))          # k_Nyquist = pi/dx >= 1.5 pmax
        vmax = pmax / np.sqrt(1 + pmax**2)
        L = 2 * (vmax * t_max + pad * sigma) + 20.0
        N = int(2 ** np.ceil(np.log2(L / dx)))
        return cls(N * dx, N)


def packet1d(grid, sigma, p0, spinor, x0=0.0):
    """psi(x) = Gaussian (position std sigma, mean momentum p0) x constant spinor; shape (2, N)."""
    g = np.exp(-(grid.x - x0) ** 2 / (4 * sigma**2) + 1j * p0 * grid.x)
    psi = np.outer(spinor, g)
    return psi / np.sqrt(np.sum(np.abs(psi) ** 2) * grid.dx)


def to_k(psi):
    return np.fft.fft(psi, axis=-1)


def to_x(psik):
    return np.fft.ifft(psik, axis=-1)


def U_exact_1d(k, t):
    """exp(-i H_k t) = cos(E t) - i sin(E t) H_k / E, H_k = [[1, k], [k, -1]]."""
    E = np.sqrt(1 + k**2)
    c, s = np.cos(E * t), np.sin(E * t) / E
    return c - 1j * s, -1j * s * k, c + 1j * s          # U11, U12 (= U21), U22


def evolve_exact_1d(psik0, k, t):
    U11, U12, U22 = U_exact_1d(k, t)
    return np.array([U11 * psik0[0] + U12 * psik0[1], U12 * psik0[0] + U22 * psik0[1]])


def split_step_1d(psi, grid, dt, nsteps, V=None, record_every=None, observe=None):
    """Strang splitting  exp(-i(sz+V)dt/2) exp(-i sx p dt) exp(-i(sz+V)dt/2).
    The mass + potential part is exact in x space (diagonal), the alpha.p part exact in k space.
    For V = 0 this is still an O(dt^2) approximation (sx p and sz do not commute), which is what
    makes the comparison with the exact propagator a real test."""
    V = np.zeros(grid.N) if V is None else V
    ph_up = np.exp(-1j * (1 + V) * dt / 2)
    ph_dn = np.exp(-1j * (-1 + V) * dt / 2)
    ck, sk = np.cos(grid.k * dt), np.sin(grid.k * dt)
    a, b = psi[0].copy(), psi[1].copy()
    out = []
    for n in range(nsteps):
        a *= ph_up
        b *= ph_dn
        A, B = np.fft.fft(a), np.fft.fft(b)
        A, B = ck * A - 1j * sk * B, ck * B - 1j * sk * A
        a, b = np.fft.ifft(A), np.fft.ifft(B)
        a *= ph_up
        b *= ph_dn
        if record_every and observe and (n + 1) % record_every == 0:
            out.append(observe(np.array([a, b])))
    return np.array([a, b]), out


def mean_x(psi, grid):
    rho = np.sum(np.abs(psi) ** 2, axis=0)
    return np.sum(grid.x * rho) * grid.dx / (np.sum(rho) * grid.dx)


def mean_v(psi, grid):
    """<sigma_x> in x space."""
    return 2 * np.real(np.sum(np.conj(psi[0]) * psi[1])) * grid.dx


def project_energy_1d(psik, k, sign=+1):
    """P_pm = (1 pm H_k/E)/2 applied in k space."""
    E = np.sqrt(1 + k**2)
    a, b = psik
    Ha, Hb = a + k * b, k * a - b
    return 0.5 * np.array([a + sign * Ha / E, b + sign * Hb / E])


def bloch_decomposition_1d(psik, k):
    """Per-k weights and Bloch vectors -> exact smooth part (drift, centre offset) and
    oscillation coefficients of <x>(t).  Returns dict of arrays over k."""
    a, b = psik
    w = np.abs(a) ** 2 + np.abs(b) ** 2
    W = np.sum(w)
    wn = w / W
    with np.errstate(invalid="ignore", divide="ignore"):
        sx = np.where(w > 0, 2 * np.real(np.conj(a) * b) / w, 0)
        sy = np.where(w > 0, 2 * np.imag(np.conj(a) * b) / w, 0)
        sz = np.where(w > 0, (np.abs(a) ** 2 - np.abs(b) ** 2) / w, 0)
    E = np.sqrt(1 + k**2)
    nx, nz = k / E, 1 / E
    sn = sx * nx + sz * nz
    B = sx - sn * nx
    C = -nz * sy                       # (n x s)_x = n_y s_z - n_z s_y, n_y = 0
    return dict(w=wn, E=E, B=B, C=C, v_d=np.sum(wn * sn * nx), c_off=np.sum(wn * C / (2 * E)))


def x_from_decomposition(dec, t):
    """<x>(t) - <x>(0) from the per-k Bloch precession (exact for V = 0)."""
    t = np.atleast_1d(t)
    ph = 2 * np.outer(t, dec["E"])
    osc = (np.sin(ph) * dec["B"] + (1 - np.cos(ph)) * dec["C"]) / (2 * dec["E"])
    return dec["v_d"] * t + osc @ dec["w"]


# ----------------------------------------------------------------------------------------------
# continuum (grid-free) analytic expectation for a Gaussian x constant spinor
# ----------------------------------------------------------------------------------------------
def gauss_p_quadrature(sigma, p0, n=20001, width=10.0):
    sp = 1 / (2 * sigma)
    p = np.linspace(p0 - width * sp, p0 + width * sp, n)
    w = np.exp(-(p - p0) ** 2 / (2 * sp**2))
    w[0] *= 0.5
    w[-1] *= 0.5
    return p, w / w.sum()


def analytic_1d(t, sigma, p0, theta, phi=0.0, n=20001):
    """X(t) = <x>(t) - x0 - c_off - v_d t (pure oscillation), v_d, c_off, envelope Z(t)
    for psi = Gaussian x chi(theta, phi), from per-momentum Bloch precession (continuum)."""
    p, w = gauss_p_quadrature(sigma, p0, n)
    E = np.sqrt(1 + p**2)
    s = np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
    nx, nz = p / E, 1 / E
    sn = s[0] * nx + s[2] * nz
    B = s[0] - sn * nx
    C = -nz * s[1]
    v_d = np.sum(w * sn * nx)
    c_off = np.sum(w * C / (2 * E))
    t = np.atleast_1d(t)
    X = np.empty(t.size)
    Z = np.empty(t.size, dtype=complex)
    for i0 in range(0, t.size, 256):
        tt = t[i0:i0 + 256]
        ph = 2 * np.outer(tt, E)
        X[i0:i0 + 256] = ((np.sin(ph) * B - np.cos(ph) * C) / (2 * E)) @ w
        # complex amplitude: X = Im[ sum w (B - iC)/(2E) e^{2iEt} ], envelope = |Z|
        Z[i0:i0 + 256] = (np.exp(1j * ph) * ((B - 1j * C) / (2 * E))) @ w
    return dict(X=X, Z=Z, v_d=v_d, c_off=c_off, invE3=np.sum(w / E**3))


def first_period_amplitude(t, X, t0=0.0, T=np.pi):
    m = (t >= t0 - 1e-12) & (t <= t0 + T + 1e-12)
    return 0.5 * (X[m].max() - X[m].min())
