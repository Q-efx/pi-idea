"""K7.sa4 core: a 2D Dirac 4-spinor in a static magnetic field B_z(x, y), p_z = 0.

Units and conventions (fixed for every K7.sa4 script)
    hbar = c = m = 1; lengths in lambda_C-bar = hbar/(mc), times in hbar/(mc^2).
    charge q (default q = -1: the electron, e > 0, q = -e); field B = B_z(x, y) z-hat, b = |q| B / m^2
    (so b = B / B_c with the Schwinger critical field B_c = m^2 c^2 / (e hbar)).
    Dirac representation: beta = diag(1, 1, -1, -1), alpha_i = [[0, s_i], [s_i, 0]],
    Sigma_i = diag(s_i, s_i), beta Sigma_i = diag(s_i, -s_i).
    Components psi = (psi0, psi1, psi2, psi3) = (upper up, upper down, lower up, lower down).
    Symmetric gauge for the uniform part: A = (b/2)(-y, x, 0); kinetic momentum pi = p - q A.
    H = alpha_x pi_x + alpha_y pi_y + beta m  +  h(x, y) beta Sigma_z,
        h = -mu' B_z, mu' = a q / (2m)   (Dirac-Pauli term in a pure magnetic field, anomaly a).

Propagators
    * split-step (Strang): exp(-i V dt/2) exp(-i K dt) exp(-i V dt/2),
        K = alpha.p + beta (exact in k-space: cos(E dt) - i sin(E dt) K_k / E),
        V = -q alpha.A + h beta Sigma_z (exact pointwise: alpha.A and beta Sigma_z commute,
            exp(i q alpha.A dt) = cos(q|A|dt) + i sin(q|A|dt) alpha.A/|A| because (alpha.A)^2 = A^2).
    * Chebyshev: exp(-i H tau) = sum_k c_k T_k(H/R), c_0 = J_0(R tau), c_k = 2 (-i)^k J_k(R tau); exact to
      ~1e-13 for any tau (independent reference for the split-step).
    * positive-energy projector P+ = (1 + H |H|^-1)/2 with |H|^-1 = f(H^2), f(y) = y^-1/2 expanded in
      Chebyshev polynomials on [y0, y1] (the spectrum of H^2 lies in [m^2, R^2] for a = 0 because
      beta anticommutes with alpha.pi also on the grid).
"""
import sys
import time
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev as npcheb
from scipy import fft as sfft
from scipy.special import jv

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import SERIES, save, style  # noqa: E402,F401

OUT = ROOT / "experiments" / "k7"
BSZ_DIAG = np.array([1.0, -1.0, -1.0, 1.0])          # diagonal of beta Sigma_z


def fft2(a):
    return sfft.fft2(a, axes=(-2, -1), workers=1)


def ifft2(a):
    return sfft.ifft2(a, axes=(-2, -1), workers=1)


class Grid2D:
    """Periodic N x N grid on [-L/2, L/2)^2 (index N//2 is the origin)."""

    def __init__(self, N, L):
        self.N, self.L = int(N), float(L)
        self.dx = self.L / self.N
        self.dA = self.dx**2
        self.x = (np.arange(self.N) - self.N // 2) * self.dx
        self.X, self.Y = np.meshgrid(self.x, self.x, indexing="ij")
        k = 2 * np.pi * np.fft.fftfreq(self.N, d=self.dx)
        self.KX, self.KY = np.meshgrid(k, k, indexing="ij")
        self.kp = self.KX + 1j * self.KY
        self.km = self.KX - 1j * self.KY
        self.E = np.sqrt(1.0 + self.KX**2 + self.KY**2)
        edge = 0.4 * self.L
        self.edge_mask = (np.abs(self.X) > edge) | (np.abs(self.Y) > edge)

    def __repr__(self):
        return f"Grid2D(N={self.N}, L={self.L:.2f}, dx={self.dx:.4f})"


class Field:
    """Static B_z(x, y) = b [1 + eps cos(x/w) exp(-y^2/(2 wy^2))] with
    A = (-b y/2, b x/2 + b eps w sin(x/w) exp(-y^2/(2 wy^2))), charge q, anomaly a."""

    def __init__(self, g, b, q=-1.0, a=0.0, eps=0.0, w=10.0, wy=10.0):
        self.g, self.b, self.q, self.a, self.eps, self.w, self.wy = g, b, q, a, eps, w, wy
        X, Y = g.X, g.Y
        env = np.exp(-Y**2 / (2 * wy**2))
        self.Ax = -0.5 * b * Y
        self.Ay = 0.5 * b * X + b * eps * w * np.sin(X / w) * env
        self.Bz = b * (1.0 + eps * np.cos(X / w) * env)
        self.Bz_analytic_check = None
        self.Ap = self.Ax + 1j * self.Ay
        self.Am = self.Ax - 1j * self.Ay
        self.Aabs = np.sqrt(self.Ax**2 + self.Ay**2)
        mu_prime = a * q / 2.0                       # anomalous moment a q/(2m)
        self.h = -mu_prime * self.Bz                 # coefficient of beta Sigma_z
        self.R = self.spectral_radius()

    def A_at(self, x0, y0):
        env = np.exp(-y0**2 / (2 * self.wy**2))
        return (-0.5 * self.b * y0,
                0.5 * self.b * x0 + self.b * self.eps * self.w * np.sin(x0 / self.w) * env)

    def spectral_radius(self):
        """Safe upper bound on ||H|| (kinetic max + potential max)."""
        g = self.g
        kin = float(g.E.max())
        pot = float(np.abs(self.q) * self.Aabs.max() + np.abs(self.h).max())
        return 1.02 * (kin + pot)

    def gap(self):
        """Lower bound on min |E| (exact m = 1 for a = 0; reduced by the Pauli term)."""
        return 1.0 - float(np.abs(self.h).max())

    # ------------------------------------------------------------------ operators
    def H(self, psi):
        """H psi for psi[4, N, N] (x space)."""
        g = self.g
        pk = fft2(psi)
        out_k = np.empty_like(pk)
        out_k[0] = pk[0] + g.km * pk[3]
        out_k[1] = pk[1] + g.kp * pk[2]
        out_k[2] = g.km * pk[1] - pk[2]
        out_k[3] = g.kp * pk[0] - pk[3]
        out = ifft2(out_k)
        q = self.q
        out[0] += -q * self.Am * psi[3] + self.h * psi[0]
        out[1] += -q * self.Ap * psi[2] - self.h * psi[1]
        out[2] += -q * self.Am * psi[1] - self.h * psi[2]
        out[3] += -q * self.Ap * psi[0] + self.h * psi[3]
        return out

    # ------------------------------------------------------------------ split-step
    def make_stepper(self, dt):
        g, q = self.g, self.q
        th = q * dt / 2.0                                   # half potential step
        cA = np.cos(th * self.Aabs)
        sA = th * np.sinc(th * self.Aabs / np.pi)            # sin(q|A|dt/2)/|A|
        sAp, sAm = 1j * sA * self.Ap, 1j * sA * self.Am
        ph = np.exp(-1j * self.h * dt / 2.0)                 # Pauli phase on beta Sigma_z = +1
        phc = np.conj(ph)
        cK = np.cos(g.E * dt)
        sK = -1j * np.sin(g.E * dt) / g.E
        km, kp = g.km, g.kp

        def half_V(p):
            n0 = cA * p[0] + sAm * p[3]
            n1 = cA * p[1] + sAp * p[2]
            n2 = cA * p[2] + sAm * p[1]
            n3 = cA * p[3] + sAp * p[0]
            return np.array([n0 * ph, n1 * phc, n2 * phc, n3 * ph])

        def full_K(p):
            pk = fft2(p)
            o = np.empty_like(pk)
            o[0] = cK * pk[0] + sK * (pk[0] + km * pk[3])
            o[1] = cK * pk[1] + sK * (pk[1] + kp * pk[2])
            o[2] = cK * pk[2] + sK * (km * pk[1] - pk[2])
            o[3] = cK * pk[3] + sK * (kp * pk[0] - pk[3])
            return ifft2(o)

        def step(p, n=1):
            for _ in range(n):
                p = half_V(full_K(half_V(p)))
            return p

        return step

    # ------------------------------------------------------------------ Chebyshev
    def cheb_evolve(self, psi, tau):
        """exp(-i H tau) psi, Chebyshev series with R = spectral bound (accuracy ~1e-13)."""
        R = self.R
        z = R * tau
        K = int(z + 12 * max(z, 1.0) ** (1 / 3) + 40)
        ks = np.arange(K + 1)
        c = 2.0 * (-1j) ** ks * jv(ks, z)
        c[0] = jv(0, z)
        # drop the negligible tail
        keep = np.nonzero(np.abs(c) > 1e-17)[0]
        K = int(keep.max()) if keep.size else 0
        t_prev = psi
        t_cur = self.H(psi) / R
        out = c[0] * t_prev + c[1] * t_cur
        for k in range(2, K + 1):
            t_next = 2.0 * self.H(t_cur) / R - t_prev
            out += c[k] * t_next
            t_prev, t_cur = t_cur, t_next
        return out

    # ------------------------------------------------------------------ energy projector
    def sign_H(self, psi, tol=1e-14):
        """sign(H) psi = H f(H^2) psi, f(y) = y^-1/2 on [y0, y1] (Chebyshev, three-term recursion)."""
        gap = self.gap()
        y0 = 0.98 * gap**2
        y1 = 1.01 * self.R**2
        kappa = y1 / y0
        rho = (np.sqrt(kappa) + 1) / (np.sqrt(kappa) - 1)
        deg = int(np.ceil(np.log(1.0 / tol) / np.log(rho))) + 8
        coef = npcheb.chebinterpolate(lambda u: 1.0 / np.sqrt(0.5 * (y1 - y0) * u + 0.5 * (y1 + y0)), deg)
        a_, b_ = 2.0 / (y1 - y0), -(y1 + y0) / (y1 - y0)

        def Yop(v):                                       # mapped H^2 in [-1, 1]
            return a_ * self.H(self.H(v)) + b_ * v

        t_prev = psi
        t_cur = Yop(psi)
        out = coef[0] * t_prev + coef[1] * t_cur
        for k in range(2, deg + 1):
            t_next = 2.0 * Yop(t_cur) - t_prev
            out += coef[k] * t_next
            t_prev, t_cur = t_cur, t_next
        return self.H(out)

    def project(self, psi, sign=+1):
        return 0.5 * (psi + sign * self.sign_H(psi))


# ---------------------------------------------------------------------- states
def gaussian_packet(fld, sigma, r0=(0.0, 0.0), p0=(0.0, 0.0), chi=(1.0, 0.0)):
    """Upper-component Gaussian (|psi|^2 std sigma per axis) x 2-spinor chi, lower components 0.
    The canonical momentum k0 = p0 + q A(r0) makes the kinetic momentum <pi> = p0."""
    g = fld.g
    Ax0, Ay0 = fld.A_at(*r0)
    k0x, k0y = p0[0] + fld.q * Ax0, p0[1] + fld.q * Ay0
    env = np.exp(-((g.X - r0[0]) ** 2 + (g.Y - r0[1]) ** 2) / (4 * sigma**2) + 1j * (k0x * g.X + k0y * g.Y))
    chi = np.asarray(chi, dtype=complex)
    chi = chi / np.linalg.norm(chi)
    psi = np.zeros((4, g.N, g.N), dtype=complex)
    psi[0], psi[1] = chi[0] * env, chi[1] * env
    return psi / np.sqrt(norm(psi, g))


def norm(psi, g):
    return float(np.sum(np.abs(psi) ** 2) * g.dA)


def positive_packet(fld, sigma, **kw):
    """Gaussian packet projected onto positive energy WITH the field; returns (psi, info)."""
    g = fld.g
    psi0 = gaussian_packet(fld, sigma, **kw)
    t0 = time.time()
    psi = fld.project(psi0, +1)
    kept = norm(psi, g)
    psi = psi / np.sqrt(kept)
    neg = norm(fld.project(psi, -1), g)               # residual negative-energy weight
    # free projector for comparison: negative-energy weight left by the FREE projection
    pk = fft2(psi0)
    Hk = np.empty_like(pk)
    Hk[0] = pk[0] + g.km * pk[3]
    Hk[1] = pk[1] + g.kp * pk[2]
    Hk[2] = g.km * pk[1] - pk[2]
    Hk[3] = g.kp * pk[0] - pk[3]
    psi_free = ifft2(0.5 * (pk + Hk / g.E))
    psi_free /= np.sqrt(norm(psi_free, g))
    neg_free = norm(fld.project(psi_free, -1), g)
    return psi, dict(kept=kept, neg_weight=neg, neg_weight_free_proj=neg_free, t_proj=time.time() - t0)


# ---------------------------------------------------------------------- observables
def observe(fld, psi, ref=None, with_energy=False):
    """Expectation values (normalised by the norm). Complex 'plus' combinations X + iY."""
    g, q = fld.g, fld.q
    dA = g.dA
    rho = np.sum(np.abs(psi) ** 2, axis=0)
    nrm = float(rho.sum() * dA)
    u01 = np.sum(np.conj(psi[0]) * psi[1]) * dA / nrm
    l23 = np.sum(np.conj(psi[2]) * psi[3]) * dA / nrm
    up = np.abs(psi[0]) ** 2 - np.abs(psi[1]) ** 2
    lo = np.abs(psi[2]) ** 2 - np.abs(psi[3]) ** 2
    Sz_up = float(up.sum() * dA / nrm)
    Sz_lo = float(lo.sum() * dA / nrm)
    pk = fft2(psi)
    wk = np.sum(np.abs(pk) ** 2, axis=0)
    wsum = wk.sum()
    px = float(np.sum(g.KX * wk) / wsum)
    py = float(np.sum(g.KY * wk) / wsum)
    Axm = float(np.sum(fld.Ax * rho) * dA / nrm)
    Aym = float(np.sum(fld.Ay * rho) * dA / nrm)
    pix, piy = px - q * Axm, py - q * Aym
    # Sigma.p in k space: (km psi1, kp psi0, km psi3, kp psi2)
    sp = (np.sum(np.conj(pk[0]) * g.km * pk[1]) + np.sum(np.conj(pk[1]) * g.kp * pk[0])
          + np.sum(np.conj(pk[2]) * g.km * pk[3]) + np.sum(np.conj(pk[3]) * g.kp * pk[2])) / wsum
    sa = (np.sum(np.conj(psi[0]) * fld.Am * psi[1]) + np.sum(np.conj(psi[1]) * fld.Ap * psi[0])
          + np.sum(np.conj(psi[2]) * fld.Am * psi[3]) + np.sum(np.conj(psi[3]) * fld.Ap * psi[2])) * dA / nrm
    Sdotpi = float(np.real(sp - q * sa))
    # X = beta (Sigma x pi)_z = beta (Sigma_x pi_y - Sigma_y pi_x); per 2-block sigma_x k_y - sigma_y k_x = i[[0, k-], [-k+, 0]]
    xp = (np.sum(np.conj(pk[0]) * 1j * g.km * pk[1]) + np.sum(np.conj(pk[1]) * (-1j) * g.kp * pk[0])
          - np.sum(np.conj(pk[2]) * 1j * g.km * pk[3]) - np.sum(np.conj(pk[3]) * (-1j) * g.kp * pk[2])) / wsum
    xa = (np.sum(np.conj(psi[0]) * 1j * fld.Am * psi[1]) + np.sum(np.conj(psi[1]) * (-1j) * fld.Ap * psi[0])
          - np.sum(np.conj(psi[2]) * 1j * fld.Am * psi[3]) - np.sum(np.conj(psi[3]) * (-1j) * fld.Ap * psi[2])) * dA / nrm
    Sxpi = float(np.real(xp - q * xa))
    # the two ladders of the conserved beta Sigma_z (2D): +1 = components (0, 3), -1 = components (1, 2)
    lad = {}
    for nm, comps in (("up", (0, 3)), ("dn", (1, 2))):
        wk_c = sum(np.abs(pk[c]) ** 2 for c in comps)
        rho_c = sum(np.abs(psi[c]) ** 2 for c in comps)
        wc = float(rho_c.sum() * dA)
        if wc > 1e-14:
            pxc = np.sum(g.KX * wk_c) / wk_c.sum() - q * np.sum(fld.Ax * rho_c) / rho_c.sum()
            pyc = np.sum(g.KY * wk_c) / wk_c.sum() - q * np.sum(fld.Ay * rho_c) / rho_c.sum()
            lad[nm] = (wc / nrm, complex(pxc + 1j * pyc))
        else:
            lad[nm] = (0.0, complex(np.nan))
    # beta (Sigma x pi)_z = i beta Sigma_z Sigma.pi ; computed as <psi| i bSz (Sigma.pi) psi>
    vx = 2 * np.real(np.sum(np.conj(psi[0]) * psi[3] + np.conj(psi[1]) * psi[2])) * dA / nrm
    vy = 2 * np.imag(np.sum(np.conj(psi[0]) * psi[3] - np.conj(psi[1]) * psi[2])) * dA / nrm
    out = dict(
        norm=nrm,
        S_up=complex(2 * u01), S_lo=complex(2 * l23),          # Sigma_+ = S_up + S_lo, (beta Sigma)_+ = S_up - S_lo
        Sz=Sz_up + Sz_lo, bSz=Sz_up - Sz_lo,
        pi=complex(pix + 1j * piy), p=complex(px + 1j * py),
        r=complex(np.sum(g.X * rho) * dA / nrm + 1j * np.sum(g.Y * rho) * dA / nrm),
        v=complex(vx + 1j * vy),
        Sdotpi=Sdotpi, Sxpi=Sxpi,
        w_up=lad["up"][0], pi_up=lad["up"][1], pi_dn=lad["dn"][1],
        edge=float(rho[g.edge_mask].sum() * dA / nrm),
    )
    if ref is not None:
        out["auto"] = complex(np.sum(np.conj(ref) * psi) * dA)
    if with_energy:
        out["E"] = float(np.real(np.sum(np.conj(psi) * fld.H(psi)) * dA / nrm))
    return out


def run(fld, psi, t_end, dt_obs, method="split", dt=0.05, ref=None, energy_every=0, verbose=True):
    """Evolve to t_end, recording observables every dt_obs. method: 'split' (Strang, step dt) or 'cheb'."""
    n_obs = int(round(t_end / dt_obs))
    rec = [observe(fld, psi, ref=ref, with_energy=bool(energy_every))]
    ts = [0.0]
    dt_eff = np.nan
    if method == "split":
        nsub = max(1, int(round(dt_obs / dt)))
        dt_eff = dt_obs / nsub                       # nearest step that divides the sampling interval
        step = fld.make_stepper(dt_eff)
    t0 = time.time()
    for i in range(1, n_obs + 1):
        if method == "split":
            psi = step(psi, nsub)
        else:
            psi = fld.cheb_evolve(psi, dt_obs)
        we = bool(energy_every) and (i % energy_every == 0)
        rec.append(observe(fld, psi, ref=ref, with_energy=we))
        ts.append(i * dt_obs)
        if verbose and (i % max(1, n_obs // 5) == 0):
            print(f"    t = {i * dt_obs:8.1f} / {t_end:.1f}  ({time.time() - t0:6.1f} s)  norm-1 = {rec[-1]['norm'] - 1:+.2e}"
                  f"  edge = {rec[-1]['edge']:.1e}", flush=True)
    keys = rec[0].keys()
    series = {k: np.array([r.get(k, np.nan) for r in rec]) for k in keys}
    if energy_every:
        series["E"] = np.array([r.get("E", np.nan) for r in rec])
    series["t"] = np.array(ts)
    series["dt_eff"] = np.array(dt_eff)
    return psi, series


# ---------------------------------------------------------------------- analysis helpers
def phase_slope(t, z, windows=2):
    """Frequency from the unwrapped phase of a complex signal z(t): least-squares slope over the full window.
    Error bar = max(regression standard error, spread of the slopes on `windows` equal sub-windows)."""
    ph = np.unwrap(np.angle(z))
    A = np.vstack([t, np.ones_like(t)]).T
    coef, res, *_ = np.linalg.lstsq(A, ph, rcond=None)
    resid = ph - A @ coef
    n = len(t)
    se = np.sqrt(np.sum(resid**2) / max(n - 2, 1) / np.sum((t - t.mean()) ** 2))
    subs = []
    for w in np.array_split(np.arange(n), windows):
        if len(w) > 3:
            subs.append(np.polyfit(t[w], ph[w], 1)[0])
    spread = (max(subs) - min(subs)) if len(subs) > 1 else 0.0
    return float(coef[0]), float(max(se, spread)), ph, float(np.max(np.abs(resid)))


def matrix_pencil(t, z, n_max=12, rcond=1e-10):
    """Matrix-pencil (Hua-Sarkar) frequencies/amplitudes of z(t) = sum_j c_j exp(i w_j t) (uniform t).
    Returns (w, c, damping) sorted by |c| descending."""
    dt = t[1] - t[0]
    N = len(z)
    Lp = N // 2
    Y = np.array([z[i:i + Lp + 1] for i in range(N - Lp)])
    U, s, Vh = np.linalg.svd(Y, full_matrices=False)
    M = int(min(n_max, np.sum(s > rcond * s[0])))
    V = Vh[:M].T                     # rows of Vh span {(lambda_k^j)_j}: use them without conjugation
    V1, V2 = V[:-1], V[1:]
    lam = np.linalg.eigvals(np.linalg.pinv(V1) @ V2)
    Z = np.vander(lam, N, increasing=True).T
    c = np.linalg.lstsq(Z, z, rcond=None)[0]
    w = np.angle(lam) / dt
    damp = np.log(np.abs(lam)) / dt
    order = np.argsort(-np.abs(c))
    return w[order], c[order], damp[order], s


def save_json(obj, name):
    import json

    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, complex):
            return [o.real, o.imag]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, dict):
            return {k: conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        return o

    path = OUT / name
    path.write_text(json.dumps(conv(obj), indent=1))
    print(f"  json -> {path}")
    return path


# ---------------------------------------------------------------------- grid choice
GOOD_N = (128, 160, 192, 224, 256, 320, 384, 448, 512)


def grid_for(b, sigma, R_orb=0.0, dx=None, n_sig=8.0, N_min=128):
    """Box that holds the packet (and its breathing between sigma and l_B^2/sigma) n_sig widths away from
    the edge around an orbit of radius R_orb centred at the origin; dx defaults to 1 (b >= 0.02) or 1.25."""
    l2 = 1.0 / b
    s_eff = max(sigma, l2 / sigma)
    L_need = 2.0 * (R_orb + n_sig * s_eff)
    dx = dx or (1.0 if b >= 0.02 else 1.25)
    for N in GOOD_N:
        if N >= N_min and N * dx >= L_need:
            return Grid2D(N, N * dx)
    raise ValueError(f"box too large: L_need = {L_need:.1f}, dx = {dx}")


def lb(b):
    return 1.0 / np.sqrt(b)


CKPT = OUT / "sa4_ckpt"
CKPT.mkdir(exist_ok=True)
