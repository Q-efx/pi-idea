"""K2.sa3 - The E3 cube ledger with FIELDS: a 2D TMz Yee (FDTD) Poynting ledger.

E3 booked heat diffusing through the walls of a 1 m^3 cube: contents + what
crossed the walls = 100 %. Here the energy is electromagnetic. A light pulse
crosses a 1 m x 1 m square (the cube; in 2D it is a square column, so every
energy is in joule per metre of depth, J/m). Inside the square the material
conducts (sigma in S/m), so part of the pulse becomes Joule heat.

Local law (Poynting's theorem):  du/dt + div S = -J.E,
  u = eps0 E^2/2 + mu0 H^2/2,  S = E x H,  J = sigma E.
For TMz (E = Ez z, H = Hx x + Hy y):  Sx = -Ez Hy,  Sy = Ez Hx.

Yee leapfrog: Ez at integer steps n, H at half steps n+1/2, staggered by half a
cell. Summation by parts of the update equations gives an EXACT discrete
ledger, step n -> n+1, for any block of Ez nodes i0..i1, j0..j1 (plus the H
nodes strictly between them):

  W^n   = eps0/2 sum (Ez^n)^2 dA + mu0/2 sum H^{n-1/2}.H^{n+1/2} dA
  Q     = dt sum sigma ebar^2 dA,           ebar = (Ez^n + Ez^{n+1})/2
  F_out = dt dy sum_j [ -ebar(i1,j) Hy^{n+1/2}(i1+1/2,j) + ebar(i0,j) Hy^{n+1/2}(i0-1/2,j) ]
        + dt dx sum_i [  ebar(i,j1) Hx^{n+1/2}(i,j1+1/2) - ebar(i,j0) Hx^{n+1/2}(i,j0-1/2) ]
  W^{n+1} - W^n + Q + F_out = 0      (to round-off)

with the semi-implicit conductivity update
  eps0 (Ez^{n+1}-Ez^n)/dt + sigma ebar = (curl H^{n+1/2})_z .

Outer boundary: PEC (Ez = 0 on the outer nodes), far from the cube. A closed
box makes the whole-domain ledger exact too: W_total + heat = const.

Run from the project root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  .venv/bin/python experiments/k2/sa3_fdtd/fdtd_ledger.py
"""
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.integrate import cumulative_trapezoid
from scipy.special import erf

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import INK2, SERIES, c, eps0, mu0, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

HERE = Path(__file__).resolve().parent
ETA0 = np.sqrt(mu0 / eps0)


class Tee:
    def __init__(self, path):
        self.f = open(path, "w")
        self.out = sys.stdout

    def write(self, s):
        self.out.write(s)
        self.f.write(s)

    def flush(self):
        self.out.flush()
        self.f.flush()


# ------------------------------------------------------------------ the scheme
# rec columns (one row per step n; energies at time n, "step" terms for n -> n+1)
WE_C, WHP_C, WHA_C, WHB_C, WE_A, WHP_A, WHA_A, WHB_A, Q_S, QN_S, F_S, FO_S, FI_S, FN_S, FC_S, EMAX, \
    FR_S, FL_S, FT_S, FB_S = range(20)
NCOL = 20


@njit(cache=False)
def yee_run(Ez, Hx, Hy, ca, cb, sig, dt, dx, mu, eps, nsteps, i0, i1, j0, j1, snap_steps, snaps, qmap):
    """Leapfrog the 2D TMz Yee scheme with PEC outer walls and book every ledger term.

    Ez[i, j] = Ez(i dx, j dx)                (Nx+1, Ny+1), integer time n
    Hx[i, j] = Hx(i dx, (j+1/2) dx)          (Nx+1, Ny),   half time n-1/2 on entry
    Hy[i, j] = Hy((i+1/2) dx, j dx)          (Nx,   Ny+1), half time n-1/2 on entry
    Cube = Ez nodes i0..i1 x j0..j1 and the H nodes strictly between them.
    """
    Nx = Ez.shape[0] - 1
    Ny = Ez.shape[1] - 1
    dA = dx * dx
    ch = dt / (mu * dx)
    Hx_n = np.empty_like(Hx)
    Hy_n = np.empty_like(Hy)
    Ez_n = np.zeros_like(Ez)
    rec = np.zeros((nsteps, NCOL))
    isnap = 0
    for n in range(nsteps):
        # ---- H^{n+1/2} from H^{n-1/2} and E^n (Faraday)
        for i in range(Nx + 1):
            for j in range(Ny):
                Hx_n[i, j] = Hx[i, j] - ch * (Ez[i, j + 1] - Ez[i, j])
        for i in range(Nx):
            for j in range(Ny + 1):
                Hy_n[i, j] = Hy[i, j] + ch * (Ez[i + 1, j] - Ez[i, j])

        # ---- energies at time n (consistent product form + two naive forms)
        weC = 0.0; weA = 0.0; emax = 0.0
        for i in range(Nx + 1):
            for j in range(Ny + 1):
                e2 = Ez[i, j] * Ez[i, j]
                weA += e2
                if abs(Ez[i, j]) > emax:
                    emax = abs(Ez[i, j])
                if i0 <= i <= i1 and j0 <= j <= j1:
                    weC += e2
        hpC = 0.0; haC = 0.0; hbC = 0.0; hpA = 0.0; haA = 0.0; hbA = 0.0
        for i in range(Nx + 1):
            for j in range(Ny):
                p = Hx[i, j] * Hx_n[i, j]
                a = Hx[i, j] * Hx[i, j]
                b = 0.25 * (Hx[i, j] + Hx_n[i, j]) ** 2
                hpA += p; haA += a; hbA += b
                if i0 <= i <= i1 and j0 <= j <= j1 - 1:
                    hpC += p; haC += a; hbC += b
        for i in range(Nx):
            for j in range(Ny + 1):
                p = Hy[i, j] * Hy_n[i, j]
                a = Hy[i, j] * Hy[i, j]
                b = 0.25 * (Hy[i, j] + Hy_n[i, j]) ** 2
                hpA += p; haA += a; hbA += b
                if i0 <= i <= i1 - 1 and j0 <= j <= j1:
                    hpC += p; haC += a; hbC += b
        rec[n, WE_C] = 0.5 * eps * weC * dA
        rec[n, WHP_C] = 0.5 * mu * hpC * dA
        rec[n, WHA_C] = 0.5 * mu * haC * dA
        rec[n, WHB_C] = 0.5 * mu * hbC * dA
        rec[n, WE_A] = 0.5 * eps * weA * dA
        rec[n, WHP_A] = 0.5 * mu * hpA * dA
        rec[n, WHA_A] = 0.5 * mu * haA * dA
        rec[n, WHB_A] = 0.5 * mu * hbA * dA
        rec[n, EMAX] = emax

        # ---- E^{n+1} (Ampere + semi-implicit conduction), PEC: outer Ez stays 0
        for i in range(1, Nx):
            for j in range(1, Ny):
                curl = (Hy_n[i, j] - Hy_n[i - 1, j] - Hx_n[i, j] + Hx_n[i, j - 1]) / dx
                Ez_n[i, j] = ca[i, j] * Ez[i, j] + cb[i, j] * curl

        # ---- Joule heat n -> n+1 (consistent: sigma*ebar^2; naive: sigma*(E^n)^2)
        q = 0.0; qn = 0.0
        for i in range(Nx + 1):
            for j in range(Ny + 1):
                if sig[i, j] != 0.0:
                    eb = 0.5 * (Ez[i, j] + Ez_n[i, j])
                    dq = sig[i, j] * eb * eb * dt * dA
                    q += dq
                    qmap[i, j] += dq
                    qn += sig[i, j] * Ez[i, j] * Ez[i, j] * dt * dA
        rec[n, Q_S] = q
        rec[n, QN_S] = qn

        # ---- Poynting flux out of the cube, n -> n+1
        f = 0.0; fo = 0.0; fi = 0.0; fn = 0.0; fc = 0.0
        for j in range(j0, j1 + 1):
            # right face: Sx = -Ez Hy, Ez at i1, Hy at i1+1/2
            eb = 0.5 * (Ez[i1, j] + Ez_n[i1, j])
            d = -eb * Hy_n[i1, j] * dx * dt
            f += d
            rec[n, FR_S] += d
            if d > 0: fo += d
            else: fi -= d
            fn += -Ez[i1, j] * Hy_n[i1, j] * dx * dt
            hyT = 0.25 * (Hy[i1 - 1, j] + Hy_n[i1 - 1, j] + Hy[i1, j] + Hy_n[i1, j])
            fc += -Ez[i1, j] * hyT * dx * dt
            # left face: outward = -Sx, Ez at i0, Hy at i0-1/2
            eb = 0.5 * (Ez[i0, j] + Ez_n[i0, j])
            d = eb * Hy_n[i0 - 1, j] * dx * dt
            f += d
            rec[n, FL_S] += d
            if d > 0: fo += d
            else: fi -= d
            fn += Ez[i0, j] * Hy_n[i0 - 1, j] * dx * dt
            hyT = 0.25 * (Hy[i0 - 1, j] + Hy_n[i0 - 1, j] + Hy[i0, j] + Hy_n[i0, j])
            fc += Ez[i0, j] * hyT * dx * dt
        for i in range(i0, i1 + 1):
            # top face: Sy = Ez Hx, Ez at j1, Hx at j1+1/2
            eb = 0.5 * (Ez[i, j1] + Ez_n[i, j1])
            d = eb * Hx_n[i, j1] * dx * dt
            f += d
            rec[n, FT_S] += d
            if d > 0: fo += d
            else: fi -= d
            fn += Ez[i, j1] * Hx_n[i, j1] * dx * dt
            hxT = 0.25 * (Hx[i, j1 - 1] + Hx_n[i, j1 - 1] + Hx[i, j1] + Hx_n[i, j1])
            fc += Ez[i, j1] * hxT * dx * dt
            # bottom face: outward = -Sy, Ez at j0, Hx at j0-1/2
            eb = 0.5 * (Ez[i, j0] + Ez_n[i, j0])
            d = -eb * Hx_n[i, j0 - 1] * dx * dt
            f += d
            rec[n, FB_S] += d
            if d > 0: fo += d
            else: fi -= d
            fn += -Ez[i, j0] * Hx_n[i, j0 - 1] * dx * dt
            hxT = 0.25 * (Hx[i, j0 - 1] + Hx_n[i, j0 - 1] + Hx[i, j0] + Hx_n[i, j0])
            fc += -Ez[i, j0] * hxT * dx * dt
        rec[n, F_S] = f
        rec[n, FO_S] = fo
        rec[n, FI_S] = fi
        rec[n, FN_S] = fn
        rec[n, FC_S] = fc

        if isnap < snap_steps.size and n == snap_steps[isnap]:
            snaps[isnap, :, :] = Ez
            isnap += 1

        # ---- advance: (E^n, H^{n-1/2}) <- (E^{n+1}, H^{n+1/2})
        Ez, Ez_n = Ez_n, Ez
        Hx, Hx_n = Hx_n, Hx
        Hy, Hy_n = Hy_n, Hy
    return rec


# ----------------------------------------------------------------- the set-up
class Setup:
    """5 m x 3 m PEC box, 1 m x 1 m lossy square at x in [2,3] m, y in [1,2] m."""

    Lx, Ly = 5.0, 3.0
    cube = (2.0, 3.0, 1.0, 2.0)
    x0, y0 = 1.0, 1.5            # pulse centre at t = 0 [m]
    lam0, sx, sy = 0.2, 0.2, 0.25  # carrier wavelength, envelope widths [m]
    E0 = 1.0e3                   # peak field [V/m]

    def __init__(self, dx, sigma, courant=0.99):
        self.dx = dx
        self.sigma = sigma
        self.Nx = int(round(self.Lx / dx))
        self.Ny = int(round(self.Ly / dx))
        self.dt = courant * dx / (c * np.sqrt(2.0))   # 2D Courant limit: c dt <= dx/sqrt(2)
        xa, xb, ya, yb = self.cube
        self.i0, self.i1 = int(round(xa / dx)), int(round(xb / dx))
        self.j0, self.j1 = int(round(ya / dx)), int(round(yb / dx))
        # conductivity on Ez nodes; boundary nodes of the square get half weight (corners 1/4)
        # so that the conducting area is exactly 1 m^2 (dual-cell averaging at the interface)
        wx = np.zeros(self.Nx + 1); wx[self.i0:self.i1 + 1] = 1.0; wx[self.i0] = wx[self.i1] = 0.5
        wy = np.zeros(self.Ny + 1); wy[self.j0:self.j1 + 1] = 1.0; wy[self.j0] = wy[self.j1] = 0.5
        self.sig = sigma * wx[:, None] * wy[None, :]
        a = self.sig * self.dt / (2 * eps0)
        self.ca = (1 - a) / (1 + a)
        self.cb = (self.dt / eps0) / (1 + a)

    def fields(self):
        """Gaussian beam packet moving +x: Ez = E0 g(x-x0-ct) G(y), Hy = -Ez/eta0, Hx = G'(y) F/eta0."""
        dx, dt = self.dx, self.dt
        k0 = 2 * np.pi / self.lam0
        g = lambda xi: np.exp(-xi**2 / (2 * self.sx**2)) * np.cos(k0 * xi)
        # F = antiderivative of g (F(-inf) = 0), tabulated finely, for the Hx that makes div H = 0
        xi_t = np.linspace(-12 * self.sx, 12 * self.sx, 200001)
        F_t = cumulative_trapezoid(g(xi_t), xi_t, initial=0.0)
        F = lambda xi: np.interp(xi, xi_t, F_t, left=0.0, right=F_t[-1])
        G = lambda y: np.exp(-(y - self.y0)**2 / (2 * self.sy**2))
        dG = lambda y: -(y - self.y0) / self.sy**2 * G(y)
        xe = np.arange(self.Nx + 1) * dx
        ye = np.arange(self.Ny + 1) * dx
        xh = (np.arange(self.Nx) + 0.5) * dx
        yh = (np.arange(self.Ny) + 0.5) * dx
        Ez = self.E0 * g(xe - self.x0)[:, None] * G(ye)[None, :]
        Ez[0, :] = Ez[-1, :] = Ez[:, 0] = Ez[:, -1] = 0.0
        sh = c * dt / 2                                  # H lives at t = -dt/2
        Hy = -(self.E0 / ETA0) * g(xh - self.x0 + sh)[:, None] * G(ye)[None, :]
        Hx = (self.E0 / ETA0) * F(xe - self.x0 + sh)[:, None] * dG(yh)[None, :]
        return Ez, Hx, Hy

    def run(self, t_end, snap_times=()):
        n = int(np.ceil(t_end / self.dt))
        Ez, Hx, Hy = self.fields()
        snap_steps = np.array([int(round(t / self.dt)) for t in snap_times], dtype=np.int64)
        snaps = np.zeros((max(len(snap_steps), 1), self.Nx + 1, self.Ny + 1))
        qmap = np.zeros((self.Nx + 1, self.Ny + 1))
        t0 = time.time()
        rec = yee_run(Ez, Hx, Hy, self.ca, self.cb, self.sig, self.dt, self.dx, mu0, eps0, n,
                      self.i0, self.i1, self.j0, self.j1, snap_steps, snaps, qmap)
        self.wall = time.time() - t0
        self.n = n
        self.t = np.arange(n) * self.dt
        self.rec, self.snaps, self.qmap = rec, snaps, qmap
        return self


def cum_before(x):
    """sum_{k<n} x_k for n = 0..N-1 (step n -> n+1 terms booked up to time n)."""
    return np.concatenate(([0.0], np.cumsum(x)[:-1]))


def ledgers(s):
    r = s.rec
    W = r[:, WE_C] + r[:, WHP_C]
    WA = r[:, WE_C] + r[:, WHA_C]
    WB = r[:, WE_C] + r[:, WHB_C]
    Wall = r[:, WE_A] + r[:, WHP_A]
    WallA = r[:, WE_A] + r[:, WHA_A]
    WallB = r[:, WE_A] + r[:, WHB_A]
    Q, QN = cum_before(r[:, Q_S]), cum_before(r[:, QN_S])
    F, Fo, Fi = cum_before(r[:, F_S]), cum_before(r[:, FO_S]), cum_before(r[:, FI_S])
    FN, FC = cum_before(r[:, FN_S]), cum_before(r[:, FC_S])
    d = dict(W=W, Wall=Wall, Q=Q, Fo=Fo, Fi=Fi, F=F, W0=Wall[0])
    d["cube"] = W - W[0] + Q + F
    d["cube_split"] = W - W[0] + Q + Fo - Fi
    d["cube_naiveA"] = WA - WA[0] + Q + F
    d["cube_naiveB"] = WB - WB[0] + Q + F
    d["cube_naiveFlux"] = W - W[0] + Q + FN
    d["cube_naiveJoule"] = W - W[0] + QN + F
    d["cube_colloc"] = WB - WB[0] + QN + FC
    d["all"] = Wall - Wall[0] + Q
    d["all_naiveA"] = WallA - WallA[0] + Q
    d["all_naiveB"] = WallB - WallB[0] + Q
    d["all_naiveJoule"] = Wall - Wall[0] + QN
    d["all_colloc"] = WallB - WallB[0] + QN
    return d


def slab_absorption(k, sigma, L):
    """Plane wave, normal incidence, vacuum | conducting slab (eps0, sigma, thickness L) | vacuum.
    Airy/thin-film formula with n = sqrt(1 + i sigma/(omega eps0)), e^{-i omega t} convention."""
    w = k * c
    n2 = np.sqrt(1 + 1j * sigma / (w * eps0))
    r12 = (1 - n2) / (1 + n2)
    ph = np.exp(2j * n2 * k * L)
    r = r12 * (1 - ph) / (1 - r12**2 * ph)
    t = (1 - r12**2) * np.exp(1j * n2 * k * L) / (1 - r12**2 * ph)
    return 1 - abs(r)**2 - abs(t)**2, abs(r)**2, abs(t)**2


# ------------------------------------------------------------------- the runs
def main():
    sys.stdout = Tee(HERE / "output.txt")
    print("=" * 78)
    print("K2.sa3  FDTD (2D TMz Yee) Poynting ledger for the 1 m 'cube'  -  SI units")
    print("=" * 78)
    SIG = 2.0e-3            # S/m
    DX = 0.01               # m
    T_PASS = 16e-9          # first-pass window [s] (right-wall echo is back at x=3 m only after ~17 ns)
    T_LONG = 400e-9         # closed-box ("microwave oven") run [s]

    probe = Setup(DX, SIG)
    f0 = c / probe.lam0
    print(f"grid: {probe.Nx} x {probe.Ny} cells, dx = {DX*100:.1f} cm, box {probe.Lx} m x {probe.Ly} m, PEC walls")
    print(f"dt = 0.99 * dx/(c sqrt2) = {probe.dt*1e12:.3f} ps;  c dt/dx = {c*probe.dt/DX:.4f}")
    print(f"cube: Ez nodes i={probe.i0}..{probe.i1}, j={probe.j0}..{probe.j1}  (x 2..3 m, y 1..2 m)")
    print(f"pulse: lambda0 = {probe.lam0} m ({probe.lam0/DX:.0f} cells), f0 = {f0/1e9:.3f} GHz, "
          f"envelope sx = {probe.sx} m, sy = {probe.sy} m, E0 = {probe.E0:.0f} V/m")
    print(f"sigma = {SIG:.1e} S/m inside the cube;  sigma/(omega0 eps0) = {SIG/(2*np.pi*f0*eps0):.4f} (low loss)")
    print(f"omega0 dt = {2*np.pi*f0*probe.dt:.4f} rad  -> (omega0 dt)^2/4 = {(2*np.pi*f0*probe.dt)**2/4:.4f}")

    # ---------------- main runs: lossless and lossy, closed box, 400 ns
    runs = {}
    for name, sig in (("lossless", 0.0), ("lossy", SIG)):
        s = Setup(DX, sig).run(T_LONG, snap_times=(5.0e-9, 100e-9))
        runs[name] = (s, ledgers(s))
        print(f"  run '{name}': {s.n} steps in {s.wall:.1f} s")
    sL, dL = runs["lossless"]
    sS, dS = runs["lossy"]
    W0 = dS["W0"]
    nP = int(np.ceil(T_PASS / sS.dt))

    print("\n--- 1. the pulse (physical numbers, per metre of depth) ---")
    an = eps0 * probe.E0**2 * np.pi * probe.sx * probe.sy / 2 * (1 + np.exp(-(2 * np.pi / probe.lam0 * probe.sx)**2))
    print(f"  discrete pulse energy W(0) = {W0:.4e} J/m   (continuum estimate eps0 E0^2 pi sx sy/2 = {an:.4e} J/m)")
    print(f"  energy inside the cube at t=0: {dS['W'][0]/W0:.1e} of W(0)")
    th = 2 * np.pi * f0 * probe.dt / 2
    kh = np.arcsin(np.sin(th) / (c * probe.dt / DX))          # Yee dispersion along x: k dx/2
    vg = c * np.cos(kh) / np.cos(th)
    print(f"  Yee dispersion along x at lambda0: v_phase = {th/kh*DX/probe.dt/c:.5f} c, v_group = {vg/c:.5f} c")
    for name, (s, d) in runs.items():
        tt = s.t[:nP]
        for lab, Pin, Pout in (("all faces", s.rec[:nP, FI_S], s.rec[:nP, FO_S]),
                               ("left in / right out", np.maximum(-s.rec[:nP, FL_S], 0), np.maximum(s.rec[:nP, FR_S], 0))):
            t_in = np.sum(tt * Pin) / np.sum(Pin)
            t_out = np.sum(tt * Pout) / np.sum(Pout)
            print(f"  [{name}, {lab:19s}] energy-weighted mean entry {t_in*1e9:.3f} ns, exit {t_out*1e9:.3f} ns, "
                  f"transit {1e9*(t_out-t_in):.3f} ns  (1 m / c = {1e9/c:.3f} ns, 1 m / v_group = {1e9/vg:.3f} ns)")
        fl, fr, fb, ft = (np.sum(s.rec[:nP, k]) / d["W0"] for k in (FL_S, FR_S, FB_S, FT_S))
        print(f"  [{name}] net outflow per face over 0-16 ns (% of W(0)): left {100*fl:+.3f}, right {100*fr:+.3f}, "
              f"bottom {100*fb:+.3f}, top {100*ft:+.3f}")

    print("\n--- 2. ledger residuals, |W(t)-W(0) + heat + net outflow| / W(0) (worst over the window) ---")
    def worst(x, n=None):
        return np.max(np.abs(x[:n])) / W0
    rows = [
        ("cube, consistent (product H, ebar, staggered face)", "cube"),
        ("cube, consistent, flux split into gross in/out", "cube_split"),
        ("cube, naive energy: |H^{n-1/2}|^2 (own time level)", "cube_naiveA"),
        ("cube, naive energy: |(H^{n-1/2}+H^{n+1/2})/2|^2", "cube_naiveB"),
        ("cube, naive flux: Ez^n instead of ebar", "cube_naiveFlux"),
        ("cube, naive Joule: sigma (Ez^n)^2", "cube_naiveJoule"),
        ("cube, all naive + collocated face at boundary nodes", "cube_colloc"),
        ("whole box, consistent", "all"),
        ("whole box, naive energy |H^{n-1/2}|^2", "all_naiveA"),
        ("whole box, naive energy |H avg|^2", "all_naiveB"),
        ("whole box, naive Joule sigma (Ez^n)^2", "all_naiveJoule"),
        ("whole box, all naive", "all_colloc"),
    ]
    print(f"  {'':55s} {'lossless':>10s} {'lossy':>10s} {'lossy':>10s}")
    print(f"  {'':55s} {'0-16 ns':>10s} {'0-16 ns':>10s} {'0-400 ns':>10s}")
    for label, key in rows:
        print(f"  {label:55s} {worst(dL[key], nP):10.2e} {worst(dS[key], nP):10.2e} {worst(dS[key]):10.2e}")
    print(f"  final value (t=400 ns, signed), whole box lossy: consistent {dS['all'][-1]/W0:+.2e}, "
          f"naive Joule {dS['all_naiveJoule'][-1]/W0:+.3e}, naive A {dS['all_naiveA'][-1]/W0:+.2e}")
    iend = int(round(10e-9 / sS.dt))
    pred = 2 * np.tan(th) * np.tan(kh)
    print(f"  after the first pass (t = 10 ns, lossless): naive flux {dL['cube_naiveFlux'][iend]/W0:+.3e}, "
          f"collocated {dL['cube_colloc'][iend]/W0:+.3e}, naive A {dL['cube_naiveA'][iend]/W0:+.1e}, "
          f"naive B {dL['cube_naiveB'][iend]/W0:+.1e}")
    print(f"  post-hoc estimate for the naive flux: Ez^n and H^(n+1/2) half a cell apart -> per-face bias "
          f"+-tan(w dt/2) tan(k dx/2); in + out = {pred:.3e} of the throughput")
    print(f"  naive Joule over-count of the heat at 400 ns: {(cum_before(sS.rec[:, QN_S])[-1]/dS['Q'][-1]-1)*100:.3f} %"
          f"  (prediction sin^2(omega0 dt/2) = {100*np.sin(np.pi*f0*sS.dt)**2:.3f} %)")

    print("\n--- 3. 'forms change, total stays': the lossy cube, first pass (% of the energy that entered) ---")
    W, Q, Fo, Fi = dS["W"][:nP], dS["Q"][:nP], dS["Fo"][:nP], dS["Fi"][:nP]
    ref = W[0] + Fi[-1]
    print(f"  energy that entered the cube by 16 ns: {ref:.4e} J/m = {100*ref/W0:.2f} % of the pulse")
    print(f"  {'t (ns)':>7s} {'field in':>9s} {'heat':>8s} {'left':>8s} {'not yet in':>11s} {'sum':>18s}")
    for tns in (0, 3, 4, 5, 6, 7, 8, 10, 16):
        i = min(int(round(tns * 1e-9 / sS.dt)), nP - 1)
        parts = np.array([W[i], Q[i], Fo[i], ref - W[0] - Fi[i]]) / ref * 100
        print(f"  {sS.t[i]*1e9:7.2f} {parts[0]:9.3f} {parts[1]:8.3f} {parts[2]:8.3f} {parts[3]:11.3f} {parts.sum():18.12f}")
    absorbed = Q[-1] / W0
    print(f"  first-pass absorbed fraction: heat/pulse = {100*absorbed:.2f} %,  heat/entered = {100*Q[-1]/ref:.2f} %")
    print(f"  heat deposited: {Q[-1]:.4e} J/m;  field energy left in the cube at 16 ns: {W[-1]/W0:.1e} of W(0)")

    # analytic plane-wave cross-check (averaged over the pulse's energy spectrum)
    k0 = 2 * np.pi / probe.lam0
    kk = np.linspace(k0 - 6 / probe.sx, k0 + 6 / probe.sx, 4001)
    Sk = np.exp(-(kk - k0)**2 * probe.sx**2)
    A, R, T = slab_absorption(kk, SIG, 1.0)
    A_pw = np.sum(A * Sk) / np.sum(Sk)
    R_pw = np.sum(R * Sk) / np.sum(Sk)
    w0b = np.sqrt(2) * probe.sy
    zR = np.pi * w0b**2 / probe.lam0
    zmid = 2.5 - probe.x0
    wmid = w0b * np.sqrt(1 + (zmid / zR)**2)
    frac_mid = erf(np.sqrt(2) * 0.5 / wmid)
    print(f"  plane-wave slab (Airy formula, spectrum-averaged): absorbed {100*A_pw:.2f} %, reflected {100*R_pw:.4f} %,"
          f" 1-exp(-sigma eta0 L) = {100*(1-np.exp(-SIG*ETA0)):.2f} %")
    print(f"  paraxial Gaussian beam: waist {w0b:.3f} m, Rayleigh {zR:.2f} m, width at cube centre {wmid:.3f} m,"
          f" share inside |y-1.5|<0.5: {100*frac_mid:.1f} %  -> rough estimate {100*A_pw*frac_mid:.1f} %")

    print("\n--- 4. whole closed box ('microwave oven'), lossy ---")
    tau = eps0 / SIG * (probe.Lx * probe.Ly) / 1.0
    for tns in (0, 16, 50, 100, 200, 300, 399):
        i = min(int(round(tns * 1e-9 / sS.dt)), sS.n - 1)
        fc, fo_, q = dS["W"][i] / W0, (dS["Wall"][i] - dS["W"][i]) / W0, dS["Q"][i] / W0
        print(f"  t={sS.t[i]*1e9:6.1f} ns  field in cube {100*fc:7.3f} %  field elsewhere {100*fo_:7.3f} %  "
              f"heat {100*q:7.3f} %  sum {100*(fc+fo_+q):.12f} %")
    late = sS.t > 50e-9
    fit = np.polyfit(sS.t[late], np.log(dS["Wall"][late] / W0), 1)
    print(f"  fitted decay of total field energy (t > 50 ns): tau = {-1e9/fit[0]:.1f} ns "
          f"(mode-averaged estimate (eps0/sigma)(A_box/A_cube) = {tau*1e9:.1f} ns)")
    print(f"  lossless box: total W drift over {sL.n} steps = {np.max(np.abs(dL['all']))/W0:.1e};"
          f"  min over time of cube W = {dL['W'].min()/W0:+.1e} W(0)")

    # ---------------- resolution scan (first pass only)
    print("\n--- 5. resolution: the ledger is exact at every resolution, the physics converges ---")
    scan = []
    for dx in (0.02, 0.01, 0.005):
        s = Setup(dx, SIG).run(T_PASS)
        d = ledgers(s)
        scan.append((dx, d["Q"][-1] / d["W0"], worst_rel(d["cube"], d["W0"]), worst_rel(d["all"], d["W0"])))
        i10 = int(round(10e-9 / s.dt))
        a_ = np.pi * f0 * s.dt
        k_ = np.arcsin(np.sin(a_) / (c * s.dt / dx))
        print(f"  dx = {dx*100:4.1f} cm ({probe.lam0/dx:4.0f} cells/lambda0, {s.n:5d} steps, {s.wall:5.1f} s): "
              f"absorbed {100*scan[-1][1]:.3f} %   cube ledger {scan[-1][2]:.1e}   box ledger {scan[-1][3]:.1e}"
              f"\n      naive-flux residual at 10 ns {d['cube_naiveFlux'][i10]/d['W0']:+.2e} of W(0) = "
              f"{d['cube_naiveFlux'][i10]/(d['Fi'][i10]+d['Fo'][i10]):.3e} of (in+out) throughput;"
              f" per-face tan(w dt/2) tan(k dx/2) = {np.tan(a_)*np.tan(k_):.3e}")
    q1, q2, q3 = (x[1] for x in scan)
    p = np.log(abs(q1 - q2) / abs(q2 - q3)) / np.log(2)
    print(f"  observed convergence order {p:.2f}; Richardson extrapolation (order 2): {100*(q3+(q3-q2)/3):.3f} %")

    # ---------------- above the Courant limit
    print("\n--- 6. lesson: an exactly conserved ledger quantity must also be POSITIVE ---")
    cour = {}
    for S in (0.99, 1.02):
        s = Setup(0.02, 0.0, courant=S).run((N_COUR - 0.5) * 0.02 / (c * np.sqrt(2)) * S)
        r = s.rec
        Wp = r[:, WE_A] + r[:, WHP_A]
        Wsq = r[:, WE_A] + r[:, WHA_A]
        cour[S] = (np.arange(s.n), Wp / Wp[0], Wsq / Wsq[0], r[:, EMAX] / r[0, EMAX])
        k = s.n - 1
        print(f"  c dt = {S:.2f} x dx/sqrt2: after {s.n} steps  max|Ez|/max|Ez(0)| = {r[k, EMAX]/r[0, EMAX]:.2e},"
              f"  sum of squares/initial = {Wsq[k]/Wsq[0]:.2e},  product-form W/W(0) - 1 = {Wp[k]/Wp[0]-1:+.1e}")
    n_c, Wp_c, Wsq_c, Em_c = cour[1.02]
    big = np.argmax(Em_c > 1e3)
    print(f"  (S=1.02: max|Ez| passes 1e3 x initial at step {big}, where W/W(0) - 1 = {Wp_c[big]-1:+.1e})")

    s = Setup(0.02, 0.0, courant=1.02).run(239.5 * 0.02 / (c * np.sqrt(2)) * 1.02)
    Wp = s.rec[:, WE_A] + s.rec[:, WHP_A]
    print(f"  (continuing S=1.02 to 240 steps: W/W(0) - 1 = {Wp[-1]/Wp[0]-1:+.1e}: once the terms are ~1e16 x W(0)"
          f" the identity W = (huge) - (huge) is lost to floating-point cancellation)")

    figures(sL, dL, sS, dS, nP, cour)


N_COUR = 128


def worst_rel(x, W0):
    return np.max(np.abs(x)) / W0


# -------------------------------------------------------------------- figures
def figures(sL, dL, sS, dS, nP, cour):
    style()
    W0 = dS["W0"]
    div = LinearSegmentedColormap.from_list("div", [SERIES[1], "#fbd3bd", "#ffffff", "#bcd8f6", SERIES[0]])
    heat_cmap = LinearSegmentedColormap.from_list("heat", ["#ffffff", "#fde2cf", "#f8a46e", SERIES[1], "#9c3d0c"])

    # ---------- Figure 1: cube ledger, lossless and lossy, + snapshot + heat map
    fig, axs = plt.subplots(2, 2, figsize=(13, 8.6), gridspec_kw={"width_ratios": [1.25, 1]})
    for ax, (s, d, title) in zip((axs[0, 0], axs[0, 1]),
                                 ((sL, dL, "Lossless square (σ = 0)"),
                                  (sS, dS, f"Conducting square (σ = {sS.sigma*1e3:.0f} mS/m)"))):
        t = s.t[:nP] * 1e9
        W, Q, Fo, Fi = d["W"][:nP], d["Q"][:nP], d["Fo"][:nP], d["Fi"][:nP]
        ref = W[0] + Fi[-1]
        bands = [100 * W / ref, 100 * Q / ref, 100 * Fo / ref, 100 * (ref - W[0] - Fi) / ref]
        labels = ["field energy inside", "heat inside", "left through the walls", "not yet entered"]
        cols = [SERIES[0], SERIES[1], SERIES[2], "#d9d9d9"]
        if s.sigma == 0:
            bands.pop(1); labels.pop(1); cols.pop(1)
        ax.stackplot(t, *bands, colors=cols, labels=labels, alpha=0.92, edgecolor="#ffffff", linewidth=0.6)
        ax.set_xlim(0, t[-1]); ax.set_ylim(0, 102)
        ax.set_xlabel("time (ns)"); ax.set_ylabel("% of the energy that entered (0–16 ns)")
        err = np.max(np.abs(d["cube"][:nP])) / ref
        ax.set_title(f"{title}: worst ledger error {err:.0e}")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=4)
    # bottom row: field snapshot (lossy run) and the heat it left behind
    ax = axs[1, 0]
    sn = sS.snaps[0]
    vm = np.max(np.abs(sn))
    im = ax.imshow(sn.T, origin="lower", extent=[0, sS.Lx, 0, sS.Ly], cmap=div, vmin=-vm, vmax=vm)
    ax.plot([2, 3, 3, 2, 2], [1, 1, 2, 2, 1], color="#191919", lw=1.2)
    ax.text(2.5, 2.06, "the 1 m × 1 m square (σ)", ha="center", fontsize=8, color=INK2)
    ax.annotate("", xy=(4.3, 0.5), xytext=(3.6, 0.5), arrowprops=dict(arrowstyle="->", color=INK2))
    ax.text(3.95, 0.58, "pulse travels +x", ha="center", fontsize=8, color=INK2)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)"); ax.grid(False)
    ax.set_title("Ez at t = 5 ns: the pulse inside the square (PEC box 5 m × 3 m)")
    cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.set_label("Ez (V/m)", color=INK2, fontsize=8)
    cb.outline.set_visible(False)
    ax = axs[1, 1]
    i0, i1, j0, j1 = sS.i0, sS.i1, sS.j0, sS.j1
    qd = qmap_first_pass(sS, nP) / (sS.dx**2) * 1e9   # nJ/m^3 (per metre of depth: J per m^2 of section per m)
    sub = qd[i0:i1 + 1, j0:j1 + 1]
    im = ax.imshow(sub.T, origin="lower", extent=[2 - sS.dx / 2, 3 + sS.dx / 2, 1 - sS.dx / 2, 2 + sS.dx / 2],
                   cmap=heat_cmap, vmin=0)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)"); ax.grid(False)
    ax.set_title("Heat deposited in the square, first pass (0–16 ns)")
    cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.set_label("heat density (nJ/m³)", color=INK2, fontsize=8)
    cb.outline.set_visible(False)
    fig.tight_layout()
    save(fig, "k2/sa3_ledger.png")

    # ---------- Figure 2: residuals, consistent vs naive
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.6))
    ax = axs[0]
    t = sS.t[:nP] * 1e9
    floor = 1e-18
    series = [("consistent, lossless", dL["cube"], SERIES[0], "-"),
              ("consistent, lossy", dS["cube"], SERIES[2], "-"),
              ("naive energy |H^{n−½}|²", dS["cube_naiveA"], SERIES[1], "-"),
              ("naive energy |H avg|²", dS["cube_naiveB"], SERIES[3], "-"),
              ("naive flux (Ez^n, not time-averaged)", dS["cube_naiveFlux"], SERIES[4], "-"),
              ("naive Joule σ(Ez^n)²", dS["cube_naiveJoule"], SERIES[6], "-"),
              ("all naive, collocated face", dS["cube_colloc"], SERIES[7], "-")]
    for lab, x, col, ls in series:
        ax.semilogy(t, np.maximum(np.abs(x[:nP]) / W0, floor), color=col, ls=ls, lw=1.1, label=lab)
    ax.set_xlim(0, t[-1]); ax.set_ylim(1e-18, 1)
    ax.set_xlabel("time (ns)"); ax.set_ylabel("|ledger residual| / pulse energy")
    ax.set_title("Cube ledger, 0–16 ns (naive variants: lossy run)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=7)
    ax = axs[1]
    t = sS.t * 1e9
    series = [("consistent, lossless", dL["all"], SERIES[0]),
              ("consistent, lossy", dS["all"], SERIES[2]),
              ("naive energy |H^{n−½}|²", dS["all_naiveA"], SERIES[1]),
              ("naive energy |H avg|²", dS["all_naiveB"], SERIES[3]),
              ("naive Joule σ(Ez^n)²", dS["all_naiveJoule"], SERIES[6])]
    for lab, x, col in series:
        ax.semilogy(t, np.maximum(np.abs(x) / W0, floor), color=col, lw=1.0, label=lab)
    ax.set_xlim(0, t[-1]); ax.set_ylim(1e-18, 1)
    ax.set_xlabel("time (ns)"); ax.set_ylabel("|total field energy + heat − W(0)| / W(0)")
    ax.set_title("Whole PEC box, 0–400 ns (naive variants: lossy run)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=7)
    fig.tight_layout()
    save(fig, "k2/sa3_residuals.png")

    # ---------- Figure 3: oven + Courant lesson
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axs[0]
    W, Wall, Q = dS["W"], dS["Wall"], dS["Q"]
    ax.stackplot(t, 100 * W / W0, 100 * (Wall - W) / W0, 100 * Q / W0,
                 colors=[SERIES[0], "#9cc5f0", SERIES[1]], alpha=0.92, edgecolor="#ffffff", linewidth=0.4,
                 labels=["field energy inside the square", "field energy elsewhere in the box", "heat in the square"])
    ax.set_xlim(0, t[-1]); ax.set_ylim(0, 102)
    ax.set_xlabel("time (ns)"); ax.set_ylabel("% of the pulse energy W(0)")
    err = np.max(np.abs(dS["all"])) / W0
    ax.set_title(f"Closed PEC box ('microwave oven'): field + heat = 100 %  (worst error {err:.0e})")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    ax = axs[1]
    n, Wp, Wsq, Em = cour[1.02]
    ax.semilogy(n, np.abs(Wp), color=SERIES[0], label="product-form W / W(0) (the 'conserved' ledger)")
    ax.semilogy(n, Wsq, color=SERIES[1], label="Σ(ε₀E² + μ₀H²)/2 / initial (a positive energy)")
    ax.semilogy(n, Em, color=SERIES[7], ls="--", label="max |Ez| / initial")
    ax.set_xlabel("time step"); ax.set_ylabel("ratio to the value at step 0")
    ax.set_title("2 % above the Courant limit: ledger flat, fields explode")
    ax.legend(loc="upper left", fontsize=7)
    fig.tight_layout()
    save(fig, "k2/sa3_oven_courant.png")


def qmap_first_pass(s, nP):
    """Heat map of the first pass only: re-run the lossy set-up for nP steps (cheap)."""
    s2 = Setup(s.dx, s.sigma).run(nP * s.dt - 0.5 * s.dt)
    return s2.qmap


if __name__ == "__main__":
    main()
