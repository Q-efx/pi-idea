"""K7.sa1 - 1D (quasi-1D) Euler finite-volume core, written for this track.

Godunov-type scheme:
  * flux = exact Riemann solution sampled at x/t = 0 (Toro, "Riemann Solvers and
    Numerical Methods for Fluid Dynamics", ch. 4, incl. the vacuum cases of sec. 4.6
    -- section numbers to verify), so a cell next to vacuum is handled exactly;
  * MUSCL reconstruction of primitive variables (minmod), falls back to first
    order in a cell if a reconstructed face state is not physical;
  * SSP-RK2 (Heun) in time;
  * quasi-1D option: cross-section A(x) at the faces, source p_i (A_{i+1/2}-A_{i-1/2})
    (well balanced at rest);
  * boundary codes: 0 = reflecting wall, 1 = transmissive, 2 = stagnation reservoir
    (subsonic inflow at fixed stagnation p0, rho0, outgoing Riemann invariant kept).

Vacuum: a cell with rho <= RHO_VAC is treated as empty in the Riemann problems (its
conserved content is never altered, so conservation stays exact); a negative
p from round-off is clipped to P_MIN in the primitive variables only. Both
thresholds are module-level and their effect is measured in sa1_vacuum_release.py.

Ledgers: every boundary flux is accumulated with the same weights as the RK2
update, so  content(t) - content(0) = time-integrated boundary flux  (+ wall force
term for momentum in quasi-1D) to round-off.
"""
import numpy as np
from numba import njit

RHO_VAC_DEFAULT = 1e-30
P_MIN_DEFAULT = 1e-300


# --------------------------------------------------------------------------- exact Riemann
@njit(cache=True)
def _fk(p, rk, pk, ck, g):
    if p > pk:
        ak = 2.0 / ((g + 1.0) * rk)
        bk = (g - 1.0) / (g + 1.0) * pk
        q = np.sqrt(ak / (p + bk))
        return (p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (bk + p))
    pr = p / pk
    return (2.0 * ck / (g - 1.0) * (pr ** ((g - 1.0) / (2.0 * g)) - 1.0),
            1.0 / (rk * ck) * pr ** (-(g + 1.0) / (2.0 * g)))


@njit(cache=True)
def star(rL, uL, pL, cL, rR, uR, pR, cR, g):
    """p*, u* (no vacuum).  Two-rarefaction guess + safeguarded Newton."""
    z = (g - 1.0) / (2.0 * g)
    num = cL + cR - 0.5 * (g - 1.0) * (uR - uL)
    p = (num / (cL / pL ** z + cR / pR ** z)) ** (1.0 / z)
    if not p > 0.0:
        p = 1e-300
    for _ in range(200):
        fL, dL = _fk(p, rL, pL, cL, g)
        fR, dR = _fk(p, rR, pR, cR, g)
        pn = p - (fL + fR + uR - uL) / (dL + dR)
        if pn <= 0.0:
            pn = 1e-3 * p
        if abs(pn - p) <= 1e-15 * (pn + p):
            p = pn
            break
        p = pn
    fL, dL = _fk(p, rL, pL, cL, g)
    fR, dR = _fk(p, rR, pR, cR, g)
    u = 0.5 * (uL + uR) + 0.5 * (fR - fL)
    return p, u


@njit(cache=True)
def _left_fan(xi, rL, uL, pL, cL, g):
    c = 2.0 / (g + 1.0) * (cL + 0.5 * (g - 1.0) * (uL - xi))
    u = 2.0 / (g + 1.0) * (cL + 0.5 * (g - 1.0) * uL + xi)
    return rL * (c / cL) ** (2.0 / (g - 1.0)), u, pL * (c / cL) ** (2.0 * g / (g - 1.0))


@njit(cache=True)
def _right_fan(xi, rR, uR, pR, cR, g):
    c = 2.0 / (g + 1.0) * (cR - 0.5 * (g - 1.0) * (uR - xi))
    u = 2.0 / (g + 1.0) * (-cR + 0.5 * (g - 1.0) * uR + xi)
    return rR * (c / cR) ** (2.0 / (g - 1.0)), u, pR * (c / cR) ** (2.0 * g / (g - 1.0))


@njit(cache=True)
def riemann(rL, uL, pL, rR, uR, pR, g, xi, rho_vac):
    """Exact solution of the Riemann problem sampled at x/t = xi.
    Returns (rho, u, p, smax) with smax = largest |wave speed| of the solution."""
    vacL = rL <= rho_vac
    vacR = rR <= rho_vac
    if vacL and vacR:
        return 0.0, 0.0, 0.0, 0.0
    if vacR:                                   # gas | vacuum
        cL = np.sqrt(g * pL / rL)
        shl = uL - cL
        sst = uL + 2.0 * cL / (g - 1.0)
        sm = max(abs(shl), abs(sst))
        if xi <= shl:
            return rL, uL, pL, sm
        if xi < sst:
            r, u, p = _left_fan(xi, rL, uL, pL, cL, g)
            return r, u, p, sm
        return 0.0, 0.0, 0.0, sm
    if vacL:                                   # vacuum | gas
        cR = np.sqrt(g * pR / rR)
        shr = uR + cR
        sst = uR - 2.0 * cR / (g - 1.0)
        sm = max(abs(shr), abs(sst))
        if xi >= shr:
            return rR, uR, pR, sm
        if xi > sst:
            r, u, p = _right_fan(xi, rR, uR, pR, cR, g)
            return r, u, p, sm
        return 0.0, 0.0, 0.0, sm
    cL = np.sqrt(g * pL / rL)
    cR = np.sqrt(g * pR / rR)
    if 2.0 * (cL + cR) / (g - 1.0) <= uR - uL:  # vacuum generated in the middle
        sl = uL + 2.0 * cL / (g - 1.0)
        sr = uR - 2.0 * cR / (g - 1.0)
        sm = max(max(abs(uL - cL), abs(uR + cR)), max(abs(sl), abs(sr)))
        if xi <= sl:
            if xi <= uL - cL:
                return rL, uL, pL, sm
            r, u, p = _left_fan(xi, rL, uL, pL, cL, g)
            return r, u, p, sm
        if xi >= sr:
            if xi >= uR + cR:
                return rR, uR, pR, sm
            r, u, p = _right_fan(xi, rR, uR, pR, cR, g)
            return r, u, p, sm
        return 0.0, 0.0, 0.0, sm
    ps, us = star(rL, uL, pL, cL, rR, uR, pR, cR, g)
    # extreme wave speeds
    if ps > pL:
        sL = uL - cL * np.sqrt((g + 1.0) / (2.0 * g) * ps / pL + (g - 1.0) / (2.0 * g))
    else:
        sL = uL - cL
    if ps > pR:
        sR = uR + cR * np.sqrt((g + 1.0) / (2.0 * g) * ps / pR + (g - 1.0) / (2.0 * g))
    else:
        sR = uR + cR
    sm = max(abs(sL), abs(sR))
    gm = (g - 1.0) / (g + 1.0)
    if xi <= us:
        if ps > pL:                            # left shock
            if xi <= sL:
                return rL, uL, pL, sm
            pr = ps / pL
            return rL * (pr + gm) / (pr * gm + 1.0), us, ps, sm
        if xi <= uL - cL:                      # left rarefaction
            return rL, uL, pL, sm
        cml = cL * (ps / pL) ** ((g - 1.0) / (2.0 * g))
        if xi > us - cml:
            return rL * (ps / pL) ** (1.0 / g), us, ps, sm
        r, u, p = _left_fan(xi, rL, uL, pL, cL, g)
        return r, u, p, sm
    if ps > pR:                                # right shock
        if xi >= sR:
            return rR, uR, pR, sm
        pr = ps / pR
        return rR * (pr + gm) / (pr * gm + 1.0), us, ps, sm
    if xi >= uR + cR:
        return rR, uR, pR, sm
    cmr = cR * (ps / pR) ** ((g - 1.0) / (2.0 * g))
    if xi < us + cmr:
        return rR * (ps / pR) ** (1.0 / g), us, ps, sm
    r, u, p = _right_fan(xi, rR, uR, pR, cR, g)
    return r, u, p, sm


@njit(cache=True)
def godunov_flux(rL, uL, pL, rR, uR, pR, g, rho_vac):
    r, u, p, sm = riemann(rL, uL, pL, rR, uR, pR, g, 0.0, rho_vac)
    E = p / (g - 1.0) + 0.5 * r * u * u
    return r * u, r * u * u + p, u * (E + p), sm


# --------------------------------------------------------------------------- scheme
@njit(cache=True)
def _minmod(a, b):
    if a * b <= 0.0:
        return 0.0
    return a if abs(a) < abs(b) else b


@njit(cache=True)
def prim(U, g, rho_vac, p_min):
    n = U.shape[0]
    W = np.zeros((n, 3))
    nclip = 0
    for i in range(n):
        r = U[i, 0]
        if r <= rho_vac:
            continue
        u = U[i, 1] / r
        p = (g - 1.0) * (U[i, 2] - 0.5 * U[i, 1] * u)
        if p < p_min:
            p = p_min
            nclip += 1
        W[i, 0] = r
        W[i, 1] = u
        W[i, 2] = p
    return W, nclip


@njit(cache=True)
def _ghosts(W, bcl, bcr, resL, resR, g):
    """Primitive array with 2 ghost cells on each side.
    res = (rho0, p0) stagnation state for bc code 2."""
    n = W.shape[0]
    G = np.zeros((n + 4, 3))
    G[2:n + 2] = W
    for k in range(2):
        # left
        if bcl == 0:
            G[1 - k, 0] = W[k, 0]; G[1 - k, 1] = -W[k, 1]; G[1 - k, 2] = W[k, 2]
        elif bcl == 1:
            G[1 - k] = W[0]
        else:
            G[1 - k] = _stag_ghost(W[0], resL[0], resL[1], g, True)
        # right
        if bcr == 0:
            G[n + 2 + k, 0] = W[n - 1 - k, 0]; G[n + 2 + k, 1] = -W[n - 1 - k, 1]
            G[n + 2 + k, 2] = W[n - 1 - k, 2]
        elif bcr == 1:
            G[n + 2 + k] = W[n - 1]
        else:
            G[n + 2 + k] = _stag_ghost(W[n - 1], resR[0], resR[1], g, False)
    return G


@njit(cache=True)
def _stag_ghost(Wi, r0, p0, g, left):
    """Ghost state of a quiescent reservoir (stagnation rho0, p0, isentropic) attached
    on the left (left=True) or right. Keeps the Riemann invariant that leaves the domain."""
    out = np.zeros(3)
    c0 = np.sqrt(g * p0 / r0)
    if Wi[0] <= 0.0:
        out[0] = r0; out[2] = p0
        return out
    ci = np.sqrt(g * Wi[2] / Wi[0])
    # left boundary: the outgoing characteristic is u - c (J- = u - 2c/(g-1))
    s = 1.0 if left else -1.0
    J = Wi[1] - s * 2.0 * ci / (g - 1.0)
    # unknown c: u = J + s*2c/(g-1);   c^2/(g-1) + u^2/2 = c0^2/(g-1)
    a = 1.0 / (g - 1.0) + 2.0 / (g - 1.0) ** 2
    b = s * 2.0 * J / (g - 1.0)
    cc = 0.5 * J * J - c0 * c0 / (g - 1.0)
    disc = b * b - 4.0 * a * cc
    if disc < 0.0:
        disc = 0.0
    c = (-b + np.sqrt(disc)) / (2.0 * a)
    if c <= 0.0:
        c = 1e-12 * c0
    u = J + s * 2.0 * c / (g - 1.0)
    r = r0 * (c / c0) ** (2.0 / (g - 1.0))
    out[0] = r; out[1] = u; out[2] = p0 * (c / c0) ** (2.0 * g / (g - 1.0))
    return out


@njit(cache=True)
def rhs(U, Af, Ac, dx, g, bcl, bcr, resL, resR, rho_vac, p_min, order):
    """dU/dt (per unit volume) and the face fluxes A*F.
    Af: face areas (n+1), Ac: cell areas (n)."""
    n = U.shape[0]
    W, nclip = prim(U, g, rho_vac, p_min)
    G = _ghosts(W, bcl, bcr, resL, resR, g)
    # face states
    WL = np.zeros((n + 1, 3))   # state left of face f (from cell f-1)
    WR = np.zeros((n + 1, 3))   # state right of face f (from cell f)
    m = n + 4
    sl = np.zeros((m, 3))
    if order == 2:
        for j in range(1, m - 1):
            if G[j, 0] <= rho_vac or G[j - 1, 0] <= rho_vac or G[j + 1, 0] <= rho_vac:
                continue
            for k in range(3):
                sl[j, k] = _minmod(G[j, k] - G[j - 1, k], G[j + 1, k] - G[j, k])
            # positivity of both face values, else first order
            if (G[j, 0] - 0.5 * abs(sl[j, 0]) <= 0.0) or (G[j, 2] - 0.5 * abs(sl[j, 2]) <= 0.0):
                sl[j, 0] = 0.0; sl[j, 1] = 0.0; sl[j, 2] = 0.0
    for f in range(n + 1):
        jl = f + 1          # ghost-array index of the cell left of face f
        jr = f + 2
        for k in range(3):
            WL[f, k] = G[jl, k] + 0.5 * sl[jl, k]
            WR[f, k] = G[jr, k] - 0.5 * sl[jr, k]
        if G[jl, 0] <= rho_vac:
            WL[f, 0] = 0.0; WL[f, 1] = 0.0; WL[f, 2] = 0.0
        if G[jr, 0] <= rho_vac:
            WR[f, 0] = 0.0; WR[f, 1] = 0.0; WR[f, 2] = 0.0
    F = np.zeros((n + 1, 3))
    smax = 0.0
    for f in range(n + 1):
        f0, f1, f2, sm = godunov_flux(WL[f, 0], WL[f, 1], WL[f, 2],
                                      WR[f, 0], WR[f, 1], WR[f, 2], g, rho_vac)
        # exact wall faces: no mass / energy through a reflecting wall
        if (f == 0 and bcl == 0) or (f == n and bcr == 0):
            f0 = 0.0; f2 = 0.0
        F[f, 0] = Af[f] * f0; F[f, 1] = Af[f] * f1; F[f, 2] = Af[f] * f2
        if sm > smax:
            smax = sm
    dU = np.zeros((n, 3))
    for i in range(n):
        vol = Ac[i] * dx
        for k in range(3):
            dU[i, k] = -(F[i + 1, k] - F[i, k]) / vol
        dU[i, 1] += W[i, 2] * (Af[i + 1] - Af[i]) / vol   # wall force in a nozzle
    return dU, F, W, smax, nclip


@njit(cache=True)
def ssp_rk2(U, Af, Ac, dx, dt, g, bcl, bcr, resL, resR, rho_vac, p_min, order, iface=-1):
    """One SSP-RK2 step. Returns U_new, the time-integrated face fluxes of the two
    boundary faces (3-vectors, A*F*dt), the time-integrated nozzle wall force on
    the momentum, max wave speed, #clips, #negative cells."""
    n = U.shape[0]
    d1, F1, W1, s1, c1 = rhs(U, Af, Ac, dx, g, bcl, bcr, resL, resR, rho_vac, p_min, order)
    U1 = U + dt * d1
    d2, F2, W2, s2, c2 = rhs(U1, Af, Ac, dx, g, bcl, bcr, resL, resR, rho_vac, p_min, order)
    Un = 0.5 * U + 0.5 * (U1 + dt * d2)
    bL = 0.5 * dt * (F1[0] + F2[0])
    bR = 0.5 * dt * (F1[n] + F2[n])
    bI = np.zeros(3)
    if iface >= 0:
        bI = 0.5 * dt * (F1[iface] + F2[iface])
    wf = 0.0
    for i in range(n):
        wf += 0.5 * dt * (W1[i, 2] + W2[i, 2]) * (Af[i + 1] - Af[i])
    nneg = 0
    for i in range(n):
        if Un[i, 0] < 0.0:
            nneg += 1
        elif Un[i, 0] > rho_vac:
            if Un[i, 2] - 0.5 * Un[i, 1] ** 2 / Un[i, 0] < 0.0:
                nneg += 1
    return Un, bL, bR, bI, wf, max(s1, s2), c1 + c2, nneg


def initial_max_speed(U, g, rho_vac=RHO_VAC_DEFAULT, p_min=P_MIN_DEFAULT):
    W, _ = prim(U, g, rho_vac, p_min)
    sm = 0.0
    for i in range(len(W) - 1):
        sm = max(sm, riemann(W[i, 0], W[i, 1], W[i, 2], W[i + 1, 0], W[i + 1, 1], W[i + 1, 2],
                             g, 0.0, rho_vac)[3])
    return sm


def cons(rho, u, p, g):
    U = np.zeros((len(rho), 3))
    U[:, 0] = rho
    U[:, 1] = rho * u
    U[:, 2] = p / (g - 1.0) + 0.5 * rho * u * u
    return U


class Run:
    """Convenience driver.  All ledger quantities are in 'per unit reference area'."""

    def __init__(self, x_faces, A_faces, U0, g, bcl, bcr, resL=(1.0, 1.0), resR=(1.0, 1.0),
                 cfl=0.4, order=2, rho_vac=RHO_VAC_DEFAULT, p_min=P_MIN_DEFAULT, iface=-1):
        self.xf = np.asarray(x_faces, float)
        self.dx = self.xf[1] - self.xf[0]
        assert np.allclose(np.diff(self.xf), self.dx)
        self.x = 0.5 * (self.xf[1:] + self.xf[:-1])
        self.Af = np.asarray(A_faces, float)
        self.Ac = 0.5 * (self.Af[1:] + self.Af[:-1])
        self.U = U0.copy()
        self.g = g
        self.bcl, self.bcr = bcl, bcr
        self.resL = np.array(resL, float)
        self.resR = np.array(resR, float)
        self.cfl, self.order = cfl, order
        self.rho_vac, self.p_min = rho_vac, p_min
        self.t = 0.0
        self.smax = initial_max_speed(U0, g, rho_vac, p_min)
        self.bL = np.zeros(3)       # integrated A*F through the left boundary face
        self.bR = np.zeros(3)
        self.iface = iface          # an interior face whose integrated flux is booked
        self.bI = np.zeros(3)
        self.wall_force = 0.0       # integrated nozzle-wall force (momentum)
        self.nclip = 0
        self.nneg = 0
        self.max_courant = 0.0
        self.nsteps = 0

    def content(self):
        vol = self.Ac * self.dx
        return (self.U * vol[:, None]).sum(axis=0)

    def step(self, t_stop=None):
        dt = self.cfl * self.dx / self.smax
        if t_stop is not None and self.t + dt > t_stop:
            dt = t_stop - self.t
        Un, bL, bR, bI, wf, sm, nc, nn = ssp_rk2(self.U, self.Af, self.Ac, self.dx, dt, self.g,
                                                 self.bcl, self.bcr, self.resL, self.resR,
                                                 self.rho_vac, self.p_min, self.order, self.iface)
        self.max_courant = max(self.max_courant, sm * dt / self.dx)
        self.U = Un
        self.bL += bL
        self.bR += bR
        self.bI += bI
        self.wall_force += wf
        self.nclip += nc
        self.nneg += nn
        self.smax = max(sm, 1e-300)
        self.t += dt
        self.nsteps += 1
        return dt

    def advance(self, t_end, callback=None):
        while self.t < t_end * (1 - 1e-15):
            self.step(t_end)
            if callback is not None:
                callback(self)

    def prim(self):
        W, _ = prim(self.U, self.g, self.rho_vac, self.p_min)
        return W


# --------------------------------------------------------------------------- self-test
TORO_TESTS = [  # (rL,uL,pL, rR,uR,pR, p*, u*)  Toro Table 4.3 (values to verify)
    (1.0, 0.0, 1.0, 0.125, 0.0, 0.1, 0.30313, 0.92745),
    (1.0, -2.0, 0.4, 1.0, 2.0, 0.4, 0.00189, 0.0),
    (1.0, 0.0, 1000.0, 1.0, 0.0, 0.01, 460.894, 19.5975),
    (1.0, 0.0, 0.01, 1.0, 0.0, 100.0, 46.0950, -6.19633),
    (5.99924, 19.5975, 460.894, 5.99242, -6.19633, 46.0950, 1691.64, 8.68975),
]


def self_test():
    g = 1.4
    worst = 0.0
    for rL, uL, pL, rR, uR, pR, ps_ref, us_ref in TORO_TESTS:
        cL, cR = np.sqrt(g * pL / rL), np.sqrt(g * pR / rR)
        ps, us = star(rL, uL, pL, cL, rR, uR, pR, cR, g)
        worst = max(worst, abs(ps - ps_ref) / ps_ref)
        print(f"    p* = {ps:.6g} (ref {ps_ref}), u* = {us:.6g} (ref {us_ref})")
    return worst


if __name__ == "__main__":
    print("exact Riemann solver vs Toro's table (5 tests):")
    print("  worst relative p* deviation:", self_test())
