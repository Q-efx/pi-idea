"""K7.sa1 A1.1b - Air released into vacuum, followed parcel by parcel (Lagrangian chain).

Independent of the Eulerian solver.  The gas column (1 m of air, wall at x = -1 m,
vacuum for x > 0) is cut into zones of FIXED mass.  Nodes separate the zones.
  zone i:  specific volume v_i = (x_{i+1}-x_i)/m_i,  p_i = p0 (v_i/v0)^(-g)
           (isentropic: exact here, the release produces no shocks)
  node j:  M_j du_j/dt = p_(zone behind) - p_(zone in front)
           at the edge node the "zone in front" is vacuum: p = 0.
This is literally "what pushes each parcel": the pressure difference across it.

Zone masses are graded geometrically towards the edge, so the edge zone can be as
small as 1e-12 of the column (resolves the rho ~ distance^5 edge).

Exact parcel law (own derivation from the centred fan, checked here):
  a parcel with mass mu between it and the edge starts moving at t1 = mu/(rho0 c0),
  then  c = c0 (t1/t)^((g-1)/(g+1)),  u = 2 (c0 - c)/(g-1),  Du/Dt = 2c/((g+1) t).
  => the edge speed 2c0/(g-1) is an asymptote, reached only by zero mass.

Run:  .venv/bin/python experiments/k7/sa1_vacuum_lagrange.py   (about 1 min)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

g = 1.4
R_AIR, T0, P0 = 287.05, 293.15, 101325.0
RHO0 = P0 / (R_AIR * T0)
C0 = np.sqrt(g * P0 / RHO0)
L = 1.0
MCOL = RHO0 * L                   # kg per m^2 of column
U_EDGE = 2 * C0 / (g - 1)


def zones(f_min, r):
    """masses from the edge inwards: m_k = f_min*MCOL*r^k, until the column is used up;
    returned in wall-to-edge order."""
    m = []
    tot = 0.0
    k = 0
    while True:
        mk = f_min * MCOL * r ** k
        if tot + mk >= MCOL:
            m.append(MCOL - tot)
            break
        m.append(mk)
        tot += mk
        k += 1
    if m[-1] < 0.3 * m[-2]:          # merge a tiny remainder
        m[-2] += m[-1]
        m.pop()
    return np.array(m[::-1])


@njit(cache=True)
def _accel(x, m, M, p0, v0, g):
    n = m.shape[0]
    p = np.empty(n)
    for i in range(n):
        p[i] = p0 * ((x[i + 1] - x[i]) / m[i] / v0) ** (-g)
    a = np.empty(n)                      # nodes 1..n
    for j in range(n):
        front = p[j + 1] if j + 1 < n else 0.0     # vacuum in front of the edge node
        a[j] = (p[j] - front) / M[j]
    return a, p


@njit(cache=True)
def _leapfrog(x, u, m, M, p0, v0, g, c_ref, t, t_out, cfl):
    """kick-drift-kick until t_out; returns x, u, t, steps, wall impulse added.
    The wall impulse is accumulated with exactly the weights of the kicks, so
    sum(M u) changes by exactly the booked wall impulse (round-off only)."""
    n = m.shape[0]
    a, p = _accel(x, m, M, p0, v0, g)
    imp = 0.0
    steps = 0
    while t < t_out:
        dtc = 1e300
        for i in range(n):
            dxi = x[i + 1] - x[i]
            ci = c_ref * (dxi / m[i] / v0) ** (-(g - 1) / 2)
            if dxi / ci < dtc:
                dtc = dxi / ci
        dt = cfl * dtc
        if t + dt > t_out:
            dt = t_out - t
        for j in range(n):
            u[j] += 0.5 * dt * a[j]
        imp += 0.5 * dt * p[0]
        for j in range(n):
            x[j + 1] += dt * u[j]
        a, p = _accel(x, m, M, p0, v0, g)
        for j in range(n):
            u[j] += 0.5 * dt * a[j]
        imp += 0.5 * dt * p[0]
        t += dt
        steps += 1
    return t, steps, imp


class Chain:
    def __init__(self, m):
        self.m = m                                  # zone masses, wall -> edge
        n = len(m)
        self.n = n
        M = np.empty(n)                             # node masses for nodes 1..n
        M[:-1] = 0.5 * (m[:-1] + m[1:])
        M[-1] = 0.5 * m[-1]
        self.M = M
        xn = np.concatenate([[-L], -L + np.cumsum(m) / RHO0])
        xn[-1] = 0.0
        self.x0 = xn                                # nodes 0..n
        self.v0 = 1.0 / RHO0
        self.nsteps = 0

    def pressures(self, x):
        v = np.diff(x) / self.m
        return P0 * (v / self.v0) ** (-g)

    def accel(self, x):
        return _accel(x, self.m, self.M, P0, self.v0, g)[0]

    def energy(self, x, u):
        p = self.pressures(x)
        v = np.diff(x) / self.m
        return 0.5 * (self.M * u * u).sum() + (self.m * p * v).sum() / (g - 1)

    def solve(self, t_eval, cfl=0.2):
        x = self.x0.copy()
        u = np.zeros(self.n)
        t = 0.0
        X, Uu, I = [], [], []
        imp = 0.0
        for te in t_eval:
            t, st, di = _leapfrog(x, u, self.m, self.M, P0, self.v0, g, C0, t, te, cfl)
            imp += di
            self.nsteps += st
            X.append(x.copy()); Uu.append(u.copy()); I.append(imp)
        return np.array(t_eval), np.array(X), np.array(Uu), np.array(I)


def exact_parcel(mu, t):
    t1 = mu / (RHO0 * C0)
    c = np.where(t > t1, C0 * (np.minimum(t1 / t, 1.0)) ** ((g - 1) / (g + 1)), C0)
    u = 2 * (C0 - c) / (g - 1)
    a = np.where(t > t1, 2 * c / ((g + 1) * t), 0.0)
    return u, a, c


def main():
    print("=" * 78)
    print("K7.sa1 A1.1b  Lagrangian parcel chain: what pushes each parcel of air into vacuum")
    print("=" * 78)
    out = {"c0": C0, "u_edge_exact": U_EDGE, "runs": []}
    t_fan = 2.0e-3                                   # head at -0.686 m: wall not yet reached
    t_end = 10.0e-3
    t_eval = np.unique(np.concatenate([np.geomspace(1e-7, t_fan, 60), np.linspace(t_fan, t_end, 81)]))
    i_fan = np.argmin(abs(t_eval - t_fan))
    runs = {}
    for f_min, r in [(1e-3, 1.05), (1e-6, 1.05), (1e-9, 1.05), (1e-12, 1.05), (1e-12, 1.025)]:
        m = zones(f_min, r)
        ch = Chain(m)
        tic = time.time()
        tt, X, Uv, Iw = ch.solve(t_eval)
        cpu = time.time() - tic
        n = ch.n
        mu_node = np.concatenate([MCOL - np.cumsum(m)[:-1], [0.0]])   # mass to the right of node j=1..n
        u_fan = Uv[i_fan]
        u_ex, a_ex, _ = exact_parcel(mu_node, t_fan)
        # parcel acceleration = (p behind - p in front)/mass, at t_fan
        a_num = ch.accel(X[i_fan])
        inside = (mu_node > 0) & (mu_node < 0.5 * RHO0 * C0 * t_fan)
        a_relerr = np.max(np.abs(a_num[inside] / a_ex[inside] - 1))
        u_relerr = np.max(np.abs(u_fan[inside] / u_ex[inside] - 1))
        # momentum ledger and energy
        P = (ch.M[None, :] * Uv).sum(axis=1)
        led = np.max(np.abs(P - Iw)) / np.max(np.abs(Iw))
        E = np.array([ch.energy(X[k], Uv[k]) for k in range(len(tt))])
        E0 = ch.energy(ch.x0, np.zeros(n))
        e_drift = np.max(np.abs(E / E0 - 1))
        edge_u = Uv[i_fan, -1]
        edge_mu = ch.m[-1] / 2                      # the edge node carries half the last zone
        u_pred_edge = exact_parcel(np.array([edge_mu]), t_fan)[0][0]
        row = dict(f_min=f_min, r=r, zones=n, cpu=cpu, steps=ch.nsteps,
                   edge_speed_2ms=float(edge_u), edge_speed_over_exact_edge=float(edge_u / U_EDGE),
                   exact_parcel_speed_at_half_last_zone=float(u_pred_edge),
                   max_rel_err_u_fan=float(u_relerr), max_rel_err_accel_fan=float(a_relerr),
                   momentum_P_2ms=float(P[i_fan]), p0_t=float(P0 * t_fan),
                   momentum_vs_wall_impulse=float(led), energy_drift=float(e_drift),
                   P_end=float(P[-1]), wall_impulse_end=float(Iw[-1]))
        out["runs"].append(row)
        runs[(f_min, r)] = (ch, (tt, X, Uv, Iw), mu_node, a_num, u_fan)
        print(f"  edge zone {f_min:.0e} of the column, ratio {r}: {n} zones, {ch.nsteps} steps, {cpu:.1f}s")
        print(f"     edge-node speed at 2 ms = {edge_u:8.2f} m/s = {edge_u/U_EDGE:.4f} x 2c0/(g-1); "
              f"exact parcel law at mu = m_last/2: {u_pred_edge:8.2f}")
        print(f"     fan interior: max |u/u_exact - 1| = {u_relerr:.1e}, max |a/a_exact - 1| = {a_relerr:.1e}")
        print(f"     momentum: sum M u (2 ms) = {P[i_fan]:.6f} N s/m^2 vs p0 t = {P0*t_fan:.6f};"
              f"  |sum M u - wall impulse| / max = {led:.1e} (t <= 10 ms); energy drift {e_drift:.1e}")

    # exact checks of the self-similar fan (own derivation): int rho u dx = p0 t
    from scipy.integrate import quad
    def rho_u(xi):
        c = (2 * C0 - (g - 1) * xi) / (g + 1)
        return RHO0 * (c / C0) ** (2 / (g - 1)) * 2 / (g + 1) * (C0 + xi)
    def ke(xi):
        c = (2 * C0 - (g - 1) * xi) / (g + 1)
        u = 2 / (g + 1) * (C0 + xi)
        return 0.5 * RHO0 * (c / C0) ** (2 / (g - 1)) * u * u
    I1 = quad(rho_u, -C0, U_EDGE, epsabs=0, epsrel=1e-13)[0]
    I2 = quad(ke, -C0, U_EDGE, epsabs=0, epsrel=1e-13)[0]
    print(f"\n  exact fan: (1/t) int rho u dx = {I1:.10f} Pa  vs p0 = {P0:.10f}  (rel {I1/P0-1:.1e})")
    print(f"  exact fan: kinetic energy grows at {I2:.6e} W/m^2 = {I2/(P0*C0):.6f} p0 c0;"
          f" the gas's internal energy falls at the same rate (no energy crosses a plane in the still gas)")
    out["exact_int_rho_u_over_t"] = I1
    out["exact_KE_rate_over_p0c0"] = I2 / (P0 * C0)
    # mass fraction that ever reaches 90% / 99% of the edge speed by time t
    for frac in (0.9, 0.99):
        # u = 5c0(1 - (mu/(rho0 c0 t))^(1/6)) >= frac*5c0  <=>  mu <= rho0 c0 t (1-frac)^6
        print(f"  mass moving faster than {frac:.0%} of 2c0/(g-1) at time t: rho0 c0 t (1-{frac})^6 "
              f"= {(1-frac)**6:.1e} rho0 c0 t")
        out[f"mass_fraction_faster_than_{frac}"] = (1 - frac) ** 6
    (HERE / "sa1_vacuum_lagrange.json").write_text(json.dumps(out, indent=1))

    # ------------------------------------------------------------------ figure
    style()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    ch, (tt_, X_, U_, I_), mu_node, a_num, u_fan = runs[(1e-12, 1.05)]
    n = ch.n
    tau = mu_node / (RHO0 * C0 * t_fan)              # mass between parcel and edge / fan mass scale
    ok = tau > 0
    ax = axs[0]
    tt = np.geomspace(1e-14, 1.2, 400)
    ax.semilogx(tt, exact_parcel(tt * RHO0 * C0 * t_fan, t_fan)[0] / U_EDGE, color="#191919", lw=2.2,
                label="exact parcel law  1 − (μ/ρ₀c₀t)^(1/6)")
    ax.semilogx(tau[ok], u_fan[ok] / U_EDGE, "o", ms=2.0, color=SERIES[0],
                label="parcel chain (505 parcels, smallest 1e-12 of the column)")
    for k, fm in enumerate([1e-3, 1e-6, 1e-9, 1e-12]):
        chk, _, muk, _, uk = runs[(fm, 1.05)]
        ax.semilogx(chk.m[-1] / 2 / (RHO0 * C0 * t_fan), uk[-1] / U_EDGE, "D", ms=6, color=SERIES[1],
                    label="edge parcel of runs with smallest parcel 1e-3, 1e-6, 1e-9, 1e-12" if k == 0 else None)
    ax.set_xlabel("air between the parcel and the edge  μ / (ρ₀ c₀ t)")
    ax.set_ylabel("parcel speed / 2c₀/(γ−1)")
    ax.set_title("No parcel with mass reaches 1716 m/s")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower left")
    ax = axs[1]
    _, a_ex, _ = exact_parcel(mu_node, t_fan)
    x_node = X_[i_fan][1:]
    ax.plot(x_node[ok] / t_fan, a_num[ok] / 1e6, "o", ms=2.5, color=SERIES[0],
            label="parcel chain: (p_behind − p_in front) / mass")
    xi = np.linspace(-C0, U_EDGE, 400)
    cx = (2 * C0 - (g - 1) * xi) / (g + 1)
    ax.plot(xi, 2 * cx / ((g + 1) * t_fan) / 1e6, color="#191919", lw=1.6, label="exact  2c / ((γ+1) t)")
    ax.set_xlabel("x / t  (m/s)")
    ax.set_ylabel("parcel acceleration (10⁶ m/s²)")
    ax.set_title("Push from behind: largest at the back, zero at the edge (t = 2 ms)")
    ax.legend(loc="upper right")
    ax = axs[2]
    Pm = (ch.M[None, :] * U_).sum(axis=1)
    ax.plot(tt_ * 1e3, Pm, color=SERIES[0], lw=2.2, label="momentum of the gas  Σ m u")
    ax.plot(tt_ * 1e3, I_, color=SERIES[1], lw=1.2, ls="--", label="impulse from the back wall  ∫ p_wall dt")
    ax.plot(tt_ * 1e3, P0 * tt_, color=INK2, lw=0.8, ls=":", label="p₀ t")
    ax.axvline(L / C0 * 1e3, color=INK2, lw=0.8)
    ax.text(L / C0 * 1e3 + 0.15, 780, "fan head\nreaches the wall", fontsize=8, color=INK2)
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("momentum per m² of column (N s/m²)")
    ax.set_title("All forward momentum comes from the wall")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "k7/sa1_vacuum_lagrange.png")


if __name__ == "__main__":
    main()
