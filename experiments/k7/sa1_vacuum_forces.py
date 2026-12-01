"""K7.sa1 A1.1c - Air into vacuum with the Eulerian solver: parcel forces and the
momentum / energy ledger with a closed back wall.

(1) Parcels are followed by their MASS COORDINATE mu = mass between the parcel and
    the vacuum (exactly Lagrangian in 1D).  Along each parcel we measure
      Du/Dt from the parcel's own velocity history,
      -(1/rho) dp/dx from the pressure field at the parcel,
    and compare both with the exact law Du/Dt = 2c/((g+1)t) (sa1_vacuum_lagrange.py).
(2) Ledger: 1 m of air, closed wall at x = -1 m, vacuum on the right.  The scheme
    is conservative and books the time-integrated boundary fluxes with the RK
    weights, so
        d/dt  int rho u dx = p(back wall) - p(vacuum side) = p_wall - 0
    must close to round-off.  Energy: nothing crosses the wall -> E = const.

Run:  .venv/bin/python experiments/k7/sa1_vacuum_forces.py   (about 30 s)
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from sa1_euler_core import Run, cons  # noqa: E402
from sa1_vacuum_lagrange import exact_parcel  # noqa: E402
from common import SERIES, INK2, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

g = 1.4
R_AIR, T0, P0 = 287.05, 293.15, 101325.0
RHO0 = P0 / (R_AIR * T0)
C0 = np.sqrt(g * P0 / RHO0)
X0S = [-0.05, -0.1, -0.2, -0.4, -0.6]      # initial parcel positions (m)


def setup(N, x_right, x_wall=-1.0):
    xf = np.linspace(x_wall, x_right, N + 1)
    x = 0.5 * (xf[1:] + xf[:-1])
    rho = np.where(x < 0, RHO0, 0.0)
    p = np.where(x < 0, P0, 0.0)
    return Run(xf, np.ones(N + 1), cons(rho, 0 * x, p, g), g, 0, 1)


def parcel_probe(run, mus):
    W = run.prim()
    rho, u, p = W[:, 0], W[:, 1], W[:, 2]
    dx = run.dx
    Mr = np.cumsum((rho * dx)[::-1])[::-1]          # mass right of the left face of each cell
    gradp = np.gradient(p, dx)
    res = []
    for mu in mus:
        i = np.nonzero(Mr >= mu)[0][-1]              # cell containing the parcel
        frac = (Mr[i] - mu) / (rho[i] * dx)          # position inside the cell from its left face
        xp = run.xf[i] + frac * dx
        up = np.interp(xp, run.x, u)
        ap = -np.interp(xp, run.x, gradp) / np.interp(xp, run.x, rho)
        res.append((xp, up, ap))
    return res


def main():
    print("=" * 78)
    print("K7.sa1 A1.1c  Eulerian solver: parcel forces and the momentum ledger")
    print("=" * 78)
    out = {}
    # ---------------------------------------------------------------- (1) parcels
    N = 4000
    run = setup(N, 7.0)
    mus = [RHO0 * abs(x0) for x0 in X0S]
    T, XP, UP, AP = [], [], [], []

    def cb(r):
        if r.nsteps % 20 == 0:
            pr = parcel_probe(r, mus)
            T.append(r.t)
            XP.append([q[0] for q in pr]); UP.append([q[1] for q in pr]); AP.append([q[2] for q in pr])

    run.advance(2.8e-3, cb)
    T, XP, UP, AP = map(np.array, (T, XP, UP, AP))
    DUDT = np.gradient(UP, T, axis=0)
    print(f"  parcels (N = {N}, dx = {run.dx*1e3:.2f} mm), comparisons at t = 1.0 / 2.0 / 2.7 ms:")
    rows = []
    for k, x0 in enumerate(X0S):
        mu = mus[k]
        line = f"   x0 = {x0:5.2f} m:"
        for tq in (1.0e-3, 2.0e-3, 2.7e-3):
            j = np.argmin(abs(T - tq))
            u_ex, a_ex, _ = exact_parcel(np.array([mu]), T[j])
            if a_ex[0] == 0:
                line += f"  t={tq*1e3:.1f}: not yet reached by the fan"
                continue
            line += (f"  t={tq*1e3:.1f}: u {UP[j,k]:7.2f} (ex {u_ex[0]:7.2f}), Du/Dt {DUDT[j,k]/1e3:7.2f}"
                     f" / -p'/rho {AP[j,k]/1e3:7.2f} / exact {a_ex[0]/1e3:7.2f} km/s^2")
            rows.append(dict(x0=x0, t=float(T[j]), u=float(UP[j, k]), u_exact=float(u_ex[0]),
                             DuDt=float(DUDT[j, k]), minus_gradp_over_rho=float(AP[j, k]),
                             exact=float(a_ex[0])))
        print(line)
    rel = [abs(r["DuDt"] / r["exact"] - 1) for r in rows]
    rel2 = [abs(r["minus_gradp_over_rho"] / r["exact"] - 1) for r in rows]
    relu = [abs(r["u"] / r["u_exact"] - 1) for r in rows]
    print(f"   max rel. deviation from exact: Du/Dt {max(rel):.2e}, -(1/rho)dp/dx {max(rel2):.2e}, u {max(relu):.2e}")
    out["parcels"] = rows
    out["parcel_max_rel_dev"] = dict(DuDt=max(rel), gradp=max(rel2), u=max(relu))

    # ---------------------------------------------------------------- (2) ledger
    run2 = setup(1550, 30.0)
    C_start = run2.content()
    rec = []

    def cb2(r):
        if r.nsteps % 10 == 0:
            rec.append((r.t, r.content()[1], r.bL[1], r.bR[1], r.content()[2], r.bR[2]))

    run2.advance(10e-3, cb2)
    rec.append((run2.t, run2.content()[1], run2.bL[1], run2.bR[1], run2.content()[2], run2.bR[2]))
    rec = np.array(rec)
    t, P, IL, IR, E, ER = rec.T
    resid = P - C_start[1] - (IL - IR)
    eres = E - C_start[2] + ER
    print(f"\n  ledger (N = 1550, dx = {run2.dx*100:.1f} cm, wall at -1 m, t <= 10 ms, {run2.nsteps} steps):")
    print(f"   momentum of the gas at 10 ms: {P[-1]:.6f} N s/m^2;  wall impulse {IL[-1]:.6f};"
          f"  outflow on the vacuum side {IR[-1]:.3e}")
    print(f"   max |P - (int p_wall dt - int flux_right dt)| = {np.max(abs(resid)):.2e} N s/m^2"
          f"  (relative {np.max(abs(resid))/P[-1]:.1e})")
    print(f"   max |E(t) - E(0)| / E(0) = {np.max(abs(eres))/C_start[2]:.1e}  (no energy enters through the wall)")
    j2 = np.argmin(abs(t - 2e-3))
    print(f"   before the fan head reaches the wall (t = {t[j2]*1e3:.3f} ms): P = {P[j2]:.9f}, p0 t = {P0*t[j2]:.9f}")
    print(f"   clipped pressures {run2.nclip}, negative cells {run2.nneg}, max Courant {run2.max_courant:.3f}")
    out["ledger"] = dict(P_end=P[-1], wall_impulse_end=IL[-1], right_outflow=IR[-1],
                         max_abs_resid=float(np.max(abs(resid))), rel_resid=float(np.max(abs(resid)) / P[-1]),
                         energy_rel=float(np.max(abs(eres)) / C_start[2]),
                         P_2ms=float(P[j2]), p0t_2ms=float(P0 * t[j2]), nclip=int(run2.nclip),
                         nneg=int(run2.nneg))
    (HERE / "sa1_vacuum_forces.json").write_text(json.dumps(out, indent=1, default=float))

    # ---------------------------------------------------------------- figure
    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    ax = axs[0]
    tt = np.linspace(1e-6, 2.8e-3, 600)
    for k, x0 in enumerate(X0S):
        _, a_ex, _ = exact_parcel(np.full_like(tt, mus[k]), tt)
        ax.plot(tt * 1e3, a_ex / 1e3, color=SERIES[k], lw=1.4,
                label=f"parcel starting at x₀ = {x0} m" + (" (exact: lines)" if k == 0 else ""))
        sl = slice(None, None, 6)
        ax.plot(T[sl] * 1e3, DUDT[sl, k] / 1e3, "o", ms=2.6, color=SERIES[k])
        ax.plot(T[sl] * 1e3, AP[sl, k] / 1e3, "x", ms=3.0, color=SERIES[k])
    ax.plot([], [], "o", color=INK2, ms=3, label="measured Du/Dt (parcel's own speed)")
    ax.plot([], [], "x", color=INK2, ms=3, label="measured −(1/ρ) ∂p/∂x at the parcel")
    ax.set_ylim(0, 1100)
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("parcel acceleration (km/s²)")
    ax.set_title("Each parcel is pushed by the pressure behind it")
    ax.legend(loc="upper right", fontsize=7)
    ax = axs[1]
    ok = t > 0
    ax.plot(t[ok] * 1e3, abs(resid[ok]) / P[ok], color=SERIES[0], lw=1.2,
            label="|momentum − wall impulse| / momentum")
    ax.plot(t[ok] * 1e3, abs(eres[ok]) / C_start[2], color=SERIES[1], lw=1.2,
            label="|energy − initial energy| / initial energy")
    ax.set_yscale("log")
    ax.set_ylim(1e-18, 1e-12)
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("relative ledger residual")
    ax.set_title(f"Ledger closes to round-off (momentum at 10 ms: {P[-1]:.1f} N s/m²)")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "k7/sa1_vacuum_forces.png")


if __name__ == "__main__":
    main()
