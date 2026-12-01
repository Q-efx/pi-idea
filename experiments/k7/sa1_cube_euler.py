"""K7.sa1 A1.2b - The cube refill with the (quasi-)1D Euler solver.

Geometry along x (cross-section A(x), per m^2 of cube cross-section):
  outside x < 0: a pipe of area A_r ending in a stagnation boundary (quiet air p0, T0);
  throat at x = 0 (area kappa), smooth Gaussian contraction of half-width w;
  the 'cube' 0 < x < 1 m (area 1 away from the throat), closed wall at x = 1 m.
  The diaphragm sits at the throat: x < 0 air at p0, T0; x > 0 vacuum.
Cases: uniform tube (A = 1 everywhere: the outside air itself is set in strongly
unsteady motion) and throats kappa = 0.3, 0.1, 0.03 with A_r = 4 (quiet reservoir).

Measured: mass m_c and energy E_c in the cube; the time-integrated mass/energy flux
through the throat face (booked with the RK weights => ledger to round-off);
T_mean = (E_c - KE_c)/(m_c cv) after the waves settle, vs g T0; the work done on
the gas that ends up inside by the gas behind it (material surface S, found a
posteriori), vs p0 V0.

Run:  .venv/bin/python experiments/k7/sa1_cube_euler.py   (about 3 min)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from sa1_euler_core import Run, cons  # noqa: E402
from common import SERIES, INK2, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

g = 1.4
R_AIR, T0, P0 = 287.05, 293.15, 101325.0
CV = R_AIR / (g - 1)
RHO0 = P0 / (R_AIR * T0)
C0 = np.sqrt(g * P0 / RHO0)
DX = 0.01


def area(xf, kappa, A_r, w=0.05):
    side = np.where(xf < 0, A_r, 1.0)
    return side - (side - kappa) * np.exp(-(xf / w) ** 2)


def case(name, kappa, A_r, L_r, t_end, sample_every):
    nr = int(round(L_r / DX))
    nc = int(round(1.0 / DX))
    xf = np.linspace(-L_r, 1.0, nr + nc + 1)
    Af = area(xf, kappa, A_r) if kappa < 1 else np.ones_like(xf)
    x = 0.5 * (xf[1:] + xf[:-1])
    rho = np.where(x < 0, RHO0, 0.0)
    p = np.where(x < 0, P0, 0.0)
    run = Run(xf, Af, cons(rho, 0 * x, p, g), g, 2, 0, resL=(RHO0, P0), iface=nr)
    vol = run.Ac * DX
    cube = x > 0
    Vc = vol[cube].sum()
    T, MC, EC, KC, FI_M, FI_E, WS = [], [], [], [], [], [], []

    def cb(r):
        if r.nsteps % sample_every:
            return
        W = r.prim()
        m = W[:, 0] * vol
        T.append(r.t)
        MC.append(m[cube].sum())
        EC.append((r.U[cube, 2] * vol[cube]).sum())
        KC.append((0.5 * W[cube, 0] * W[cube, 1] ** 2 * vol[cube]).sum())
        FI_M.append(r.bI[0]); FI_E.append(r.bI[2])
        WS.append(W.copy())

    tic = time.time()
    cb(run)
    run.advance(t_end, cb)
    run.nsteps = 0
    cb(run)                                     # final sample
    cpu = time.time() - tic
    T, MC, EC, KC, FI_M, FI_E = map(np.array, (T, MC, EC, KC, FI_M, FI_E))
    led_m = np.max(np.abs(MC - FI_M)) / MC[-1]
    led_e = np.max(np.abs(EC - FI_E)) / EC[-1]
    # settled values: mean and spread over the last 15% of the run
    late = T > 0.85 * t_end
    m_f = MC[late].mean()
    U_f = (EC - KC)[late].mean()
    T_mean = U_f / (m_f * CV)
    spread_T = np.ptp(((EC - KC) / np.maximum(MC, 1e-300) / CV)[late])
    p_cube = (g - 1) * U_f / Vc
    # work by the gas behind on the gas that ends up inside (material surface S = the
    # surface with mass m_f to its right).  Second, identical (deterministic) pass,
    # integrand p A u at S evaluated after every step (trapezoid in time).
    run2 = Run(xf, Af, cons(rho, 0 * x, p, g), g, 2, 0, resL=(RHO0, P0), iface=nr)
    acc = {"work": 0.0, "prev": None, "tprev": 0.0}
    xS_hist, pS_hist = [], []

    def integrand(r):
        W = r.prim()
        m = W[:, 0] * vol
        Mr = np.cumsum(m[::-1])[::-1]
        i = np.nonzero(Mr >= m_f)[0][-1]
        frac = (Mr[i] - m_f) / max(m[i], 1e-300)
        xS = xf[i] + frac * DX
        pS = np.interp(xS, x, W[:, 2])
        return pS * np.interp(xS, xf, Af) * np.interp(xS, x, W[:, 1]), xS, pS

    def cbw(r):
        cur, xS, pS = integrand(r)
        acc["work"] += 0.5 * (acc["prev"] + cur) * (r.t - acc["tprev"])
        acc["prev"], acc["tprev"] = cur, r.t
        if r.nsteps % sample_every == 0:
            xS_hist.append(xS); pS_hist.append(pS)

    acc["prev"] = integrand(run2)[0]
    run2.advance(t_end, cbw)
    work = acc["work"]
    E_closed = U_f + KC[late].mean()             # final energy of the 'cube gas' (inside the cube)
    E_init = m_f * CV * T0
    res = dict(case=name, kappa=kappa, A_r=A_r, L_r=L_r, t_end=t_end, cpu=cpu, Vc=Vc,
               ledger_mass=led_m, ledger_energy=led_e, m_f=m_f, m_f_over_rho0Vc_over_g=m_f / (RHO0 * Vc / g),
               T_mean=T_mean, T_over_gT0=T_mean / (g * T0), T_spread_late=spread_T,
               p_cube_over_p0=p_cube / P0, work_on_cube_gas=work, p0V0=P0 * m_f / RHO0,
               closed_balance=(E_closed - E_init - work) / (E_closed - E_init),
               work_implied_by_energy_balance=E_closed - E_init,
               nclip=int(run.nclip), nneg=int(run.nneg))
    PC = (g - 1) * (EC - KC) / Vc
    hist = dict(T=T, MC=MC, TM=(EC - KC) / np.maximum(MC, 1e-300) / CV,
                TS=EC / np.maximum(MC, 1e-300) / CV, PC=PC, xS=np.array(xS_hist),
                pS=np.array(pS_hist), Vc=Vc)
    i99 = np.nonzero(PC >= 0.99 * P0)[0]
    res["t_p_reaches_0.99p0"] = float(T[i99[0]]) if len(i99) else None
    res["p_max_over_p0"] = float(PC.max() / P0)
    res["p_late_minmax_over_p0"] = [float(PC[late].min() / P0), float(PC[late].max() / P0)]
    return res, hist


def main():
    print("=" * 78)
    print("K7.sa1 A1.2b  The cube refill with the 1D / quasi-1D Euler solver")
    print("=" * 78)
    specs = [("uniform tube", 1.0, 1.0, 12.0, 0.060, 20),
             ("throat 0.3, reservoir pipe 4", 0.3, 4.0, 3.0, 0.250, 40),
             ("throat 0.1, reservoir pipe 4", 0.1, 4.0, 3.0, 0.400, 60),
             ("throat 0.03, reservoir pipe 4", 0.03, 4.0, 3.0, 1.200, 150)]
    results, hists = [], []
    for spec in specs:
        r, h = case(*spec)
        results.append(r); hists.append(h)
        print(f"  {r['case']:30s} ({r['cpu']:.0f} s): cube volume {r['Vc']:.4f} m3/m2; "
              f"throat ledger mass {r['ledger_mass']:.1e}, energy {r['ledger_energy']:.1e}")
        print(f"     settled: m = {r['m_f_over_rho0Vc_over_g']:.4f} x rho0 Vc/g, p = {r['p_cube_over_p0']:.4f} p0, "
              f"T_mean = {r['T_mean']:.2f} K = {r['T_over_gT0']:.4f} gT0 (late spread {r['T_spread_late']:.2f} K)")
        print(f"     p first reaches 0.99 p0 at {r['t_p_reaches_0.99p0']}, max p = {r['p_max_over_p0']:.4f} p0, "
              f"late range {r['p_late_minmax_over_p0'][0]:.4f}-{r['p_late_minmax_over_p0'][1]:.4f} p0")
        print(f"     work done ON the gas that ends inside BY the gas behind it: {r['work_on_cube_gas']/1e3:.3f} kJ/m2"
              f" vs p0 V0 = {r['p0V0']/1e3:.3f}; implied by the energy balance (E_end - m cv T0) "
              f"{r['work_implied_by_energy_balance']/1e3:.3f}; residual {r['closed_balance']:+.1e}")
    (HERE / "sa1_cube_euler.json").write_text(json.dumps(results, indent=1, default=float))

    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    ax = axs[0]
    for k, (r, h) in enumerate(zip(results, hists)):
        ok = h["MC"] > 1e-3 * h["MC"][-1]
        ax.plot(h["T"][ok] * 1e3, h["TS"][ok] - 273.15, color=SERIES[k], lw=1.4, label=r["case"])
    ax.axhline(g * T0 - 273.15, color=INK2, lw=0.8, ls="--")
    ax.text(1, g * T0 - 273.15 + 4, "γT₀ = 137.3 °C", fontsize=8, color=INK2)
    ax.set_xscale("log")
    ax.set_xlabel("time since opening (ms)")
    ax.set_ylabel("cube's energy per mass / c_v  (°C; = mean T once at rest)")
    ax.set_ylim(0, 200)
    ax.set_title("Quiet outside air → 137 °C; a shaken outside → not")
    ax.legend(loc="upper right")
    ax = axs[1]
    kap = np.array([r["kappa"] for r in results[1:]])
    ax.loglog(kap, np.abs([r["T_over_gT0"] - 1 for r in results[1:]]), "o-", color=SERIES[0],
              label="|T_mean/(γT₀) − 1|, throats (reservoir pipe area 4)")
    ax.loglog(kap, np.abs([r["work_on_cube_gas"] / r["p0V0"] - 1 for r in results[1:]]), "s-", color=SERIES[1],
              label="|work measured at the tracked surface / (p₀V₀) − 1|\n(floor ≈ 0.7%: numerical energy transport across it)")
    ax.axhline(abs(results[0]["T_over_gT0"] - 1), color=SERIES[0], lw=0.8, ls=":",
               label="uniform tube, temperature")
    ax.axhline(abs(results[0]["work_on_cube_gas"] / results[0]["p0V0"] - 1), color=SERIES[1], lw=0.8, ls=":",
               label="uniform tube, work")
    ax.set_xlabel("throat area / cube cross-section")
    ax.set_ylabel("relative deviation")
    ax.set_title("The smaller the throat, the closer to γT₀ and p₀V₀")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    save(fig, "k7/sa1_cube_euler.png")


if __name__ == "__main__":
    main()
