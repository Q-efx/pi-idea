"""K7.sa1 A1.1a - Air released into vacuum: where is the front?

Exact solution (centred rarefaction into vacuum; Toro ch. 4 vacuum section,
Landau & Lifshitz Fluid Mechanics, rarefaction section - section numbers to verify),
gas at rest for x<0, vacuum for x>0, xi = x/t:
    u = 2/(g+1) (c0 + xi),  c = (2 c0 - (g-1) xi)/(g+1),
    rho = rho0 (c/c0)^(2/(g-1)),  p = p0 (c/c0)^(2g/(g-1)),
for -c0 <= xi <= 2 c0/(g-1)  (= 5 c0 for g = 1.4).
rho ~ (edge distance)^5, so any density threshold eps sits behind the edge, at
    xi_eps = c0 (2 - (g+1) eps^((g-1)/2)) / (g-1).

Numerics: own MUSCL / exact-Riemann / SSP-RK2 solver (sa1_euler_core.py).
Resolution study N = 500 ... 8000 cells, threshold positions vs the exact ones,
Richardson extrapolation, the size and speed of the numerical precursor, the
effect of the vacuum threshold rho_vac.

Run:  .venv/bin/python experiments/k7/sa1_vacuum_front.py   (about 2.5 min)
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
R_AIR = 287.05          # J/(kg K), dry air
T0 = 293.15
P0 = 101325.0
RHO0 = P0 / (R_AIR * T0)
C0 = np.sqrt(g * P0 / RHO0)
T_END = 2.0e-3          # s; the fan head (-c0 t = -0.686 m) has not reached the wall
X_WALL, X_RIGHT = -0.75, 5.75
EPS = [1e-2, 1e-3, 1e-4, 1e-6]


def exact(x, t):
    xi = x / t
    rho = np.where(xi < -C0, RHO0, 0.0)
    u = np.zeros_like(x)
    p = np.where(xi < -C0, P0, 0.0)
    fan = (xi >= -C0) & (xi < 2 * C0 / (g - 1))
    c = (2 * C0 - (g - 1) * xi[fan]) / (g + 1)
    rho[fan] = RHO0 * (c / C0) ** (2 / (g - 1))
    p[fan] = P0 * (c / C0) ** (2 * g / (g - 1))
    u[fan] = 2 / (g + 1) * (C0 + xi[fan])
    return rho, u, p


def xi_eps(eps):
    return C0 * (2 - (g + 1) * eps ** ((g - 1) / 2)) / (g - 1)


def threshold_pos(x, rho, eps):
    """rightmost position where rho = eps*rho0 (log-linear interpolation)."""
    lev = eps * RHO0
    idx = np.nonzero(rho >= lev)[0]
    i = idx[-1]
    if i + 1 >= len(x) or rho[i + 1] <= 0:
        return x[i]
    a, b = np.log(rho[i]), np.log(rho[i + 1])
    return x[i] + (np.log(lev) - a) / (b - a) * (x[i + 1] - x[i])


def run(N, rho_vac_rel=1e-30, order=2):
    xf = np.linspace(X_WALL, X_RIGHT, N + 1)
    x = 0.5 * (xf[1:] + xf[:-1])
    rho = np.where(x < 0, RHO0, 0.0)
    p = np.where(x < 0, P0, 0.0)
    r = Run(xf, np.ones(N + 1), cons(rho, 0 * x, p, g), g, 0, 1, rho_vac=rho_vac_rel * RHO0,
            order=order)
    M0 = r.content()
    t0 = time.time()
    r.advance(T_END)
    W = r.prim()
    M1 = r.content()
    nz = np.nonzero(W[:, 0] > 0)[0][-1]
    out = dict(N=N, dx=r.dx, steps=r.nsteps, cpu=time.time() - t0, max_courant=r.max_courant,
               nclip=int(r.nclip), nneg=int(r.nneg),
               mass_drift=float(abs(M1[0] - M0[0] + r.bR[0]) / M0[0]),
               energy_drift=float(abs(M1[2] - M0[2] + r.bR[2]) / M0[2]),
               last_cell_x=float(x[nz]), last_cell_speed=float(x[nz] / T_END),
               last_cell_rho_rel=float(W[nz, 0] / RHO0))
    # precursor beyond the exact edge
    edge = 2 * C0 / (g - 1) * T_END
    beyond = x > edge
    out["mass_beyond_edge_rel"] = float((W[beyond, 0] * r.dx).sum() / (RHO0 * abs(X_WALL)))
    out["max_rho_beyond_edge_rel"] = float(W[beyond, 0].max() / RHO0) if beyond.any() else 0.0
    for e in EPS:
        out[f"x_{e:g}"] = float(threshold_pos(x, W[:, 0], e))
    rho_ex, _, _ = exact(x, T_END)
    out["L1_rho_rel"] = float(np.abs(W[:, 0] - rho_ex).sum() * r.dx / (RHO0 * abs(X_WALL)))
    out["profile"] = (x, W)
    return out


def main():
    print("=" * 78)
    print("K7.sa1 A1.1a  air (g = 1.4, 20 C) released into vacuum - the front")
    print("=" * 78)
    print(f"  c0 = {C0:.3f} m/s, rho0 = {RHO0:.5f} kg/m3, exact edge 2c0/(g-1) = {2*C0/(g-1):.2f} m/s")
    for e in EPS:
        print(f"  exact position of rho/rho0 = {e:g}:  xi = {xi_eps(e):8.2f} m/s  ({xi_eps(e)/C0:.4f} c0)")
    Ns = [500, 1000, 2000, 4000, 8000]
    res = []
    for N in Ns:
        o = run(N)
        res.append(o)
        print(f"  N={N:5d} dx={o['dx']*1e3:6.3f} mm steps={o['steps']:6d} cpu={o['cpu']:6.1f}s "
              f"Courant<= {o['max_courant']:.3f} clips={o['nclip']} neg={o['nneg']} "
              f"mass ledger {o['mass_drift']:.1e} energy ledger {o['energy_drift']:.1e}")
        print("         threshold speeds x/t (m/s): " + "  ".join(
            f"{e:g}: {o[f'x_{e:g}']/T_END:8.2f}" for e in EPS) + f"   L1(rho) {o['L1_rho_rel']:.2e}")
        print(f"         numerical precursor: last non-empty cell at {o['last_cell_speed']:.0f} m/s "
              f"(rho/rho0 {o['last_cell_rho_rel']:.1e}); mass beyond the exact edge "
              f"{o['mass_beyond_edge_rel']:.2e} of the column; max rho there {o['max_rho_beyond_edge_rel']:.1e}")
    # errors and Richardson
    summary = {"c0": C0, "rho0": RHO0, "edge_speed": 2 * C0 / (g - 1), "t_end": T_END, "runs": [],
               "richardson": {}}
    print("\n  error of threshold speed (numerical - exact), m/s, and observed order:")
    for e in EPS:
        ex = xi_eps(e)
        v = np.array([o[f"x_{e:g}"] / T_END for o in res])
        err = v - ex
        orders = np.log2(np.abs(err[:-1] / err[1:]))
        # Richardson from the 3 finest
        a, b, c = v[-3:]
        pr = np.log2(abs((a - b) / (b - c))) if (b - c) != 0 else np.nan
        vext = c + (c - b) / (2 ** pr - 1)
        summary["richardson"][f"{e:g}"] = dict(exact=ex, finest=float(v[-1]), order=float(pr),
                                               extrapolated=float(vext),
                                               extrap_err=float(vext - ex))
        print(f"   eps={e:g}: " + " ".join(f"{d:+8.2f}" for d in err) +
              "   orders " + " ".join(f"{q:.2f}" for q in orders) +
              f"   Richardson: {vext:.2f} (exact {ex:.2f}, diff {vext-ex:+.2f})")
    # floor and order sensitivity at N = 1000
    print("\n  sensitivity at N = 1000 (threshold speeds in m/s):")
    sens = []
    for rv, order in [(1e-30, 2), (1e-20, 2), (1e-12, 2), (1e-8, 2), (1e-30, 1)]:
        o = run(1000, rv, order)
        sens.append(dict(rho_vac_rel=rv, order=order, **{k: o[k] for k in o if k.startswith("x_")}))
        print(f"   rho_vac = {rv:.0e} rho0, order {order}: " +
              "  ".join(f"{e:g}: {o[f'x_{e:g}']/T_END:8.2f}" for e in EPS) +
              f"  steps {o['steps']}")
    for o in res:
        summary["runs"].append({k: o[k] for k in o if k != "profile"})
    summary["sensitivity_N1000"] = sens
    (HERE / "sa1_vacuum_front.json").write_text(json.dumps(summary, indent=1))

    # ------------------------------------------------------------------ figure
    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    ax = axs[0]
    xx = np.linspace(X_WALL, X_RIGHT, 20001)
    rho_ex, _, _ = exact(xx, T_END)
    ax.semilogy(xx / T_END, np.maximum(rho_ex / RHO0, 1e-30), color="#191919", lw=2.2,
                label="exact fan")
    for k, o in enumerate(res[::2]):
        x, W = o["profile"]
        ax.semilogy(x / T_END, np.maximum(W[:, 0] / RHO0, 1e-30), color=SERIES[k], lw=1.2,
                    label=f"numerical, {o['N']} cells (dx = {o['dx']*1e3:.2f} mm)")
    ax.axvline(2 * C0 / (g - 1), color=INK2, lw=0.8, ls="--")
    ax.text(2 * C0 / (g - 1) + 20, 3e-1, "exact edge\n2c₀/(γ−1) = 1716 m/s", fontsize=8, color=INK2)
    ax.set_ylim(1e-9, 2)
    ax.set_xlim(-500, 2900)
    ax.set_xlabel("x / t  (m/s)")
    ax.set_ylabel("density / density of the still air")
    ax.set_title("Air expanding into vacuum (t = 2 ms), Eulerian solver")
    ax.legend(loc="lower left")
    ax = axs[1]
    dxs = np.array([o["dx"] for o in res]) * 1e3
    for k, e in enumerate(EPS):
        v = np.array([o[f"x_{e:g}"] / T_END for o in res])
        ax.loglog(dxs, np.abs(v - xi_eps(e)), "o-", color=SERIES[k], ms=4,
                  label=f"ρ/ρ₀ = {e:g}  (exact {xi_eps(e):.0f} m/s)")
    ax.loglog(dxs, 30 * dxs / dxs[0] * 1, color=INK2, lw=0.8, ls=":", label="∝ dx (first order)")
    ax.set_xlabel("cell size dx (mm)")
    ax.set_ylabel("|numerical − exact| threshold speed (m/s)")
    ax.set_title("Dense part converges; the thin tail is a numerical artefact")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, "k7/sa1_vacuum_front.png")


if __name__ == "__main__":
    main()
