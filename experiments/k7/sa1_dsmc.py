"""K7.sa1 A1.3 - Molecules released into vacuum: a DSMC simulation with full ledgers.

Monatomic hard-sphere gas, 1D in space, 3D velocities, Bird's no-time-counter (NTC)
collision sampling in slab cells (Bird, Molecular Gas Dynamics and the Direct
Simulation of Gas Flows, 1994 - to verify edition/section).  Units: molecular mass
m = 1, k T0 = 1 (thermal speed sigma = 1), n0 = 1, mean free path lambda0 = 1
(hard spheres: lambda = 1/(sqrt2 n sigma_T)).  Sound speed c0 = sqrt(5/3).
Gas initially in -L < x < 0 (specular wall at -L), vacuum for x > 0.

Two runs with the same initial molecules (same seed):
  collisionless  - no collisions: no molecule can ever change its velocity (except at
                   the wall); the empty side fills only by SELECTION of fast molecules.
                   Exact profile: n/n0 = [erfc(x/(sqrt2 t)) - erfc((x+2L)/(sqrt2 t))]/2.
  collisional    - lambda0 = 1, c0 t up to 200 lambda0 (Kn << 1 in the bulk).
Ledger per molecule: every momentum/energy change is booked to its collision
partner (with the partner's starting position x0) or to the wall.

Run:  .venv/bin/python experiments/k7/sa1_dsmc.py   (about 1-2 min)
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit
from scipy.special import erfc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

C0 = np.sqrt(5.0 / 3.0)
L = 500.0                    # column length (lambda0)
PPL = 1000                   # simulated particles per lambda0 (unit area)
FN = 1.0 / PPL               # real molecules per simulated particle (n0 = 1)
SIGT = 1.0 / np.sqrt(2.0)    # hard-sphere cross-section -> lambda0 = 1
DXC = 0.5                    # cell size (lambda0)
XMAX = 1400.0
DT = 0.1                     # time step (mean collision time at n0: 1/1.596 = 0.627)
SNAP_C0T = [25.0, 50.0, 100.0, 200.0]
SEED = 20261201


@njit(cache=True)
def _seed(s):
    np.random.seed(s)


@njit(cache=True)
def advance(x, v, x0, alive, nsteps, dt, collide, gmax, rem,
            dpc, dec, dpw, dp_behind, dp_ahead, out_p, out_e, L, XMAX, DXC, FN, SIGT):
    n = x.shape[0]
    ncell = gmax.shape[0]
    vc = DXC * 1.0
    cnt = np.zeros(ncell, np.int64)
    start = np.zeros(ncell + 1, np.int64)
    order = np.zeros(n, np.int64)
    cell = np.zeros(n, np.int64)
    ncoll = 0
    for step in range(nsteps):
        # ---- free flight, wall, outflow
        for i in range(n):
            if not alive[i]:
                continue
            x[i] += v[i, 0] * dt
            if x[i] < -L:
                x[i] = -2.0 * L - x[i]
                dpw[i] += -2.0 * v[i, 0]          # wall impulse on this molecule (v_x < 0 before)
                v[i, 0] = -v[i, 0]
            if x[i] >= XMAX:
                alive[i] = False
                out_p[0] += v[i, 0]
                out_e[0] += 0.5 * (v[i, 0] ** 2 + v[i, 1] ** 2 + v[i, 2] ** 2)
        if not collide:
            continue
        # ---- sort into cells
        for c in range(ncell):
            cnt[c] = 0
        for i in range(n):
            if alive[i]:
                c = int((x[i] + L) / DXC)
                if c >= ncell:
                    c = ncell - 1
                cell[i] = c
                cnt[c] += 1
        start[0] = 0
        for c in range(ncell):
            start[c + 1] = start[c] + cnt[c]
        for c in range(ncell):
            cnt[c] = 0
        for i in range(n):
            if alive[i]:
                c = cell[i]
                order[start[c] + cnt[c]] = i
                cnt[c] += 1
        # ---- NTC collisions
        for c in range(ncell):
            nc = cnt[c]
            if nc < 2:
                continue
            fsel = 0.5 * nc * (nc - 1) * FN * SIGT * gmax[c] * dt / vc + rem[c]
            nsel = int(fsel)
            rem[c] = fsel - nsel
            for k in range(nsel):
                a = order[start[c] + int(np.random.random() * nc)]
                b = a
                while b == a:
                    b = order[start[c] + int(np.random.random() * nc)]
                gx = v[a, 0] - v[b, 0]
                gy = v[a, 1] - v[b, 1]
                gz = v[a, 2] - v[b, 2]
                gm = np.sqrt(gx * gx + gy * gy + gz * gz)
                if gm > gmax[c]:
                    gmax[c] = gm
                if np.random.random() * gmax[c] >= gm:
                    continue
                # isotropic scattering in the centre-of-mass frame (hard spheres)
                cth = 2.0 * np.random.random() - 1.0
                sth = np.sqrt(1.0 - cth * cth)
                ph = 2.0 * np.pi * np.random.random()
                gpx = gm * cth
                gpy = gm * sth * np.cos(ph)
                gpz = gm * sth * np.sin(ph)
                # change of molecule a: (g' - g)/2 ; molecule b gets the opposite
                dvx = 0.5 * (gpx - gx)
                dvy = 0.5 * (gpy - gy)
                dvz = 0.5 * (gpz - gz)
                ea0 = 0.5 * (v[a, 0] ** 2 + v[a, 1] ** 2 + v[a, 2] ** 2)
                eb0 = 0.5 * (v[b, 0] ** 2 + v[b, 1] ** 2 + v[b, 2] ** 2)
                v[a, 0] += dvx; v[a, 1] += dvy; v[a, 2] += dvz
                v[b, 0] -= dvx; v[b, 1] -= dvy; v[b, 2] -= dvz
                ea1 = 0.5 * (v[a, 0] ** 2 + v[a, 1] ** 2 + v[a, 2] ** 2)
                eb1 = 0.5 * (v[b, 0] ** 2 + v[b, 1] ** 2 + v[b, 2] ** 2)
                dpc[a, 0] += dvx; dpc[a, 1] += dvy; dpc[a, 2] += dvz
                dpc[b, 0] -= dvx; dpc[b, 1] -= dvy; dpc[b, 2] -= dvz
                dec[a] += ea1 - ea0
                dec[b] += eb1 - eb0
                if x0[b] < x0[a]:                   # partner started behind a
                    dp_behind[a] += dvx
                    dp_ahead[b] -= dvx
                else:
                    dp_ahead[a] += dvx
                    dp_behind[b] -= dvx
                ncoll += 1
    return ncoll


def init(L=L, PPL=PPL):
    rng = np.random.default_rng(SEED)
    n = int(L * PPL)
    x = -L + (np.arange(n) + rng.random(n)) / PPL       # stratified uniform positions
    v = rng.normal(0.0, 1.0, (n, 3))
    return x, v


def free_profile(xs, t, L=L):
    s = np.sqrt(2.0) * t
    return 0.5 * (erfc(xs / s) - erfc((xs + 2 * L) / s))


def euler_profile(xi):
    """centred fan for gamma = 5/3: rho/rho0, u, T/T0 vs xi = x/t (lambda0/time units)."""
    rho = np.where(xi < -C0, 1.0, 0.0)
    u = np.zeros_like(xi)
    T = np.where(xi < -C0, 1.0, 0.0)
    fan = (xi >= -C0) & (xi < 3 * C0)
    c = (2 * C0 - (2.0 / 3.0) * xi[fan]) / (8.0 / 3.0)
    rho[fan] = (c / C0) ** 3
    u[fan] = 0.75 * (C0 + xi[fan])
    T[fan] = (c / C0) ** 2
    return rho, u, T


def quantile_front(x_alive, t, q, PPL=PPL):
    """position beyond which q * n0 c0 t molecules lie (count-based, robust)."""
    k = int(round(q * C0 * t * PPL))
    xs = np.sort(x_alive)[::-1]
    return xs[k - 1] if 0 < k <= len(xs) else np.nan


def binned(x, v, t, edges, PPL=PPL):
    idx = np.digitize(x, edges) - 1
    nb = len(edges) - 1
    w = np.diff(edges)
    cnt = np.bincount(idx[(idx >= 0) & (idx < nb)], minlength=nb).astype(float)
    ok = (idx >= 0) & (idx < nb)
    su = np.bincount(idx[ok], weights=v[ok, 0], minlength=nb)
    su2 = np.bincount(idx[ok], weights=v[ok, 0] ** 2, minlength=nb)
    sp2 = np.bincount(idx[ok], weights=v[ok, 1] ** 2 + v[ok, 2] ** 2, minlength=nb)
    with np.errstate(invalid="ignore", divide="ignore"):
        u = su / cnt
        Tx = su2 / cnt - u ** 2
        Tp = sp2 / (2 * cnt)
    return cnt / (w * PPL), u, Tx, Tp, cnt


def run(collide, L=L, PPL=PPL, XMAX=XMAX, snaps_c0t=SNAP_C0T):
    x, v = init(L, PPL)
    n = len(x)
    x0 = x.copy()
    v0 = v.copy()
    alive = np.ones(n, np.bool_)
    ncell = int((XMAX + L) / DXC) + 1
    FN = 1.0 / PPL
    gmax = np.full(ncell, 6.0)
    rem = np.zeros(ncell)
    dpc = np.zeros((n, 3)); dec = np.zeros(n); dpw = np.zeros(n)
    dpb = np.zeros(n); dpa = np.zeros(n)
    out_p = np.zeros(1); out_e = np.zeros(1)
    _seed(SEED + (1 if collide else 0))
    t = 0.0
    snaps = []
    ncoll = 0
    tic = time.time()
    for c0t in snaps_c0t:
        t_target = c0t / C0
        ns = int(round((t_target - t) / DT))
        ncoll += advance(x, v, x0, alive, ns, DT, collide, gmax, rem, dpc, dec, dpw, dpb, dpa, out_p, out_e,
                         L, XMAX, DXC, FN, SIGT)
        t += ns * DT
        snaps.append(dict(t=t, x=x[alive].copy(), v=v[alive].copy()))
    cpu = time.time() - tic
    return dict(x=x, v=v, x0=x0, v0=v0, alive=alive, dpc=dpc, dec=dec, dpw=dpw, dpb=dpb, dpa=dpa,
                out_p=out_p[0], out_e=out_e[0], t=t, snaps=snaps, ncoll=ncoll, cpu=cpu)


def ledgers(R, label):
    a = R["alive"]
    v, v0 = R["v"], R["v0"]
    res = {}
    # momentum (x): sum v - sum v0 = wall impulse - outflow
    # exact (compensated) sums so that the residual is not a summation artefact
    resid_p = math.fsum(np.concatenate([v[a, 0], [R["out_p"]], -v0[:, 0], -R["dpw"]]))
    res["momentum_gain_real"] = float(FN * (v[a, 0].sum() - v0[:, 0].sum()))
    res["p0_t"] = R["t"]                         # p0 = n0 k T0 = 1
    res["momentum_resid_rel"] = float(abs(resid_p) / abs(math.fsum(R["dpw"])))
    res["sum_collisional_dp"] = [float(s) for s in R["dpc"].sum(axis=0)]
    E0 = 0.5 * math.fsum((v0 ** 2).ravel())
    E1 = 0.5 * math.fsum((v[a] ** 2).ravel()) + R["out_e"]
    res["energy_resid_rel"] = float(abs(E1 - E0) / E0)
    # per-molecule identity: v - v0 = collisions + wall
    ident = np.abs(v[:, 0] - v0[:, 0] - R["dpc"][:, 0] - R["dpw"]).max()
    res["per_molecule_identity_max"] = float(ident)
    res["ekin_identity_max"] = float(np.abs(0.5 * (v ** 2).sum(1) - 0.5 * (v0 ** 2).sum(1) - R["dec"]).max())
    # front group: x > 2 c0 t at the end
    t = R["t"]
    front = a & (R["x"] > 2 * C0 * t)
    nf = int(front.sum())
    pf = v[front, 0].sum()
    pf0 = v0[front, 0].sum()
    res["front_n"] = nf
    res["front_fraction_of_column"] = nf / len(v)
    res["front_vx_mean"] = float(v[front, 0].mean()) if nf else float("nan")
    res["front_vx0_mean"] = float(v0[front, 0].mean()) if nf else float("nan")
    res["front_P_initial_share"] = float(pf0 / pf) if nf else float("nan")
    res["front_P_from_collisions_share"] = float(R["dpc"][front, 0].sum() / pf) if nf else float("nan")
    res["front_P_from_wall_share"] = float(R["dpw"][front].sum() / pf) if nf else float("nan")
    gain = R["dpc"][front, 0].sum()
    res["front_gain_from_partners_behind"] = float(R["dpb"][front].sum() / gain) if gain != 0 else float("nan")
    res["front_gain_from_partners_ahead"] = float(R["dpa"][front].sum() / gain) if gain != 0 else float("nan")
    ke = 0.5 * (v[front] ** 2).sum()
    res["front_KE_initial_share"] = float(0.5 * (v0[front] ** 2).sum() / ke) if nf else float("nan")
    res["front_KE_from_collisions_share"] = float(R["dec"][front].sum() / ke) if nf else float("nan")
    res["front_x0_median"] = float(np.median(R["x0"][front])) if nf else float("nan")
    # where the energy came from: the rest lost what the front gained
    rest = ~front
    res["rest_KE_change_from_collisions"] = float(R["dec"][rest].sum())
    res["front_KE_change_from_collisions"] = float(R["dec"][front].sum())
    print(f"  [{label}] {R['ncoll']} collisions, cpu {R['cpu']:.1f} s, t = {t:.2f} (c0 t = {C0*t:.0f} lambda0)")
    print(f"     momentum: sum m v - sum m v(0) - wall impulse = {resid_p:.2e} (rel {res['momentum_resid_rel']:.1e});"
          f" real momentum gained {res['momentum_gain_real']:.3f} vs p0 t = {t:.3f}")
    print(f"     collisions conserve momentum: sum of all collisional kicks = "
          f"({res['sum_collisional_dp'][0]:.1e}, {res['sum_collisional_dp'][1]:.1e}, {res['sum_collisional_dp'][2]:.1e});"
          f" energy drift {res['energy_resid_rel']:.1e}")
    print(f"     per molecule: max |v - v0 - kicks - wall| = {ident:.1e}; |KE - KE0 - booked| = {res['ekin_identity_max']:.1e}")
    print(f"     front group (x > 2 c0 t): {nf} molecules ({res['front_fraction_of_column']:.2e} of the column), "
          f"mean v_x now {res['front_vx_mean']:.3f}, at start {res['front_vx0_mean']:.3f} (c0 = {C0:.3f})")
    print(f"       their x-momentum: {res['front_P_initial_share']:.3f} brought from the start (selection), "
          f"{res['front_P_from_collisions_share']:.3f} gained in collisions, {res['front_P_from_wall_share']:.3f} from the wall")
    if gain != 0:
        print(f"       of the collisional gain: {res['front_gain_from_partners_behind']:.3f} from partners that started "
              f"behind them, {res['front_gain_from_partners_ahead']:.3f} from partners that started ahead")
        print(f"       kinetic energy: {res['front_KE_initial_share']:.3f} from the start, "
              f"{res['front_KE_from_collisions_share']:.3f} gained in collisions; "
              f"the rest of the gas lost {-res['rest_KE_change_from_collisions']*FN:.4f} in collisions "
              f"(front gained {res['front_KE_change_from_collisions']*FN:.4f}, real units)")
    return res


def main():
    print("=" * 78)
    print("K7.sa1 A1.3  DSMC: hard-sphere molecules released into vacuum (1D space, 3D velocities)")
    print("=" * 78)
    print(f"  {int(L*PPL)} simulated molecules, column {L:.0f} lambda0, cells {DXC} lambda0, dt {DT} "
          f"(mean collision time 0.627), snapshots at c0 t = {SNAP_C0T} lambda0")
    out = {}
    runs = {}
    for collide, label in ((False, "collisionless"), (True, "collisional")):
        R = run(collide)
        runs[label] = R
        out[label] = ledgers(R, label)
    # fronts vs time
    print("\n  front positions xi/c0 (quantile q: q n0 c0 t molecules lie beyond):")
    qs = [1e-2, 1e-3, 1e-4]
    eu = {q: 3 - (256 * q) ** 0.25 for q in qs}
    fr = {}
    for label in ("collisionless", "collisional"):
        fr[label] = []
        for s in runs[label]["snaps"]:
            row = [quantile_front(s["x"], s["t"], q) / (C0 * s["t"]) for q in qs]
            fr[label].append(row)
            print(f"   {label:13s} c0 t = {C0*s['t']:5.0f}: " + "  ".join(
                f"q={q:g}: {r:.3f}" for q, r in zip(qs, row)) +
                f"   fastest molecule x/(c0 t) = {s['x'].max()/(C0*s['t']):.3f}")
    print("   Euler (gamma 5/3):         " + "  ".join(f"q={q:g}: {eu[q]:.3f}" for q in qs) + "   edge 3.000")
    out["fronts"] = dict(q=qs, euler=[eu[q] for q in qs], c0t=SNAP_C0T, **fr)
    # bulk profile comparison at the last snapshot (collisional)
    s = runs["collisional"]["snaps"][-1]
    t = s["t"]
    edges = np.linspace(-1.5 * C0 * t, 3.5 * C0 * t, 201)
    nn, uu, Tx, Tp, cnt = binned(s["x"], s["v"], t, edges)
    mid = 0.5 * (edges[1:] + edges[:-1])
    rho_e, u_e, T_e = euler_profile(mid / t)
    sel = (mid / t > -0.8 * C0) & (rho_e > 0.05)
    dev_rho = np.max(np.abs(nn[sel] / rho_e[sel] - 1))
    dev_u = np.max(np.abs(uu[sel] - u_e[sel])) / C0
    print(f"\n  collisional, c0 t = 200 lambda0, where Euler density > 0.05: max |n/n_Euler - 1| = {dev_rho:.3f}, "
          f"max |u - u_Euler| = {dev_u:.3f} c0")
    out["bulk_vs_euler"] = dict(max_rel_dev_density=float(dev_rho), max_dev_u_over_c0=float(dev_u))
    (HERE / "sa1_dsmc.json").write_text(json.dumps(out, indent=1, default=float))

    # ------------------------------------------------------------------ figure
    style()
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    ax = axs[0, 0]
    xi = np.linspace(-1.5, 4.5, 600) * C0
    ax.semilogy(xi / C0, np.maximum(euler_profile(xi)[0], 1e-9), color="#191919", lw=2.2,
                label="Euler fan (γ = 5/3), exact")
    ax.semilogy(xi / C0, free_profile(xi * runs["collisionless"]["snaps"][-1]["t"],
                                      runs["collisionless"]["snaps"][-1]["t"]),
                color=INK2, lw=1.4, ls="--", label="free flight, exact ½ erfc")
    for k, sn in enumerate(runs["collisional"]["snaps"]):
        if k in (0, 3):
            e2 = np.linspace(-1.5 * C0 * sn["t"], 4.5 * C0 * sn["t"], 121)
            n2 = binned(sn["x"], sn["v"], sn["t"], e2)[0]
            m2 = 0.5 * (e2[1:] + e2[:-1])
            ax.semilogy(m2 / (C0 * sn["t"]), np.where(n2 > 0, n2, np.nan), "o", ms=2.5, color=SERIES[k],
                        label=f"DSMC with collisions, c₀t = {C0*sn['t']:.0f} λ")
    sn = runs["collisionless"]["snaps"][-1]
    e2 = np.linspace(-1.5 * C0 * sn["t"], 4.5 * C0 * sn["t"], 121)
    n2 = binned(sn["x"], sn["v"], sn["t"], e2)[0]
    ax.semilogy(0.5 * (e2[1:] + e2[:-1]) / (C0 * sn["t"]), np.where(n2 > 0, n2, np.nan), "x", ms=3,
                color=SERIES[1], label="DSMC without collisions")
    ax.set_ylim(1e-5, 2)
    ax.set_xlabel("x / (c₀ t)")
    ax.set_ylabel("density / initial density")
    ax.set_title("Molecules into vacuum: density")
    ax.legend(loc="lower left", fontsize=7)
    ax = axs[0, 1]
    c0t = np.array(SNAP_C0T)
    for k, q in enumerate(qs):
        ax.semilogx(c0t, [r[k] for r in fr["collisional"]], "o-", color=SERIES[k], label=f"with collisions, q = {q:g}")
        ax.semilogx(c0t, [r[k] for r in fr["collisionless"]], "x--", color=SERIES[k], lw=0.9,
                    label=f"free flight, q = {q:g}")
        ax.axhline(eu[q], color=SERIES[k], lw=0.8, ls=":")
    ax.axhline(3.0, color="#191919", lw=0.8)
    ax.text(26, 2.93, "hydrodynamic edge 3c₀", fontsize=8, va="top")
    ax.set_xlabel("c₀ t (mean free paths)")
    ax.set_ylabel("front position / (c₀ t)")
    ax.set_title("Fronts (dotted: Euler value for the same q)")
    ax.set_ylim(1.3, 3.1)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), fontsize=7, ncol=3)
    ax = axs[1, 0]
    ok = cnt > 30
    ax.plot(mid[ok] / (C0 * t), uu[ok] / C0, "o", ms=2.5, color=SERIES[0], label="DSMC mean velocity")
    ax.plot(mid / (C0 * t), np.where(rho_e > 0, u_e, np.nan) / C0, color="#191919", lw=1.6, label="Euler u")
    ax.plot(mid[ok] / (C0 * t), Tx[ok], "o", ms=2.5, color=SERIES[1], label="DSMC T along x / T₀")
    ax.plot(mid[ok] / (C0 * t), Tp[ok], "o", ms=2.5, color=SERIES[2], label="DSMC T across / T₀")
    ax.plot(mid / (C0 * t), np.where(rho_e > 0, T_e, np.nan), color=INK2, lw=1.6, ls="--", label="Euler T / T₀")
    ax.set_xlabel("x / (c₀ t)")
    ax.set_ylabel("u / c₀  and  T / T₀")
    ax.set_title("With collisions, c₀t = 200 λ: the gas cools as it speeds up")
    ax.legend(loc="upper left", fontsize=7)
    ax = axs[1, 1]
    labels = ["free flight", "with collisions"]
    o1, o2 = out["collisionless"], out["collisional"]
    init_sh = [o1["front_P_initial_share"], o2["front_P_initial_share"]]
    coll_sh = [o1["front_P_from_collisions_share"], o2["front_P_from_collisions_share"]]
    wall_sh = [o1["front_P_from_wall_share"], o2["front_P_from_wall_share"]]
    xpos = np.arange(2)
    ax.bar(xpos, init_sh, 0.55, color=SERIES[0], label="had it from the start (selection)")
    ax.bar(xpos, coll_sh, 0.55, bottom=init_sh, color=SERIES[1], label="gained in collisions")
    ax.bar(xpos, wall_sh, 0.55, bottom=np.array(init_sh) + np.array(coll_sh), color=SERIES[2],
           label="from the back wall")
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels)
    ax.set_ylabel("share of the front molecules' forward momentum")
    ax.set_title("Front molecules (x > 2c₀t): where their momentum came from")
    ax.legend(loc="upper left", fontsize=7)
    ax.set_ylim(0, 1.25)
    fig.tight_layout()
    save(fig, "k7/sa1_dsmc.png")


if __name__ == "__main__":
    main()
