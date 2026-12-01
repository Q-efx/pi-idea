"""K7.sa4 numerical checks: split-step dt convergence, grid (dx, L) convergence, field vs free projection.

1. Split-step (Strang) vs exact Chebyshev, LLL rest packet, b = 0.05: fitted omega_s(dt) for dt = 0.2 ... 0.025 over
   2 cyclotron periods; error order in dt; Richardson extrapolation; comparison with my START estimate of an
   effective-field rescaling 1 + m^2 dt^2 / 3.
2. Grid: b = 0.05 and b = 0.01 LLL rest packets with dx halved and with a 1.5x larger box (Chebyshev); max deviation
   of Sigma_+(t) from the exact LL series.
3. Free vs field positive-energy projection: the free projector leaves negative-energy weight; its interference
   with the positive part trembles at ~2m (Zitterbewegung) in <Sigma_x> and <alpha_x>; the field projection removes it.
Usage: .venv/bin/python experiments/k7/sa4_convergence.py [--fast]     (about 2.5 min; --fast about 1 min)
"""
import argparse
import time

import numpy as np

from sa4_core import Field, Grid2D, fft2, ifft2, lb, matrix_pencil, norm, phase_slope, positive_packet, gaussian_packet, run, save_json
from sa4_landau import LLModel


def ll_series(b, t):
    ll = LLModel(b, 0.0, nmax=30)
    rho, _ = ll.density_rest(lb(b), (1, 1))
    L = ll.series(rho, t, keys=("S_up", "S_lo"))
    return L["S_up"] + L["S_lo"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    out = dict(dt_scan=[], grid=[], projection={})
    t_all = time.time()
    # ------------------------------------------------------------------ 1. dt scan
    b = 0.05
    Tc = 2 * np.pi / b
    g = Grid2D(128, 128.0)
    fld = Field(g, b)
    psi0, info = positive_packet(fld, lb(b), chi=(1, 1))
    w_exact = np.sqrt(1 + 2 * b) - 1
    n_per = 1.0 if args.fast else 2.0
    dts = (0.2, 0.1, 0.05) if args.fast else (0.2, 0.1, 0.05, 0.025)
    for dt in dts:
        t0 = time.time()
        _, s = run(fld, psi0, n_per * Tc, Tc / 40, method="split", dt=dt, verbose=False)
        Sp = s["S_up"] + s["S_lo"]
        w, e, _, _ = phase_slope(s["t"], Sp)
        dev = float(np.abs(Sp - ll_series(b, s["t"])).max())
        dt = float(s["dt_eff"])
        out["dt_scan"].append(dict(dt=dt, omega=w, err=e, rel_err=w / w_exact - 1, max_dev_LL=dev,
                                   pred_rescale=dt**2 / 3, runtime=time.time() - t0))
        print(f"  dt = {dt:6.4f}: omega_s = {w:.10f}  (omega/exact - 1 = {w / w_exact - 1:+.3e}; START guess +-dt^2/3 = "
              f"{dt**2 / 3:.2e}); max|Sigma - LL| = {dev:.2e}  ({time.time() - t0:.1f} s)", flush=True)
    dd = np.array([r["dt"] for r in out["dt_scan"]])
    ee = np.array([abs(r["rel_err"]) for r in out["dt_scan"]])
    order = np.polyfit(np.log(dd), np.log(ee), 1)[0]
    w1, w2 = out["dt_scan"][-2]["omega"], out["dt_scan"][-1]["omega"]
    rich = (4 * w2 - w1) / 3
    out["dt_order"] = float(order)
    out["richardson"] = dict(omega=rich, rel_err=rich / w_exact - 1)
    out["rel_err_over_dt2"] = [float(r["rel_err"] / r["dt"] ** 2) for r in out["dt_scan"]]
    print(f"  error order in dt: {order:.3f}; Richardson (last two dt): rel err {rich / w_exact - 1:+.2e};"
          f" rel_err/dt^2 = {[round(x, 5) for x in out['rel_err_over_dt2']]}")
    # ------------------------------------------------------------------ 2. grid convergence (Chebyshev)
    grids = [(0.05, 128, 128.0), (0.05, 256, 128.0), (0.05, 192, 192.0)]
    if not args.fast:
        grids += [(0.01, 128, 160.0), (0.01, 256, 160.0), (0.01, 192, 240.0)]
    for b_, N, L in grids:
        Tc_ = 2 * np.pi / b_
        g_ = Grid2D(N, L)
        f_ = Field(g_, b_)
        p_, inf_ = positive_packet(f_, lb(b_), chi=(1, 1))
        t0 = time.time()
        _, s = run(f_, p_, 1.0 * Tc_, Tc_ / 40, method="cheb", verbose=False)
        Sp = s["S_up"] + s["S_lo"]
        w, e, _, _ = phase_slope(s["t"], Sp)
        dev = float(np.abs(Sp - ll_series(b_, s["t"])).max())
        out["grid"].append(dict(b=b_, N=N, L=L, dx=L / N, omega=w, rel_err=w / (np.sqrt(1 + 2 * b_) - 1) - 1,
                                max_dev_LL=dev, edge_max=float(np.max(s["edge"])), runtime=time.time() - t0))
        print(f"  grid b={b_} N={N} L={L:.0f} dx={L / N:.3f}: omega/exact - 1 = {w / (np.sqrt(1 + 2 * b_) - 1) - 1:+.2e},"
              f" max|Sigma - LL| = {dev:.2e}, edge {np.max(s['edge']):.1e}", flush=True)
    # ------------------------------------------------------------------ 3. free vs field projection (b = 0.05)
    raw = gaussian_packet(fld, lb(b), chi=(1, 1))
    pk = fft2(raw)
    Hk = np.empty_like(pk)
    Hk[0] = pk[0] + g.km * pk[3]
    Hk[1] = pk[1] + g.kp * pk[2]
    Hk[2] = g.km * pk[1] - pk[2]
    Hk[3] = g.kp * pk[0] - pk[3]
    free = ifft2(0.5 * (pk + Hk / g.E))
    free /= np.sqrt(norm(free, g))
    for nm, p in (("free", free), ("field", psi0)):
        neg = norm(fld.project(p, -1), g)
        _, s = run(fld, p, 40.0, 0.125, method="cheb", verbose=False)
        Sp = s["S_up"] + s["S_lo"]
        # lines of Sigma_+(t): the slow precession (~0.049) and, if negative energy is present, Zitterbewegung
        # lines near +-2E ~ +-2.05 (interference of the + and - energy parts)
        pw, pc, _, _ = matrix_pencil(s["t"], Sp, n_max=8, rcond=1e-12)
        fast = [(float(x), float(abs(c))) for x, c in zip(pw, pc) if abs(x) > 1.0 and abs(c) > 1e-12]
        slow = [(float(x), float(abs(c))) for x, c in zip(pw, pc) if abs(x) <= 1.0 and abs(c) > 1e-12]
        out["projection"][nm] = dict(neg_weight=neg, Sigma_lines_fast=fast, Sigma_lines_slow=slow[:2])
        amp = max([c for _, c in fast], default=0.0)
        print(f"  {nm:5s} projection: negative-energy weight {neg:.2e}; Sigma_+ lines |w| > 1: "
              f"{[(round(x, 4), f'{c:.1e}') for x, c in fast[:3]]} (largest amplitude {amp:.1e}); slow "
              f"{[(round(x, 6), round(c, 4)) for x, c in slow[:1]]}", flush=True)
    # ------------------------------------------------------------------ 4. split-step = a spurious Pauli term
    # Theta = atan2(-<beta(Sigma x pi)_z>, <Sigma.pi>) is exactly constant for the true dynamics (a = 0); under the
    # Strang split-step it turns at a constant rate, i.e. the splitting acts like an anomaly a_spur = slope / b.
    out["spurious_anomaly"] = []
    for b_ in ((0.05,) if args.fast else (0.05, 0.02)):
        Tc_ = 2 * np.pi / b_
        p0 = 0.3
        g_ = Grid2D(128 if b_ == 0.05 else 160, 128.0 if b_ == 0.05 else 160.0)
        f_ = Field(g_, b_)
        p_, _ = positive_packet(f_, lb(b_), r0=(0.0, -p0 / b_), p0=(p0, 0.0), chi=(1, 1))
        for dt in ((0.2, 0.1) if args.fast else (0.2, 0.1, 0.05)):
            _, s = run(f_, p_, 1.0 * Tc_, Tc_ / 80, method="split", dt=dt, verbose=False)
            th = np.unwrap(np.arctan2(-s["Sxpi"], s["Sdotpi"]))
            slope = np.polyfit(s["t"], th, 1)[0]
            dte = float(s["dt_eff"])
            out["spurious_anomaly"].append(dict(b=b_, dt=dte, theta_slope=float(slope), a_spur=float(slope / b_),
                                                a_spur_over_dt2=float(slope / b_ / dte**2)))
            print(f"  split-step spurious anomaly: b = {b_}, dt = {dte:.4f}: a_spur = {slope / b_:.4e},"
                  f" a_spur/dt^2 = {slope / b_ / dte**2:.5f} (1/12 = {1 / 12:.5f})", flush=True)
    out["runtime_total"] = time.time() - t_all
    save_json(out, "sa4_convergence_fast.json" if args.fast else "sa4_convergence.json")


if __name__ == "__main__":
    main()
