"""K7.sa4 measurement 2: moving packets (kinetic momentum p0 perpendicular to B), g = 2 (no Pauli term).

Questions
  * does the spin follow the momentum ("lock-step")? Three levels of the statement are measured:
      (i)  operator level: <Sigma.pi> and <beta (Sigma x pi)_z> are constants of motion for ANY static B (sympy:
           sa4_algebra.py) -> relative spin-momentum angle Theta = atan2(-<beta(Sigma x pi)_z>, <Sigma.pi>) is constant;
      (ii) level by level: spin precession lines = orbit lines of the beta Sigma_z = -1 ladder;
      (iii) averaged vectors: phase of <Sigma_+> vs phase of <pi_+> (drifts at O(b) omega_c, see START/MILESTONE).
  * the simulation is compared with the exact LL model (uniform B, sigma = l_B, guiding centre at the origin).
  * non-uniform B_z(x, y) = b [1 + eps cos(x/w) exp(-y^2/(2 w^2))]: conservation of <Sigma.pi> with the exact
    (Chebyshev) propagator and with the split-step at several dt (drift vs dt).
Usage
  .venv/bin/python experiments/k7/sa4_moving.py          # all parts (about 4 min; cases cached in sa4_ckpt/)
  .venv/bin/python experiments/k7/sa4_moving.py --fast   # b = 0.05, p0 = 0.3 only + short dt scan (about 1 min)
"""
import argparse
import time

import numpy as np

from sa4_core import CKPT, Field, grid_for, lb, matrix_pencil, phase_slope, positive_packet, run, save_json
from sa4_landau import LLModel

KEYS_LL = ("S_up", "S_lo", "pi", "Sdotpi", "Sxpi", "pi_upL", "pi_dnL", "w_upL", "E")


def chi_of(kind):
    return {"long": (1, 1), "trans": (1, 1j)}[kind]           # p0 along +x: long = spin +x, trans = spin +y


def simulate(name, b, sigma, p0, chi, n_per, method="cheb", dt=0.05, eps=0.0, w=8.0, a=0.0, cache=True,
             nobs_per=40, R_extra=0.0):
    f_npz = CKPT / f"sa4_mov_{name}.npz"
    if cache and f_npz.exists():
        d = np.load(f_npz)          # numeric arrays only (written by this script)
        return {k: d[k] for k in d.files}
    Tc = 2 * np.pi / b
    R_orb = p0 / b
    g = grid_for(b, sigma, R_orb=R_orb + R_extra)
    fld = Field(g, b, a=a, eps=eps, w=w, wy=w)
    t0 = time.time()
    psi, info = positive_packet(fld, sigma, r0=(0.0, -R_orb), p0=(p0, 0.0), chi=chi)
    print(f"  [{name}] {g}, R = {fld.R:.2f}, kept {info['kept']:.6f}, neg weight {info['neg_weight']:.1e} "
          f"(free projector: {info['neg_weight_free_proj']:.1e})", flush=True)
    dt_obs = Tc / nobs_per
    psi_end, s = run(fld, psi, n_per * Tc, dt_obs, method=method, dt=dt, energy_every=nobs_per, verbose=False)
    neg_end = float(np.sum(np.abs(fld.project(psi_end, -1)) ** 2) * g.dA)
    out = dict(s)
    out.update(dict(b=b, sigma=sigma, p0=p0, N=g.N, L=g.L, kept=info["kept"], neg0=info["neg_weight"],
                    neg_free=info["neg_weight_free_proj"], neg_end=neg_end, runtime=time.time() - t0, a=a, eps=eps))
    if cache:
        np.savez(f_npz, **out)
    print(f"  [{name}] {method} done in {time.time() - t0:.1f} s; edge max {np.max(s['edge']):.1e}; "
          f"neg weight at end {neg_end:.1e}", flush=True)
    return out


def theta_rel(d):
    return np.unwrap(np.arctan2(-np.real(d["Sxpi"]), np.real(d["Sdotpi"])))


def analyse_uniform(name, d, b, p0, kind, a=0.0):
    t = d["t"]
    ll = LLModel(b, a, nmax=int(max(60, 3 * (p0**2 / (2 * b)) + 60)))
    rho, tail = ll.density_coherent(p0, chi_of(kind))
    L = ll.series(rho, t, keys=KEYS_LL)
    Sp, LSp = d["S_up"] + d["S_lo"], L["S_up"] + L["S_lo"]
    bSp = d["S_up"] - d["S_lo"]
    dev = dict(
        Sigma=float(np.abs(Sp - LSp).max()), pi=float(np.abs(d["pi"] - L["pi"]).max()),
        Sdotpi=float(np.abs(d["Sdotpi"] - L["Sdotpi"].real).max()), Sxpi=float(np.abs(d["Sxpi"] - L["Sxpi"].real).max()),
        pi_dn=float(np.abs(d["pi_dn"] - L["pi_dnL"] / (1 - L["w_upL"].real)).max()),
        pi_up=float(np.abs(d["pi_up"] - L["pi_upL"] / L["w_upL"].real).max()))
    ws, es, ph_s, _ = phase_slope(t, Sp)
    wb, eb, ph_b, _ = phase_slope(t, bSp)
    wo, eo, ph_o, _ = phase_slope(t, d["pi"])
    wsL, _, _, _ = phase_slope(t, LSp)
    woL, _, _, _ = phase_slope(t, L["pi"])
    th = theta_rel(d)
    # level-by-level: pencil lines of the spin signal and of the two ladders' orbits
    pen_s = matrix_pencil(t, Sp, n_max=6, rcond=1e-10)
    pen_dn = matrix_pencil(t, d["pi_dn"], n_max=6, rcond=1e-10)
    pen_up = matrix_pencil(t, d["pi_up"], n_max=6, rcond=1e-10)
    E = np.sqrt(1 + 2 * b * np.arange(40))
    w_n = np.diff(E)
    top = lambda pen: [(float(x), float(abs(c))) for x, c in zip(pen[0][:4], pen[1][:4])]  # noqa: E731
    res = dict(case=name, b=b, p0=p0, spin=kind, a=a, N=int(d["N"]), L=float(d["L"]),
               dev_vs_LL=dev, omega_Sigma=ws, err_Sigma=es, omega_bSigma=wb, err_bSigma=eb, omega_pi=wo, err_pi=eo,
               omega_Sigma_LL=wsL, omega_pi_LL=woL, drift_over_b=(ws - wo) / b, drift_over_b_err=np.hypot(es, eo) / b,
               drift_bSigma_over_b=(wb - wo) / b, drift_LL_over_b=(wsL - woL) / b,
               Theta0=float(th[0]), Theta_range=float(th.max() - th.min()),
               Sdotpi_0=float(np.real(d["Sdotpi"][0])), Sdotpi_dev=float(np.abs(d["Sdotpi"] - d["Sdotpi"][0]).max()),
               Sxpi_dev=float(np.abs(d["Sxpi"] - d["Sxpi"][0]).max()),
               Sigma_abs_end=float(abs(Sp[-1])), pi_abs_0=float(abs(d["pi"][0])), pi_abs_end=float(abs(d["pi"][-1])),
               pencil_spin=top(pen_s), pencil_orbit_dn=top(pen_dn), pencil_orbit_up=top(pen_up), exact_w_n=w_n[:6].tolist(),
               E=float(np.nanmean(d["E"])), w_up=float(np.mean(d["w_up"])), neg0=float(d["neg0"]), neg_end=float(d["neg_end"]),
               neg_free=float(d["neg_free"]), edge_max=float(np.max(d["edge"])), norm_drift=float(np.abs(d["norm"] - 1).max()),
               LL_tail=tail, runtime=float(d["runtime"]))
    print(f"  {name}: max dev vs LL: Sigma {dev['Sigma']:.1e}, pi {dev['pi']:.1e}, Sigma.pi {dev['Sdotpi']:.1e}, "
          f"ladders {max(dev['pi_dn'], dev['pi_up']):.1e} | <Sigma.pi> {res['Sdotpi_0']:.6f} const to {res['Sdotpi_dev']:.1e},"
          f" Theta range {res['Theta_range']:.1e} | (w_Sigma - w_pi)/b = {res['drift_over_b']:+.5f} +- {res['drift_over_b_err']:.1e}"
          f" (LL {res['drift_LL_over_b']:+.5f})", flush=True)
    print(f"      pencil spin {[round(x, 7) for x, _ in res['pencil_spin']]}  orbit(dn) "
          f"{[round(x, 7) for x, _ in res['pencil_orbit_dn']]}  orbit(up) {[round(x, 7) for x, _ in res['pencil_orbit_up']]}"
          f"  exact w_n {[round(x, 7) for x in w_n[:4]]}", flush=True)
    return res


def conservation(name, d):
    t = d["t"]
    sp0 = float(np.real(d["Sdotpi"][0]))
    return dict(case=name, method=str(name.split("_")[-1]), Sdotpi_0=sp0,
                Sdotpi_maxdev=float(np.abs(d["Sdotpi"] - sp0).max()),
                Sxpi_maxdev=float(np.abs(d["Sxpi"] - d["Sxpi"][0]).max()),
                Sdotpi_end_minus_0=float(np.real(d["Sdotpi"][-1]) - sp0),
                Sdotpi_trend=float(np.polyfit(t, np.real(d["Sdotpi"]), 1)[0]),
                E_maxdev=float(np.nanmax(np.abs(d["E"] - np.nanmean(d["E"])))) if np.any(np.isfinite(d["E"])) else None,
                edge_max=float(np.max(d["edge"])), norm_drift=float(np.abs(d["norm"] - 1).max()),
                pi_abs_min=float(np.abs(d["pi"]).min()), runtime=float(d["runtime"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    cache = not args.fast
    t_all = time.time()
    res = dict(uniform=[], conservation=[])
    # ---------------------------------------------------------------- A: uniform B, LL comparison
    cases = [(0.05, 0.3, "long", 6.0)] if args.fast else [
        (0.05, 0.2, "long", 6.0), (0.05, 0.2, "trans", 6.0), (0.05, 0.3, "long", 6.0), (0.05, 0.3, "trans", 6.0),
        (0.05, 0.5, "long", 6.0), (0.05, 0.5, "trans", 6.0), (0.02, 0.3, "long", 4.0), (0.01, 0.2, "long", 3.0)]
    for b, p0, kind, n_per in cases:
        name = f"b{b}_p{p0}_{kind}"
        d = simulate(name, b, lb(b), p0, chi_of(kind), n_per, cache=cache)
        res["uniform"].append(analyse_uniform(name, d, b, p0, kind))
    if not args.fast:
        # generic packet (sigma = 2 l_B, no LL model): conservation only
        b = 0.05
        d = simulate("b0.05_p0.3_long_s2_cheb", b, 2 * lb(b), 0.3, (1, 1), 4.0, cache=cache)
        res["conservation"].append(conservation("b0.05_p0.3_long_s2_cheb", d))
    # ---------------------------------------------------------------- B: non-uniform B, Chebyshev + split-step dt scan
    b, eps, w, p0 = 0.05, 0.5, 8.0, 0.3
    n_per = 2.0 if args.fast else 4.0
    d = simulate("nonuni_cheb", b, lb(b), p0, (1, 1), n_per, eps=eps, w=w, cache=cache, R_extra=8.0)
    res["conservation"].append(conservation("nonuni_cheb", d))
    res["nonuniform_traj"] = dict(t=d["t"].tolist(), r=[[z.real, z.imag] for z in d["r"]],
                                 Sdotpi=np.real(d["Sdotpi"]).tolist())
    dts = (0.2, 0.1) if args.fast else (0.2, 0.1, 0.05, 0.025)
    for dt in dts:
        nm = f"nonuni_split{dt}"
        d = simulate(nm, b, lb(b), p0, (1, 1), 2.0, method="split", dt=dt, eps=eps, w=w, cache=cache, R_extra=8.0,
                     nobs_per=80)
        c = conservation(nm, d)
        c["dt"] = float(d["dt_eff"])
        res["conservation"].append(c)
        nm = f"uni_split{dt}"
        d = simulate(nm, b, lb(b), p0, (1, 1), 2.0, method="split", dt=dt, cache=cache, nobs_per=80)
        c = conservation(nm, d)
        c["dt"] = float(d["dt_eff"])
        res["conservation"].append(c)
    for c in res["conservation"]:
        print(f"  {c['case']:28s} <Sigma.pi>_0 = {c['Sdotpi_0']:.6f}  max dev {c['Sdotpi_maxdev']:.2e}  "
              f"<beta(Sigma x pi)_z> max dev {c['Sxpi_maxdev']:.2e}  trend {c['Sdotpi_trend']:+.1e}/time  edge {c['edge_max']:.0e}")
    sp = [c for c in res["conservation"] if c["case"].startswith("nonuni_split")]
    if len(sp) >= 2:
        dts_ = np.array([c["dt"] for c in sp])
        devs = np.array([c["Sdotpi_maxdev"] for c in sp])
        slope = np.polyfit(np.log(dts_), np.log(devs), 1)[0]
        res["nonuni_split_order"] = float(slope)
        print(f"  split-step <Sigma.pi> deviation ~ dt^{slope:.3f} (non-uniform B)")
    res["runtime_total"] = time.time() - t_all
    save_json(res, "sa4_moving_fast.json" if args.fast else "sa4_moving.json")


if __name__ == "__main__":
    main()
