"""K7.sa4 measurement 3: Dirac-Pauli electron (anomaly a, g = 2(1 + a)) in a uniform B, p_z = 0.

Pauli term in a pure magnetic field: H_P = -mu' beta Sigma.B, mu' = a q/(2m)  (q = -1: H_P = +(a b/2) beta Sigma_z).
Exact statements (sa4_algebra.py): [H_D, beta Sigma_z] = 0 in 2D, so exp(-iHt) = exp(-iH_D t) exp(-i (ab/2) bSz t) and the
pair (<Sigma.pi>, <beta(Sigma x pi)_z>) rotates rigidly: Theta = atan2(-<beta(Sigma x pi)_z>, <Sigma.pi>) = Theta_0 + a b t.
BMT (Bargmann, Michel, Telegdi, PRL 2, 435 (1959)): spin minus momentum precession omega_a = a eB/m for v perpendicular
to B, independent of gamma.
Measured here: slope of Theta(t) (helicity angle), phase slopes of <Sigma_+>, <beta Sigma_+>, the upper-spinor spin S_up
and <pi_+>; all compared with the exact LL model at the same a.
Parts
  scan: b = 0.05, sigma = l_B, p0 = 0.3, longitudinal spin, a = -0.5, 0.02, 0.05, 0.1, 0.2 (+ gamma check at a = 0.1,
        p0 = 0.1 and 0.5; + rest packet a = -0.5; + split-step dt = 0.05 at a = 0.1)
  fig:  b = 0.02, sigma = l_B, p0 = 0.2, longitudinal spin, a = 0, -0.5, 0.05, 6 cyclotron periods (the ticks figure)
Usage: .venv/bin/python experiments/k7/sa4_pauli.py --part scan   (about 3 min)
       .venv/bin/python experiments/k7/sa4_pauli.py --part fig    (about 2 min)
       .venv/bin/python experiments/k7/sa4_pauli.py --fast        (a = -0.5 and 0.1 at b = 0.05, 2 periods; < 1 min)
"""
import argparse
import time

import numpy as np

from sa4_core import CKPT, Field, grid_for, lb, phase_slope, positive_packet, run, save_json
from sa4_landau import LLModel

KEYS_LL = ("S_up", "S_lo", "pi", "Sdotpi", "Sxpi", "E")


def simulate(name, b, sigma, p0, a, n_per, method="cheb", dt=0.05, cache=True, nobs_per=40):
    f_npz = CKPT / f"sa4_pauli_{name}.npz"
    if cache and f_npz.exists():
        d = np.load(f_npz)          # numeric arrays only (written by this script)
        return {k: d[k] for k in d.files}
    Tc = 2 * np.pi / b
    R_orb = p0 / b
    g = grid_for(b, sigma, R_orb=R_orb)
    fld = Field(g, b, a=a)
    t0 = time.time()
    psi, info = positive_packet(fld, sigma, r0=(0.0, -R_orb), p0=(p0, 0.0), chi=(1, 1))
    psi_end, s = run(fld, psi, n_per * Tc, Tc / nobs_per, method=method, dt=dt, energy_every=nobs_per, verbose=False)
    out = dict(s)
    out.update(dict(b=b, a=a, sigma=sigma, p0=p0, N=g.N, L=g.L, kept=info["kept"], neg0=info["neg_weight"],
                    runtime=time.time() - t0))
    if cache:
        np.savez(f_npz, **out)
    print(f"  [{name}] {g} {method} done in {time.time() - t0:.1f} s (neg weight {info['neg_weight']:.1e}, "
          f"edge {np.max(s['edge']):.0e})", flush=True)
    return out


def analyse(name, d, b, p0, a):
    t = d["t"]
    ll = LLModel(b, a, nmax=int(3 * p0**2 / (2 * b) + 60))
    rho, tail = ll.density_coherent(p0, (1, 1))
    L = ll.series(rho, t, keys=KEYS_LL)
    Sp, bSp, Sup = d["S_up"] + d["S_lo"], d["S_up"] - d["S_lo"], d["S_up"]
    w_S, e_S, ph_S, _ = phase_slope(t, Sp)
    w_bS, e_bS, _, _ = phase_slope(t, bSp)
    w_up, e_up, _, _ = phase_slope(t, Sup)
    res = dict(case=name, b=b, p0=p0, a=a, g=2 * (1 + a), omega_a_BMT=a * b,
               dev_vs_LL=dict(Sigma=float(np.abs(Sp - (L["S_up"] + L["S_lo"])).max()),
                              pi=float(np.abs(d["pi"] - L["pi"]).max()),
                              Sdotpi=float(np.abs(d["Sdotpi"] - L["Sdotpi"].real).max()),
                              Sxpi=float(np.abs(d["Sxpi"] - L["Sxpi"].real).max())),
               omega_Sigma=w_S, err_Sigma=e_S, omega_bSigma=w_bS, err_bSigma=e_bS, omega_Sup=w_up, err_Sup=e_up,
               E=float(np.nanmean(d["E"])), runtime=float(d["runtime"]), N=int(d["N"]), L=float(d["L"]))
    if p0 > 0:
        th = np.unwrap(np.arctan2(-np.real(d["Sxpi"]), np.real(d["Sdotpi"])))
        cf = np.polyfit(t, th, 1)
        res["omega_Theta"] = float(cf[0])
        res["Theta_resid_max"] = float(np.abs(th - np.polyval(cf, t)).max())
        res["helicity_radius_dev"] = float(np.ptp(np.hypot(np.real(d["Sxpi"]), np.real(d["Sdotpi"]))))
        w_o, e_o, _, _ = phase_slope(t, d["pi"])
        res.update(omega_pi=w_o, err_pi=e_o,
                   drift_Sigma=w_S - w_o, drift_bSigma=w_bS - w_o, drift_Sup=w_up - w_o,
                   spin_turns_per_orbit=w_S / w_o, spin_turns_per_orbit_err=abs(w_S / w_o) * np.hypot(e_S / w_S, e_o / w_o),
                   gamma_orb=b / w_o, pred_turns_per_orbit_BMT=1 + a * b / w_o)
        # BMT with the orbit's own gamma (omega_orbit = eB/(gamma m)): spin/orbit = 1 + a gamma; the remaining
        # difference is the a-independent O(b) Zeeman term measured at a = 0 (sa4_moving.py)
        print(f"  {name}: Theta slope = {cf[0]:.10f} vs a b = {a * b:.10f} (rel {cf[0] / (a * b) - 1 if a else cf[0]:+.1e});"
              f" Sigma-pi drift {w_S - w_o:+.6f}, S_up-pi {w_up - w_o:+.6f}; spin/orbit = {w_S / w_o:.5f} "
              f"(BMT 1 + a gamma_orb = {res['pred_turns_per_orbit_BMT']:.5f}, gamma_orb = {res['gamma_orb']:.5f}); max dev vs LL {max(res['dev_vs_LL'].values()):.1e}", flush=True)
    else:
        print(f"  {name}: rest, omega_s = {w_S:.9f}; exact E1 - E0 + a b = {np.sqrt(1 + 2 * b) - 1 + a * b:.9f};"
              f" ratio to E1 - E0: {w_S / (np.sqrt(1 + 2 * b) - 1):.6f}; max dev vs LL {max(res['dev_vs_LL'].values()):.1e}",
              flush=True)
        res["omega_s_exact"] = float(np.sqrt(1 + 2 * b) - 1 + a * b)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["scan", "fig"], default="scan")
    ap.add_argument("--fast", action="store_true")
    args = ap.parse_args()
    t_all = time.time()
    out = dict(cases=[])
    if args.fast:
        plan = [("fast_a-0.5", 0.05, 0.3, -0.5, 2.0, "cheb"), ("fast_a0.1", 0.05, 0.3, 0.1, 2.0, "cheb")]
    elif args.part == "scan":
        plan = [(f"b0.05_p0.3_a{a}", 0.05, 0.3, a, 6.0, "cheb") for a in (-0.5, 0.02, 0.05, 0.1, 0.2)]
        plan += [("b0.05_p0.1_a0.1", 0.05, 0.1, 0.1, 6.0, "cheb"), ("b0.05_p0.5_a0.1", 0.05, 0.5, 0.1, 6.0, "cheb"),
                 ("b0.05_rest_a-0.5", 0.05, 0.0, -0.5, 4.0, "cheb"), ("b0.05_p0.3_a0.1_split0.05", 0.05, 0.3, 0.1, 6.0, "split")]
    else:
        plan = [(f"b0.02_p0.2_a{a}", 0.02, 0.2, a, 6.0, "cheb") for a in (0.0, -0.5, 0.05)]
    for name, b, p0, a, n_per, method in plan:
        d = simulate(name, b, lb(b), p0, a, n_per, method=method, cache=not args.fast)
        out["cases"].append(analyse(name, d, b, p0, a))
    out["runtime_total"] = time.time() - t_all
    tag = "fast" if args.fast else args.part
    save_json(out, f"sa4_pauli_{tag}.json")


if __name__ == "__main__":
    main()
