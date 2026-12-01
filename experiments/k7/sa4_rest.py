"""K7.sa4 measurement 1: spin precession of a positive-energy Dirac packet at rest (spin along x) in a
uniform B, and the orbital (cyclotron) tick of a slowly moving packet, compared with the exact
Landau-level (LL) model (sa4_landau.py). Conventions: sa4_core.py (q = -1, B = b z, symmetric gauge).

Cases
    rest_b{b}_s{s}: centred Gaussian, |psi|^2 std sigma = s * l_B (l_B = 1/sqrt(b)), upper spinor (1, 1)/sqrt2,
                    projected on positive energy with the field; s = 0.5, 1, 2; b = 0.01, 0.02, 0.05.
    orbit_b{b}:     spin-down (0, 1) packet, sigma = l_B, kinetic momentum p_k = 0.005 along x, placed at
                    (0, -p_k/b) so the guiding centre is at the origin (LL: coherent state alpha = p_k/sqrt(2b)).
Propagator: Chebyshev (exact to ~1e-13); split-step convergence is in sa4_convergence.py.
Frequencies: least-squares slope of the unwrapped phase of Sigma_+ = <Sigma_x> + i<Sigma_y> (or pi_+);
    error bar = max(regression s.e., spread of the slopes on the two half windows). The same fit is applied to
    the exact LL series over the same samples, so the fit's own bias cancels in the comparison.
Usage
    .venv/bin/python experiments/k7/sa4_rest.py            # all cases (about 6 min; cases are cached)
    .venv/bin/python experiments/k7/sa4_rest.py --b 0.05   # one field only
    .venv/bin/python experiments/k7/sa4_rest.py --fast     # sigma = l_B only, 1 period, no cache (about 1 min)
"""
import argparse
import time

import numpy as np

from sa4_core import CKPT, Field, grid_for, lb, matrix_pencil, phase_slope, positive_packet, run, save_json
from sa4_landau import LLModel

P_KICK = 0.005


def periods(b, fast):
    if fast:
        return 1.0
    return {0.05: 6.0, 0.02: 4.0, 0.01: 2.5}[b]


def run_case(name, b, sigma, chi, p0=(0.0, 0.0), r0=(0.0, 0.0), n_per=2.0, cache=True, nobs_per=40):
    f_npz = CKPT / f"sa4_rest_{name}.npz"
    if cache and f_npz.exists():
        d = np.load(f_npz)          # numeric arrays only (written by this script)
        return {k: d[k] for k in d.files}
    Tc = 2 * np.pi / b
    R_orb = abs(p0[0]) / b
    g = grid_for(b, sigma, R_orb=R_orb)
    fld = Field(g, b)
    t0 = time.time()
    psi, info = positive_packet(fld, sigma, r0=r0, p0=p0, chi=chi)
    print(f"  [{name}] {g}, R = {fld.R:.2f}, kept {info['kept']:.6f}, neg weight {info['neg_weight']:.1e} "
          f"(free projector would leave {info['neg_weight_free_proj']:.2e})", flush=True)
    dt_obs = Tc / nobs_per
    psi_end, s = run(fld, psi, n_per * Tc, dt_obs, method="cheb", energy_every=nobs_per)
    neg_end = float(np.sum(np.abs(fld.project(psi_end, -1)) ** 2) * g.dA)
    out = {k: v for k, v in s.items()}
    out.update(dict(b=b, sigma=sigma, N=g.N, L=g.L, kept=info["kept"], neg0=info["neg_weight"],
                    neg_free=info["neg_weight_free_proj"], neg_end=neg_end, runtime=time.time() - t0))
    if cache:
        np.savez(f_npz, **out)
    print(f"  [{name}] done in {time.time() - t0:.1f} s; neg weight at end {neg_end:.1e}", flush=True)
    return out


def summarize_rest(name, d, b, s_rel):
    t = d["t"]
    Sp = d["S_up"] + d["S_lo"]
    bSp = d["S_up"] - d["S_lo"]
    ll = LLModel(b, 0.0, nmax=70)
    rho, tail = ll.density_rest(s_rel * lb(b), (1, 1))
    L = ll.series(rho, t, keys=("S_up", "S_lo", "Sz", "bSz", "E"))
    LSp, LbSp = L["S_up"] + L["S_lo"], L["S_up"] - L["S_lo"]
    w_sim, e_sim, _, _ = phase_slope(t, Sp)
    w_bsim, e_bsim, _, _ = phase_slope(t, bSp)
    w_ll, e_ll, _, _ = phase_slope(t, LSp)
    E1 = np.sqrt(1 + 2 * b)
    freqs = ll.frequencies(rho, "S_up", top=6)
    wbar = sum(abs(a) * w for w, a in freqs) / sum(abs(a) for w, a in freqs)
    pen_w, pen_c, pen_d, _ = matrix_pencil(t, Sp, n_max=8, rcond=1e-11)
    res = dict(
        case=name, b=b, sigma_over_lB=s_rel, N=int(d["N"]), L=float(d["L"]),
        omega_s_sim=w_sim, err_sim=e_sim, omega_bS_sim=w_bsim, err_bS_sim=e_bsim,
        omega_s_LL_samefit=w_ll, omega_LLL_exact=E1 - 1, omega_mean_LL=wbar,
        g_c_sim=2 * w_sim / b, g_c_LL_samefit=2 * w_ll / b, g_c_LLL=2 * (E1 - 1) / b,
        LL_lines=[(float(w), float(abs(a))) for w, a in freqs],
        pencil_sim=[(float(w), float(abs(c)), float(dd)) for w, c, dd in zip(pen_w, pen_c, pen_d)],
        max_dev_Sigma=float(np.abs(Sp - LSp).max()), max_dev_bSigma=float(np.abs(bSp - LbSp).max()),
        max_dev_Sz=float(np.abs(d["Sz"] - L["Sz"].real).max()), max_dev_bSz=float(np.abs(d["bSz"] - L["bSz"].real).max()),
        Sigma_amp0=float(abs(Sp[0])), max_Slo=float(np.abs(d["S_lo"]).max()), max_Sigma_minus_bSigma=float(np.abs(Sp - bSp).max()),
        norm_drift=float(np.abs(d["norm"] - 1).max()), edge_max=float(np.max(d["edge"])),
        neg0=float(d["neg0"]), neg_end=float(d["neg_end"]), neg_free=float(d["neg_free"]),
        E_sim=float(np.nanmean(d["E"])), E_LL=float(L["E"][0].real), LL_tail=tail, runtime=float(d["runtime"]),
    )
    print(f"  {name}: omega_s = {w_sim:.9f} +- {e_sim:.1e} (LL same fit {w_ll:.9f}; LLL exact {E1 - 1:.9f}; "
          f"LL mean line {wbar:.9f});  g_c = 2w/b = {2 * w_sim / b:.6f};  max|Sigma_sim - Sigma_LL| = {res['max_dev_Sigma']:.1e}")
    return res


def summarize_orbit(name, d, b):
    t = d["t"]
    pip = d["pi"]
    ll = LLModel(b, 0.0, nmax=40)
    rho, tail = ll.density_coherent(P_KICK, (0, 1))
    L = ll.series(rho, t, keys=("pi", "S_up", "S_lo"))
    w_sim, e_sim, _, _ = phase_slope(t, pip)
    w_ll, e_ll, _, _ = phase_slope(t, L["pi"])
    pen_w, pen_c, pen_d, _ = matrix_pencil(t, pip, n_max=4, rcond=1e-11)
    pl_w, pl_c, pl_d, _ = matrix_pencil(t, L["pi"], n_max=4, rcond=1e-11)
    E1 = np.sqrt(1 + 2 * b)
    res = dict(case=name, b=b, omega_orbit_sim=w_sim, err_sim=e_sim, omega_orbit_LL_samefit=w_ll,
               omega_LLL_exact=E1 - 1, pencil_sim=[(float(w), float(abs(c)), float(dd)) for w, c, dd in zip(pen_w, pen_c, pen_d)],
               pencil_LL=[(float(w), float(abs(c)), float(dd)) for w, c, dd in zip(pl_w, pl_c, pl_d)],
               LL_lines=[(float(w), float(abs(a))) for w, a in ll.frequencies(rho, "pi", top=4)],
               max_dev_pi=float(np.abs(pip - L["pi"]).max()), pi_amp=float(np.abs(pip).mean()),
               norm_drift=float(np.abs(d["norm"] - 1).max()), edge_max=float(np.max(d["edge"])),
               neg0=float(d["neg0"]), neg_end=float(d["neg_end"]), runtime=float(d["runtime"]))
    print(f"  {name}: omega_orbit = {w_sim:.9f} +- {e_sim:.1e} (LL same fit {w_ll:.9f}; E1-E0 = {E1 - 1:.9f}); "
          f"pencil top line {pen_w[0]:.9f}; max|pi_sim - pi_LL| = {res['max_dev_pi']:.1e}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fast", action="store_true")
    ap.add_argument("--b", type=float, nargs="*", default=[0.05, 0.02, 0.01])
    args = ap.parse_args()
    s_list = [1.0] if args.fast else [0.5, 1.0, 2.0]
    cache = not args.fast
    results = dict(rest=[], orbit=[], ratio=[])
    t_all = time.time()
    for b in args.b:
        n_per = periods(b, args.fast)
        by_s = {}
        for s_rel in s_list:
            name = f"rest_b{b}_s{s_rel}"
            d = run_case(name, b, s_rel * lb(b), (1, 1), n_per=n_per, cache=cache)
            r = summarize_rest(name, d, b, s_rel)
            results["rest"].append(r)
            by_s[s_rel] = r
        name = f"orbit_b{b}"
        d = run_case(name, b, lb(b), (0, 1), p0=(P_KICK, 0.0), r0=(0.0, -P_KICK / b), n_per=n_per, cache=cache)
        ro = summarize_orbit(name, d, b)
        results["orbit"].append(ro)
        rs = by_s[1.0]
        # spin: phase slope of the single-line LLL signal; orbit: top pencil line (separates the 1e-6 n=1->2 line)
        ratio = rs["omega_s_sim"] / ro["pencil_sim"][0][0]
        # error bar of the orbit line: max(sim vs LL with the same pencil, pencil bias on the exact LL data)
        w_pen_ll, w_exact = ro["pencil_LL"][0][0], ro["LL_lines"][0][0]
        e_orb = max(abs(ro["pencil_sim"][0][0] - w_pen_ll), abs(w_pen_ll - w_exact)) / w_exact
        err = ratio * np.hypot(rs["err_sim"] / rs["omega_s_sim"], e_orb)
        results["ratio"].append(dict(b=b, omega_s=rs["omega_s_sim"], omega_orbit_pencil=ro["pencil_sim"][0][0],
                                     omega_orbit_slope=ro["omega_orbit_sim"], ratio=ratio, err=err,
                                     g_dyn=2 * ratio, g_c=rs["g_c_sim"]))
        print(f"  b = {b}: omega_s / omega_orbit = {ratio:.10f} +- {err:.1e}  ->  g = 2 w_s / w_orbit = {2 * ratio:.8f};"
              f"  g_c = 2 w_s/(eB/m) = {rs['g_c_sim']:.6f}")
    results["runtime_total"] = time.time() - t_all
    save_json(results, "sa4_rest_fast.json" if args.fast else f"sa4_rest_{'_'.join(str(b) for b in args.b)}.json")


if __name__ == "__main__":
    main()
