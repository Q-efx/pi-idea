"""K5.sa3 tasks 1-5: positive-energy spin-up Dirac packet at rest on a 3D FFT grid, with convergence.

For each (sigma, N, L): norm, <H>, J_z, <Sigma_z>, <beta Sigma_z>, mu_z = 1/2 int (r x j)_z and its Gordon split,
Belinfante momentum P (two forms), int P, int (r x P)_z, g_hydro, the z=0-plane velocity-field ratio
(j_phi/rho)/(P_phi/eps), and the Huang-type intraband/interband split of <r x alpha>_z.
Everything is compared with the semi-analytic radial route (radial.py) and the k-space formulas.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k5/dirac3d/packet_3d.py
Writes experiments/k5/dirac3d/packet_3d_results.json.  Units hbar = m = c = e = 1, mu_B = 1/2.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from dcore import Grid3D, densities, kspace_predictions, make_state  # noqa: E402
from radial import radial_fields, radial_observables  # noqa: E402

# (sigma, N, L): convergence ladders in N at fixed L, plus one larger box per sigma
CASES = [
    (0.2, 48, 12), (0.2, 64, 12), (0.2, 96, 12), (0.2, 96, 16),
    (0.5, 48, 16), (0.5, 64, 16), (0.5, 96, 16), (0.5, 96, 24),
    (1.0, 48, 20), (1.0, 64, 20), (1.0, 96, 20), (1.0, 96, 30),
    (3.0, 48, 42), (3.0, 64, 42), (3.0, 64, 60),
    (10.0, 32, 140), (10.0, 48, 140), (10.0, 64, 140), (10.0, 64, 200),
    (20.0, 48, 280), (20.0, 64, 280), (20.0, 64, 400),
]


def plane_ratio(pl, prof, sigma):
    """Velocity-field ratio in the z=0 plane, 3D grid vs radial profile, for 0.3 sigma < r_perp < 2 sigma
    (and r_perp > 0.1 so the ratio is not 0/0)."""
    rp = pl["r_perp"]
    m = (rp > max(0.3 * sigma, 0.1)) & (rp < 2.0 * sigma)
    r3 = (pl["j_phi"][m] / pl["rho"][m]) / (pl["P_phi"][m] / pl["eps"][m])
    rr = np.interp(rp[m], prof["r"], prof["ratio"])
    return dict(ratio3d_mean=float(r3.mean()), ratio3d_min=float(r3.min()), ratio3d_max=float(r3.max()),
                ratio_maxdev_vs_radial=float(np.abs(r3 - rr).max()),
                j_rad_max_over_j_phi_max=float(np.nanmax(np.abs(pl["j_rad"][m])) / np.nanmax(np.abs(pl["j_phi"][m]))),
                j_z_plane_max_over_j_phi_max=float(np.abs(pl["j_z"][m]).max() / np.nanmax(np.abs(pl["j_phi"][m]))))


def main():
    rows = []
    radial_cache = {}
    print(f"{'sigma':>5} {'N':>4} {'L':>5} | {'mu/muB':>12} {'err_k':>9} | {'J_z':>12} {'J_Bel':>12} | "
          f"{'gordon':>8} {'belinf':>8} | {'ratio':>7} {'dev':>8} | t[s]")
    for sigma, N, L in CASES:
        t0 = time.time()
        if sigma not in radial_cache:
            radial_cache[sigma] = radial_observables(radial_fields(sigma))
        rad, prof = radial_cache[sigma]
        kp = kspace_predictions(sigma)
        g = Grid3D(N, L)
        pk, px = make_state(g, sigma)
        d = densities(g, pk, px, huang=True)
        pr = plane_ratio(d.pop("plane"), prof, sigma)
        row = dict(sigma=sigma, N=N, L=L, dx=g.dx, kmax_sigma=np.pi / g.dx * sigma)
        for k, v in d.items():
            if isinstance(v, complex) or np.iscomplexobj(v):
                row[k] = float(np.real(v))
                row[k + "_imag"] = float(np.imag(v))
            elif isinstance(v, list):
                row[k] = [float(x) for x in v]
            else:
                row[k] = float(v)
        row.update(pr)
        row["mu_over_muB"] = 2 * row["mu"]
        row["g_hydro_H"] = 2 * row["H"] * row["mu"] / row["J_belinf"]     # 2 M mu / (e J), M = <H>
        row["g_m"] = 2 * row["mu"] / row["J_belinf"]                      # M = m
        row["bound_ratio"] = row["mu"] / (0.5 * row["r_perp"])
        row["err_mu_vs_kspace"] = row["mu"] - kp["mu"]
        row["err_mu_vs_radial"] = row["mu"] - rad["mu"]
        row["err_Jz"] = row["Jz"] - 0.5
        row["err_Jbel"] = row["J_belinf"] - 0.5
        row["rad"] = {k: float(v) for k, v in rad.items()}
        row["t"] = time.time() - t0
        rows.append(row)
        print(f"{sigma:5.1f} {N:4d} {L:5.0f} | {row['mu_over_muB']:12.9f} {row['err_mu_vs_kspace']:9.1e} | "
              f"{row['Jz']:12.9f} {row['J_belinf']:12.9f} | {row['gordon_resid']:8.1e} {row['belinf_resid']:8.1e} | "
              f"{row['ratio3d_mean']:7.4f} {row['ratio_maxdev_vs_radial']:8.1e} | {row['t']:.1f}", flush=True)
        del g, pk, px, d
    with open(HERE / "packet_3d_results.json", "w") as fh:
        json.dump(rows, fh, indent=1)

    # summary at the finest grid per sigma
    print("\nFinest grid per sigma (smallest dx, then largest L):")
    hdr = ("sigma", "<H>", "<Sz>", "<bSz>", "Lz", "Jz", "mu/muB", "conv", "spin", "pol", "inter", "intra",
           "g_H", "g_m", "mu/(r_p/2)", "J_Bel", "J_enflux")
    print(" ".join(f"{h:>10}" for h in hdr))
    for sigma in sorted({c[0] for c in CASES}):
        rs = [r for r in rows if r["sigma"] == sigma]
        r = min(rs, key=lambda q: (round(q["dx"], 9), -q["L"]))
        vals = (sigma, r["H"], r["Sz"], r["bSz"], r["Lz"], r["Jz"], r["mu_over_muB"], 2 * r["mu_conv"],
                2 * r["mu_spin"], 2 * r["mu_pol"], 2 * r["mu_huang_inter"], 2 * r["mu_huang_intra"],
                r["g_hydro_H"], r["g_m"], r["bound_ratio"], r["J_belinf"], r["J_energyflux_can"])
        print(" ".join(f"{v:10.6f}" for v in vals))
        print(f"{'':>10} P_tot = {np.array(r['P_tot'])}, <alpha> = {np.array(r['alpha_mean'])}, "
              f"Im(inter) = {r['mu_huang_inter_imag']:.1e}, r_perp(3D) - r_perp(radial) = "
              f"{r['r_perp'] - r['rad']['r_perp']:.1e}, radial bound ratio = {r['rad']['mu'] / (0.5 * r['rad']['r_perp']):.6f}")


if __name__ == "__main__":
    main()
