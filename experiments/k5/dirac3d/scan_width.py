"""K5.sa3 task 6: mu_z/mu_B, J_z, g_hydro, velocity-field ratio and the bound mu_z <= (1/2)<r_perp> vs packet width.

Dense scan with the semi-analytic radial route (radial.py), cross-checked against the k-space formulas
(dcore.kspace_predictions) and the 3D FFT points of packet_3d.py (read from packet_3d_results.json;
run packet_3d.py first). Also the massless (sigma -> 0) asymptote, done exactly with the Dawson function.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k5/dirac3d/scan_width.py
Writes experiments/k5/dirac3d/scan_width_results.json and figures/k5/dirac_mu_vs_width.png.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import dawsn

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from common import SERIES, save, style  # noqa: E402
from dcore import kspace_predictions  # noqa: E402
from radial import radial_fields, radial_observables  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def massless_limit():
    """sigma = 1, m = 0: f ~ int k^2 e^{-k^2} j0(kr) dk (Gaussian), g ~ int k^2 e^{-k^2} j1(kr) dk (Dawson form).
    Returns mu/sigma, <r_perp>/sigma, bound ratio, <Sz>, <bSz> (exact quadrature on [0, inf))."""
    a = 1.0

    def F0(r):
        return np.sqrt(np.pi) / (4 * a**1.5) * np.exp(-r**2 / (4 * a))

    def G(r):
        u = r / (2 * np.sqrt(a))
        if r < 1e-3:                                   # series: G ~ r * int k^4 e^{-ak^2}/3 dk
            return r * (3 * np.sqrt(np.pi) / (8 * a**2.5)) / 3.0
        D = dawsn(u)
        return D / (np.sqrt(a) * r**2) - (1 - 2 * u * D) / (2 * a * r)

    def I(h):
        v1 = quad(h, 0, 20, limit=400, epsabs=0, epsrel=1e-12)[0]
        v2 = quad(h, 20, np.inf, limit=400, epsabs=0, epsrel=1e-12)[0]
        return v1 + v2

    nf = I(lambda r: r**2 * F0(r)**2)
    ng = I(lambda r: r**2 * G(r)**2)
    norm = nf + ng                                     # common factor 4 pi c^2 / 2 drops out
    mu = (2.0 / 3.0) * I(lambda r: r**3 * F0(r) * G(r)) / norm      # (8pi/3) int f g r^3 / (4pi int rho r^2)
    rmean = I(lambda r: r**3 * (F0(r)**2 + G(r)**2)) / norm
    rperp = np.pi / 4 * rmean
    return dict(mu_over_sigma=mu, mu_pred=(2 / 3) * np.sqrt(2 / np.pi), r_perp_over_sigma=rperp,
                bound_ratio=mu / (0.5 * rperp), Sz=(nf - ng / 3) / norm, bSz=(nf + ng / 3) / norm,
                g_hydro_limit=16 / (3 * np.pi))


def main():
    t0 = time.time()
    sig = np.logspace(np.log10(0.05), np.log10(30.0), 36)
    rows = []
    for s in sig:
        o, p = radial_observables(radial_fields(s))
        kp = kspace_predictions(s)
        i1 = np.searchsorted(p["r"], s)
        m = (p["r"] > 0.3 * s) & (p["r"] < 2 * s)
        rows.append(dict(sigma=float(s), **{k: float(v) for k, v in o.items()},
                         mu_over_muB=2 * o["mu"], g_hydro_H=2 * o["H"] * o["mu"] / o["Jz"], g_m=2 * o["mu"] / o["Jz"],
                         bound_ratio=o["mu"] / (0.5 * o["r_perp"]),
                         vratio_at_sigma=float(p["ratio"][i1]), vratio_min=float(p["ratio"][m].min()),
                         vratio_max=float(p["ratio"][m].max()),
                         err_mu_kspace=float(o["mu"] - kp["mu"]), err_H_kspace=float(o["H"] - kp["H"])))
    print(f"radial scan done [{time.time() - t0:.1f} s]; max |mu - k-space| = "
          f"{max(abs(r['err_mu_kspace']) for r in rows):.1e}, max |J_z - 1/2| = {max(abs(r['Jz'] - 0.5) for r in rows):.1e}, "
          f"max |norm - 1| = {max(abs(r['norm'] - 1) for r in rows):.1e}")
    # convergence of the radial route at three widths
    conv = []
    for s in (0.05, 1.0, 30.0):
        a = radial_observables(radial_fields(s))[0]
        b = radial_observables(radial_fields(s, nk=4800, nr=4000, rmax=(40.0 if s < 1 else 15 * s)))[0]
        conv.append(dict(sigma=s, d_mu=b["mu"] - a["mu"], d_r_perp=b["r_perp"] - a["r_perp"], d_Jz=b["Jz"] - a["Jz"]))
        print(f"  radial convergence sigma={s}: d_mu={conv[-1]['d_mu']:.1e} d_r_perp={conv[-1]['d_r_perp']:.1e} "
              f"d_Jz={conv[-1]['d_Jz']:.1e}")
    # where does the moment use the largest fraction of the bound?
    from scipy.optimize import minimize_scalar

    def neg_frac(ls):
        o = radial_observables(radial_fields(10**ls))[0]
        return -o["mu"] / (0.5 * o["r_perp"])
    opt = minimize_scalar(neg_frac, bounds=(np.log10(0.1), np.log10(0.6)), method="bounded",
                          options=dict(xatol=1e-4))
    peak = dict(sigma=float(10**opt.x), bound_ratio=float(-opt.fun))
    print(f"bound fraction peaks at sigma = {peak['sigma']:.4f}: mu/(r_perp/2) = {peak['bound_ratio']:.5f}")
    ml = massless_limit()
    print("massless limit:", {k: round(v, 6) for k, v in ml.items()})
    # small-sigma behaviour of g_hydro from the k-space formulas alone
    g_small = {s: 2 * kspace_predictions(s)["H"] * kspace_predictions(s)["mu"] / 0.5 for s in (1e-1, 1e-2, 1e-3)}
    print("g_hydro (k-space) at sigma = 0.1, 0.01, 0.001:", {k: round(v, 5) for k, v in g_small.items()},
          " limit 16/(3 pi) =", round(16 / (3 * np.pi), 5))

    # table
    print(f"\n{'sigma':>7} {'mu/muB':>9} {'J_z':>9} {'<Sz>':>8} {'<bSz>':>8} {'<H>':>8} {'g_H':>7} {'g_m':>7} "
          f"{'v_q/v_E@σ':>9} {'[min,max]':>15} {'<r_p>':>9} {'mu/(r_p/2)':>10}")
    for r in rows[::3] + [rows[-1]]:
        print(f"{r['sigma']:7.3f} {r['mu_over_muB']:9.5f} {r['Jz']:9.6f} {r['Sz']:8.5f} {r['bSz']:8.5f} {r['H']:8.4f} "
              f"{r['g_hydro_H']:7.4f} {r['g_m']:7.4f} {r['vratio_at_sigma']:9.4f} "
              f"[{r['vratio_min']:.3f},{r['vratio_max']:.3f}] {r['r_perp']:9.4f} {r['bound_ratio']:10.5f}")
    print(f"max bound ratio over scan: {max(r['bound_ratio'] for r in rows):.5f} at sigma = "
          f"{max(rows, key=lambda q: q['bound_ratio'])['sigma']:.3f}")

    # 3D points
    p3 = json.load(open(HERE / "packet_3d_results.json"))
    best = {}
    for r in p3:
        s = r["sigma"]
        if s not in best or (r["dx"], -r["L"]) < (best[s]["dx"], -best[s]["L"]):
            best[s] = r
    best = [best[s] for s in sorted(best)]

    json.dump(dict(rows=rows, convergence=conv, massless=ml, g_small=g_small, bound_peak=peak,
                   points3d=[{k: b[k] for k in ("sigma", "N", "L", "mu_over_muB", "Jz", "J_belinf", "g_hydro_H", "g_m",
                                                "bound_ratio", "ratio3d_mean", "mu_huang_inter", "mu_huang_intra")}
                             for b in best]),
              open(HERE / "scan_width_results.json", "w"), indent=1)

    # figure
    style()
    S = np.array([r["sigma"] for r in rows])
    col = lambda k: np.array([r[k] for r in rows])   # noqa: E731
    s3 = np.array([b["sigma"] for b in best])
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axs[0, 0]
    ax.plot(S, col("mu_over_muB"), color=SERIES[0], label="μ_z / μ_B  = ½∫(r×j)_z / μ_B")
    ax.plot(S, 2 * col("Jz"), color=SERIES[2], label="J_z / (ħ/2)  (Belinfante ∫(r×P)_z)")
    ax.plot(S, col("bSz"), color=SERIES[1], ls="--", label=r"$\langle\beta\Sigma_z\rangle$ (= 2μ_spin/μ_B)")
    ax.plot(S, col("Sz"), color=SERIES[3], ls=":", lw=2, label=r"$\langle\Sigma_z\rangle$")
    ax.plot(s3, [b["mu_over_muB"] for b in best], "o", color=SERIES[0], ms=5, mfc="none", label="3D FFT grid")
    ax.plot(s3, [2 * b["J_belinf"] for b in best], "s", color=SERIES[2], ms=5, mfc="none")
    ax.set_xscale("log")
    ax.set_xlabel("packet width σ  [ħ/mc]")
    ax.set_ylabel("value in Dirac units")
    ax.set_title("Moment and spin of a positive-energy spin-up packet")
    ax.legend(loc="lower right", fontsize=7)

    ax = axs[0, 1]
    ax.plot(S, col("g_hydro_H"), color=SERIES[0], label="g_hydro = 2⟨H⟩μ/(eJ)  (M = E/c²)")
    ax.plot(S, col("g_m"), color=SERIES[1], label="2mμ/(eJ)  (M = m)")
    ax.plot(S, col("vratio_at_sigma"), color=SERIES[2], ls="--", label="(j_φ/ρ)/(P_φc²/ε) at r = σ, z = 0")
    ax.fill_between(S, col("vratio_min"), col("vratio_max"), color=SERIES[2], alpha=0.15, lw=0,
                    label="same ratio, range over 0.3σ < r < 2σ")
    ax.plot(s3, [b["g_hydro_H"] for b in best], "o", color=SERIES[0], ms=5, mfc="none", label="3D FFT grid")
    ax.plot(s3, [b["ratio3d_mean"] for b in best], "s", color=SERIES[2], ms=5, mfc="none")
    ax.axhline(16 / (3 * np.pi), color="#999999", lw=0.8, ls=":")
    ax.text(2.5, 16 / (3 * np.pi) + 0.03, "16/(3π) ≈ 1.698: σ→0 limit of g_hydro", fontsize=7, color="#666666")
    ax.set_xscale("log")
    ax.set_ylim(0, 2.25)
    ax.set_xlabel("packet width σ  [ħ/mc]")
    ax.set_ylabel("charge circulation / energy circulation")
    ax.set_title("g from the densities: charge vs energy flow")
    ax.legend(loc="lower right", fontsize=7)

    ax = axs[1, 0]
    ax.plot(S, col("bound_ratio"), color=SERIES[0], label="μ_z / (½ e c ⟨r_⊥⟩)")
    ax.plot(s3, [b["bound_ratio"] for b in best], "o", color=SERIES[0], ms=5, mfc="none", label="3D FFT grid")
    ax.axhline(1.0, color=SERIES[7], lw=1.0, label="bound (|j| ≤ cρ)")
    ax.axhline(ml["bound_ratio"], color="#999999", lw=0.8, ls=":")
    ax.text(0.055, ml["bound_ratio"] * 0.8, f"massless (σ→0) limit {ml['bound_ratio']:.4f}", fontsize=7, color="#666666")
    ax.plot(S, 0.5 / (0.5 * np.sqrt(np.pi / 2) * S), color="#999999", lw=0.8, ls="--",
            label="wide-packet estimate μ_B/(½·σ√(π/2))")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(0.02, 2)
    ax.set_xlabel("packet width σ  [ħ/mc]")
    ax.set_ylabel("fraction of the bound used")
    ax.set_title("How close the moment comes to μ ≤ ½ e c ⟨r_⊥⟩")
    ax.legend(loc="lower left", fontsize=7)

    ax = axs[1, 1]
    ax.plot(S, 2 * col("mu_spin"), color=SERIES[1], label="spin part ½∇×(ψ†βΣψ)")
    ax.plot(S, 2 * col("mu_conv"), color=SERIES[0], label="convection part Re(ψ†βpψ)/m")
    ax.plot(S, 2 * col("mu_pol"), color=SERIES[4], label="polarisation part ½∂_t(ψ†(−iβα)ψ)")
    ax.plot(S, col("mu_over_muB"), color=INK_LINE, lw=2.2, label="total")
    ax.plot(s3, [2 * b["mu_huang_inter"] for b in best], "D", color=SERIES[6], ms=5, mfc="none",
            label="interband (ZB-operator) part, 3D")
    ax.plot(s3, [2 * b["mu_huang_intra"] for b in best], "v", color=SERIES[5], ms=5, mfc="none",
            label="intraband part, 3D")
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("packet width σ  [ħ/mc]")
    ax.set_ylabel("contribution to μ_z / μ_B")
    ax.set_title("Where the moment comes from (Gordon split)")
    ax.legend(loc="center right", fontsize=7)
    fig.tight_layout()
    save(fig, "k5/dirac_mu_vs_width.png")
    print(f"done [{time.time() - t0:.1f} s]")


INK_LINE = "#191919"

if __name__ == "__main__":
    main()
