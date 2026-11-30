"""K5.sa3 task 7: does the magnetic moment need the trembling (Zitterbewegung)?

States at rest, equal weights, same Gaussian phi(k) = exp(-k^2 sigma^2):
    pure : phi u(k,up)                                  (no ZB)
    (a)  : phi [u(k,up) + w(k,dn)]/sqrt2                (ZB: circle in the xy-plane)
    (b)  : phi [u(k,up) + w(k,up)]/sqrt2                (ZB: line along z)
w(k,s) = negative-energy spinor whose lower 2-spinor is chi_s (Sigma_z = +-1 at rest).
Exact free evolution in k-space (energy projectors). For each state and time:
<r>(t), <alpha>(t), mu_z = 1/2 <(r x alpha)_z>, the "centroid" moment 1/2 (<r> x <alpha>)_z,
<Sigma_z>, <beta Sigma_z>, J_z, and at t = 0 the Gordon split of mu_z.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k5/dirac3d/mixed.py
Writes experiments/k5/dirac3d/mixed_results.json and figures/k5/dirac_mixed_zb.png.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
from common import SERIES, save, style  # noqa: E402
from dcore import ALPHA, BSIGMA, SIGMA, Grid3D, bil, dens, densities, make_state  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

STATES = {
    "pure": [(1.0, "u_up")],
    "a": [(1 / np.sqrt(2), "u_up"), (1 / np.sqrt(2), "w_dn")],
    "b": [(1 / np.sqrt(2), "u_up"), (1 / np.sqrt(2), "w_up")],
}
LABEL = {"pure": "pure + energy, spin up (no ZB)",
         "a": "(a) +E up  &  −E down (circular ZB)",
         "b": "(b) +E up  &  −E up (linear ZB)"}


def light_obs(g, px):
    rho = dens(px).real
    j = np.array([bil(px, ALPHA[a], px).real for a in range(3)])
    r = [g.integ(R * rho) for R in g.R]
    al = [g.integ(c) for c in j]
    mu = 0.5 * g.integ(g.X * j[1] - g.Y * j[0])
    Lz = 0.0
    for a, (R, sgn) in ((0, (g.Y, -1.0)), (1, (g.X, 1.0))):
        Lz += sgn * g.integ(dens(px, R * g.deriv(px, a)).real)
    Sz = g.integ(bil(px, SIGMA[2], px).real)
    return dict(r=r, alpha=al, mu=mu, mu_centroid=0.5 * (r[0] * al[1] - r[1] * al[0]),
                Sz=Sz, bSz=g.integ(bil(px, BSIGMA[2], px).real), Jz=Lz + 0.5 * Sz, norm=g.integ(rho))


def run(sigma, N, L, nt=97, tmax=2 * np.pi):
    g = Grid3D(N, L)
    ts = np.linspace(0, tmax, nt)
    res = {}
    for name, mix in STATES.items():
        pk, px = make_state(g, sigma, mix)
        d0 = densities(g, pk, px)
        d0.pop("plane")
        series = [light_obs(g, g.to_x(g.evolve_k(pk, t))) for t in ts]
        res[name] = dict(
            t=ts.tolist(),
            r=np.array([s["r"] for s in series]).tolist(),
            alpha=np.array([s["alpha"] for s in series]).tolist(),
            mu=[s["mu"] for s in series], mu_centroid=[s["mu_centroid"] for s in series],
            Sz=[s["Sz"] for s in series], bSz=[s["bSz"] for s in series], Jz=[s["Jz"] for s in series],
            t0={k: (float(np.real(v)) if np.isscalar(v) or isinstance(v, complex) else [float(x) for x in v])
                for k, v in d0.items()})
    return res


def summarise(sigma, res):
    print(f"\n=== sigma = {sigma} ===")
    print(f"{'state':>5} {'<Sz>':>9} {'<bSz>':>9} {'J_z':>9} {'J_Bel':>9} {'mu/muB':>9} {'min..max mu/muB over t':>24} "
          f"{'2mu_cen':>16} {'ZB amp x,y,z':>26} {'conv':>8} {'spin':>8} {'pol':>8} {'<H>':>8}")
    out = {}
    for name, r in res.items():
        R = np.array(r["r"])
        amp = 0.5 * (R.max(axis=0) - R.min(axis=0))
        mu = 2 * np.array(r["mu"])
        mc = 2 * np.array(r["mu_centroid"])
        t0 = r["t0"]
        print(f"{name:>5} {r['Sz'][0]:9.5f} {r['bSz'][0]:9.5f} {r['Jz'][0]:9.5f} {t0['J_belinf']:9.5f} {mu[0]:9.5f} "
              f"{mu.min():11.6f}..{mu.max():11.6f} {mc.min():7.4f}..{mc.max():7.4f} "
              f"{amp[0]:8.5f} {amp[1]:8.5f} {amp[2]:8.5f} {2 * t0['mu_conv']:8.5f} {2 * t0['mu_spin']:8.5f} "
              f"{2 * t0['mu_pol']:8.5f} {t0['H']:8.4f}")
        # radius of the circular ZB (state a): distance of <r_perp> from its time mean
        rad = np.hypot(R[:, 0] - R[:, 0].mean(), R[:, 1] - R[:, 1].mean())
        out[name] = dict(Sz=r["Sz"][0], bSz=r["bSz"][0], Jz=r["Jz"][0], J_belinf=t0["J_belinf"],
                         mu_over_muB_t0=mu[0], mu_over_muB_min=mu.min(), mu_over_muB_max=mu.max(),
                         centroid_over_muB_min=mc.min(), centroid_over_muB_max=mc.max(),
                         zb_amp=amp.tolist(), zb_radius_mean=float(rad.mean()), zb_radius_std=float(rad.std()),
                         mu_conv=2 * t0["mu_conv"], mu_spin=2 * t0["mu_spin"], mu_pol=2 * t0["mu_pol"],
                         gordon_resid=t0["gordon_resid"], H=t0["H"],
                         Sz_range=[min(r["Sz"]), max(r["Sz"])], bSz_range=[min(r["bSz"]), max(r["bSz"])],
                         Jz_range=[min(r["Jz"]), max(r["Jz"])])
        print(f"{'':>5} ZB radius (xy) mean {rad.mean():.5f} std {rad.std():.1e}; <Sz> range {out[name]['Sz_range']}, "
              f"<bSz> range {out[name]['bSz_range']}, Jz range {out[name]['Jz_range']}, gordon resid {t0['gordon_resid']:.1e}")
    return out


def figure(res, sigma):
    style()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
    T = np.pi
    ra, rb = res["a"], res["b"]
    t = np.array(ra["t"]) / T
    Ra, Rb = np.array(ra["r"]), np.array(rb["r"])
    ax = axs[0]
    ax.plot(t, Ra[:, 0], color=SERIES[0], lw=3.0, alpha=0.6, label=r"(a) $\langle x\rangle$")
    ax.plot(t, Ra[:, 1], color=SERIES[0], ls="--", label=r"(a) $\langle y\rangle$")
    ax.plot(t, Rb[:, 2], color=SERIES[1], lw=1.0, marker="o", ms=3, markevery=3,
            label=r"(b) $\langle z\rangle$  (same curve as (a) $\langle x\rangle$)")
    ax.axhline(0.5, color="#999999", lw=0.8, ls=":")
    ax.axhline(-0.5, color="#999999", lw=0.8, ls=":")
    ax.set_xlabel(r"t / T$_{ZB}$   (T$_{ZB}$ = πħ/mc²)")
    ax.set_ylabel("centroid position  [ħ/mc]")
    ax.set_ylim(-0.62, 0.95)
    ax.set_title(f"Trembling of the centroid (σ = {sigma:g} ħ/mc)")
    ax.text(2.0, 0.52, "R_π = ħ/2mc", fontsize=7, color="#666666", ha="right")
    ax.legend(loc="upper left", fontsize=7, ncol=1)

    ax = axs[1]
    ax.plot(t, 2 * np.array(res["pure"]["mu"]), color=SERIES[2], lw=4.0, alpha=0.5, label=LABEL["pure"])
    ax.plot(t, 2 * np.array(ra["mu"]), color=SERIES[0], ls="--", label=LABEL["a"] + " (on top of pure)")
    ax.plot(t, 2 * np.array(rb["mu"]), color=SERIES[1], label=LABEL["b"])
    ax.plot(t, 2 * np.array(ra["mu_centroid"]), color=SERIES[0], ls=":", lw=2,
            label=r"(a) centroid only: ½$\langle r\rangle\times\langle c\alpha\rangle$ (π-ring value)")
    ax.set_xlabel(r"t / T$_{ZB}$")
    ax.set_ylabel("μ_z / μ_B")
    ax.set_ylim(-0.1, 1.55)
    ax.set_title("Magnetic moment ½∫(r×j)_z vs time")
    ax.legend(loc="upper left", fontsize=7)

    ax = axs[2]
    names = ("pure", "a", "b")
    qty = [(r"$\langle\Sigma_z\rangle$", "Sz"), (r"$\langle\beta\Sigma_z\rangle$", "bSz"),
           ("J_z / (ħ/2)", "Jz"), ("μ_z / μ_B", "mu")]
    w = 0.2
    x = np.arange(len(names))
    for i, (lab, key) in enumerate(qty):
        vals = [(2 * res[n][key][0]) if key in ("Jz", "mu") else res[n][key][0] for n in names]
        bars = ax.bar(x + (i - 1.5) * w, vals, width=w, color=SERIES[i], label=lab)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, max(v, 0) + 0.02, f"{v:.2f}", ha="center", fontsize=6,
                    color="#444444")
    ax.set_xticks(x)
    ax.set_xticklabels(["pure +E\n(no ZB)", "(a) circular ZB", "(b) linear ZB"])
    ax.axhline(0, color="#999999", lw=0.8)
    ax.set_ylim(-0.05, 1.4)
    ax.set_ylabel("value (Dirac units)")
    ax.set_title("Spin, βΣ, J and μ at t = 0")
    ax.legend(loc="upper center", fontsize=7, ncol=4)
    fig.tight_layout()
    save(fig, "k5/dirac_mixed_zb.png")


def main():
    t0 = time.time()
    allout = {}
    for sigma, N, L in ((10.0, 48, 140.0), (3.0, 48, 42.0), (1.0, 64, 20.0)):
        res = run(sigma, N, L)
        allout[str(sigma)] = summarise(sigma, res)
        if sigma == 10.0:
            figure(res, sigma)
        print(f"  [{time.time() - t0:.1f} s]")
    # grid check for the wide case
    res = run(10.0, 64, 200.0, nt=25)
    allout["10.0_check_N64_L200"] = summarise(10.0, res)
    with open(HERE / "mixed_results.json", "w") as fh:
        json.dump(allout, fh, indent=1, default=float)
    print(f"done [{time.time() - t0:.1f} s]")


if __name__ == "__main__":
    main()
