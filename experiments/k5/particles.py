"""K5 H5 + hydrogen tests: apply the pi ring to other particles, then use hydrogen as a g-meter.

Predictions were posted to research/SCRATCHPAD.md BEFORE this script was run (P8, P11, P12, P13).

Ring readings for a spin-1/2 particle of mass M and charge q (energy M c^2 circulating at c):
  pi ring        : r = hbar/(2Mc), L = hbar/2, mu = q hbar/(4M)          (g = 1)
  full-turn ring : r = hbar/(Mc),  L = hbar,   mu = q hbar/(2M)          (g = 1, spin wrong)
  binder ring    : r = g hbar/(2Mc), half the energy circulating, L = hbar/2, mu = g q hbar/(4M)
                   (sa2 A4: g = 2 when the binder's tension equals its energy density) = Dirac value
Run: .venv/bin/python experiments/k5/particles.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy import constants as K

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import INK2, SERIES, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

pc = K.physical_constants
hbar, c, e, h = K.hbar, K.c, K.e, K.h
mu_B, mu_N = pc["Bohr magneton"][0], pc["nuclear magneton"][0]
alpha = K.alpha
MeV = 1e6 * e

parts = [  # name, mass, charge, measured moment (J/T, signed) or None, unit for printing
    ("electron", K.m_e, -e, pc["electron mag. mom."][0], mu_B, "mu_B"),
    ("muon", pc["muon mass"][0], -e, pc["muon mag. mom."][0], mu_B * K.m_e / pc["muon mass"][0], "e hbar/2m_mu"),
    ("tau", pc["tau mass"][0], -e, None, mu_B * K.m_e / pc["tau mass"][0], "e hbar/2m_tau"),
    ("proton", K.m_p, e, pc["proton mag. mom."][0], mu_N, "mu_N"),
    ("neutron", K.m_n, 0.0, pc["neutron mag. mom."][0], mu_N, "mu_N"),
]


def main():
    style()
    print("=" * 78)
    print("H5  the pi ring applied to other spin-1/2 particles (CODATA via scipy.constants)")
    print("=" * 78)
    print(f"  {'particle':9s} {'r_pi = hbar/2Mc':>16s} {'mu_pi ring':>11s} {'mu_Dirac':>9s} {'measured':>10s}"
          f" {'pi/meas':>8s} {'Dirac/meas':>10s}  unit")
    rows = []
    for name, M, q, mu_meas, unit, uname in parts:
        r = hbar / (2 * M * c)
        mu_pi = q * hbar / (4 * M)
        mu_D = q * hbar / (2 * M)
        rp = mu_pi / mu_meas if mu_meas else np.nan
        rd = mu_D / mu_meas if mu_meas else np.nan
        meas = f"{mu_meas/unit:10.5f}" if mu_meas else f"{'n/a':>10s}"
        print(f"  {name:9s} {r:13.4e} m {mu_pi/unit:11.4f} {mu_D/unit:9.4f} {meas} {rp:8.4f} {rd:10.4f}  {uname}")
        rows.append((name, rp, rd))
    print("  tau: magnetic moment not measured precisely (only loose bounds on a_tau; values to verify).")
    print(f"  proton: pi-ring radius {hbar/(2*K.m_p*c)*1e15:.4f} fm vs measured rms charge radius "
          f"{pc['proton rms charge radius'][0]*1e15:.4f} fm (ratio {pc['proton rms charge radius'][0]/(hbar/(2*K.m_p*c)):.1f}x)")
    print("  neutron: q = 0, so every charged-ring reading predicts mu = 0; measured -1.913 mu_N -> charged constituents.")

    print("\n" + "=" * 78)
    print("P13 constituent quarks as rings (naive SU(6) quark model, m_u = m_d = m_q)")
    print("=" * 78)
    # mu_p = (4 mu_u - mu_d)/3, mu_n = (4 mu_d - mu_u)/3, mu_q = g_q * Q_q * (m_p/m_q) * mu_N / 2
    for label, mq in [("m_q = m_p/3", K.m_p / 3), ("m_q = 336 MeV (Dirac fit)", 336 * MeV / c**2)]:
        for gname, gq in [("Dirac quarks g=2", 2.0), ("pi-ring quarks g=1", 1.0)]:
            mu_u = gq * (2 / 3) * (K.m_p / mq) * 0.5
            mu_d = gq * (-1 / 3) * (K.m_p / mq) * 0.5
            mp_, mn_ = (4 * mu_u - mu_d) / 3, (4 * mu_d - mu_u) / 3
            print(f"  {label:26s} {gname:20s}: mu_p = {mp_:6.3f}, mu_n = {mn_:6.3f} mu_N, ratio {mn_/mp_:.4f}")
    print(f"  measured: mu_p = {pc['proton mag. mom.'][0]/mu_N:.3f}, mu_n = {pc['neutron mag. mom.'][0]/mu_N:.3f},"
          f" ratio {pc['neutron mag. mom.'][0]/pc['proton mag. mom.'][0]:.4f}")
    mq_pi = K.m_p * c**2 / (2 * pc['proton mag. mom.'][0] / mu_N) / MeV
    print(f"  fitting mu_p alone needs m_q = {K.m_p*c**2/(pc['proton mag. mom.'][0]/mu_N)/MeV:.0f} MeV (Dirac) or "
          f"{mq_pi:.0f} MeV (pi ring); the ratio -2/3 is the same for both, so nucleons alone cannot tell g=1 from g=2.")

    print("\n" + "=" * 78)
    print("P11 hydrogen as a g-meter: 2P3/2 - 2P1/2 splitting = (g - 1) * alpha^4 m c^2 / 32 (Thomas precession)")
    print("=" * 78)
    mred = K.m_e * K.m_p / (K.m_e + K.m_p)
    fs = alpha**4 * mred * c**2 / 32 / h          # Hz, Dirac (g = 2) value at order alpha^4
    nu_meas = 10969.05e6                            # Hz, QED value quoted in the H literature (to verify)
    for gname, gv in [("pi ring  g = 1", 1.0), ("Dirac    g = 2", 2.0), ("measured g_e", abs(pc['electron g factor'][0]))]:
        print(f"  {gname:16s}: splitting = {(gv-1)*fs/1e6:9.1f} MHz")
    print(f"  hydrogen 2P3/2 - 2P1/2 ~ {nu_meas/1e6:.1f} MHz  -> g - 1 = {nu_meas/fs:.4f} (order-alpha^4 reading)")

    print("\n" + "=" * 78)
    print("P12 Darwin term read as a smearing: <dr^2> = 6 * hbar^2/(8 m^2 c^2) = (3/4) lambda_bar_C^2")
    print("=" * 78)
    lam = hbar / (K.m_e * c)
    R_D = np.sqrt(3 / 4) * lam
    ED_2S = alpha**4 * K.m_e * c**2 / 16 / h   # Hz, n = 2, l = 0
    print(f"  Darwin-equivalent ring radius = {R_D:.4e} m = {R_D/(lam/2):.4f} R_pi")
    print(f"  Darwin shift of hydrogen 2S = {ED_2S/1e9:.2f} GHz; a ring of radius R_pi gives 1/3 of it,"
          f" short by {2*ED_2S/3/1e9:.2f} GHz  (2S Lamb shift ~ 1.058 GHz, known to kHz)")
    print("  BUT (Fable review, checked in verify_k5.py B2): the odd part of the Dirac position at rest, i*hbar*alpha*beta/(2mc),")
    print("  has (delta x_i)^2 = R_pi^2 on EACH axis, so 3 R_pi^2 = (3/4) lambda_bar_C^2 = exactly the Darwin smearing.")
    print("  -> hydrogen does see the R_pi fuzz, isotropically in 3 directions; a single planar ring is the wrong geometry,")
    print("     not the wrong size. P12's 'shortfall' is a geometry statement, not a refutation of the R_pi scale.")

    # ---------------- figure: predicted / measured ----------------
    fig, ax = plt.subplots(figsize=(8.6, 3.6))
    items = [(n, rp, rd) for n, rp, rd in rows if np.isfinite(rd)]
    y = np.arange(len(items))[::-1]
    for yi, (n, rp, rd) in zip(y, items):
        ax.plot([rp, rd], [yi, yi], color="#e7e7e7", lw=1.2, zorder=1)
    ax.plot([it[1] for it in items], y, "o", ms=8, color=SERIES[1], mec="#ffffff", mew=1.5,
            label="π ring (g = 1)", zorder=3)
    ax.plot([it[2] for it in items], y, "s", ms=7, color=SERIES[0], mec="#ffffff", mew=1.5,
            label="Dirac value = binder ring (g = 2)", zorder=3)
    for yi, (n, rp, rd) in zip(y, items):
        rp, rd = rp + 0.0, rd + 0.0
        ax.annotate(f"{abs(rp) if rp == 0 else rp:.3f}", (rp, yi), xytext=(0, 8), textcoords="offset points", fontsize=8, color=INK2, ha="center")
        ax.annotate(f"{abs(rd) if rd == 0 else rd:.4f}", (rd, yi), xytext=(0, -13), textcoords="offset points", fontsize=8, color=INK2, ha="center")
    ax.axvline(1, color=INK2, lw=0.8)
    ax.set_xlim(-0.05, 1.15)
    ax.set_yticks(y, [it[0] for it in items])
    ax.set_xlabel("predicted magnetic moment / measured")
    ax.set_title("π ring vs Dirac value, compared with measured magnetic moments")
    ax.legend(loc="center left")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, "k5/particles_moments.png")


if __name__ == "__main__":
    main()
