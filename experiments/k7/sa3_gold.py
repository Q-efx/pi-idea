"""K7.sa3 -- B2.1/B2.2: Lifshitz pressure between two gold half-spaces at T = 293 K (Drude and
plasma models), the thermal regime, the Drude-plasma difference and its origin, and the
predicted differences in the ranges of the Decca et al. and Sushkov et al. experiments.

Gold: omega_p = 9.0 eV, gamma = 35 meV (Lambrecht & Reynaud, EPJ D 8, 309 (2000)).  Pure Drude /
plasma models (no interband terms, no tabulated optical data) -- a simplification, see report.

Run:  cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa3_gold.py
Writes experiments/k7/sa3_gold.txt, sa3_pressure_table.csv, sa3_full_table.csv, sa3_gold.json,
figures/k7/sa3_ratio.png, figures/k7/sa3_experiments.png
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import zeta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import sa3_lifshitz as L  # noqa: E402
from common import SERIES, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

T = 293.0
um = 1e-6
Z3 = zeta(3)
lines = []


def log(s=""):
    print(s)
    lines.append(s)


def main():
    t0 = time.time()
    lT = L.lambda_T(T)
    D, Pm, I = L.gold("drude"), L.gold("plasma"), L.ideal()
    log(f"K7.sa3 gold, T = {T} K, omega_p = {L.AU_WP} eV, gamma = {L.AU_G} eV; lambda_T = {lT/um:.4f} um;"
        f" delta = c/omega_p = {L.c/(L.AU_WP*L.EV)*1e9:.2f} nm; lambda_p = 2 pi c/omega_p = "
        f"{2*np.pi*L.c/(L.AU_WP*L.EV)*1e9:.1f} nm")

    # ---------------------------------------------------------------- grid + table
    dgrid = np.logspace(-8, -3, 101)          # 10 nm .. 1 mm, 20 per decade
    rows = []
    for d in dgrid:
        sD = L.lifshitz_T(d, T, D, D, split=True)
        sP = L.lifshitz_T(d, T, Pm, Pm, split=True)
        r = dict(d=d, P_drude=sD["total"], P_plasma=sP["total"], P_ideal_T0=L.P_ideal_T0(d),
                 P_ideal_293K=L.lifshitz_T(d, T, I, I),
                 P_drude_T0=L.lifshitz_T0(d, D, D), P_plasma_T0=L.lifshitz_T0(d, Pm, Pm),
                 F_drude=L.lifshitz_T(d, T, D, D, what="F"), F_plasma=L.lifshitz_T(d, T, Pm, Pm, what="F"),
                 F_ideal_T0=L.F_ideal_T0(d), F_ideal_293K=L.lifshitz_T(d, T, I, I, what="F"),
                 F_drude_T0=L.lifshitz_T0(d, D, D, what="F"), F_plasma_T0=L.lifshitz_T0(d, Pm, Pm, what="F"),
                 TE0_plasma=sP["TE0"], TM0=sP["TM0"])
        rows.append(r)
    with open(HERE / "sa3_pressure_table.csv", "w") as f:
        f.write("# K7.sa3 Casimir pressure between two gold half-spaces (vacuum gap), Pa; negative = attraction.\n")
        f.write("# Drude/plasma: omega_p = 9.0 eV, gamma = 35 meV / 0, T = 293 K, Lifshitz-Matsubara.  "
                "Script experiments/k7/sa3_gold.py\n")
        f.write("d_m,P_drude_Pa,P_plasma_Pa,P_ideal_T0_Pa,P_ideal_293K_Pa\n")
        for r in rows:
            f.write(f"{r['d']:.6e},{r['P_drude']:.10e},{r['P_plasma']:.10e},{r['P_ideal_T0']:.10e},"
                    f"{r['P_ideal_293K']:.10e}\n")
    keys = list(rows[0].keys())
    with open(HERE / "sa3_full_table.csv", "w") as f:
        f.write("# K7.sa3 full table: P in Pa, F (free energy per area) in J/m^2; T = 293 K unless _T0; "
                "TE0_plasma/TM0 = n=0 parts of P (plasma)\n")
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join(f"{r[k]:.10e}" for k in keys) + "\n")

    # ---------------------------------------------------------------- headline numbers
    log("\nB2.1  P/P_id(T=0)  [P_id = -pi^2 hbar c/(240 d^4)]   at T = 293 K and T = 0")
    log("  d[um]   P_drude[Pa]     P_plasma[Pa]    Drude293  plasma293  DrudeT0  plasmaT0  ideal293  "
        "D/p(293)  TE0_plasma/P_id  (P_D-P_p)/P_id")
    key = {}
    for dd in (0.01, 0.03, 0.1, 0.16, 0.3, 0.5, 0.75, 1.0, 2.0, 3.0, 5.0, 7.0, 7.8153, 10.0, 30.0, 100.0):
        d = dd * um
        sD = L.lifshitz_T(d, T, D, D, split=True)
        sP = L.lifshitz_T(d, T, Pm, Pm, split=True)
        p0 = L.P_ideal_T0(d)
        dT0 = L.lifshitz_T0(d, D, D) / p0
        pT0 = L.lifshitz_T0(d, Pm, Pm) / p0
        iT = L.lifshitz_T(d, T, I, I) / p0
        rec = dict(d_um=dd, P_drude=sD["total"], P_plasma=sP["total"], drude=sD["total"] / p0,
                   plasma=sP["total"] / p0, drude_T0=dT0, plasma_T0=pT0, ideal_293=iT,
                   TE0_plasma=sP["TE0"] / p0, diff=(sD["total"] - sP["total"]) / p0)
        key[f"{dd:g}"] = rec
        log(f"  {dd:6.3f}  {sD['total']:+.5e}  {sP['total']:+.5e}  {rec['drude']:8.5f}  {rec['plasma']:8.5f}  "
            f"{dT0:7.5f}  {pT0:7.5f}  {iT:8.5f}  {rec['drude']/rec['plasma']:7.5f}  {rec['TE0_plasma']:9.5f}"
            f"        {rec['diff']:+.5f}")

    # ---------------------------------------------------------------- thermal regime
    log("\nThermal regime: P / P_classical,  P_cl(plasma) = -zeta(3) k_B T/(4 pi d^3),  P_cl(Drude) = half of it")
    log("  (n = 0 term with r = 1: zeta(3) k_B T/(8 pi d^3) per polarisation; Drude has r_TE(0) = 0 -> only TM)")
    log("  d[um]  plasma/P_cl   Drude/(P_cl/2)   1-6delta/d (TE0 estimate for plasma: (1 + that)/2)")
    delta = L.c / (L.AU_WP * L.EV)
    for dd in (3.0, 5.0, 7.8153, 10.0, 15.0, 30.0, 100.0, 1000.0):
        d = dd * um
        Pcl = -Z3 * L.kB * T / (4 * np.pi * d**3)
        pp = L.lifshitz_T(d, T, Pm, Pm) / Pcl
        pd = L.lifshitz_T(d, T, D, D) / (Pcl / 2)
        log(f"  {dd:7.2f}  {pp:.6f}     {pd:.6f}        {(1 + 1 - 6*delta/d)/2:.6f}")

    # ---------------------------------------------------------------- decomposition of Drude - plasma
    log("\nOrigin of the Drude-plasma difference: (P_D - P_p) = -[TE n=0 of plasma] + [n >= 1 differences]")
    log("  d[um]  (P_D-P_p)/P_id   -TE0_plasma/P_id   rest (n>=1, both pol.)/P_id   TM0 identical? (D vs p)")
    for dd in (0.1, 0.3, 1.0, 3.0, 10.0):
        d = dd * um
        sD = L.lifshitz_T(d, T, D, D, split=True)
        sP = L.lifshitz_T(d, T, Pm, Pm, split=True)
        p0 = L.P_ideal_T0(d)
        diff = (sD["total"] - sP["total"]) / p0
        te0 = -sP["TE0"] / p0
        log(f"  {dd:6.2f}   {diff:+.6f}        {te0:+.6f}          {diff - te0:+.6f}"
            f"                 {sD['TM0']/sP['TM0']-1:+.1e}")

    # ---------------------------------------------------------------- experiments
    log("\nB2.2  Decca et al., PRD 75, 077101 (2007): plate-plate pressure from the dynamic sphere-plate method,")
    log("  160-750 nm (R = 151.3 um); Drude excluded at 95% over 160-750 nm (their claim).  Pure models here.")
    log("  d[nm]  P_D[mPa]    P_p[mPa]   (P_D-P_p)[mPa]  P_D/P_p   Drude thermal P_D(293)/P_D(0)-1   plasma thermal")
    dec = []
    for dn in (160, 200, 250, 300, 400, 500, 600, 700, 750):
        d = dn * 1e-9
        pD, pP = L.lifshitz_T(d, T, D, D), L.lifshitz_T(d, T, Pm, Pm)
        tD = pD / L.lifshitz_T0(d, D, D) - 1
        tP = pP / L.lifshitz_T0(d, Pm, Pm) - 1
        dec.append(dict(d_nm=dn, PD_mPa=pD * 1e3, Pp_mPa=pP * 1e3, ratio=pD / pP, thermD=tD, thermP=tP))
        log(f"  {dn:5d}  {pD*1e3:+9.3f}  {pP*1e3:+9.3f}   {(pD-pP)*1e3:+8.3f}       {pD/pP:.4f}     {tD*100:+7.2f} %"
            f"                      {tP*100:+6.3f} %")

    log("\n  Sushkov, Kim, Dalvit & Lamoreaux, Nat. Phys. 7, 230 (2011): sphere(lens R = 15.6 cm)-plate, 0.7-7 um.")
    log("  PFA: F = 2 pi R F_pp(d).  Patch force they fitted: F_el = pi eps0 R V_rms^2 / d, V_rms = 5.4 mV.")
    log("  d[um]  F_D[pN]     F_p[pN]     F_p/F_D   F_patch[pN]   F_patch/F_D")
    R = 0.156
    eps0 = 8.8541878128e-12
    sus = []
    dfine = np.logspace(np.log10(0.7e-6), np.log10(7e-6), 60)
    FD = np.array([2 * np.pi * R * L.lifshitz_T(d, T, D, D, what="F") for d in dfine])
    FP = np.array([2 * np.pi * R * L.lifshitz_T(d, T, Pm, Pm, what="F") for d in dfine])
    Fpatch = np.pi * eps0 * R * (5.4e-3) ** 2 / dfine
    for dd in (0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0):
        d = dd * um
        fD = 2 * np.pi * R * L.lifshitz_T(d, T, D, D, what="F")
        fP = 2 * np.pi * R * L.lifshitz_T(d, T, Pm, Pm, what="F")
        fe = np.pi * eps0 * R * (5.4e-3) ** 2 / d
        sus.append(dict(d_um=dd, FD_pN=-fD * 1e12, Fp_pN=-fP * 1e12, ratio=fP / fD, Fpatch_pN=fe * 1e12))
        log(f"  {dd:5.2f}  {-fD*1e12:9.3f}  {-fP*1e12:9.3f}   {fP/fD:.4f}   {fe*1e12:9.3f}     {fe/(-fD):.3f}")
    i = np.argmax(Fpatch > -FD)
    log(f"  patch force exceeds the Drude Casimir force for d > {dfine[i]/um:.2f} um (grid 60 pts); "
        f"exceeds the plasma force for d > {dfine[np.argmax(Fpatch > -FP)]/um:.2f} um")
    log(f"  large-d check: F_p/F_D -> 2 requires d >> lambda_T; at 7 um it is {FP[-1]/FD[-1]:.4f}")

    # ---------------------------------------------------------------- figures
    style()
    d = np.array([r["d"] for r in rows])
    p0 = np.array([r["P_ideal_T0"] for r in rows])
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.plot(d / um, np.array([r["P_plasma"] for r in rows]) / p0, color=SERIES[0], label="plasma, 293 K")
    ax.plot(d / um, np.array([r["P_drude"] for r in rows]) / p0, color=SERIES[1], label="Drude, 293 K")
    ax.plot(d / um, np.array([r["P_plasma_T0"] for r in rows]) / p0, color=SERIES[0], ls="--", lw=1.2,
            label="plasma, T = 0")
    ax.plot(d / um, np.array([r["P_drude_T0"] for r in rows]) / p0, color=SERIES[1], ls=":", lw=1.6,
            label="Drude, T = 0")
    ax.plot(d / um, np.array([r["P_ideal_293K"] for r in rows]) / p0, color=SERIES[2], lw=1.2,
            label="ideal metal, 293 K")
    dd = np.logspace(0.3, 3, 50) * um
    cl = 60 * Z3 / np.pi**3 * dd / lT
    ax.plot(dd / um, cl, color=INK2_, ls="-.", lw=0.9, label=r"classical $\zeta(3)k_BT/(4\pi d^3)$ and half")
    ax.plot(dd / um, cl / 2, color=INK2_, ls="-.", lw=0.9)
    ax.axvline(lT / um, color=AX_, lw=0.8)
    ax.text(lT / um * 1.08, 0.13, r"$\lambda_T=\hbar c/k_BT$" + f" = {lT/um:.2f} µm", fontsize=7, color=INK2_)
    ax.axhline(1, color=AX_, lw=0.8)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.01, 1000)
    ax.set_ylim(0.1, 300)
    ax.set_xlabel("gap d (µm)")
    ax.set_ylabel(r"$P\,/\,P_{\rm ideal}(T=0)$,   $P_{\rm ideal}=-\pi^2\hbar c/(240 d^4)$")
    ax.set_title("Gold plates: real-wall Casimir pressure relative to the ideal-mirror law")
    ax.legend(loc="upper left")
    save(fig, "k7/sa3_ratio.png")

    fig, axs = plt.subplots(1, 2, figsize=(10, 4.0))
    ax = axs[0]
    dn = np.linspace(160, 750, 60) * 1e-9
    pD = np.array([L.lifshitz_T(x, T, D, D) for x in dn])
    pP = np.array([L.lifshitz_T(x, T, Pm, Pm) for x in dn])
    ax.plot(dn * 1e9, (pP - pD) / pP * 100, color=SERIES[0], label="predicted (P_plasma − P_Drude)/P_plasma")
    ax.plot([160, 750], [0.19, 9.0], "o", color=SERIES[3], ms=5,
            label="their stated total rel. error (end points only)")
    ax.set_xlabel("plate separation d (nm)")
    ax.set_ylabel("predicted difference (%)")
    ax.set_title("Decca et al. range (160–750 nm)")
    ax.legend(loc="upper left")
    ax = axs[1]
    ax.plot(dfine / um, -FP * 1e12, color=SERIES[0], label="Casimir, plasma (PFA)")
    ax.plot(dfine / um, -FD * 1e12, color=SERIES[1], label="Casimir, Drude (PFA)")
    ax.plot(dfine / um, Fpatch * 1e12, color=SERIES[3], ls="--", label=r"patch fit $\pi\varepsilon_0RV^2/d$, 5.4 mV")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("sphere–plate gap d (µm)")
    ax.set_ylabel("attractive force (pN)")
    ax.set_title("Sushkov et al. range (0.7–7 µm), R = 15.6 cm")
    from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
    ax.xaxis.set_major_locator(FixedLocator([0.7, 1, 2, 3, 5, 7]))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="lower left")
    save(fig, "k7/sa3_experiments.png")

    js = dict(T=T, lambda_T_um=lT / um, key=key, decca=dec, sushkov=sus)
    (HERE / "sa3_gold.json").write_text(json.dumps(js, indent=1))
    log(f"\nruntime {time.time()-t0:.1f} s")
    (HERE / "sa3_gold.txt").write_text("\n".join(lines) + "\n")


INK2_ = "#666666"
AX_ = "#c2c2c2"

if __name__ == "__main__":
    main()
