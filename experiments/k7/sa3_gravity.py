"""K7.sa3 -- A2 universality, Casimir side: Casimir (Lifshitz, 293 K) vs Newtonian gravity.

  G1  two gold spheres, R = 1 cm and 0.5 cm: Casimir by PFA, F = 2 pi R_eff |F_pp(d)|, R_eff = R/2
      (valid for d << R); gravity G M^2/(2R + d)^2.  Crossover d_x beyond which gravity wins.
  G2  two 1 mm thick plates, per m^2: |P(d)| vs 2 pi G sigma^2 (sigma = rho * 1 mm; infinite-plate
      field, valid for d << plate size).  Crossover.
  G3  material dependence: the same for Al (Drude/plasma) and intrinsic Si (dielectric).
  G4  "Casimir Eotvos parameter": source = gold half-space; two test bodies of EQUAL MASS and equal
      facing area (plates), one Au, one X (Si or Al), at the same gap d:
         eta_C(d) = 2 |a_Au - a_X| / (a_Au + a_X) = 2 |P_AuAu - P_AuX| / (|P_AuAu| + |P_AuX|)
      Gravity: the source's field gives both the same acceleration (eta = 0 in Newtonian gravity;
      measured |eta| <~ 1e-15, MICROSCOPE 2022 -- quoted, to verify, sa2 checks it).
      Variant: equal-mass SPHERES (R_X = R_Au (rho_Au/rho_X)^{1/3}), PFA vs a gold plate.
Densities: Au 19.3 g/cm^3 (RSC periodic table; HyperPhysics; CRC 19.28-19.32 second-hand);
           Si 2.33, Al 2.70 g/cm^3 (standard handbook values, to verify).  G from scipy (CODATA 2018).
Run:  cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa3_gravity.py
Writes experiments/k7/sa3_gravity.txt, sa3_gravity.json, sa3_eotvos_table.csv, figures/k7/sa3_gravity.png
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import sa3_lifshitz as L  # noqa: E402
from common import SERIES, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

T = 293.0
um = 1e-6
G = L.G
RHO = {"Au": 19300.0, "Si": 2330.0, "Al": 2700.0}
lines = []
J = {}


def log(s=""):
    print(s)
    lines.append(s)


def mats(name):
    if name == "Au":
        return {"drude": L.gold("drude"), "plasma": L.gold("plasma")}
    if name == "Al":
        return {"drude": L.aluminium("drude"), "plasma": L.aluminium("plasma")}
    if name == "Si":
        return {"dielectric": L.silicon()}


def sphere_cross(m, R, rho):
    M = 4 / 3 * np.pi * R**3 * rho
    Fg = lambda d: G * M**2 / (2 * R + d) ** 2
    Fc = lambda d: 2 * np.pi * (R / 2) * abs(L.lifshitz_T(d, T, m, m, what="F"))
    f = lambda ld: np.log(Fc(10**ld)) - np.log(Fg(10**ld))
    return 10 ** brentq(f, -9, -3, xtol=1e-12), M, Fg(0)


def plate_cross(m, rho, t=1e-3):
    sig = rho * t
    Pg = 2 * np.pi * G * sig**2
    f = lambda ld: np.log(abs(L.lifshitz_T(10**ld, T, m, m))) - np.log(Pg)
    return 10 ** brentq(f, -8, -2, xtol=1e-12), Pg


def main():
    t0 = time.time()
    log(f"K7.sa3 Casimir vs gravity, T = {T} K, G = {G:.5e} m^3 kg^-1 s^-2")

    # ------------------------------------------------------------ G1-G3 crossovers
    log("\nG1/G3  spheres (PFA, R_eff = R/2): crossover gap d_x where Casimir = gravity")
    cross = {}
    for mat in ("Au", "Al", "Si"):
        for model, m in mats(mat).items():
            for R in (0.01, 0.005):
                dx, M, Fg0 = sphere_cross(m, R, RHO[mat])
                # ideal-metal T=0 PFA reference: pi R_eff * 2 * pi^2 hbar c /(720 d^3) = Fg  ->  d
                dxi = (2 * np.pi * (R / 2) * np.pi**2 * L.HBARC / 720 / Fg0) ** (1 / 3)
                cross[f"sphere_{mat}_{model}_R{R*100:g}cm"] = dict(d_x_um=dx / um, M_kg=M, F_grav_N=Fg0,
                                                                   d_x_ideal_T0_um=dxi / um, d_over_R=dx / R)
                log(f"   {mat} {model:10s} R = {R*100:3.1f} cm: M = {M*1e3:7.3f} g, F_grav(contact) = {Fg0:.4e} N;"
                    f"  d_x = {dx/um:.4f} um  (ideal-metal T=0 PFA: {dxi/um:.4f} um; d_x/R = {dx/R:.1e})")
    log("\nG2/G3  plates 1 mm thick, per m^2: |P_Casimir| = 2 pi G sigma^2")
    for mat in ("Au", "Al", "Si"):
        for model, m in mats(mat).items():
            dx, Pg = plate_cross(m, RHO[mat])
            dxi = (np.pi**2 * L.HBARC / 240 / Pg) ** 0.25
            cross[f"plate_{mat}_{model}"] = dict(d_x_um=dx / um, P_grav_Pa=Pg, d_x_ideal_T0_um=dxi / um)
            log(f"   {mat} {model:10s}: 2 pi G sigma^2 = {Pg:.4e} Pa;  d_x = {dx/um:.3f} um"
                f"  (ideal T=0 law alone: {dxi/um:.3f} um)")
    # classical-limit check for Au plates
    Pg = 2 * np.pi * G * (RHO["Au"] * 1e-3) ** 2
    from scipy.special import zeta
    dcl_p = (zeta(3) * L.kB * T / (4 * np.pi * Pg)) ** (1 / 3)
    log(f"   check: classical-limit crossover for Au plates: plasma (zeta(3)k_BT/4pi)^(1/3)/... = {dcl_p/um:.3f} um,"
        f" Drude = {dcl_p/2**(1/3)/um:.3f} um")
    J["crossovers"] = cross

    # ------------------------------------------------------------ G4 Eotvos
    log("\nG4  'Casimir Eotvos parameter' (gold source; equal-mass, equal-area test plates of Au and X)")
    dgrid = np.logspace(-8, -3, 41)
    rowsE = []
    for d in dgrid:
        r = dict(d=d)
        for model in ("drude", "plasma"):
            au = L.gold(model)
            Paa = L.lifshitz_T(d, T, au, au)
            Pas = L.lifshitz_T(d, T, au, L.silicon())
            Pal = L.lifshitz_T(d, T, au, L.aluminium(model))
            r[f"eta_Si_{model}"] = 2 * abs(Paa - Pas) / (abs(Paa) + abs(Pas))
            r[f"eta_Al_{model}"] = 2 * abs(Paa - Pal) / (abs(Paa) + abs(Pal))
            # equal-mass spheres vs a gold plate (PFA): a ~ R F_pp / M with R ~ rho^{-1/3}
            Faa = L.lifshitz_T(d, T, au, au, what="F")
            Fas = L.lifshitz_T(d, T, au, L.silicon(), what="F")
            aS = (RHO["Au"] / RHO["Si"]) ** (1 / 3) * Fas
            r[f"eta_Si_sphere_{model}"] = 2 * abs(Faa - aS) / (abs(Faa) + abs(aS))
            r[f"PAuSi_over_PAuAu_{model}"] = Pas / Paa
        rowsE.append(r)
    with open(HERE / "sa3_eotvos_table.csv", "w") as f:
        keys = list(rowsE[0].keys())
        f.write("# K7.sa3 Casimir 'Eotvos parameter' vs gap (gold source; equal-mass equal-area plates of Au and X; "
                "and equal-mass spheres for Si). T = 293 K\n")
        f.write(",".join(keys) + "\n")
        for r in rowsE:
            f.write(",".join(f"{r[k]:.6e}" for k in keys) + "\n")
    log("   d[um]    eta(Au,Si) Drude  plasma |  eta(Au,Al) Drude  plasma  | eta(Au,Si) equal-mass spheres Drude  plasma")
    for dd in (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0):
        d = dd * um
        r = rowsE[int(np.argmin(np.abs(dgrid - d)))]
        log(f"   {r['d']/um:8.2f}   {r['eta_Si_drude']:.4f}   {r['eta_Si_plasma']:.4f} |  {r['eta_Al_drude']:.2e}"
            f"   {r['eta_Al_plasma']:.2e} |  {r['eta_Si_sphere_drude']:.4f}   {r['eta_Si_sphere_plasma']:.4f}")
    # large-d analytic check: Drude Au vs Si dielectric -> Li3(r_Si)/zeta(3) ratio of the TM n=0 term
    import mpmath as mp
    rS = (L.SI_E0 - 1) / (L.SI_E0 + 1)
    ratio_D = float(mp.polylog(3, rS) / mp.zeta(3))
    ratio_P = ratio_D / 2
    etaD = 2 * (1 - ratio_D) / (1 + ratio_D)
    etaP = 2 * (1 - ratio_P) / (1 + ratio_P)
    log(f"   classical-limit check (d >> lambda_T): P_AuSi/P_AuAu = Li3({rS:.4f})/zeta(3) = {ratio_D:.5f} (Drude),"
        f" half of it (plasma, Au has TE n=0 too, Si not; ignoring the 6 delta/d correction):")
    log(f"      eta -> {etaD:.4f} (Drude), {etaP:.4f} (plasma);  computed at 1 mm: "
        f"{rowsE[-1]['eta_Si_drude']:.4f}, {rowsE[-1]['eta_Si_plasma']:.4f}")
    J["eotvos_classical_limit"] = dict(Drude=etaD, plasma=etaP)
    J["eotvos_rows"] = [{k: float(v) for k, v in r.items()} for r in rowsE[::4]]

    # ------------------------------------------------------------ figure
    style()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
    d = np.logspace(-8, -3, 81)
    R = 0.01
    M = 4 / 3 * np.pi * R**3 * RHO["Au"]
    Fg = G * M**2 / (2 * R + d) ** 2
    FD = np.array([np.pi * R * abs(L.lifshitz_T(x, T, L.gold("drude"), L.gold("drude"), what="F")) for x in d])
    FP = np.array([np.pi * R * abs(L.lifshitz_T(x, T, L.gold("plasma"), L.gold("plasma"), what="F")) for x in d])
    FI = np.pi * R * np.pi**2 * L.HBARC / (720 * d**3)
    ax = axs[0]
    ax.plot(d / um, FP, color=SERIES[0], label="Casimir, plasma (PFA)")
    ax.plot(d / um, FD, color=SERIES[1], label="Casimir, Drude (PFA)")
    ax.plot(d / um, FI, color="#999999", ls="--", lw=1.0, label="ideal mirrors, T = 0 (PFA)")
    ax.plot(d / um, Fg, color=SERIES[2], lw=2.0, label=r"gravity $GM^2/(2R+d)^2$")
    for key_, col in (("sphere_Au_plasma_R1cm", SERIES[0]), ("sphere_Au_drude_R1cm", SERIES[1])):
        x = cross[key_]["d_x_um"]
        ax.plot([x], [G * M**2 / (2 * R + x * um) ** 2], "o", color=col, ms=5)
    x = cross["sphere_Au_drude_R1cm"]["d_x_um"]
    xp = cross["sphere_Au_plasma_R1cm"]["d_x_um"]
    ax.annotate(f"gravity wins beyond\n{x*1e3:.0f} nm (Drude), {xp*1e3:.0f} nm (plasma)", xy=(x, Fg[0]),
                xytext=(x * 8, Fg[0] * 300),
                fontsize=8, arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-18, 1e-1)
    ax.set_xlabel("gap between surfaces d (µm)")
    ax.set_ylabel("attractive force (N)")
    ax.set_title("Two gold spheres, R = 1 cm (293 K)")
    ax.legend(loc="lower left")

    ax = axs[1]
    Pg = 2 * np.pi * G * (RHO["Au"] * 1e-3) ** 2
    PD = np.array([abs(L.lifshitz_T(x, T, L.gold("drude"), L.gold("drude"))) for x in d])
    PP = np.array([abs(L.lifshitz_T(x, T, L.gold("plasma"), L.gold("plasma"))) for x in d])
    ax.plot(d / um, PP, color=SERIES[0], label="Casimir, plasma")
    ax.plot(d / um, PD, color=SERIES[1], label="Casimir, Drude")
    ax.plot(d / um, np.pi**2 * L.HBARC / (240 * d**4), color="#999999", ls="--", lw=1.0, label="ideal mirrors, T = 0")
    ax.axhline(Pg, color=SERIES[2], lw=2.0, label=r"gravity $2\pi G\sigma^2$ (1 mm Au)")
    for key_, col in (("plate_Au_plasma", SERIES[0]), ("plate_Au_drude", SERIES[1])):
        x = cross[key_]["d_x_um"]
        ax.plot([x], [Pg], "o", color=col, ms=5)
    ax.annotate(f"crossover {cross['plate_Au_drude']['d_x_um']:.1f} µm (Drude)\n"
                f"{cross['plate_Au_plasma']['d_x_um']:.1f} µm (plasma)", xy=(cross["plate_Au_drude"]["d_x_um"], Pg),
                xytext=(1.5, 1e-1), fontsize=7.5, arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-14, 1e5)
    ax.set_xlabel("gap d (µm)")
    ax.set_ylabel("attractive pressure (Pa)")
    ax.set_title("Two 1 mm gold plates, per m²")
    ax.legend(loc="lower left")

    ax = axs[2]
    de = np.array([r["d"] for r in rowsE])
    ax.plot(de / um, [r["eta_Si_drude"] for r in rowsE], color=SERIES[1], label="Au vs Si test plate (Au Drude)")
    ax.plot(de / um, [r["eta_Si_plasma"] for r in rowsE], color=SERIES[0], label="Au vs Si test plate (Au plasma)")
    ax.plot(de / um, [r["eta_Al_drude"] for r in rowsE], color=SERIES[1], ls=":", label="Au vs Al test plate (Drude)")
    ax.plot(de / um, [r["eta_Al_plasma"] for r in rowsE], color=SERIES[0], ls=":", label="Au vs Al test plate (plasma)")
    ax.axhline(1e-15, color=SERIES[2], lw=2.0, label=r"gravity: $|\eta|\lesssim10^{-15}$ (MICROSCOPE, to verify)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-17, 10)
    ax.set_xlabel("gap d (µm)")
    ax.set_ylabel(r"Eötvös-type parameter $\eta$")
    ax.set_title("Material dependence: Casimir vs gravity")
    ax.legend(loc="lower left", fontsize=7)
    save(fig, "k7/sa3_gravity.png")

    log(f"\nruntime {time.time()-t0:.1f} s")
    (HERE / "sa3_gravity.txt").write_text("\n".join(lines) + "\n")
    (HERE / "sa3_gravity.json").write_text(json.dumps(J, indent=1))


if __name__ == "__main__":
    main()
