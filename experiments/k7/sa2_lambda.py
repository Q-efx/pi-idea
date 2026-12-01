"""K7.sa2 -- A3.2: dark energy in the cube. The energy that fills every cube equally
(a cosmological constant) has active gravitational mass density rho + 3p/c^2 = -2 rho_L,
so it drives test particles apart: r'' = +(Lambda c^2/3) r. How big is that, and where does
it beat ordinary gravity (zero-gravity radius)?

Inputs (as K2): flat LCDM, H0 = 67.4 km/s/Mpc, Omega_L = 0.685 (Planck 2018 VI, A&A 641, A6:
H0 = 67.4 +- 0.5, Omega_m = 0.315 +- 0.007 in the abstract). Chernin et al. (arXiv:0902.3871)
used rho_v = 0.72e-29 g/cm^3 and an observed gap 1.1-1.6 Mpc for the Local Group.

Run: cd /home/rene/GIT/idea-pi && .venv/bin/python experiments/k7/sa2_lambda.py
Outputs: experiments/k7/sa2_lambda_results.json, experiments/k7/sa2_lambda_log.txt
"""
import json
from pathlib import Path

import numpy as np

OUT = Path("experiments/k7")
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


G = 6.67430e-11
c = 2.99792458e8
Mpc = 3.0856775814913673e22
pc = Mpc / 1e6
AU = 1.495978707e11
M_sun = 1.98847e30
GM_sun = 1.32712440018e20
M_E = 5.972e24
H0 = 67.4e3 / Mpc
OmL = 0.685


def main():
    res = {}
    rho_crit = 3 * H0**2 / (8 * np.pi * G)
    rho_L = OmL * rho_crit
    u_L = rho_L * c**2
    p_L = -u_L
    Lam = 8 * np.pi * G * rho_L / c**2
    Lam2 = 3 * OmL * H0**2 / c**2
    active = rho_L + 3 * p_L / c**2
    coef1 = Lam * c**2 / 3                       # [1/s^2]
    coef2 = 4 * np.pi * G / 3 * (-active)         # Newtonian: -(4 pi G/3)(rho+3p/c^2) r
    coef3 = OmL * H0**2
    log(f"H0 = {H0:.4e} 1/s; rho_crit = {rho_crit:.4e} kg/m^3; rho_L = {rho_L:.4e} kg/m^3 "
        f"({rho_L*1e3/1e6:.3e} g/cm^3); u_L = rho_L c^2 = {u_L:.4e} J/m^3 (K2 claim 22: 5.25e-10 J in 1 m^3)")
    log(f"Lambda = 8 pi G rho_L/c^2 = {Lam:.4e} m^-2 (= 3 Omega_L H0^2/c^2 = {Lam2:.4e})")
    log(f"p_L = {p_L:.4e} Pa; active mass density rho + 3p/c^2 = {active:.4e} kg/m^3 = {active/rho_L:.3f} rho_L")
    log(f"acceleration coefficient: Lambda c^2/3 = {coef1:.4e}, -(4piG/3)(rho+3p/c^2) = {coef2:.4e}, "
        f"Omega_L H0^2 = {coef3:.4e} 1/s^2 (dimension: m^-2 * m^2 s^-2 = s^-2)")
    assert abs(coef1 / coef2 - 1) < 1e-12 and abs(coef1 / coef3 - 1) < 1e-12
    a1 = coef1 * 1.0
    res.update({"H0_SI": H0, "rho_crit": rho_crit, "rho_L": rho_L, "u_L_J_m3": u_L, "p_L_Pa": p_L,
                "Lambda_m-2": Lam, "active_density": active, "accel_coeff_s-2": coef1, "a_at_1m": a1})

    comps = {
        "1 kg at 1 m": G * 1.0 / 1.0**2,
        "Sun at 1 AU": GM_sun / AU**2,
        "Earth surface g": G * M_E / 6.371e6**2,
        "Lambda at 1 AU": coef1 * AU,
        "Lambda at 1 m": a1,
    }
    log(f"Lambda push at r = 1 m: {a1:.3e} m/s^2")
    for k, v in comps.items():
        log(f"   {k:16s}: {v:.3e} m/s^2   (Lambda-at-1m / this = {a1/v:.2e})")
    log(f"   Lambda at 1 AU / Sun's pull at 1 AU = {coef1*AU/(GM_sun/AU**2):.2e}")
    res["comparisons"] = comps

    # the cube: a 1 m^3 cube of dark energy
    m_act_cube = active * 1.0
    log(f"1 m^3 cube: dark energy {u_L:.3e} J; its active gravitational mass {m_act_cube:.3e} kg (negative); "
        f"push at its face (r = 0.5 m from centre) {coef1*0.5:.2e} m/s^2")
    res["cube"] = {"E_J": u_L, "active_mass_kg": m_act_cube, "push_at_face": coef1 * 0.5}

    # zero-gravity radius R = (G M / (Omega_L H0^2))^(1/3) = (3M/(8 pi rho_L))^(1/3)
    zg = {}
    for name, M in [("1 kg", 1.0), ("Earth", M_E), ("Sun", M_sun), ("1e12 M_sun", 1e12 * M_sun),
                    ("Local Group 3.2e12 (Chernin+09)", 3.2e12 * M_sun), ("Local Group 3.7e12 (Chernin+09)", 3.7e12 * M_sun)]:
        R = (G * M / coef1) ** (1 / 3)
        R2 = (3 * M / (8 * np.pi * rho_L)) ** (1 / 3)
        assert abs(R / R2 - 1) < 1e-12
        zg[name] = R
        log(f"zero-gravity radius {name:32s}: {R:.3e} m = {R/pc:.4g} pc = {R/Mpc:.4g} Mpc = {R/AU:.3g} AU")
    res["zero_gravity_radius_m"] = zg
    # Chernin's normalisation check: M = (8 pi/3) rho_v R^3 = 0.9e12 (R/Mpc)^3 M_sun for rho_v = 0.72e-29 g/cm^3
    rho_v_ch = 0.72e-29 * 1e3
    k_ch = 8 * np.pi / 3 * rho_v_ch * Mpc**3 / M_sun
    k_pl = 8 * np.pi / 3 * rho_L * Mpc**3 / M_sun
    log(f"M = k (R_ZG/Mpc)^3 M_sun: k = {k_ch:.3e} with Chernin's rho_v (they quote 0.9e12); k = {k_pl:.3e} with Planck 2018")
    lo, hi = 1.1, 1.6
    log(f"Chernin's observed gap 1.1-1.6 Mpc -> M_LG upper limit {k_pl*hi**3:.2e} (Planck rho_L) / {k_ch*hi**3:.2e} (theirs); "
        f"R_ZG for 3.2-3.7e12 M_sun with Planck rho_L: {(3.2e12/k_pl)**(1/3):.2f}-{(3.7e12/k_pl)**(1/3):.2f} Mpc")
    res["chernin_check"] = {"k_chernin": k_ch, "k_planck": k_pl, "M_upper_planck": k_pl * hi**3,
                            "R_LG_planck_Mpc": [(3.2e12 / k_pl) ** (1 / 3), (3.7e12 / k_pl) ** (1 / 3)]}

    with open(OUT / "sa2_lambda_results.json", "w") as f:
        json.dump(res, f, indent=1, default=float)
    with open(OUT / "sa2_lambda_log.txt", "w") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
