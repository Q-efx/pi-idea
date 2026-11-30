"""K4.sa3 (H4) - the 1 m^3 cube's ultimate limits.

How many complete ("100%", orthogonal) changes per second can a cube make?

  Margolus-Levitin (ML, Physica D 120, 188 (1998)), single step:
        tau_perp >= h / (4 <E - E0>) = pi*hbar / (2 <E - E0>)
        -> rate <= 2 <E - E0> / (pi*hbar) = 4 <E - E0> / h
  ML, long exact cycle of N orthogonal states (their Eq. 13):
        tau_perp >= (N-1)/N * h / (2 <E - E0>)   -> rate <= 2 <E - E0> / h  (N -> inf)
  Mandelstam-Tamm (MT, J. Phys. USSR 9, 249 (1945)):
        tau_perp >= pi*hbar / (2 dE)              -> rate <= 2 dE / (pi*hbar)
  Bremermann (1962): rate <= m c^2 / h  ("bits per second")
  Bekenstein (PRD 23, 287 (1981)):  I <= 2 pi R E / (hbar c ln 2) bits
  Holographic / black hole:          I <= A / (4 l_P^2 ln 2) bits

Cube variants: (a) 1 m^3 of air, 20 C, 1 atm; (b) 1 m^3 of liquid water, 20 C;
(c) 1 kg of matter. Energy choices: rest energy, nuclear (burn to iron-56),
chemical, thermal energy above the ground state, thermal energy SPREAD.

Run from the project root:  .venv/bin/python experiments/k4/sa3_cube_limits.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy import constants as K
from scipy.special import zeta
from sympy.physics.units import (Dimension, action, energy, length, mass, temperature,
                                 time, amount_of_substance)
from sympy.physics.units.systems.si import dimsys_SI

from common import INK2, SERIES, c, h, hbar, k_B, save, style
import matplotlib.pyplot as plt

G = K.G
N_A = K.N_A
R_gas = K.R
u_kg = K.atomic_mass                                  # kg per u
l_P2 = hbar * G / c**3                                # Planck length squared [m^2]
a_rad = 4 * K.Stefan_Boltzmann / c                    # radiation constant [J m^-3 K^-4]
LN2 = np.log(2)


# ------------------------------------------------------------ dimension checks
def dim_of(d):
    return {str(k.name): v for k, v in dimsys_SI.get_dimensional_dependencies(d).items()}


def check(name, d, target):
    ok = dim_of(d) == dim_of(target)
    print(f"  [dim] {name:58s} {'OK' if ok else 'FAIL'}")
    assert ok, name


def dimension_checks():
    print("=" * 84)
    print("Dimension checks (pi, 2, ln 2 are pure numbers)")
    print("=" * 84)
    E, T, L, M, t = energy, temperature, length, mass, time
    vel = L / t
    kB = E / T
    one = Dimension(1)
    check("ML/MT rate 2E/(pi hbar)  -> 1/s", E / action, 1 / t)
    check("Bremermann m c^2 / h     -> 1/s", M * vel**2 / action, 1 / t)
    check("canonical spread^2  k_B T^2 C_V -> J^2", kB * T**2 * (E / T), E**2)
    check("Bekenstein 2 pi R E/(hbar c) -> 1", L * E / (action * vel), one)
    check("holographic A / l_P^2, l_P^2 = hbar G / c^3 -> 1",
          L**2 / (action * (L**3 / (M * t**2)) / vel**3), one)
    check("collision rate n^2 sigma <v> V -> 1/s", (1 / L**3)**2 * L**2 * vel * L**3, 1 / t)
    check("photon number (k_B T / hbar c)^3 V -> 1", (kB * T / (action * vel))**3 * L**3, one)
    check("radiation energy a T^4 V, a = 4 sigma/c -> J",
          (E / (t * L**2 * T**4)) / vel * T**4 * L**3, E)
    check("entropy bits S / k_B -> 1", (E / T) / kB, one)
    check("molar S * n / k_B -> 1",
          (E / (T * amount_of_substance)) * amount_of_substance / kB, one)
    check("thermal time hbar / (k_B T) -> s", action / (kB * T), t)


# ------------------------------------------------------------ the cube contents
T0, p0, V = 293.15, 101325.0, 1.0                      # 20 C, 1 atm, 1 m^3
R_circ = np.sqrt(3) / 2 * 1.0                          # circumscribing sphere of a 1 m cube

# dry air, mole fractions (standard dry-air composition; CO2 rounded to 420 ppm)
AIR = {  # x, M [g/mol], f (quadratic dof: trans+rot), S0(298.15 K, 1 bar) [J/mol/K], Cp [J/mol/K]
    "N2": dict(x=0.78084, M=28.0134, f=5, S0=191.609, Cp=29.124, atomic=2 * 14.0030740, A=28),
    "O2": dict(x=0.20946, M=31.9988, f=5, S0=205.152, Cp=29.378, atomic=2 * 15.9949146, A=32),
    "Ar": dict(x=0.00934, M=39.948, f=3, S0=154.846, Cp=20.786, atomic=39.9623831, A=40),
    "CO2": dict(x=0.00042, M=44.0095, f=5, S0=213.785, Cp=37.12, atomic=12.0 + 2 * 15.9949146, A=44),
}
_xs = sum(v["x"] for v in AIR.values())
for v in AIR.values():
    v["x"] /= _xs
# vibrational temperatures [K] (hc*nu/k): N2 2359 cm^-1, O2 1580, CO2 667 (x2), 1388, 2349
THETA_VIB = {"N2": [3394.0], "O2": [2273.0], "Ar": [], "CO2": [960.0, 960.0, 1997.0, 3380.0]}

M_FE56 = 55.9349363                                     # atomic mass of 56Fe [u]
M_H1 = 1.00782503


def nuclear_fraction(atomic_mass_u, A):
    """fraction of rest energy released if all nucleons ended as 56Fe (lowest mass per
    nucleon; atomic masses, so electron capture p->n is included; neutrino losses ignored)"""
    return 1 - A * (M_FE56 / 56) / atomic_mass_u


def statistical_entropy_check(T=298.15, p=1e5):
    """Sackur-Tetrode + rigid rotor + harmonic vibration + electronic degeneracy, to
    reproduce the tabulated S0 of N2, O2, Ar (no fitting)."""
    data = {"N2": (28.0134, 2, 2.875, [3394.0], 1), "O2": (31.9988, 2, 2.069, [2273.0], 3),
            "Ar": (39.948, None, None, [], 1)}
    out = {}
    for sp, (M, sigma, th_rot, th_vib, g_el) in data.items():
        m = M * u_kg
        S_tr = R_gas * (np.log((2 * np.pi * m * k_B * T / h**2)**1.5 * k_B * T / p) + 2.5)
        S_rot = 0.0
        if sigma:
            y = th_rot / (3 * T)
            S_rot = R_gas * (np.log(T / (sigma * th_rot)) + np.log1p(y) + 1 - y / (1 + y))
        S_vib = sum(R_gas * (x / np.expm1(x) - np.log1p(-np.exp(-x))) for x in [t / T for t in th_vib])
        S_el = R_gas * np.log(g_el)
        out[sp] = (S_tr + S_rot + S_vib + S_el, AIR[sp]["S0"])
    return out


def air_cube():
    N = p0 * V / (k_B * T0)
    nmol = N / N_A
    M_mean = sum(v["x"] * v["M"] for v in AIR.values())        # g/mol
    m = nmol * M_mean / 1000
    # thermal energy above the ideal-gas ground state (molecules at rest, J=0, v=0)
    f_mean = sum(v["x"] * v["f"] for v in AIR.values())
    E_quad = f_mean / 2 * N * k_B * T0
    E_vib = sum(v["x"] * N * k_B * th / np.expm1(th / T0)
                for sp, v in AIR.items() for th in THETA_VIB[sp])
    E_th = E_quad + E_vib
    # heat capacity at constant volume (vibrational part included, it's tiny)
    Cv_vib = sum(v["x"] * N * k_B * (th / T0)**2 * np.exp(th / T0) / np.expm1(th / T0)**2
                 for sp, v in AIR.items() for th in THETA_VIB[sp])
    Cv = f_mean / 2 * N * k_B + Cv_vib
    # entropy: tabulated S0 corrected to T0 and partial pressure x*p0 (ideal mixture)
    S_molar = sum(v["x"] * (v["S0"] + v["Cp"] * np.log(T0 / 298.15)
                            - R_gas * np.log(v["x"] * p0 / 1e5)) for v in AIR.values())
    S = S_molar * nmol
    # nuclear: mass-weighted fraction released by burning everything to 56Fe
    frac_nuc = sum(v["x"] * v["M"] * nuclear_fraction(v["atomic"], v["A"])
                   for v in AIR.values()) / M_mean
    return dict(name="1 m³ air (20 °C, 1 atm)", N=N, nmol=nmol, m=m, M_mean=M_mean, E_th=E_th,
                E_quad=E_quad, E_vib=E_vib, Cv=Cv, S=S, S_molar=S_molar, frac_nuc=frac_nuc,
                E_chem=0.0, T=T0)


# liquid water at 20 C
RHO_W = 998.207          # kg/m^3 at 20 C (to verify 4th digit)
M_W = 18.01528           # g/mol
CV_W = 4157.0            # J/(kg K) at 20 C (IAPWS-95 value, to verify)
CP_W_0_20 = 4196.0       # J/(kg K), mean c_p between 0 and 20 C (4.2199 -> 4.1818)
S0_W = 69.95             # J/(mol K), liquid, 298.15 K (CODATA key value)
CP_W_MOL = 75.33         # J/(mol K) near 25 C
H_FUS = 6007.0           # J/mol at 273.15 K
S_ICE_CAL = 38.09        # J/(mol K), calorimetric entropy of ice at 273.15 K (Giauque & Stout 1936; to verify)
CP_ICE_273 = 37.8        # J/(mol K), ice Ih at 273 K (to verify)


def ice_enthalpy_0_to_273():
    """H(273.15)-H(0) of ice Ih. If Cp ~ a T^n then S = Cp/n and H = S T n/(n+1).
    n is fixed by the two (remembered, to-verify) numbers Cp(273) and S_cal(273)."""
    n = CP_ICE_273 / S_ICE_CAL
    return S_ICE_CAL * 273.15 * n / (n + 1), n


def water_props(m_kg):
    nmol = m_kg * 1000 / M_W
    H_ice, n_pow = ice_enthalpy_0_to_273()
    e_molar = H_ice + H_FUS + CP_W_0_20 * M_W / 1000 * 20.0       # J/mol above ice at 0 K
    E_th = e_molar * nmol
    Cv = CV_W * m_kg
    S_molar = S0_W + CP_W_MOL * np.log(T0 / 298.15)
    S = S_molar * nmol
    frac_nuc = nuclear_fraction(2 * M_H1 + 15.9949146, 18)
    return dict(nmol=nmol, m=m_kg, E_th=E_th, e_molar=e_molar, H_ice=H_ice, n_pow=n_pow,
                Cv=Cv, S=S, S_molar=S_molar, frac_nuc=frac_nuc, E_chem=0.0, T=T0)


def water_cube():
    d = water_props(RHO_W * V)
    d["name"] = "1 m³ liquid water (20 °C)"
    return d


def one_kg():
    """1 kg: rest energy for any matter; thermal & spread for 1 kg of water at 20 C;
    chemical for 1 kg stoichiometric H2 + O2 (knallgas); nuclear for 1 kg of hydrogen."""
    d = water_props(1.0)
    d["name"] = "1 kg (rest: any; nuclear: hydrogen; thermal: water)"
    dHf_H2O_l = 285.83e3                     # J/mol, -Delta_f H(H2O, l) (CODATA)
    d["E_chem"] = dHf_H2O_l / (M_W / 1000)   # per kg of 2 H2 + O2 mixture (mass conserved)
    d["frac_nuc"] = nuclear_fraction(M_H1, 1)
    return d


# ------------------------------------------------------------ rates
def ml_rate(E):          # single orthogonal step, Margolus-Levitin: 2E/(pi hbar) = 4E/h
    return 2 * E / (np.pi * hbar)


def ml_long(E):          # long cycle of N >> 1 orthogonal states: 2E/h
    return 2 * E / h


def mt_rate(dE):         # Mandelstam-Tamm single step
    return 2 * dE / (np.pi * hbar)


def bremermann(E):
    return E / h


def canonical_spread(T, Cv):
    return np.sqrt(k_B * T**2 * Cv)


def bekenstein_bits(R, E):
    return 2 * np.pi * R * E / (hbar * c * LN2)


def holographic_bits(R):
    return 4 * np.pi * R**2 / (4 * l_P2 * LN2)


def radiation_max_entropy(E, Vol):
    """all energy as black-body photons (r = 2) in volume Vol: T and S (Lloyd's lower
    estimate of the maximum entropy)."""
    T = (E / (a_rad * Vol))**0.25
    S = 4 * E / (3 * T)
    return T, S


# ------------------------------------------------------------ reference processes
D_AIR = 3.7e-10          # m, effective hard-sphere (kinetic) diameter of air molecules (to verify)


def air_collisions(cube):
    n = cube["N"] / V
    m_mol = cube["M_mean"] / 1000 / N_A
    v_mean = np.sqrt(8 * k_B * T0 / (np.pi * m_mol))
    sigma = np.pi * D_AIR**2
    z = np.sqrt(2) * n * sigma * v_mean              # per molecule
    Z = 0.5 * cube["N"] * z                          # pair collisions per second in 1 m^3
    mfp = 1 / (np.sqrt(2) * n * sigma)
    lam_th = h / np.sqrt(2 * np.pi * m_mol * k_B * T0)
    return dict(v_mean=v_mean, z=z, Z=Z, mfp=mfp, lam_th=lam_th)


def thermal_photons(T=T0, Vol=V, area=6.0):
    E = a_rad * T**4 * Vol
    n_gamma = 2 * zeta(3) / np.pi**2 * (k_B * T / (hbar * c))**3
    N_gamma = n_gamma * Vol
    hits = 0.25 * n_gamma * c * area                # photons hitting (black) walls per second
    Cv = 4 * a_rad * T**3 * Vol
    dE = canonical_spread(T, Cv)
    return dict(E=E, N=N_gamma, hits=hits, Cv=Cv, dE=dE)


def fmt(x):
    if x == 0:
        return "0"
    return f"{x:.3g}" if 1e-3 <= abs(x) < 1e4 else f"{x:.3e}"


def main():
    dimension_checks()
    cubes = [air_cube(), water_cube(), one_kg()]
    air, water, kg = cubes

    print("\n" + "=" * 84)
    print("A) Contents of the variants")
    print("=" * 84)
    print(f"  air:   N = {air['N']:.4e} molecules = {air['nmol']:.3f} mol,  M = {air['M_mean']:.3f} g/mol,"
          f"  m = {air['m']:.4f} kg")
    print(f"         thermal (trans+rot) = {air['E_quad']:.1f} J, vib = {air['E_vib']:.3f} J,"
          f"  total <E-E0> = {air['E_th']:.4e} J  (E3: p V/(gamma-1) = {p0*V/0.4:.4e} J)")
    print(f"         C_V = {air['Cv']:.2f} J/K")
    H_ice, npow = ice_enthalpy_0_to_273()
    print(f"  water: m = {water['m']:.3f} kg = {water['nmol']:.1f} mol")
    print(f"         above ice at 0 K: ice 0->273 K {H_ice/1e3:.2f} kJ/mol (Cp ~ T^{npow:.2f})"
          f" + melt {H_FUS/1e3:.3f} + liquid 0->20 C {CP_W_0_20*M_W/1e3*20/1e3:.3f}"
          f" = {water['e_molar']/1e3:.2f} kJ/mol = {water['e_molar']/M_W:.1f} kJ/kg")
    print(f"         <E-E0> = {water['E_th']:.4e} J ; C_V = {water['Cv']:.4e} J/K")
    print(f"  1 kg:  chemical (knallgas 2H2+O2 -> 2H2O(l)) = {kg['E_chem']:.4e} J/kg")

    # --- energies per variant
    rows = []   # (label, key) energy choices
    print("\n" + "=" * 84)
    print("B) Energy choices E and the maximum number of complete changes per second")
    print("   ML single step 2E/(pi hbar) = 4E/h; ML long sequence 2E/h; Bremermann E/h;")
    print("   MT single step 2 dE/(pi hbar) with the canonical spread dE = sqrt(k T^2 C_V)")
    print("=" * 84)
    table = {}
    for cb in cubes:
        E_rest = cb["m"] * c**2
        E_nuc = cb["frac_nuc"] * E_rest
        dE = canonical_spread(cb["T"], cb["Cv"])
        table[cb["name"]] = dict(rest=E_rest, nuc=E_nuc, chem=cb["E_chem"], therm=cb["E_th"], spread=dE)
        print(f"\n  {cb['name']}  (m = {cb['m']:.4g} kg)")
        print(f"    {'energy choice':44s} {'E [J]':>12s} {'ML 4E/h [1/s]':>14s} {'ML long 2E/h':>13s}"
              f" {'Bremermann':>12s}")
        for key, lab in [("rest", "rest energy m c^2 (needs annihilation)"),
                         ("nuc", f"nuclear: all nucleons -> 56Fe ({100*cb['frac_nuc']:.3f}% of mc^2)"),
                         ("chem", "chemical"),
                         ("therm", "thermal <E - E0> (fixed particle content)")]:
            E = table[cb["name"]][key]
            print(f"    {lab:44s} {fmt(E):>12s} {fmt(ml_rate(E)):>14s} {fmt(ml_long(E)):>13s}"
                  f" {fmt(bremermann(E)):>12s}")
        print(f"    {'thermal spread dE = sqrt(k T^2 C_V)  (MT)':44s} {fmt(dE):>12s} {fmt(mt_rate(dE)):>14s}"
              f"   dE/<E-E0> = {dE/cb['E_th']:.2e}")

    # --- Lloyd reproduction
    print("\n" + "=" * 84)
    print("C) Lloyd (2000) 'ultimate laptop', 1 kg in 1 litre: reproduce")
    print("=" * 84)
    E1 = 1.0 * c**2
    print(f"  E = mc^2 = {E1:.5e} J            (Lloyd: 8.9874e16 J)")
    print(f"  2E/(pi hbar) = {ml_rate(E1):.5e} ops/s   (Lloyd: 5.4258e50)")
    print(f"  long-sequence 2E/h = E/(pi hbar) = {ml_long(E1):.4e} /s  (Lloyd: 'half as fast')")
    T_L, S_L = radiation_max_entropy(E1, 1e-3)
    print(f"  photon gas, 1 L: T = {T_L:.3e} K (Lloyd 5.87e8), S = {S_L:.3e} J/K (Lloyd 2.04e8),"
          f" I = {S_L/(k_B*LN2):.3e} bits (Lloyd 2.13e31)")
    print(f"  ops per bit per second = 2E/(pi hbar) / I = {ml_rate(E1)/(S_L/(k_B*LN2)):.2e}  (Lloyd ~1e19)")
    R_s = 2 * G * 1.0 / c**2
    I_bh = 4 * np.pi * G * 1.0**2 / (hbar * c * LN2)
    print(f"  1 kg black hole: R_s = {R_s:.4e} m (Lloyd 1.485e-27), I = {I_bh:.4e} bits (Lloyd 3.827e16)")
    print(f"  Bremermann m c^2/h = {bremermann(E1):.4e} bits/s per kg = {bremermann(E1)/1e3:.4e} per gram"
          f" (Bremermann 1962 quotes <= 2e47 per gram)")
    print(f"  factor ML single step / Bremermann = {ml_rate(E1)/bremermann(E1):.6f}  (= 4 exactly)")
    print(f"  factor ML long sequence / Bremermann = {ml_long(E1)/bremermann(E1):.6f}  (= 2 exactly)")
    print(f"  ML per joule: 2/h = {2/h:.4e} /s (ML abstract: 'about 3e33');"
          f"  4/h = {4/h:.4e} /s")

    # --- information bounds
    print("\n" + "=" * 84)
    print(f"D) Information: Bekenstein (R = sqrt(3)/2 m = {R_circ:.4f} m), holographic, actual entropy")
    print("=" * 84)
    I_holo = holographic_bits(R_circ)
    M_bh = R_circ * c**2 / (2 * G)
    print(f"  holographic bound, sphere R = {R_circ:.4f} m: A/(4 l_P^2 ln2) = {I_holo:.4e} bits")
    print(f"     (a black hole of that radius has M = {M_bh:.3e} kg = {M_bh/5.972e24:.0f} Earth masses;"
          f" Bekenstein with that M = {bekenstein_bits(R_circ, M_bh*c**2):.4e} bits -> equal)")
    for cb in cubes:
        E_rest = cb["m"] * c**2
        I_bek = bekenstein_bits(R_circ, E_rest)
        I_act = cb["S"] / (k_B * LN2)
        Tmax, Smax = radiation_max_entropy(E_rest, V)
        print(f"  {cb['name']:28s} Bekenstein {I_bek:.3e} bits | actual S = {cb['S']:.4e} J/K"
              f" = {I_act:.3e} bits (S_m = {cb['S_molar']:.2f} J/mol/K)"
              f" | all mc^2 as light in 1 m^3: T = {Tmax:.2e} K, {Smax/(k_B*LN2):.2e} bits")
        cb.update(I_bek=I_bek, I_act=I_act, I_rad=Smax / (k_B * LN2))
    print("  (1 kg row: actual entropy is for 1 kg of liquid water at 20 C)")
    print("  check of the tabulated S0 (298.15 K, 1 bar) from statistical mechanics:")
    for sp, (s_calc, s_tab) in statistical_entropy_check().items():
        print(f"     {sp:3s}: Sackur-Tetrode+rotor+vib+el = {s_calc:7.2f} J/mol/K, table {s_tab:7.2f}"
              f"  ({100*(s_calc/s_tab-1):+.2f}%)")

    # --- reference processes
    print("\n" + "=" * 84)
    print("E) Sanity: what actually happens in the cube")
    print("=" * 84)
    col = air_collisions(air)
    print(f"  air: <v> = {col['v_mean']:.1f} m/s, mean free path = {col['mfp']*1e9:.1f} nm,"
          f" collisions per molecule = {col['z']:.3e} /s")
    print(f"       total molecular collisions in 1 m^3 = {col['Z']:.3e} /s")
    print(f"       thermal de Broglie wavelength = {col['lam_th']*1e12:.2f} pm;"
          f" thermal time hbar/(k T) = {hbar/(k_B*T0):.3e} s")
    print(f"       N k T / hbar (every molecule's 'own' change rate, summed) = {air['N']*k_B*T0/hbar:.3e} /s")
    ph = thermal_photons()
    print(f"  thermal light in 1 m^3 at 20 C: E = {ph['E']:.3e} J, N = {ph['N']:.3e} photons,"
          f" C_V = {ph['Cv']:.3e} J/K, dE = {ph['dE']:.3e} J")
    print(f"       wall hits (absorption/emission at black walls) = {ph['hits']:.3e} /s;"
          f" ML 2E/(pi hbar) = {ml_rate(ph['E']):.3e} /s; MT(dE) = {mt_rate(ph['dE']):.3e} /s")
    print("  real computers (rough, order of magnitude only):")
    print("       laptop ~1e12 floating-point ops/s; exascale supercomputer ~1e18 FLOP/s;")
    print("       Lloyd (2000): 'ordinary matter' ultimate computer ~1e40 ops/s")
    print(f"  ratio thermal-ML(air) / collisions = {ml_rate(air['E_th'])/col['Z']:.2e}")

    # ------------------------------------------------------------ figure
    style()
    groups = [("rest", "rest energy mc²\n(only via annihilation)"),
              ("nuc", "nuclear: burn all to iron-56\n(stellar interiors)"),
              ("chem", "chemical\n(1 kg: H₂ + O₂ mixture)"),
              ("therm", "thermal energy above ground state\n⟨E − E₀⟩, Margolus–Levitin"),
              ("spread", "thermal energy spread ΔE\nMandelstam–Tamm")]
    names = [cb["name"] for cb in cubes]
    fig, ax = plt.subplots(figsize=(10.5, 8.2))
    base = 1e8
    bh = 0.24
    yt, yl = [], []
    y = 0.0
    for key, lab in groups:
        ys = []
        for j, nm in enumerate(names):
            E = table[nm][key]
            rate = mt_rate(E) if key == "spread" else ml_rate(E)
            yy = y - (j - 1) * (bh + 0.03)
            ys.append(yy)
            if rate > 0:
                ax.barh(yy, rate - base, left=base, height=bh, color=SERIES[j],
                        label=nm if key == "rest" else None, edgecolor="white", linewidth=0.6)
                ax.text(rate * 1.6, yy, f"{rate:.1e}".replace("e+", "e"), va="center",
                        fontsize=7, color=INK2)
            else:
                ax.text(base * 3, yy, "≈ 0 (already burned / at chemical ground state)", va="center",
                        fontsize=7, color=INK2, style="italic")
        yt.append(y)
        yl.append(lab)
        y -= 1.25
    # reference processes, gray
    refs = [("Bremermann limit, 1 kg (mc²/h)", bremermann(E1)),
            ("Lloyd: ordinary-matter computer, 1 kg (~10⁴⁰)", 1e40),
            ("molecular collisions in 1 m³ air", col["Z"]),
            ("thermal photons hitting the walls\nof a black 1 m³ cube (20 °C)", ph["hits"]),
            ("exascale supercomputer (rough)", 1e18),
            ("laptop (rough)", 1e12)]
    y -= 0.2
    for k, (lab, rate) in enumerate(refs):
        ax.barh(y, rate - base, left=base, height=bh * 1.6, color="#b4b4b4",
                label="actual processes / references" if k == 0 else None,
                edgecolor="white", linewidth=0.6)
        ax.text(rate * 1.6, y, f"{rate:.1e}".replace("e+", "e"), va="center", fontsize=7, color=INK2)
        yt.append(y)
        yl.append(lab)
        y -= 0.55
    ax.set_xscale("log")
    ax.set_xlim(base, 1e57)
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("maximum number of complete (100%, orthogonal) changes per second  [1/s]")
    ax.set_title("How often can a 1 m³ cube change completely? Speed limits for each choice of energy", pad=26)
    ax.legend(loc="lower right", fontsize=8)
    ax.text(0.0, 1.005, "Coloured bars are UPPER LIMITS for a suitably prepared state (Margolus–Levitin 4E/h; spread row: "
            "Mandelstam–Tamm).\nA cube in thermal equilibrium is stationary: its actual rate of complete change is 0.",
            transform=ax.transAxes, fontsize=7.5, color=INK2, va="bottom")
    fig.tight_layout()
    save(fig, "k4/sa3_cube_rates.png")
    return cubes, table


if __name__ == "__main__":
    main()
