"""K1.sa4 H6 -- order-of-magnitude recurrence and fluctuation times for 1 m^3 of air.

Method (Kac's lemma, Kac 1947): for an ergodic measure-preserving dynamics the
mean return time to a set A is tau_step / mu(A). Taking A = one quantum cell of
the energy shell, mu(A) = 1/Omega = exp(-S/k_B), so
    log10(tau_rec / tau_step) = S / (k_B ln 10)
(+ 3N log10(h / (dx dp)) if "return" means a classical tolerance dx, dp per
degree of freedom instead of one quantum cell; the time unit only adds a few
tens to log10).  Assumes ergodicity, which is not proven for real air.

Standard molar entropies S(298.15 K, 1 bar) from CODATA Key Values for
Thermodynamics (Cox, Wagman, Medvedev 1989): N2 191.609, O2 205.152,
Ar 154.846 J/(K mol). Sackur-Tetrode is used as an independent check for Ar.
Cp values for the small 298.15 -> 293.15 K correction: 29.12 (N2), 29.38 (O2),
20.79 (Ar) J/(K mol) (Ar = 5R/2 exactly for an ideal monatomic gas; N2/O2 values
to verify; their effect on S is < 0.3%).

Run:  .venv/bin/python experiments/k1/sa4_h6_air.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy import constants as C

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

k, h, R, NA = C.k, C.h, C.R, C.N_A
T, p, V = 293.15, 101325.0, 1.0
S298 = {"N2": 191.609, "O2": 205.152, "Ar": 154.846}         # CODATA 1989, J/(K mol), p0 = 1 bar
CP = {"N2": 29.12, "O2": 29.38, "Ar": 2.5 * R}
X = {"N2": 0.7808, "O2": 0.2095, "Ar": 0.0093}                # dry air mole fractions (approx., CO2 dropped)
AGE_UNIVERSE_S = 13.8e9 * 365.25 * 86400                      # Planck 2018 VI: 13.8 Gyr


def molar_S(gas, T, p, x=1.0):
    """ideal-gas molar entropy at T, partial pressure x p"""
    return S298[gas] + CP[gas] * np.log(T / 298.15) - R * np.log(x * p / 1e5)


def sackur_tetrode(m, T, p):
    lam3 = (h * h / (2 * np.pi * m * k * T)) ** 1.5
    return R * (np.log(k * T / (p * lam3)) + 2.5)


def main():
    n = p * V / (k * T)
    nmol = n / NA
    print(f"1 m^3 of air at {T} K, {p:.0f} Pa: n = {n:.4e} molecules = {nmol:.2f} mol")
    st = sackur_tetrode(39.948e-3 / NA, 298.15, 1e5)
    print(f"check: Sackur-Tetrode S(Ar, 298.15 K, 1 bar) = {st:.3f} J/(K mol) vs CODATA {S298['Ar']}")

    S_N2 = nmol * molar_S("N2", T, p)
    Sm_air = sum(X[g] * molar_S(g, T, p, X[g]) for g in X)       # includes the mixing entropy
    S_air = nmol * Sm_air
    for lab, S in (("pure N2", S_N2), ("dry air (N2/O2/Ar, with mixing)", S_air)):
        sk = S / k
        print(f"{lab:32s}: S = {S:8.1f} J/K,  S/k = {sk:.3e},  log10(tau_rec/tau_step) = S/(k ln10) = {sk/np.log(10):.3e}")
    lg = S_air / k / np.log(10)

    # tolerance correction: classical cell dx dp per degree of freedom (3N translational dof)
    m_mol = 28.97e-3 / NA
    p_th = np.sqrt(m_mol * k * T)
    for dx, fp in ((1e-10, 0.1), (1e-9, 0.01), (1e-12, 1.0)):
        corr = 3 * n * np.log10(h / (dx * fp * p_th))
        print(f"   'return' = every molecule within dx={dx:.0e} m and dp={fp:g} p_th: log10 changes by {corr:+.2e}"
              f" -> {lg + corr:.2e}")
    units = {"Planck time": 5.391e-44, "collision time 1e-10 s": 1e-10, "second": 1.0,
             "age of the universe": AGE_UNIVERSE_S}
    for u, s in units.items():
        print(f"   choice of time unit '{u}': shifts log10 tau by {-np.log10(s):+.1f}  (vs {lg:.2e})")
    print(f"=> log10(tau_rec) ~ {lg:.1e} in ANY time unit (P6 predicted ~1e26).  "
          f"Age of the universe = 10^{np.log10(AGE_UNIVERSE_S):.2f} s.")

    # 2% 'un-equalisation' of the cube's energy
    d = 0.02
    print("\nSpontaneous 2% energy excursion of the 1 m^3 cube (exchanging energy with its surroundings):")
    lnP_e3 = -n * d * d / 2
    print(f"  E3c model (relative wobble 1/sqrt(n)): sigma = {1/np.sqrt(n):.2e}; 2% = {d*np.sqrt(n):.1e} sigma;"
          f"  ln P ~ -n d^2/2 = {lnP_e3:.2e}  -> log10 P = {lnP_e3/np.log(10):.2e}")
    f = 5  # diatomic: 3 translational + 2 rotational quadratic dof (vibrations frozen at 293 K)
    for s in (+1, -1):
        lnP = (f * n / 2) * (np.log(1 + s * d) - s * d)
        print(f"  ideal diatomic gas, canonical (sigma = sqrt(2/(5n)) = {np.sqrt(2/(f*n)):.2e}), excursion {s*d:+.0%}: "
              f"ln P = (5n/2)[ln(1+d) - d] = {lnP:.3e} -> log10 P = {lnP/np.log(10):.2e}")
    print(f"  waiting time ~ tau_corr / P: log10(wait) ~ {-lnP_e3/np.log(10):.1e} ... {-lnP/np.log(10):.1e} "
          f"(tau_corr between 1e-10 s and 1e10 s changes this by < 20)")
    # crossover: cube size where a 2% wobble happens once per age of the universe (E3c model)
    for tau0 in (1e-12, 1e-9, 1e-6):
        n_star = 2 * np.log(AGE_UNIVERSE_S / tau0) / d ** 2
        L = (n_star / (n / V)) ** (1 / 3)
        print(f"  a 2% wobble once per age of the universe needs n ~ {n_star:.2e} molecules "
              f"(cube side {L*1e6:.2f} um) if one 'try' takes {tau0:.0e} s")
    n1 = 2 * np.log(1 / 1e-9) / d ** 2
    print(f"  ... once per second: n ~ {n1:.1e};   E3c's 2,500 particles: 2% = {d*np.sqrt(2500):.1f} sigma (all the time)")

    print("\nRecurrence-time table (method; numbers for the first two come from sibling subagents):")
    print(f"  3-mode linear system : quasi-periodic on a torus; return of k relative phases within delta:"
          f" tau ~ T (2 pi/delta)^k  (Kac on the torus, mu(A) = (delta/2 pi)^k)")
    print(f"  FPUT chain           : low energy -> FPU recurrence (near-integrable, short);"
          f" thermalised -> Kac with mu(A) shrinking exponentially in N")
    print(f"  Kac ring N=2000      : exactly N or 2N steps (integrable); Kac-ergodic estimate would be 2^N = 10^602")
    print(f"  1 m^3 air            : log10(tau) ~ {lg:.1e} (any unit); 2% excursion log10(wait) ~ {-lnP_e3/np.log(10):.0e}")


if __name__ == "__main__":
    main()
