"""K7.sa3 -- validation of the Lifshitz code (experiments/k7/sa3_lifshitz.py).

Checks
  V1  ideal metal, T = 0 (2D integral):      P -> -pi^2 hbar c/(240 d^4), F -> -pi^2 hbar c/(720 d^3)
  V2  ideal metal, finite T: quadrature Matsubara code vs an independent image x Matsubara
      double sum (derived here, closed forms of the n-sums; no y-quadrature), and vs the
      low-T / high-T asymptotics
  V3  T -> 0: Matsubara sum -> frequency integral (ideal, plasma; Drude shows an O(T) anomaly)
  V4  plasma model, T = 0, d >> c/omega_p: P/P_ideal vs 1 - 16 delta/(3d) + 24 (delta/d)^2
  V5  convergence in the Matsubara cut (ycut -> n_max) and in the y-quadrature (two rules)
  V6  P = -dF/dd (central differences)
  V7  dimension checks (sympy.physics.units)
Run:  cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa3_validate.py
Writes experiments/k7/sa3_validate.txt
"""
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sa3_lifshitz as L  # noqa: E402

OUT = Path(__file__).resolve().parent / "sa3_validate.txt"
lines = []


def log(s=""):
    print(s)
    lines.append(s)


T = 293.0
um = 1e-6
mp.mp.dps = 30


def P_ideal_doublesum(d, T):
    """Ideal-metal pressure at temperature T, independent route.
    P = -(2 k_B T/pi) sum'_n sum_m int_{a_n}^inf q^2 e^{-2 m q d} dq,  a_n = 2 pi n k_B T/(hbar c)
      = -(2 k_B T/pi) sum_m [ (al^2/be) S2 + (2 al/be^2) S1 + (2/be^3) S0 ],  be = 2 m d, b = al*be,
    S0 = sum'_n e^{-nb} = coth(b/2)/2, S1 = sum n e^{-nb} = 1/(4 sinh^2(b/2)),
    S2 = sum n^2 e^{-nb} = cosh(b/2)/(4 sinh^3(b/2)).  Tail m > M (b_M >= 120): 1/be^3 -> Hurwitz zeta."""
    d = mp.mpf(d)
    al = 2 * mp.pi * mp.mpf(L.kB) * T / mp.mpf(L.HBARC)
    s = mp.mpf(0)
    M = int(mp.ceil(120 / (al * 2 * d)))
    for m in range(1, M + 1):
        be = 2 * m * d
        b = al * be
        sh, ch = mp.sinh(b / 2), mp.cosh(b / 2)
        s += (al**2 / be) * ch / (4 * sh**3) + (2 * al / be**2) / (4 * sh**2) + (2 / be**3) * ch / (2 * sh)
    s += mp.zeta(3, M + 1) / (8 * d**3)
    return float(-(2 * mp.mpf(L.kB) * T / mp.pi) * s)


def main():
    t0 = time.time()
    log("K7.sa3 validation of the Lifshitz code  (T = 293 K unless stated; P < 0 = attraction)")
    log(f"constants: hbar = {L.hbar:.9e} J s, c = {L.c} m/s, k_B = {L.kB:.9e} J/K, 1 eV = {L.EV:.6e} rad/s")
    lT = L.lambda_T(T)
    log(f"lambda_T = hbar c/(k_B T) = {lT/um:.4f} um at T = {T} K")

    # V1 ------------------------------------------------------------------
    log("\nV1  ideal metal, T = 0, 2D (y,u) quadrature vs closed form")
    for d in (0.1 * um, 1 * um, 10 * um):
        for q in (("leg", 16), ("lag", 120)):
            P = L.lifshitz_T0(d, L.ideal(), L.ideal(), quad=q)
            F = L.lifshitz_T0(d, L.ideal(), L.ideal(), quad=q, what="F")
            log(f"  d = {d/um:5.2f} um  rule {q[0]}{q[1]:<4d}  P/P_id - 1 = {P/L.P_ideal_T0(d)-1:+.2e}"
                f"   F/F_id - 1 = {F/L.F_ideal_T0(d)-1:+.2e}")
    # the dimensionless constant itself
    P = L.lifshitz_T0(1.0, L.ideal(), L.ideal())
    log(f"  -P d^4/(hbar c) = {-P/L.HBARC:.12f}   pi^2/240 = {np.pi**2/240:.12f}")

    # V2 ------------------------------------------------------------------
    log("\nV2  ideal metal at T = 293 K: Matsubara+quadrature vs independent double sum; asymptotics")
    log("     d[um]   P_quad [Pa]          P_doublesum [Pa]     rel.diff    P/P_id(T=0)   lowT-asym rel   highT-asym rel")
    z3 = float(mp.zeta(3))
    for dd in (0.05, 0.1, 0.3, 1.0, 2.0, 3.0, 7.81, 10.0, 30.0, 100.0):
        d = dd * um
        Pq = L.lifshitz_T(d, T, L.ideal(), L.ideal())
        Ps = P_ideal_doublesum(d, T)
        lo = L.P_ideal_T0(d) - np.pi**2 * (L.kB * T) ** 4 / (45 * L.HBARC**3)
        hi = -z3 * L.kB * T / (4 * np.pi * d**3)
        log(f"   {dd:7.2f}  {Pq:+.12e}  {Ps:+.12e}  {Pq/Ps-1:+.1e}   {Pq/L.P_ideal_T0(d):10.6f}"
            f"   {Pq/lo-1:+.2e}      {Pq/hi-1:+.2e}")

    # V3 ------------------------------------------------------------------
    log("\nV3  T -> 0 (Matsubara sum -> integral), d = 1 um.  P(T)/P(T=0) - 1")
    d = 1 * um
    mods = [("ideal", L.ideal()), ("plasma", L.gold("plasma")), ("drude", L.gold("drude"))]
    P0 = {nm: L.lifshitz_T0(d, m, m) for nm, m in mods}
    for nm, _ in mods:
        log(f"   T=0 integral  {nm:7s}: P = {P0[nm]:+.10e} Pa   P/P_id = {P0[nm]/L.P_ideal_T0(d):.8f}")
    for TT in (293.0, 30.0, 3.0, 1.0, 0.3):
        row = []
        for nm, m in mods:
            P = L.lifshitz_T(d, TT, m, m)
            row.append(f"{nm} {P/P0[nm]-1:+.3e}")
        lowT = (16 / 3) * (d / L.lambda_T(TT)) ** 4
        log(f"   T = {TT:6.1f} K: " + "   ".join(row) + f"    [ideal low-T theory (16/3)(d/lT)^4 = {lowT:.3e}]")
    log("   (Drude: the TE n=0 term is absent at any T > 0 but present in the T=0 integral -> deviation ~ T;")
    log("    it only disappears when xi_1 << gamma (c/(omega_p d))^2, i.e. at T ~ mK. Known 'Drude anomaly', to verify.)")

    # V4 ------------------------------------------------------------------
    log("\nV4  plasma model T = 0 vs small-delta expansion 1 - 16 delta/(3d) + 24 delta^2/d^2 (delta = c/omega_p;")
    log("    expansion recalled from memory, literature source to verify)")
    delta = L.c / (L.AU_WP * L.EV)
    log(f"    delta = c/omega_p = {delta*1e9:.3f} nm")
    for dd in (1.0, 3.0, 10.0, 30.0):
        d = dd * um
        r = L.lifshitz_T0(d, L.gold("plasma"), L.gold("plasma")) / L.P_ideal_T0(d)
        x = delta / d
        ex = 1 - 16 * x / 3 + 24 * x**2
        log(f"   d = {dd:5.1f} um: P/P_id = {r:.9f}   expansion = {ex:.9f}   diff = {r-ex:+.2e}  (x^3 = {x**3:.1e})")

    # V5 ------------------------------------------------------------------
    log("\nV5  convergence at T = 293 K (relative change vs the reference ycut=80, leg16)")
    for nm in ("drude", "plasma"):
        m = L.gold(nm)
        for dd in (0.01, 0.1, 1.0, 10.0):
            d = dd * um
            ref = L.lifshitz_T(d, T, m, m, split=True)
            a = L.lifshitz_T(d, T, m, m, ycut=60.0)
            b = L.lifshitz_T(d, T, m, m, ycut=100.0)
            q1 = L.lifshitz_T(d, T, m, m, quad=("leg", 24))
            q2 = L.lifshitz_T(d, T, m, m, quad=("lag", 120))
            R = ref["total"]
            log(f"   {nm:6s} d = {dd:5.2f} um  n_max = {ref['nmax']:5d}  P = {R:+.10e} Pa | ycut 60: {a/R-1:+.1e}"
                f"  ycut 100: {b/R-1:+.1e} | leg24: {q1/R-1:+.1e}  lag120: {q2/R-1:+.1e}")

    # V6 ------------------------------------------------------------------
    log("\nV6  P = -dF/dd (central difference, h = 1e-4 d)")
    for nm in ("drude", "plasma"):
        m = L.gold(nm)
        for dd in (0.1, 1.0, 10.0):
            d = dd * um
            h = 1e-4 * d
            Fp = L.lifshitz_T(d + h, T, m, m, what="F")
            Fm = L.lifshitz_T(d - h, T, m, m, what="F")
            P = L.lifshitz_T(d, T, m, m)
            log(f"   {nm:6s} d = {dd:5.2f} um: -dF/dd / P - 1 = {(-(Fp-Fm)/(2*h))/P-1:+.1e}")

    # V7 ------------------------------------------------------------------
    log("\nV7  dimensions (sympy.physics.units)")
    import sympy.physics.units as u
    from sympy.physics.units import convert_to
    hb, cc, kb = u.hbar, u.speed_of_light, u.boltzmann_constant
    dd_, TT_ = u.meter, u.kelvin
    for label, expr, target in (
        ("hbar c / d^4", hb * cc / dd_**4, u.pascal),
        ("k_B T / d^3", kb * TT_ / dd_**3, u.pascal),
        ("k_B T / d^2", kb * TT_ / dd_**2, u.joule / u.meter**2),
        ("(k_B T)^4/(hbar c)^3", (kb * TT_) ** 4 / (hb * cc) ** 3, u.pascal),
        ("G (kg/m^2)^2", u.gravitational_constant * (u.kg / u.m**2) ** 2, u.pascal),
        ("G kg^2 / m^2", u.gravitational_constant * u.kg**2 / u.m**2, u.newton),
        ("R * F_pp (m * J/m^2)", u.m * u.joule / u.m**2, u.newton),
    ):
        val = convert_to(expr, target).evalf(6)
        log(f"   {label:24s} -> {val}")

    # V8 ------------------------------------------------------------------
    log("\nV8  medium in the gap: ideal walls + non-dispersive eps_3 at low T -> P_id/sqrt(eps_3)")
    log("    (light in the gap moves at c/n; T = 1 K, d = 1 um); symmetry P(1,2) = P(2,1) for Au/Si")
    for e3 in (2.25, 4.0):
        P = L.lifshitz_T(1 * um, 1.0, L.ideal(), L.ideal(), gap=L.constant_eps(e3))
        log(f"    eps_3 = {e3}: P/P_id = {P/L.P_ideal_T0(1*um):.10f}   1/sqrt(eps_3) = {1/np.sqrt(e3):.10f}")
    a = L.lifshitz_T(1 * um, T, L.gold("drude"), L.silicon())
    b = L.lifshitz_T(1 * um, T, L.silicon(), L.gold("drude"))
    log(f"    Au/Si vs Si/Au at 1 um, 293 K: rel. diff = {a/b-1:+.1e}")

    log(f"\nruntime {time.time()-t0:.1f} s")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"  -> {OUT}")


if __name__ == "__main__":
    main()
