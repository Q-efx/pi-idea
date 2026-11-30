"""K6.sa2 / B4a -- exact time-averaged site shares of the strong-coupling linear chain.

Run:  .venv/bin/python experiments/k6/sa2_b4_shares.py      (from the project root; ~5 s)

Model (K1.sa2, experiments/k1/sa2_linear.py, imported, not edited): fixed-end chain,
omega0 = 0, kappa = 1, start x_1 = 1, all other x and all p = 0.  Site energy = own kinetic
energy + 1/2 of each internal spring + ALL of a wall spring (so the E_i sum to H = 1).

Derivation.  Modes phi_k(i) = sqrt(2/(N+1)) sin(i theta_k), theta_k = k pi/(N+1),
omega_k^2 = 2 - 2 cos theta_k.  With A_k = phi_k(1) and B_k = 0 the exact time average is
  <E_i> = sum_k (A_k^2/4) [ omega_k^2 phi_k(i)^2 + phi_k^T M_i phi_k ]
        = (1/(N+1)^2) sum_k g_i(theta_k),
  g_i(t) = sin^2 t [ (2 - 2cos t) sin^2(i t) + spring terms of site i ].
g_i is a cosine polynomial of degree m_max; for m_max < 2(N+1)
  sum_{k=1}^{N} cos(m theta_k) = N (m = 0), -1 (m even), 0 (m odd),
and since g_i(0) = g_i(pi) = 0 this gives sum_k g_i(theta_k) = (N+1) * mean(g_i), i.e.
  (N+1) <s_i> = (1/pi) int_0^pi g_i(t) dt      (independent of N).
"""
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "k1"))
from sa2_linear import chain, initial_state, exact_time_average_shares  # noqa: E402

t = sp.symbols("t", real=True)


def g_site(i, N=None, end=False):
    """g_i(t) for site i (1-based). end=True: site 1 (wall spring fully, + half of spring 1-2)."""
    s = lambda j: sp.sin(j * t)  # noqa: E731
    kin = (2 - 2 * sp.cos(t)) * s(i) ** 2
    if end:
        pot = s(1) ** 2 + sp.Rational(1, 2) * (s(2) - s(1)) ** 2
    else:
        pot = sp.Rational(1, 2) * ((s(i) - s(i - 1)) ** 2 + (s(i + 1) - s(i)) ** 2)
    return sp.sin(t) ** 2 * kin, sp.sin(t) ** 2 * pot


def mean_over_period(expr):
    return sp.nsimplify(sp.integrate(sp.expand(expr), (t, 0, sp.pi)) / sp.pi)


def main():
    print("[1] symbolic means (N-independent values, valid without aliasing)")
    res = {}
    for name, (i, end) in {"site 1": (1, True), "site 2": (2, False), "site 3": (3, False),
                           "site 4": (4, False)}.items():
        kin, pot = g_site(i, end=end)
        mk, mp = mean_over_period(kin), mean_over_period(pot)
        res[name] = mk + mp
        print(f"    {name}: (N+1)<s> = {mk} (kinetic) + {mp} (potential) = {mk + mp}")
    print("    the start shares are s_1(0) = 3/4, s_2(0) = 1/4; total check: 2*(23/16 + 17/16) + (N-4)*1"
          " = N + 1 ->", sp.simplify(2 * (res["site 1"] + res["site 2"]) - 4) == 1)

    print("\n[2] highest harmonic m_max of g_i(t) (aliasing-free if m_max < 2(N+1))")
    z = sp.symbols("z")
    for name, (i, end) in {"site 1": (1, True), "site 2": (2, False), "site i": (5, False)}.items():
        kin, pot = g_site(i, end=end)
        e = sp.expand((kin + pot).rewrite(sp.exp).subs(sp.exp(sp.I * t), z))
        e = sp.expand(sp.together(e))
        num, den = sp.fraction(sp.together(e))
        dpoly = sp.Poly(num, z)
        degs = [m[0] for m in dpoly.monoms()]
        dden = sp.Poly(den, z).degree()
        print(f"    {name} (i={i}): harmonics from {min(degs) - dden} to {max(degs) - dden}")

    print("\n[3] numerical check with K1's exact eigen-solution (experiments/k1/sa2_linear.py)")
    print("     N   (N+1)<s1>          (N+1)<s2>          (N+1)<s3>      max|(N+1)<s_i> - 1| (3<=i<=N-2)")
    for N in (2, 3, 4, 5, 6, 8, 12, 32, 64):
        ch = chain(N, 0.0, 1.0)
        x0, p0 = initial_state(ch, "site1")
        sbar, _ = exact_time_average_shares(ch, x0, p0)
        v = (N + 1) * sbar
        mid = np.max(np.abs(v[2:N - 2] - 1)) if N >= 5 else float("nan")
        s3 = v[2] if N >= 3 else float("nan")
        f1 = Fraction(v[0]).limit_denominator(200)
        f2 = Fraction(v[1]).limit_denominator(200)
        print(f"    {N:3d}  {v[0]:.15f} ({f1})  {v[1]:.15f} ({f2})  {s3:.12f}   {mid:.1e}")
    print("    (23/16 = 1.4375, 17/16 = 1.0625)")


if __name__ == "__main__":
    main()
