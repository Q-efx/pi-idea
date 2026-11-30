"""K8.sa1 / A2: K5's light-speed ring + string binder, now with its OWN electromagnetic stresses.

K5 toy (constraint_map.py, a4_stresses.py): energy E_n circulates at c on a ring of radius R and carries
the charge q (a null current); a static, uncharged string binder with tension tau = energy density
(dominant-energy-condition limit, a Nambu-Goto-like string) holds it. Without fields: 2 pi R tau = E_n,
E = 2 E_n, L = E_n R / c, mu = q c R / 2  ->  with E = m c^2, L = hbar/2:  R = lambda_bar_C, g = 2.

Here the ring is a torus of minor radius a (charge either on the tube SURFACE or UNIFORM in the tube,
null energy distributed like the charge). Added: Coulomb energy U_E, magnetic energy U_B, field angular
momentum L_f, EM stresses (hoop forces; the cross-section 'pinch' cancels for a null current, E = cB).
Conditions:
  von Laue in-plane  int(T^xx + T^yy) = 0:  E_n - 2 pi R tau + T_p = 0,  T_p = int(T^xx+T^yy)_EM
  von Laue out of plane                     int T^zz_EM = T_z  must be balanced by matter (reported)
  tracelessness of the EM stress tensor:    T_p = U_E + U_B - T_z
  virial for fields:                        int T^ij_EM = int x^i f^j  (f = force density on charges)
  totals: E = E_n + 2 pi R tau + U_E + U_B,  L = E_n <r>_E / c + L_f,  mu = q c <r>_q / 2
Impose E = m c^2 and L = hbar/2 and solve (linear in E_n, R at fixed a/R).
Thin-wire closed forms (K5 a3; Jackson-type thin-loop results): with Lam = ln(8R/a), delta = 0 (surface)
or 1/4 (uniform):  U_E = (alpha hbar c / 2 pi R)(Lam + delta), U_B = (alpha hbar c / 2 pi R)(Lam - 2 + delta),
L_f = 2 U_B R / c, T_z -> 0.  =>  g = 2 + 4 alpha/pi exactly (the logs cancel).
Finite a/R: exact ring-ring kernels summed over a filament discretisation of the cross-section
(geometric-mean-distance self terms, checked by Monte Carlo in the report), forces from the exact
elliptic-integral ring fields of experiments/k5/rings/a3_self_fields.py.

Run from the project root:  .venv/bin/python experiments/k8/sa1_a2_selfstress.py
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.special import ellipe, ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "k5" / "rings"))
from common import alpha  # noqa: E402
from a3_self_fields import ring_fields as ring_fields_SI  # noqa: E402

LOG = []


def out(s=""):
    print(s)
    LOG.append(s)


# natural units: hbar = c = m = 1, q = 1, q^2/(4 pi eps0) = alpha. Lengths in lambda_bar_C.
def ring_fields_nat(rho, z, R, w):
    """E_rho, E_z, cB_rho, cB_z of a ring (radius R, charge fraction w, null current) in units where
    q/(4 pi eps0) = 1 (multiply products of two charges by alpha)."""
    # SI call with eps0, mu0 such that q/(4 pi eps0) = 1 and mu0 I/(2 pi) * c = ... : use the SI routine
    # with q = 4 pi eps0 w (so the Coulomb prefactor is w) and I = q c/(2 pi R) -> cB prefactor = w/(pi R)
    from scipy.constants import epsilon_0 as e0, c as cc
    q = 4 * np.pi * e0 * w
    I = q * cc / (2 * np.pi * R)
    Er, Ez, Br, Bz = ring_fields_SI(rho, z, R, q, I)
    return Er, Ez, cc * Br, cc * Bz


def gmd_rect(p, q):
    return np.exp(np.log(np.hypot(p, q)) - (p / q) ** 2 / 6 * np.log(np.hypot(1, q / p))
                  - (q / p) ** 2 / 6 * np.log(np.hypot(1, p / q))
                  + 2 / 3 * (p / q) * np.arctan(q / p) + 2 / 3 * (q / p) * np.arctan(p / q) - 25 / 12)


def filaments(R, a, kind, n_th=192, n_s=16):
    """Filament positions (r, z), weights w (sum 1, uniform surface/volume charge density) and GMD b."""
    if kind == "surface":
        th = (np.arange(n_th) + 0.5) * 2 * np.pi / n_th
        r = R + a * np.cos(th)
        z = a * np.sin(th)
        w = r / r.sum()                                  # area element ~ r dtheta
        b = np.full_like(r, 2 * np.pi * a / n_th * np.exp(-1.5))
    else:
        se = np.linspace(0, a, n_s + 1)
        sc = 0.5 * (se[1:] + se[:-1])
        ds = se[1] - se[0]
        th = (np.arange(n_th) + 0.5) * 2 * np.pi / n_th
        S, TH = np.meshgrid(sc, th, indexing="ij")
        r = (R + S * np.cos(TH)).ravel()
        z = (S * np.sin(TH)).ravel()
        area = (S * ds * 2 * np.pi / n_th).ravel()
        w = area * r
        w = w / w.sum()
        b = gmd_rect(np.full_like(S, ds), S * 2 * np.pi / n_th).ravel()
    return r, z, w, b


def em_quantities(R, a, kind, return_force=False, **kw):
    """U_E, U_B (units alpha), L_f (units alpha), T_z (units alpha), <r>_q, using exact coaxial-ring kernels.
    All energies in units of alpha * (q^2/(4 pi eps0) = alpha) with hbar = c = 1."""
    r, z, w, b = filaments(R, a, kind, **kw)
    ri, rj = r[:, None], r[None, :]
    dz = z[:, None] - z[None, :]
    P2 = (ri + rj) ** 2 + dz**2
    m = 4 * ri * rj / P2
    np.fill_diagonal(m, 0.5)                      # placeholder, diagonal replaced below
    K, E = ellipk(m), ellipe(m)
    Pij = (2 / np.pi) * K / np.sqrt(P2)          # potential coefficient (q/(4 pi eps0) = 1 units)
    k = np.sqrt(m)
    Mhat = np.sqrt(ri * rj) * ((2 / k - k) * K - 2 / k * E)   # M = mu0 * Mhat
    # self terms with geometric mean distance b
    Pii = np.log(8 * r / b) / (np.pi * r)
    Mii = r * (np.log(8 * r / b) - 2)
    np.fill_diagonal(Pij, Pii)
    np.fill_diagonal(Mhat, Mii)
    WW = w[:, None] * w[None, :]
    UE = 0.5 * np.sum(WW * Pij)
    UB = 0.5 * np.sum(WW * Mhat / (np.pi * ri * rj))
    Lf = np.sum(WW * Mhat / (np.pi * rj))         # sum_i q_i Phi_i / (2 pi)
    # z-virial: T_z = sum_i z_i F^z_i, F^z_i = q_i (E_z - c B_rho) from all other filaments
    Tz = 0.0
    Fr = np.zeros_like(r)                        # radial force on each filament from all others
    for j in range(len(r)):
        Er, Ez, cBr, cBz = ring_fields_nat(np.delete(r, j), np.delete(z, j) - z[j], r[j], w[j])  # source ring at z_j
        Tz += np.sum(np.delete(w, j) * np.delete(z, j) * (Ez - cBr))
        Fr[np.arange(len(r)) != j] += np.delete(w, j) * (Er + cBz)
    # self hoop force of each filament (electric = magnetic for a null current, both outward)
    Fself = w**2 * (np.log(8 * r / b) - 1) / (np.pi * r**2)
    Tp_force = np.sum(r * (Fr + Fself))          # int r_perp f^rho  (= int (T^xx + T^yy)_EM by the virial)
    rq = np.sum(w * r)
    if return_force:
        return UE, UB, Lf, Tz, rq, Tp_force
    return UE, UB, Lf, Tz, rq


def solve_toy(R0, UE0, UB0, Lf, Tz0, rq0, include_z_binder=False):
    """Shape fixed (a/R); energies scale 1/R, L_f is scale-free. Returns R, E_n, string energy, g, ..."""
    # x = R/R0. Unknowns E_n, x. Units hbar = c = m = 1.
    UE1, UB1, Tz1 = alpha * UE0 * R0, alpha * UB0 * R0, alpha * Tz0 * R0      # times 1/R
    Lf1 = alpha * Lf
    rho = rq0 / R0                                   # <r>_q / R  (= <r>_E / R)
    # E: 2 E_n + (U_E + U_B + T_p [+ |T_z|])/R = 1 ; T_p = U_E + U_B - T_z
    extra = abs(Tz1) if include_z_binder else 0.0
    S1 = UE1 + UB1 + (UE1 + UB1 - Tz1) + extra
    # L: E_n rho R + Lf = 1/2  with E_n = (1 - S1/R)/2  ->  rho R/2 - rho S1/2 + Lf = 1/2
    R = (0.5 - Lf1 + 0.5 * rho * S1) / (0.5 * rho)
    En = 0.5 * (1 - S1 / R)
    string = En + (UE1 + UB1 - Tz1) / R
    mu = 0.5 * rho * R
    L = En * rho * R + Lf1
    E = En + string + (UE1 + UB1) / R + extra / R
    g = 2 * E * mu / L
    return dict(R=R, En=En, string=string, UE=UE1 / R, UB=UB1 / R, Lf=Lf1, Tz=Tz1 / R, mu=mu, L=L, E=E, g=g,
                phase_circ=En * 2 * np.pi * R / np.pi)     # E_n * T_trip / hbar in units of pi


def thin_closed(Lam, delta):
    """Thin-wire closed forms at R (per alpha/R) and the resulting g."""
    uE = (Lam + delta) / (2 * np.pi)
    uB = (Lam - 2 + delta) / (2 * np.pi)
    lf = 2 * uB
    # solve: R = (0.5 - alpha lf + 0.5 S1)/(0.5), S1 = alpha (2 uE + 2 uB)
    S1 = alpha * (2 * uE + 2 * uB)
    R = (0.5 - alpha * lf + 0.5 * S1) / 0.5
    return R, 2 * R


def check_Tz_line_source():
    """K5-style check: int T^zz of the line-source field outside the tube s > a  ->  0 as a -> 0."""
    from scipy.constants import epsilon_0 as e0, mu_0 as mu0, c as cc
    R = 1.0
    q = 4 * np.pi * e0
    I = q * cc / (2 * np.pi * R)

    def gl(a_, b_, n):
        x, wq = np.polynomial.legendre.leggauss(n)
        return 0.5 * (b_ - a_) * x + 0.5 * (b_ + a_), 0.5 * (b_ - a_) * wq
    res = []
    for aw in (1e-1, 1e-2, 1e-3, 1e-4):
        edges = [np.log(aw), np.log(0.5 * R), np.log(0.999 * R), np.log(1.001 * R), np.log(2 * R),
                 np.log(20 * R), np.log(1e4 * R)]
        Tzz = UEM = 0.0
        for t0, t1 in zip(edges[:-1], edges[1:]):
            ts, wt = gl(t0, t1, 160)
            for t, w_t in zip(ts, wt):
                s = np.exp(t)
                thb = np.pi if s <= R else np.arccos(-R / s)
                th, wth = gl(-thb, thb, 256)
                rho = R + s * np.cos(th)
                z = s * np.sin(th)
                Er, Ez, Br, Bz = ring_fields_SI(rho, z, R, q, I)
                dV = 2 * np.pi * rho * s * (s * w_t) * wth
                tzz = 0.5 * e0 * (Er**2 - Ez**2) + (Br**2 - Bz**2) / (2 * mu0)
                Tzz += np.sum(tzz * dV)
                UEM += np.sum((0.5 * e0 * (Er**2 + Ez**2) + (Br**2 + Bz**2) / (2 * mu0)) * dV)
        # tail beyond 1e4 R: Coulomb monopole, int T^zz = (1/3) U_tail, U_tail = q^2/(8 pi eps0 r)
        Utail = q**2 / (8 * np.pi * e0 * 1e4 * R)
        Tzz += Utail / 3
        UEM += Utail
        res.append((aw, Tzz, UEM))
    return res


def main():
    t0 = time.time()
    out("=" * 92)
    out("A2  self-stressed charged light ring (K5 toy + own EM fields), hbar = c = m = 1, alpha = %.9f" % alpha)
    out("=" * 92)
    out("Baseline (alpha -> 0): R = 1 lambda_bar_C, E_n = E/2, string energy = E/2, g = 2.")
    out("\n(1) thin-wire closed forms (logs cancel):")
    for kind, delta in (("surface", 0.0), ("uniform", 0.25)):
        for aR in (1e-1, 1e-2, 1e-3, alpha, 1e-6, 1e-12):
            Lam = np.log(8 / aR)
            R, g = thin_closed(Lam, delta)
            out(f"  {kind:7s} a/R = {aR:8.2e} (ln 8R/a = {Lam:6.2f}): R = {R:.9f}, g = {g:.9f},"
                f" g - 2 = {g-2:.9f}   (4 alpha/pi = {4*alpha/np.pi:.9f})")
    out(f"  -> g = 2 + 4 alpha/pi = {2+4*alpha/np.pi:.9f} for every a/R and both distributions (thin limit);")
    out(f"     (g - 2)/2 = 2 alpha/pi = {2*alpha/np.pi:.6f}; Schwinger alpha/2pi = {alpha/(2*np.pi):.6f}"
        f" (ratio {4:.0f}); different mechanism, see report.")

    out("\n(2) int T^zz_EM of the line-source field outside the tube (s > a), in units of U_EM:")
    for aw, Tzz, UEM in check_Tz_line_source():
        out(f"  a/R = {aw:7.1e}: int T^zz = {Tzz/UEM:+.3e} U_EM  (U_EM = {UEM:.4e} SI)")
    out("  -> -> 0 as a -> 0: no cross-section binder needed at leading order (local E = cB).")

    out("\n(3) finite a/R: filament discretisation, exact ring-ring kernels (units alpha, R = 1):")
    hdr = (f"  {'kind':7s} {'a/R':>7s} | {'U_E':>9s} {'thin':>9s} | {'U_B':>9s} {'thin':>9s} | {'L_f':>9s}"
           f" {'2U_B R':>9s} | {'T_z':>10s} | {'<r>_q/R':>9s} || {'g':>11s} {'g-2-4a/pi':>11s} {'+z-binder':>11s}")
    out(hdr)
    rows = []
    for kind in ("surface", "uniform"):
        delta = 0.0 if kind == "surface" else 0.25
        for aR in (0.3, 0.1, 0.03, 0.01, 0.003):
            kw = dict(n_th=192) if kind == "surface" else dict(n_th=72, n_s=14)
            UE, UB, Lf, Tz, rq = em_quantities(1.0, aR, kind, **kw)
            Lam = np.log(8 / aR)
            tUE, tUB = (Lam + delta) / (2 * np.pi), (Lam - 2 + delta) / (2 * np.pi)
            sol = solve_toy(1.0, UE, UB, Lf, Tz, rq)
            solz = solve_toy(1.0, UE, UB, Lf, Tz, rq, include_z_binder=True)
            rows.append((kind, aR, UE, UB, Lf, Tz, rq, sol["g"], solz["g"]))
            out(f"  {kind:7s} {aR:7.3f} | {UE:9.5f} {tUE:9.5f} | {UB:9.5f} {tUB:9.5f} | {Lf:9.5f} {2*UB:9.5f} |"
                f" {Tz:+10.2e} | {rq:9.6f} || {sol['g']:11.8f} {sol['g']-2-4*alpha/np.pi:+11.2e}"
                f" {solz['g']-2-4*alpha/np.pi:+11.2e}")
    # resolution check
    out("\n  resolution check (a/R = 0.1):")
    for kind, kws in (("surface", (dict(n_th=96), dict(n_th=192), dict(n_th=384))),
                      ("uniform", (dict(n_th=48, n_s=10), dict(n_th=72, n_s=14), dict(n_th=96, n_s=20)))):
        for kw in kws:
            UE, UB, Lf, Tz, rq = em_quantities(1.0, 0.1, kind, **kw)
            sol = solve_toy(1.0, UE, UB, Lf, Tz, rq)
            out(f"    {kind:7s} {str(kw):28s}: U_E = {UE:.6f}, U_B = {UB:.6f}, L_f = {Lf:.6f}, T_z = {Tz:+.3e},"
                f" g - 2 - 4alpha/pi = {sol['g']-2-4*alpha/np.pi:+.3e}")

    out("\n  in-plane virial from the forces: sum_i r_i F^rho_i (mutual + self hoop) vs U_E + U_B - T_z:")
    for kind, aR in (("surface", 0.1), ("surface", 0.01), ("uniform", 0.1), ("uniform", 0.01)):
        kw = dict(n_th=192) if kind == "surface" else dict(n_th=72, n_s=14)
        UE, UB, Lf, Tz, rq, Tpf = em_quantities(1.0, aR, kind, return_force=True, **kw)
        out(f"    {kind:7s} a/R = {aR:5.2f}: force virial = {Tpf:.6f}, trace route = {UE+UB-Tz:.6f}"
            f"  (rel. diff {(Tpf-(UE+UB-Tz))/(UE+UB):+.1e})")
    out("  -> local hoop-force balance and the von Laue condition are the same equation (as they must be).")

    out("\n(4) the solved toy at a/R = 0.01, surface (units m c^2, hbar, lambda_bar_C):")
    UE, UB, Lf, Tz, rq = em_quantities(1.0, 0.01, "surface", n_th=192)
    s = solve_toy(1.0, UE, UB, Lf, Tz, rq)
    out(f"  R = {s['R']:.6f}, circulating E_n = {s['En']:.6f}, string = {s['string']:.6f}, U_E = {s['UE']:.6f},"
        f" U_B = {s['UB']:.6f}  (sum {s['En']+s['string']+s['UE']+s['UB']:.6f})")
    out(f"  L = {s['L']:.6f} (field part L_f = {s['Lf']:.6f}), mu = {s['mu']:.6f} (mu_B = 0.5), g = {s['g']:.8f}")
    out(f"  circulating energy now turns {s['phase_circ']:.5f} pi per trip (pi without fields); total energy"
        f" {s['E']*2*np.pi*s['R']/np.pi:.5f} pi")
    out("  hoop forces (thin wire, per unit length, units alpha/R^2 x lambda^2-normalised): electric and magnetic")
    out("  hoop forces are equal, (q/2piR)^2/(4 pi eps0 R) (ln 8R/a - 1) each, both outward; the pinch across")
    out("  the wire cancels (E = cB for a null current); local hoop balance = von Laue in-plane (checked analytically).")
    out(f"\n  runtime {time.time()-t0:.1f} s")
    (HERE / "sa1_a2_selfstress_log.txt").write_text("\n".join(LOG) + "\n")
    np.savetxt(HERE / "sa1_a2_selfstress_table.csv",
               np.array([[0 if r[0] == "surface" else 1, *r[1:]] for r in rows]), delimiter=",",
               header="kind(0=surface,1=uniform),a_over_R,U_E_per_alpha,U_B_per_alpha,L_f_per_alpha,T_z_per_alpha,"
                      "r_q_over_R,g,g_with_z_binder", comments="", fmt="%.10g")


if __name__ == "__main__":
    main()
