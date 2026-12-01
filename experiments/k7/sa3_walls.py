"""K7.sa3 -- B2.3 (sign) and B2.4 (interpretation): does the Casimir force need the walls?

  W1  dilute dielectric walls eps = 1 + chi: P -> -23 hbar c chi^2/(640 pi^2 d^4) (T = 0; pairwise
      Casimir-Polder sum, derived in the report), i.e. P ~ (coupling of wall 1) x (coupling of wall 2)
  W2  plasma walls with omega_p -> 0 at fixed d = 1 um: T = 0 -> P ~ hbar omega_p/d^3 -> 0 (non-retarded
      surface-plasmon limit, coefficient computed here); T = 293 K -> P saturates at the TM n=0 term
      -zeta(3) k_B T/(8 pi d^3): a feature of the LOCAL conductor model (eps(0) = inf for any carrier density)
  W3  which frequencies carry the force: share of P from Matsubara frequencies xi_n < omega_p
  W4  bookkeeping (i) vs (ii): radiation pressure of the zero-point modes inside vs outside ideal plates
      with a cutoff f(lambda omega): each side ~ 1/lambda^4, difference -> -pi^2 hbar c/(240 d^4) for two
      different cutoff shapes
  W5  sign: identical walls attract (R = r^2 >= 0); a TOY Au | bromobenzene-like | silica-like system
      with eps_1 > eps_3 > eps_2 repels (Lifshitz repulsion); sign-change distance
Run:  cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa3_walls.py
Writes experiments/k7/sa3_walls.txt, sa3_walls.json, figures/k7/sa3_walls.png, figures/k7/sa3_sign.png
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import gamma as Gam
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
J = {}


def log(s=""):
    print(s)
    lines.append(s)


def w1_dilute():
    log("W1  dilute dielectric walls, eps = 1 + chi (frequency independent)")
    C = 23 / (640 * np.pi**2)
    log(f"    pairwise Casimir-Polder prediction: -P d^4/(hbar c chi^2) -> 23/(640 pi^2) = {C:.8f}")
    d = 1 * um
    out = []
    for chi in (3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.001, 1e-4):
        m = L.constant_eps(1 + chi)
        P0 = L.lifshitz_T0(d, m, m)
        PT = L.lifshitz_T(d, T, m, m)
        a0 = -P0 * d**4 / (L.HBARC * chi**2)
        aT = -PT * d**4 / (L.HBARC * chi**2)
        out.append(dict(chi=chi, T0=a0, T293=aT, P_over_Pid_T0=P0 / L.P_ideal_T0(d)))
        log(f"    chi = {chi:7.0e}: T=0: -P d^4/(hbar c chi^2) = {a0:.8f} (ratio to 23/640pi^2: {a0/C:.6f});"
            f"  293 K: {aT:.8f};  P/P_id(T=0) = {P0/L.P_ideal_T0(d):.3e}")
    J["dilute"] = out
    return out


def nonret_coeff():
    """P_nr = -(hbar omega_p / (16 sqrt2 pi^2 d^3)) * S,  S = sum_m sqrt(pi) Gamma(2m-1/2)/(m^3 Gamma(2m)).
    From P_nr = -(hbar/(8 pi^2 d^3)) int_0^inf dxi Li3(Delta^2), Delta = (eps-1)/(eps+1) = wp^2/(2 xi^2 + wp^2)
    (c -> infinity: kappa_j = k, r_TM = Delta, r_TE = 0), xi = wp s/sqrt2 and
    int_0^inf (1+s^2)^{-p} ds = (sqrt(pi)/2) Gamma(p-1/2)/Gamma(p)."""
    S = mp.nsum(lambda m: mp.sqrt(mp.pi) * mp.gamma(2 * m - mp.mpf(1) / 2) / (m**3 * mp.gamma(2 * m)), [1, mp.inf])
    return float(S) / (16 * np.sqrt(2) * np.pi**2)


def w2_plasma_to_zero():
    log("\nW2  plasma walls, omega_p -> 0 at fixed d = 1 um")
    d = 1 * um
    cnr = nonret_coeff()
    log(f"    non-retarded limit (omega_p d/c << 1): P_nr = -{cnr:.6f} hbar omega_p / d^3   (derived in script docstring)")
    floor = -Z3 * L.kB * T / (8 * np.pi * d**3)
    log(f"    TM n=0 term (r_TM(0) = 1 for any local conductor): -zeta(3) k_B T/(8 pi d^3) = {floor:.4e} Pa"
        f" = {floor/L.P_ideal_T0(d):.4f} P_id")
    out = []
    for wp in (30, 9.0, 3.0, 1.0, 0.3, 0.1, 0.03, 0.01, 0.003, 0.001, 1e-4):
        m = L.plasma(wp)
        P0 = L.lifshitz_T0(d, m, m)
        PT = L.lifshitz_T(d, T, m, m, split=True)
        Pnr = -cnr * L.hbar * wp * L.EV / d**3
        out.append(dict(wp_eV=wp, wpd_over_c=wp * L.EV * d / L.c, T0=P0 / L.P_ideal_T0(d),
                        T293=PT["total"] / L.P_ideal_T0(d), T293_TM0=PT["TM0"] / L.P_ideal_T0(d),
                        nonret=Pnr / L.P_ideal_T0(d)))
        log(f"    wp = {wp:7.0e} eV (wp d/c = {wp*L.EV*d/L.c:8.2e}): P/P_id  T=0: {P0/L.P_ideal_T0(d):.4e}"
            f" [P/P_nr = {P0/Pnr:.4f}]   293 K: {PT['total']/L.P_ideal_T0(d):.4e}  (of which TM n=0: "
            f"{PT['TM0']/L.P_ideal_T0(d):.4e})")
    J["plasma_to_zero"] = dict(coef_nonret=cnr, TM0_floor_over_Pid=floor / L.P_ideal_T0(d), rows=out)
    return out, cnr, floor / L.P_ideal_T0(d)


def w3_frequencies():
    log("\nW3  which frequencies carry the force (gold, 293 K): share of P from xi_n < omega_p and < 0.2 omega_p")
    xi1 = 2 * np.pi * L.kB * T / L.hbar
    res = []
    for nm in ("plasma", "drude"):
        m = L.gold(nm)
        for dd in (0.01, 0.1, 1.0):
            d = dd * um
            Pt = L.lifshitz_T(d, T, m, m)
            n1 = int(np.floor(L.AU_WP * L.EV / xi1))
            n2 = int(np.floor(0.2 * L.AU_WP * L.EV / xi1))
            P1 = L.lifshitz_T(d, T, m, m, nmax=n1)
            P2 = L.lifshitz_T(d, T, m, m, nmax=n2)
            res.append(dict(model=nm, d_um=dd, share_below_wp=P1 / Pt, share_below_02wp=P2 / Pt))
            log(f"    {nm:6s} d = {dd:5.2f} um: share from xi < omega_p: {P1/Pt:.5f};  from xi < 0.2 omega_p: {P2/Pt:.5f}")
    J["frequencies"] = res


def w4_bookkeeping():
    log("\nW4  reading (i): zero-point radiation pressure inside vs outside ideal plates, cutoff f(lambda omega)")
    log("    p_in  = (hbar c/d) sum_{n>=1} 2 * (k_n^2/4pi) * int_{k_n}^inf f(lambda k) dk,  k_n = n pi/d")
    log("    p_out = same with the n-sum replaced by an integral (free space; = u_vac/3)")
    mp.mp.dps = 50
    PC = -mp.pi**2 / 240               # in units hbar c / d^4, d = 1
    out = []
    for kind in ("exp", "gauss"):
        for lam in (mp.mpf("0.3"), mp.mpf("0.1"), mp.mpf("0.03"), mp.mpf("0.01")):
            a = lam * mp.pi                     # lambda * k_n = a n
            if kind == "exp":
                # int_{k}^inf e^{-lam w} dw = e^{-lam k}/lam
                Sn = mp.exp(-a) * (1 + mp.exp(-a)) / (1 - mp.exp(-a)) ** 3        # sum n^2 e^{-a n}
                In = 2 / a**3
                pref = (mp.pi**2) * 2 / (4 * mp.pi) / lam                          # (k_n^2 = pi^2 n^2), d = 1
            else:
                # int_{k}^inf e^{-(lam w)^2} dw = sqrt(pi)/(2 lam) erfc(lam k)
                Sn = mp.nsum(lambda n: n**2 * mp.erfc(a * n), [1, mp.inf])
                In = 1 / (3 * mp.sqrt(mp.pi) * a**3)
                pref = (mp.pi**2) * 2 / (4 * mp.pi) * mp.sqrt(mp.pi) / (2 * lam)
            p_in, p_out = pref * Sn, pref * In
            diff = p_in - p_out
            out.append(dict(cutoff=kind, lam_over_d=float(lam), p_out=float(p_out), p_in=float(p_in),
                            net=float(diff), net_over_PC_minus1=float(diff / PC - 1)))
            log(f"    {kind:5s} lambda/d = {float(lam):5.2f}: p_out = {float(p_out):.6e}, p_in = {float(p_in):.6e}"
                f" (hbar c/d^4);  p_out/|P_C| = {float(p_out/abs(PC)):.3e};  (p_in - p_out)/P_C - 1 = {float(diff/PC-1):+.3e}")
    log("    -> both sides push outward with ~1/lambda^4; the inside pushes less by exactly pi^2 hbar c/(240 d^4)")
    log("       (cutoff-shape independent as lambda -> 0). Reading (ii) subtracts the same p_out from both sides.")
    J["bookkeeping"] = out


def toy_materials():
    # TOY permittivities (labelled toy; parameter values from memory, to verify -- NOT fitted to data):
    # silica-like: one UV oscillator, n^2 - 1 = 1.10 (n ~ 1.45), w = 13 eV; static value 3.8 via a
    #              low-frequency term seen only at n = 0 (IR phonons omitted on purpose)
    # bromobenzene-like: one UV oscillator, n^2 - 1 = 1.43 (n ~ 1.56), w = 6.5 eV; static 5.4 (n = 0 only)
    sil = L.oscillators("silica-like (toy)", [(1.10, 13.0)], static_extra=3.8 - 2.10)
    bro = L.oscillators("bromobenzene-like (toy)", [(1.43, 6.5)], static_extra=5.4 - 2.43)
    return sil, bro


def w5_sign():
    log("\nW5  sign")
    D, Pm = L.gold("drude"), L.gold("plasma")
    grid = np.logspace(-8, -3, 41)
    mx = max(max(L.lifshitz_T(d, T, D, D), L.lifshitz_T(d, T, Pm, Pm)) for d in grid)
    log(f"    identical gold walls (Drude and plasma), 41 gaps 10 nm..1 mm: max P = {mx:.3e} Pa (< 0: always attractive;"
        f" every Matsubara term has R = r^2 >= 0)")
    sil, bro = toy_materials()
    xi = np.logspace(-3, 2, 6) * L.EV
    log("    toy eps(i xi):   xi[eV]   Au(Drude)    bromobenzene-like   silica-like")
    for x in xi:
        log(f"                   {x/L.EV:8.3f}  {D.eps(np.array([x]))[0]:11.4g}   {bro.eps(np.array([x]))[0]:8.4f}"
            f"           {sil.eps(np.array([x]))[0]:8.4f}")
    xs = np.logspace(-2, 2, 4000) * L.EV
    cross = xs[np.argmax(sil.eps(xs) > bro.eps(xs))]
    log(f"    eps_silica-like > eps_bromobenzene-like above xi* = {cross/L.EV:.3f} eV "
        f"(there the toy ordering eps_Au > eps_3 > eps_2 breaks)")
    ds = np.logspace(np.log10(2e-9), np.log10(5e-6), 70)
    sys_ = {"Au | bromobenzene | silica (toy)": (D, sil, bro),
            "Au | bromobenzene | Au": (D, D, bro),
            "silica | bromobenzene | silica (toy)": (sil, sil, bro),
            "Au | vacuum | silica (toy)": (D, sil, L.vacuum())}
    curves = {}
    for name, (m1, m2, g) in sys_.items():
        P = np.array([L.lifshitz_T(d, T, m1, m2, gap=g) for d in ds])
        curves[name] = P
        sgn = np.sign(P)
        ch = np.where(np.diff(sgn) != 0)[0]
        chs = ", ".join(f"{np.sqrt(ds[i]*ds[i+1])*1e9:.1f} nm" for i in ch) or "none"
        log(f"    {name:38s}: P(10 nm) = {np.interp(1e-8, ds, P):+.3e} Pa, P(100 nm) = {np.interp(1e-7, ds, P):+.3e} Pa,"
            f" P(1 um) = {np.interp(1e-6, ds, P):+.3e} Pa; sign changes at: {chs}")
    # refine the sign change of the repulsive toy
    from scipy.optimize import brentq
    f = lambda d: L.lifshitz_T(d, T, D, sil, gap=bro)
    P = curves["Au | bromobenzene | silica (toy)"]
    i = np.where(np.diff(np.sign(P)) != 0)[0]
    dstar = brentq(f, ds[i[0]], ds[i[0] + 1], xtol=1e-13) if len(i) else None
    if dstar:
        log(f"    toy Au|Br|SiO2: attractive below d* = {dstar*1e9:.2f} nm, repulsive above"
            f" (compare hbar c/(2 sqrt(eps_3) xi*) = {L.HBARC/(2*np.sqrt(bro.eps(np.array([cross]))[0])*cross*L.hbar)*1e9:.1f} nm)")
        r = L.lifshitz_T(1e-7, T, D, sil, gap=bro) / L.lifshitz_T(1e-7, T, D, D, gap=bro)
        log(f"    at 100 nm the repulsion is {abs(r)*100:.1f}% of the Au|Br|Au attraction")
    J["sign"] = dict(max_P_identical=mx, xi_star_eV=cross / L.EV, d_star_nm=dstar * 1e9 if dstar else None)
    return ds, curves, (sil, bro)


def main():
    t0 = time.time()
    log(f"K7.sa3 walls / sign / bookkeeping, T = {T} K")
    dil = w1_dilute()
    pz, cnr, floor = w2_plasma_to_zero()
    w3_frequencies()
    w4_bookkeeping()
    ds, curves, (sil, bro) = w5_sign()

    style()
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax = axs[0]
    wp = np.array([r["wp_eV"] for r in pz])
    ax.plot(wp, [r["T0"] for r in pz], "o-", color=SERIES[0], ms=3, label="plasma walls, T = 0")
    ax.plot(wp, [r["T293"] for r in pz], "s-", color=SERIES[1], ms=3, label="plasma walls, 293 K")
    ax.plot(wp, [r["nonret"] for r in pz], color=SERIES[0], ls=":", lw=1.0,
            label=r"non-retarded limit $\propto\hbar\omega_p/d^3$")
    ax.axhline(floor, color=SERIES[1], ls="--", lw=0.9, label=r"TM $n=0$ term $\zeta(3)k_BT/(8\pi d^3)$")
    ax.axvline(L.AU_WP, color="#c2c2c2", lw=0.8)
    ax.text(L.AU_WP * 1.15, 0.03, "gold", fontsize=7, color="#666666", ha="left")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 2)
    ax.set_xlabel(r"wall plasma frequency $\hbar\omega_p$ (eV)   [d = 1 µm]")
    ax.set_ylabel(r"$P/P_{\rm ideal}(T=0)$")
    ax.set_title("Weaker walls, weaker force")
    ax.legend(loc="lower right")
    ax = axs[1]
    chi = np.array([r["chi"] for r in dil])
    ax.plot(chi, [r["P_over_Pid_T0"] for r in dil], "o-", color=SERIES[2], ms=3, label=r"dielectric walls $\varepsilon=1+\chi$, T = 0")
    C = 23 / (640 * np.pi**2)
    ax.plot(chi, C * chi**2 / (np.pi**2 / 240), color=SERIES[2], ls=":", lw=1.0,
            label=r"pairwise Casimir–Polder: $23\hbar c\chi^2/(640\pi^2 d^4)$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"wall susceptibility $\chi=\varepsilon-1$")
    ax.set_ylabel(r"$P/P_{\rm ideal}$")
    ax.set_title(r"Transparent walls: force $\propto\chi_1\chi_2\to 0$")
    ax.legend(loc="lower right")
    save(fig, "k7/sa3_walls.png")

    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax = axs[0]
    cols = [SERIES[1], SERIES[0], SERIES[2], SERIES[4]]
    for (name, P), col in zip(curves.items(), cols):
        tag = "REPULSIVE" if np.all(P > 0) else ("attractive" if np.all(P < 0) else "sign change")
        ax.plot(ds * 1e9, np.abs(P) / np.abs(L.P_ideal_T0(ds)), color=col, ls="-" if tag != "REPULSIVE" else "--",
                label=f"{name}: {tag}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("gap d (nm)")
    ax.set_ylabel(r"$|P|/|P_{\rm ideal}|$")
    ax.set_ylim(1e-6, 3)
    ax.set_title("Sign is set by the materials (293 K; toy permittivities)")
    ax.legend(loc="lower right", fontsize=7)
    ax = axs[1]
    xs = np.logspace(-3, 2, 300) * L.EV
    ax.plot(xs / L.EV, L.gold("drude").eps(xs), color=SERIES[1], label="Au (Drude)")
    ax.plot(xs / L.EV, bro.eps(xs), color=SERIES[0], label="bromobenzene-like (toy)")
    ax.plot(xs / L.EV, sil.eps(xs), color=SERIES[2], label="silica-like (toy)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"imaginary frequency $\hbar\xi$ (eV)")
    ax.set_ylabel(r"$\varepsilon(i\xi)$")
    ax.set_title(r"Repulsion where $\varepsilon_1>\varepsilon_{\rm gap}>\varepsilon_2$")
    ax.legend(loc="upper right")
    save(fig, "k7/sa3_sign.png")

    log(f"\nruntime {time.time()-t0:.1f} s")
    (HERE / "sa3_walls.txt").write_text("\n".join(lines) + "\n")
    (HERE / "sa3_walls.json").write_text(json.dumps(J, indent=1))


if __name__ == "__main__":
    main()
