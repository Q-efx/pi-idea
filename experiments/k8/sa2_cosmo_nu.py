"""K8.sa2 B3: the cosmic cube ledger with massive neutrinos, and a fixed (bound) cube.

Same flat LambdaCDM inputs as K2 (experiments/k2/sa4_cosmo/cosmo_cube.py: H0 = 67.4 km/s/Mpc,
Omega_m = 0.315, T_CMB = 2.7255 K, N_eff = 3.046), now with three neutrino mass states
m = 0, sqrt(dm21^2), sqrt(dm31^2) (minimal normal ordering; dm21^2 = 7.4e-5 eV^2,
dm31^2 = 2.51e-3 eV^2: oscillation values from memory, TO VERIFY), each a Fermi-Dirac relic
(nu + nubar, g = 2) with temperature T_nu0 = (4/11)^(1/3) (N_eff/3)^(1/4) T_CMB (so that the
relativistic density matches N_eff; a convention, to verify against CLASS's T_ncdm).

  rho_nu c^2 = g/(2 pi^2) (k T_nu)^4/(hbar c)^3 F_rho(x),   p_nu = g/(2 pi^2) (...) F_p(x),
  x = m c^2/(k T_nu),  T_nu = T_nu0/a,
  F_rho = int q^2 sqrt(q^2+x^2)/(e^q+1) dq,  F_p = int q^4 / (3 sqrt(q^2+x^2)(e^q+1)) dq,
  rest-mass part n m c^2 with F_n = int q^2/(e^q+1) = (3/2) zeta(3).

Two conventions: (A) Omega_cb = 0.315 cold matter, nu on top; (B) Omega_m,total = 0.315 today
INCLUDING the massive nu (Planck-like; to verify).  Lambda fixes flatness in both.
Ledgers (dimensionless u = rho/rho_crit0, energies in J for a 1 m^3 cube):
  comoving cube V = a^3 m^3:   E_i(a) - E_i(a_s) + int p_i dV = 0
  fixed ('bound') cube V = 1 m^3: E_i(a) - E_i(a_s) + int 3 H (rho_i c^2 + p_i) V dt = 0
      (enthalpy carried out through the walls by the Hubble flow v = H r; Newtonian, H L/c ~ 1e-26)
Run: .venv/bin/python experiments/k8/sa2_cosmo_nu.py     (~30 s)
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy import constants as K
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import zeta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import style, save, SERIES, c, k_B, hbar  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
PI = np.pi
G = K.G
AU = 149597870700.0
MPC = 1e6 * 648000.0 / PI * AU
GYR = 1e9 * 365.25 * 86400.0
H0_KMS, OM, T_CMB, N_EFF = 67.4, 0.315, 2.7255, 3.046
H0 = H0_KMS * 1e3 / MPC
U_CRIT = 3 * H0 ** 2 / (8 * PI * G) * c ** 2
A_RAD = PI ** 2 * k_B ** 4 / (15 * hbar ** 3 * c ** 3)
OG = A_RAD * T_CMB ** 4 / U_CRIT                              # photons
ONU1 = (N_EFF / 3) * (7 / 8) * (4 / 11) ** (4 / 3) * OG          # one massless nu species
KT_NU0 = k_B * T_CMB * (4 / 11) ** (1 / 3) * (N_EFF / 3) ** 0.25 / K.e   # eV
MASSES = np.array([0.0, np.sqrt(7.4e-5), np.sqrt(2.51e-3)])      # eV (to verify)
F0 = 7 * PI ** 4 / 120
FN = 1.5 * zeta(3)


def fd(q):
    return np.exp(-q) / (1 + np.exp(-q))


def Frho(x):
    return quad(lambda q: q * q * np.sqrt(q * q + x * x) * fd(q), 0, np.inf, epsabs=0, epsrel=1e-13,
                limit=200)[0]


def Fp(x):
    return quad(lambda q: q ** 4 / (3 * np.sqrt(q * q + x * x)) * fd(q), 0, np.inf, epsabs=0,
                epsrel=1e-13, limit=200)[0]


# spline tables in ln x for the Friedmann integrals (direct quad is used for the ledger checks)
lx = np.linspace(-20, 12, 2401)
tabR = CubicSpline(lx, np.log([Frho(np.exp(v)) for v in lx]))
tabP = CubicSpline(lx, np.log([Fp(np.exp(v)) for v in lx]))


def nu_u(a, m, exact=False):
    """(u, p, u_rest) of one species in units of rho_crit0 c^2 at scale factor a."""
    x = m * a / KT_NU0
    if m == 0:
        return ONU1 / a ** 4, ONU1 / (3 * a ** 4), 0.0
    if exact:
        fr, fp = Frho(x), Fp(x)
    else:
        fr = F0 if x < np.exp(-20) else float(np.exp(tabR(np.log(x))))
        fp = F0 / 3 if x < np.exp(-20) else float(np.exp(tabP(np.log(x))))
    return ONU1 * fr / F0 / a ** 4, ONU1 * fp / F0 / a ** 4, ONU1 * x * FN / F0 / a ** 4


def hdr(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


hdr("Inputs")
print(f"  rho_crit c^2 = {U_CRIT:.5e} J/m^3; Omega_gamma = {OG:.5e}; one massless nu species "
      f"{ONU1:.5e}")
print(f"  k T_nu0 = {KT_NU0:.5e} eV (T_nu0 = {KT_NU0 * K.e / k_B:.4f} K); masses (eV) = {MASSES}")
onu_today = [nu_u(1.0, m, exact=True)[0] for m in MASSES]
h = H0_KMS / 100
print(f"  Omega_nu today per species: {onu_today}; massive sum {sum(onu_today[1:]):.5e}; "
      f"check sum(m)/(93.14 eV h^2) = {MASSES.sum() / 93.14 / h ** 2:.5e} (to verify)")
n_nu = 2 * 3 * zeta(3) / (4 * PI ** 2) * (KT_NU0 * K.e / (hbar * c)) ** 3   # g=2 per species
print(f"  relic nu + nubar number density per species today: {n_nu / 1e6:.2f} per cm^3")

hdr("R1: equation of state w = p/(rho c^2) of the massive states")
for m in MASSES[1:]:
    f = lambda la: nu_u(np.exp(la), m)[1] / nu_u(np.exp(la), m)[0] - 1 / 6
    la = brentq(f, -12, 2)
    print(f"  m = {m:.4f} eV: w = 1/6 at z = {np.exp(-la) - 1:.1f};  w today = "
          f"{nu_u(1.0, m)[1] / nu_u(1.0, m)[0]:.3e}; rest-mass share today = "
          f"{nu_u(1.0, m)[2] / nu_u(1.0, m)[0]:.5f}")


def model(conv):
    om_nu_massive = sum(onu_today[1:])
    ocb = OM if conv == "A" else OM - om_nu_massive
    ol = 1 - ocb - OG - sum(onu_today)
    return ocb, ol


def hubble(a, ocb, ol, massive=True):
    u = ocb / a ** 3 + OG / a ** 4 + ol
    if massive:
        u += sum(nu_u(a, m)[0] for m in MASSES)
    else:
        u += 3 * ONU1 / a ** 4
    return np.sqrt(u)


hdr("R4, R6: age and radiation-matter equality")
# K2 reference (massless nu, Omega_m = 0.315 cold): reproduce its numbers with this code
olk2 = 1 - OM - OG - 3 * ONU1
age_k2 = quad(lambda la: 1 / hubble(np.exp(la), OM, olk2, massive=False), -40, 0, epsabs=0,
              epsrel=1e-12, limit=400)[0] / H0 / GYR
zeq_k2 = 1 / brentq(lambda a: OM / a ** 3 - OG / a ** 4 - 3 * ONU1 / a ** 4, 1e-6, 1) - 1
print(f"  K2 setting (massless nu) with this code: age {age_k2:.4f} Gyr, z_eq {zeq_k2:.1f} "
      f"(K2 reported 13.7907 Gyr, 3419)")
res = {}
for conv in ("A", "B"):
    ocb, ol = model(conv)
    age = quad(lambda la: 1 / hubble(np.exp(la), ocb, ol), -40, 0, epsabs=0, epsrel=1e-12,
               limit=400)[0] / H0 / GYR
    zeq = 1 / brentq(lambda a: ocb / a ** 3 - OG / a ** 4 - sum(nu_u(a, m)[0] for m in MASSES),
                     1e-6, 1) - 1
    res[conv] = (ocb, ol, age, zeq)
    print(f"  ({conv}) Omega_cb = {ocb:.6f}, Omega_Lambda = {ol:.6f}: age {age:.4f} Gyr "
          f"({(age - age_k2) * 1e3:+.1f} Myr vs K2), z_eq (cold = gamma + all nu) = {zeq:.1f}")
print("  Planck 2018 VI: 13.797 +- 0.023 Gyr, z_eq = 3402 +- 26 (as quoted in K2)")

hdr("R2, R3: comoving 1 m^3 cube (V = a^3 m^3): energies and ledgers")
ocb, ol, _, _ = res["B"]
print(f"  today (convention B): cold matter {ocb * U_CRIT:.4e} J, photons {OG * U_CRIT:.4e} J, "
      f"Lambda {ol * U_CRIT:.4e} J")
for m in MASSES:
    u, p, ur = nu_u(1.0, m, exact=True)
    print(f"    nu m = {m:.4f} eV: {u * U_CRIT:.4e} J (rest mass {ur * U_CRIT:.4e} J, "
          f"{ur / u if u else 0:.4f})")
etot = sum(nu_u(1.0, m, exact=True)[0] for m in MASSES) * U_CRIT
erest = sum(nu_u(1.0, m, exact=True)[2] for m in MASSES) * U_CRIT
print(f"  all nu today: {etot:.4e} J, rest-mass share {erest / etot:.4f}")

# ledger: E(a) - E(a_s) + int_{a_s}^a p dV = 0, with dV = 3 a^2 da; Gauss-Legendre in ln a
xg, wg = np.polynomial.legendre.leggauss(30)


def gl_lna(fun, la0, la1, npan=60):
    e = np.linspace(la0, la1, npan + 1)
    tot = 0.0
    for lo, hi in zip(e[:-1], e[1:]):
        xs = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
        tot += 0.5 * (hi - lo) * sum(wi * fun(np.exp(xi)) for xi, wi in zip(xs, wg))
    return tot


la_s = np.log(1e-6)
rows = []
for m in MASSES:
    for a_end in (1e-3, 1e-2, 1.0, 10.0):
        E = lambda a: nu_u(a, m, exact=True)[0] * a ** 3
        Wk = gl_lna(lambda a: nu_u(a, m, exact=True)[1] * 3 * a ** 3, la_s, np.log(a_end))
        Ek = lambda a: (nu_u(a, m, exact=True)[0] - nu_u(a, m, exact=True)[2]) * a ** 3
        res_tot = (E(a_end) - E(1e-6) + Wk) / E(1e-6)
        res_kin = (Ek(a_end) - Ek(1e-6) + Wk) / E(1e-6)
        rest_change = (nu_u(a_end, m)[2] * a_end ** 3 - nu_u(1e-6, m)[2] * 1e-18)
        rows.append((m, a_end, res_tot, res_kin))
        print(f"  m = {m:.4f} eV, a: 1e-6 -> {a_end:g}: (dE + int p dV)/E_start = {res_tot:+.1e}; "
              f"kinetic part alone {res_kin:+.1e}; rest-mass energy change "
              f"{rest_change / (nu_u(1e-6, m)[2] * 1e-18 + 1e-300) if m else 0:+.1e} (relative)")

hdr("R5: a FIXED ('bound') 1 m^3 cube: inside energy + enthalpy carried out by the Hubble flow")
comps = {
    "cold matter (if unbound)": (lambda a: ocb / a ** 3, lambda a: 0.0),
    "photons": (lambda a: OG / a ** 4, lambda a: OG / (3 * a ** 4)),
    "nu (all three)": (lambda a: sum(nu_u(a, m, exact=True)[0] for m in MASSES),
                       lambda a: sum(nu_u(a, m, exact=True)[1] for m in MASSES)),
    "Lambda": (lambda a: ol, lambda a: -ol),
}
fixed_rows = []
for name, (uf, pf) in comps.items():
    for a0, a1 in ((1e-3, 1.0), (1.0, 10.0)):
        out = gl_lna(lambda a: 3 * (uf(a) + pf(a)), np.log(a0), np.log(a1))
        r = (uf(a1) - uf(a0) + out) / uf(a0)
        fixed_rows.append((name, a0, a1, uf(a0) * U_CRIT, uf(a1) * U_CRIT, out * U_CRIT, r))
        print(f"  {name:25s} a {a0:g} -> {a1:g}: inside {uf(a0) * U_CRIT:.4e} -> {uf(a1) * U_CRIT:.4e} J;"
              f" carried out {out * U_CRIT:+.4e} J; residual {r:+.1e}")
print("  (a truly bound cube keeps its cold matter: no outflow for that entry; Lambda never flows:"
      " rho + p = 0)")

# data and figure
a_grid = np.logspace(-6, 1, 400)
with open(HERE / "sa2_cosmo_nu.csv", "w") as f:
    f.write("# K8.sa2 B3: comoving 1 m^3 cube (V = a^3 m^3), convention B; energies in J\n")
    f.write("a,z,E_photon,E_cold,E_Lambda,E_nu0,E_nu1,E_nu2,E_nu1_rest,E_nu2_rest,w_nu1,w_nu2\n")
    for a in a_grid:
        nus = [nu_u(a, m) for m in MASSES]
        f.write(f"{a:.6e},{1 / a - 1:.6e},{OG / a * U_CRIT:.6e},{ocb * U_CRIT:.6e},"
                f"{ol * a ** 3 * U_CRIT:.6e}," + ",".join(f"{n[0] * a ** 3 * U_CRIT:.6e}" for n in nus)
                + f",{nus[1][2] * a ** 3 * U_CRIT:.6e},{nus[2][2] * a ** 3 * U_CRIT:.6e},"
                f"{nus[1][1] / nus[1][0]:.6e},{nus[2][1] / nus[2][0]:.6e}\n")

style()
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
ax = axs[0]
for j, m in enumerate(MASSES[1:]):
    w = [nu_u(a, m)[1] / nu_u(a, m)[0] for a in a_grid]
    ax.semilogx(1 / a_grid, w, color=SERIES[j], label=f"w, m = {m:.4f} eV")
    fr = [nu_u(a, m)[2] / nu_u(a, m)[0] for a in a_grid]
    ax.semilogx(1 / a_grid, np.array(fr) / 3, color=SERIES[j], ls=":",
                label=f"rest-mass share / 3, m = {m:.4f} eV")
ax.invert_xaxis()
ax.set_xlabel("1 + z")
ax.set_ylabel("w = p/ρc²   (dotted: rest-mass share ÷ 3)")
ax.set_title("neutrinos: from 'radiation' (1/3) to 'matter' (0)", fontsize=10)
ax.legend(fontsize=7)
ax = axs[1]
ax.loglog(a_grid, OG / a_grid * U_CRIT, color=SERIES[0], label="photons")
ax.loglog(a_grid, np.full_like(a_grid, ocb * U_CRIT), color=SERIES[1], label="cold matter")
ax.loglog(a_grid, ol * a_grid ** 3 * U_CRIT, color=SERIES[2], label="Λ")
enu = np.array([sum(nu_u(a, m)[0] for m in MASSES) * a ** 3 for a in a_grid]) * U_CRIT
erest = np.array([sum(nu_u(a, m)[2] for m in MASSES) * a ** 3 for a in a_grid]) * U_CRIT
ax.loglog(a_grid, enu, color=SERIES[3], lw=2, label="neutrinos, total")
ax.loglog(a_grid, enu - erest, color=SERIES[3], ls="--", label="neutrinos, motion part")
ax.loglog(a_grid, np.maximum(erest, 1e-30), color=SERIES[3], ls=":", label="neutrinos, rest mass")
ax.set_ylim(1e-16, 1e-6)
ax.axvline(1.0, color="#999999", lw=0.6)
ax.set_xlabel("scale factor a (today = 1)")
ax.set_ylabel("energy in a comoving cube, 1 m³ today (J)")
ax.set_title("comoving cube: nu rest-mass energy is constant", fontsize=10)
ax.legend(fontsize=7, ncol=2)
ax = axs[2]
labs = [f"ν m={r[0]:.3f}, to a={r[1]:g}" for r in rows]
vals = [max(abs(r[2]), 1e-17) for r in rows]
ax.barh(range(len(vals)), vals, color=SERIES[0], label="comoving: ΔE + ∫p dV")
vals2 = [max(abs(r[6]), 1e-17) for r in fixed_rows]
ax.barh(np.arange(len(vals2)) + len(vals) + 1, vals2, color=SERIES[1],
        label="fixed cube: ΔE + outflow")
ax.set_yticks(list(range(len(vals))) + list(np.arange(len(vals2)) + len(vals) + 1))
ax.set_yticklabels(labs + [f"{r[0][:14]}, {r[1]:g}→{r[2]:g}" for r in fixed_rows], fontsize=6)
ax.set_xscale("log")
ax.set_xlabel("|ledger residual| / initial energy")
ax.set_title("both ledgers close (bars at 1e-17: exactly 0)", fontsize=10)
ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.0, -0.13), ncol=2)
fig.tight_layout()
save(fig, "k8/sa2_cosmic_ledger.png")
print(f"\nrun time {time.time() - t0:.1f} s")
