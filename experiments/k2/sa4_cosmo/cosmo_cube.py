"""K2.sa4 - hypothesis H5: the 1 m^3 cube in an expanding (flat LambdaCDM) universe.

Run from the project root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    .venv/bin/python experiments/k2/sa4_cosmo/cosmo_cube.py | tee experiments/k2/sa4_cosmo/output.txt

What it does
  1. Friedmann integration (solve_ivp, DOP853, rtol 1e-12) from a = 1e-6 to a = 10, each
     component's density evolved by its OWN continuity equation (no scaling law assumed);
     age, equality epochs, acceleration onset; independent check by quadrature t(a).
  2. Energy in a COMOVING cube that is 1 m^3 today (V = a^3 m^3): radiation, matter, Lambda.
  3. Ledger E_i(t) - E_i(t_start) + int p_i dV = 0 per component, work integral by
     Gauss-Legendre quadrature on the dense output of the solution.
     Plus: the Friedmann constraint (= Newtonian shell energy) evolved with the acceleration
     equation, with and without radiation's p dV term.
  4. FIXED physical 1 m^3 cube: energy per component at several epochs.
  5. sympy: FLRW Christoffels -> div T^{mu 0} = 0 -> fluid equation; Einstein tensor ->
     Friedmann equations; Bianchi consistency; d_t is not a Killing vector; a d_t is a
     conformal Killing vector -> (radiation energy) x a conserved.
  6. Figures figures/k2/sa4_cube_energy.png, figures/k2/sa4_ledger.png.

Dimensions: H0 [1/s]; rho [kg/m^3]; u = rho c^2 and p [J/m^3 = Pa]; V [m^3]; E = u V [J];
tau = H0 t is dimensionless; densities are carried as u_i / u_crit,0 (dimensionless).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, c, k_B, hbar, INK, INK2  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import sympy as sp  # noqa: E402
from scipy import constants as K  # noqa: E402
from scipy.integrate import solve_ivp, quad  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import zeta  # noqa: E402

np.set_printoptions(linewidth=120)

# --------------------------------------------------------------------------------------
# 0. Constants and assumed parameters
# --------------------------------------------------------------------------------------
G = K.G                                   # m^3 kg^-1 s^-2 (CODATA via scipy)
AU = 149597870700.0                       # m, exact (IAU 2012 definition)
PC = 648000.0 / np.pi * AU                # m, parsec = (648000/pi) au (IAU 2015 def.)
MPC = 1e6 * PC
YR = 365.25 * 86400.0                     # Julian year [s]
GYR = 1e9 * YR

H0_KMS = 67.4                             # km/s/Mpc   (Planck-2018-like, assumed)
OM = 0.315                                # Omega_m    (assumed)
T_CMB = 2.7255                            # K          (assumed)
N_EFF = 3.046                             # massless neutrino species (assumed)

H0 = H0_KMS * 1e3 / MPC                   # 1/s
RHO_CRIT = 3 * H0**2 / (8 * np.pi * G)    # kg/m^3
U_CRIT = RHO_CRIT * c**2                  # J/m^3
A_RAD = np.pi**2 * k_B**4 / (15 * hbar**3 * c**3)   # J m^-3 K^-4 (= 4 sigma/c)
U_GAMMA = A_RAD * T_CMB**4                # J/m^3, CMB photons today
F_NU = N_EFF * (7 / 8) * (4 / 11) ** (4 / 3)        # neutrino/photon energy ratio
U_RAD = U_GAMMA * (1 + F_NU)
OR = U_RAD / U_CRIT
OL = 1.0 - OM - OR

NAMES = ["radiation", "matter", "Lambda"]
W = np.array([1 / 3, 0.0, -1.0])          # equation of state p = w rho c^2
OMEGA0 = np.array([OR, OM, OL])
COL = {"radiation": SERIES[0], "matter": SERIES[1], "Lambda": SERIES[2]}
A_START, A_END = 1e-6, 10.0


def hdr(s):
    print("\n" + "=" * 88 + "\n" + s + "\n" + "=" * 88)


hdr("0. Assumed parameters (flat LambdaCDM, Planck-2018-like; values as input, not fitted)")
print(f"  H0 = {H0_KMS} km/s/Mpc = {H0:.6e} 1/s   (Mpc = {MPC:.6e} m, 1/H0 = {1/H0/GYR:.4f} Gyr)")
print(f"  rho_crit = 3H0^2/(8 pi G) = {RHO_CRIT:.5e} kg/m^3 ;  rho_crit c^2 = {U_CRIT:.5e} J/m^3")
print(f"  T_CMB = {T_CMB} K -> photons u_gamma = a_rad T^4 = {U_GAMMA:.5e} J/m^3")
print(f"  N_eff = {N_EFF} massless nu: factor 1 + N_eff (7/8)(4/11)^(4/3) = {1+F_NU:.5f}")
print(f"  Omega_gamma = {U_GAMMA/U_CRIT:.5e}, Omega_r = {OR:.5e} (Omega_r h^2 = {OR*(H0_KMS/100)**2:.5e})")
print(f"  Omega_m = {OM},  Omega_Lambda = 1 - Om - Or = {OL:.6f}  (if dark energy is a cosmological constant)")
n_gamma = 2 * zeta(3) / np.pi**2 * (k_B * T_CMB / (hbar * c)) ** 3
print(f"  CMB photon number density today n_gamma = 2 zeta(3)/pi^2 (kT/hbar c)^3 = {n_gamma:.4e} per m^3"
      f" (mean energy {U_GAMMA/n_gamma/(k_B*T_CMB):.4f} kT)")


# --------------------------------------------------------------------------------------
# 1. Friedmann integration.  tau = H0 t.  y = [ln a, u_r, u_m, u_L] with u_i = rho_i/rho_crit0.
#    d ln a/dtau = h = sqrt(sum u)          (first Friedmann equation, flat)
#    du_i/dtau  = -3 h (1 + w_i) u_i        (each fluid's own continuity equation)
# --------------------------------------------------------------------------------------
def rhs_A(tau, y):
    u = y[1:]
    h = np.sqrt(u.sum())
    return np.concatenate(([h], -3.0 * h * (1.0 + W) * u))


def ev(fun, terminal=False):
    fun.terminal = terminal
    fun.direction = 0
    return fun


EVENTS = [
    ev(lambda t, y: y[0]),                               # today, a = 1
    ev(lambda t, y: y[1] - y[2]),                        # radiation = matter
    ev(lambda t, y: y[2] - y[3]),                        # matter = Lambda
    ev(lambda t, y: 2 * y[1] + y[2] - 2 * y[3]),         # a_ddot = 0 (sum rho(1+3w) = 0)
    ev(lambda t, y: y[0] - np.log(A_END), terminal=True),
]
EV_NAMES = ["today (a=1)", "radiation-matter equality", "matter-Lambda equality",
            "acceleration onset (q=0)", "end (a=10)"]


def tau_of_a_quad(a):
    """Independent: tau(a) = int_0^a a' da' / sqrt(Or + Om a' + OL a'^4)  (exact, incl. Lambda)."""
    f = lambda x: x / np.sqrt(OR + OM * x + OL * x**4)
    val, err = quad(f, 0.0, a, epsabs=0.0, epsrel=1e-13, limit=500)
    return val


def integrate(rtol):
    tau_i = tau_of_a_quad(A_START)
    y0 = np.concatenate(([np.log(A_START)], OMEGA0 * A_START ** (-3 * (1 + W))))
    sol = solve_ivp(rhs_A, (tau_i, 10.0), y0, method="DOP853", rtol=rtol,
                    atol=[1e-15, 1e-300, 1e-300, 1e-300], dense_output=True, events=EVENTS)
    assert sol.status == 1, sol.message
    return sol, tau_i


hdr("1. Friedmann integration (DOP853, rtol=1e-12) from a=1e-6 to a=10")
sol, TAU_I = integrate(1e-12)
sol_lo, _ = integrate(1e-10)
print(f"  start: a = {A_START:g} at t = {TAU_I/H0/YR:.6f} yr (tau_i from quadrature incl. all terms)")
print(f"  steps taken: {sol.t.size - 1} (rtol 1e-12), {sol_lo.t.size - 1} (rtol 1e-10); rhs evals {sol.nfev}")

ev_tau = {n: sol.t_events[k][0] for k, n in enumerate(EV_NAMES)}
ev_y = {n: sol.y_events[k][0] for k, n in enumerate(EV_NAMES)}
ev_tau_lo = {n: sol_lo.t_events[k][0] for k, n in enumerate(EV_NAMES)}

# analytic / semi-analytic references for each epoch (a only)
a_eq_an = OR / OM
a_mL_an = (OM / OL) ** (1 / 3)
a_acc_an = brentq(lambda a: 2 * OR * a**-4 + OM * a**-3 - 2 * OL, 0.1, 1.0, xtol=1e-15)
a_ref = {"today (a=1)": 1.0, "radiation-matter equality": a_eq_an,
         "matter-Lambda equality": a_mL_an, "acceleration onset (q=0)": a_acc_an, "end (a=10)": A_END}

print(f"\n  {'epoch':28s} {'a (ODE)':>13s} {'a (analytic)':>13s} {'z':>11s} {'t [yr]':>14s}"
      f" {'t quad [yr]':>14s} {'|dt|/t quad':>11s} {'|dt|/t rtol':>11s}")
EPOCH = {}
for n in EV_NAMES:
    a = np.exp(ev_y[n][0])
    t_ode = ev_tau[n] / H0 / YR
    t_q = tau_of_a_quad(a) / H0 / YR
    d_rt = abs(ev_tau[n] - ev_tau_lo[n]) / ev_tau[n]
    EPOCH[n] = dict(a=a, z=1 / a - 1, t=t_ode)
    print(f"  {n:28s} {a:13.6e} {a_ref[n]:13.6e} {1/a-1:11.4f} {t_ode:14.6e} {t_q:14.6e}"
          f" {abs(t_ode-t_q)/t_q:11.2e} {d_rt:11.2e}")

t0 = EPOCH["today (a=1)"]["t"]
# matter + Lambda closed form (no radiation), for comparison
OL2 = 1 - OM
t0_mL = 2 / (3 * H0 * np.sqrt(OL2)) * np.arcsinh(np.sqrt(OL2 / OM)) / YR
print(f"\n  AGE TODAY t0 = {t0/1e9:.5f} Gyr  (closed form matter+Lambda only, OL=1-Om: {t0_mL/1e9:.5f} Gyr;"
      f" radiation shortens the age by {(t0_mL-t0)/1e6:.2f} Myr)")
print(f"  lookback to matter-Lambda equality: {(t0-EPOCH['matter-Lambda equality']['t'])/1e9:.4f} Gyr;"
      f" to acceleration onset: {(t0-EPOCH['acceleration onset (q=0)']['t'])/1e9:.4f} Gyr")
print(f"  acceleration onset without radiation: a = (Om/(2 OL))^(1/3) = {(OM/(2*OL))**(1/3):.6f}")
y_today = ev_y["today (a=1)"]
print(f"  self-check: u_i at a=1 from the ODE / input Omega_i - 1 = {y_today[1:]/OMEGA0 - 1}")

# 1b. Literature comparison (done AFTER the scratchpad prediction). Planck 2018 VI (A&A 641, A6, 2020),
#     Table 2, column TT,TE,EE+lowE+lensing: H0 = 67.36 +- 0.54, Om = 0.3153 +- 0.0073,
#     age = 13.797 +- 0.023 Gyr, z_eq = 3402 +- 26 (Planck's base model has one massive nu, 0.06 eV;
#     here all three are massless, so z_eq is not expected to agree to better than ~0.5 %).
hdr("1b. Same massless-nu model with the Planck 2018 Table-2 central values (H0=67.36, Om=0.3153)")
for (h0, om, lab) in [(H0_KMS, OM, "this run (67.4, 0.315)"), (67.36, 0.3153, "Planck Table 2 central")]:
    H0x = h0 * 1e3 / MPC
    orx = U_RAD / (3 * H0x**2 * c**2 / (8 * np.pi * G))
    olx = 1 - om - orx
    agex = quad(lambda a_: a_ / np.sqrt(orx + om * a_ + olx * a_**4), 0, 1, epsrel=1e-13, epsabs=0)[0]
    print(f"  {lab:26s}: age = {agex/H0x/GYR:.4f} Gyr (Planck: 13.797 +- 0.023);  z_eq = {om/orx - 1:.1f}"
          f" (Planck: 3402 +- 26);  z_mL = {(olx/om)**(1/3) - 1:.4f}")


# --------------------------------------------------------------------------------------
# 2. Energy in the COMOVING cube (1 m^3 today, V = a^3 m^3)
# --------------------------------------------------------------------------------------
hdr("2. Energy inside the COMOVING cube (V = a^3 m^3, exactly 1 m^3 today)")
E_today = y_today[1:] * U_CRIT * 1.0     # J  (a=1, V=1 m^3)
for n, E in zip(NAMES, E_today):
    print(f"  {n:10s}: E_today = {E:.5e} J   ({100*E/E_today.sum():8.4f} %)")
print(f"  {'total':10s}: E_today = {E_today.sum():.5e} J   (= rho_crit c^2 x 1 m^3 = {U_CRIT:.5e} J, flat universe)")
print(f"  photons alone: {U_GAMMA:.4e} J carried by {n_gamma:.4e} photons; the photon NUMBER in the comoving cube")
print(f"  is constant, each photon's energy falls as 1/a -> E_rad ∝ 1/a.")

# scaling-law check along the whole path (the ODE does NOT assume the scalings)
tau_dense = np.exp(np.linspace(np.log(TAU_I), np.log(ev_tau["end (a=10)"]), 4001))
Yd = sol.sol(tau_dense)
a_d = np.exp(Yd[0])
for k, n in enumerate(NAMES):
    dev = np.max(np.abs(Yd[1 + k] * a_d ** (3 * (1 + W[k])) / OMEGA0[k] - 1))
    print(f"  max_t |u_{n[:3]} a^{{3(1+w)}} / Omega_{n[:3]},0 - 1| = {dev:.2e}"
          f"  -> E_comoving ∝ a^{-3*W[k]+0.0:+.0f}")
print("\n  comoving-cube energy at selected a [J]:")
print(f"  {'a':>10s} {'side [m]':>10s} {'E_rad':>12s} {'E_mat':>12s} {'E_Lambda':>12s} {'E_total':>12s}")
for a in [1e-6, EPOCH["radiation-matter equality"]["a"], 1e-3, 0.1, 0.5, 1.0, 2.0, 10.0]:
    Ei = OMEGA0 * a ** (-3 * (1 + W)) * U_CRIT * a**3
    print(f"  {a:10.3e} {a:10.3e} {Ei[0]:12.4e} {Ei[1]:12.4e} {Ei[2]:12.4e} {Ei.sum():12.4e}")


# --------------------------------------------------------------------------------------
# 3. The ledger  E_i(t) - E_i(t_start) + int_{t_start}^t p_i dV = 0
#    E_i  = u_i a^3 U_CRIT * (1 m^3)  read from the numerical solution
#    W_i  = int p_i dV/dtau dtau, p_i = w_i u_i U_CRIT, dV/dtau = 3 a^2 da/dtau = 3 a^3 h,
#    computed by 8-point Gauss-Legendre on n_int intervals in s = ln(tau), dense output.
# --------------------------------------------------------------------------------------
def ledger(sol, n_int, npts=8, tau_end=None):
    tau_end = ev_tau["end (a=10)"] if tau_end is None else tau_end
    s_nodes = np.linspace(np.log(TAU_I), np.log(tau_end), n_int + 1)
    xg, wg = np.polynomial.legendre.leggauss(npts)
    ds = np.diff(s_nodes)
    s_q = (s_nodes[:-1, None] + 0.5 * ds[:, None] * (xg[None, :] + 1)).ravel()
    tau_q = np.exp(s_q)
    Yq = sol.sol(tau_q)
    a_q = np.exp(Yq[0])
    u_q = Yq[1:]
    h_q = np.sqrt(u_q.sum(axis=0))
    dVdtau = 3 * a_q**3 * h_q                                 # m^3 (per unit tau)
    integrand = (W[:, None] * u_q * U_CRIT) * dVdtau * tau_q  # J per unit s
    seg = (integrand.reshape(3, n_int, npts) * wg[None, None, :]).sum(axis=2) * 0.5 * ds[None, :]
    Wcum = np.concatenate((np.zeros((3, 1)), np.cumsum(seg, axis=1)), axis=1)
    tau_n = np.exp(s_nodes)
    Yn = sol.sol(tau_n)
    a_n = np.exp(Yn[0])
    E_n = Yn[1:] * U_CRIT * a_n**3
    R = E_n - E_n[:, :1] + Wcum
    return tau_n, a_n, E_n, Wcum, R


hdr("3. Ledger per component: E_i(t) - E_i(t_start) + int p_i dV  (work by quadrature)")
tau_n, a_n, E_n, Wcum, R = ledger(sol, 4000)
_, _, _, Wcum2, R2 = ledger(sol, 2000)
_, a_t, E_t, W_t, R_t = ledger(sol, 4000, tau_end=ev_tau["today (a=1)"])
print(f"  {'component':10s} {'E_start [J]':>12s} {'E_end [J]':>12s} {'Delta E [J]':>13s} {'W=int p dV [J]':>15s}"
      f" {'max|R|/max|E|':>14s} {'(2000 int.)':>12s}")
for k, n in enumerate(NAMES):
    scale = np.max(np.abs(E_n[k]))
    print(f"  {n:10s} {E_n[k,0]:12.4e} {E_n[k,-1]:12.4e} {E_n[k,-1]-E_n[k,0]:13.5e} {Wcum[k,-1]:15.5e}"
          f" {np.max(np.abs(R[k]))/scale:14.2e} {np.max(np.abs(R2[k]))/scale:12.2e}")
print("  interpretation: radiation's lost energy = +int p dV (positive work by positive pressure,")
print("  i.e. the redshift); Lambda's gain = -int p dV with p = -rho c^2 (negative pressure);")
print("  matter has p = 0, so its comoving energy is constant.")
print("  start (a=1e-6) -> today (a=1), comoving cube:")
for k, n in enumerate(NAMES):
    print(f"    {n:10s}: Delta E = {E_t[k,-1]-E_t[k,0]:+.8e} J,  int p dV = {W_t[k,-1]:+.8e} J,"
          f"  sum = {E_t[k,-1]-E_t[k,0]+W_t[k,-1]:+.2e} J  (a_end = {a_t[-1]:.12f})")
LEDGER = dict(a=a_n, R=R, E=E_n)

# --- 3b. The Friedmann constraint carried by the ACCELERATION equation.
#   y = [ln a, H, u_r, u_m, u_L] (H in units of H0);  dH/dtau = -(1/2) sum u_i (1+3w_i) - H^2.
#   Constraint C = H^2 - sum u_i.  K = a^2 C is the Newtonian specific energy of a comoving test
#   shell (comoving radius r), eps = 1/2 Rdot^2 - G M/R with M = (4 pi/3) R^3 rho_tot, in units of
#   r^2 H0^2 / 2  (K = -Omega_k in curved FLRW).  dK/dtau = 0 exactly iff sum_i [du_i + 3H(1+w_i)u_i] = 0.
#   Variant "no p dV": radiation's continuity WITHOUT its pressure-work term (du_r = -3 H u_r),
#   while its pressure still enters the acceleration equation (an inconsistent toy, on purpose).
hdr("3b. Friedmann constraint (= Newtonian shell energy) carried by the acceleration equation")


def rhs_B(tau, y, pdv_rad=True):
    H = y[1]
    u = y[2:]
    du = -3.0 * H * (1.0 + W) * u
    if not pdv_rad:
        du[0] = -3.0 * H * u[0]          # radiation keeps its energy: no p dV work
    return np.concatenate(([H, -0.5 * np.sum(u * (1 + 3 * W)) - H**2], du))


uB0 = OMEGA0 * A_START ** (-3 * (1 + W))
yB0 = np.concatenate(([np.log(A_START), np.sqrt(uB0.sum())], uB0))
endB = lambda t, y, *args: y[0] - np.log(A_END)
endB.terminal = True
R_shell = (3 / (4 * np.pi)) ** (1 / 3)   # m: comoving sphere of volume 1 m^3 today
CONSTRAINT = {}
for pdv in (True, False):
    sB = solve_ivp(rhs_B, (TAU_I, 50.0), yB0, method="DOP853", rtol=1e-12,
                   atol=[1e-15, 1e-300, 1e-300, 1e-300, 1e-300], events=endB, args=(pdv,))
    aB = np.exp(sB.y[0])
    HB = sB.y[1]
    CB = HB**2 - sB.y[2:].sum(axis=0)
    KB = aB**2 * CB
    Crel = CB / HB**2
    CONSTRAINT[pdv] = (aB, KB, Crel)
    if pdv:
        print(f"  with p dV (GR): status '{sB.message}', a: {aB[0]:.1e} -> {aB[-1]:.3f}, {sB.t.size-1} steps")
        print(f"    K = a^2 (H^2 - sum u) [H0^2]: after 1st step {KB[1]:+.3e}, at a=1e-4 "
              f"{np.interp(np.log(1e-4), np.log(aB), KB):+.4e}, today {np.interp(0.0, np.log(aB), KB):+.4e},"
              f" at a=10 {KB[-1]:+.4e}")
        Ka = np.interp(np.log(1e-4), np.log(aB), KB)
        print(f"    i.e. an offset picked up in the first decade of a, where |C/H^2| <~ 1e-12 (integration tolerance);"
              f" after a=1e-4 K changes by {abs(KB[-1]-Ka)/abs(Ka):.1e} (relative): shell energy conserved.")
        for aa in [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.61, 1.0, 10.0]:
            print(f"    a = {aa:7.0e}:  C/H^2 = {np.interp(np.log(aa), np.log(aB), Crel):+.3e}")
        print("    C/H^2 = K/(a H)^2 grows ∝ a^2 (radiation era) and ∝ a (matter era), shrinks under acceleration:")
        print("    the FLATNESS instability amplifies the fixed round-off K; max |C/H^2| = "
              f"{np.max(np.abs(Crel)):.2e} at a = {aB[np.argmax(np.abs(Crel))]:.3f}.")
        print(f"    Newtonian: comoving sphere of 1 m^3 today, R = (3/(4 pi))^(1/3) = {R_shell:.6f} m; kinetic"
              f" 1/2 (H0 R)^2 = {0.5*(H0*R_shell)**2:.4e} J/kg today;")
        print(f"    numerical shell energy eps = 1/2 R^2 H0^2 K = {0.5*R_shell**2*H0**2*KB[-1]:+.2e} J/kg (exact: 0, flat).")
    else:
        i1 = np.argmax(np.abs(Crel) > 1e-2)
        print(f"  radiation WITHOUT p dV: status '{sB.message}'")
        print(f"    |C/H^2| exceeds 1e-2 at a = {aB[i1]:.4e}; a_max = {aB.max():.4e} (then recollapse, H < 0);"
              f" K at a_max = {KB[np.argmax(aB)]:+.3e} (GR value: 0)")


# --------------------------------------------------------------------------------------
# 4. FIXED physical 1 m^3 cube (walls do not move with the expansion)
# --------------------------------------------------------------------------------------
hdr("4. FIXED physical 1 m^3 cube: energy per component = rho_i(t) c^2 x 1 m^3  [J]")
print(f"  {'epoch':30s} {'a':>11s} {'t [yr]':>11s} {'E_rad':>11s} {'E_mat':>11s} {'E_Lambda':>11s}"
      f" {'E_tot':>11s} {'Lambda %':>9s}")
rows = [("start", A_START), ("rad-matter equality", EPOCH["radiation-matter equality"]["a"]),
        ("z=1090 (recombination, to verify)", 1 / 1091), ("acceleration onset", EPOCH["acceleration onset (q=0)"]["a"]),
        ("matter-Lambda equality", EPOCH["matter-Lambda equality"]["a"]), ("today", 1.0), ("a=10", 10.0)]
for name, a in rows:
    tau = tau_of_a_quad(a)
    Ei = OMEGA0 * a ** (-3 * (1 + W)) * U_CRIT
    print(f"  {name[:30]:30s} {a:11.4e} {tau/H0/YR:11.4e} {Ei[0]:11.3e} {Ei[1]:11.3e} {Ei[2]:11.3e}"
          f" {Ei.sum():11.3e} {100*Ei[2]/Ei.sum():9.4f}")
print("  -> radiation ∝ a^-4 and matter ∝ a^-3 dilute; Lambda's 5.25e-10 J is the same in every fixed m^3")
print("     at every time (if dark energy is a cosmological constant). Total in a fixed m^3 = 3H(t)^2 c^2/(8 pi G):")
print(f"     it tends to Omega_L x today's total = {100*OL:.2f} % of today's 1 m^3 content as t -> infinity.")


# --------------------------------------------------------------------------------------
# 5. sympy: FLRW -> div T = 0 -> fluid equation; Einstein -> Friedmann; Bianchi; Killing
# --------------------------------------------------------------------------------------
hdr("5. Symbolic (sympy): flat FLRW, ds^2 = -c^2 dt^2 + a(t)^2 (dx^2 + dy^2 + dz^2)")
t, x, y, z = sp.symbols("t x y z", real=True)
cs, Gs = sp.symbols("c G", positive=True)
af = sp.Function("a", positive=True)(t)
rho = sp.Function("rho")(t)
p = sp.Function("p")(t)
X = [t, x, y, z]
g = sp.diag(-cs**2, af**2, af**2, af**2)
gi = g.inv()
Gam = [[[sp.simplify(sum(gi[l, s] * (sp.diff(g[s, m], X[n]) + sp.diff(g[s, n], X[m])
                                       - sp.diff(g[m, n], X[s])) for s in range(4)) / 2)
         for n in range(4)] for m in range(4)] for l in range(4)]
print("  non-zero Christoffel symbols Gamma^l_{mn} (m<=n):")
for l in range(4):
    for m in range(4):
        for n in range(m, 4):
            if Gam[l][m][n] != 0:
                print(f"    Gamma^{X[l]}_{X[m]}{X[n]} = {Gam[l][m][n]}")

u_vec = [1, 0, 0, 0]                                   # comoving 4-velocity, g(u,u) = -c^2
T = sp.Matrix(4, 4, lambda m, n: (rho + p / cs**2) * u_vec[m] * u_vec[n] + p * gi[m, n])
divT = [sp.simplify(sum(sp.diff(T[m, n], X[m]) for m in range(4))
                    + sum(Gam[m][m][l] * T[l, n] for m in range(4) for l in range(4))
                    + sum(Gam[n][m][l] * T[m, l] for m in range(4) for l in range(4)))
        for n in range(4)]
print(f"  T^00 = {sp.simplify(T[0,0])}  (mass density),  T^11 = {sp.simplify(T[1,1])}")
print(f"  nabla_mu T^(mu 0) = {sp.collect(sp.expand(divT[0]), [p, rho])}")
print(f"  nabla_mu T^(mu i) = {divT[1]}, {divT[2]}, {divT[3]}  (identically zero: homogeneity)")
ledger_expr = sp.diff(rho * cs**2 * af**3, t) + p * sp.diff(af**3, t)
chk = sp.simplify(ledger_expr - cs**2 * af**3 * divT[0])
print(f"  d(rho c^2 a^3)/dt + p d(a^3)/dt - c^2 a^3 * nabla_mu T^(mu 0) = {chk}")
print("  => nabla_mu T^(mu 0) = 0  <=>  d(rho c^2 V) = -p dV  with V = a^3 (comoving cube)  [VERIFIED]")

# Ricci and Einstein tensors
def ricci(m, n):
    r = 0
    for l in range(4):
        r += sp.diff(Gam[l][m][n], X[l]) - sp.diff(Gam[l][m][l], X[n])
        for s in range(4):
            r += Gam[l][l][s] * Gam[s][m][n] - Gam[l][n][s] * Gam[s][m][l]
    return sp.simplify(r)


Ric = sp.Matrix(4, 4, ricci)
Rs = sp.simplify(sum(gi[m, n] * Ric[m, n] for m in range(4) for n in range(4)))
Ein = sp.simplify(Ric - Rs * g / 2)
T_low = sp.simplify(g * T * g)
kappa = 8 * sp.pi * Gs / cs**4
F1 = sp.Eq(Ein[0, 0], kappa * T_low[0, 0])
F2 = sp.Eq(Ein[1, 1], kappa * T_low[1, 1])
H = sp.Symbol("H")
print(f"  G_00 = {Ein[0,0]},  T_00 = {T_low[0,0]}")
print(f"  G_11 = {Ein[1,1]},  T_11 = {T_low[1,1]}")
rhoE = sp.solve(F1, rho)[0]
pE = sp.solve(F2, p)[0]
print(f"  Einstein 00  ->  rho = {rhoE}   i.e.  H^2 = (8 pi G/3) rho     [first Friedmann eq.]")
print(f"  Einstein 11  ->  p   = {sp.simplify(pE)}")
acc = sp.simplify(sp.solve(sp.Eq(pE, p), af.diff(t, 2))[0].subs(af.diff(t)**2, (8*sp.pi*Gs/3)*rho*af**2) / af)
print(f"  combining:  a''/a = {sp.factor(acc)}   [acceleration eq.]")
bianchi = sp.simplify(sp.diff(rhoE, t) + 3 * af.diff(t) / af * (rhoE + pE / cs**2))
print(f"  Bianchi consistency: d(rho_E)/dt + 3 (a'/a)(rho_E + p_E/c^2) = {bianchi}"
      "  (the two Friedmann eqs. force the fluid eq.)")

# Killing / conformal Killing
def lie_g(xi):
    return sp.Matrix(4, 4, lambda m, n: sp.simplify(
        sum(xi[l] * sp.diff(g[m, n], X[l]) for l in range(4))
        + sum(g[l, n] * sp.diff(xi[l], X[m]) for l in range(4))
        + sum(g[m, l] * sp.diff(xi[l], X[n]) for l in range(4))))


L1 = lie_g([1, 0, 0, 0])
L2 = lie_g([af, 0, 0, 0])
print(f"  Lie derivative of g along d_t        : diag{tuple(L1[i, i] for i in range(4))}"
      "  (non-zero if a' != 0: d_t is NOT a Killing vector -> no Noether energy)")
print(f"  Lie derivative of g along a(t) d_t   : (L g) - 2 a' g = {sp.simplify(L2 - 2*af.diff(t)*g)}"
      "  -> conformal Killing vector")
trT = sp.simplify(sum(T_low[m, n] * gi[m, n] for m in range(4) for n in range(4)))
print(f"  trace T^mu_mu = {trT}  -> zero for radiation (p = rho c^2/3): then J^mu = T^(mu nu) xi_nu is conserved")
J0 = sp.simplify(T[0, 0] * (g[0, 0] * af))      # J^0 = T^{00} xi_0, xi_0 = g_00 a
divJ = sp.simplify(sp.diff(af**3 * J0, t) / af**3)   # (1/sqrt(-g)) d_t (sqrt(-g) J^0), sqrt(-g) = c a^3
rad = divJ.subs(p, rho * cs**2 / 3)
rad = sp.simplify(rad.subs(rho.diff(t), sp.solve(divT[0], rho.diff(t))[0]).subs(p, rho * cs**2 / 3))
print(f"  radiation: (1/a^3) d_t(a^3 J^0) with the fluid eq. = {rad}  ->  a^4 rho = const, i.e. E_rad(comoving) x a = const")


# --------------------------------------------------------------------------------------
# 6. Where pi enters
# --------------------------------------------------------------------------------------
hdr("6. Where pi enters")
print("  H^2 = (8 pi G/3) rho.  8 pi G = 2 x (4 pi G): the 4 pi is the full solid angle in Gauss's law")
print("  (closed-surface flux of g = -4 pi G M_enclosed, i.e. nabla^2 Phi = 4 pi G rho); the extra 2 comes from")
print("  matching Einstein's equations to that Newtonian limit (trace reversal: R_00 = (8 pi G/c^4)(T_00 - T g_00/2)")
print("  = 4 pi G rho/c^2 for dust). The 3 (with the 4 pi) is the sphere volume 4 pi R^3/3 in the Newtonian shell:")
print("  1/2 Rdot^2 - G (4 pi R^3 rho/3)/R = const  ->  H^2 = (8 pi G/3) rho - k c^2/a^2.")
print(f"  With 'rationalised' G' = 4 pi G the pi disappears: H^2 = (2 G'/3) rho. Check: 8 pi G/3 = {8*np.pi*G/3:.6e},"
      f" 2 (4 pi G)/3 = {2*(4*np.pi*G)/3:.6e}")
print("  Other pi's here: a_rad = pi^2 k^4/(15 hbar^3 c^3) (Stefan-Boltzmann, zeta(4) = pi^4/90); n_gamma has 1/pi^2;")
print("  the parsec = (648000/pi) au (a radian-to-arcsecond conversion: unit bookkeeping, not physics).")


# --------------------------------------------------------------------------------------
# 7. Figures
# --------------------------------------------------------------------------------------
hdr("7. Figures")
style()

# Figure 1: comoving-cube energies vs a, and the "pie" fractions vs time
a_g = np.exp(np.linspace(np.log(A_START), np.log(A_END), 1200))
tau_g = np.array([tau_of_a_quad(a) for a in a_g[::40]])          # coarse, only for the time axis check
tq = np.exp(np.linspace(np.log(TAU_I), np.log(ev_tau["end (a=10)"]), 1500))
Yq = sol.sol(tq)
aq = np.exp(Yq[0])
Eq = Yq[1:] * U_CRIT * aq**3
frac = Yq[1:] / Yq[1:].sum(axis=0)
t_yr = tq / H0 / YR

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
labels = {"radiation": "radiation (photons + 3 ν), ∝ 1/a", "matter": "matter, constant",
          "Lambda": "Λ (if a cosmological constant), ∝ a³"}
for k, n in enumerate(NAMES):
    ax1.loglog(aq, Eq[k], color=COL[n], label=labels[n])
ax1.loglog(aq, Eq.sum(axis=0), color=INK, ls="--", lw=1.0, label="total")
ax1.axvline(1.0, color=INK2, lw=0.8, ls=":")
ax1.text(1.12, 2e-6, "today", color=INK2, fontsize=8)
for n, mk in [("radiation-matter equality", "o"), ("matter-Lambda equality", "s")]:
    e = EPOCH[n]
    ax1.plot(e["a"], OM * U_CRIT, mk, color=INK, ms=5, mfc="white", zorder=5)
ax1.annotate("rad = matter\n" + f"a={EPOCH['radiation-matter equality']['a']:.2e}",
             (EPOCH["radiation-matter equality"]["a"], OM * U_CRIT), xytext=(4e-5, 1e-14),
             fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax1.annotate("matter = Λ\n" + f"a={EPOCH['matter-Lambda equality']['a']:.3f}",
             (EPOCH["matter-Lambda equality"]["a"], OM * U_CRIT), xytext=(0.006, 2e-7),
             fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
ax1.set_xlabel("scale factor a  (a = 1 today; the cube's side is a metres)")
ax1.set_ylabel("energy inside the comoving cube [J]")
ax1.set_title("Energy in a comoving cube that is 1 m³ today")
ax1.set_ylim(1e-29, 1e-5)
ax1.legend(loc="lower right")

ax2.stackplot(t_yr, 100 * frac[0], 100 * frac[1], 100 * frac[2],
              colors=[COL[n] for n in NAMES], alpha=0.85,
              labels=["radiation", "matter", "Λ (if a cosmological constant)"])
ax2.set_xscale("log")
ax2.axvline(t0, color=INK, lw=0.9, ls=":")
ax2.text(t0 * 0.8, 50, f"today\n{t0/1e9:.2f} Gyr", ha="right", fontsize=8, color=INK)
ax2.set_xlim(t_yr[0], t_yr[-1])
ax2.set_ylim(0, 100)
ax2.set_xlabel("cosmic time t [years]")
ax2.set_ylabel("share of the cube's energy [%]")
ax2.set_title("The cube's 100 %, split over cosmic history")
ax2.legend(loc="center left", fontsize=7.5)
fig.tight_layout()
save(fig, "k2/sa4_cube_energy.png")

# Figure 2: ledger residual, constraint test, fixed physical cube
fig, (b1, b2, b3) = plt.subplots(1, 3, figsize=(14.5, 4.2))
for k, n in enumerate(NAMES):
    r = np.maximum.accumulate(np.abs(LEDGER["R"][k]) / np.max(np.abs(LEDGER["E"][k])))
    r = np.where(r > 0, r, np.nan)                  # exact zeros cannot be drawn on a log axis
    b1.loglog(LEDGER["a"][1:], r[1:], color=COL[n], label=n if n != "Lambda" else "Λ")
b1.axvline(1.0, color=INK2, lw=0.8, ls=":")
b1.set_xlabel("scale factor a")
b1.set_ylabel("running max of |ΔE + ∫p dV| / max|E|")
b1.set_title("Ledger residual per component")
b1.set_ylim(1e-24, 1e-10)
b1.legend(loc="lower right")

for pdv, col, lab in [(True, SERIES[2], "with radiation's p dV (GR)"),
                      (False, SERIES[7], "radiation WITHOUT p dV (inconsistent toy)")]:
    aB, KB, Crel = CONSTRAINT[pdv]
    imax = np.argmax(aB) + 1                        # expanding branch only
    b2.loglog(aB[1:imax], np.maximum(np.abs(KB[1:imax]), 1e-12), color=col, label=lab)
aB, KB, _ = CONSTRAINT[False]
b2.annotate(f"constraint broken at O(1),\nrecollapse at a = {aB.max():.1e}", (aB.max(), abs(KB[np.argmax(aB)])),
            xytext=(2e-4, 1e4), fontsize=7.5, color=INK2,
            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
b2.axvline(1.0, color=INK2, lw=0.8, ls=":")
b2.set_xlim(A_START * 0.8, A_END * 1.2)
b2.set_ylim(1e-12, 1e10)
b2.set_xlabel("scale factor a")
b2.set_ylabel("|shell energy|  K = a²(H² − 8πGρ/3) / H0²")
b2.set_title("Newtonian shell energy (must stay 0)")
b2.legend(loc="center right", fontsize=7.5)

for k, n in enumerate(NAMES):
    b3.loglog(a_g, OMEGA0[k] * a_g ** (-3 * (1 + W[k])) * U_CRIT, color=COL[n],
              label={"radiation": "radiation ∝ a⁻⁴", "matter": "matter ∝ a⁻³",
                     "Lambda": "Λ: same at all times"}[n])
b3.axvline(1.0, color=INK2, lw=0.8, ls=":")
b3.set_xlabel("scale factor a")
b3.set_ylabel("energy in a FIXED 1 m³ [J]")
b3.set_title("A fixed (non-expanding) 1 m³ cube")
b3.legend(loc="upper right")
fig.tight_layout()
save(fig, "k2/sa4_ledger.png")
print(f"  (time-axis cross-check, coarse: max |t_quad - t_ode|/t over grid = "
      f"{np.max(np.abs(tau_g - np.interp(np.log(a_g[::40]), sol.sol(tq)[0], tq)) / tau_g):.1e})")
print("\ndone.")
