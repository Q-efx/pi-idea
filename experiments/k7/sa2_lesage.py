"""K7.sa2 -- A2.1: Le Sage "push gravity" in its strongest form, and what it costs.

Model (strongest version, see sa2_report.md):
  * an isotropic flux of corpuscles; J = momentum intensity [Pa/sr = N m^-2 sr^-1]
    (momentum per unit area, time and solid angle), speed w;
  * matter absorbs them with a mass-attenuation coefficient kappa [m^2/kg], the same
    for all matter (needed for force ~ mass); a ray through column Sigma [kg/m^2]
    keeps a fraction exp(-kappa*Sigma);
  * full absorption (inelastic). Elastic / partly elastic variants: analytic, below.

Derived formulas (all dimension-checked in check_dimensions()):
  G          = kappa^2 J                               (thin bodies, exact 1/r^2)
  P/m        = 4 pi kappa J (T/p) = 2 pi G w / kappa   (w << c, T/p = w/2)
             = 4 pi G c / kappa                        (massless, T/p = c)
  drag       a = -(16 pi/3) (G/(kappa w)) v            (w << c and massless, w = c)
  tau_d      = 3 kappa w / (16 pi G);  orbit-decay time (circular orbit) = tau_d / 2
  heating x drag rate = (32 pi^2/3) G^2 / kappa^2      (independent of w)
  self-shielding: m_eff = (1/kappa) Int dA (1 - exp(-kappa Sigma)),
                  F = G m1_eff m2_eff / r^2 (r >> sizes)

Checks done here:
  (1) drag coefficient by quadrature (Galilean corpuscles) and with the exact Lorentz
      transformation of isotropic radiation (massless);
  (2) shadow force between two finite uniform spheres including attenuation, by two
      independent Monte-Carlo estimators (pairs of points; random lines), vs the
      effective-mass formula, at separations 2.05R ... 20R;
  (3) the (kappa, w) constraint map.

Run: cd /home/rene/GIT/idea-pi && OMP_NUM_THREADS=1 .venv/bin/python experiments/k7/sa2_lesage.py
Outputs: experiments/k7/sa2_lesage_results.json, experiments/k7/sa2_lesage_log.txt,
         figures/k7/sa2_lesage_map.png, figures/k7/sa2_lesage_spheres.png
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import integrate

sys.path.insert(0, "experiments")
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

OUT = Path("experiments/k7")
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.append(s)


# ----------------------------------------------------------------------------- constants
G = 6.67430e-11          # m^3 kg^-1 s^-2 (CODATA 2018)
c = 2.99792458e8         # m/s
yr = 3.15576e7           # s (Julian year)
M_E = 5.972e24           # kg, Earth
R_E = 6.371e6            # m, Earth mean radius
M_M = 7.342e22           # kg, Moon
R_M = 1.7374e6           # m, Moon mean radius
P_EARTH = 47e12          # W, Earth's surface heat flow 47 +- 2 TW (Davies & Davies 2010, Solid Earth 1, 5)
T_SS = 4.57e9 * yr       # s, age of the solar system (~4.57 Gyr; exact value/reference: to verify)
v_E = 2.978e4            # m/s, Earth's mean orbital speed

# shielding / equivalence-principle bounds (see report for sources)
H_ECKHARDT = 1e-22       # m^2/kg, Eckhardt 1990 PRD 42, 2144 (LLR; value as quoted by Wikipedia "Gravitational shielding")
H_LAB = 4.3e-15          # m^2/kg, Unnikrishnan & Gillies 2000 PRD 61, 101101 (as quoted by Wikipedia)
LAPLACE_FRAC = 1e-7      # Laplace: attraction weakened by <= 1e-7 crossing the Earth (as reported by Poincaré 1908)
LLR_EP = (-0.8e-13, 1.3e-13)  # (m_G/m_I)_E - (m_G/m_I)_M, Williams, Turyshev & Boggs 2012 CQG 29, 184004


def check_dimensions():
    """Dimension check with exponents of (kg, m, s, sr)."""
    def mul(*ds):
        return tuple(sum(x) for x in zip(*ds))

    def pw(d, n):
        return tuple(n * x for x in d)
    kappa = (-1, 2, 0, 0)
    J = (1, -1, -2, -1)            # Pa/sr = kg m^-1 s^-2 sr^-1
    Gd = (-1, 3, -2, 0)
    sr = (0, 0, 0, 1)
    vel = (0, 1, -1, 0)
    # G = kappa^2 J (x sr: the solid angle subtended by the shadow is dimensionless; we
    # carry sr explicitly and note that it is absorbed by the dOmega integration)
    g_from = mul(pw(kappa, 2), J, sr)
    heat = mul(kappa, J, sr, vel)  # 4 pi kappa J (T/p): W/kg = m^2 s^-3
    drag = mul(Gd, pw(kappa, -1), pw(vel, -1))   # G/(kappa w): 1/s
    ok = (g_from == Gd, heat == (0, 2, -3, 0), drag == (0, 0, -1, 0))
    log(f"dimension check: G=kappa^2 J*sr {ok[0]}, P/m [W/kg] {ok[1]}, drag rate [1/s] {ok[2]}")
    assert all(ok)
    return ok


# ----------------------------------------------------------------------------- bodies
def column(b, radii, rhos):
    """Column density Sigma(b) [kg/m^2] through a layered sphere at impact parameter b.
    radii: outer radii of the layers, increasing; rhos: their densities."""
    b = np.asarray(b, dtype=float)
    S = np.zeros_like(b)
    r_in = 0.0
    for R, rho in zip(radii, rhos):
        outer = np.sqrt(np.clip(R * R - b * b, 0, None))
        inner = np.sqrt(np.clip(r_in * r_in - b * b, 0, None))
        S += 2 * rho * (outer - inner)
        r_in = R
    return S


def body_stats(radii, rhos, kappas):
    Rmax = radii[-1]
    # Gauss-Legendre in s = sqrt(1-(b/R)^2)-like variable is overkill; use dense trapezoid in b
    b = np.linspace(0, Rmax, 200001)
    S = column(b, radii, rhos)
    dA = 2 * np.pi * b
    mass = integrate.trapezoid(S * dA, b)
    S2 = integrate.trapezoid(S * S * dA, b)
    Sw = S2 / mass                                    # Sigma-weighted mean column
    out = {"mass": mass, "Sigma_center": float(S[0]), "Sigma_weighted": Sw,
           "first_order_coeff": 0.5 * Sw}            # 1 - m_eff/m ~= kappa * coeff
    meff = []
    for k in kappas:
        meff.append(integrate.trapezoid((-np.expm1(-k * S)) * dA, b) / k / mass if k > 0 else 1.0)
    out["meff_over_m"] = meff
    return out


def earth_layers():
    """3-layer approximation to PREM (Dziewonski & Anderson 1981; layer values approximate):
    inner core 1221.5 km at 12.9 t/m^3, outer core to 3480 km at 10.9 t/m^3, mantle+crust
    density fixed so that the total mass is M_E."""
    r1, r2, r3 = 1.2215e6, 3.480e6, R_E
    rho1, rho2 = 12900.0, 10900.0
    m12 = 4 / 3 * np.pi * (rho1 * r1**3 + rho2 * (r2**3 - r1**3))
    rho3 = (M_E - m12) / (4 / 3 * np.pi * (r3**3 - r2**3))
    return [r1, r2, r3], [rho1, rho2, rho3]


# ----------------------------------------------------------------------------- drag checks
def drag_coefficient_galilean(beta=1e-4):
    """<|u| u_z> for u = w n - v z, n isotropic, in units of w^2; expect -(4/3) beta."""
    f = lambda mu: np.sqrt(1 - 2 * beta * mu + beta**2) * (mu - beta)
    val = 0.5 * integrate.quad(f, -1, 1, epsabs=1e-15, epsrel=1e-13)[0]
    return val / beta  # expect -4/3


def drag_coefficient_massless(beta=1e-4):
    """Rest-frame force on an absorbing body moving through isotropic radiation, exact
    Lorentz transformation: I'(mu') = I / (gamma^4 (1 + beta mu')^4).
    F'_z = (sigma/c) 2 pi I Int mu' I'/I dmu'. Returns F'_z / (sigma I beta / c); expect -16 pi/3."""
    g = 1 / np.sqrt(1 - beta**2)
    f = lambda mu: mu / (g**4 * (1 + beta * mu) ** 4)
    val = 2 * np.pi * integrate.quad(f, -1, 1, epsabs=1e-16, epsrel=1e-13)[0]
    return val / beta


# ----------------------------------------------------------------------------- two-sphere MC
def uniform_ball(rng, n):
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    r = rng.random(n) ** (1 / 3)
    return v * r[:, None]


def t_exit(x, u, cz, R=1.0):
    """distance from x (inside the sphere centred (0,0,cz), radius R) along unit u to its surface"""
    y = x.copy()
    y[:, 2] -= cz
    b = np.einsum("ij,ij->i", y, u)
    cc = np.einsum("ij,ij->i", y, y) - R * R
    return -b + np.sqrt(b * b - cc)


def mc_pairs(tau, d, n, rng, chunk=250_000):
    """F / F_Newton for two identical uniform unit spheres, kappa*rho*R = tau, centres
    distance d apart (sphere 2 at +z). Estimator: F = kappa^2 J rho^2 Int dV1 dV2
    z.u/r^2 exp(-kappa rho (t1 + t2)), t1 = path in sphere 1 from x1 towards sphere 2,
    t2 = path in sphere 2 beyond x2 (away from sphere 1)."""
    acc = []
    left = n
    while left > 0:
        m = min(chunk, left)
        x1 = uniform_ball(rng, m)
        x2 = uniform_ball(rng, m)
        x2[:, 2] += d
        sep = x2 - x1
        r = np.linalg.norm(sep, axis=1)
        u = sep / r[:, None]
        w = u[:, 2] / r**2
        if tau > 0:
            t1 = t_exit(x1, u, 0.0)
            t2 = t_exit(x2, u, d)
            w = w * np.exp(-tau * (t1 + t2))
        acc.append(w)
        left -= m
    w = np.concatenate(acc) * d * d
    return w.mean(), w.std(ddof=1) / np.sqrt(len(w))


def chord(p, u, cz, R=1.0):
    """chord length of the line p + s u through the sphere centred (0,0,cz), and the
    parameter s of its midpoint (nan-free: chord 0 if missed)"""
    y = p.copy()
    y[:, 2] -= cz
    b = np.einsum("ij,ij->i", y, u)
    cc = np.einsum("ij,ij->i", y, y) - R * R
    disc = b * b - cc
    L = 2 * np.sqrt(np.clip(disc, 0, None))
    return L, -b


def mc_lines(tau, d, n, rng, chunk=500_000):
    """Same quantity from random lines: lines hitting sphere 1 (measure 2 pi^2 R^2 for
    unoriented lines), contribution J (1-e^{-tau L1})(1-e^{-tau L2}) s_z, s = unit vector
    along the line from sphere 1 towards sphere 2. Thin limit uses tau^2 L1 L2."""
    acc = []
    left = n
    while left > 0:
        m = min(chunk, left)
        u = rng.normal(size=(m, 3))
        u /= np.linalg.norm(u, axis=1)[:, None]
        # point uniform on the unit disk perpendicular to u, through the origin
        a = np.cross(u, np.array([0.0, 0.0, 1.0]))
        bad = np.linalg.norm(a, axis=1) < 1e-8
        a[bad] = np.cross(u[bad], np.array([1.0, 0.0, 0.0]))
        a /= np.linalg.norm(a, axis=1)[:, None]
        bvec = np.cross(u, a)
        rr = np.sqrt(rng.random(m))
        ph = 2 * np.pi * rng.random(m)
        p = (rr * np.cos(ph))[:, None] * a + (rr * np.sin(ph))[:, None] * bvec
        L1, s1 = chord(p, u, 0.0)
        L2, s2 = chord(p, u, d)
        sign = np.sign(s2 - s1)
        if tau > 0:
            val = -np.expm1(-tau * L1) * -np.expm1(-tau * L2) / tau**2
        else:
            val = L1 * L2
        val = np.where(L2 > 0, val * sign * u[:, 2], 0.0)
        acc.append(val)
        left -= m
    v = np.concatenate(acc)
    # F/F_N = J * 2 pi^2 * E[..] * tau^2 / (J tau^2 (4 pi/3)^2 / d^2)
    norm = 2 * np.pi**2 * d * d / (4 * np.pi / 3) ** 2
    return norm * v.mean(), norm * v.std(ddof=1) / np.sqrt(len(v))


def meff_uniform(tau):
    """m_eff/m for a uniform sphere with kappa rho R = tau (R = 1)."""
    if tau == 0:
        return 1.0
    al = 2 * tau
    I = 0.5 - 1 / al**2 + np.exp(-al) * (1 / al + 1 / al**2)
    return (2 * np.pi / tau) * I / (4 * np.pi / 3)


# ----------------------------------------------------------------------------- main
def main():
    res = {}
    check_dimensions()

    # --- drag coefficients
    cg = drag_coefficient_galilean()
    cm = drag_coefficient_massless()
    log(f"drag check (Galilean corpuscles): <|u|u_z>/(w^2 beta) = {cg:.6f}  (expect -4/3 = {-4/3:.6f})")
    log(f"drag check (massless, exact Lorentz): F'/(sigma I beta/c) = {cm:.6f}  (expect -16pi/3 = {-16*np.pi/3:.6f})")
    res["drag_check"] = {"galilean": cg, "galilean_expected": -4 / 3,
                         "massless": cm, "massless_expected": -16 * np.pi / 3}

    # --- bodies
    rE, dE = earth_layers()
    kap_list = [1e-12, 1e-11, 3e-11]
    earth3 = body_stats(rE, dE, kap_list)
    earthU = body_stats([R_E], [M_E / (4 / 3 * np.pi * R_E**3)], kap_list)
    moon = body_stats([R_M], [M_M / (4 / 3 * np.pi * R_M**3)], kap_list)
    log(f"Earth 3-layer: mantle rho = {dE[2]:.0f} kg/m^3, mass check {earth3['mass']:.4e} kg")
    for name, bs in [("Earth (3-layer)", earth3), ("Earth (uniform)", earthU), ("Moon (uniform)", moon)]:
        log(f"{name:16s}: Sigma_centre = {bs['Sigma_center']:.3e} kg/m^2, Sigma-weighted <Sigma> = "
            f"{bs['Sigma_weighted']:.3e}, 1 - m_eff/m = kappa*{bs['first_order_coeff']:.3e}; "
            f"m_eff/m at kappa={kap_list}: {[round(x, 6) for x in bs['meff_over_m']]}")
    res["bodies"] = {"earth_3layer": earth3, "earth_uniform": earthU, "moon": moon,
                     "earth_layers": {"radii_m": rE, "rho": dE}}
    Sig_c = earth3["Sigma_center"]

    # --- shielding bounds on kappa
    dcoef = earth3["first_order_coeff"] - moon["first_order_coeff"]
    llr_abs = abs(LLR_EP[0]) + 2 * LLR_EP[1]   # ~2 sigma
    bounds = {
        "opacity: kappa*Sigma_centre(Earth) = 1": 1 / Sig_c,
        "Laplace (via Poincare 1908): <= 1e-7 through Earth": LAPLACE_FRAC / Sig_c,
        "lab G experiment (Unnikrishnan & Gillies 2000)": H_LAB,
        "LLR eclipse shielding (Eckhardt 1990)": H_ECKHARDT,
        "LLR equivalence principle Earth-Moon (this work, from WTB 2012)": llr_abs / dcoef,
    }
    log(f"Earth-Moon self-shielding difference: Delta(m_G/m_I) = -kappa * {dcoef:.3e} kg/m^2")
    for k, v in bounds.items():
        log(f"  kappa bound  {k:62s}: {v:.2e} m^2/kg")
    res["kappa_bounds"] = bounds
    kap_best = min(bounds.values())

    # --- heating / drag window
    P_max = P_EARTH / M_E
    tau_d_min = 2 * T_SS                      # orbit-decay time tau_d/2 >= age of solar system
    kap_star = np.sqrt(32 * np.pi**2 * G**2 * tau_d_min / (3 * P_max))
    log(f"Earth heat per kg P_max = {P_max:.3e} W/kg; required tau_d >= {tau_d_min/yr:.3e} yr")
    log(f"heat AND drag window opens only for kappa >= kappa* = {kap_star:.3e} m^2/kg")
    res["window"] = {"P_max_W_per_kg": P_max, "tau_d_min_yr": tau_d_min / yr, "kappa_star": kap_star}

    def heat(kappa, w, massless=False):
        return (4 * np.pi * G * c / kappa) if massless else 2 * np.pi * G * w / kappa

    def tau_d(kappa, w):
        return 3 * kappa * w / (16 * np.pi * G)

    rows = {}
    for label, kap in [("opacity", bounds["opacity: kappa*Sigma_centre(Earth) = 1"]),
                       ("Eckhardt", H_ECKHARDT),
                       ("LLR-EP", bounds["LLR equivalence principle Earth-Moon (this work, from WTB 2012)"])]:
        w_drag = 16 * np.pi * G * tau_d_min / (3 * kap)      # minimum w allowed by drag
        w_heat = P_max * kap / (2 * np.pi * G)                # maximum w allowed by heating
        row = {
            "kappa": kap,
            "massless_heating_W_per_kg": heat(kap, c, True),
            "massless_heating_over_Earth": heat(kap, c, True) / P_max,
            "massless_tau_d_s": tau_d(kap, c),
            "massless_orbit_decay_yr": tau_d(kap, c) / 2 / yr,
            "w_min_drag_m_s": w_drag, "w_min_drag_over_c": w_drag / c,
            "heating_at_w_min_W_per_kg": heat(kap, w_drag), "heating_excess_at_w_min": heat(kap, w_drag) / P_max,
            "w_max_heat_m_s": w_heat,
            "orbit_decay_at_w_max_yr": tau_d(kap, w_heat) / 2 / yr,
            "shortfall_factor_product": (kap_star / kap) ** 2,
            "shortfall_each_at_geometric_mean_w": kap_star / kap,
        }
        rows[label] = row
        log(f"[kappa = {kap:.2e} ({label})] massless: P/m = {row['massless_heating_W_per_kg']:.2e} W/kg "
            f"({row['massless_heating_over_Earth']:.1e} x Earth), orbit decay {row['massless_orbit_decay_yr']:.2e} yr; "
            f"drag-OK needs w >= {w_drag:.2e} m/s = {w_drag/c:.1e} c -> P/m = {row['heating_at_w_min_W_per_kg']:.2e} W/kg "
            f"({row['heating_excess_at_w_min']:.1e} x Earth); heat-OK needs w <= {w_heat:.2e} m/s -> orbit decays in "
            f"{row['orbit_decay_at_w_max_yr']:.1e} yr; combined shortfall (heat x drag) = {row['shortfall_factor_product']:.1e}")
    res["at_bounds"] = rows

    # Poincare's numbers (w = 24e17 c) with the Laplace bound, for comparison only
    kapL = bounds["Laplace (via Poincare 1908): <= 1e-7 through Earth"]
    wP = 24e17 * c
    res["poincare_compare"] = {"w": wP, "kappa_laplace": kapL, "P_per_kg": heat(kapL, wP),
                               "dT_per_s_cp1000": heat(kapL, wP) / 1000.0,
                               "orbit_decay_yr": tau_d(kapL, wP) / 2 / yr}
    log(f"Poincare's w = 24e17 c with Laplace's kappa = {kapL:.1e}: P/m = {heat(kapL, wP):.1e} W/kg "
        f"(~{heat(kapL, wP)/1000:.0e} K/s at c_p = 1 kJ/kg/K; Poincare wrote 1e26 deg/s), "
        f"orbit decay {tau_d(kapL, wP)/2/yr:.1e} yr")

    # Earth today, if gravity were Le Sage with kappa at the opacity bound: drag on Earth
    kap_o = bounds["opacity: kappa*Sigma_centre(Earth) = 1"]
    a_drag = 16 * np.pi / 3 * G / (kap_o * c) * v_E
    res["earth_drag_massless_opacity"] = {"a_drag_m_s2": a_drag, "over_solar_gravity": a_drag / 5.93e-3}
    log(f"massless flux at opacity bound: drag on Earth {a_drag:.2e} m/s^2 = {a_drag/5.93e-3:.2e} x the Sun's pull")

    # --- partly elastic variants (analytic; numbers for the report)
    # re-emission isotropic in body frame at fraction beta of incoming speed:
    #   G = kappa_t^2 J (1-beta); P/m = 2 pi G w (1+beta)/kappa_t; tau_d = 3 kappa_t w (1-beta)/(16 pi G)
    pe = {}
    for beta in [0.0, 0.5, 0.9, 1.0]:
        pe[str(beta)] = {"heat_per_G_rel": 1 + beta, "drag_rate_per_G_rel": (1 / (1 - beta)) if beta < 1 else float("inf"),
                         "G_rel_at_fixed_kappa_J": 1 - beta}
    res["partly_elastic"] = pe
    log("partly elastic (re-emission at beta*w): heating per unit G x(1+beta), drag rate per unit G x1/(1-beta), "
        "G x(1-beta); beta=1 (elastic) gives G=0. Full absorption is the strongest version.")

    # --- two-sphere Monte Carlo
    rng = np.random.default_rng(20261201)
    taus = [0.0, 0.1, 0.5]
    ds = [2.05, 2.5, 3.0, 5.0, 10.0, 20.0]
    N = 2_000_000
    mc = {}
    for tau in taus:
        pred = meff_uniform(tau) ** 2
        for d in ds:
            m, e = mc_pairs(tau, d, N, rng)
            mc[f"pairs_tau{tau}_d{d}"] = {"tau": tau, "d": d, "F_over_FN": m, "err": e,
                                         "farfield_pred": pred, "dev_sigma": (m - pred) / e}
            log(f"MC pairs  tau={tau:4.2f} d={d:5.2f}R: F/F_N = {m:.5f} +- {e:.5f}; far-field (m_eff/m)^2 = {pred:.5f}; "
                f"diff = {(m-pred)/pred*100:+.2f}% ({(m-pred)/e:+.1f} sigma)")
    for tau in taus:
        for d in [2.5, 3.0]:
            m, e = mc_lines(tau, d, 8_000_000, rng)
            pred = meff_uniform(tau) ** 2
            mc[f"lines_tau{tau}_d{d}"] = {"tau": tau, "d": d, "F_over_FN": m, "err": e, "farfield_pred": pred}
            log(f"MC lines  tau={tau:4.2f} d={d:5.2f}R: F/F_N = {m:.5f} +- {e:.5f}; far-field (m_eff/m)^2 = {pred:.5f}")
    res["mc_two_spheres"] = mc
    log(f"m_eff/m (uniform sphere, kappa rho R = tau): " + ", ".join(f"tau={t}: {meff_uniform(t):.6f}" for t in taus)
        + f"; first order 1 - 3 tau/4: " + ", ".join(f"{1-0.75*t:.4f}" for t in taus))

    # ------------------------------------------------------------------------- figures
    style()
    # (1) constraint map
    fig, ax = plt.subplots(figsize=(7.6, 6.4))
    kap = np.logspace(-26, 12, 600)
    w_heat = P_max * kap / (2 * np.pi * G)
    w_drag = 16 * np.pi * G * tau_d_min / (3 * kap)
    ylo, yhi = 1e-28, 1e40
    ok = w_heat > w_drag
    ax.fill_between(kap[ok], w_drag[ok], w_heat[ok], color=SERIES[1], alpha=0.25, lw=0,
                    label="heating AND drag satisfied")
    ax.axvspan(kap[0], kap_best, color=SERIES[6], alpha=0.12, lw=0, label="all shielding bounds satisfied")
    ax.plot(kap, w_heat, color=SERIES[1], label="heating = Earth's 47 TW (allowed below)")
    ax.plot(kap, w_drag, color=SERIES[0], label="orbit-decay time = 4.57 Gyr (allowed above)")
    ax.axhline(c, color=INK2, lw=1, ls=":")
    ax.text(3e-26, c * 8, "w = c", color=INK2, fontsize=8)
    cols = [SERIES[2], SERIES[5], SERIES[3], SERIES[6], SERIES[7]]
    short = ["Earth not opaque", "Laplace 1e-7 (via Poincaré)", "lab, Zürich G", "LLR eclipse (Eckhardt)",
             "LLR Earth–Moon EP (here)"]
    for (k, v), col, sl in zip(bounds.items(), cols, short):
        ax.axvline(v, color=col, lw=1.3, ls="--", label=f"{sl}: κ ≤ {v:.0e} (allowed left)")
    ystar = P_max * kap_star / (2 * np.pi * G)
    ax.plot([kap_star], [ystar], "o", color=SERIES[7], ms=6, zorder=5)
    ax.annotate(f"window opens at κ* = {kap_star:.1e}", (kap_star, ystar), xytext=(1e-6, 1e-12), fontsize=8,
                color=SERIES[7], arrowprops=dict(arrowstyle="->", color=SERIES[7], lw=0.8))
    ax.annotate("", xy=(kap_best, 1e-22), xytext=(kap_star, 1e-22),
                arrowprops=dict(arrowstyle="<->", color=INK2, lw=0.8))
    ax.text(np.sqrt(kap_best * kap_star), 1e-20, f"gap ×{kap_star/kap_best:.0e} in κ", ha="center",
            fontsize=8, color=INK2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(kap[0], kap[-1])
    ax.set_ylim(ylo, yhi)
    ax.set_xlabel("κ = absorption cross-section per kg  [m²/kg]")
    ax.set_ylabel("corpuscle speed w  [m/s]")
    ax.set_title("Le Sage push-gravity: the allowed regions never meet")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=7, ncol=2)
    save(fig, "k7/sa2_lesage_map.png")

    # (2) two-sphere check
    from matplotlib.ticker import ScalarFormatter, NullFormatter
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(6.4, 6.0), sharex=True,
                                  gridspec_kw={"height_ratios": [2, 1.2]})
    for i, tau in enumerate(taus):
        dd = np.array(ds)
        m = np.array([mc[f"pairs_tau{tau}_d{d}"]["F_over_FN"] for d in ds])
        e = np.array([mc[f"pairs_tau{tau}_d{d}"]["err"] for d in ds])
        pr = meff_uniform(tau) ** 2
        ax.errorbar(dd, m, yerr=e, fmt="o", color=SERIES[i], ms=4, capsize=2,
                    label=f"Monte Carlo, κρR = {tau}")
        ax.plot([1.9, 25], [pr] * 2, color=SERIES[i], lw=1, ls="--",
                label=f"formula (m_eff/m)² = {pr:.4f}")
        ax2.errorbar(dd * (1 + 0.03 * (i - 1)), (m - pr) / pr * 100, yerr=e / pr * 100, fmt="o",
                     color=SERIES[i], ms=4, capsize=2, label=f"κρR = {tau}")
    ax2.axhline(0, color=INK2, lw=0.8)
    ax.set_xscale("log")
    for a_ in (ax, ax2):
        a_.xaxis.set_major_formatter(ScalarFormatter())
        a_.set_xticks([2, 3, 5, 10, 20])
        a_.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xlabel("centre distance d / R  (spheres touch at d = 2R)")
    ax.set_ylabel("shadow force / (G m₁ m₂ / d²)")
    ax2.set_ylabel("MC − formula  [%]")
    ax.set_title("Two equal spheres in an absorbed isotropic flux")
    ax.legend(fontsize=7, loc="center right")
    ax2.legend(fontsize=7, ncol=3, loc="lower right")
    save(fig, "k7/sa2_lesage_spheres.png")

    with open(OUT / "sa2_lesage_results.json", "w") as f:
        json.dump(res, f, indent=1, default=float)
    with open(OUT / "sa2_lesage_log.txt", "w") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
