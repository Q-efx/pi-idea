"""K7.sa1 A1.2a - Refilling the evacuated, rigid, insulated 1 m^3 cube.

(1) Hydrodynamic limit, quiet outside air (orifice + tank).
    Energy balance of the rigid insulated cube (no work, no heat):
        dU = h0 dm,  h0 = cp T0  (stagnation enthalpy of the quiet outside air)
    =>  U = cp T0 m.  At the end p = p0, and U = p0 V/(g-1) for any temperature
    distribution (ideal gas, constant cv), so
        m = p0 V/(g R T0) = rho0 V/g,   mass-averaged T = U/(m cv) = g T0.
    The flow law (orifice size, discharge coefficient, valve history) only changes
    the clock.  Mixed tank: T = g T0 from the first instant.  No mixing: each parcel
    arrives at T0 (its h = h0) and is then compressed isentropically from its entry
    pressure p_e:  T = T0 (p0/p_e)^((g-1)/g); since m(p) = V p/(g R T0) is linear in p,
    the parcel that entered at q = p_e/p0 is also the mass fraction q.
    Energy ledger: U_end = m cv T0 (what those molecules had outside) + p0 V0
    (work of the outside air pushing them in), V0 = m/rho0 = V/g.
(2) Illustration (assumed heat-transfer coefficient): real walls.
(3) Effusion limit (hole << mean free path).  Molecules cross the hole one by one;
    the flux-weighted energy per crossing molecule is 2kT (translational) + (f-3)/2 kT
    (internal), i.e. (f+1)/2 kT, vs the enthalpy (f+2)/2 kT per molecule in (1).
        dN/dt = (A/4)(n0 vbar0 - n vbar),  dE/dt = (A/4)(n0 vbar0 eps0 - n vbar eps).

Run:  .venv/bin/python experiments/k7/sa1_cube_refill.py   (about 10 s)
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, k_B, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

g = 1.4
R_AIR, T0, P0, V = 287.05, 293.15, 101325.0, 1.0
CV, CP = R_AIR / (g - 1), g * R_AIR / (g - 1)
RHO0 = P0 / (R_AIR * T0)
C0 = np.sqrt(g * R_AIR * T0)
M_AIR = 0.0289647          # kg/mol (dry air)
N_A = 6.02214076e23
PCRIT = (2 / (g + 1)) ** (g / (g - 1))


def mdot_nozzle(p, area, cd):
    """isentropic orifice from the quiet outside air (p0, T0) into pressure p."""
    r = max(p / P0, PCRIT)
    if r >= 1.0:
        return 0.0
    return cd * area * P0 * np.sqrt(2 * g / ((g - 1) * R_AIR * T0) * (r ** (2 / g) - r ** ((g + 1) / g)))


def fill(law, args, heat=0.0, t_max=1e4):
    """state (m, U); law(p, t, *args) -> mass flow; heat = hA (W/K) to walls at T0."""
    def rhs(t, y):
        m, U = y
        p = (g - 1) * U / V
        md = law(p, t, *args)
        T = U / (m * CV) if m > 0 else T0
        return [md, CP * T0 * md - heat * (T - T0)]

    def done(t, y):
        return (g - 1) * y[1] / V - P0 * (1 - 1e-9)
    done.terminal = True
    if heat > 0:
        done = None
    sol = solve_ivp(rhs, (0, t_max), [1e-12, CP * T0 * 1e-12], method="DOP853", rtol=1e-12,
                    atol=[1e-15, 1e-9], events=done, dense_output=True, max_step=t_max / 200)
    return sol


def law_nozzle(p, t, area, cd):
    return mdot_nozzle(p, area, cd)


def law_linear(p, t, k):
    return max(k * (P0 - p), 0.0)


def law_valve(p, t, area, t_open):
    return mdot_nozzle(p, area * min(t / t_open, 1.0), 1.0)


def main():
    print("=" * 78)
    print("K7.sa1 A1.2a  Refilling the evacuated 1 m^3 cube")
    print("=" * 78)
    out = {}
    m_exp = RHO0 * V / g
    print(f"  prediction (energy balance): m = rho0 V/g = {m_exp:.6f} kg ({1/g:.4f} of {RHO0*V:.6f} kg), "
          f"T_mean = g T0 = {g*T0:.2f} K = {g*T0-273.15:.2f} C")
    print(f"  ledger: U_end = p0V/(g-1) = {P0*V/(g-1)/1e3:.3f} kJ = m cv T0 {m_exp*CV*T0/1e3:.3f} kJ "
          f"(those molecules outside) + p0 V0 {P0*V/g/1e3:.3f} kJ (push of the outside air), V0 = V/g = {V/g:.4f} m3")
    cases = [("orifice 1 cm2, Cd 0.61", law_nozzle, (1e-4, 0.61)),
             ("orifice 10 cm2, Cd 1", law_nozzle, (1e-3, 1.0)),
             ("orifice 100 cm2, Cd 0.8", law_nozzle, (1e-2, 0.8)),
             ("linear law k (p0 - p)", law_linear, (2e-6,)),
             ("valve opening over 60 s, 5 cm2", law_valve, (5e-4, 60.0))]
    rows = []
    sols = {}
    for name, law, args in cases:
        sol = fill(law, args)
        m, U = sol.y[:, -1]
        T_mean = U / (m * CV)
        p_end = (g - 1) * U / V
        rows.append(dict(case=name, t_fill=float(sol.t[-1]), m=float(m), T_mean=float(T_mean),
                         dev_T=float(T_mean / (g * T0) - 1), p_end_over_p0=float(p_end / P0)))
        sols[name] = sol
        print(f"   {name:32s} fill time {sol.t[-1]:9.2f} s  m = {m:.6f} kg  T_mean = {T_mean:.6f} K"
              f"  (T/(gT0) - 1 = {T_mean/(g*T0)-1:+.1e})")
    out["orifice_cases"] = rows
    # stratified (no mixing): parcels by entry pressure, from the 10 cm^2 run
    sol = sols["orifice 10 cm2, Cd 1"]
    tt = np.linspace(0, sol.t[-1], 200001)
    m_t, U_t = sol.sol(tt)
    p_t = (g - 1) * U_t / V
    dm = np.diff(m_t)
    pe = 0.5 * (p_t[1:] + p_t[:-1])
    pf = p_t[-1]
    T_par = T0 * (pf / pe) ** ((g - 1) / g)
    vol = (dm * R_AIR * T_par / pf).sum()
    T_mass_mean = (dm * T_par).sum() / dm.sum()
    q_lin = np.max(np.abs(m_t / m_t[-1] - p_t / pf))
    print(f"\n  no-mixing limit (10 cm2 run): sum of parcel volumes at the end = {vol:.6f} m3 (V = 1),"
          f" mass-mean T = {T_mass_mean:.4f} K (gT0 = {g*T0:.4f})")
    print(f"   mass fraction vs entry pressure: max |m/m_end - p/p_end| = {q_lin:.1e} (linear, as derived)")
    for q in (1.0, 0.5, 0.2, 0.1, 0.01):
        print(f"   parcel that entered at p = {q:4.2f} p0 (mass fraction before it {q:4.2f}) ends at "
              f"{T0*q**(-(g-1)/g)-273.15:7.1f} C")
    for Tc in (200, 500):
        qq = (T0 / (Tc + 273.15)) ** (g / (g - 1))
        print(f"   mass fraction ending hotter than {Tc} C: {qq:.3f}")
        out[f"frac_hotter_than_{Tc}C"] = qq
    out["stratified"] = dict(volume_sum=vol, T_mass_mean=T_mass_mean, mass_vs_pressure_linear=q_lin)

    # walls: illustration with an ASSUMED h A = 60 W/K (h ~ 10 W/m^2K, 6 m^2)
    print("\n  illustration, NOT adiabatic: walls at 20 C, assumed hA = 60 W/K (h ~ 10 W/m2K on 6 m2):")
    wall = []
    for name, law, args in cases[:3]:
        sw = fill(law, args, heat=60.0, t_max=sols[name].t[-1] * 3 + 60)
        ts = np.linspace(0, sw.t[-1], 4000)
        m_w, U_w = sw.sol(ts)
        T_w = U_w / (m_w * CV)
        k = np.argmax(T_w[5:]) + 5
        wall.append(dict(case=name, T_peak_C=float(T_w[k] - 273.15), t_peak=float(ts[k]),
                         T_end_C=float(T_w[-1] - 273.15), m_end=float(m_w[-1])))
        print(f"   {name:32s} peak {T_w[k]-273.15:6.1f} C at {ts[k]:7.1f} s; after {ts[-1]:6.0f} s: "
              f"{T_w[-1]-273.15:5.1f} C, m = {m_w[-1]:.4f} kg")
    out["walls_illustration_hA60"] = wall

    # -------------------------------------------------------------- effusion
    print("\n  effusion limit (rate equations, x = N/N0, tau = T/T0, s = t A vbar0/(4V)):")
    eff = {}
    for f, label in ((5, "air (f = 5, vibrations frozen)"), (3, "monatomic (f = 3)")):
        def rhs(s, y):
            x, e = y                                   # e = E/(N0 k T0)
            tau = 2 * e / (f * x)
            return [1 - x * np.sqrt(tau), (f + 1) / 2 * (1 - x * tau ** 1.5)]
        s0 = 1e-10
        se = np.concatenate([[s0], np.geomspace(1e-6, 30, 600)])
        sol_e = solve_ivp(rhs, (s0, 30), [s0, (f + 1) / 2 * s0], method="DOP853", rtol=1e-12,
                          atol=1e-16, t_eval=se)
        x, e = sol_e.y
        tau = 2 * e / (f * x)
        mono = bool(np.all(np.diff(tau) <= 1e-12))
        # gross flows
        gin = (f + 1) / 2 * sol_e.t                    # energy carried in (units N0 k T0)
        gout = gin - e
        surplus = e - f / 2 * x                        # energy above what the present molecules would have at T0
        eff[f] = dict(T_initial_C=float(T0 * (f + 1) / f - 273.15), tau_start=float(tau[0]),
                      monotone=mono, tau_end=float(tau[-1]), x_end=float(x[-1]),
                      tau_at_s1=float(np.interp(1, sol_e.t, tau)), x_at_s1=float(np.interp(1, sol_e.t, x)),
                      max_surplus=float(surplus.max()), s_max_surplus=float(sol_e.t[np.argmax(surplus)]),
                      surplus_end=float(surplus[-1]), sol=(sol_e.t, x, tau, surplus))
        print(f"   {label:30s} first gas at {tau[0]:.4f} T0 = {T0*tau[0]-273.15:6.2f} C; T falls monotonically: "
              f"{mono}; at s = 1: T = {T0*eff[f]['tau_at_s1']-273.15:.2f} C, N = {eff[f]['x_at_s1']:.4f} N0;"
              f" s = 30: tau = {tau[-1]:.8f}, x = {x[-1]:.8f}")
        print(f"   {'':30s} energy above (present molecules at T0): max {surplus.max():.4f} N0kT0 at s = "
              f"{eff[f]['s_max_surplus']:.2f}, at s = 30: {surplus[-1]:.1e} (carried back out by the faster "
              f"leaving molecules)")
    # numbers for a real pinhole
    mu_air = 1.81e-5                                   # Pa s at 20 C (to verify)
    lam_visc = mu_air / P0 * np.sqrt(np.pi * R_AIR * T0 / 2)
    d_hs = 3.7e-10                                     # effective hard-sphere diameter of air (to verify)
    lam_hs = k_B * T0 / (np.sqrt(2) * np.pi * d_hs ** 2 * P0)
    vbar = np.sqrt(8 * R_AIR * T0 / np.pi)
    hole = lam_visc / 10
    area = np.pi * hole ** 2 / 4
    t0 = 4 * V / (area * vbar)
    print(f"\n   mean free path at 1 atm, 20 C: {lam_visc*1e9:.1f} nm (viscosity definition, mu = 1.81e-5 Pa s) / "
          f"{lam_hs*1e9:.1f} nm (hard spheres, d = 0.37 nm); mean speed {vbar:.1f} m/s")
    print(f"   hole d = lambda/10 = {hole*1e9:.1f} nm: fill e-folding time 4V/(A vbar) = {t0:.2e} s = "
          f"{t0/3.156e7:.2e} years;  d = lambda: {t0/100/3.156e7:.2e} years")
    n0 = P0 / (k_B * T0)
    t_wall = 1.0 / vbar
    print(f"   inside, a molecule crosses the cube in ~{t_wall*1e3:.1f} ms and hits a wall: the gas takes the wall "
          f"temperature long before the 78.6 C transient could show.")
    out["effusion"] = {str(f): {k: v for k, v in d.items() if k != "sol"} for f, d in eff.items()}
    out["pinhole"] = dict(lambda_visc_nm=lam_visc * 1e9, lambda_hs_nm=lam_hs * 1e9, vbar=vbar, hole_nm=hole * 1e9,
                          t_efold_s=t0, t_efold_years=t0 / 3.156e7, n0=n0)
    (HERE / "sa1_cube_refill.json").write_text(json.dumps(out, indent=1))

    # ------------------------------------------------------------------ figure
    style()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    ax = axs[0]
    qq = np.geomspace(1e-3, 1, 400)
    ax.semilogx(qq, T0 * qq ** (-(g - 1) / g) - 273.15, color=SERIES[0], lw=2.0,
                label="no mixing: parcel that entered at p = q·p₀")
    ax.axhline(g * T0 - 273.15, color=SERIES[1], lw=2.0, label="fully mixed (all the time): γT₀")
    ax.axhline(T0 - 273.15, color=INK2, lw=0.8, ls=":", label="outside air, 20 °C")
    ax.set_xlabel("q = mass already inside when the parcel entered / final mass")
    ax.set_ylabel("final temperature of the parcel (°C)")
    ax.set_ylim(0, 800)
    ax.set_title("Same mean (137 °C), different spread")
    ax.legend(loc="upper right")
    ax = axs[1]
    for k, (name, law, args) in enumerate(cases):
        s_ = sols[name]
        ts = np.geomspace(1e-3, s_.t[-1], 400)
        m_, U_ = s_.sol(ts)
        ax.semilogx(ts, m_ / (RHO0 * V), color=SERIES[k], lw=1.6,
                    label=f"{name} (fill {s_.t[-1]:.1f} s)")
    ax.axhline(1 / g, color=INK2, lw=0.8, ls=":")
    ax.text(1.2e-3, 1 / g + 0.015, "1/γ = 0.714 of the air the cube held", fontsize=8, color=INK2)
    ax.set_xlabel("time since opening (s)")
    ax.set_ylabel("mass in the cube / mass of 1 m³ of outside air")
    ax.set_title("Inflow laws differ, end state does not")
    ax.legend(loc="center left", fontsize=7)
    ax = axs[2]
    for k, f in enumerate((5, 3)):
        s_, x_, tau_, sur_ = eff[f]["sol"]
        ax.semilogx(s_, T0 * tau_ - 273.15, color=SERIES[k], lw=2.0,
                    label=f"effusion, {'air (f = 5)' if f == 5 else 'monatomic (f = 3)'}")
    ax.axhline(g * T0 - 273.15, color=SERIES[2], lw=1.2, ls="--", label="hydrodynamic fill, mixed: 137 °C")
    ax.axhline(T0 - 273.15, color=INK2, lw=0.8, ls=":")
    ax.set_xlabel("time / (4V / (A v̄))")
    ax.set_ylabel("gas temperature in the cube (°C)")
    ax.set_ylim(0, 150)
    ax.set_title("Pinhole (effusion): mild, temporary heating")
    ax.legend(loc="lower left")
    fig.tight_layout()
    save(fig, "k7/sa1_cube_refill.png")


if __name__ == "__main__":
    main()
