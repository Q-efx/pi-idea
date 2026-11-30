"""E5 - Put the teenage ingredients together CONSISTENTLY and compare with measurements.

The teenage move 'replace energy with pi and time with 2*pi*r' breaks units (E1).
It becomes consistent once the two constants that physicists set to 1 are restored:
    time of one trip around the ring:  T = 2*pi*r / c          (time <-> length via c)
    phase turned during that trip:     phi = E*T / hbar         (energy <-> angle via hbar)

The ring model: energy E = m c^2 circulating at speed c around a ring of radius r,
carrying charge e (an 'electron' made of circulating energy - a Contact-style ring).
P = U*I comes back literally: U = E/e, I = e/T, P = U*I = E/T.

Two readings of 'one circle':
  * phi = 2*pi per trip (one full phase turn, E = h*f)
  * phi = pi   per trip (the user's pi: half a phase turn per full trip)

Then two textbook checks where pi and a closed circle give real measured numbers:
  * Bohr's hydrogen: a whole number of wavelengths fits the circle, 2*pi*r = n*lambda
  * The Sun's temperature from 1361 W/m^2 (= N/(m*s), one of the remembered units)
"""
import numpy as np

from common import (INK2, SERIES, alpha, c, e, eps0, g_e_measured, h, hbar, k_B, m_e, m_p, mu_B,
                    mu_e_measured, save, sigma_SB, style)
import matplotlib.pyplot as plt

EV = e


def ring(phi):
    E = m_e * c**2
    r = phi * hbar * c / (2 * np.pi * E)
    T = 2 * np.pi * r / c
    U, I = E / e, e / T
    return dict(r=r, T=T, f=1 / T, U=U, I=I, P=U * I, F=E / r, L=(E / c) * r,
                mu=I * np.pi * r**2)


def main():
    style()
    print("=" * 78)
    print("E5a A ring of circulating energy m_e c^2 with charge e")
    print("=" * 78)
    full, half = ring(2 * np.pi), ring(np.pi)
    rows = [
        ("radius r", "r", "m", 1), ("time for one trip T", "T", "s", 1),
        ("voltage U = E/e", "U", "kV", 1e-3), ("current I = e/T", "I", "A", 1),
        ("power P = U*I", "P", "MW", 1e-6), ("force holding it on the circle F", "F", "N", 1),
        ("angular momentum L (unit N*m*s)", "L", "hbar", 1 / hbar),
        ("magnetic moment mu = I * pi r^2", "mu", "mu_B", 1 / mu_B),
    ]
    print(f"  {'':36s} {'full turn per trip':>20s} {'half turn (pi) per trip':>24s}")
    for name, key, unit, scale in rows:
        print(f"  {name:36s} {full[key]*scale:16.4g} {unit:4s} {half[key]*scale:19.4g} {unit:4s}")
    print(f"\n  measured electron:  spin = 0.5 hbar,  magnetic moment = {mu_e_measured/mu_B:.6f} mu_B")
    g_model = full["mu"] / (full["L"] * e / (2 * m_e))
    print(f"  ring model g-factor = {g_model:.3f} for ANY radius;  measured g = {g_e_measured:.8f}")
    print("  -> full-turn ring: magnetic moment right (0.1%), spin twice too big")
    print("     pi ring:        spin right (exactly hbar/2), magnetic moment half too small")
    print("     A classical ring cannot get both: that factor 2 is what Dirac's equation (1928)")
    print("     explained. The remaining 0.116% is quantum electrodynamics; its first term is")
    print(f"     alpha/(2*pi) = {alpha/(2*np.pi):.7f}  vs measured (g-2)/2 = {g_e_measured/2-1:.7f}")
    print("  The pi reading is the real spin-1/2 property: turn an electron or neutron once")
    print("  around (2*pi) and its quantum state picks up e^(i*pi) = -1 (neutron experiments, 1975).")

    print("\n" + "=" * 78)
    print("E5b Bohr's hydrogen: a closed circle holds a whole number of waves")
    print("=" * 78)
    E1 = m_e * e**4 / (8 * eps0**2 * h**2)
    mu_red = m_e * m_p / (m_e + m_p)
    E1_red = E1 * mu_red / m_e
    E1_meas = 13.598434599702          # eV, NIST ionisation energy of hydrogen
    a0 = 4 * np.pi * eps0 * hbar**2 / (m_e * e**2)
    R_H = E1_red / (h * c)
    lam_Ha = 1 / (R_H * (1 / 4 - 1 / 9))
    lam_Ha_meas = 656.4614e-9          # m, H-alpha vacuum wavelength
    print(f"  2*pi*r = n*lambda + Coulomb force  ->  r1 = {a0*1e12:.3f} pm,  v1 = alpha*c = {alpha*c/1e3:.0f} km/s")
    print(f"  ionisation energy: {E1/EV:.4f} eV, with proton recoil {E1_red/EV:.5f} eV,"
          f"  measured {E1_meas:.5f} eV")
    print(f"  red Balmer line H-alpha: {lam_Ha*1e9:.3f} nm,  measured {lam_Ha_meas*1e9:.3f} nm")

    print("\n" + "=" * 78)
    print("E5c The Sun from W/m^2 = N/(m*s)")
    print("=" * 78)
    sigma = 2 * np.pi**5 * k_B**4 / (15 * h**3 * c**2)
    S, AU, R_sun = 1361.0, 1.495978707e11, 6.957e8
    T_sun = (S * (AU / R_sun)**2 / sigma) ** 0.25
    print(f"  sigma = 2 pi^5 k^4 / (15 h^3 c^2) = {sigma:.5e} W/(m^2 K^4)  (CODATA {sigma_SB:.5e})")
    print(f"  1361 W/m^2 at Earth -> {S*(AU/R_sun)**2/1e6:.1f} MW/m^2 at the Sun's surface"
          f" -> T = {T_sun:.0f} K   (IAU nominal 5772 K)")

    # ---------- figure: model / measured ----------
    items = [
        ("hydrogen ionisation energy", E1_red / EV / E1_meas, 0),
        ("hydrogen red line (Hα)", lam_Ha / lam_Ha_meas, 0),
        ("Sun's surface temperature", T_sun / 5772, 0),
        ("full-turn ring: magnetic moment", full["mu"] / mu_e_measured, 1),
        ("full-turn ring: spin", full["L"] / (hbar / 2), 1),
        ("π ring: magnetic moment", half["mu"] / mu_e_measured, 2),
        ("π ring: spin", half["L"] / (hbar / 2), 2),
    ]
    fig, ax = plt.subplots(figsize=(9, 4.2))
    y = np.arange(len(items))[::-1]
    labels = ["textbook circle conditions", "full-turn ring", "π ring"]
    seen = set()
    for yi, (name, ratio, grp) in zip(y, items):
        ax.plot([1, ratio], [yi, yi], color="#e7e7e7", lw=1.2, zorder=1)
        ax.plot(ratio, yi, "o", ms=8, color=SERIES[grp], mec="#ffffff", mew=1.5, zorder=3,
                label=labels[grp] if grp not in seen else None)
        seen.add(grp)
        ax.annotate(f"{ratio:.4f}" if abs(ratio - 1) < 0.01 else f"{ratio:.2f}×", (ratio, yi),
                    xytext=(9, -3), textcoords="offset points", fontsize=8, color=INK2)
    ax.axvline(1, color=INK2, lw=0.8)
    ax.set_xscale("log"); ax.set_xlim(0.3, 3.5)
    ax.set_xticks([0.5, 1, 2], ["½× measured", "= measured", "2× measured"])
    ax.minorticks_off()
    ax.set_yticks(y, [it[0] for it in items])
    ax.set_title("What falls out of a closed circle, compared with measurement")
    ax.legend(loc="lower right")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    save(fig, "e5_ring_vs_measured.png")


if __name__ == "__main__":
    main()
