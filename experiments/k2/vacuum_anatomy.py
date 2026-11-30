"""K2 H6 - Anatomy of an 'empty' 1 m^3 cube on the Earth's surface.

What is in 1 m^3, what each item costs to remove, and what can never be removed.
Every entry is either computed here from constants, taken from a K2 script (cited), or an
external input value marked with its source ("to verify" where we only saw a secondary source).

Run from the project root:
  OMP_NUM_THREADS=1 .venv/bin/python experiments/k2/vacuum_anatomy.py | tee experiments/k2/vacuum_anatomy_output.txt
"""
import sys
from pathlib import Path

import numpy as np
from scipy import special

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import INK2, SERIES, c, hbar, k_B, mu0, eps0, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

V = 1.0                                  # m^3
L = 1.0                                  # m
eV = 1.602176634e-19
G = 6.67430e-11
hc = hbar * c
a_rad = np.pi**2 * k_B**4 / (15 * hbar**3 * c**3)


# ----------------------------------------------------------------- vacuum pieces from K2 work
def epstein_s2_cubic():
    """sum'_{Z^3} |n|^-4 via the theta split (see verify_k2.py)."""
    g = np.arange(-6, 7)
    n1, n2, n3 = np.meshgrid(g, g, g, indexing="ij")
    q = (n1**2 + n2**2 + n3**2).astype(float)
    q = q[q > 0]
    x = np.pi * q
    direct = np.sum((1 + x) * np.exp(-x) / x**2)
    dual = np.sum((2 * np.exp(-x) / np.sqrt(x) - 2 * np.sqrt(np.pi) * special.erfc(np.sqrt(x))) * np.sqrt(x))
    return np.pi**2 * (direct + dual + 2 - 0.5)


E_cas = (hc / (8 * L)) * (np.pi / 2 - epstein_s2_cubic() / (2 * np.pi**2))


def U_exact(T):
    """Exact Bose-Einstein energy of the PEC cube's modes (2/1/0 polarisation rule)."""
    tau = T * k_B * L / (np.pi * hc)
    nmax = int(60 * tau) + 2
    g = np.arange(0, nmax + 1)
    l, m, n = np.meshgrid(g, g, g, indexing="ij", sparse=True)
    x = np.sqrt(l**2 + m**2 + n**2)
    nz = (l > 0).astype(int) + (m > 0) + (n > 0)
    w = np.where(nz == 3, 2, np.where(nz == 2, 1, 0))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        e = np.where((w > 0) & (x < 60 * tau), w * x / np.expm1(x / tau), 0.0)
    return e.sum() * np.pi * hc / L


# ----------------------------------------------------------------- the ladder
p0, T0, gamma = 101325.0, 293.15, 1.4
M_air, R = 0.028965, 8.314462618
rho_air = p0 * M_air / (R * T0)
g_earth = 9.81
H0 = 67.4e3 / 3.0856775814913673e22
rho_crit = 3 * H0**2 / (8 * np.pi * G)
Om_r_gamma = a_rad * 2.7255**4 / (rho_crit * c**2)
Om_r = Om_r_gamma * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))
Om_L = 1 - 0.315 - Om_r
u_nu_massless = (Om_r - Om_r_gamma) * rho_crit * c**2
n_nu_per_flavour = 112e6                  # per m^3, neutrinos + antineutrinos (standard; ~110-113 in literature)
sum_m_nu_min = 0.06                       # eV, oscillation minimum (normal ordering), to verify
solar_nu_flux = 0.023 / (1 - 0.023) * 1361.0  # W/m^2: ~2.2-2.3% of fusion energy leaves as neutrinos (pp chain 2.2%)
muon_flux = 1.0 / 1e-4 / 60               # ~1 per cm^2 per minute at sea level -> per m^2 per s (order of magnitude)
p_xhv = 1e-11                            # Pa = 1e-13 mbar, extreme-high vacuum (illustrative)
m_N2 = 28.0134 * 1.66053906660e-27       # kg
muon_E = 4e9 * eV                         # mean muon energy ~4 GeV (order of magnitude, to verify)

rows = [
    # label, energy [J], category, note
    ("air: rest energy E = mc² (1.20 kg)", rho_air * V * c**2, "pump", "pump it out"),
    ("gravity: Newtonian field energy −g²/(8πG)", -g_earth**2 / (8 * np.pi * G) * V, "frame",
     "negative; vanishes for a freely falling cube"),
    ("air: thermal energy (20 °C, 1 atm)", p0 * V / (gamma - 1), "pump", "pump it out"),
    ("residual gas, best lab vacuum (1e-13 mbar): mc²", p_xhv / (k_B * T0) * m_N2 * c**2 * V, "pump",
     "%.1e molecules left; better pumps" % (p_xhv / (k_B * T0) * V)),
    ("Earth's magnetic field (50 µT)", (50e-6) ** 2 / (2 * mu0) * V, "shield", "mu-metal / superconducting shield"),
    ("dark matter (0.4 GeV/cm³, if WIMP-like)", 0.4e9 * eV * 1e6 * V, "through",
     "smooth-halo average; streams through walls at ~230 km/s"),
    ("thermal light, walls at 20 °C", a_rad * T0**4 * V, "shield", "cool the walls"),
    ("solar neutrinos (~2.3% of sunlight)", solar_nu_flux / c * V, "through", "passes through the Earth (+-5%)"),
    ("fair-weather electric field (100 V/m)", 0.5 * eps0 * 100.0**2 * V, "shield", "Faraday cage"),
    ("dark energy (if a cosmological constant)", Om_L * rho_crit * c**2 * V, "vacuum", "same in every m³ at every time"),
    ("relic neutrinos (rest energy, Σm ≥ 0.06 eV)", n_nu_per_flavour * sum_m_nu_min * eV * V, "through",
     "inferred, not yet detected; massless estimate %.1e J" % (u_nu_massless * V)),
    ("microwave background (2.725 K)", a_rad * 2.7255**4 * V, "shield", "any wall blocks it"),
    ("cosmic-ray muons at sea level", muon_flux * muon_E / c * 2 * V, "shield", "go deep underground (order of magnitude)"),
    ("thermal light, walls cooled to 10 mK", U_exact(0.010), "shield", "third law: never exactly zero"),
    ("Casimir finite part of the cube (regularised)", E_cas, "frame",
     "a regularisation-defined number, not a content; walls reshape the vacuum"),
]

CAT = {
    "pump": ("removed by pumping", SERIES[0]),
    "shield": ("removed by shielding or cooling", SERIES[1]),
    "through": ("passes through any wall (stays in practice)", SERIES[2]),
    "vacuum": ("belongs to the vacuum itself (stays in principle)", SERIES[6]),
    "frame": ("not a well-defined local content (frame or regularisation)", "#9a9a9a"),
}

print("=" * 96)
print("K2 H6  Anatomy of an 'empty' 1 m^3 cube on the Earth's surface")
print("=" * 96)
print(f"  {'item':48s} {'energy [J]':>12s}   {'category':44s}  note")
for lab, E, cat, note in rows:
    print(f"  {lab:48s} {E:12.3e}   {CAT[cat][0]:44s}  {note}")
print("\n  not in the chart:")
print(f"    work the atmosphere does when an evacuated cube is opened: p0 V/gamma = {p0*V/gamma/1e3:.1f} kJ "
      f"(the 'pull' is the outside air pushing: {p0/1e3:.0f} kN on each 1 m² face)")
lam_P = 1.616255e-35
print(f"    absolute zero-point energy: cutoff dependent, e.g. 3 hbar c V/(pi^2 lam^4) = "
      f"{3*hc*V/(np.pi**2*lam_P**4):.1e} J with lam = Planck length (EM field only, non-covariant cutoff:\n"
      f"      an illustration, not a prediction). The theory does not fix this level; without gravity it is\n"
      f"      unobservable, with gravity it should gravitate and its observed smallness is unexplained\n"
      f"      (the cosmological-constant problem).")
print(f"    the cube's Casimir finite part {E_cas:.3e} J = {E_cas/hc*L:.6f} hbar c/L (VERIFIED in K2 H3)")

irremovable = sum(E for _, E, cat, _ in rows if cat in ("through", "vacuum"))
print(f"\n  floor that no pump, wall or fridge removes (sum of green + purple rows): {irremovable:.2e} J")
dm = [E for lab, E, *_ in rows if lab.startswith("dark matter")][0]
print(f"  its largest part: dark matter {dm:.1e} J ({100*dm/irremovable:.0f}%) - if dark matter is WIMP-like particles,")
print("  using the smooth-halo average density (inferred on ~100 pc scales);")
de = [E for lab, E, *_ in rows if lab.startswith("dark energy")][0]
print(f"  dark energy alone: {de:.2e} J.  (Not counted: the Casimir finite part {E_cas:.1e} J, a regularised number.)")
print(f"  note: even the best laboratory vacuum keeps far more than this floor in residual gas (row above).")

# ----------------------------------------------------------------- figure
style()
fig, ax = plt.subplots(figsize=(11, 6.4))
y = np.arange(len(rows))[::-1]
for yi, (lab, E, cat, note) in zip(y, rows):
    col = CAT[cat][1]
    ax.barh(yi, np.log10(abs(E)) + 30, left=-30, color=col, height=0.62,
            hatch="//" if E < 0 else None, edgecolor="#ffffff" if E >= 0 else "#555555", linewidth=0.6)
    txt = f"{'−' if E < 0 else ''}{abs(E):.1e} J"
    ax.text(np.log10(abs(E)) + 0.3, yi, txt, va="center", fontsize=7.5, color=INK2)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=8)
ax.set_xlim(-30, 21)
ax.set_xlabel("energy in 1 m³ (log₁₀ of joules; hatched = negative)")
ax.set_title("Anatomy of an 'empty' 1 m³ cube on Earth: what can be removed, and what cannot")
ax.grid(axis="y", visible=False)
handles = [Patch(color=v[1], label=v[0]) for v in CAT.values()]
ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 0.13), fontsize=8, frameon=True,
          facecolor="#ffffff", edgecolor="#e7e7e7")
ax.text(-29.5, -0.95, "absolute zero-point energy: not fixed by the theory (cutoff-dependent); without gravity only "
        "differences (Casimir forces) are observable", fontsize=7.5, color=INK2, va="center")
ax.set_ylim(-1.4, len(rows) - 0.4)
fig.tight_layout()
Path(__file__).resolve().parents[2].joinpath("figures", "k2").mkdir(exist_ok=True)
save(fig, "k2/h6_vacuum_anatomy.png")
