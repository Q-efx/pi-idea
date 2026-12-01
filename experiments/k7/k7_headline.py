"""K7 lead: headline figure "Push or pull?" — what acts in each 'emptiness' phenomenon, for a 1 m / 1 m^3 set-up.

Every number is computed here from constants (CODATA via scipy) and the K7 results; the table is printed and
written to experiments/k7/k7_headline_log.txt. Run from the project root:
    .venv/bin/python experiments/k7/k7_headline.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy import constants as K
from scipy.special import zeta

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import INK2, SERIES, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

G, c, hbar, kB = K.G, K.c, K.hbar, K.k
p0, T = 101325.0, 293.15
H0 = 67.4e3 / 3.0856775814913673e22
Om, OL = 0.315, 0.685
rho_crit = 3 * H0 ** 2 / (8 * np.pi * G)
Lam = 3 * OL * H0 ** 2 / c ** 2

rows = []  # (label, set-up, force [N], category, note, (lo, hi) or None)
rows.append(("Air refilling the\nevacuated cube", "outside air on a 1 m² hatch", p0 * 1.0, "push",
             "outside air pushes (p₀ = 101 kPa); the vacuum side pushes 0", None))
rows.append(("Torricelli's column", "weight of 10.35 m of water per m²", 998.21 * 9.80665 * (p0 / (998.21 * 9.80665)), "push",
             "held up by the outside air: 7.15 m at 700 hPa", None))
rows.append(("Two masses", "two 1 t masses, 1 m apart", G * 1e3 * 1e3 / 1.0 ** 2, "attract",
             "attraction between masses that are present", None))
rows.append(("Two currents", "1 A in two long wires 1 m apart, per metre", K.mu_0 / (2 * np.pi) * 1.0 ** 2 / 1.0 * 1.0, "attract",
             "tension of field lines wrapping around both wires (∝ B²; 0 where B = 0)", None))
# Casimir, two 1 m^2 gold plates 1 m apart: at 293 K the classical n = 0 term dominates completely
delta_p = c / (9.0 * K.e / hbar)
P_pl = zeta(3) * kB * T / (4 * np.pi * 1.0 ** 3) * (1 - 3 * delta_p / 1.0)
P_dr = zeta(3) * kB * T / (8 * np.pi * 1.0 ** 3)
P_zp = np.pi ** 2 * hbar * c / (240 * 1.0 ** 4)
rows.append(("Casimir plates", "gold plates 1 m apart, 20 °C, per m² (edges ignored)", np.sqrt(P_pl * P_dr), "difference",
             f"plate-formula value; walls + field; at 1 m almost all thermal field fluctuations (zero-point part {P_zp:.1e} N)", (P_dr, P_pl)))
a_void = 4 * np.pi / 3 * G * Om * rho_crit * 1.0 * 1.0  # delta = -1, r = 1 m
rows.append(("Cosmic void", "1 t at 1 m from the centre of an empty void", 1e3 * a_void, "relative",
             "outward only relative to the Hubble flow: a missing inward pull (here 4× smaller than the dark-energy push)", None))
a_L = Lam * c ** 2 / 3 * 1.0
rows.append(("Dark energy in the cube", "1 t at 1 m (relative acceleration × mass)", 1e3 * a_L, "repel",
             "ρ + 3p/c² = −2 × (dark-energy density) < 0: pushes apart, never pulls in", None))

cat_style = {
    "push": (SERIES[0], "push from outside (pressure of the gas that is present)"),
    "attract": (SERIES[1], "attraction between things that are present"),
    "difference": (SERIES[6], "difference effect: walls + the field between them"),
    "relative": (SERIES[2], "less inward pull (gravity of matter present)"),
    "repel": (SERIES[3], "push apart (dark energy)"),
}

lines = ["K7 headline: push or pull? (force in N for the stated 1 m set-up)"]
for lab, setup, F, cat, note, rng in rows:
    extra = f"  [range {rng[0]:.3e} .. {rng[1]:.3e}]" if rng else ""
    lines.append(f"{lab.replace(chr(10), ' '):28s} {setup:46s} {F:10.3e} N  {cat:10s} {note}{extra}")
lines.append(f"(Casimir zero-point part, ideal mirrors at T = 0: {P_zp:.3e} N; Lambda = {Lam:.4e} m^-2; "
             f"rho_m = {Om * rho_crit:.3e} kg/m^3)")
lines.append("A region with neither matter nor field exerts zero pressure and carries no stress; dark energy's uniform tension "
             f"p = -rho_L c^2 = {-OL * rho_crit * c ** 2:.3e} Pa is the same on both sides of every wall (no net pull).")
print("\n".join(lines))
(ROOT / "experiments/k7/k7_headline_log.txt").write_text("\n".join(lines) + "\n")

style()
fig, ax = plt.subplots(figsize=(12.5, 6.4))
n = len(rows)
ys = np.arange(n)[::-1]
xmin, xmax = 1e-36, 1e7
for y, (lab, setup, F, cat, note, rng) in zip(ys, rows):
    col = cat_style[cat][0]
    ax.hlines(y, xmin, F if not rng else rng[1], color=col, lw=1.0, alpha=0.35)
    if rng:
        ax.hlines(y, rng[0], rng[1], color=col, lw=6, alpha=0.9, capstyle="round")
        ax.plot([P_zp], [y], marker="o", mfc="white", mec=col, ms=8, mew=1.6, zorder=5)
        ax.annotate("zero-point part only", (P_zp, y), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=7.5, color=INK2)
    else:
        ax.plot([F], [y], marker="o", color=col, ms=9, zorder=5)
    xt = (rng[1] if rng else F) * 6
    ax.annotate(f"{F:.1e} N" if not rng else f"{rng[0]:.1e}–{rng[1]:.1e} N", ((rng[1] if rng else F), y),
                xytext=(10, 5), textcoords="offset points", fontsize=8.5, color=col, fontweight="bold")
    ax.annotate(note, ((rng[1] if rng else F), y), xytext=(10, -10), textcoords="offset points", fontsize=7.5,
                color=INK2)
ax.set_yticks(ys)
ax.set_yticklabels([f"{lab.replace(chr(10), ' ')}\n{setup}" for lab, setup, *_ in rows], fontsize=8.5)
ax.set_xscale("log")
ax.set_xlim(xmin, xmax)
ax.set_ylim(-0.7, n - 0.4)
ax.set_xlabel("size of the effect: force in N for the stated 1 m set-up (per metre for the wires, per m² for the plates; log scale)")
ax.set_title("Push or pull? In none of these is a pull from the empty side needed")
handles = [plt.Line2D([], [], marker="o", ls="", color=v[0], ms=8, label=v[1]) for v in cat_style.values()]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 0.995), fontsize=8, frameon=True, framealpha=0.95,
          title="what acts", title_fontsize=8)
ax.grid(axis="y", visible=False)
save(fig, "k7/k7_push_or_pull.png")
