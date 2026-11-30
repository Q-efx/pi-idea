"""K5 H4 - the constraint map: which rings can have BOTH spin hbar/2 and mu = 1.00116 mu_B?

Two general constraints, valid for any model in which the magnetic moment is mu = 1/2 * int r x j:

 (1) Moment bound (single-sign charge, every carrier at v <= c, i.e. |j| <= c*rho):
       mu <= (e c / 2) <r_perp>_charge      ->  mu = 1.00116 mu_B  needs  <r_perp> >= 1.00116 * hbar/(m c).
     The pi ring (radius hbar/2mc) saturates the bound at mu_B/2; nothing confined to radius hbar/2mc does better
     unless it has charges of both signs (Kerr-Newman/Appell source: negative disk + singular rim at c).

 (2) Light-speed ring with a binder (sa2 A4): energy E_n circulating at c, the rest E - E_n in a static binder.
       L = E_n r / c,   phase per trip of the circulating energy = E_n T / hbar = 2 pi L / hbar,
       charge riding on the light:  mu = e c r / 2   ->   g = 2 M mu/(e L) = E / E_n = 1/f.
     von Laue (int T^ij = 0) + dominant energy condition:  E_b >= E_n (string binder), >= E_n/2 (any binder),
     i.e. f <= 1/2 (string) and f <= 2/3 (membrane / solid).  Solving L = hbar/2 and mu = mu_e gives
       f = 1/g = 0.49942,  r = g hbar/(2 m c) = 1.00116 lambda_bar_C,  phase per trip pi (circulating) and g*pi (total).

Run: .venv/bin/python experiments/k5/constraint_map.py
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy import constants as K

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import INK, INK2, SERIES, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

g_e = abs(K.physical_constants["electron g factor"][0])
mu_e = g_e / 2                       # in mu_B


def main():
    style()
    print("=" * 78)
    print("H4  constraint map")
    print("=" * 78)
    f_sol, r_sol = 1 / g_e, g_e / 2
    print(f"  light ring + binder, charge on the light: f = {f_sol:.6f}, r = {r_sol:.6f} lambda_bar_C,"
          f" binder energy = {1-f_sol:.6f} E (string minimum {f_sol:.6f} E, excess {(1-2*f_sol)*100:.3f}% of E)")
    print(f"  phase per trip: circulating energy = {2*np.pi*0.5/np.pi:.4f} pi, total energy = {g_e:.5f} pi")
    print(f"  moment bound: mu_e needs <r_perp> >= {mu_e:.5f} lambda_bar_C = {2*mu_e:.5f} R_pi;"
          f" the pi ring (0.5 lambda_bar_C) reaches at most 0.5 mu_B")
    rows = []
    jpath = ROOT / "experiments/k5/dirac3d/scan_width_results.json"
    if jpath.exists():
        rows = json.loads(jpath.read_text())["rows"]
        best = max(rows, key=lambda r: r["mu"] / (0.5 * r["r_perp"]))
        print(f"  Dirac packets (sa3 scan, {len(rows)} widths): max mu/((ec/2)<r_perp>) = "
              f"{best['mu']/(0.5*best['r_perp']):.3f} at sigma = {best['sigma']:.3f}; mu -> mu_B only for sigma >> 1")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2))

    # ---------------- panel (a): moment vs charge radius ----------------
    r = np.logspace(-1.3, 1.6, 300)
    ax1.fill_between(r, r, 3, color="#ec4647", alpha=0.08, lw=0)
    ax1.plot(r, r, color="#ec4647", lw=1.2, label="bound μ = (ec/2)⟨r⊥⟩  (one sign of charge, v ≤ c)")
    ax1.axhline(mu_e, color=INK2, lw=0.8, ls="--", label="electron, measured μ = 1.00116 μ_B")
    if rows:
        ax1.plot([q["r_perp"] for q in rows], [2 * q["mu"] for q in rows], color=SERIES[2], lw=1.8,
                 label="Dirac packets, positive energy (σ = 0.05 … 30 λ̄_C)")
    pts = [(0.5, 0.5, "π ring (E5)", SERIES[1], "o"), (1.0, 1.0, "full-turn ring (E5): spin ħ", SERIES[3], "D"),
           (r_sol, mu_e, "light ring + string binder", SERIES[0], "s"),
           (0.5, 1.0, "Kerr–Newman/Appell (schematic: ⟨r⊥⟩ undefined):\n− disk charge + infinite rim charge at c", SERIES[6], "^")]
    for x, y, lab, col, mk in pts:   # the full-turn diamond is drawn larger: it sits under the binder-ring square
        ax1.plot(x, y, mk, ms=13 if mk == "D" else (7 if mk == "s" else 9), color=col, mec="#ffffff", mew=1.5,
                 label=lab, zorder=3 if mk == "D" else 4)
    ax1.set_xscale("log"); ax1.set_yscale("log")
    ax1.set_xlim(0.05, 40); ax1.set_ylim(0.05, 3)
    ax1.set_xlabel("mean distance of the charge from the spin axis ⟨r⊥⟩  [λ̄_C = ħ/mc]")
    ax1.set_ylabel("magnetic moment μ  [μ_B]")
    ax1.set_title("(a) A moment of μ_B needs charge at ≥ ħ/mc")
    ax1.text(0.07, 1.6, "forbidden for one sign\nof charge at v ≤ c", color="#ec4647", fontsize=8)
    ax1.legend(loc="lower right", fontsize=7)

    # ---------------- panel (b): light ring with binder ----------------
    f = np.linspace(0.2, 1.0, 400)
    ax2.axvspan(2 / 3, 1.0, color="#ec4647", alpha=0.08, lw=0)
    ax2.axvspan(0.5, 2 / 3, color=SERIES[3], alpha=0.10, lw=0)
    ax2.plot(f, 1 / (2 * f), color=SERIES[1], lw=1.8, label="spin L = ħ/2  (circulating energy turns π per trip)")
    ax2.axhline(r_sol, color=SERIES[0], lw=1.8, label="μ = 1.00116 μ_B  (charge riding on the light)")
    ax2.plot(f_sol, r_sol, "s", ms=10, color=SERIES[0], mec="#ffffff", mew=1.5, zorder=5,
             label=f"both: f = {f_sol:.4f}, r = {r_sol:.5f} λ̄_C")
    ax2.plot(1.0, 0.5, "o", ms=9, color=SERIES[1], mec="#ffffff", mew=1.5, zorder=5, label="π ring (E5): no binder")
    ax2.plot(1.0, 1.0, "D", ms=8, color=SERIES[3], mec="#ffffff", mew=1.5, zorder=5,
             label="full-turn ring (E5): no binder, spin ħ")
    ax2.text(0.70, 1.75, "no binder can hold this\n(von Laue + energy condition)", fontsize=8, color="#ec4647")
    ax2.text(0.505, 1.75, "membrane\nbinder\nonly", fontsize=8, color=INK2)
    ax2.text(0.22, 1.75, "string binder possible\n(tension ≤ energy density)", fontsize=8, color=INK2)
    ax2.set_xlim(0.2, 1.0); ax2.set_ylim(0.3, 2.0)
    ax2.set_xlabel("fraction f of the energy mc² that circulates at c")
    ax2.set_ylabel("ring radius r  [λ̄_C = ħ/mc]")
    ax2.set_title("(b) Light ring held by a binder: both right only at f ≈ ½")
    ax2.legend(loc="lower left", fontsize=7)
    for ax in (ax1, ax2):
        ax.title.set_color(INK)
    fig.tight_layout()
    save(fig, "k5/constraint_map.png")


if __name__ == "__main__":
    main()
