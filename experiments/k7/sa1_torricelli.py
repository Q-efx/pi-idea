"""K7.sa1 A1.4 - Torricelli: how high can "suction" lift a liquid?

h_max = (p_outside - p_vapour) / (rho g): the liquid is pushed up by the outside
air until the weight of the column balances the pressure DIFFERENCE.  Counterfactual:
if emptiness pulled with a strength of its own (Galileo's "force of the vacuum",
Two New Sciences 1638: 18 braccia), h_max would not depend on weather or altitude.

Standard atmosphere (troposphere, ISA/US-1976 form):
    p(h) = 101325 (1 - 0.0065 h / 288.15)^5.25588 Pa.
Constants (to verify against a handbook): water at 20 C rho = 998.21 kg/m3,
vapour pressure 2.339 kPa; mercury rho(0 C) = 13595.1, rho(20 C) = 13545.9 kg/m3,
mercury vapour pressure at 20 C ~ 0.17 Pa (negligible); g = 9.80665 m/s2.

Run:  .venv/bin/python experiments/k7/sa1_torricelli.py   (about 3 s)
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

G = 9.80665
RHO_W, PV_W = 998.21, 2339.0
RHO_HG0, RHO_HG20, PV_HG = 13595.1, 13545.9, 0.17
POUCE = 0.02707                   # Paris inch (m), to verify
BRACCIO = 0.5836                  # Florentine braccio (m), to verify


def p_isa(h):
    return 101325.0 * (1 - 0.0065 * np.asarray(h, float) / 288.15) ** 5.25588


def main():
    print("=" * 78)
    print("K7.sa1 A1.4  Torricelli: the limit of 'suction' follows the outside air")
    print("=" * 78)
    out = {}
    rows = []
    for label, p in [("1 atm (sea level)", 101325.0), ("1000 hPa", 1e5), ("950 hPa (low)", 95000.0),
                     ("1040 hPa (high)", 104000.0), ("700 hPa", 70000.0), ("Everest, ISA 8849 m", float(p_isa(8849)))]:
        hw = p / (RHO_W * G)
        hwv = (p - PV_W) / (RHO_W * G)
        hw1000 = p / (1000 * G)
        hhg = p / (RHO_HG0 * G)
        hhg20 = (p - PV_HG) / (RHO_HG20 * G)
        rows.append(dict(case=label, p=p, water20=hw, water20_vap=hwv, water_rho1000=hw1000, hg0_mm=hhg * 1e3,
                         hg20_mm=hhg20 * 1e3))
        print(f"  {label:22s} p = {p/100:7.1f} hPa: water 20 C {hw:6.3f} m (with vapour pressure {hwv:6.3f} m; "
              f"rho = 1000: {hw1000:6.3f} m); mercury {hhg*1e3:6.1f} mm (0 C) / {hhg20*1e3:6.1f} mm (20 C)")
    out["table"] = rows
    h700 = 288.15 / 0.0065 * (1 - (70000 / 101325) ** (1 / 5.25588))
    print(f"  700 hPa is the ISA pressure at {h700:.0f} m altitude")
    out["altitude_700hPa"] = h700
    # Galileo's 18 braccia
    gal = 18 * BRACCIO
    print(f"\n  Galileo (Two New Sciences, 1638): pumps lift water at most 18 braccia = {gal:.1f} m "
          f"(braccio {BRACCIO} m, to verify); he read it as the fixed strength of the vacuum.")
    # Torricelli 1644: mercury "a cubit and a quarter and an inch"
    tor = 1.25 * BRACCIO + 0.0254
    print(f"  Torricelli (letter to Ricci, 11 June 1644): mercury stood 'a cubit and a quarter and an inch' "
          f"~ {tor*1e3:.0f} mm (with braccio = cubit {BRACCIO} m; conversion to verify); water/mercury height "
          f"ratio = density ratio {RHO_HG0/1000:.1f}")
    # Perier 1648 (secondary source, to verify): garden 26 p 3.5 l, summit 23 p 2 l
    base = (26 + 3.5 / 12) * POUCE
    top = (23 + 2 / 12) * POUCE
    print(f"  Perier, Puy de Dome, 19 Sept 1648 (values via a secondary source, to verify): garden of the Minimes "
          f"{base*1e3:.1f} mm, summit {top*1e3:.1f} mm, difference {(base-top)*1e3:.1f} mm "
          f"(3 pouces 1.5 lignes)")
    for h_base in (400.0, 450.0, 550.0):
        d = (p_isa(h_base) - p_isa(1465.0)) / (RHO_HG0 * G)
        print(f"     ISA, Hg at 0 C, base {h_base:.0f} m -> summit 1465 m: difference {d*1e3:.1f} mm")
    d_ref = (p_isa(450.0) - p_isa(1465.0)) / (RHO_HG0 * G)
    out["perier"] = dict(base_mm=base * 1e3, top_mm=top * 1e3, diff_mm=(base - top) * 1e3,
                         isa_diff_450_to_1465_mm=d_ref * 1e3)
    # if the column were held by a 'pull' of fixed strength S: equal heights at both places
    print(f"     a fixed-strength 'pull of the void' would give a difference of 0 mm.")
    # Magdeburg hemispheres
    for D in (0.355, 0.50):
        F = 101325.0 * np.pi * (D / 2) ** 2
        print(f"  Magdeburg hemispheres, diameter {D*100:.1f} cm (sources disagree), perfect vacuum inside: the outside "
              f"air pushes them together with {F/1e3:.1f} kN (weight of {F/G:.0f} kg)")
    out["magdeburg_kN"] = {str(D): 101325.0 * np.pi * (D / 2) ** 2 / 1e3 for D in (0.355, 0.50)}
    # straw / mouth suction
    mip = 100 * 98.0665
    print(f"\n  straw: a healthy adult's maximal inspiratory pressure is of order 100 cmH2O = {mip/1e3:.1f} kPa "
          f"(to verify) -> water rises about {mip/(RHO_W*G):.2f} m; the lungs lower the pressure in the mouth,"
          f" the outside air pushes the drink up.")
    card = 101325.0 * np.pi * 0.035 ** 2
    print(f"  upturned glass + card (7 cm rim): the outside air could hold {card:.0f} N; the water weighs ~2.5 N "
          f"(the card stays; do it over a sink).")
    (HERE / "sa1_torricelli.json").write_text(json.dumps(out, indent=1))

    # ---------------------------------------------------------------- figure
    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    h = np.linspace(0, 9000, 400)
    p = p_isa(h)
    ax = axs[0]
    ax.plot(h / 1e3, p / (RHO_W * G), color=SERIES[0], lw=2.0, label="air pushes: p_air / (ρg)")
    ax.plot(h / 1e3, (p - PV_W) / (RHO_W * G), color=SERIES[0], lw=1.2, ls="--",
            label="same, water at 20 °C boils off at the top (vapour pressure)")
    ax.axhline(gal, color=SERIES[1], lw=2.0, label=f"'pull of the void' with a fixed strength (Galileo's 18 braccia)")
    ax.axvline(h700 / 1e3, color=INK2, lw=0.8, ls=":")
    ax.text(h700 / 1e3 + 0.1, 3.0, "700 hPa", fontsize=8, color=INK2)
    ax.set_xlabel("altitude (km, standard atmosphere)")
    ax.set_ylabel("highest water column a pump can lift (m)")
    ax.set_ylim(0, 12)
    ax.set_title("Water: the limit falls with altitude")
    ax.legend(loc="lower left", fontsize=7)
    ax = axs[1]
    ax.plot(h / 1e3, p / (RHO_HG0 * G) * 1e3, color=SERIES[0], lw=2.0, label="air pushes (standard atmosphere)")
    ax.plot([0.45, 1.465], [base * 1e3, top * 1e3], "o", color=SERIES[2], ms=7,
            label="Périer 1648, garden (≈ 0.45 km?) and summit (1.465 km)")
    ax.axhline(base * 1e3, color=SERIES[1], lw=1.4, ls="--", label="fixed-strength pull: same height everywhere")
    ax.set_xlabel("altitude (km)")
    ax.set_ylabel("mercury column (mm)")
    ax.set_title("Mercury: Puy de Dôme, 1648")
    ax.legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    save(fig, "k7/sa1_torricelli.png")


if __name__ == "__main__":
    main()
