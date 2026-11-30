"""K6 lead: headline figure "the tick dial".

Left : one turn of the RELATIVE phase θ of two energy levels (50/50 state). The change from the start,
       x = sin²(θ/2), is drawn around the dial: 0 % at θ = 0, 100 % at θ = π (half a tick), 0 % again at 2π.
       One tick (θ = 2π) lasts h/ΔE, with ΔE the gap between the two levels.
Right: the tick ladder, tick = h/E on a log time axis, marked by whether that tick can be observed
       (an energy DIFFERENCE) or not (a lone energy = a global phase).

Run from the project root (~2 s):  .venv/bin/python experiments/k6/k6_tick_dial.py
Output: figures/k6/k6_tick_dial.png
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import INK, INK2, SERIES, c, e, h, m_e, m_p, save, style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402

style()
fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 7.6), gridspec_kw=dict(width_ratios=[1.0, 1.05], wspace=0.12))

# ------------------------------------------------------------------ the dial
ORANGE, BLUE, PURPLE, GREY = SERIES[1], SERIES[0], SERIES[6], "#8a8a8a"
th = np.linspace(0, 2 * np.pi, 721)
x = np.sin(th / 2) ** 2


def xy(theta, r):
    """clock convention: θ = 0 at the top, increasing clockwise"""
    return r * np.sin(theta), r * np.cos(theta)


R0, BUL = 1.0, 0.42
bx_, by_ = xy(th, R0 + BUL * x)
cx_, cy_ = xy(th, R0)
ax.fill(np.concatenate([bx_, cx_[::-1]]), np.concatenate([by_, cy_[::-1]]), color=ORANGE, alpha=0.28, lw=0)
ax.plot(bx_, by_, color=ORANGE, lw=2.0)
ax.plot(cx_, cy_, color=INK2, lw=2.4)
for k in range(12):                                   # clock-face marks every 30°
    t = k * np.pi / 6
    a0, a1 = xy(t, R0 - 0.06), xy(t, R0)
    ax.plot([a0[0], a1[0]], [a0[1], a1[1]], color=INK2, lw=1.2)

labels = [(0, "0 %"), (np.pi / 3, "25 %"), (np.pi / 2, "50 %"), (2 * np.pi / 3, "75 %"), (np.pi, "100 %"),
          (4 * np.pi / 3, "75 %"), (3 * np.pi / 2, "50 %"), (5 * np.pi / 3, "25 %")]
angle_txt = {0: "θ = 0 = 2π", np.pi / 3: "π/3", np.pi / 2: "π/2", 2 * np.pi / 3: "2π/3", np.pi: "π",
             4 * np.pi / 3: "4π/3", 3 * np.pi / 2: "3π/2", 5 * np.pi / 3: "5π/3"}
for t, s in labels:
    r = R0 + BUL * np.sin(t / 2) ** 2 + 0.17
    px, py = xy(t, r)
    ax.text(px, py, s, ha="center", va="center", fontsize=11, fontweight="bold", color=ORANGE if t else INK)
    qx, qy = xy(t, R0 - 0.17)
    ax.text(qx, qy, angle_txt[t], ha="center", va="center", fontsize=8.5, color=INK2)

# the hand at half a tick
hx, hy = xy(np.pi, R0 - 0.30)
ax.add_patch(FancyArrowPatch((0, 0), (hx, hy), arrowstyle="-|>", mutation_scale=18, lw=2.4, color=INK))
ax.plot([0], [0], "o", color=INK, ms=7)
# direction of time
arc = np.linspace(np.pi / 4.2, np.pi / 2.6, 50)
ax_, ay_ = xy(arc, 1.72)
ax.add_patch(FancyArrowPatch((ax_[0], ay_[0]), (ax_[-1], ay_[-1]), connectionstyle="arc3,rad=-0.12",
                             arrowstyle="-|>", mutation_scale=14, lw=1.4, color=INK2))
ax.text(*xy(np.pi / 3.3, 2.02), "time runs on;\nθ grows and wraps", fontsize=8.5, color=INK2, ha="left", va="center")

ax.text(0, 0.42, "relative phase θ", ha="center", va="center", fontsize=9.5, color=INK)
ax.text(0, 0.2, "change x = sin²(θ/2)", ha="center", va="center", fontsize=9.5, color=ORANGE)
ax.text(0.47, -1.38, "half a tick (θ = π):\n100 % different", ha="left", va="center", fontsize=9.5, color=INK)
ax.text(-0.15, 1.78, "one full tick (θ = 2π):\nback to the start", ha="right", va="center", fontsize=9.5, color=INK)

box = ("one tick = h / gap   (gap = energy difference of the two levels)\n"
       "half tick = h / (2·gap): the 100 % moment. No state with the same\n"
       "   energy spread gets there sooner (Mandelstam–Tamm: spread × time ≥ h/4)\n"
       "x = 25 % at θ = π/3 (a linear scale would say 33 %): the scale is sin²\n"
       "spin ½: a 360° rotation is only half a tick of the spinor phase (sign −1)")
ax.text(-2.0, -2.25, box, ha="left", va="top", fontsize=9, color=INK, linespacing=1.4,
        bbox=dict(boxstyle="round,pad=0.5", fc="#f7f7f7", ec="#dddddd"))
ax.set_xlim(-2.1, 2.1)
ax.set_ylim(-3.55, 2.15)
ax.set_aspect("equal")
ax.axis("off")
ax.set_title("The tick dial: 0 % → 100 % → 0 % change in every tick\n(a 50/50 mix of two energy levels)", fontsize=11.5)

# ------------------------------------------------------------------ the ladder
eV = e
rows = [
    # (tick seconds, label, energy text, kind)
    (h / (m_p * c**2), "proton Compton tick (lone pointer)", "938 MeV", "lone"),
    (h / (2 * m_e * c**2), "Zitterbewegung / π-ring relative tick", "gap 1.02 MeV", "formal"),
    (h / (m_e * c**2), "electron Compton tick (lone pointer)", "511 keV", "lone"),
    (1 / 2466061413187035.0, "hydrogen 1S–2S transition", "10.2 eV", "obs"),
    (532e-9 / c, "green light, 532 nm", "2.33 eV", "obs"),
    (1 / 9192631770.0, "Cs-133 hyperfine: 9 192 631 770 ticks = 1 SI second", "3.8·10⁻⁵ eV", "obs"),
    (1 / 100.0, "50 Hz mains: relative-phase tick (lamp flicker)", "gap of the ±50 Hz pair: h·100 Hz = 4.1·10⁻¹³ eV", "obs"),
    (1 / 50.0, "50 Hz mains: pointer tick (voltage)", "h·50 Hz = 2.1·10⁻¹³ eV", "obs"),
    (60.0, "your 60 s tick", "energy gap h/60 s = 1.1·10⁻³⁵ J = 6.9·10⁻¹⁷ eV\n(a proton spin in a 0.39 nT field)", "obs"),
]
col = {"lone": ORANGE, "formal": PURPLE, "obs": BLUE}
ys = np.log10([r[0] for r in rows])
lab_y = ys.copy()
MIN_SEP = 2.35
for i in range(1, len(lab_y)):                       # spread labels upward, keep order
    lab_y[i] = max(lab_y[i], lab_y[i - 1] + MIN_SEP)
for (T, lab, etxt, kind), y, ly in zip(rows, ys, lab_y):
    x0 = 0.07 if kind == "formal" else 0.0        # keep the ZB dot visible next to the electron dot
    bx.plot([x0], [y], "o", ms=9, color=col[kind], zorder=3)
    bx.plot([x0 + 0.02, 0.16, 0.24], [y, ly, ly], color="#bbbbbb", lw=0.8, zorder=1)
    tstr = f"{T:.3g} s".replace("e-", "·10^-").replace("e+", "·10^")
    if "·10^" in tstr:
        mant, ex = tstr.split("·10^")
        ex = ex.replace(" s", "")
        sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
        tstr = f"{mant}·10{str(int(ex)).translate(sup)} s"
    bx.text(0.26, ly, f"{tstr}   {lab}" + (f"\n{etxt}" if etxt else ""), va="center", ha="left", fontsize=9,
            color=INK, linespacing=1.15)
bx.set_xlim(-0.12, 2.0)
bx.set_ylim(-26.5, 3.4 + (lab_y.max() - ys.max()))
bx.set_xticks([])
bx.spines["bottom"].set_visible(False)
bx.grid(axis="x", visible=False)
yt = np.arange(-24, 4, 3)
bx.set_yticks(yt)
bx.set_yticklabels([f"$10^{{{v}}}$" for v in yt])
bx.set_ylabel("tick length = h / energy   (seconds, log scale)")
for kind, txt in [("obs", "observable: an energy DIFFERENCE (transition, beat; a classical wave's swing)"),
                  ("lone", "not observable alone: one energy = a global phase"),
                  ("formal", "formal: a ±mc² difference in 1-particle Dirac theory only")]:
    bx.plot([], [], "o", color=col[kind], ms=8, label=txt)
bx.legend(loc="upper right", bbox_to_anchor=(1.0, 0.745), fontsize=8.5, frameon=True, framealpha=0.95, edgecolor="#dddddd")
bx.set_title("The tick ladder: tick = h / energy (1 J would tick every 6.6·10⁻³⁴ s)", fontsize=11.5)
fig.suptitle("Ticks: one tick = one full turn (2π) of a phase; only DIFFERENCES of energy tick visibly",
             fontsize=13, fontweight="bold", y=1.0)

save(fig, "k6/k6_tick_dial.png")
