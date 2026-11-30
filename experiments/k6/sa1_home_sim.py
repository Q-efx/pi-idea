"""K6.sa1 / B3: simulated expected traces for "see a tick at home" (no hardware here: design + simulation).

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa1_home_sim.py

Equipment models (all in experiments/k6/sa1_home_analyse.py):
  scope:      8 bit, 8 divisions, 10 kS/s, 120 ms record (1200 points), noise 1.5 LSB rms, offset error <= 1 LSB
  sound card: 16 bit, 48 kS/s, 1 s record, AC-coupled (first-order high-pass, 20 Hz; 21 Hz on the
              second channel), noise -90 dBFS
  generator:  50 Hz, 2 V amplitude (4 Vpp), optional DC offset 0.587 x amplitude (K4's optimum)
  RC pair:    low-pass R1-C1 and high-pass C2-R2, R = 3.3 kOhm (1%), C = 1 uF (5%), random tolerances
Experiments: 1 pointer (XY circle), 2 signal vs delayed copy (pure sine), 3 DC + sine, 4 lamp flicker.
Each configuration is analysed for 20 noise realisations (mean +- std reported).
Output: figures/k6/sa1_home_pointer.png, sa1_home_change.png, sa1_home_flicker.png;
        experiments/k6/sa1_home_sim_summary.txt
"""
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
sys.path.insert(0, str(HERE))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from common import INK2, SERIES, save, style  # noqa: E402
from sa1_home_analyse import (analyse_pointer, analyse_signal, generator, rc_pair,  # noqa: E402
                              scope_capture, soundcard_capture)

(ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)
F = 50.0
W = 2 * np.pi * F
A_DC = 0.5869838   # K4: optimal DC/AC amplitude ratio, sqrt(0.6891/2)


def scope_time():
    fs = 10_000.0
    return fs, np.arange(int(fs * 0.12)) / fs


def card_time(pre=48_000):
    fs = 48_000.0
    return fs, np.arange(int(fs * 1.0) + pre) / fs, pre


def run_configs(nrep=20, seed=11):
    rng = np.random.default_rng(seed)
    rows = {}

    def add(key, val):
        rows.setdefault(key, []).append(val)

    for _ in range(nrep):
        ph = rng.uniform(0, 2 * np.pi)
        # --- scope, experiment 1 + 2: RC pair with component tolerances
        fs, t = scope_time()
        R1, R2 = 3.3e3 * (1 + 0.01 * rng.uniform(-1, 1, 2))
        C1, C2 = 1e-6 * (1 + 0.05 * rng.uniform(-1, 1, 2))
        lp, hp = rc_pair(t, F, 2.0, R1, C1, R2, C2, phase=ph)
        ch1, ch2 = scope_capture(lp, 0.5, rng), scope_capture(hp, 0.5, rng)
        p = analyse_pointer(fs, [ch1, ch2])
        add("scope RC pair: pointer tick (ms)", 1e3 * p["pointer_tick"])
        add("scope RC pair: ch2/ch1 amplitude", p["amp_ratio"])
        add("scope RC pair: phase ch2-ch1 (deg)", p["phase_deg"])
        s = analyse_signal(fs, [ch1])
        add("scope sine: first 100% (ms)", 1e3 * s["tau_100"])
        add("scope sine: peak change (%)", 100 * s["x_peak"])
        add("scope sine: return time (ms)", 1e3 * s["tau_return"])
        add("scope sine: change left at return (%)", 100 * s["x_return"])
        # --- scope, experiment 3: DC + sine straight from the generator (DC coupling)
        v = generator(t, F, 2.0, A_DC * 2.0, ph)
        s = analyse_signal(fs, [scope_capture(v, 1.0, rng)])
        add("scope DC+sine: first 100% (ms)", 1e3 * s["tau_100"])
        add("scope DC+sine: K4 limit 1.380/<w> (ms)", 1e3 * s["bound_KR"])
        add("scope DC+sine: first 100% / K4 limit", s["tau_100"] / s["bound_KR"])
        add("scope DC+sine: change at 10 ms (%)", 100 * float(np.interp(0.010, s["tau"], s["x"])))
        add("scope DC+sine: return time (ms)", 1e3 * s["tau_return"])
        add("scope DC+sine: DC power share (%)", 100 * s["dc_power_fraction"])
        # --- sound card: stereo quadrature tone (experiment 1), mono sine (2), DC+sine (3, DC lost)
        fsa, ta, pre = card_time()
        L = 0.5 * np.sin(W * ta + ph)
        Rt = 0.5 * np.cos(W * ta + ph)
        cl = soundcard_capture(L, fsa, rng, fc=20.0, preroll=pre)
        cr = soundcard_capture(Rt, fsa, rng, fc=21.0, preroll=pre)
        p = analyse_pointer(fsa, [cl, cr])
        add("sound card quadrature: pointer tick (ms)", 1e3 * p["pointer_tick"])
        add("sound card quadrature: phase R-L (deg)", p["phase_deg"])
        s = analyse_signal(fsa, [cl])
        add("sound card sine: first 100% (ms)", 1e3 * s["tau_100"])
        add("sound card sine: return time (ms)", 1e3 * s["tau_return"])
        add("sound card sine: change left at return (%)", 100 * s["x_return"])
        vd = 0.3 * A_DC + 0.3 * np.sin(W * ta + ph)
        s = analyse_signal(fsa, [soundcard_capture(vd, fsa, rng, preroll=pre)])
        add("sound card DC+sine (DC blocked): first 100% (ms)", 1e3 * s["tau_100"])
        add("sound card DC+sine (DC blocked): return time (ms)", 1e3 * s["tau_return"])
    return rows


def figure_pointer(rng):
    fs, t = scope_time()
    lp, hp = rc_pair(t, F, 2.0, 3.3e3, 1e-6, 3.3e3, 1e-6, phase=0.0)
    ch1, ch2 = scope_capture(lp, 0.5, rng), scope_capture(hp, 0.5, rng)
    p = analyse_pointer(fs, [ch1, ch2])
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.9), gridspec_kw=dict(width_ratios=[1.5, 1.0, 1.2]))
    ax = axes[0]
    m = t < 0.06
    ax.plot(1e3 * t[m], ch1[m], color=SERIES[0], lw=1.2, label="CH1: across C of the low-pass")
    ax.plot(1e3 * t[m], ch2[m], color=SERIES[1], lw=1.2, label="CH2: across R of the high-pass")
    for k in range(4):
        ax.axvline(20 * k, color=INK2, lw=0.7, ls=":")
    ax.set_xlabel("time (ms)   (dotted: every 20 ms = one pointer tick)")
    ax.set_ylabel("voltage (V)")
    ax.set_ylim(-2.1, 2.6)
    ax.set_title("1. Two traces, a quarter turn apart")
    ax.legend(loc="upper right", fontsize=7, ncol=2)
    ax = axes[1]
    ax.plot(ch1, ch2, color=SERIES[0], lw=0.7)
    for tm, lab in ((0, "0 ms"), (5, "5 ms"), (10, "10 ms"), (15, "15 ms")):
        k = int(round(tm * 1e-3 * fs))
        ax.plot(ch1[k], ch2[k], "o", color=SERIES[7], ms=5)
        ax.annotate(lab, (ch1[k], ch2[k]), xytext=(6, 4), textcoords="offset points", fontsize=8)
    ax.set_aspect("equal")
    ax.set_xlabel("CH1 (V)  [scope in XY mode]")
    ax.set_ylabel("CH2 (V)")
    ax.set_title("2. XY mode: the pointer")
    ax = axes[2]
    laps = (p["ang"] - p["ang"][0]) / (2 * np.pi)
    laps = laps if laps[-1] > 0 else -laps
    ax.plot(1e3 * t, laps, color=SERIES[2], lw=1.6, label=f"measured: {1e3 * p['pointer_tick']:.2f} ms per lap")
    ax.plot(1e3 * t, F * t, color="#191919", lw=0.8, ls="--", label="50 laps per second")
    ax.set_xlabel("time (ms)")
    ax.set_ylabel("laps of the pointer (turns)")
    ax.set_title("3. Counting ticks: one lap = 20 ms")
    ax.legend(loc="upper left", fontsize=7.5)
    fig.suptitle("Experiment 1 (simulated 8-bit scope, R = 3.3 kΩ, C = 1 µF, 50 Hz): the pointer tick",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k6/sa1_home_pointer.png")
    return p


def figure_change(rng):
    fs, t = scope_time()
    fsa, ta, pre = card_time()
    sc = analyse_signal(fs, [scope_capture(generator(t, F, 2.0, 0.0, 0.4), 0.5 * 1.5, rng)])
    sa = analyse_signal(fsa, [soundcard_capture(0.5 * np.sin(W * ta + 0.4), fsa, rng, preroll=pre)])
    sd = analyse_signal(fs, [scope_capture(generator(t, F, 2.0, A_DC * 2.0, 0.4), 1.0, rng)])
    sdac = analyse_signal(fsa, [soundcard_capture(0.3 * A_DC + 0.3 * np.sin(W * ta + 0.4), fsa, rng,
                                                  preroll=pre)])
    tau = np.linspace(0, 0.032, 1000)
    fig = plt.figure(figsize=(14.0, 5.2))
    ax1 = fig.add_subplot(1, 3, 1)
    ax1.plot(1e3 * tau, 100 * np.sin(W * tau) ** 2, color="#191919", lw=3, alpha=0.2, label="theory sin²(ωτ)")
    ax1.plot(1e3 * sc["tau"], 100 * sc["x"], color=SERIES[0], lw=1.4, label="8-bit scope (simulated)")
    ax1.plot(1e3 * sa["tau"], 100 * sa["x"], color=SERIES[1], lw=1.0, ls="--",
             label="sound card, AC-coupled (simulated)")
    for v, lab, col in ((5, "5 ms: 100% change", SERIES[7]), (10, "10 ms: back to 0% (one dial tick)", SERIES[2]),
                        (20, "20 ms: pointer back (one pointer tick)", INK2)):
        ax1.axvline(v, color=col, lw=1.0, ls=":", label=lab)
    ax1.set_xlabel("delay τ of the copy (ms)")
    ax1.set_ylabel("change x = 1 − R² (%)")
    ax1.set_ylim(-3, 105)
    ax1.set_title("2. Pure 50 Hz sine vs its delayed copy")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)
    ax2 = fig.add_subplot(1, 3, 2)
    fdc = A_DC ** 2 / (A_DC ** 2 + 0.5)
    Rth = fdc + (1 - fdc) * np.cos(W * tau)
    ax2.plot(1e3 * tau, 100 * (1 - Rth ** 2), color="#191919", lw=3, alpha=0.2, label="theory, 40.8% DC power")
    ax2.plot(1e3 * sd["tau"], 100 * sd["x"], color=SERIES[0], lw=1.4, label="8-bit scope, DC coupling")
    ax2.plot(1e3 * sdac["tau"], 100 * sdac["x"], color=SERIES[1], lw=1.0, ls="--",
             label="sound card: DC removed → pure sine")
    for v, lab, col in ((7.42, "7.42 ms: 100% (K4 limit 1.380/⟨ω⟩)", SERIES[7]),
                        (10, "10 ms: still 96.6% (no half-period return)", INK2), (20, "20 ms: back to 0%", SERIES[2])):
        ax2.axvline(v, color=col, lw=1.0, ls=":", label=lab)
    ax2.set_xlabel("delay τ of the copy (ms)")
    ax2.set_ylabel("change x = 1 − R² (%)")
    ax2.set_ylim(-3, 105)
    ax2.set_title("3. DC (0.587 × amplitude) + 50 Hz")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)
    # the dial: outer ring = pointer angle phi = omega*tau (20 ms per lap),
    # inner ring = relative phase theta = 2*omega*tau (10 ms per lap), colour = change x = sin^2(theta/2)
    ax3 = fig.add_subplot(1, 3, 3, projection="polar")
    ax3.set_theta_zero_location("N")
    ax3.set_theta_direction(-1)
    tt = np.linspace(0, 0.020, 721)
    phi = W * tt
    x = np.sin(phi) ** 2
    ax3.scatter(phi, np.full_like(phi, 1.0), c=x, cmap="Oranges", vmin=-0.15, vmax=1, s=10, linewidths=0)
    tt2 = np.linspace(0, 0.010, 721)
    th = 2 * W * tt2
    ax3.scatter(th, np.full_like(th, 0.62), c=np.sin(th / 2) ** 2, cmap="Oranges", vmin=-0.15, vmax=1, s=10,
                linewidths=0)
    for ms, ang, r, lab in ((0, 0, 1.13, "0 ms"), (5, np.pi / 2, 1.13, "5 ms"), (10, np.pi, 1.13, "10 ms"),
                            (15, 1.5 * np.pi, 1.13, "15 ms")):
        ax3.annotate(lab, (ang, r), fontsize=7.5, ha="center", va="center", color=SERIES[0])
    for ang, lab in ((0, "0 / 10 ms\n0%"), (np.pi, "5 ms\n100%")):
        ax3.annotate(lab, (ang, 0.36), fontsize=7.5, ha="center", va="center", color=SERIES[7])
    ax3.set_ylim(0, 1.25)
    ax3.set_yticks([])
    ax3.set_xticks([])
    ax3.set_title("Two hands: outer = pointer (20 ms/lap)\ninner = relative phase θ (10 ms/lap); "
                  "colour = change", fontsize=9)
    fig.suptitle("Experiments 2 and 3 (simulated): the change between a signal and its delayed copy",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k6/sa1_home_change.png")
    return sc, sa, sd, sdac


def figure_flicker():
    t = np.linspace(0, 0.04, 4001)
    light_raw = np.sin(W * t) ** 2                       # power into a resistive load ~ V^2: 100 Hz
    light_smooth = 1 - 0.1 * np.cos(2 * W * t)           # illustrative 10% residual flicker (assumption)
    light_smooth /= light_smooth.max()
    fig, ax = plt.subplots(figsize=(8.5, 3.6))
    ax.plot(1e3 * t, light_raw, color=SERIES[3], lw=1.6, label="unsmoothed: light ∝ V² (100% flicker)")
    ax.plot(1e3 * t, light_smooth, color=SERIES[6], lw=1.2, ls="--", label="smoothed lamp (illustrative 10%)")
    for fps, mk, col in ((240, "s", SERIES[0]), (960, "o", SERIES[1])):
        tf = np.arange(0, 0.04, 1 / fps) + 0.37e-3
        ax.plot(1e3 * tf, np.sin(W * tf) ** 2, mk, color=col, ms=4.5, label=f"phone slow motion, {fps} frames/s")
    for k in range(5):
        ax.axvline(10 * k, color=INK2, lw=0.6, ls=":")
    ax.set_xlabel("time (ms)   (dotted: every 10 ms = one flicker = the energy split repeating)")
    ax.set_ylabel("light (relative)")
    ax.set_ylim(-0.05, 1.35)
    ax.set_title("4. Lamp on 50 Hz mains flickers at 100 Hz (filmed, no electrical contact)")
    ax.legend(loc="upper right", fontsize=7, ncol=2)
    save(fig, "k6/sa1_home_flicker.png")


def main():
    t0 = time.time()
    style()
    rng = np.random.default_rng(5)
    rows = run_configs()
    lines = ["Experiment simulations, 20 noise realisations each (mean +- std, [min, max])"]
    for k, v in rows.items():
        v = np.array(v)
        lines.append(f"  {k:52s} {v.mean():10.4f} +- {v.std():.4f}   [{v.min():.4f}, {v.max():.4f}]")
    p = figure_pointer(rng)
    sc, sa, sd, sdac = figure_change(rng)
    figure_flicker()
    lines.append(f"figure runs: pointer tick {1e3 * p['pointer_tick']:.3f} ms; scope sine 100% at "
                 f"{1e3 * sc['tau_100']:.3f} ms, back at {1e3 * sc['tau_return']:.3f} ms; DC+sine 100% at "
                 f"{1e3 * sd['tau_100']:.3f} ms (K4 limit {1e3 * sd['bound_KR']:.3f} ms); sound card DC+sine "
                 f"100% at {1e3 * sdac['tau_100']:.3f} ms (DC lost)")
    lines.append("frames per flicker: 240 fps -> 2.4, 960 fps -> 9.6; in 30 fps playback the flicker appears at "
                 f"{100 * 30 / 240:.1f} Hz and {100 * 30 / 960:.2f} Hz")
    print("\n".join(lines))
    (HERE / "sa1_home_sim_summary.txt").write_text("\n".join(lines) + "\n")
    print(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
