"""K8.sa2 B2 Part 2: how well is E_1/omega_1 kept when the wall of a 1D cavity moves?

Exact solution (Moore's function, sa2_moving_lib.py), c = L0 = 1, initial state = mode 1.
Compression L: 1 -> 1/2 with four ramp shapes of increasing smoothness at the two ends:
  C0 (sudden: velocity jumps), C1 (acceleration jumps), C2 (jerk jumps), C-infinity
  (exp(-1/tau) blend: all derivatives continuous, not analytic at the ends),
at maximum speed v = 0.001 ... 0.1 c.  Two errors are separated:
  'wobble'    : max |J1(t)/J1(0) - 1| over one oscillation period 2L at mid-ramp (full speed);
                it disappears when the wall stops (oscillating, reversible error);
  'permanent' : J1/J1(0) - 1 after the wall has stopped (constant in time; checked at two times).
Prediction (scratchpad K8.sa2 19:21): wobble ~ v; permanent ~ v^1, v^2, v^3 for C0, C1, C2,
faster than any power for C-infinity.
Outputs: experiments/k8/sa2_adiabatic_scan.csv, figures/k8/sa2_adiabatic_scaling.png
Run: .venv/bin/python experiments/k8/sa2_adiabatic_scan.py     (~2-3 min)
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa2_moving_lib import Wall, Field  # noqa: E402

PI = np.pi
t0 = time.time()
vlist = [0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1]
steps = ("C0", "C1", "C2", "Cinf")
scan = []
for step in steps:
    for vm in vlist:
        w = Wall(step=step, L1=0.5, vmax=vm)
        fl = Field(w, {1: 2 / PI})          # mode 1, energy 1
        sing = w.singular_u(w.T + 10)
        tm = 0.5 * w.T
        Lm = float(w.L(tm))
        t_w = np.concatenate([[0.0], tm + np.linspace(-Lm, Lm, 41)])
        t_a = np.array([w.T + 1.3, w.T + 4.7])
        En, J = fl.modes_many(np.concatenate([t_w, t_a]), 4, sing, chunk=45)
        J1 = J[:, 0] / J[0, 0] - 1
        wob = np.max(np.abs(J1[1:42]))
        perm, perm2 = J1[42], J1[43]
        Etot = fl.energies(t_a[:1], sing)[0]
        leak = 1 - En[42, 0] / Etot
        EL = Etot * w.L1 / (1.0 * w.L0) - 1
        scan.append((step, vm, w.T, wob, perm, perm2, leak, EL))
        print(f"  {step:4s} v = {vm:5.3f} (T = {w.T:7.1f}): wobble at full speed {wob:.3e}; "
              f"after stop dJ1/J1 = {perm:+.3e} (check {perm2:+.3e}); outside mode 1 {leak:.1e}; "
              f"E L/(E0 L0) - 1 = {EL:+.2e}   [{time.time() - t0:.0f} s]", flush=True)

with open(HERE / "sa2_adiabatic_scan.csv", "w") as f:
    f.write("# K8.sa2 B2 Part 2: compression L 1 -> 0.5, initial mode 1 (energy 1), c = L0 = 1\n")
    f.write("profile,vmax,T,wobble_at_full_speed,rel_dJ1_after,rel_dJ1_after_check,"
            "energy_fraction_outside_mode1,EL_over_E0L0_minus_1\n")
    for r in scan:
        f.write(f"{r[0]},{r[1]},{r[2]:.6f}," + ",".join(f"{x:.6e}" for x in r[3:]) + "\n")

print("\nlog-log slopes (fit over v <= 0.02):")
for step in steps:
    rr = np.array([(r[1], abs(r[4]), r[3], abs(r[4] - r[5])) for r in scan
                   if r[0] == step and r[1] <= 0.02])
    # resolved = the two after-stop measurements agree to 5% (otherwise: rounding floor ~1e-12)
    ok = rr[:, 3] < 0.05 * rr[:, 1]
    sl = np.polyfit(np.log(rr[ok, 0]), np.log(rr[ok, 1]), 1)[0] if ok.sum() >= 2 else np.nan
    sw = np.polyfit(np.log(rr[:, 0]), np.log(rr[:, 2]), 1)[0]
    print(f"  {step:4s}: permanent change slope {sl:.2f} ({ok.sum()} resolved points, v <= 0.02); "
          f"wobble slope {sw:.2f}; wobble / v at v = 0.001: "
          f"{rr[0, 2] / rr[0, 0]:.3f}")

style()
fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
mk = {"C0": "o", "C1": "s", "C2": "^", "Cinf": "D"}
lab = {"C0": "sudden start/stop (C⁰)", "C1": "C¹ ramp", "C2": "C² ramp", "Cinf": "C^∞ ramp"}
for j, step in enumerate(steps):
    rr = np.array([(r[1], abs(r[4]), r[3]) for r in scan if r[0] == step])
    axs[0].loglog(rr[:, 0], np.maximum(rr[:, 1], 1e-16), mk[step] + "-", color=SERIES[j],
                  label=lab[step])
    axs[1].loglog(rr[:, 0], rr[:, 2], mk[step] + "-", color=SERIES[j], label=lab[step])
vv = np.array([1e-3, 1e-1])
for pw in (1, 2, 3):
    axs[0].loglog(vv, 0.2 * vv ** pw, ":", color="#999999", lw=0.8)
    axs[0].text(vv[-1] * 1.05, 0.2 * vv[-1] ** pw, f"∝ v{'¹²³'[pw - 1]}", fontsize=7, color="#666666")
axs[0].axhspan(1e-16, 1e-11, color="#eeeeee", zorder=0)
axs[0].set_xlabel("maximum wall speed v / c")
axs[0].set_ylabel("|Δ(E₁/ω₁)| / (E₁/ω₁) after the wall stops")
axs[0].set_title("permanent change of E/ω (grey: rounding floor of long runs)", fontsize=10)
axs[0].legend(fontsize=7)
axs[1].loglog(vv, vv / (2 * PI), ":", color="#999999", lw=0.8)
axs[1].text(vv[-1] * 0.55, vv[-1] / (2 * PI) * 0.75, "v/2π", fontsize=7, color="#666666")
axs[1].set_xlabel("maximum wall speed v / c")
axs[1].set_ylabel("max |Δ(E₁/ω₁)| / (E₁/ω₁) at full speed")
axs[1].set_title("reversible wobble while the wall moves", fontsize=10)
axs[1].legend(fontsize=7)
fig.tight_layout()
save(fig, "k8/sa2_adiabatic_scaling.png")
print(f"run time {time.time() - t0:.1f} s")
