"""K8.sa2 B2: the cube's ledger with a moving wall, and what stays fixed (1D cavity, exact).

Exact classical solution by characteristics / Moore's function (sa2_moving_lib.py), c = 1,
L0 = 1, units of energy arbitrary (initial energy 1 unless stated).

Part 1  ledger: E(t) + W(t) = E(0), W = int F v dt with the moving-mirror force
        F = (1/2)(1 - v^2) A_x(L)^2 (rest-frame pressure); compared with the naive forces
        (1/2)A_x^2 (static formula) and u(L) = (A_t^2 + A_x^2)/2 (energy density at the wall).
Part 2  (mode energies E_n and adiabatic invariants E_n/omega_n along the slow run; the
        speed / smoothness scan is in sa2_adiabatic_scan.py)
Part 3  parametric (resonant) motion L = 1 + eps sin(2 omega_1 t), eps = 0.005: growth of the
        field energy, cascade to modes 3, 5, ..., ledger closure.
Outputs: figures/k8/sa2_moving_wall_ledger.png,
         experiments/k8/sa2_moving_wall_slow.csv, sa2_moving_wall_parametric.csv
Run: .venv/bin/python experiments/k8/sa2_moving_wall.py     (~3 min)
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.fft import dst

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa2_moving_lib import Wall, Field  # noqa: E402

PI = np.pi
t_start = time.time()


def hdr(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


def amps_for(energies, L0=1.0):
    """amplitudes a_n of sin(n pi x/L0) giving mode energies E_n = a_n^2 n^2 pi^2/(4 L0)."""
    return {n: 2 * np.sqrt(E * L0) / (n * PI) for n, E in energies.items()}


# ======================================================================================
hdr("Part 1  ledger with a moving mirror (C2 compression 1 -> 1/2, v_max = 0.05 c)")
w1 = Wall(step="C2", L1=0.5, vmax=0.05)
f1 = Field(w1, amps_for({1: 1.0, 2: 0.5, 3: 0.25}))
tmax1 = w1.T + 6.0
sing1 = w1.singular_u(tmax1 + 2)
ts1 = np.linspace(0, tmax1, 301)
E1 = f1.energies(ts1, sing1)
W1 = f1.work(ts1, sing1)
W1b = f1.work(ts1, sing1, panel=0.02, nodes=30)
E1b = f1.energies(ts1, sing1, panel=0.05, nodes=30)
print(f"quadrature refinement: max |dE| = {np.max(np.abs(E1b - E1)):.1e}, "
      f"max |dW| = {np.max(np.abs(W1b['exact'] - W1['exact'])):.1e}")
E0 = E1[0]
print(f"E(0) = {E0:.15f}  (set to 1.75 = 1 + 0.5 + 0.25)")
for k in W1:
    r = np.max(np.abs(E1 + W1[k] - E0)) / E0
    print(f"  force '{k:15s}': max |E + W - E0| / E0 = {r:.2e}   (final W = {W1[k][-1]:+.12f})")
print(f"  E(end) = {E1[-1]:.12f};  E(end) L1 / (E0 L0) - 1 = {E1[-1] * 0.5 / E0 - 1:+.3e}")
# the same for a sudden (C0) start/stop: R has kinks, A_t jumps
w0 = Wall(step="C0", L1=0.5, vmax=0.05)
f0 = Field(w0, amps_for({1: 1.0}))
sing0 = w0.singular_u(w0.T + 8)
ts0 = np.linspace(0, w0.T + 5, 121)
E0s = f0.energies(ts0, sing0)
W0s = f0.work(ts0, sing0)
for k in W0s:
    print(f"  C0 (sudden) ramp, force '{k}': max |E + W - E0|/E0 = "
          f"{np.max(np.abs(E0s + W0s[k] - E0s[0])) / E0s[0]:.2e}")
# rest-frame check: F = 2 g_in^2 (1-v)/(1+v)
tt = np.linspace(0.3, w1.T - 0.3, 7)
gin = f1.g(tt - w1.L(tt))
v = w1.v(tt)
print(f"  F_exact / [2 g_in^2 (1-v)/(1+v)] - 1 = "
      f"{np.max(np.abs(f1.force(tt) / (2 * gin ** 2 * (1 - v) / (1 + v)) - 1)):.1e}"
      "  (equals the pressure in the mirror's rest frame)")

# mode energies and adiabatic invariants along the slow run
nm = 3
Et, Jt = f1.modes_many(ts1, nm, sing1)
for n in range(nm):
    dj = Jt[:, n] / Jt[0, n] - 1
    print(f"  mode {n + 1}: E_n {Et[0, n]:.4f} -> {Et[-1, n]:.6f} (x{Et[-1, n] / Et[0, n]:.6f}); "
          f"E_n/w_n: max |rel. change| during = {np.max(np.abs(dj[ts1 <= w1.T])):.2e}, "
          f"after stop = {dj[-1]:+.2e}")
with open(HERE / "sa2_moving_wall_slow.csv", "w") as f:
    f.write("# K8.sa2 B2 Part 1: C2 compression L 1 -> 0.5, vmax = 0.05 c; c = L0 = 1\n")
    f.write("t,L,v,E,W_exact,E_plus_W,W_static,W_energy_density,E1,E2,E3,J1,J2,J3\n")
    for i, t in enumerate(ts1):
        f.write(f"{t:.6f},{float(w1.L(t)):.12f},{float(w1.v(t)):.12f},{E1[i]:.15e},"
                f"{W1['exact'][i]:.15e},{E1[i] + W1['exact'][i]:.15e},{W1['static'][i]:.15e},"
                f"{W1['energy_density'][i]:.15e},"
                + ",".join(f"{x:.15e}" for x in Et[i]) + ","
                + ",".join(f"{x:.15e}" for x in Jt[i]) + "\n")

# ======================================================================================
hdr("Part 3  parametric pumping: L = 1 +- eps sin(Omega t), Omega = 2 omega_1 = 2 pi, eps = 0.005")


def mode_actions(fld, t, N=8192):
    """E_n, J_n = E_n/w_n for n = 1..N-1 from a sine transform of A and A_t on a uniform grid
    (trapezoid = DST-I; accurate for n << N; used for the cascade and the total action)."""
    L = float(fld.w.L(t))
    x = np.arange(1, N) * L / N
    Fp_, gp = fld.A_and_g(t + x)
    Fm_, gm = fld.A_and_g(t - x)
    q = np.sqrt(L / 2) * dst(Fp_ - Fm_, type=1) / N
    P = np.sqrt(L / 2) * dst(gp - gm, type=1) / N
    wn = np.arange(1, N) * PI / L
    En = 0.5 * (P * P + wn * wn * q * q)
    return En, En / wn


def energy_uniform(fld, t, M=400000):
    L = float(fld.w.L(t))
    u = np.linspace(t - L, t + L, M + 1)
    g = fld.g(u)
    return np.trapezoid(g * g, u)


eps = 0.005
vmx = eps * 2 * PI
w_1 = PI
tmax3 = 120.0
ts3 = np.linspace(0, tmax3, 241)
w3 = Wall(kind="sine", eps=eps, Omega=2 * PI)          # wall first moves OUTWARD
f3 = Field(w3, amps_for({1: 1.0}))
sing3 = w3.singular_u(tmax3 + 4)


def pan(t):
    # panel width shrinking like the pulses (width ~ 1 / Doppler product, rate ~ 2 eps w1)
    return max(0.003, 0.1 * np.exp(-2 * eps * w_1 * max(0.0, t - 20.0)))


E3 = f3.energies(ts3, sing3, panel=pan)
W3 = f3.work(ts3, sing3, panel=pan)["exact"]
chk = ts3[-41::10]
E3b = f3.energies(chk, sing3, panel=lambda t: pan(t) / 2, nodes=30)
W3b = f3.work(chk, sing3, panel=lambda t: pan(t) / 2, nodes=30)["exact"]
print(f"  quadrature refinement on t = 100..120: max |dE|/E = "
      f"{np.max(np.abs(E3b - E3[-41::10]) / E3b):.1e}; |d(W(120)-W(100))| = "
      f"{abs((W3b[-1] - W3b[0]) - (W3[-1] - W3[-41])):.1e}")
clos = np.abs(E3 + W3 - E3[0])
print(f"  E(0) = {E3[0]:.12f}; E(120) = {E3[-1]:.10f}; W(120) = {W3[-1]:+.10f}")
print(f"  ledger: max |E + W - E0| = {clos.max():.2e} (relative to E0: {clos.max() / E3[0]:.1e}, "
      f"to max E: {clos.max() / E3.max():.1e})")
print(f"  initial slope dE/dt (t < 2): {np.polyfit(ts3[ts3 <= 2], E3[ts3 <= 2], 1)[0]:+.5f}"
      f" ; -eps*w1*E0 = {-eps * w_1:+.5f}")
# late times (to 200) with a fine uniform grid (energy only)
tl = np.array([120.0, 140.0, 160.0, 180.0, 200.0])
El = np.array([energy_uniform(f3, t, M=60000) for t in tl])
El2 = np.array([energy_uniform(f3, t, M=30000) for t in tl])
print(f"  late energies (uniform grid, 6e4 pts; change vs 3e4 pts {np.max(np.abs(El - El2) / El):.0e}): "
      + ", ".join(f"E({t:.0f}) = {e:.4f}" for t, e in zip(tl, El)))
print(f"  E(120) uniform grid vs GL: {El[0] / E3[-1] - 1:+.1e}")
# the opposite pump phase: wall first moves INWARD
w3m = Wall(kind="sine", eps=-eps, Omega=2 * PI)
f3m = Field(w3m, amps_for({1: 1.0}))
sing3m = w3m.singular_u(tmax3 + 4)
ts3m = ts3[::4]
E3m = f3m.energies(ts3m, sing3m, panel=pan)
print(f"  inward-first run: initial slope dE/dt = "
      f"{np.polyfit(ts3m[ts3m <= 2], E3m[ts3m <= 2], 1)[0]:+.5f}; E(120) = {E3m[-1]:.4f}")
rates = []
for lo, hi in ((0, 10), (10, 30), (30, 60), (60, 90), (90, 120)):
    m = (ts3 >= lo) & (ts3 <= hi)
    mm = (ts3m >= lo) & (ts3m <= hi)
    p = np.polyfit(ts3[m], np.log(E3[m]), 1)[0]
    pm = np.polyfit(ts3m[mm], np.log(E3m[mm]), 1)[0]
    rates.append((lo, hi, p, pm))
    print(f"  growth rate of ln E on [{lo:3d},{hi:3d}]: outward-first {p / (eps * w_1):+.3f} eps w1, "
          f"inward-first {pm / (eps * w_1):+.3f} eps w1")
pl = np.polyfit(tl, np.log(El), 1)[0]
print(f"  growth rate on [120,200] (outward-first): {pl / (eps * w_1):+.4f} eps w1")
print(f"  prediction (late): ln[(1+v)/(1-v)]/(2 L0/c) = {np.log((1 + vmx) / (1 - vmx)) / 2 / (eps * w_1):.4f}"
      f" eps w1 (v_max = {vmx:.4f} c); (early: +-eps w1, sign set by the pump phase)")
# Doppler bookkeeping: max R' grows exactly like the Doppler factor per round trip
for t in (60.0, 120.0, 200.0):
    L = float(w3.L(t))
    Rp = w3.R(np.linspace(t - L, t + L, 200001))[1]
    print(f"  t = {t:.0f}: max R' = {Rp.max():.4e}; ln(max R')/t = {np.log(Rp.max()) / t / (eps * w_1):.4f} eps w1")
# mode cascade and total action from the sine transform
tsm = ts3[::4]
EJ = [mode_actions(f3, t) for t in tsm]
E3n = np.array([e for e, j in EJ])
J3 = np.array([j for e, j in EJ])
print(f"  check: sum of DST mode energies / E: min {np.min(E3n.sum(1) / E3[::4]):.6f}, "
      f"max {np.max(E3n.sum(1) / E3[::4]):.6f}")
print(f"  mode energies at t = 120 (fraction of E): " + ", ".join(
    f"n={n}: {E3n[-1, n - 1] / E3[-1]:.3f}" for n in range(1, 8)) +
      f"; n <= 41: {E3n[-1, :41].sum() / E3[-1]:.3f}")
print(f"  even modes at the sampled times t = 0, 2, 4, ... (whole round trips): max fraction "
      f"{np.max(E3n[:, 1::2].sum(1) / E3[::4]):.1e} (they vanish exactly there; observed, not explained)")
tev = np.array([30.25, 30.5, 60.5, 90.75, 119.5])
Eev, _ = f3.modes_many(tev, 8, sing3, panels=128)
print("  even modes between round trips (GL, 8 modes): fraction of E = " + ", ".join(
    f"t={t}: {e[1::2].sum() / e.sum():.1e}" for t, e in zip(tev, Eev)))
Ntot = J3.sum(1) / J3[0, 0]
print(f"  total action sum_n E_n/w_n (classical 'number of quanta' x hbar): min x{Ntot.min():.3f}, "
      f"at t=120 x{Ntot[-1]:.3f}, while E x{E3[-1] / E3[0]:.2f}")
jl = [mode_actions(f3, t, N=32768)[1].sum() / J3[0, 0] for t in (160.0, 200.0)]
Jm_all = np.array([mode_actions(f3m, t)[1].sum() / J3[0, 0] for t in tsm])
Jm = Jm_all[::15]
print("  inward-first run: total action at t = 0, 30, 60, 90, 120: " + ", ".join(f"x{j:.3f}" for j in Jm)
      + f" while E x{E3m[-1]:.1f} at 120")
print(f"  total action at t = 160, 200 (N = 32768): x{jl[0]:.3f}, x{jl[1]:.3f} "
      f"while E x{El[2]:.1f}, x{El[4]:.1f}")
with open(HERE / "sa2_moving_wall_parametric.csv", "w") as f:
    f.write(f"# K8.sa2 B2 Part 3: L = 1 + {eps} sin(2 pi t) (outward first), initial mode 1, "
            "c = L0 = 1; E_inward = run with L = 1 - eps sin(2 pi t) (every 4th row)\n")
    f.write("t,L,v,E,W,E_plus_W,E_inward," + ",".join(f"J{n}" for n in (1, 3, 5, 7, 9))
            + ",J_total\n")
    for i, t in enumerate(ts3):
        jj = (",".join(f"{J3[i // 4, n - 1]:.10e}" for n in (1, 3, 5, 7, 9))
              + f",{J3[i // 4].sum():.10e}") if i % 4 == 0 else ",,,,,"
        em = f"{E3m[i // 4]:.12e}" if i % 4 == 0 else ""
        f.write(f"{t:.6f},{float(w3.L(t)):.12f},{float(w3.v(t)):.12f},{E3[i]:.15e},{W3[i]:.15e},"
                f"{E3[i] + W3[i]:.15e},{em}," + jj + "\n")

# ======================================================================================
style()
fig, axs = plt.subplots(2, 4, figsize=(17, 8.2))
ax = axs[0, 0]
ax.plot(ts1, E1, color=SERIES[0], label="field energy E")
ax.plot(ts1, W1["exact"], color=SERIES[1], label="work done by the field on the wall W")
ax.plot(ts1, E1 + W1["exact"], color="#191919", lw=2.2, label="E + W")
ax.axvspan(0, w1.T, color="#eeeeee", zorder=0)
ax.set_xlabel("time t (units L₀/c)")
ax.set_ylabel("energy (initial E = 1.75)")
ax.set_title("slow compression L₀ → L₀/2 (C², v ≤ 0.05c)", fontsize=10)
ax.legend(fontsize=7)
ax = axs[0, 1]
for n in range(nm):
    ax.plot(ts1, Et[:, n], color=SERIES[n], label=f"mode {n + 1}: E_n")
ax.axvspan(0, w1.T, color="#eeeeee", zorder=0)
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("mode energy E_n")
ax.set_title("each mode's energy rises ∝ ω_n ∝ 1/L", fontsize=10)
ax.legend(fontsize=7)
ax = axs[0, 2]
for n in range(nm):
    ax.plot(ts1, Jt[:, n] / Jt[0, n] - 1, color=SERIES[n], label=f"mode {n + 1}")
ax.axvspan(0, w1.T, color="#eeeeee", zorder=0)
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("(E_n/ω_n) / initial − 1")
ax.set_title("E/ω per mode: wobbles while moving, back after", fontsize=10)
ax.legend(fontsize=7)
ax = axs[0, 3]
ax.semilogy(ts1[1:], np.abs(E1 + W1["exact"] - E0)[1:] / E0 + 1e-17, color="#191919",
            label="F = ½(1−v²)A_x² (moving mirror)")
ax.semilogy(ts1[1:], np.abs(E1 + W1["static"] - E0)[1:] / E0, color=SERIES[1],
            label="F = ½A_x² (static formula)")
ax.semilogy(ts1[1:], np.abs(E1 + W1["energy_density"] - E0)[1:] / E0, color=SERIES[0],
            label="F = u at the wall")
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("|E + W − E₀| / E₀")
ax.set_title("ledger closure: which pressure?", fontsize=10)
ax.legend(fontsize=7)
# parametric row
ax = axs[1, 0]
ax.plot(ts3, E3, color=SERIES[0], label="field energy E")
ax.plot(ts3, W3, color=SERIES[1], label="work by the field on the wall W")
ax.plot(ts3, E3 + W3, color="#191919", lw=2.2, label="E + W")
ax.plot(ts3m, E3m, color=SERIES[2], ls="--", lw=1.0, label="E, opposite pump phase")
ax.set_yscale("symlog", linthresh=1.0)
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("energy (initial E = 1; symlog)")
ax.set_title(f"resonant shaking Ω = 2ω₁, ε = {eps}", fontsize=10)
ax.legend(fontsize=7)
ax = axs[1, 1]
for j, n in enumerate((1, 3, 5, 7, 9)):
    ax.semilogy(tsm, E3n[:, n - 1], color=SERIES[j], label=f"mode {n}")
ax.semilogy(ts3, E3, color="#191919", lw=1.0, ls="--", label="total E")
ax.set_ylim(1e-5, 50)
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("mode energy E_n")
ax.set_title("energy spreads to higher (mostly odd) modes", fontsize=10)
ax.legend(fontsize=7, ncol=2)
ax = axs[1, 2]
for j, n in enumerate((1, 3, 5, 7, 9)):
    ax.semilogy(tsm, J3[:, n - 1] / J3[0, 0], color=SERIES[j], label=f"mode {n}")
ax.semilogy(tsm, Ntot, color="#191919", lw=1.6, ls="--", label="sum over all modes")
ax.semilogy(tsm, Jm_all, color=SERIES[2], lw=1.2, ls="-.", label="sum, opposite pump phase")
ax.set_ylim(1e-5, 10)
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("(E_n/ω_n) / (E₁/ω₁ at t = 0)")
ax.set_title("E/ω per mode NOT kept; the total changes ×0.4–×4", fontsize=10)
ax.legend(fontsize=7, ncol=2)
ax = axs[1, 3]
ax.semilogy(ts3[1:], clos[1:] / E3[0] + 1e-17, color="#191919", label="|E + W − E₀| / E₀")
ax.semilogy(ts3[1:], clos[1:] / E3[1:], color=SERIES[0], label="|E + W − E₀| / E(t)")
ax.set_xlabel("time t (L₀/c)")
ax.set_ylabel("ledger residual")
ax.set_title("ledger still closes", fontsize=10)
ax.legend(fontsize=7)
fig.suptitle("1D cavity with a moving mirror (exact solution): field energy + work on the wall"
             " = constant", fontsize=12)
fig.tight_layout()
save(fig, "k8/sa2_moving_wall_ledger.png")

print(f"\nrun time {time.time() - t_start:.1f} s")
