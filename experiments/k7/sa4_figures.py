"""K7.sa4 figures (reads the cached runs in experiments/k7/sa4_ckpt/ and the JSON summaries; run the measurement
scripts first). Usage: .venv/bin/python experiments/k7/sa4_figures.py   (< 20 s)

  figures/k7/sa4_spin_orbit_ticks.png  spin tick vs orbit tick for g = 2, g = 1 (a = -1/2) and g = 2.1 (a = 0.05)
  figures/k7/sa4_rest_g.png            rest packets: precession vs exact LL, and g vs field strength
  figures/k7/sa4_helicity.png          <Sigma.pi> conservation (uniform / non-uniform B, Chebyshev / split-step)
  figures/k7/sa4_pauli.png             anomaly scan: measured omega_a vs a (BMT line omega_a = a eB/m)
"""
import json

import matplotlib.pyplot as plt
import numpy as np

from sa4_core import CKPT, OUT, SERIES, save, style
from sa4_landau import LLModel


def load(name):
    d = np.load(CKPT / name)        # numeric arrays only (written by the sa4 scripts)
    return {k: d[k] for k in d.files}


def turns(z):
    ph = np.unwrap(np.angle(z))
    return (ph - ph[0]) / (2 * np.pi)


def fig_ticks():
    b = 0.02
    Tc = 2 * np.pi / b
    runs = [(0.0, "g = 2 (Dirac, a = 0)", SERIES[0]), (-0.5, "g = 1 (a = −½, the round-1 π ring)", SERIES[1]),
            (0.05, "g = 2.1 (exaggerated anomaly a = 0.05)", SERIES[2])]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
    for a, lab, col in runs:
        d = load(f"sa4_pauli_b0.02_p0.2_a{a}.npz")
        Sp = d["S_up"] + d["S_lo"]
        to, ts = turns(d["pi"]), turns(Sp)
        gam = b / np.polyfit(d["t"], 2 * np.pi * to, 1)[0]          # orbit gamma = eB/(m omega_orbit), measured
        ax[0].plot(to, ts, color=col, lw=2.0, label=lab)
        ax[0].plot(to, (1 + a * gam) * to, color=col, lw=0.9, ls=":")
        th = np.unwrap(np.arctan2(-d["Sxpi"], d["Sdotpi"]))
        x = d["t"] / Tc
        ax[1].plot(x, (th - th[0]) / (2 * np.pi), color=col, lw=2.0, label=lab)
        ax[1].plot(x, a * x, color="k", lw=0.8, ls=":")
    ax[0].plot([], [], color="k", lw=0.9, ls=":", label="BMT: spin turns = (1 + aγ) × orbit turns, γ = eB/(m ω_orbit)")
    ax[0].annotate("g = 1: ≈ ½ spin turn (π) per orbit", xy=(4.0, 1.96), xytext=(3.3, 0.9), fontsize=8,
                   color=SERIES[1], arrowprops=dict(arrowstyle="->", color=SERIES[1], lw=0.8))
    ax[0].annotate("g = 2: one spin turn per orbit\n(+0.9 % = Zeeman term, O(eB/m²))", xy=(5.0, 5.05),
                   xytext=(4.1, 3.55), fontsize=8, color=SERIES[0],
                   arrowprops=dict(arrowstyle="->", color=SERIES[0], lw=0.8))
    ax[0].set_xlabel("orbit tick: cumulative turns of ⟨π⟩ (kinetic momentum)")
    ax[0].set_ylabel("spin tick: cumulative turns of ⟨Σ⊥⟩")
    ax[0].set_title("(a) spin tick vs orbit tick (Dirac packet, b = eB/m² = 0.02)")
    ax[0].legend(loc="upper left")
    ax[1].plot([], [], color="k", lw=0.8, ls=":", label="BMT: Θ = a × (t / T_c), T_c = 2πm/eB")
    ax[1].set_xlabel("time  t / T_c")
    ax[1].set_ylabel("spin angle relative to momentum, Θ (turns)")
    ax[1].set_title("(b) the drift between the two ticks (from ⟨Σ·π⟩, ⟨β(Σ×π)_z⟩)")
    ax[1].legend(loc="lower left")
    fig.tight_layout()
    save(fig, "k7/sa4_spin_orbit_ticks.png")


def fig_rest():
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    b = 0.05
    Tc = 2 * np.pi / b
    for i, s in enumerate((0.5, 1.0, 2.0)):
        d = load(f"sa4_rest_rest_b{b}_s{s}.npz")
        t = d["t"]
        ll = LLModel(b, 0.0, nmax=70)
        rho, _ = ll.density_rest(s / np.sqrt(b), (1, 1))
        tt = np.linspace(0, t[-1], 1500)
        L = ll.series(rho, tt, keys=("S_up", "S_lo"))
        ax[0].plot(tt / Tc, np.real(L["S_up"] + L["S_lo"]), color=SERIES[i], lw=1.2,
                   label=f"σ = {s:g} ℓ_B: exact Landau levels" + (" (same for ½ and 2)" if s == 2.0 else ""))
        ax[0].plot(t[::2] / Tc, np.real(d["S_up"] + d["S_lo"])[::2], "o", ms=3, color=SERIES[i],
                   label=f"σ = {s:g} ℓ_B: grid simulation")
    ax[0].set_xlabel("time  t / T_c   (T_c = 2πm/eB)")
    ax[0].set_ylabel("⟨Σ_x⟩  (= ⟨βΣ_x⟩ here)")
    ax[0].set_title("(a) spin precession at rest, b = 0.05")
    ax[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)
    bb = np.linspace(0.002, 0.06, 200)
    ax[1].plot(bb, 2 * (np.sqrt(1 + 2 * bb) - 1) / bb, color=SERIES[0], lw=1.4,
               label="exact: 2ω_s/(eB/m) = 2m/Ē, Ē = (E₀+E₁)/2")
    ax[1].axhline(2.0, color=SERIES[1], lw=1.4, label="exact: 2ω_s/ω_orbit = 2")
    for fn in ("sa4_rest_0.05.json", "sa4_rest_0.02.json", "sa4_rest_0.01.json"):
        r = json.loads((OUT / fn).read_text())
        for x in r["rest"]:
            if x["sigma_over_lB"] == 1.0:
                ax[1].plot(x["b"], x["g_c_sim"], "o", color=SERIES[0], ms=6)
            else:
                ax[1].plot(x["b"], x["g_c_sim"], "s", color=SERIES[2], ms=5, mfc="none")
        for x in r["ratio"]:
            ax[1].errorbar(x["b"], x["g_dyn"], yerr=2 * x["err"], fmt="D", color=SERIES[1], ms=5)
    ax[1].plot([], [], "o", color=SERIES[0], label="measured 2ω_s/(eB/m), σ = ℓ_B")
    ax[1].plot([], [], "s", color=SERIES[2], mfc="none", label="same, σ = ℓ_B/2 and 2ℓ_B (phase slope)")
    ax[1].plot([], [], "D", color=SERIES[1], label="measured 2ω_s/ω_orbit (orbit of a ↓ packet)")
    ax[1].set_xlabel("field  b = eB/m² = B/B_c")
    ax[1].set_ylabel("g")
    ax[1].set_title("(b) g from dynamics")
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7)
    fig.tight_layout()
    save(fig, "k7/sa4_rest_g.png")


def fig_helicity():
    r = json.loads((OUT / "sa4_moving.json").read_text())
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.0))
    b = 0.05
    Tc = 2 * np.pi / b
    curves = [("sa4_mov_b0.05_p0.3_long.npz", "uniform B, σ = ℓ_B, exact propagator", SERIES[0]),
              ("sa4_mov_b0.05_p0.3_long_s2_cheb.npz", "uniform B, σ = 2ℓ_B, exact propagator", SERIES[2]),
              ("sa4_mov_nonuni_cheb.npz", "non-uniform B, exact propagator", SERIES[1]),
              ("sa4_mov_nonuni_split0.2.npz", "non-uniform B, split-step dt ≈ 0.2", SERIES[3]),
              ("sa4_mov_nonuni_split0.05.npz", "non-uniform B, split-step dt ≈ 0.05", SERIES[4])]
    for fn, lab, col in curves:
        d = load(fn)
        dev = np.abs(d["Sdotpi"] - d["Sdotpi"][0])
        ax[0].semilogy(d["t"][1:] / Tc, np.maximum(dev[1:], 1e-17), color=col, lw=1.2, label=lab)
    ax[0].set_xlabel("time  t / T_c")
    ax[0].set_ylabel("|⟨Σ·π⟩(t) − ⟨Σ·π⟩(0)|")
    ax[0].set_title("(a) helicity Σ·π is conserved")
    ax[0].legend(fontsize=7, loc="center right")
    for pre, lab, col in (("nonuni_split", "non-uniform B", SERIES[1]), ("uni_split", "uniform B", SERIES[0])):
        cs = [c for c in r["conservation"] if c["case"].startswith(pre)]
        dt = np.array([c["dt"] for c in cs])
        dv = np.array([c["Sdotpi_maxdev"] for c in cs])
        ax[1].loglog(dt, dv, "o-", color=col, label=f"split-step, {lab}")
    ax[1].loglog(dt, dv[0] * (dt / dt[0]) ** 2, "k:", lw=0.9, label="∝ dt²")
    ax[1].set_xlabel("time step dt  (ħ/mc²)")
    ax[1].set_ylabel("max |Δ⟨Σ·π⟩| over 2 T_c")
    ax[1].set_title("(b) split-step error: ∝ dt⁴ (uniform), ∝ dt² (non-uniform)")
    ax[1].legend(fontsize=7)
    tr = r["nonuniform_traj"]
    rr = np.array(tr["r"])
    ax[2].plot(rr[:, 0], rr[:, 1], color=SERIES[1], lw=1.2, label="mean position ⟨r⟩(t), 4 T_c (spirals in as the\npacket spreads around its orbit)")
    th = np.linspace(0, 2 * np.pi, 200)
    ax[2].plot(6 * np.cos(th), 6 * np.sin(th), color="k", lw=0.8, ls=":", label="orbit in the uniform field b")
    ax[2].set_aspect("equal")
    ax[2].set_xlabel("x  (ħ/mc)")
    ax[2].set_ylabel("y  (ħ/mc)")
    ax[2].set_title("(c) B_z = b[1 + ½ cos(x/8) exp(−y²/128)]")
    ax[2].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.15))
    fig.tight_layout()
    save(fig, "k7/sa4_helicity.png")


def fig_pauli():
    r = json.loads((OUT / "sa4_pauli_scan.json").read_text())
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    aa = np.linspace(-0.55, 0.25, 50)
    ax[0].plot(aa, aa, color="k", lw=0.9, ls=":", label="BMT: ω_a = a·eB/m")
    for c in r["cases"]:
        if "omega_Theta" not in c:
            continue
        mk = "o" if c["p0"] == 0.3 and "split" not in c["case"] else ("s" if "split" in c["case"] else "^")
        ax[0].plot(c["a"], c["omega_Theta"] / c["b"], mk, color=SERIES[0], mfc="none" if mk != "o" else SERIES[0], ms=7)
        ax[0].plot(c["a"], c["drift_Sigma"] / c["b"], "x", color=SERIES[1], ms=7)
    ax[0].plot([], [], "o", color=SERIES[0], label="slope of Θ (helicity angle), p₀ = 0.3")
    ax[0].plot([], [], "^", color=SERIES[0], mfc="none", label="same, p₀ = 0.1 and 0.5 (γ_orbit = 1.05, 1.15)")
    ax[0].plot([], [], "s", color=SERIES[0], mfc="none", label="same, split-step dt = 0.05")
    ax[0].plot([], [], "x", color=SERIES[1], label="phase slope ⟨Σ⊥⟩ − phase slope ⟨π⟩")
    ax[0].set_xlabel("anomaly a = (g − 2)/2")
    ax[0].set_ylabel("ω_a / (eB/m)")
    ax[0].set_title("(a) spin − momentum precession, b = 0.05")
    ax[0].legend(fontsize=7, loc="upper left")
    for c in r["cases"]:
        if "omega_Theta" not in c or c["a"] == 0:
            continue
        split = "split" in c["case"]
        mk = "s" if split else ("o" if c["p0"] == 0.3 else "^")
        ax[1].semilogy(c["a"] + (0.012 if mk == "^" else 0), max(abs(c["omega_Theta"] / (c["a"] * c["b"]) - 1), 1e-16), mk,
                       color=SERIES[0], mfc="none" if mk != "o" else SERIES[0], ms=7)
        if not split:
            ax[1].semilogy(c["a"], abs(c["drift_Sigma"] / (c["a"] * c["b"]) - 1), "x", color=SERIES[1])
    ax[1].plot([], [], "o", color=SERIES[0], label="Θ slope, exact propagator (p₀ = 0.3)")
    ax[1].plot([], [], "^", color=SERIES[0], mfc="none", label="Θ slope, p₀ = 0.1 and 0.5 (shifted right)")
    ax[1].plot([], [], "s", color=SERIES[0], mfc="none", label="Θ slope, split-step dt = 0.05: spurious a = dt²/12")
    ax[1].plot([], [], "x", color=SERIES[1], label="averaged-vector drift (contains the O(b) Zeeman term)")
    ax[1].set_xlabel("anomaly a")
    ax[1].set_ylabel("|ω_a,measured / (a eB/m) − 1|")
    ax[1].set_title("(b) relative deviation from BMT")
    ax[1].legend(fontsize=7, loc="center left")
    fig.tight_layout()
    save(fig, "k7/sa4_pauli.png")


if __name__ == "__main__":
    style()
    (OUT.parent.parent / "figures" / "k7").mkdir(exist_ok=True)
    import sys
    which = sys.argv[1:] or ["ticks", "rest", "helicity", "pauli"]
    for w in which:
        {"ticks": fig_ticks, "rest": fig_rest, "helicity": fig_helicity, "pauli": fig_pauli}[w]()
