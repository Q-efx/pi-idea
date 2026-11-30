"""K8.sa1 / A1 main scan: g of a spinor ring vs radius and width, with and without a pi holonomy.

Models (hbar = c = m = 1, q = +1, lengths in lambda_bar_C = hbar/(m c)):
  * spinor ring        2D Dirac on an annulus R - w/2 < r < R + w/2, infinite-mass walls (sa1_ringcore)
  * + pi holonomy      the same with an Aharonov-Bohm flux Phi_0/2 through the hole (alpha = 1/2)
  * spinless pi ring   Klein-Gordon on the same annulus (Dirichlet walls) with Phi_0/2 (= K5/E5's pi ring)
  * 1D Dirac ring      intrinsic zero-width ring, H = sigma_1 J/R + m sigma_3 (tangent frame)
Observables: ground state (lowest positive energy over all partial waves), J_kin, E, mu = 1/2 int r x j,
<sigma_z>, g_E = 2 E mu/(q J_kin), g_rest = 2 m mu/(q J_kin). With Phi_0/2 the ground state has
J_kin = 0 (g undefined), so g is reported for the lowest J_kin = 1 state.

Writes experiments/k8/sa1_ring_g_data.csv and figures/k8/sa1_ring_g.png.
Run from the project root:  .venv/bin/python experiments/k8/sa1_scan.py
"""
import csv
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
from sa1_ringcore import (Q, annulus_ground, annulus_level, dirac_1d_ring, kg_annulus_k,  # noqa: E402
                          strip_mode)
from common import INK2, SERIES, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

m = 1.0
FIELDS = ["scan", "R", "w", "alpha", "state", "J_kin", "J_can", "E", "mu_over_muB", "sigma_z",
          "g_E", "g_rest", "thin_theory_g_E"]


def spinor_rows(scan, R, w):
    r1, r2 = R - w / 2, R + w / 2
    _, _, s = strip_mode(m, w)
    rows = []
    lev0 = annulus_ground(m, r1, r2, 0.0, jmax=4)
    levh = annulus_ground(m, r1, r2, 0.5, jmax=4)
    g0 = lev0[0]
    gh = levh[0]
    sh1 = [L for L in levh if L["J_kin"] == 1.0][0]
    for name, st, alpha, thin in [("spinor ground (no holonomy)", g0, 0.0, 1 + s / g0["J_kin"]),
                                  ("spinor ground (Phi0/2)", gh, 0.5, np.nan),
                                  ("spinor J_kin=1 (Phi0/2)", sh1, 0.5, 1 + s)]:
        rows.append(dict(scan=scan, R=R, w=w, alpha=alpha, state=name, J_kin=st["J_kin"],
                         J_can=st["J_can"], E=st["E"], mu_over_muB=st["mu_over_muB"],
                         sigma_z=st["sz"], g_E=st["g_E"], g_rest=st["g_rest"], thin_theory_g_E=thin))
    # spinless pi ring (KG, Dirichlet, Phi0/2): J_kin = +-1/2, g_E = 1 identically, g_rest = m/E
    k = kg_annulus_k(m, r1, r2, 0.5)
    E = np.hypot(k, m)
    rows.append(dict(scan=scan, R=R, w=w, alpha=0.5, state="spinless KG pi ring (Phi0/2)", J_kin=0.5,
                     J_can=1.0, E=E, mu_over_muB=2 * m * Q * 0.5 / (2 * E), sigma_z=np.nan, g_E=1.0,
                     g_rest=m / E, thin_theory_g_E=1.0))
    # intrinsic 1D Dirac ring of radius R (mass m), J = 1/2
    E1, mu1 = dirac_1d_ring(m, R, 0.5)
    rows.append(dict(scan=scan, R=R, w=0.0, alpha=0.0, state="intrinsic 1D Dirac ring", J_kin=0.5,
                     J_can=0.5, E=E1, mu_over_muB=2 * m * mu1, sigma_z=np.nan,
                     g_E=2 * E1 * mu1 / (Q * 0.5), g_rest=2 * m * mu1 / (Q * 0.5), thin_theory_g_E=1.0))
    return rows, lev0, levh


def main():
    t0 = time.time()
    style()
    rows = []
    order_notes = []
    # scan 1: fixed shape w = 0.4 R, R from 0.1 to 200 lambda_bar_C
    Rs = np.logspace(-1, np.log10(200), 34)
    for R in Rs:
        rr, lev0, levh = spinor_rows("shape w=0.4R", R, 0.4 * R)
        rows += rr
        order_notes.append((R, lev0[0]["J_kin"], lev0[1]["J_kin"], lev0[1]["E"] - lev0[0]["E"],
                            levh[0]["J_kin"], levh[1]["J_kin"], levh[1]["E"] - levh[0]["E"]))
    # scan 2: fat ring w = 1.6 R (hole radius 0.2 R)
    for R in np.logspace(-1, np.log10(200), 18):
        rr, lev0, levh = spinor_rows("shape w=1.6R", R, 1.6 * R)
        rows += rr
        order_notes.append((R, lev0[0]["J_kin"], lev0[1]["J_kin"], lev0[1]["E"] - lev0[0]["E"],
                            levh[0]["J_kin"], levh[1]["J_kin"], levh[1]["E"] - levh[0]["E"]))
    # scan 3: width at fixed R = 20 and R = 1
    for Rfix in (20.0, 1.0):
        for w in np.logspace(-2.5, np.log10(1.5 * Rfix), 26):
            rr, *_ = spinor_rows(f"width R={Rfix:g}", Rfix, w)
            rows += rr

    out_csv = HERE / "sa1_ring_g_data.csv"
    with out_csv.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=FIELDS)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})
    print(f"  data -> {out_csv} ({len(rows)} rows)")

    # ------------------------------------------------------------------ printed summary
    def pick(scan, state, R=None, w=None):
        sel = [r for r in rows if r["scan"] == scan and r["state"] == state]
        if R is not None:
            sel = [r for r in sel if abs(np.log(r["R"] / R)) < 0.03]
        if w is not None:
            sel = [r for r in sel if abs(np.log(r["w"] / w)) < 0.12]
        return sel
    print("=" * 100)
    print("A1 summary: shape w = 0.4 R (ground states; Phi0/2 ground has J_kin = 0)")
    print("=" * 100)
    hdr = f"{'R':>8s} | {'J':>4s} {'E':>9s} {'mu/muB':>8s} {'<sz>':>7s} {'g_E':>8s} {'g_rest':>8s} |" \
          f" {'Phi0/2: J':>9s} {'mu/muB':>8s} | {'J=1: g_E':>9s} {'g_rest':>8s} | {'KG: g_rest':>10s}"
    print(hdr)
    sh = "shape w=0.4R"
    for R in Rs[::3]:
        a = [r for r in rows if r["scan"] == sh and r["R"] == R]
        d = {r["state"]: r for r in a}
        s0 = d["spinor ground (no holonomy)"]
        sg = d["spinor ground (Phi0/2)"]
        s1 = d["spinor J_kin=1 (Phi0/2)"]
        kg = d["spinless KG pi ring (Phi0/2)"]
        print(f"{R:8.3f} | {s0['J_kin']:+4.1f} {s0['E']:9.4f} {s0['mu_over_muB']:8.5f} {s0['sigma_z']:7.4f}"
              f" {s0['g_E']:8.5f} {s0['g_rest']:8.5f} | {sg['J_kin']:+9.1f} {sg['mu_over_muB']:8.5f} |"
              f" {s1['g_E']:9.5f} {s1['g_rest']:8.5f} | {kg['g_rest']:10.5f}")
    print("\n  level ordering (R, no-flux ground J, next J, gap | Phi0/2 ground J, next J, gap):")
    bad = 0
    for R, j0, j1, d0, h0, h1, dh in order_notes:
        if j0 != 0.5 or h0 != 0.0:
            bad += 1
    for note in order_notes[::6]:
        print(f"    R={note[0]:8.3f}: {note[1]:+.1f} then {note[2]:+.1f} (gap {note[3]:.2e}) |"
              f" {note[4]:+.1f} then {note[5]:+.1f} (gap {note[6]:.2e})")
    print(f"  configurations where the ground state is NOT (J=+1/2 | J_kin=0): {bad} of {len(order_notes)}")
    print("\n  width scans (thin-ring theory g_E = 1 + <sz>_strip/(2J)):")
    for Rfix in (20.0, 1.0):
        sc = f"width R={Rfix:g}"
        a = [r for r in rows if r["scan"] == sc and r["state"] == "spinor ground (no holonomy)"]
        b = [r for r in rows if r["scan"] == sc and r["state"] == "spinor J_kin=1 (Phi0/2)"]
        for ra, rb in list(zip(a, b))[::5]:
            print(f"    R={Rfix:5.1f} w={ra['w']:8.4f}: J=1/2 g_E={ra['g_E']:.5f} (thin {ra['thin_theory_g_E']:.5f}),"
                  f" g_rest={ra['g_rest']:.5f} | Phi0/2 J=1 g_E={rb['g_E']:.5f} (thin {rb['thin_theory_g_E']:.5f})")
    print(f"\n  limits: 1 + 2/pi = {1+2/np.pi:.5f}, 1 + 1/pi = {1+1/np.pi:.5f}")

    # ------------------------------------------------------------------ figure
    fig, axs = plt.subplots(2, 2, figsize=(12.0, 8.6))
    (ax1, ax2), (ax3, ax4) = axs

    def series(scan, state, key):
        a = [r for r in rows if r["scan"] == scan and r["state"] == state]
        x = np.array([r["R"] if scan.startswith("shape") else r["w"] for r in a])
        return x, np.array([r[key] for r in a])
    sf = "shape w=1.6R"
    for ax, key, title in [(ax1, "g_E", "(a) g_E = 2(E/c²)μ/(eJ)   [ring of width w = 0.4 R]"),
                           (ax2, "g_rest", "(b) g_rest = 2mμ/(eJ)   [ring of width w = 0.4 R]")]:
        x, y = series(sh, "spinor ground (no holonomy)", key)
        ax.plot(x, y, color=SERIES[0], label="spinor ring, no extra holonomy (ground state, J = ½)")
        x, y = series(sf, "spinor ground (no holonomy)", key)
        ax.plot(x, y, color=SERIES[0], ls=":", lw=1.3, label="same, fat ring w = 1.6 R")
        x, y = series(sh, "spinor J_kin=1 (Phi0/2)", key)
        ax.plot(x, y, color=SERIES[1],
                label="spinor ring + π holonomy (Φ₀/2): lowest J_kin = 1 state\n(its ground state has J_kin = 0: g undefined)")
        x, y = series(sh, "spinless KG pi ring (Phi0/2)", key)
        ax.plot(x, y, color=SERIES[2], label="spinless π ring (Klein–Gordon + Φ₀/2, J = ½) = K5/E5 ring")
        x, y = series(sh, "intrinsic 1D Dirac ring", key)
        ax.plot(x, y, color=SERIES[4], ls="--", lw=1.2, label="intrinsic 1D Dirac ring (zero width, J = ½)")
        ax.axhline(2.0, color=INK2, lw=0.9, ls="--")
        ax.annotate("free Dirac electron g = 2", (0.11 if key == "g_E" else 190, 2.0), xytext=(0, 3),
                    textcoords="offset points", fontsize=7, color=INK2, ha="left" if key == "g_E" else "right")
        ax.axhline(1.0, color=INK2, lw=0.6)
        ax.annotate("K5 π ring g = 1", (0.11, 1.0), xytext=(0, 3), textcoords="offset points", fontsize=7,
                    color=INK2)
        if key == "g_E":
            for val, lab in [(1 + 2 / np.pi, "thin limit 1 + 2/π"), (1 + 1 / np.pi, "thin limit 1 + 1/π")]:
                ax.axhline(val, color="#999999", lw=0.7, ls=":")
                ax.annotate(lab, (120, val), xytext=(0, 3), textcoords="offset points", fontsize=7,
                            color="#888888", ha="right")
            ax.set_ylim(0.85, 2.12)
        else:
            ax.set_ylim(-0.05, 3.3)
        ax.axvline(0.5, color="#bbbbbb", lw=0.7)
        ax.annotate("R = ħ/(2mc)\n(E5 π-ring radius)", (0.5, 1.55 if key == "g_rest" else 0.9),
                    xytext=(3, 0), textcoords="offset points", fontsize=6.5, color="#888888")
        ax.set_xscale("log")
        ax.set_xlabel("ring radius R / λ̄_C   (λ̄_C = ħ/mc)")
        ax.set_ylabel(key.replace("_", " ").replace("g E", "g_E").replace("g rest", "g_rest"))
        ax.set_title(title, fontsize=10)
        ax.legend(loc="lower right" if key == "g_E" else "upper left", fontsize=6.6)

    # (c) width scan at R = 20 with thin-ring theory
    for Rfix, ls in ((20.0, "-"), (1.0, "--")):
        sc = f"width R={Rfix:g}"
        x, y = series(sc, "spinor ground (no holonomy)", "g_E")
        ax3.plot(x, y, "o", color=SERIES[0], ms=3.5 if Rfix == 20 else 3, mfc="none" if Rfix == 1 else SERIES[0],
                 label=f"exact, J = ½, R = {Rfix:g} λ̄_C")
        x, y = series(sc, "spinor J_kin=1 (Phi0/2)", "g_E")
        ax3.plot(x, y, "s", color=SERIES[1], ms=3.5 if Rfix == 20 else 3, mfc="none" if Rfix == 1 else SERIES[1],
                 label=f"exact, + Φ₀/2, J_kin = 1, R = {Rfix:g} λ̄_C")
    ww = np.logspace(-2.6, 1.6, 200)
    sv = np.array([strip_mode(m, w)[2] for w in ww])
    ax3.plot(ww, 1 + 2 * sv, color=SERIES[0], lw=1.0, label="thin-ring theory 1 + ⟨σ_z⟩_strip (J = ½)")
    ax3.plot(ww, 1 + sv, color=SERIES[1], lw=1.0, label="thin-ring theory 1 + ⟨σ_z⟩_strip/2 (J = 1)")
    ax3.axhline(2.0, color=INK2, lw=0.9, ls="--")
    ax3.axhline(1.0, color=INK2, lw=0.6)
    ax3.set_xscale("log")
    ax3.set_ylim(0.85, 2.12)
    ax3.set_xlabel("ring width w / λ̄_C")
    ax3.set_ylabel("g_E")
    ax3.set_title("(c) the width sets g, not the radius (exact identity g_E = 1 + ⟨σ_z⟩/2J)", fontsize=10)
    ax3.legend(loc="lower right", fontsize=6.6)

    # (d) magnetic moment of the ground state
    x, y = series(sh, "spinor ground (no holonomy)", "mu_over_muB")
    ax4.plot(x, y, color=SERIES[0], label="spinor ring, ground state J = ½")
    x, y = series(sh, "spinor ground (Phi0/2)", "mu_over_muB")
    ax4.plot(x, y, color=SERIES[1], label="spinor ring + Φ₀/2, ground state J_kin = 0 (μ ≠ 0!)")
    x, y = series(sh, "spinless KG pi ring (Phi0/2)", "mu_over_muB")
    ax4.plot(x, y, color=SERIES[2], label="spinless π ring (KG + Φ₀/2), J = ½")
    for val, lab in [(1.0, "Pauli: μ_B (L = 0, S = ½)"), (0.5, "Pauli: μ_B/2 (L = −½, S = ½)")]:
        ax4.axhline(val, color="#999999", lw=0.7, ls=":")
        ax4.annotate(lab, (0.11, val), xytext=(0, 3), textcoords="offset points", fontsize=7, color="#888888")
    ax4.set_xscale("log")
    ax4.set_yscale("log")
    ax4.set_xlabel("ring radius R / λ̄_C   (w = 0.4 R)")
    ax4.set_ylabel("μ / μ_B")
    ax4.set_title("(d) magnetic moment of the ground state", fontsize=10)
    ax4.legend(loc="lower right", fontsize=6.6)
    fig.suptitle("Spinor ring: g_E = 1 + ⟨σ_z⟩/2J, so 1 < g_E ≤ 2 for J = ½ (= 2 only when non-relativistic); an extra π holonomy makes J_kin an integer",
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k8/sa1_ring_g.png")
    print(f"  runtime {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
