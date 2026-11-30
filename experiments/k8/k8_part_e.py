"""K8 lead, Part E: E1 (K6 claims 13 and 15: proof check and comparison with the isoholonomic bound) and
E2 (H2 vs D2: the measured zero-point-energy difference). Writes experiments/k8/k8_part_e_output.txt and
figures/k8/k8_part_e.png. Run from the project root: .venv/bin/python experiments/k8/k8_part_e.py (~10 s).

E1. A state that returns exactly after T has occupied energies E_n = E_0 + hbar*omega*k_n, k_n integers,
omega = 2 pi / T. With p_n its weights and a(phi) = sum p_n e^{i k_n phi}, F(t) = |a(omega t)|^2.
  claim 15 (K6, conjectured there):  1/T <= 2 sigma_E / (h sqrt(1 - F_min))  <=>  F_min >= 1 - 4 Var(k)
  proof:  |a|^2 = 1 - 2 sum_{m,n} p_m p_n sin^2((k_m - k_n) phi / 2) >= 1 - 2 sum p_m p_n (k_m - k_n)^2 = 1 - 4 Var(k),
          because sin^2(d phi/2) <= 1 <= d^2 for every nonzero integer d. Equality needs |d| = 1 for every occupied
          pair and sin^2 = 1, i.e. exactly two adjacent levels (any weights), at phi = pi.
  claim 13 (K6, proved there):  1/T <= 2 <E - E_0> / (h (1 - sqrt F_min))  <=>  sqrt F_min >= 1 - 2 <k>
  same idea:  |a| >= Re a = sum p_n cos(k_n phi) >= sum p_n (1 - 2 k_n) = 1 - 2<k>, since cos x >= -1 >= 1 - 2k
          for k >= 1 (and = 1 for k = 0). Equality: two adjacent levels with p_0 >= 1/2.
  The isoholonomic Mandelstam-Tamm bound for cyclic evolutions (Soennerborn, arXiv:2506.10215, Eq. 6, read in
  the HTML full text; attributed there to an earlier paper): T >= hbar sqrt(theta (2 pi - theta)) / sigma_E with
  theta the Aharonov-Anandan phase in [0, 2 pi). For our lattice states theta = 2 pi <k> mod 2 pi.

E2. Constants (cm^-1). H2: omega_e 4401.213, omega_e x_e 121.336, omega_e y_e 0.8129; D2: 3115.50, 61.82, 0.562
(NIST CCCBDB experimental diatomic table, release 22, code 2007Iri:389; D2 also NIST WebBook, Huber & Herzberg
compilation, whose note gives D2's zero-point energy 1546.49 cm^-1 with Y00 = 4.13 included).
Measured D0: H2 (N = 0) 36118.0696646(58), D2 36748.362282(26) cm^-1 (arXiv:1804.11143 and arXiv:2202.00532,
seen at search-snippet level; to verify in full text).
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES  # noqa: E402

OUT = []


def say(s=""):
    print(s)
    OUT.append(s)


# ----------------------------------------------------------------------------- E1
def dmax_of(p, ks, ngrid=8001):
    """max over phi of D(phi) = 1 - |a(phi)|^2, computed without cancellation as
    2 sum_{m<n} p_m p_n ... i.e. sum_{m,n} p_m p_n 2 sin^2((k_m - k_n) phi / 2)."""
    dk = ks[:, None] - ks[None, :]
    pp = p[:, None] * p[None, :]
    D = lambda x: np.sum(pp * 2 * np.sin(dk * x / 2) ** 2)
    phis = np.linspace(0, 2 * np.pi, ngrid)
    vals = np.array([D(x) for x in phis])
    i = int(np.argmax(vals))
    lo, hi = phis[max(i - 1, 0)], phis[min(i + 1, ngrid - 1)]
    g = (np.sqrt(5) - 1) / 2
    for _ in range(80):
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if D(x1) > D(x2):
            hi = x2
        else:
            lo = x1
    return max(D(0.5 * (lo + hi)), vals[i])


def e1():
    rng = np.random.default_rng(8)
    rows = []
    while len(rows) < 6000:
        M = int(rng.integers(2, 7))
        span = int(rng.integers(M, 14))
        ks = np.sort(rng.choice(np.arange(span), size=M, replace=False))
        ks = ks - ks[0]
        if np.gcd.reduce(ks[1:]) != 1:
            continue
        p = rng.dirichlet(np.ones(M) * rng.choice([0.15, 0.5, 1, 4]))
        Dm = dmax_of(p, ks)                         # = 1 - F_min, cancellation-free
        Fm = 1 - Dm
        mean = np.sum(p * ks)
        var = 0.5 * np.sum(p[:, None] * p[None, :] * (ks[:, None] - ks[None, :]) ** 2)
        theta = (2 * np.pi * mean) % (2 * np.pi)
        # all bounds as a fraction of the true period T = 2 pi / omega (hbar = omega = 1, sigma_E = sqrt(var))
        r15 = np.pi * np.sqrt(Dm) / np.sqrt(var) / (2 * np.pi)
        r15weak = 2 * np.arcsin(np.sqrt(Dm)) / np.sqrt(var) / (2 * np.pi)     # arccos sqrt F = arcsin sqrt(1-F)
        r13 = np.pi * (Dm / (1 + np.sqrt(max(1 - Dm, 0)))) / mean / (2 * np.pi)
        riso = np.sqrt(theta * (2 * np.pi - theta)) / np.sqrt(var) / (2 * np.pi)
        rows.append((M, Fm, var, mean, r15, r15weak, r13, riso))
    R = np.array(rows)
    say("E1: 6000 random exactly periodic states (2-6 levels, integer gaps, fundamental omega)")
    say(f"  claim 15 bound / T: max {R[:, 4].max():.15f} (must be <= 1), median {np.median(R[:, 4]):.3f}")
    say(f"  proven weaker MT form 2 arccos(sqrt F_min)/sigma_E: max {R[:, 5].max():.6f}, median {np.median(R[:, 5]):.3f}")
    say(f"  claim 13 (ML side) bound / T: max {R[:, 6].max():.15f}, median {np.median(R[:, 6]):.3f}")
    say(f"  isoholonomic bound / T: max {R[:, 7].max():.15f}, median {np.median(R[:, 7]):.3f}")
    say(f"  claim 15 tighter than the isoholonomic bound in {np.mean(R[:, 4] > R[:, 7] + 1e-12)*100:.1f}% of states, "
        f"looser in {np.mean(R[:, 4] < R[:, 7] - 1e-12)*100:.1f}% -> neither implies the other")
    two = R[R[:, 0] == 2]
    say(f"  two-level states ({len(two)}): claim 15 ratio min {two[:, 4].min():.12f} (tight for every weight); "
        f"isoholonomic ratio min {two[:, 7].min():.12f}")
    return R


# ----------------------------------------------------------------------------- E2
def e2():
    H2 = dict(we=4401.213, wexe=121.336, weye=0.8129)
    D2 = dict(we=3115.50, wexe=61.82, weye=0.562)
    D0_H2, D0_D2 = 36118.0696646, 36748.362282
    Y00_D2 = 4.13
    mH, mD = 1.00782503207, 2.01410177812        # atomic masses (u); reduced mass of A2 = m/2
    Y00_H2 = Y00_D2 * (mD / mH)                  # Dunham Y00 ∝ 1/mu at leading order (estimate, not a measurement)

    def G0(c, y00=0.0):
        return c["we"] / 2 - c["wexe"] / 4 + c["weye"] / 8 + y00

    meas = D0_D2 - D0_H2
    harm = 0.5 * (H2["we"] - D2["we"])
    anh = G0(H2) - G0(D2)
    full = G0(H2, Y00_H2) - G0(D2, Y00_D2)
    cm2eV = 1.239841984e-4
    say("E2: H2 vs D2 — the zero-point energy that the program calls 'the Maslov pi' (½ħω per mode)")
    say(f"  measured D0(D2) - D0(H2) = {meas:.5f} cm^-1 = {meas*cm2eV*1000:.3f} meV (D2 binds more strongly)")
    say(f"  harmonic  ½(ω_e(H2) - ω_e(D2))          = {harm:.3f} cm^-1  ({(harm/meas-1)*100:+.2f} %)")
    say(f"  + anharmonic (-ω_e x_e/4 + ω_e y_e/8)   = {anh:.3f} cm^-1  ({(anh/meas-1)*100:+.2f} %)")
    say(f"  + Dunham Y00 (D2 4.13 from NIST; H2 {Y00_H2:.2f} by 1/μ scaling, an estimate) = {full:.3f} cm^-1  "
        f"({(full/meas-1)*100:+.2f} %)")
    say(f"  check: G0(D2) with Y00 = {G0(D2, Y00_D2):.2f} cm^-1 (NIST WebBook note: 1546.49)")
    say(f"  implied D_e = D0 + G0: H2 {D0_H2 + G0(H2, Y00_H2):.2f}, D2 {D0_D2 + G0(D2, Y00_D2):.2f} cm^-1; the "
        f"{(D0_H2 + G0(H2, Y00_H2)) - (D0_D2 + G0(D2, Y00_D2)):.2f} cm^-1 left is of the size expected from "
        f"isotope-dependent (adiabatic, non-adiabatic) corrections to Born-Oppenheimer (not computed here)")
    say(f"  ZPE as a share of the well depth: H2 {G0(H2, Y00_H2)/(D0_H2+G0(H2, Y00_H2))*100:.2f} %, "
        f"D2 {G0(D2, Y00_D2)/(D0_D2+G0(D2, Y00_D2))*100:.2f} %")
    return dict(meas=meas, harm=harm, anh=anh, full=full)


def figure(R, E2):
    import matplotlib.pyplot as plt
    style()
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.8))
    a = ax[0]
    sel = R[:, 0] > 2
    a.scatter(R[sel, 1], R[sel, 4], s=5, color=SERIES[0], alpha=0.5, label="claim 15 bound / period (3–6 levels)")
    a.scatter(R[sel, 1], R[sel, 7], s=5, color=SERIES[1], alpha=0.35,
              label="isoholonomic bound / period (Sönnerborn 2025)")
    two = R[:, 0] == 2
    a.scatter(R[two, 1], R[two, 4], s=9, color=INKC, label="two-level states: claim 15 = 1 exactly")
    a.axhline(1, color="#666666", lw=1, ls="--")
    a.set_xlabel("lowest overlap with the start during one return tick, F_min")
    a.set_ylabel("lower bound on the return time / true return time")
    a.set_title("E1: return-tick speed limits (no point may exceed 1)")
    a.set_ylim(0, 1.08)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1, markerscale=3, frameon=False)
    b = ax[1]
    labels = ["measured  D₀(D₂) − D₀(H₂)", "harmonic  ½(ω_e,H₂ − ω_e,D₂)", "+ anharmonic terms (ω_e x_e, ω_e y_e)",
              "+ Dunham Y₀₀ (H₂ value estimated)"]
    vals = [E2["meas"], E2["harm"], E2["anh"], E2["full"]]
    ys = np.arange(4)[::-1]
    b.axvline(E2["meas"], color="#191919", lw=1, ls="--")
    b.scatter(vals[1:], ys[1:], s=60, color=SERIES[0], zorder=3, label="zero-point-energy difference ½ħΔω, …")
    b.scatter(vals[:1], ys[:1], s=60, color="#191919", zorder=3, label="measured (2018 / 2022 spectroscopy)")
    for v, y in zip(vals, ys):
        b.text(v + 0.6, y + 0.18, f"{v:.1f} cm⁻¹ ({(v/E2['meas']-1)*100:+.2f} %)", fontsize=8)
    b.set_yticks(ys, labels, fontsize=8)
    b.set_xlim(620, 652)
    b.set_ylim(-0.6, 3.7)
    b.set_xlabel("cm⁻¹   (630 cm⁻¹ = 78 meV)")
    b.set_title("E2: D₂ binds more strongly by its smaller zero-point energy")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False)
    fig.tight_layout()
    save(fig, "k8/k8_part_e.png")


INKC = "#191919"

if __name__ == "__main__":
    R = e1()
    say()
    E2 = e2()
    figure(R, E2)
    (ROOT / "experiments" / "k8" / "k8_part_e_output.txt").write_text("\n".join(OUT) + "\n")
