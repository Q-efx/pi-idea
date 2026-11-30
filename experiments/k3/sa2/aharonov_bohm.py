"""K3.sa2 / H3.3 -- Aharonov-Bohm: relative phase pi at half a flux quantum.
Units hbar = e = 1, so the flux quantum Phi0 = h/e = 2 pi and the AB phase of a closed loop
is  (e/hbar) * loop integral of A  =  2 pi Phi/Phi0 (a TOPOLOGICAL phase: only the winding
number of the loop around the flux matters, not its shape).

(a) Two-path interferometer around a thin solenoid.  Arm 1 passes above the tube, arm 2 below;
    arm 2 is the reference arm.  The line integrals of A are done numerically along explicit
    (deliberately ugly) paths on which B = 0.  Intensity at the output: cos^2(pi Phi/Phi0).
(b) Tight-binding ring of N sites with Peierls phases: spectrum vs Phi; ground state lifted and
    doubly degenerate at Phi0/2.  Time reversal: H real in some gauge iff the Wilson loop
    exp(i 2 pi Phi/Phi0) is real iff Phi = 0 or Phi0/2 (mod Phi0).
(c) Extra: ring with two leads (Fisher-Lee transmission).  Symmetric leads -> T = 0 at Phi0/2
    for ALL energies (multiple windings included), asymmetric leads -> not.

Run from the project root:  .venv/bin/python experiments/k3/sa2/aharonov_bohm.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / (Path(__file__).stem + "_out.txt")
_lines = []
PHI0 = 2 * np.pi


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _lines.append(s)


# ------------------------------------------------------------------ (a) line integrals
A_TUBE = 0.1  # solenoid radius


def A_field(x, y, Phi):
    """vector potential of a solenoid of radius A_TUBE carrying flux Phi (symmetric gauge)."""
    r2 = x * x + y * y
    inside = r2 < A_TUBE ** 2
    pref = np.where(inside, Phi / (2 * np.pi * A_TUBE ** 2), Phi / (2 * np.pi * np.maximum(r2, 1e-300)))
    return -pref * y, pref * x


def B_field(x, y, Phi):
    return np.where(x * x + y * y < A_TUBE ** 2, Phi / (np.pi * A_TUBE ** 2), 0.0)


def line_phase(path, Phi):
    """(e/hbar) int A.dl along a polyline path (array (M,2)), midpoint rule."""
    mid = 0.5 * (path[1:] + path[:-1])
    d = np.diff(path, axis=0)
    Ax, Ay = A_field(mid[:, 0], mid[:, 1], Phi)
    return float(np.sum(Ax * d[:, 0] + Ay * d[:, 1]))


def paths(M=200001):
    s = np.linspace(0, 1, M)
    out = {}
    # upper: semicircle radius 2 from (-2,0) to (2,0)
    th = np.pi * (1 - s)
    out["upper semicircle"] = np.c_[2 * np.cos(th), 2 * np.sin(th)]
    # upper wiggly: x from -2 to 2, y = sqrt(4-x^2)*(0.6+0.35 sin(9x)) (+ small offset)
    x = -2 + 4 * s
    out["upper wiggly"] = np.c_[x, np.sqrt(np.clip(4 - x * x, 0, None)) * (0.6 + 0.35 * np.sin(9 * x))]
    # lower: rectangle (-2,0)->(-2,-1)->(2,-1)->(2,0)
    seg = lambda a, b, n: np.c_[np.linspace(a[0], b[0], n), np.linspace(a[1], b[1], n)]  # noqa: E731
    n3 = M // 3
    out["lower rectangle"] = np.vstack([seg((-2, 0), (-2, -1), n3), seg((-2, -1), (2, -1), n3)[1:],
                                       seg((2, -1), (2, 0), n3)[1:]])
    # lower ellipse-ish deep loop
    th = np.pi * (1 + s)
    out["lower ellipse"] = np.c_[2 * np.cos(th), 3 * np.sin(th)]
    return out


# ------------------------------------------------------------------ (b) ring
def ring_H(N, Phi, t=1.0):
    th = 2 * np.pi * Phi / (N * PHI0)
    H = np.zeros((N, N), complex)
    for j in range(N):
        H[(j + 1) % N, j] = -t * np.exp(1j * th)
        H[j, (j + 1) % N] = -t * np.exp(-1j * th)
    return H


def transmission(N, j_out, Phi, E, tc=1.0, t=1.0):
    """Fisher-Lee transmission through a ring with leads (semi-infinite chains, hopping t) at sites 0, j_out."""
    H = ring_H(N, Phi, t)
    g_s = (E - 1j * np.sqrt(4 * t * t - E * E)) / (2 * t * t)  # retarded surface GF, |E| < 2t
    Sig = tc * tc * g_s
    Gam = -2 * Sig.imag
    M = E * np.eye(N) - H
    M[0, 0] -= Sig
    M[j_out, j_out] -= Sig
    G = np.linalg.inv(M)
    return float(Gam * Gam * abs(G[0, j_out]) ** 2)


def main():
    log("=" * 78)
    log("K3.sa2 / H3.3: Aharonov-Bohm (hbar = e = 1, Phi0 = 2pi)")
    log("=" * 78)

    # ---------------------------------------------------------------- (a)
    log("\n[a] Two-path interferometer around a solenoid (radius 0.1) at the origin.  Source (-2,0), detector (2,0).")
    log("    reference arm = the lower path.  AB phase of an arm = int A.dl (numerical, 2e5 segments).")
    P = paths()
    for name, pth in P.items():
        r = np.hypot(pth[:, 0], pth[:, 1])
        log(f"    path '{name}': min distance to tube axis = {r.min():.3f}, max |B| on path = "
            f"{np.max(np.abs(B_field(pth[:, 0], pth[:, 1], 1.0))):.1f}")
    Phi = 0.37 * PHI0
    log(f"    test flux Phi = 0.37 Phi0 -> expected loop phase 2pi*0.37 = {2 * np.pi * 0.37:.8f}")
    pairs = [("upper semicircle", "lower rectangle"), ("upper wiggly", "lower rectangle"),
             ("upper semicircle", "lower ellipse"), ("upper wiggly", "lower ellipse"),
             ("upper semicircle", "upper wiggly"), ("lower rectangle", "lower ellipse")]
    for a, b in pairs:
        pa, pb = line_phase(P[a], Phi), line_phase(P[b], Phi)
        log(f"      arm '{a}' ({pa:+.6f}) minus arm '{b}' ({pb:+.6f}) = {pa - pb:+.8f}")
    log("    -> any upper-vs-lower pair gives -2pi Phi/Phi0 (sign: upper arm out, lower arm back = clockwise loop;")
    log("       |relative phase| = 2pi Phi/Phi0, shape-independent; the arms differ, the loop")
    log("       phase does not); two arms on the SAME side give 0.  B = 0 on every arm: the phase is from A.")
    fl = np.linspace(0, 2, 81)
    Iab = []
    for f in fl:
        d = line_phase(P["upper wiggly"], f * PHI0) - line_phase(P["lower rectangle"], f * PHI0)
        Iab.append(abs(0.5 * (np.exp(1j * d) + 1)) ** 2)
    Iab = np.array(Iab)
    log(f"    intensity |(e^(i phase_1) + e^(i phase_2))/2|^2 vs cos^2(pi Phi/Phi0): max dev = "
        f"{np.max(np.abs(Iab - np.cos(np.pi * fl) ** 2)):.1e};  I(Phi0/2) = {Iab[20]:.2e}, I(Phi0) = {Iab[40]:.6f}")

    # ---------------------------------------------------------------- (b)
    log("\n[b] Tight-binding ring, N sites, hopping t = 1, Peierls phase 2pi Phi/(N Phi0) per bond")
    for N in (4, 8, 16):
        E0 = np.linalg.eigvalsh(ring_H(N, 0.0))
        Eh = np.linalg.eigvalsh(ring_H(N, 0.5 * PHI0))
        lift = Eh[0] - E0[0]
        log(f"    N={N:2d}: E0(0) = {E0[0]:+.10f} (gap to next {E0[1] - E0[0]:.4f}),  E0(Phi0/2) = {Eh[0]:+.10f}, "
            f"E1(Phi0/2) - E0(Phi0/2) = {Eh[1] - Eh[0]:.1e};  lift = {lift:.10f}, 2(1-cos(pi/N)) = {2 * (1 - np.cos(np.pi / N)):.10f}")
    N = 8
    fs = np.linspace(-1, 1, 401)
    spec = np.array([np.linalg.eigvalsh(ring_H(N, f * PHI0)) for f in fs])
    log(f"    N=8: period in Phi: max|E(Phi+Phi0) - E(Phi)| = {np.max(np.abs(spec[200:] - spec[:201])):.1e}")
    cur = -np.gradient(spec[:, 0], fs * PHI0)
    log(f"    N=8 ground-state persistent current I = -dE0/dPhi just below/above Phi0/2: "
        f"{cur[298]:+.5f} / {cur[302]:+.5f} (jumps sign: level crossing)")
    log("    time reversal: H(Phi)* = H(-Phi).  Gauge-invariant Wilson loop W = prod of hopping phases = e^(i 2pi Phi/Phi0).")
    for f in (0.0, 0.25, 0.5, 0.75, 1.0):
        H = ring_H(N, f * PHI0)
        W = np.prod([H[(j + 1) % N, j] / -1.0 for j in range(N)])
        # gauge: put all flux on the last bond
        U = np.diag(np.exp(-1j * 2 * np.pi * f * np.arange(N) / N))
        Hg = U @ H @ U.conj().T
        log(f"      Phi = {f:.2f} Phi0: W = {W.real:+.6f}{W.imag:+.6f}i   gauge with flux on one bond -> "
            f"max|Im H| = {np.max(np.abs(Hg.imag)):.2e}, that bond = {Hg[0, N - 1].real:+.4f}{Hg[0, N - 1].imag:+.4f}i")
    log("    -> a real (time-reversal-symmetric) hopping matrix has W = +1 or -1: flux 0 or Phi0/2 only.")
    log("       Phi0/2 is the one nonzero flux (mod Phi0) compatible with time reversal; it is a sign (-1) on one bond.")

    # ---------------------------------------------------------------- (c)
    log("\n[c] Ring with two leads (Fisher-Lee).  Ring N = 10, lead coupling tc = 1, energies in the band.")
    Es = np.linspace(-1.95, 1.95, 79)
    for j_out, lab in ((5, "symmetric (leads at sites 0 and 5)"), (3, "asymmetric (leads at sites 0 and 3)")):
        Th = [transmission(10, j_out, 0.5 * PHI0, E) for E in Es]
        T0 = [transmission(10, j_out, 0.0, E) for E in Es]
        log(f"    {lab}: max_E T(Phi0/2) = {max(Th):.2e};  mean_E T(0) = {np.mean(T0):.3f}")
    fsT = np.linspace(0, 2, 201)
    T_sym = {E: np.array([transmission(10, 5, f * PHI0, E) for f in fsT]) for E in (-1.0, 0.3, 1.2)}
    log("    -> symmetric ring: T(Phi0/2) = 0 at every energy (exact, all multiple windings included).")
    log("       Proof sketch: mirror symmetry gives G_0L(Phi) = G_0L(-Phi); shifting Phi by Phi0 is a gauge")
    log("       transformation with phase e^(i 2pi L/N) = -1 at the far lead site, so G_0L(Phi + Phi0) = -G_0L(Phi);")
    log("       at Phi0/2 both together give G_0L = -G_0L = 0.")
    log("       Unlike the ideal two-path cos^2, the multiply-reflected ring has T(Phi) ≠ cos^2 in general")
    log("       (higher harmonics), but the zero at Phi0/2 survives.")

    # ---------------------------------------------------------------- figure
    style()
    (HERE.parents[2] / "figures" / "k3" / "sa2").mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.9))
    ax = axs[0]
    fd = np.linspace(0, 2, 400)
    ax.plot(fd, np.cos(np.pi * fd) ** 2, color=SERIES[0], label="two-path: cos²(πΦ/Φ₀)")
    ax.plot(fl[::2], Iab[::2], "o", ms=3.5, color=SERIES[0], mfc="white", label="two-path, numerical ∫A·dl")
    for k, (E, Tv) in enumerate(T_sym.items()):
        ax.plot(fsT, Tv, color=SERIES[k + 1], lw=1.2, label=f"ring with leads, E = {E:+.1f}t")
    for xv in (0.5, 1.5):
        ax.axvline(xv, color=INK2, lw=0.8, ls=":")
    ax.annotate("Φ₀/2: relative\nphase π → dark", xy=(0.5, 0.0), xytext=(1.0, 0.3), ha="center",
                fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.set_xlabel("flux Φ / Φ₀")
    ax.set_ylabel("transmitted intensity")
    ax.set_title("Aharonov–Bohm: dark at half a flux quantum")
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    ax = axs[1]
    for k in range(N):
        ax.plot(fs, spec[:, k], color=SERIES[0] if k > 0 else SERIES[1], lw=1.0 if k > 0 else 2.0,
                label=None if k > 1 else ("ground state" if k == 0 else "excited states"))
    for xv in (-0.5, 0.5):
        ax.axvline(xv, color=INK2, lw=0.8, ls=":")
    ax.plot([-0.5, 0.5], [spec[100, 0], spec[300, 0]], "o", ms=6, color=SERIES[1], mfc="white",
            label=f"Φ₀/2: lifted by 2t(1−cos π/N) = {2 * (1 - np.cos(np.pi / N)):.3f}t, 2-fold")
    ax.set_xlabel("flux Φ / Φ₀")
    ax.set_ylabel("energy / t")
    ax.set_title(f"Ring of N = {N} sites: spectrum vs flux")
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.subplots_adjust(wspace=0.25)
    save(fig, "k3/sa2/h3_aharonov_bohm.png")

    OUT.write_text("\n".join(_lines) + "\n")
    print(f"  text -> {OUT}")


if __name__ == "__main__":
    main()
