"""K3.sa2 / H3.4 -- conical intersection: the sign flip of a real eigenvector, and why
time-reversal symmetry quantises the Berry phase to 0 or pi.

Model (dimensionless):  H(x, y) = x sigma_z + y sigma_x  (+ Delta sigma_y to break time reversal)
Degeneracy at x = y = 0 (for Delta = 0).  We follow the LOWER eigenvector around closed loops in
the (x, y) plane.

Phase type: geometric (Berry) phase of an adiabatic loop.  It is measurable as a relative phase
when the same wavepacket goes around the intersection on two sides (the two halves of the loop
are the two arms; the loop product is the relative phase), cf. the molecular Aharonov-Bohm effect.
Discrete gauge-invariant Berry phase gamma = -arg prod <u_k|u_{k+1}>, u_N = u_0, eigenvectors from
numpy.linalg.eigh (random gauge).

Run from the project root:  .venv/bin/python experiments/k3/sa2/conical_intersection.py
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
rng = np.random.default_rng(11)
SX = np.array([[0, 1], [1, 0]], complex)
SY = np.array([[0, -1j], [1j, 0]], complex)
SZ = np.array([[1, 0], [0, -1]], complex)


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _lines.append(s)


def wrap(x):
    return np.pi - (np.pi - np.asarray(x)) % (2 * np.pi)


def H(x, y, D=0.0):
    return x * SZ + y * SX + D * SY


def lower_vec(x, y, D=0.0, random_gauge=True):
    w, V = np.linalg.eigh(H(x, y, D))
    v = V[:, 0]
    if random_gauge:
        v = v * (np.exp(2j * np.pi * rng.uniform()) if D != 0 else rng.choice([-1, 1]))
    return v


def berry_loop(xs, ys, D=0.0):
    """discrete Berry phase of the lower state around the closed polyline (xs, ys) (last point != first)."""
    vecs = [lower_vec(x, y, D) for x, y in zip(xs, ys)]
    prod = 1.0 + 0j
    for k in range(len(vecs)):
        prod *= np.vdot(vecs[k], vecs[(k + 1) % len(vecs)])
    return -np.angle(prod), prod


def circle(xc, yc, r, N, turns=1):
    a = 2 * np.pi * turns * np.arange(N) / N
    return xc + r * np.cos(a), yc + r * np.sin(a)


def winding(xs, ys):
    ang = np.unwrap(np.arctan2(np.r_[ys, ys[0]], np.r_[xs, xs[0]]))
    return int(np.rint((ang[-1] - ang[0]) / (2 * np.pi)))


def main():
    log("=" * 78)
    log("K3.sa2 / H3.4: conical intersection, H = x sigma_z + y sigma_x (+ Delta sigma_y)")
    log("=" * 78)

    # ------------------------------------------------------------------ 1. parallel transport, Delta = 0
    log("\n[1] Parallel transport of the real lower eigenvector around a circle of radius 1 about the degeneracy")
    N = 720
    xs, ys = circle(0, 0, 1, N)
    alpha = 2 * np.pi * np.arange(N + 1) / N
    u = [np.real(lower_vec(xs[0], ys[0], random_gauge=False))]
    for k in range(1, N + 1):
        v = np.real(lower_vec(xs[k % N], ys[k % N]))
        u.append(v if v @ u[-1] > 0 else -v)  # parallel transport for a real vector = keep continuity
    u = np.array(u)
    eta = np.unwrap(np.arctan2(u[:, 1], u[:, 0]))
    eta -= eta[0]
    log(f"    eigenvector angle eta after one loop = {eta[-1]:+.10f} (pi = {np.pi:.10f});  "
        f"max|eta - alpha/2| = {np.max(np.abs(np.abs(eta) - alpha / 2)):.1e}")
    log(f"    <u(start)|u(transported, end)> = {u[0] @ u[-1]:+.12f}   -> sign flip")
    # non-enclosing loop
    xs2, ys2 = circle(2.5, 0, 1, N)
    u2 = [np.real(lower_vec(xs2[0], ys2[0], random_gauge=False))]
    for k in range(1, N + 1):
        v = np.real(lower_vec(xs2[k % N], ys2[k % N]))
        u2.append(v if v @ u2[-1] > 0 else -v)
    u2 = np.array(u2)
    eta2 = np.unwrap(np.arctan2(u2[:, 1], u2[:, 0]))
    eta2 -= eta2[0]
    log(f"    non-enclosing circle (centre (2.5,0), r=1): <u(start)|u(end)> = {u2[0] @ u2[-1]:+.12f}, "
        f"max|eta| along loop = {np.max(np.abs(eta2)):.4f}")

    # ------------------------------------------------------------------ 2. discrete Berry phase, many loops
    log("\n[2] Discrete Berry phase (random real gauge +-1), Delta = 0")
    for lab, (xc, yc, r, turns) in {"circle r=1 around (0,0)": (0, 0, 1, 1),
                                    "circle r=0.01 around (0,0)": (0, 0, 0.01, 1),
                                    "circle r=1 around (0.7,-0.3) (encloses)": (0.7, -0.3, 1, 1),
                                    "circle r=1 around (2.5,0) (not)": (2.5, 0, 1, 1),
                                    "circle r=1 around (0,0), twice": (0, 0, 1, 2)}.items():
        g, prod = berry_loop(*circle(xc, yc, r, 400 * turns, turns))
        log(f"    {lab:<42} gamma = {g:+.12f}   Im(prod) = {prod.imag:+.1e}")
    log("    random star-shaped loops (200): radius r(a) = r0 (1 + 0.5 sum_k c_k cos(k a + p_k)), random centres")
    bad = 0
    counts = {0: 0, 1: 0}
    for _ in range(200):
        a = 2 * np.pi * np.arange(600) / 600
        r0 = rng.uniform(0.3, 2.0)
        cx, cy = rng.uniform(-2, 2, 2)
        rr = r0 * (1 + 0.5 * sum(rng.uniform(-0.4, 0.4) * np.cos(k * a + rng.uniform(0, 6.3)) for k in range(1, 5)))
        lx, ly = cx + rr * np.cos(a), cy + rr * np.sin(a)
        w = winding(lx, ly)
        g, prod = berry_loop(lx, ly)
        expect = np.pi * (w % 2)
        bad += abs(wrap(g - expect)) > 1e-9
        counts[w % 2] += 1
    log(f"    loops enclosing the degeneracy: {counts[1]}, not enclosing: {counts[0]};  "
        f"gamma != pi*(winding mod 2) in {bad} cases")
    log("    -> with a REAL Hamiltonian every overlap is real, the loop product is real, gamma in {0, pi} only,")
    log("       and which one is decided by the parity of the winding around the degeneracy (topological).")

    # ------------------------------------------------------------------ 3. break time reversal
    log("\n[3] Break time reversal: + Delta sigma_y.  Field vector b = (y, Delta, x); loop = circle radius R")
    log("    (counter-clockwise in (x,y), i.e. b turns about +y).  Degeneracy now off the plane at distance Delta.")
    log("    Solid angle of the loop seen from the degeneracy, on the +Delta side: Omega = 2pi(1 - d/sqrt(1+d^2)), d = Delta/R.")
    log("    Prediction for the LOWER state (m = -1/2 along b): gamma = +Omega/2 (== -(4pi - Omega)/2);  upper: -Omega/2.")
    R = 1.0
    ds = np.concatenate([-np.geomspace(5, 1e-3, 14), [0.0], np.geomspace(1e-3, 5, 14)])
    g_low, g_up = [], []
    for d in ds:
        xs, ys = circle(0, 0, R, 2000)
        g, _ = berry_loop(xs, ys, d * R)
        g_low.append(g)
        # upper state
        vecs = [np.linalg.eigh(H(x, y, d * R))[1][:, 1] * np.exp(2j * np.pi * rng.uniform()) for x, y in zip(xs, ys)]
        prod = np.prod([np.vdot(vecs[k], vecs[(k + 1) % len(vecs)]) for k in range(len(vecs))])
        g_up.append(-np.angle(prod))
    g_low, g_up = np.array(g_low), np.array(g_up)
    Om = 2 * np.pi * (1 - ds / np.sqrt(1 + ds ** 2))
    log(f"    max|wrap(gamma_lower - Omega/2)| = {np.max(np.abs(wrap(g_low - Om / 2))):.1e}")
    log(f"    max|wrap(gamma_upper + Omega/2)| = {np.max(np.abs(wrap(g_up + Om / 2))):.1e}")
    log(f"    max|wrap(gamma_lower(d) + gamma_lower(-d))| = {np.max(np.abs(wrap(g_low + g_low[::-1]))):.1e}"
        "   (time reversal d -> -d sends gamma -> -gamma)")
    for d, g in zip(ds, g_low):
        if abs(d) in (0.0,) or abs(abs(d) - 1e-3) < 1e-12 or abs(abs(d) - 5) < 1e-9 or 0.2 < abs(d) < 0.5:
            log(f"      Delta/R = {d:+.4f}: gamma_lower = {g:+.8f}  (Omega/2 = {np.pi * (1 - d / np.sqrt(1 + d * d)):.8f})")
    log("    -> gamma is continuous in Delta/R, -> pi as Delta -> 0, -> 0 (or 2pi == 0) as |Delta| >> R.")
    log("       Time reversal (complex conjugation) maps Delta -> -Delta and gamma -> -gamma (mod 2pi); a")
    log("       time-reversal-symmetric loop needs gamma == -gamma, i.e. gamma in {0, pi}. That is the quantisation.")

    # ------------------------------------------------------------------ figure
    style()
    (HERE.parents[2] / "figures" / "k3" / "sa2").mkdir(parents=True, exist_ok=True)
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.9))
    ax = axs[0]
    ax.plot(alpha / np.pi, np.abs(eta) / np.pi, color=SERIES[0], lw=2, label="loop around the degeneracy")
    ax.plot(alpha / np.pi, eta2 / np.pi, color=SERIES[1], lw=2, label="loop not around it")
    ax.plot(alpha / np.pi, alpha / 2 / np.pi, color=INK2, ls=":", lw=1, label="α/2 (coincides with blue)")
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_xticklabels(["0", "π/2", "π", "3π/2", "2π"])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_yticklabels(["0", "π/4", "π/2", "3π/4", "π"])
    ax.set_xlabel("position on the loop, angle α")
    ax.set_ylabel("angle of the real eigenvector")
    ax.set_title("Real eigenvector turns by half: back as −1")
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    ax = axs[1]
    dl = np.linspace(-5, 5, 600)
    ax.plot(dl, (1 - dl / np.sqrt(1 + dl ** 2)), color=SERIES[0], label="½Ω = π(1 − d/√(1+d²))")
    gl = np.where(g_low < -1e-9, g_low + 2 * np.pi, g_low)  # show on the branch [0, 2pi)
    ax.plot(ds, gl / np.pi, "o", ms=4, color=SERIES[0], mfc="white", label="numerical, lower state")
    ax.plot([0], [1], "o", ms=8, color=SERIES[1], label="Δ = 0 (real H): exactly π")
    ax.axhline(1, color=INK2, lw=0.8, ls=":")
    ax.set_yticks([0, 0.5, 1, 1.5, 2])
    ax.set_yticklabels(["0", "π/2", "π", "3π/2", "2π ≡ 0"])
    ax.set_xlabel("time-reversal breaking  d = Δ/R")
    ax.set_ylabel("Berry phase γ of the lower state")
    ax.set_title("Break time reversal: γ no longer locked to π")
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2)
    fig.subplots_adjust(wspace=0.28)
    save(fig, "k3/sa2/h3_conical_intersection.png")

    OUT.write_text("\n".join(_lines) + "\n")
    print(f"  text -> {OUT}")


if __name__ == "__main__":
    main()
