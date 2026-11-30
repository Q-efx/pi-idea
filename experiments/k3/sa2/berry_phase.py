"""K3.sa2 / H3.1 + H3.2 -- Berry phase of a spin in a rotating field, and the
Aharonov-Anandan split of the spin-1/2 2pi rotation.  hbar = 1.

Conventions
  * Field direction n(theta, phi) = (sin th cos ph, sin th sin ph, cos th).
  * H = -omega0 * n.S  (moment parallel to spin), so the ground state is the ALIGNED state
    |n, m=+s>.  Berry phase for |n, m>:  gamma_m = -m * Omega,  Omega = 2 pi (1 - cos beta)
    = solid angle of the cone, loop traversed counter-clockwise seen from +z.
  * Discrete, gauge-invariant Berry phase:  gamma = -arg prod_k <n_k|n_{k+1}>, n_N = n_0.
    Eigenvectors are taken straight from numpy.linalg.eigh and multiplied by random phases,
    so the gauge is deliberately random.

Measurable version (H3.1b): spin A sits in the slowly rotating field, spin B (REFERENCE ARM)
sits in a static field of the same magnitude along n(0) for the same time T.  Both acquire
the same dynamical phase -E*T; the relative phase arg<psi_B(T)|psi_A(T)> is the Berry phase
(plus non-adiabatic corrections).

Run from the project root:  .venv/bin/python experiments/k3/sa2/berry_phase.py
"""
import sys
from pathlib import Path

import numpy as np
import qutip as qt
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / (Path(__file__).stem + "_out.txt")
_lines = []
rng = np.random.default_rng(7)


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _lines.append(s)


def wrap(x):
    """wrap to (-pi, pi]"""
    return np.pi - (np.pi - np.asarray(x)) % (2 * np.pi)


def ndir(th, ph):
    return np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])


def eigvec_m(s, n, m):
    """eigenvector of n.J with eigenvalue m, random gauge (eigh + random phase)."""
    J = [qt.jmat(s, a).full() for a in "xyz"]
    A = n[0] * J[0] + n[1] * J[1] + n[2] * J[2]
    w, V = np.linalg.eigh(A)
    k = int(np.argmin(np.abs(w - m)))
    return V[:, k] * np.exp(2j * np.pi * rng.uniform())


def discrete_berry(s, m, beta, N):
    vecs = [eigvec_m(s, ndir(beta, 2 * np.pi * k / N), m) for k in range(N)]
    prod = 1.0 + 0j
    for k in range(N):
        prod *= np.vdot(vecs[k], vecs[(k + 1) % N])
    return -np.angle(prod)


# ------------------------------------------------------------------ time-dependent simulation
def td_berry(beta, ratio, s=0.5, nt=2):
    """Spin s, aligned state, field rotating once about z at rate nu = omega0/ratio.
    Returns relative phase to the reference arm, visibility, the <H>-subtracted phase,
    and the deviation of sesolve from the exact rotating-frame solution."""
    w0 = 1.0
    nu = w0 / ratio
    T = 2 * np.pi / nu
    Sx, Sy, Sz = (qt.jmat(s, a) for a in "xyz")
    sb, cb = np.sin(beta), np.cos(beta)
    H = qt.QobjEvo([[-w0 * sb * Sx, lambda t: np.cos(nu * t)],
                    [-w0 * sb * Sy, lambda t: np.sin(nu * t)],
                    -w0 * cb * Sz])
    n0 = ndir(beta, 0.0)
    psi0 = qt.Qobj(eigvec_m(s, n0, s))
    tlist = np.linspace(0, T, 4001)
    opts = {"atol": 1e-11, "rtol": 1e-11, "nsteps": 10 ** 7, "max_step": 0.2}
    res = qt.sesolve(H, psi0, tlist, options=opts)
    psiT = res.states[-1]
    # reference arm: static field along n0, same magnitude, same time
    H0 = -w0 * (n0[0] * Sx + n0[1] * Sy + n0[2] * Sz)
    psi_ref = (-1j * H0 * T).expm() * psi0
    ov = complex(psi_ref.overlap(psiT))
    rel = np.angle(ov)
    # "<H>-subtracted" (Aharonov-Anandan style): total phase minus -int <H> dt
    Hexp = np.array([qt.expect(H(t), st) for t, st in zip(tlist, res.states)])
    dyn = -np.trapezoid(Hexp, tlist)
    tot = np.angle(complex(psi0.overlap(psiT)))
    # exact solution: psi(t) = R_z(nu t) exp(-i (H(0) - nu Sz) t) psi0
    Uex = (-1j * nu * T * Sz).expm() * (-1j * (H0 - nu * Sz) * T).expm()
    err = (Uex * psi0 - psiT).norm()
    return rel, abs(ov), wrap(tot - dyn), err


def main():
    log("=" * 78)
    log("K3.sa2 / H3.1-H3.2: Berry phase in a rotating field; Aharonov-Anandan split of the 2pi rotation")
    log("=" * 78)

    # ------------------------------------------------------------------ (a) discrete Berry phase, spin 1/2
    log("\n[a] Discrete gauge-invariant Berry phase, spin 1/2, aligned state m=+1/2, cone of polar angle beta")
    log("    prediction: gamma = -Omega/2 (mod 2pi), Omega = 2pi(1-cos beta); error ~ 1/N^2")
    for beta in (np.pi / 6, np.pi / 3, np.pi / 2, 2 * np.pi / 3):
        Om = 2 * np.pi * (1 - np.cos(beta))
        row = []
        for N in (8, 32, 128, 512, 2048):
            g = discrete_berry(0.5, 0.5, beta, N)
            row.append((N, g, abs(wrap(g + Om / 2))))
        log(f"    beta={beta:.4f}  Omega/2pi={Om / 2 / np.pi:.4f}  -Omega/2 (wrapped) = {wrap(-Om / 2):+.10f}")
        for N, g, e in row:
            log(f"        N={N:5d}  gamma = {g:+.10f}   |gamma + Omega/2| mod 2pi = {e:.2e}")
        Ns = np.array([r[0] for r in row[2:]], float)
        es = np.array([r[2] for r in row[2:]])
        if np.all(es > 1e-12):
            log(f"        fitted error exponent (N=128..2048): {np.polyfit(np.log(Ns), np.log(es), 1)[0]:+.3f}")
        else:
            log("        error at machine precision for every N (no fit)")
    g_gc = discrete_berry(0.5, 0.5, np.pi / 2, 4096)
    log(f"    great circle (beta=pi/2), N=4096: gamma = {g_gc:+.12f}, |gamma| - pi = {abs(g_gc) - np.pi:+.2e}"
        "   (a polygon of great-circle arcs on the equator IS the equator -> exact for any N)")

    # ------------------------------------------------------------------ (b) time-dependent, adiabatic limit
    log("\n[b] Time-dependent simulation (qutip sesolve), H(t) = -omega0 n(t).S, n(t) rotates once about z")
    log("    at rate nu = omega0/ratio.  Reference arm: same |B|, static along n(0), same time T = 2pi/nu.")
    log("    relative phase arg<psi_ref(T)|psi(T)> -> -Omega/2 as nu/omega0 -> 0 (prediction: error ~ nu/omega0)")
    ratios = (2, 5, 10, 20, 50, 100, 200)
    td = {}
    for beta in (np.pi / 6, np.pi / 3, np.pi / 2, 2 * np.pi / 3):
        Om = 2 * np.pi * (1 - np.cos(beta))
        log(f"    beta={beta:.4f}  target -Omega/2 (wrapped) = {wrap(-Om / 2):+.6f}")
        for r in ratios:
            rel, vis, aa, err = td_berry(beta, r)
            td[(beta, r)] = (rel, vis, aa)
            log(f"      omega0/nu={r:4d}  rel.phase = {rel:+.6f}  dev = {wrap(rel + Om / 2):+.2e}  "
                f"visibility |<ref|psi>| = {vis:.6f}   [<H>-subtracted: {aa:+.6f}, dev {wrap(aa + Om / 2):+.2e}]"
                f"   |sesolve - exact| = {err:.1e}")
        devs = np.array([abs(wrap(td[(beta, r)][0] + Om / 2)) for r in ratios[2:]])
        slope = np.polyfit(np.log(1 / np.array(ratios[2:], float)), np.log(devs), 1)
        log(f"      fit |dev| ~ C (nu/omega0)^p over ratio 10..200: p = {slope[0]:.3f}, C = {np.exp(slope[1]):.3f}"
            f"   [first-order rotating-frame formula: C = (pi/2) sin^2 beta = {np.pi / 2 * np.sin(beta) ** 2:.3f}]")
    log("    -> converges linearly in nu/omega0 to -Omega/2; at beta = pi/2 the relative phase -> pi")
    log("       (interferometer output with the reference spin goes dark).")
    log("    Rotating-frame reading (derived AFTER seeing the fitted C, so not a blind prediction):")
    log("       psi(T) = R_z(2pi) exp(-i(H0 - nu S_z)T) psi0, R_z(2pi) = -1 for spin 1/2.  The effective field")
    log("       omega0 n0 + nu z has |.| = omega0 + nu cos(beta) + nu^2 sin^2(beta)/(2 omega0) + ...  Hence")
    log("       relative phase = pi [frame turn, H2 sign] + pi cos(beta) [Coriolis shift] + (pi/2) sin^2(beta) nu/omega0")
    log("       and pi + pi cos(beta) == -pi(1 - cos beta) = -Omega/2.  For the great circle (cos beta = 0) the")
    log("       entire Berry phase pi IS the spinor sign of the 2pi frame rotation.")

    # ------------------------------------------------------------------ (c) spin 1
    log("\n[c] Spin 1, discrete Berry phase (N=2048), prediction gamma_m = -m*Omega")
    for beta in (np.pi / 3, np.pi / 2, 2 * np.pi / 3):
        Om = 2 * np.pi * (1 - np.cos(beta))
        for m in (1, 0, -1):
            g = discrete_berry(1.0, m, beta, 2048)
            log(f"    beta={beta:.4f}  m={m:+d}  gamma = {g:+.8f}   -m*Omega wrapped = {wrap(-m * Om):+.8f}   "
                f"dev = {abs(wrap(g + m * Om)):.1e}")
    log("    -> great circle: m=+1 gives -2pi == 0 (invisible), m=0 gives 0. Only half-integer m give pi there.")
    for s in (1.5, 2.0, 2.5):
        gs = [discrete_berry(s, m, np.pi / 2, 1024) for m in np.arange(s, -s - 0.5, -1)]
        log(f"    great circle, s={s}: gamma_m for m=s..-s = " + ", ".join(f"{g:+.4f}" for g in gs))

    # ------------------------------------------------------------------ scan for figure
    betas = np.linspace(0.0, np.pi, 61)
    Oms = 2 * np.pi * (1 - np.cos(betas))
    g_half = np.unwrap([discrete_berry(0.5, 0.5, b, 512) if b > 0 else 0.0 for b in betas])
    g_one = np.unwrap([discrete_berry(1.0, 1, b, 512) if b > 0 else 0.0 for b in betas])
    g_zero = np.unwrap([discrete_berry(1.0, 0, b, 512) if b > 0 else 0.0 for b in betas])
    log("\n    scan beta in [0, pi] (61 points, N=512), unwrapped along beta from gamma(0) = 0:")
    log(f"      spin 1/2 m=+1/2: max|gamma + Omega/2| = {np.max(np.abs(g_half + Oms / 2)):.2e}")
    log(f"      spin 1   m=+1  : max|gamma + Omega|   = {np.max(np.abs(g_one + Oms)):.2e}")
    log(f"      spin 1   m=0   : max|gamma|           = {np.max(np.abs(g_zero)):.2e}")
    tdb = np.linspace(np.pi / 12, np.pi, 12)
    td_pts = []
    for b in tdb:
        rel, vis, aa, err = td_berry(b, 100)
        td_pts.append(rel)
    # unwrap time-dependent points by continuity along beta (start near 0)
    td_pts = np.unwrap(np.concatenate([[0.0], td_pts]))[1:]
    tdO = 2 * np.pi * (1 - np.cos(tdb))

    # ------------------------------------------------------------------ (d) Aharonov-Anandan split
    log("\n[d] Aharonov-Anandan split of a 2pi rotation, spin 1/2 at angle beta from the rotation axis z")
    log("    H = omega S_z, T = 2pi/omega.  Reference arm: untouched spin (no field).")
    log("    total     = arg<chi|psi(T)>                          (interferometer with the untouched arm)")
    log("    dynamical = -int <H> dt                              (prediction -pi cos beta)")
    log("    geometric = -arg Bargmann product of the path states (prediction -Omega/2 = -pi(1-cos beta))")
    w = 1.0
    T = 2 * np.pi / w
    tl = np.linspace(0, T, 2001)
    Sz = qt.jmat(0.5, "z")
    aa_b = np.linspace(0, np.pi, 37)
    tot_l, dyn_l, geo_l = [], [], []
    for b in aa_b:
        chi = qt.Qobj(np.array([np.cos(b / 2), np.sin(b / 2)]))
        res = qt.sesolve(w * Sz, chi, tl, e_ops=[], options={"atol": 1e-12, "rtol": 1e-12})
        st = res.states
        tot = np.angle(complex(chi.overlap(st[-1])))
        dyn = -np.trapezoid([qt.expect(w * Sz, x) for x in st], tl)
        prod = 1.0 + 0j
        for k in range(len(st) - 2):
            prod *= complex(st[k].overlap(st[k + 1]))
        prod *= complex(st[-2].overlap(chi))  # close the loop on the START vector
        geo = -np.angle(prod)
        tot_l.append(tot)
        dyn_l.append(dyn)
        geo_l.append(geo)
    tot_a, dyn_a, geo_a = map(np.array, (tot_l, dyn_l, geo_l))
    geo_u = np.unwrap(geo_a)
    log(f"    max| |total| - pi |                   = {np.max(np.abs(np.abs(tot_a) - np.pi)):.2e}   (all beta)")
    log(f"    max|dynamical + pi cos beta|          = {np.max(np.abs(dyn_a + np.pi * np.cos(aa_b))):.2e}")
    log(f"    max|geometric + pi(1 - cos beta)|     = {np.max(np.abs(geo_u + np.pi * (1 - np.cos(aa_b)))):.2e}"
        "   (unwrapped along beta)")
    log(f"    max|wrap(dyn + geo - total)|          = {np.max(np.abs(wrap(dyn_a + geo_a - tot_a))):.2e}")
    for b, t_, d_, g_ in zip(aa_b[::6], tot_a[::6], dyn_a[::6], geo_u[::6]):
        log(f"      beta={b:.4f}  total={t_:+.6f}  dyn={d_:+.6f}  geo={g_:+.6f}  dyn+geo={d_ + g_:+.6f}")
    log("    -> dyn + geo = -pi for every beta: the sign at 2pi is topological; the split between")
    log("       'dynamical' (Zeeman energy x time) and 'geometric' (half the solid angle) depends on beta.")

    # ------------------------------------------------------------------ figures
    style()
    (HERE.parents[2] / "figures" / "k3" / "sa2").mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    Ol = np.linspace(0, 4 * np.pi, 200)
    ax.plot(Ol / np.pi, -0.5 * Ol / np.pi, color=SERIES[0], lw=1.2, label="−½Ω (spin ½, m = +½)")
    ax.plot(Ol / np.pi, -Ol / np.pi, color=SERIES[1], lw=1.2, label="−Ω (spin 1, m = +1)")
    ax.plot(Ol / np.pi, 0 * Ol, color=SERIES[2], lw=1.2, label="0 (spin 1, m = 0)")
    sl = slice(None, None, 3)
    ax.plot(Oms[sl] / np.pi, g_half[sl] / np.pi, "o", ms=4, color=SERIES[0], mfc="white",
            label="discrete Berry phase, N = 512")
    ax.plot(Oms[sl] / np.pi, g_one[sl] / np.pi, "o", ms=4, color=SERIES[1], mfc="white")
    ax.plot(Oms[sl] / np.pi, g_zero[sl] / np.pi, "o", ms=4, color=SERIES[2], mfc="white")
    ax.plot(tdO / np.pi, td_pts / np.pi, "x", ms=6, mew=1.6, color=INK2,
            label="spin ½ in a rotating field vs static\nreference spin (sesolve, ω₀/ν = 100)")
    ax.axvline(2, color=INK2, lw=0.8, ls=":")
    ax.annotate("great circle Ω = 2π:\nspin ½ → −π (sign flip)\nspin 1 → −2π ≡ 0", xy=(2, -1), xytext=(2.35, -0.55),
                fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="->", color=INK2, lw=0.8))
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_xticklabels(["0", "π", "2π", "3π", "4π"])
    ax.set_yticks([-4, -3, -2, -1, 0])
    ax.set_yticklabels(["−4π", "−3π", "−2π", "−π", "0"])
    ax.set_xlabel("solid angle Ω of the loop of field directions")
    ax.set_ylabel("Berry phase γ (unwrapped along β)")
    ax.set_title("Berry phase = −m × solid angle")
    ax.legend(loc="lower left", fontsize=7.5)
    save(fig, "k3/sa2/h3_berry_vs_solid_angle.png")

    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    for k, beta in enumerate((np.pi / 6, np.pi / 3, np.pi / 2, 2 * np.pi / 3)):
        Om = 2 * np.pi * (1 - np.cos(beta))
        x = 1 / np.array(ratios, float)
        y = [abs(wrap(td[(beta, r)][0] + Om / 2)) for r in ratios]
        ax.loglog(x, y, "o", color=SERIES[k], ms=4.5, label=f"β = {('π/6', 'π/3', 'π/2', '2π/3')[k]}  (sesolve)")
        xx = np.geomspace(1 / 250, 1 / 1.6, 50)
        ax.loglog(xx, np.pi / 2 * np.sin(beta) ** 2 * xx, color=SERIES[k], lw=1, ls="--")
    ax.plot([], [], color=INK2, lw=1, ls="--", label="(π/2) sin²β · ν/ω₀ (first order)")
    ax.set_xlabel("rotation rate / Larmor rate  ν/ω₀")
    ax.set_ylabel("|relative phase − (−½Ω)|  (rad)")
    ax.set_title("Adiabatic limit: measured phase → Berry phase")
    ax.legend(fontsize=7.5)
    save(fig, "k3/sa2/h3_berry_adiabatic_convergence.png")

    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    bl = np.linspace(0, np.pi, 200)
    ax.plot(bl / np.pi, -np.pi * (1 - np.cos(bl)) / np.pi, color=SERIES[0], label="geometric −½Ω = −π(1−cos β)")
    ax.plot(bl / np.pi, -np.pi * np.cos(bl) / np.pi, color=SERIES[1], label="dynamical −∫⟨H⟩dt = −π cos β")
    ax.plot(bl / np.pi, -np.ones_like(bl), color=SERIES[2], lw=2.2, label="sum = total = −π ≡ π (topological)")
    ax.plot(aa_b / np.pi, geo_u / np.pi, "o", ms=3.5, color=SERIES[0], mfc="white", label="numerical (sesolve)")
    ax.plot(aa_b / np.pi, dyn_a / np.pi, "o", ms=3.5, color=SERIES[1], mfc="white")
    ax.plot(aa_b / np.pi, (geo_u + dyn_a) / np.pi, "o", ms=3.5, color=SERIES[2], mfc="white")
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["0", "π/4", "π/2", "3π/4", "π"])
    ax.set_yticks([-2, -1.5, -1, -0.5, 0, 0.5, 1])
    ax.set_yticklabels(["−2π", "−3π/2", "−π", "−π/2", "0", "π/2", "π"])
    ax.set_xlabel("angle β between spin and rotation axis")
    ax.set_ylabel("phase after one 2π rotation")
    ax.set_title("Spin ½ turned by 2π: geometric + dynamical = π for every β")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.5)
    save(fig, "k3/sa2/h3_aharonov_anandan_split.png")

    OUT.write_text("\n".join(_lines) + "\n")
    print(f"  text -> {OUT}")


if __name__ == "__main__":
    main()
