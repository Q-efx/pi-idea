"""K5.sa1 / H1 - 3D Dirac Zitterbewegung: spin structure of the trembling orbit.

Dirac representation, H = alpha.p + beta (hbar = m = c = 1), alpha_j = [[0, s_j], [s_j, 0]],
beta = diag(1, 1, -1, -1), Sigma_j = diag(s_j, s_j).

Analytic (exactly at rest, p = 0): psi = (a u, b w), |u| = |w| = 1, |a|^2 + |b|^2 = 1.
  alpha(t) = alpha e^{-2 i beta t}  =>  <v>(t) = 2 Re[a* b A e^{2it}],  A = u^dagger sigma w,
  <r>(t) = centre + Im[a* b A e^{2it}]  (an ellipse traced at angular frequency 2mc^2/hbar).
Fierz identities (checked below on random spinors):
  A.A = (u^dagger w)^2,   |A|^2 = 2 - |u^dagger w|^2,   Re A x Im A = -(s_u - s_w)/2,
so the semi-axes are 2|ab| R_pi * (1, sqrt(1 - |u^dagger w|^2)): a LINE if w ~ u (same spin),
a CIRCLE if u^dagger w = 0 (opposite spins), an ellipse otherwise; the sense of rotation is
right-handed about s_u - s_w.
Numerics: Gaussian packet (std sigma per axis) x constant 4-spinor on an N^3 grid (N = 64),
exact k-space propagator, <r>(t) from |psi(r,t)|^2, ellipse fitted over the first ZB period.

Run from the project root:  .venv/bin/python experiments/k5/zb/zb3d.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from zbcore import R_PI, SERIES, save, style

OUT = Path(__file__).resolve().parent
GREY = "#666666"
S = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]
UP, DN = np.array([1, 0], complex), np.array([0, 1], complex)
PX = np.array([1, 1], complex) / np.sqrt(2)


def bloch(u):
    return np.real([np.vdot(u, s @ u) for s in S]) / np.vdot(u, u).real


def A_vec(u, w):
    return np.array([np.vdot(u, s @ w) for s in S])


def analytic_orbit(a, b, u, w):
    """Exact at-rest orbit: centre-free complex amplitude c with r(t) - centre = Re[c e^{2it}]."""
    c = -1j * np.conj(a) * b * A_vec(u, w)
    return c


def ellipse_from_c(c):
    cc = np.abs(np.sum(c * c))
    n2 = np.sum(np.abs(c) ** 2)
    a, b = np.sqrt((n2 + cc) / 2), np.sqrt(max(n2 - cc, 0) / 2)
    P, Q = c.real, c.imag
    L = -np.cross(P, Q)                 # direction of r x dr/dt for r = Re[c e^{i w t}]
    nL = np.linalg.norm(L)
    u = np.real(c * np.exp(-0.5j * np.angle(np.sum(c * c)))) if cc > 1e-14 else P
    major = u / max(np.linalg.norm(u), 1e-300)
    return dict(a=a, b=b, normal=L / nL if nL > 1e-12 else np.zeros(3), major=major)


def check_identities(rng, n=2000):
    worst = np.zeros(4)
    for _ in range(n):
        u = rng.normal(size=2) + 1j * rng.normal(size=2)
        w = rng.normal(size=2) + 1j * rng.normal(size=2)
        u /= np.linalg.norm(u)
        w /= np.linalg.norm(w)
        A = A_vec(u, w)
        uw = np.vdot(u, w)
        worst[0] = max(worst[0], abs(np.sum(A * A) - uw**2))
        worst[1] = max(worst[1], abs(np.sum(np.abs(A) ** 2) - (2 - abs(uw) ** 2)))
        worst[2] = max(worst[2], np.max(np.abs(np.cross(A.real, A.imag) + (bloch(u) - bloch(w)) / 2)))
        # kinematic product m <r> x <v> for a = b = 1/sqrt(2) equals (hbar/2) <beta Sigma>
        a = b = 1 / np.sqrt(2)
        c = analytic_orbit(a, b, u, w)
        t = 0.37
        r = np.real(c * np.exp(2j * t))
        v = np.real(2j * c * np.exp(2j * t))
        bS = 0.5 * (bloch(u) - bloch(w))
        worst[3] = max(worst[3], np.max(np.abs(np.cross(r, v) - 0.5 * bS)))
    return worst


# ------------------------------------------------------------------------------------------------
class Grid3D:
    def __init__(self, sigma, N=64, t_max=2 * np.pi):
        sp = 1 / (2 * sigma)
        L = 2 * (7.5 * sigma + 0.5 * t_max * min(1, 12 * sp)) + 4
        self.N, self.L = N, L
        self.dx = L / N
        x = (np.arange(N) - N // 2) * self.dx
        self.X = np.meshgrid(x, x, x, indexing="ij")
        k = 2 * np.pi * np.fft.fftfreq(N, d=self.dx)
        self.K = np.meshgrid(k, k, k, indexing="ij")
        self.E = np.sqrt(1 + sum(kk**2 for kk in self.K))
        self.kN_over_sp = np.pi / self.dx / sp


def sig_dot_k(chi, K):
    kx, ky, kz = K
    return np.array([kz * chi[0] + (kx - 1j * ky) * chi[1], (kx + 1j * ky) * chi[0] - kz * chi[1]])


def H_apply(psi, K):
    up, dn = psi[:2], psi[2:]
    return np.concatenate([up + sig_dot_k(dn, K), sig_dot_k(up, K) - dn])


def alpha_apply(j, psi):
    up, dn = psi[:2], psi[2:]
    sj = S[j]
    f = lambda chi: np.array([sj[0, 0] * chi[0] + sj[0, 1] * chi[1], sj[1, 0] * chi[0] + sj[1, 1] * chi[1]])
    return np.concatenate([f(dn), f(up)])


def run3d(sigma, a, b, u, w, N=64, nt=97):
    g = Grid3D(sigma, N)
    G = np.exp(-sum(xx**2 for xx in g.X) / (4 * sigma**2))
    spinor = np.concatenate([a * u, b * w])
    psi = spinor[:, None, None, None] * G[None]
    psi /= np.sqrt(np.sum(np.abs(psi) ** 2))
    pk = np.fft.fftn(psi, axes=(1, 2, 3))
    nk = np.sum(np.abs(pk) ** 2)
    Hpk = H_apply(pk, g.K)
    # drift: even part of alpha per k, (alpha + H alpha H / E^2)/2
    v_d = np.zeros(3)
    for j in range(3):
        aj = alpha_apply(j, pk)
        even = 0.5 * (aj + H_apply(alpha_apply(j, Hpk), g.K) / g.E**2)
        v_d[j] = np.real(np.sum(np.conj(pk) * even)) / nk
    # spin expectation values (constant in time for Sigma? no: computed at t = 0)
    Sig = np.real([np.vdot(spinor, np.kron(np.eye(2), s) @ spinor) for s in S])
    bSig = np.real([np.vdot(spinor, np.kron(np.diag([1, -1]), s) @ spinor) for s in S])
    t = np.linspace(0, 2 * np.pi, nt)
    r = np.zeros((nt, 3))
    for i, tt in enumerate(t):
        c, s_ = np.cos(g.E * tt), np.sin(g.E * tt) / g.E
        ps = np.fft.ifftn(c * pk - 1j * s_ * Hpk, axes=(1, 2, 3))
        rho = np.sum(np.abs(ps) ** 2, axis=0)
        nr = rho.sum()
        r[i] = [np.sum(xx * rho) / nr for xx in g.X]
    R = r - r[0] - np.outer(t, v_d)
    return dict(t=t, r=r, R=R, v_d=v_d, Sigma=Sig, betaSigma=bSig,
                grid=dict(N=g.N, dx=g.dx, L=g.L, kN_over_sp=g.kN_over_sp))


def fit_ellipse3(t, R, T=np.pi):
    m = t <= T + 1e-12
    tt, Rm = t[m], R[m]

    def lsq(w):
        M = np.column_stack([np.cos(w * tt), np.sin(w * tt), np.ones_like(tt)])
        coef, *_ = np.linalg.lstsq(M, Rm, rcond=None)
        return coef, np.sum((M @ coef - Rm) ** 2)

    ws = np.linspace(1.6, 2.6, 401)
    w0 = ws[np.argmin([lsq(w)[1] for w in ws])]
    ws = np.linspace(w0 - 0.005, w0 + 0.005, 201)
    w = ws[np.argmin([lsq(w)[1] for w in ws])]
    coef, res = lsq(w)
    c = coef[0] - 1j * coef[1]
    e = ellipse_from_c(c)
    e["omega"] = w
    e["c"] = c
    return e


def fmt(v):
    return "(" + ", ".join(f"{x:+.3f}" for x in v) + ")"


def main():
    style()
    rng = np.random.default_rng(5)
    res = {}
    worst = check_identities(rng)
    print("[0] Fierz identities on 2000 random spinor pairs: max errors "
          f"A.A-(u'w)^2 = {worst[0]:.1e}, |A|^2-(2-|u'w|^2) = {worst[1]:.1e}, "
          f"ReA x ImA + (s_u - s_w)/2 = {worst[2]:.1e}, m r x v - (hbar/2)<beta Sigma> (a=b) = {worst[3]:.1e}")
    res["identities_max_err"] = worst.tolist()

    s2 = 1 / np.sqrt(2)
    cases = [
        ("u=w=up, equal", s2, s2, UP, UP),
        ("u=up, w=down, equal", s2, s2, UP, DN),
        ("u=up, w=down, |a|^2=0.8", np.sqrt(0.8), np.sqrt(0.2), UP, DN),
        ("u=w=up, |a|^2=0.8", np.sqrt(0.8), np.sqrt(0.2), UP, UP),
        ("u=up, w=+x, equal", s2, s2, UP, PX),
        ("u=w=+x, equal", s2, s2, PX, PX),
    ]
    # one random case
    u_r = rng.normal(size=2) + 1j * rng.normal(size=2)
    w_r = rng.normal(size=2) + 1j * rng.normal(size=2)
    cases.append(("random u, w, |a|^2=0.65", np.sqrt(0.65), np.sqrt(0.35) * np.exp(0.4j),
                  u_r / np.linalg.norm(u_r), w_r / np.linalg.norm(w_r)))
    print("[1] at-rest orbits: analytic (sigma -> inf) vs 64^3 grid (sigma = 4)")
    rows, runs = [], {}
    for name, a, b, u, w in cases:
        an = ellipse_from_c(analytic_orbit(a, b, u, w))
        r = run3d(4.0, a, b, u, w)
        f = fit_ellipse3(r["t"], r["R"])
        cosn = abs(np.dot(f["normal"], an["normal"])) if np.linalg.norm(an["normal"]) > 0 else np.nan
        cosm = abs(np.dot(f["major"], an["major"]))
        Sz = r["Sigma"]
        row = dict(case=name, a_an=an["a"], b_an=an["b"], a_grid=f["a"], b_grid=f["b"], omega=f["omega"],
                   normal_an=an["normal"].tolist(), normal_grid=f["normal"].tolist(), major_an=an["major"].tolist(),
                   major_grid=f["major"].tolist(), Sigma=Sz.tolist(), betaSigma=r["betaSigma"].tolist(),
                   R_pred_from_Sigma=R_PI * np.sqrt(max(0, 1 - np.dot(Sz, Sz))), v_d=r["v_d"].tolist(),
                   grid=r["grid"])
        rows.append(row)
        runs[name] = (r, f, an)
        print(f"    {name:26s}: semi-axes analytic ({an['a'] / R_PI:.4f}, {an['b'] / R_PI:.4f}) R_pi | grid "
              f"({f['a'] / R_PI:.4f}, {f['b'] / R_PI:.4f}) R_pi, omega_fit={f['omega']:.4f}; major an {fmt(an['major'])} "
              f"grid {fmt(f['major'])} (|cos|={cosm:.4f}); normal an {fmt(an['normal'])} grid {fmt(f['normal'])}"
              f" (|cos|={cosn:.4f}); <Sigma>={fmt(Sz)}, <beta Sigma>={fmt(r['betaSigma'])}; |v_d|={np.linalg.norm(r['v_d']):.1e}")
    g = rows[0]["grid"]
    print(f"    grid: N={g['N']}, dx={g['dx']:.3f}, L={g['L']:.1f}, k_Nyquist/sigma_p={g['kN_over_sp']:.1f}")
    res["cases"] = rows

    print("[2] width dependence of the circle (u=up, w=down, equal) on 64^3")
    wd = []
    for sigma in [1.5, 2.0, 4.0, 8.0]:
        r = run3d(sigma, s2, s2, UP, DN)
        f = fit_ellipse3(r["t"], r["R"])
        wd.append(dict(sigma=sigma, a=f["a"], b=f["b"], omega=f["omega"], grid=r["grid"]))
        print(f"    sigma={sigma}: semi-axes ({f['a'] / R_PI:.4f}, {f['b'] / R_PI:.4f}) R_pi, omega_fit={f['omega']:.4f}, "
              f"normal {fmt(f['normal'])}; k_N/sigma_p={r['grid']['kN_over_sp']:.1f}")
    res["width_circle"] = wd

    print("[3] radius of the opposite-spin orbit vs <Sigma_z> (analytic, exact at rest) and grid spot checks")
    pa = np.linspace(0, 1, 11)
    rad = []
    for p in pa:
        e = ellipse_from_c(analytic_orbit(np.sqrt(p), np.sqrt(1 - p), UP, DN))
        rad.append((2 * p - 1, e["a"], e["b"]))
    rad = np.array(rad)
    dev = np.max(np.abs(rad[:, 1] - R_PI * np.sqrt(1 - rad[:, 0] ** 2)))
    print(f"    max |radius - R_pi sqrt(1 - <Sigma_z>^2)| = {dev:.1e} (11 weights)")
    res["radius_vs_Sigma_dev"] = dev

    # ---- figure: 3D orbits seen in projection
    fig = plt.figure(figsize=(16.5, 5.0))
    show = ["u=w=up, equal", "u=up, w=down, equal", "u=up, w=down, |a|^2=0.8", "u=up, w=+x, equal"]
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    for j, name in enumerate(show):
        r, f, an = runs[name]
        m = r["t"] <= np.pi
        Rc = r["R"][m]                      # drift removed, starts at the origin
        ax.plot(Rc[:, 0], Rc[:, 1], Rc[:, 2], color=SERIES[j], label=name)
    for j, name in enumerate(show):
        Sg = np.array(runs[name][0]["Sigma"])
        if np.linalg.norm(Sg) > 1e-6:
            ax.quiver(0, 0, 0, *(0.5 * Sg), color=SERIES[j], lw=1, arrow_length_ratio=0.2)
    ax.set_xlabel(r"$x$ [$\bar\lambda_C$]")
    ax.set_ylabel(r"$y$ [$\bar\lambda_C$]")
    ax.set_zlabel(r"$z$ [$\bar\lambda_C$]", labelpad=2)
    ax.set_title(r"Orbits $\langle\mathbf{r}\rangle(t)$ (grid, $\sigma=4$); arrows: $\langle\Sigma\rangle/2$")
    ax.legend(fontsize=6.5, loc="upper left")
    ax.set_box_aspect((1, 1, 1))
    lim = 0.75
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax2 = fig.add_subplot(1, 3, 2)
    for j, name in enumerate(show):
        r, f, an = runs[name]
        m = r["t"] <= np.pi
        ax2.plot(r["R"][m, 0], r["R"][m, 2], color=SERIES[j], label=name)
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\langle x\rangle$ (drift removed)  [$\bar\lambda_C$]")
    ax2.set_ylabel(r"$\langle z\rangle$ (drift removed)  [$\bar\lambda_C$]")
    ax2.set_title(r"Side view ($x$–$z$ plane); spin axis $\hat z$ vertical")
    ax2.legend(fontsize=6.5, loc="lower right")
    ax2.set_xlim(-1.05, 1.05)
    ax2.set_ylim(-1.05, 1.05)
    ax3 = fig.add_subplot(1, 3, 3)
    sz = np.linspace(-1, 1, 200)
    ax3.plot(sz, np.sqrt(1 - sz**2), color=SERIES[1], label=r"opposite spins: circle radius $R_\pi\sqrt{1-\langle\Sigma_z\rangle^2}$")
    pw = np.linspace(0, 1, 200)
    ax3.plot(np.ones_like(pw), 2 * np.sqrt(pw * (1 - pw)), color=SERIES[0], lw=3,
             label=r"same spins: line, half-length $2|ab|R_\pi\in[0,R_\pi]$, $\langle\Sigma_z\rangle=1$")
    for name, mk in [("u=up, w=down, equal", "o"), ("u=up, w=down, |a|^2=0.8", "s")]:
        row = [x for x in rows if x["case"] == name][0]
        ax3.plot(row["Sigma"][2], row["a_grid"] / R_PI, mk, color=SERIES[3], label=f"grid $\\sigma=4$ (width factor 0.96): {name}")
    ax3.set_xlabel(r"$\langle\Sigma_z\rangle$")
    ax3.set_ylabel(r"orbit (major) semi-axis / $R_\pi$")
    ax3.set_title("Orbit size vs spin polarisation")
    ax3.legend(fontsize=6.5, loc="lower center")
    ax3.set_ylim(0, 1.25)
    fig.subplots_adjust(wspace=0.38)
    save(fig, "k5/zb_3d_orbits.png")
    (OUT / "zb3d_results.json").write_text(json.dumps(res, indent=1, default=lambda o: float(o) if np.isscalar(o) else list(o)))
    print("  data -> experiments/k5/zb/zb3d_results.json")


if __name__ == "__main__":
    main()
