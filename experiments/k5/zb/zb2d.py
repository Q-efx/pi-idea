"""K5.sa1 / H1 - 2D free Dirac Zitterbewegung: is <(x,y)>(t) a circle?

H = sigma_x p_x + sigma_y p_y + m sigma_z  (hbar = c = 1, m = +1 unless stated).
psi(r,0) = isotropic Gaussian (position std sigma per axis) x chi(theta, phi), Bloch vector
s = (sin th cos ph, sin th sin ph, cos th), so <sigma_z> = cos th.
Exact k-space propagator exp(-iH_k t) = cos(E t) - i sin(E t) H_k/E on an N^2 grid (N <= 512).
<r>(t) from |psi(r,t)|^2. Drift v_d and centre offset from the per-k Bloch split (as in 1D).
Orbit shape over the first ZB period [0, pi]: principal semi-axes a >= b from the covariance of the
drift-removed trajectory (an ellipse traced uniformly has covariance eigenvalues a^2/2, b^2/2),
sense = sign of the mean of (x dy/dt - y dx/dt), speed = mean |<v> - v_d|.

Run from the project root:  .venv/bin/python experiments/k5/zb/zb2d.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from zbcore import R_PI, SERIES, save, style

OUT = Path(__file__).resolve().parent
GREY = "#666666"


class Grid2D:
    def __init__(self, sigma, t_max, nmax=512, nmin=256, dx_max=1.0):
        sp = 1 / (2 * sigma)
        pmax = 12 * sp
        dx = min(dx_max, np.pi / (1.5 * pmax))
        vmax = pmax / np.sqrt(1 + pmax**2)
        L = 2 * (vmax * t_max + 7 * sigma) + 6
        N = int(min(nmax, max(nmin, 2 ** np.ceil(np.log2(L / dx)))))
        if N * dx < L:
            dx = L / N
        self.N, self.dx, self.L = N, dx, N * dx
        x = (np.arange(N) - N // 2) * dx
        self.X, self.Y = np.meshgrid(x, x, indexing="ij")
        k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
        self.KX, self.KY = np.meshgrid(k, k, indexing="ij")
        self.E = np.sqrt(1 + self.KX**2 + self.KY**2)
        self.kmax_over_sp = np.pi / dx / sp


def run2d(sigma, theta, phi=0.0, mass=1.0, t=None, nmax=512, nmin=256):
    t = np.linspace(0, 2 * np.pi, 257) if t is None else t
    g = Grid2D(sigma, t.max(), nmax, nmin)
    chi = np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])
    G = np.exp(-(g.X**2 + g.Y**2) / (4 * sigma**2))
    psi = np.array([chi[0] * G, chi[1] * G])
    psi /= np.sqrt(np.sum(np.abs(psi) ** 2) * g.dx**2)
    pk = np.fft.fft2(psi)
    E = np.sqrt(mass**2 + g.KX**2 + g.KY**2)
    # per-k Bloch split (exact for V = 0):  n = (kx, ky, m)/E
    a, b = pk
    w = np.abs(a) ** 2 + np.abs(b) ** 2
    w = w / w.sum()
    ab = np.conj(a) * b
    den = np.where(w > 0, np.abs(a) ** 2 + np.abs(b) ** 2, 1)
    s = np.array([2 * ab.real / den, 2 * ab.imag / den, (np.abs(a) ** 2 - np.abs(b) ** 2) / den])
    n = np.array([g.KX / E, g.KY / E, mass / E])
    sn = np.sum(s * n, axis=0)
    nxs = np.cross(n, s, axis=0)
    v_d = np.array([np.sum(w * sn * n[0]), np.sum(w * sn * n[1])])
    c_off = np.array([np.sum(w * nxs[0] / (2 * E)), np.sum(w * nxs[1] / (2 * E))])
    xs, vs = [], []
    for tt in t:
        c, sE = np.cos(E * tt), np.sin(E * tt) / E
        # H_k = [[m, kx - i ky], [kx + i ky, -m]]
        A = (c - 1j * sE * mass) * a - 1j * sE * (g.KX - 1j * g.KY) * b
        B = -1j * sE * (g.KX + 1j * g.KY) * a + (c + 1j * sE * mass) * b
        pa, pb = np.fft.ifft2(A), np.fft.ifft2(B)
        rho = np.abs(pa) ** 2 + np.abs(pb) ** 2
        nrm = rho.sum()
        xs.append([np.sum(g.X * rho) / nrm, np.sum(g.Y * rho) / nrm])
        cab = np.conj(pa) * pb
        vs.append([2 * cab.real.sum() / nrm, 2 * cab.imag.sum() / nrm])
    xs, vs = np.array(xs), np.array(vs)
    R = xs - xs[0] - c_off - np.outer(t, v_d)
    sz = np.sum(np.abs(psi[0]) ** 2 - np.abs(psi[1]) ** 2) * g.dx**2
    return dict(t=t, x=xs, v=vs, R=R, v_d=v_d, c_off=c_off, sz=sz, grid=(g.N, g.dx, g.L, g.kmax_over_sp))


def fit_ellipse(t, R, T=np.pi):
    """Least-squares fit over the first period of R_j(t) = alpha_j cos(w t) + beta_j sin(w t) + gamma_j
    with one common w (scanned). With c_j = alpha_j - i beta_j (R_j = Re c_j e^{iwt}) the ellipse
    semi-axes are a, b = sqrt((|c|^2 +- |c.c|)/2). Robust to w != 2 (no fixed-window bias)."""
    m = t <= T + 1e-12
    tt, Rm = t[m], R[m]

    def lsq(w):
        M = np.column_stack([np.cos(w * tt), np.sin(w * tt), np.ones_like(tt)])
        coef, *_ = np.linalg.lstsq(M, Rm, rcond=None)
        return coef, np.sum((M @ coef - Rm) ** 2)

    ws = np.linspace(1.5, 4.0, 501)
    w0 = ws[np.argmin([lsq(w)[1] for w in ws])]
    ws = np.linspace(w0 - 0.01, w0 + 0.01, 401)
    w = ws[np.argmin([lsq(w)[1] for w in ws])]
    coef, res = lsq(w)
    c = coef[0] - 1j * coef[1]
    cc = np.abs(np.sum(c * c))
    a, b = np.sqrt((np.sum(np.abs(c) ** 2) + cc) / 2), np.sqrt(max(np.sum(np.abs(c) ** 2) - cc, 0) / 2)
    # major-axis direction: Re of c rotated so that c.c is real positive
    u = np.real(c * np.exp(-0.5j * np.angle(np.sum(c * c))))
    rel_res = np.sqrt(res / np.sum((Rm - Rm.mean(0)) ** 2))
    return dict(a=a, b=b, omega=w, major_dir=u / np.linalg.norm(u), amp_x=np.abs(c[0]), amp_y=np.abs(c[1]),
                rel_resid=rel_res)


def orbit_shape(t, R, v, v_d, T=np.pi):
    f = fit_ellipse(t, R, T)
    m = t <= T + 1e-12
    Rm = R[m][:-1]
    vo = v[m][:-1] - v_d
    Rc = Rm - Rm.mean(0)
    Lz = np.mean(Rc[:, 0] * vo[:, 1] - Rc[:, 1] * vo[:, 0])
    speed = np.mean(np.hypot(vo[:, 0], vo[:, 1]))
    return dict(f, sense=np.sign(Lz), Lz=Lz, speed=speed)


def analytic2d_shape(sigma, theta, phi=0.0, npr=2000, nang=16):
    """Same orbit-shape measure from the continuum per-momentum precession (polar quadrature)."""
    sp = 1 / (2 * sigma)
    p = np.linspace(0, 10 * sp, npr)[1:]
    ang = np.linspace(0, 2 * np.pi, nang, endpoint=False)
    P, A = np.meshgrid(p, ang, indexing="ij")
    px, py = P * np.cos(A), P * np.sin(A)
    w = P * np.exp(-P**2 / (2 * sp**2))
    w /= w.sum()
    E = np.sqrt(1 + P**2)
    s = np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
    n = np.array([px / E, py / E, 1 / E])
    sn = np.tensordot(s, n, axes=1)
    Bv = s[:, None, None] - sn * n
    nxs = np.cross(n, s[:, None, None], axis=0)
    t = np.linspace(0, np.pi, 257)
    R = np.zeros((t.size, 2))
    V = np.zeros((t.size, 2))
    for i, tt in enumerate(t):
        ph = 2 * E * tt
        for j in range(2):
            R[i, j] = np.sum(w * (Bv[j] * np.sin(ph) - nxs[j] * np.cos(ph)) / (2 * E))
            V[i, j] = np.sum(w * (Bv[j] * np.cos(ph) + nxs[j] * np.sin(ph)))
    return orbit_shape(t, R, V, np.zeros(2))


def main():
    style()
    res = {}
    print("[1] wide packet sigma = 5 at rest, Bloch vector tilted by theta from z (phi = 0)")
    rows = []
    traj = {}
    for th in [np.pi / 2, np.pi / 3, np.pi / 6, 2 * np.pi / 3]:
        r = run2d(5.0, th)
        o = orbit_shape(r["t"], r["R"], r["v"], r["v_d"])
        pred = R_PI * np.sqrt(1 - r["sz"] ** 2)
        rows.append(dict(theta=th, sz=r["sz"], a=o["a"], b=o["b"], pred=pred, sense=o["sense"], speed=o["speed"],
                         omega=o["omega"], v_d=r["v_d"].tolist()))
        traj[th] = r
        print(f"    theta={th:.4f}: <sz>={r['sz']:+.4f}  semi-axes a={o['a']:.4f}, b={o['b']:.4f}  "
              f"(R_pi sqrt(1-<sz>^2) = {pred:.4f}); a/b = {o['a'] / o['b']:.4f}; fit omega = {o['omega']:.4f}; sense = "
              f"{'counter-clockwise' if o['sense'] > 0 else 'clockwise'}; mean speed = {o['speed']:.4f} c "
              f"(sqrt(1-<sz>^2) = {np.sqrt(1 - r['sz']**2):.4f}); v_d = ({r['v_d'][0]:.4f}, {r['v_d'][1]:.4f}); "
              f"grid N={r['grid'][0]}, dx={r['grid'][1]:.3f}, k_N/sigma_p={r['grid'][3]:.0f}")
    res["wide_theta"] = rows

    print("[2] sign of the mass term and in-plane spin direction")
    r_m = run2d(5.0, np.pi / 2, mass=-1.0)
    o_m = orbit_shape(r_m["t"], r_m["R"], r_m["v"], r_m["v_d"])
    r_phi = run2d(5.0, np.pi / 2, phi=np.pi / 3)
    o_phi = orbit_shape(r_phi["t"], r_phi["R"], r_phi["v"], r_phi["v_d"])
    print(f"    m = -1: sense = {'counter-clockwise' if o_m['sense'] > 0 else 'clockwise'}, a={o_m['a']:.4f}, b={o_m['b']:.4f}")
    print(f"    phi = pi/3: sense = {'counter-clockwise' if o_phi['sense'] > 0 else 'clockwise'}, a={o_phi['a']:.4f}, "
          f"b={o_phi['b']:.4f}, orbit centre relative to start = ({r_phi['c_off'][0]:+.4f}, {r_phi['c_off'][1]:+.4f}) "
          f"vs R_pi(-sin phi, cos phi) = ({-R_PI * np.sin(np.pi / 3):+.4f}, {R_PI * np.cos(np.pi / 3):+.4f})")
    res["mass_minus_sense"] = o_m["sense"]
    res["phi_pi3"] = dict(a=o_phi["a"], b=o_phi["b"], centre_rel_start=r_phi["c_off"].tolist())

    print("[3] width scan at theta = pi/2 (<sz> = 0)")
    sig = [0.25, 0.5, 1.0, 2.0, 5.0, 10.0]
    ws = []
    trajw = {}
    for sigma in sig:
        r = run2d(sigma, np.pi / 2)
        o = orbit_shape(r["t"], r["R"], r["v"], r["v_d"])
        an = analytic2d_shape(sigma, np.pi / 2)
        ws.append(dict(sigma=sigma, a=o["a"], b=o["b"], a_an=an["a"], b_an=an["b"], speed=o["speed"],
                       major_dir=o["major_dir"].tolist(), v_d=r["v_d"].tolist(), sense=o["sense"]))
        trajw[sigma] = r
        print(f"    sigma={sigma:5}: a={o['a'] / R_PI:.4f} R_pi (analytic {an['a'] / R_PI:.4f}), "
              f"b={o['b'] / R_PI:.4f} R_pi (analytic {an['b'] / R_PI:.4f}), fit omega {o['omega']:.3f}, "
              f"fit resid {o['rel_resid']:.3f}, major axis dir = "
              f"({o['major_dir'][0]:+.3f}, {o['major_dir'][1]:+.3f}); speed {o['speed']:.4f} c; "
              f"v_d = ({r['v_d'][0]:.4f}, {r['v_d'][1]:.4f}); grid N={r['grid'][0]}, k_N/sigma_p={r['grid'][3]:.0f}")
    res["width"] = ws
    sd = np.logspace(np.log10(0.25), np.log10(15), 30)       # below ~0.25 the orbit is a spiral, no ellipse
    an_curve = [analytic2d_shape(s_, np.pi / 2) for s_ in sd]

    # ---- figure
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
    phi_c = np.linspace(0, 2 * np.pi, 300)
    for j, th in enumerate([np.pi / 2, np.pi / 3, np.pi / 6]):
        r = traj[th]
        m = r["t"] <= np.pi
        Rs = r["R"] + r["c_off"]               # = <r>(t) - <r>(0) - v_d t : starts at the origin
        ax[0].plot(Rs[m, 0], Rs[m, 1], color=SERIES[j],
                   label=rf"$\langle\sigma_z\rangle={r['sz']:.2f}$: radius {rows[j]['a']:.3f}")
        i = np.searchsorted(r["t"], 0.3)
        ax[0].annotate("", xy=Rs[i + 3], xytext=Rs[i], arrowprops=dict(arrowstyle="->", color=SERIES[j]))
    ax[0].plot(R_PI * np.cos(phi_c), R_PI + R_PI * np.sin(phi_c), "--", color=GREY, lw=1,
               label=r"circle of radius $R_\pi=\hbar/2mc$")
    ax[0].plot(0, 0, "k.", ms=4)
    ax[0].set_aspect("equal")
    ax[0].set_xlabel(r"$\langle x\rangle - \langle x\rangle_0 - v_{d,x}t$  [$\bar\lambda_C$]")
    ax[0].set_ylabel(r"$\langle y\rangle - \langle y\rangle_0 - v_{d,y}t$  [$\bar\lambda_C$]")
    ax[0].set_title(r"Wide packet ($\sigma=5\bar\lambda_C$), one period")
    ax[0].legend(fontsize=7, loc="lower center")
    ax[0].set_ylim(-0.75, 1.15)
    for j, sigma in enumerate([0.25, 0.5, 1.0, 5.0]):
        r = trajw[sigma]
        m = r["t"] <= 2 * np.pi
        ax[1].plot(r["R"][m, 0] + r["c_off"][0], r["R"][m, 1] + r["c_off"][1], color=SERIES[j], lw=1.2, label=rf"$\sigma={sigma:g}\,\bar\lambda_C$")
    ax[1].set_aspect("equal")
    ax[1].set_xlabel(r"$\langle x\rangle - \langle x\rangle_0 - v_{d,x}t$  [$\bar\lambda_C$]")
    ax[1].set_ylabel(r"$\langle y\rangle - \langle y\rangle_0 - v_{d,y}t$  [$\bar\lambda_C$]")
    ax[1].set_title(r"$\langle\sigma_z\rangle=0$, two periods, various widths")
    ax[1].legend(fontsize=7, loc="lower center", ncol=2)
    ax[1].set_ylim(-0.75, 1.15)
    ax[2].semilogx(sd, [o["a"] / R_PI for o in an_curve], color=SERIES[0], label="major semi-axis, analytic")
    ax[2].semilogx(sd, [o["b"] / R_PI for o in an_curve], color=SERIES[1], label="minor semi-axis, analytic")
    ax[2].semilogx(sig, [w_["a"] / R_PI for w_ in ws], "o", color=SERIES[0], label="major, grid")
    ax[2].semilogx(sig, [w_["b"] / R_PI for w_ in ws], "s", color=SERIES[1], label="minor, grid")
    ax[2].axhline(1, color=GREY, ls="--", lw=1, label=r"$R_\pi$")
    ax[2].set_xlabel(r"packet width $\sigma$  [$\bar\lambda_C$]")
    ax[2].set_ylabel(r"semi-axis of fitted first-period ellipse / $R_\pi$")
    ax[2].set_title(r"Orbit size vs width ($\langle\sigma_z\rangle=0$)")
    ax[2].legend(fontsize=7)
    save(fig, "k5/zb_2d_traj.png")

    print("[4] decay of the 2D trembling (continuum radial quadrature, theta = pi/2, phi = 0)")
    dec = []
    for sigma in [1.0, 3.0]:
        sp = 1 / (2 * sigma)
        p = np.linspace(0, 12 * sp, 60001)
        w = p * np.exp(-p**2 / (2 * sp**2))
        w /= w.sum()
        E = np.sqrt(1 + p**2)
        t = np.geomspace(50 * sigma**2, 4000 * sigma**2, 400)
        # angle-averaged per-momentum precession (derived in NOTES): x-osc ~ (1 - p^2/2E^2) sin(2Et)/2E,
        # y-osc ~ -cos(2Et)/(2E^2) (+ constant offset)
        X = np.array([np.sum(w * (1 - p**2 / (2 * E**2)) * np.sin(2 * E * tt) / (2 * E)) for tt in t])
        Y = np.array([np.sum(w * -np.cos(2 * E * tt) / (2 * E**2)) for tt in t])
        env = np.hypot(X, Y)
        slope = np.polyfit(np.log(t), np.log(env), 1)[0]
        print(f"    sigma={sigma}: late-time slope of |orbit radius| = {slope:.3f} (t in [{t[0]:.0f}, {t[-1]:.0f}])")
        dec.append(dict(sigma=sigma, slope=slope))
    res["decay_slope_2d"] = dec
    (OUT / "zb2d_results.json").write_text(json.dumps(res, indent=1, default=lambda o: float(o) if np.isscalar(o) else list(o)))
    print("  data -> experiments/k5/zb/zb2d_results.json")


if __name__ == "__main__":
    main()
