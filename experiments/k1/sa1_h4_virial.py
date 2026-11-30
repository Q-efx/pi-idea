"""K1.sa1 / H4: fixed energy shares from the virial theorem, and where pi really appears.

A. U = |x|^n, n = 1, 2, 4, 6 (1D): <K>/E vs n/(n+2).  Finite-window deviation is
   exactly the boundary term:  d(xp)/dt = 2K - nU  =>  <K>_W/E - n/(n+2) = [x p]_0^W / ((n+2) E W).
B. Kepler U = -1/r in 2D, e = 0, 0.5, 0.9: <K>/E vs -1 (<U>/E vs 2);  d(r.p)/dt = 2K + U.
C. Pendulum: <K>/E = [E(k)/K(k) - (1-k^2)]/k^2, k = sin(theta0/2)  (from <K> = J/(2T)),
   Morse (D=a=m=1): <K>/E = u/(1+u), u = sqrt(1-E).  Special point k^2 = 1/2 (theta0 = 90 deg):
   Legendre's relation gives <K>/E = pi/(2 K(1/sqrt2)^2) = pi/varpi^2 (varpi = lemniscate constant).
D. Time-at-share distributions s = K/E (time-uniform samples over exactly one period):
   |x|^n -> Beta(1/2, 1/n)  [n=2: arcsine 1/(pi sqrt(s(1-s)))],
   Morse  -> CDF F(s) = (2/pi) arctan( sqrt( s / ((1-s)(1-E)) ) ).

Run: .venv/bin/python experiments/k1/sa1_h4_virial.py
"""
import sys
from pathlib import Path

import mpmath
import numpy as np
from numba import njit
from scipy import stats
from scipy.special import beta as Beta, ellipe, ellipk, gamma

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import sa1_integrators as I  # noqa: E402

CS6 = I.coefs(6)
z = np.zeros(1)


@njit(cache=True)
def run_vshape(x0, p0, h, nsteps):
    """Exact (event-driven) flow of H = p^2/2 + |x|: the force -sign(x) is piecewise constant,
    so each region is a parabola; the crossing time of x = 0 is solved in closed form.
    (A fixed-step symplectic scheme loses its order at the force jump.)"""
    xs = np.empty(nsteps + 1)
    ps = np.empty(nsteps + 1)
    x, p = x0, p0
    xs[0], ps[0] = x, p
    for i in range(1, nsteps + 1):
        rem = h
        while rem > 0.0:
            sg = np.sign(x) if x != 0.0 else np.sign(p)
            y, q = sg * x, sg * p                       # y >= 0, force on y is -1
            tau = q + np.sqrt(q * q + 2.0 * y)          # time until y returns to 0
            if tau >= rem:
                x += p * rem - 0.5 * sg * rem * rem
                p -= sg * rem
                rem = 0.0
            else:
                p -= sg * tau
                x = 0.0
                rem -= tau
        xs[i], ps[i] = x, p
    return xs, ps


def run_pow(n, par, x0, h, nsteps):
    if n == 1:
        return run_vshape(x0, 0.0, h, nsteps)
    return I.run1d(I.POW, par, x0, 0.0, h, nsteps, CS6, 1)


def simpson_mean(f, h):
    n = f.size - 1
    if n % 2:
        raise ValueError("Simpson needs an even number of intervals")
    S = f[0] + f[-1] + 4 * f[1:-1:2].sum() + 2 * f[2:-1:2].sum()
    return S / (3 * n)


# ------------------------------------------------------------------------- A: power laws
def part_A():
    print("A. U = |x|^n (1D, E = 1, start at x = -1, p = 0). Window W = 40.3 periods (non-integer on purpose).")
    print(f"   {'n':>2s} {'T':>10s} {'<K>/E':>12s} {'n/(n+2)':>9s} {'deviation':>11s} {'bound.term':>11s}"
          f" {'dev-bt':>9s} {'err.bar':>9s} {'<U>/E':>10s} {'2/(n+2)':>8s} {'W=40T dev':>10s} {'dE/E':>8s}")
    out = []
    for n in (1, 2, 4, 6):
        par = np.array([float(n), 1.0])
        T = 4 / np.sqrt(2) * Beta(1.0 / n, 0.5) / n          # 2 int_{-1}^{1} dx / sqrt(2(1-|x|^n))
        nper = 20000
        h = T / nper
        nsteps = int(round(40.3 * nper))
        nsteps += nsteps % 2
        xs, ps = run_pow(n, par, -1.0, h, nsteps)
        En = I.energy1d(I.POW, par, xs, ps)
        dE = I.max_rel_energy_error(En)
        E = 1.0
        K = 0.5 * ps ** 2
        U = np.abs(xs) ** n
        W = nsteps * h
        Km, Um = simpson_mean(K, h), simpson_mean(U, h)
        dev = Km / E - n / (n + 2)
        bt = (xs[-1] * ps[-1] - xs[0] * ps[0]) / ((n + 2) * E * W)
        bar = 2 * np.max(np.abs(xs * ps)) / ((n + 2) * E * W)
        i40 = 40 * nper
        dev40 = simpson_mean(K[:i40 + 1], h) / E - n / (n + 2)
        print(f"   {n:2d} {T:10.6f} {Km / E:12.9f} {n / (n + 2):9.6f} {dev:11.3e} {bt:11.3e}"
              f" {dev - bt:9.1e} {bar:9.1e} {Um / E:10.7f} {2 / (n + 2):8.5f} {dev40:10.1e} {dE:8.1e}")
        out.append((n, Km / E, bar, Um / E))
    par = np.array([1.0, 1.0])
    T = 4 / np.sqrt(2) * Beta(1.0, 0.5)
    xs, ps = I.run1d(I.POW, par, -1.0, 0.0, T / 20000, 20000 * 40, CS6, 1)
    print(f"   (n=1 uses the exact event-driven flow; fixed-step Yoshida-6 with the same h would give"
          f" max rel energy error {I.max_rel_energy_error(I.energy1d(I.POW, par, xs, ps)):.1e}"
          f" because the force jumps at x=0)")
    return out


# ------------------------------------------------------------------------- B: Kepler
def part_B():
    print("\nB. Kepler 2D, H = p^2/2 - 1/r, a = 1 (E = -1/2, T = 2 pi), start at aphelion. W = 20.3 periods.")
    print(f"   {'e':>4s} {'<K>/E':>12s} {'pred':>5s} {'deviation':>11s} {'bound.term':>11s} {'dev-bt':>9s}"
          f" {'err.bar':>9s} {'<U>/E':>12s} {'dE/E':>8s}")
    out = []
    for e in (0.0, 0.5, 0.9):
        nper = 100000
        T = 2 * np.pi
        h = T / nper
        nsteps = int(round(20.3 * nper))
        nsteps += nsteps % 2
        q0 = np.array([-(1 + e), 0.0])
        p0 = np.array([0.0, -np.sqrt((1 - e) / (1 + e))])
        Q, P = I.run_kepler(q0, p0, h, nsteps, CS6, 1)
        r = np.hypot(Q[:, 0], Q[:, 1])
        K = 0.5 * (P[:, 0] ** 2 + P[:, 1] ** 2)
        U = -1 / r
        En = K + U
        E = En[0]
        dE = I.max_rel_energy_error(En)
        W = nsteps * h
        Km, Um = simpson_mean(K, h), simpson_mean(U, h)
        G = Q[:, 0] * P[:, 0] + Q[:, 1] * P[:, 1]
        dev = Km / E - (-1.0)
        bt = (G[-1] - G[0]) / (E * W)          # 2<K> + <U> = [G]/W, <K> + <U> = E  =>  <K> = -E + [G]/W
        bar = 2 * np.max(np.abs(G)) / (abs(E) * W)
        print(f"   {e:4.1f} {Km / E:12.9f} {-1:5d} {dev:11.3e} {bt:11.3e} {dev - bt:9.1e} {bar:9.1e}"
              f" {Um / E:12.9f} {dE:8.1e}")
        out.append((e, Km / E, bar, Um / E))
    return out


# ------------------------------------------------------------------------- C: pendulum, Morse
def pend_share(th0):
    m = np.sin(th0 / 2) ** 2
    return (ellipe(m) / ellipk(m) - (1 - m)) / m


def morse_share(E):
    u = np.sqrt(1 - E)
    return u / (1 + u)


def one_period_mean_K(kind, x0, E, T, N=2 ** 14):
    xs, ps = I.run1d(kind, z, x0, 0.0, T / N, N, CS6, 1)
    dE = I.max_rel_energy_error(I.energy1d(kind, z, xs, ps))
    K = 0.5 * ps[:N] ** 2          # periodic: plain mean over one period = trapezoid, spectrally accurate
    return K.mean() / E, dE


def part_C():
    print("\nC. Pendulum <K>/E vs amplitude: simulation (one exact period, 2^14 steps) vs elliptic formula")
    print(f"   {'theta0':>8s} {'E':>8s} {'<K>/E sim':>14s} {'formula':>14s} {'diff':>9s} {'dE/E':>8s}")
    th = np.array([0.1, 0.5, 1.0, 1.5, np.pi / 2, 2.0, 2.5, 2.8, 3.0, 3.1, 3.14])
    pend = []
    for t0 in th:
        m = np.sin(t0 / 2) ** 2
        T = 4 * ellipk(m)
        E = 2 * m
        sh, dE = one_period_mean_K(I.PEND, -t0, E, T)
        f = pend_share(t0)
        pend.append((E, sh, f))
        print(f"   {t0:8.5f} {E:8.5f} {sh:14.11f} {f:14.11f} {sh - f:9.1e} {dE:8.1e}")
    k = np.sin(0.05 / 2)
    print(f"   small-amplitude check: formula(theta0=0.05) = {pend_share(0.05):.12f},"
          f" 1/2 - k^2/16 = {0.5 - k * k / 16:.12f}")
    with mpmath.workdps(30):
        Kl = mpmath.ellipk(mpmath.mpf(1) / 2)
        varpi = mpmath.gamma(mpmath.mpf(1) / 4) ** 2 / (2 * mpmath.sqrt(2 * mpmath.pi))
        sh90 = (mpmath.ellipe(mpmath.mpf(1) / 2) / Kl - mpmath.mpf(1) / 2) / (mpmath.mpf(1) / 2)
        print(f"   theta0 = 90 deg: formula {mpmath.nstr(sh90, 20)}")
        print(f"      pi/(2 K(1/sqrt2)^2) = {mpmath.nstr(mpmath.pi / (2 * Kl ** 2), 20)}")
        print(f"      pi/varpi^2          = {mpmath.nstr(mpmath.pi / varpi ** 2, 20)}   (varpi = {mpmath.nstr(varpi, 15)})")
        print(f"      AGM(1,sqrt2)^2/pi   = {mpmath.nstr(mpmath.agm(1, mpmath.sqrt(2)) ** 2 / mpmath.pi, 20)}")

    print("\n   Morse <K>/E vs E: simulation vs u/(1+u), u = sqrt(1-E)")
    print(f"   {'E':>6s} {'<K>/E sim':>14s} {'formula':>14s} {'diff':>9s} {'dE/E':>8s}")
    mor = []
    for E in (0.05, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99):
        T = 2 * np.pi / np.sqrt(2 * (1 - E))
        x0 = -np.log1p(np.sqrt(E))
        sh, dE = one_period_mean_K(I.MORSE, x0, E, T)
        f = morse_share(E)
        mor.append((E, sh, f))
        print(f"   {E:6.3f} {sh:14.11f} {f:14.11f} {sh - f:9.1e} {dE:8.1e}")
    return np.array(pend), np.array(mor)


# ------------------------------------------------------------------------- D: time at share
def morse_cdf(s, E):
    return 2 / np.pi * np.arctan(np.sqrt(s / ((1 - s) * (1 - E))))


def morse_pdf(s, E):
    return np.sqrt(1 - E) / (np.pi * np.sqrt(s * (1 - s)) * (1 - E + E * s))


def part_D():
    print("\nD. Time-at-share distributions (2^18 time-uniform samples over exactly one period)")
    Ns = 2 ** 18
    cases = []
    for n in (2, 4, 1):
        par = np.array([float(n), 1.0])
        T = 4 / np.sqrt(2) * Beta(1.0 / n, 0.5) / n
        xs, ps = run_pow(n, par, -1.0, T / Ns, Ns)
        dE = I.max_rel_energy_error(I.energy1d(I.POW, par, xs, ps))
        s = 0.5 * ps[:Ns] ** 2
        u = np.abs(xs[:Ns]) ** n                      # U/E, computed without cancellation
        dist = stats.beta(0.5, 1.0 / n)
        label = {2: "harmonic x²", 4: "quartic x⁴", 1: "V-shaped |x|"}[n]
        cases.append((label, s, u, dist.pdf, stats.beta(1.0 / n, 0.5).cdf, dE, f"Beta(1/2, 1/{n})"))
    Em = 0.8
    T = 2 * np.pi / np.sqrt(2 * (1 - Em))
    xs, ps = I.run1d(I.MORSE, z, -np.log1p(np.sqrt(Em)), 0.0, T / Ns, Ns, CS6, 1)
    dE = I.max_rel_energy_error(I.energy1d(I.MORSE, z, xs, ps))
    u = np.array([I.V(I.MORSE, x, z) for x in xs[:Ns]]) / Em
    cases.append((f"Morse, E={Em}", 0.5 * ps[:Ns] ** 2 / Em, u, lambda s: morse_pdf(s, Em),
                  lambda u: 2 / np.pi * np.arctan(np.sqrt(u * (1 - Em) / (1 - u))), dE, "arctan law"))

    arc = stats.beta(0.5, 0.5)
    print("   KS distance computed on u = U/E = 1 - s (KS is invariant under s -> 1-s, and u has no")
    print("   cancellation near s = 1, where the quartic density (1-s)^(-3/4) is very fat-tailed)")
    print(f"   {'case':16s} {'theory':16s} {'KS vs theory':>13s} {'KS vs arcsine':>14s} {'<s>':>10s} {'dE/E':>8s}")
    for label, s, u, pdf, cdf_u, dE, th in cases:
        uu = np.sort(u)
        Femp = np.arange(1, uu.size + 1) / uu.size
        ks = max(np.max(np.abs(Femp - cdf_u(uu))), np.max(np.abs(Femp - 1 / uu.size - cdf_u(uu))))
        ks_arc = max(np.max(np.abs(Femp - arc.cdf(uu))), np.max(np.abs(Femp - 1 / uu.size - arc.cdf(uu))))
        print(f"   {label:16s} {th:16s} {ks:13.1e} {ks_arc:14.3f} {s.mean():10.7f} {dE:8.1e}")
    print("   normalisers B(1/2,1/n) = n * int_0^1 dt/sqrt(1-t^n) of the Beta(1/2,1/n) time-at-share law:")
    varpi = gamma(0.25) ** 2 / (2 * np.sqrt(2 * np.pi))
    for n in (1, 2, 4, 6):
        print(f"     n={n}: B = {Beta(0.5, 1.0 / n):.10f}" + {1: "  (= 2, no pi)", 2: f"  (= pi = {np.pi:.10f})",
                                                             4: f"  (= 2*varpi = {2 * varpi:.10f})", 6: ""}[n])
    return cases


def main():
    style()
    A = part_A()
    B = part_B()
    pend, mor = part_C()
    D = part_D()

    # ---- figure 1: shares vs n
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    nn = np.linspace(-1.5, 7, 400)
    ax.plot(nn, nn / (nn + 2), color=SERIES[0], lw=1.4, label="virial: ⟨K⟩/E = n/(n+2)")
    ax.plot(nn, 2 / (nn + 2), color=SERIES[1], lw=1.4, label="virial: ⟨U⟩/E = 2/(n+2)")
    ax.errorbar([a[0] for a in A], [a[1] for a in A], yerr=[a[2] for a in A], fmt="o", color=SERIES[0],
                ms=5, capsize=3, label="⟨K⟩/E simulated, |x|ⁿ (1D)")
    ax.errorbar([a[0] for a in A], [a[3] for a in A], yerr=[a[2] for a in A], fmt="o", color=SERIES[1],
                ms=5, capsize=3, mfc="white", label="⟨U⟩/E simulated, |x|ⁿ (1D)")
    for i, ((e, k, bar, u), mk) in enumerate(zip(B, ("D", "s", "^"))):
        ax.errorbar([-1 + 0.12 * (i - 1)], [k], yerr=[bar], fmt=mk, color=SERIES[2], ms=5, capsize=3, mfc="none",
                    label="Kepler −1/r, ⟨K⟩/E (e = 0, 0.5, 0.9)" if i == 0 else None)
        ax.errorbar([-1 + 0.12 * (i - 1)], [u], yerr=[bar], fmt=mk, color=SERIES[3], ms=5, capsize=3, mfc="none",
                    label="Kepler −1/r, ⟨U⟩/E (e = 0, 0.5, 0.9)" if i == 0 else None)
    ax.text(-0.75, -1.05, "◇ e=0  □ e=0.5  △ e=0.9\n(offset sideways for visibility)", fontsize=7, color="#666666",
            va="center")
    ax.set_xlabel("power n in U ∝ rⁿ   (Kepler: n = −1)")
    ax.set_ylabel("time-averaged share of the total energy E")
    ax.set_ylim(-1.4, 2.4)
    ax.axhline(0, color="#999999", lw=0.6)
    ax.set_title("H4: virial shares are fixed rationals set by n")
    ax.legend(fontsize=7.5, loc="upper right")
    save(fig, "k1/sa1_h4_shares.png")

    # ---- figure 2: pendulum & Morse share vs energy
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    tt = np.linspace(1e-4, np.pi - 1e-9, 600)
    ax.plot(2 * np.sin(tt / 2) ** 2 / 2, pend_share(tt), color=SERIES[0], lw=1.4,
            label="pendulum: [E(k)/K(k) − k′²]/k²")
    ax.plot(pend[:, 0] / 2, pend[:, 1], "o", color=SERIES[0], ms=5, label="pendulum simulated")
    EE = np.linspace(0, 0.99999, 400)
    ax.plot(EE, morse_share(EE), color=SERIES[1], lw=1.4, label="Morse: u/(1+u), u = √(1−E)")
    ax.plot(mor[:, 0], mor[:, 1], "s", color=SERIES[1], ms=5, label="Morse simulated")
    ax.axhline(0.5, color="#999999", lw=0.8, ls="--", label="harmonic 1/2")
    ax.plot([0.5], [np.pi / (gamma(0.25) ** 2 / (2 * np.sqrt(2 * np.pi))) ** 2], "*", color=SERIES[6], ms=10,
            label="θ0 = 90°: π/ϖ² = 0.45695")
    ax.set_xlabel("E / E_separatrix   (pendulum: E/2, Morse: E/D)")
    ax.set_ylabel("time-averaged kinetic share ⟨K⟩/E")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 0.55)
    ax.set_title("H4: beyond power laws the share drifts with amplitude")
    ax.legend(fontsize=7.5, loc="lower left")
    save(fig, "k1/sa1_h4_pendulum_morse.png")

    # ---- figure 3: time-at-share histograms
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True)
    sg = np.linspace(1e-4, 1 - 1e-4, 800)
    bins = np.linspace(0, 1, 41)
    for ax, (label, s, u, pdf, cdf_u, dE, th) in zip(axes, D):
        dens, _ = np.histogram(s, bins=bins, density=True)
        ax.stairs(dens, bins, fill=True, color=SERIES[0], alpha=0.35, label="simulation (time spent)")
        ax.plot(sg, pdf(sg), color=SERIES[0], lw=1.5, label=f"theory: {th}")
        ax.plot(sg, stats.beta(0.5, 0.5).pdf(sg), color=SERIES[1], lw=1.2, ls="--",
                label="arcsine 1/(π√(s(1−s)))")
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("kinetic share s = K/E")
        ax.set_ylim(0, 4.5)
        ax.legend(fontsize=7, loc="upper center")
    axes[0].set_ylabel("fraction of time per unit share")
    fig.suptitle("H4: time spent at each share. π is the arcsine normaliser: uniform phase on a half circle",
                 y=1.03, fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k1/sa1_h4_time_at_share.png")


if __name__ == "__main__":
    main()
