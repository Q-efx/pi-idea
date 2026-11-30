"""K1.sa1 / H1: does the kinetic/potential split s(t) = K/E repeat every half period?

For each 1D oscillator (mass 1) we
  * get the period T of x(t) from an exact formula and from quadrature, and
    measure it from the simulation (returns to the left turning point),
  * integrate exactly two periods with Yoshida-6 (2^14 steps per period),
  * compute D(tau) = max_t |s(t+tau) - s(t)| for tau = T/2 and T,
  * compute A_odd = sum_{n odd}|c_n|^2 / sum_{n>=1}|c_n|^2 of the Fourier series
    of s(t) in harmonics of 2 pi/T  (A_odd = 0  <=>  split period T/2),
  * check the time-reversal property K(T/2+u) = K(T/2-u) that every libration has,
  * compare with exact trajectories where they exist.

Run: .venv/bin/python experiments/k1/sa1_h1_split.py
"""
import sys
from pathlib import Path

import numpy as np
import mpmath
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import sa1_integrators as I  # noqa: E402

NPER = 2 ** 14          # steps per period (FFT length)
CS6 = I.coefs(6)


# ----------------------------------------------------------------------------- helpers
def turning_points(kind, par, E, lo=-50.0, hi=50.0):
    """Turning points x_- < 0 < x_+ of a single well with minimum V(0)=0,
    searched inside the bracket [lo, hi] (pass the separatrix bracket for periodic V)."""
    f = lambda x: I.V(kind, x, par) - E
    return (brentq(f, lo, 0.0, xtol=1e-300, rtol=1e-15),
            brentq(f, 0.0, hi, xtol=1e-300, rtol=1e-15))


def V_mp(kind, x, par):
    """mpmath version of the potentials (for high-precision period quadrature)."""
    mp = mpmath
    if kind == I.HARM:
        return par[0] * x * x / 2
    if kind == I.PEND:
        return 2 * mp.sin(x / 2) ** 2
    if kind == I.POW:
        return par[1] * abs(x) ** par[0]
    if kind == I.MORSE:
        return (-mp.expm1(-x)) ** 2
    if kind == I.TODA:
        return mp.expm1(x) - x
    if kind == I.PIECE:
        return (par[0] if x < 0 else par[1]) * x * x / 2
    if kind == I.TANH2:
        return mpmath.tanh(x) ** 2
    raise ValueError(kind)


def T_quadrature(kind, par, E, lo=-50.0, hi=50.0):
    """T = 2 int_{x_-}^{x_+} dx / sqrt(2(E - V)), tanh-sinh quadrature at 30 digits
    (endpoint singularities are integrable; the bottom x=0 is a split point)."""
    with mpmath.workdps(30):
        par_mp = [mpmath.mpf(float(v)) for v in par]
        Em = mpmath.mpf(E)
        a0, b0 = turning_points(kind, par, E, lo, hi)
        f = lambda x: V_mp(kind, x, par_mp) - Em
        a = mpmath.findroot(f, mpmath.mpf(a0))
        b = mpmath.findroot(f, mpmath.mpf(b0))
        g = lambda x: 1 / mpmath.sqrt(2 * (Em - V_mp(kind, x, par_mp)))
        val = mpmath.quad(g, [a, 0, b])
        return float(2 * val)


def T_measured(kind, par, x0, p0, Tref, nper=20, rotating=False):
    """Period from successive returns: p crossing 0 upward (libration, start at x_-)
    or theta crossing multiples of 2 pi (rotation). Cubic Hermite interpolation."""
    n = 4096
    h = Tref / n
    xs, ps = I.run1d(kind, par, x0, p0, h, n * nper + n // 2, CS6, 1)
    if rotating:
        y = xs - 2 * np.pi * np.floor(xs[0] / (2 * np.pi))   # unwrap reference
        f, df = y, ps
        times = []
        for j in range(1, nper + 1):
            target = 2 * np.pi * j
            i = np.searchsorted(y, target) - 1
            times.append(hermite_root(f[i] - target, f[i + 1] - target, df[i], df[i + 1], h) + i * h)
    else:
        f = ps
        df = np.array([I.F(kind, x, par) for x in xs])
        idx = np.where((f[:-1] < 0) & (f[1:] >= 0))[0]
        times = [hermite_root(f[i], f[i + 1], df[i], df[i + 1], h) + i * h for i in idx]
    times = np.array(times)
    k = np.arange(times.size)
    return np.polyfit(k, times, 1)[0]


def hermite_root(f0, f1, d0, d1, h):
    """Root in [0,h] of the cubic Hermite interpolant through (0,f0,d0), (h,f1,d1)."""
    def H(s):
        u = s / h
        h00 = 2 * u ** 3 - 3 * u ** 2 + 1
        h10 = u ** 3 - 2 * u ** 2 + u
        h01 = -2 * u ** 3 + 3 * u ** 2
        h11 = u ** 3 - u ** 2
        return h00 * f0 + h10 * h * d0 + h01 * f1 + h11 * h * d1
    if f0 == 0.0:
        return 0.0
    return brentq(H, 0.0, h, xtol=1e-18)


def a_odd(s_one_period):
    c = np.fft.rfft(s_one_period) / s_one_period.size
    pw = np.abs(c[1:s_one_period.size // 2]) ** 2      # harmonics n = 1 .. N/2-1
    return pw[0::2].sum() / pw.sum(), pw


# ----------------------------------------------------------------------------- cases
def piecewise_exact_s(t, k1, k2):
    """s(t) for V = k1 x^2/2 (x<0), k2 x^2/2 (x>0), start at left turning point."""
    w1, w2 = np.sqrt(k1), np.sqrt(k2)
    T = np.pi / w1 + np.pi / w2
    t = np.mod(t, T)
    t1 = np.pi / (2 * w1)
    t2 = t1 + np.pi / w2
    return np.where(t < t1, np.sin(w1 * t) ** 2,
                    np.where(t < t2, np.cos(w2 * (t - t1)) ** 2, np.cos(w1 * (t - t2)) ** 2))


def build_cases():
    cases = []
    z = np.zeros(1)
    cases.append(dict(name="harmonic x²/2", short="harmonic", kind=I.HARM, par=np.array([1.0]), E=0.5,
                      Tex=2 * np.pi, sym=True,
                      xex=lambda t: -np.cos(t)))
    for th0 in (0.1, 2.5, 3.1):
        k = np.sin(th0 / 2)
        m = k * k

        def xex(t, k=k, m=m):
            sn, cn, dn, _ = ellipj(t, m)
            return -2 * np.arcsin(k * cn / dn)
        cases.append(dict(name=f"pendulum θ0={th0}", short=f"pendulum θ0={th0}", kind=I.PEND, par=z,
                          E=1 - np.cos(th0), Tex=4 * ellipk(m), sym=True, xex=xex, br=(-np.pi, np.pi)))

    def xq(t):
        sn, cn, dn, _ = ellipj(t, 0.5)
        return -cn
    cases.append(dict(name="quartic x⁴/4", short="quartic", kind=I.POW, par=np.array([4.0, 0.25]), E=0.25,
                      Tex=4 * ellipk(0.5), sym=True, xex=xq))
    Em = 0.5
    eps, wm = np.sqrt(Em), np.sqrt(2 * (1 - Em))
    cases.append(dict(name=f"Morse (1−e⁻ˣ)², E={Em}", short="Morse", kind=I.MORSE, par=z, E=Em,
                      Tex=2 * np.pi / wm, sym=False,
                      xex=lambda t: np.log((1 - eps * np.cos(wm * t)) / (1 - eps ** 2))))
    cases.append(dict(name="Toda eˣ−1−x, E=0.5", short="Toda", kind=I.TODA, par=z, E=0.5,
                      Tex=None, sym=False, xex=None))
    k1, k2 = 1.0, 4.0
    cases.append(dict(name="piecewise k₁=1, k₂=4", short="piecewise 1|4", kind=I.PIECE, par=np.array([k1, k2]),
                      E=0.5, Tex=np.pi / np.sqrt(k1) + np.pi / np.sqrt(k2), sym=False,
                      xex=None, s_exact=lambda t: piecewise_exact_s(t, k1, k2)))
    return cases


def main():
    style()
    cases = build_cases()
    rows = []
    curves = {}
    print("H1: split period vs motion period (mass 1, Yoshida-6, %d steps/period)" % NPER)
    hdr = (f"{'case':28s} {'E':>6s} {'T_ref':>12s} {'T_quad-T_ex':>11s} {'T_sim/T-1':>10s} "
           f"{'D(T/2)':>9s} {'D(T)':>9s} {'A_odd':>10s} {'split':>5s} {'TR-resid':>9s} {'dE/E':>8s} {'|x-x_ex|':>9s}")
    print(hdr)
    for c in cases:
        kind, par, E = c["kind"], c["par"], c["E"]
        br = c.get("br", (-50.0, 50.0))
        xm, xp = turning_points(kind, par, E, *br)
        Tq = T_quadrature(kind, par, E, *br)
        T = c["Tex"] if c["Tex"] is not None else Tq
        Tsim = T_measured(kind, par, xm, 0.0, T)
        h = T / NPER
        xs, ps = I.run1d(kind, par, xm, 0.0, h, 2 * NPER, CS6, 1)
        En = I.energy1d(kind, par, xs, ps)
        dE = I.max_rel_energy_error(En)
        s = 0.5 * ps ** 2 / E
        if "s_exact" in c:          # piecewise: use the exact solution for the Fourier analysis
            s_num = s
            s = c["s_exact"](np.arange(2 * NPER + 1) * h)
            c["num_vs_exact"] = np.max(np.abs(s_num - s))
        D_half = np.max(np.abs(s[NPER // 2:NPER // 2 + NPER] - s[:NPER]))
        D_full = np.max(np.abs(s[NPER:2 * NPER] - s[:NPER]))
        A, pw = a_odd(s[:NPER])
        j = np.arange(NPER // 2)
        tr = np.max(np.abs(s[NPER // 2 + j] - s[NPER // 2 - j]))   # K(T/2+u) = K(T/2-u)
        xerr = np.nan
        if c["xex"] is not None:
            xerr = np.max(np.abs(xs - c["xex"](np.arange(2 * NPER + 1) * h)))
        split = "T/2" if D_half < 1e-8 else ("T" if D_full < 1e-8 else "?")
        Tq_diff = Tq - T if c["Tex"] is not None else np.nan
        print(f"{c['name']:28s} {E:6.3f} {T:12.9f} {Tq_diff:11.1e} {Tsim / T - 1:10.1e} "
              f"{D_half:9.2e} {D_full:9.2e} {A:10.3e} {split:>5s} {tr:9.1e} {dE:8.1e} {xerr:9.1e}")
        if "num_vs_exact" in c:
            print(f"    (piecewise: integrator s vs exact s max diff {c['num_vs_exact']:.1e};"
                  f" kink in V'' limits the S6 order)")
        rows.append((c["short"], A, split))
        curves[c["short"]] = (np.arange(2 * NPER + 1) / NPER, s, A, split, c["name"])

    # rotating pendulum (bonus): theta increases forever, period = one rotation
    Er = 2.5
    m = 2.0 / Er
    Trot = 4 * ellipk(m) / np.sqrt(2 * Er)
    Tq = quad(lambda th: 1 / np.sqrt(2 * (Er - 1 + np.cos(th))), 0, 2 * np.pi, epsabs=0, epsrel=1e-13)[0]
    p0 = np.sqrt(2 * Er)
    Tsim = T_measured(I.PEND, np.zeros(1), 0.0, p0, Trot, rotating=True)
    h = Trot / NPER
    xs, ps = I.run1d(I.PEND, np.zeros(1), 0.0, p0, h, 2 * NPER, CS6, 1)
    dE = I.max_rel_energy_error(I.energy1d(I.PEND, np.zeros(1), xs, ps))
    s = 0.5 * ps ** 2 / Er
    D_half = np.max(np.abs(s[NPER // 2:NPER // 2 + NPER] - s[:NPER]))
    D_full = np.max(np.abs(s[NPER:2 * NPER] - s[:NPER]))
    A, pw = a_odd(s[:NPER])
    split = "T/2" if D_half < 1e-8 else ("T" if D_full < 1e-8 else "?")
    print(f"{'rotating pendulum E=2.5':28s} {Er:6.3f} {Trot:12.9f} {Tq - Trot:11.1e} {Tsim / Trot - 1:10.1e} "
          f"{D_half:9.2e} {D_full:9.2e} {A:10.3e} {split:>5s} {'(n/a)':>9s} {dE:8.1e} {'':>9s}")
    curves["rotating pendulum"] = (np.arange(2 * NPER + 1) / NPER, s, A, split, "rotating pendulum, E=2.5")

    print("\n  D(tau) = max_t |s(t+tau)-s(t)|; TR-resid = max_u |s(T/2+u)-s(T/2-u)| (time reversal);")
    print("  T_ref = exact formula (Toda: 30-digit quadrature); T_sim from 20 returns to the left turning point;\n  dE/E = max relative energy error;")
    print("  |x-x_ex| = max deviation from the exact solution (Jacobi cn/cd, Morse closed form).")

    # ---------------------------------------------------------------- shear pairs
    # Same width function x_R(V) - x_L(V) => same T(E) at every E (Abel inversion),
    # but only the mirror-symmetric member has split period T/2.
    print("\nShear pairs: identical period T(E), one symmetric, one not")
    print(f"  {'potential':36s} {'E':>5s} {'T_quad':>12s} {'A_odd':>10s} {'D(T/2)':>9s} {'dE/E':>8s}")
    pairs = [("piecewise k1=1,k2=4", I.PIECE, np.array([1.0, 4.0])),
             ("harmonic k=16/9 (symmetric partner)", I.HARM, np.array([16.0 / 9.0])),
             ("Morse (1-e^-x)^2", I.MORSE, np.zeros(1)),
             ("tanh^2 x (symmetric partner)", I.TANH2, np.zeros(1))]
    for E in (0.2, 0.8):
        for name, kind, par in pairs:
            xm, xp = turning_points(kind, par, E)
            T = T_quadrature(kind, par, E)
            xs, ps = I.run1d(kind, par, xm, 0.0, T / NPER, 2 * NPER, CS6, 1)
            dE = I.max_rel_energy_error(I.energy1d(kind, par, xs, ps))
            s = 0.5 * ps ** 2 / E
            A, _ = a_odd(s[:NPER])
            D_half = np.max(np.abs(s[NPER // 2:NPER // 2 + NPER] - s[:NPER]))
            print(f"  {name:36s} {E:5.2f} {T:12.9f} {A:10.3e} {D_half:9.2e} {dE:8.1e}")
    print("  (Morse/tanh^2 exact: T = 2 pi / sqrt(2(1-E)); piecewise/harmonic: T = 3 pi/2)")

    # ---------------------------------------------------------------- figure
    order = ["harmonic", "pendulum θ0=2.5", "pendulum θ0=3.1", "quartic",
             "Morse", "Toda", "piecewise 1|4", "rotating pendulum"]
    fig, axes = plt.subplots(2, 4, figsize=(12, 5.2), sharex=True, sharey=True)
    for ax, key in zip(axes.flat, order):
        u, s, A, split, name = curves[key]
        n = NPER
        ax.plot(u[:2 * n], s[:2 * n], color=SERIES[0], lw=1.6, label="s(t) = K/E")
        sh = np.concatenate([s[n // 2:2 * n], s[1:n // 2 + 1]])   # s(t+T/2), periodic wrap
        ax.plot(u[:2 * n], sh[:2 * n], color=SERIES[1], lw=1.3, ls="--", label="s(t + T/2)")
        ttl = f"{name}\nA_odd = {A:.1e} · split period {split}" if A > 1e-12 else \
            f"{name}\nA_odd < 1e-12 · split period {split}"
        ax.set_title(ttl, fontsize=8.5)
        ax.set_xlim(0, 2)
        ax.set_ylim(-0.03, 1.05)
    for ax in axes[1]:
        ax.set_xlabel("t / T  (T = period of the motion)")
    for ax in axes[:, 0]:
        ax.set_ylabel("kinetic share s = K/E")
    h_, l_ = axes[0, 0].get_legend_handles_labels()
    fig.legend(h_, l_, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.03), fontsize=9)
    fig.suptitle("H1: the energy split repeats every half period only for mirror-symmetric orbits", y=1.08,
                 fontsize=11, fontweight="bold")
    fig.tight_layout()
    save(fig, "k1/sa1_h1_split.png")


if __name__ == "__main__":
    main()
