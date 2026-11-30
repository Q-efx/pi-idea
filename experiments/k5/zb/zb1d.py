"""K5.sa1 / H1 - 1D free Dirac Zitterbewegung: frequency, amplitude vs width / mixing / momentum, decay.

H = sigma_x p + sigma_z, hbar = m = c = 1 (lambda_C-bar = 1, R_pi = 1/2, ZB period pi).
psi(x,0) = Gaussian(position std sigma, mean momentum p0) x chi(theta) = (cos th/2, sin th/2).

Definitions used for "measured" quantities (all from the simulated state, no fit to the theory):
  drift v_d and centre offset   exact per-k split of <v> into its non-oscillating part
                                (Bloch vector component along n_k), from the grid state psi_k(0)
  X(t) = <x>(t) - <x>(0) - c_off - v_d t     the trembling part of <x>
  A    = (max X - min X)/2 over the first ZB period t in [0, pi]
  omega_zc                      angular frequency from zero crossings of <v> - v_d (first 3 periods)
  omega_peak                    peak of |FFT(<v> - v_d)| over a long window (Hann, zero padded)
  envelope                      sqrt(X^2 + (dX/dt / 2)^2)
<x>(t) is computed from |psi(x,t)|^2 on the grid (exact k-space propagator; the split-step solver
is used for the time-trace figure and compared there). For long time series the per-k Bloch formula
is used, which agrees with the grid <x> to 1e-14 (zb1d_checks.py).

Run from the project root:  .venv/bin/python experiments/k5/zb/zb1d.py
"""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from zbcore import (SERIES, Grid1D, R_PI, analytic_1d, bloch_decomposition_1d, chi, evolve_exact_1d,
                    first_period_amplitude, mean_v, mean_x, packet1d, save, si_units, split_step_1d,
                    style, to_k, to_x, x_from_decomposition)

OUT = Path(__file__).resolve().parent
GREY = "#666666"


def grid_run(sigma, p0, theta, t, use_fft_x=True, t_grid=None):
    """Exact grid propagation. Returns dict with x(t), v(t), X(t), v_d, ..."""
    g = Grid1D.for_packet(sigma, p0, t.max() if t_grid is None else t_grid)
    psi0 = packet1d(g, sigma, p0, chi(theta))
    pk = to_k(psi0)
    dec = bloch_decomposition_1d(pk, g.k)
    if use_fft_x:
        xs, vs = [], []
        for tt in t:
            ps = to_x(evolve_exact_1d(pk, g.k, tt))
            xs.append(mean_x(ps, g))
            vs.append(mean_v(ps, g))
        x, v = np.array(xs), np.array(vs)
    else:
        keep = dec["w"] > 1e-20 * dec["w"].max()          # drop k with negligible weight (speed only)
        dec = {k_: (v_[keep] if np.ndim(v_) else v_) for k_, v_ in dec.items()}
        x0 = mean_x(psi0, g)
        x = np.empty(t.size)
        for i in range(0, t.size, 512):
            x[i:i + 512] = x0 + x_from_decomposition(dec, t[i:i + 512])
        v = np.empty(t.size)
        for i in range(0, t.size, 512):
            ph = 2 * np.outer(t[i:i + 512], dec["E"])
            v[i:i + 512] = dec["v_d"] + (np.cos(ph) * dec["B"] + np.sin(ph) * dec["C"]) @ dec["w"]
    X = x - x[0] - dec["c_off"] - dec["v_d"] * t
    return dict(t=t, x=x, v=v, X=X, v_d=dec["v_d"], c_off=dec["c_off"], grid=(g.L, g.N, g.dx))


def zero_cross_omega(t, y):
    s = np.sign(y)
    idx = np.where(s[:-1] * s[1:] < 0)[0]
    if idx.size < 3:
        return np.nan
    tc = t[idx] - y[idx] * (t[idx + 1] - t[idx]) / (y[idx + 1] - y[idx])
    slope = np.polyfit(np.arange(tc.size), tc, 1)[0]
    return np.pi / slope


def peak_omega(t, y, pad=16):
    """Spectral density of a signal that starts at t = 0 (one-sided cosine transform with a
    half-cosine taper that is 1 at t = 0 and 0 at t = T). For y = sum_j B_j cos(w_j t) this is
    sum_j B_j delta(w - w_j) convolved with a narrow kernel; the peak is refined by a parabola."""
    T = t[-1] - t[0]
    w = np.cos(0.5 * np.pi * (t - t[0]) / T) ** 2
    n = t.size
    F = np.real(np.fft.rfft(y * w, n=pad * n))      # = sum y w cos(omega t) (since t starts at 0)
    om = 2 * np.pi * np.fft.rfftfreq(pad * n, d=t[1] - t[0])
    i = np.argmax(F[1:]) + 1
    a, b, c = F[i - 1], F[i], F[i + 1]
    d = 0.5 * (a - c) / (a - 2 * b + c)
    return om[i] + d * (om[1] - om[0]), om, F


# ------------------------------------------------------------------------------------------------
def part_a_time_traces(res):
    """<x>(t) for a few widths, split-step solver, theta = pi/2 (equal +/- mix at rest), p0 = 0."""
    print("[A] time traces (split-step, dt = pi/1600)")
    T = 4 * np.pi
    nst = 6400
    dt = T / nst
    widths = [0.1, 0.3, 1.0, 10.0]
    traces = []
    for sigma in widths:
        g = Grid1D.for_packet(sigma, 0.0, T)
        psi0 = packet1d(g, sigma, 0.0, chi(np.pi / 2))
        _, obs = split_step_1d(psi0, g, dt, nst, record_every=10, observe=lambda p: mean_x(p, g))
        t = np.concatenate([[0.0], dt * 10 * np.arange(1, len(obs) + 1)])
        x = np.concatenate([[mean_x(psi0, g)], obs])
        ex = grid_run(sigma, 0.0, np.pi / 2, t)
        err = np.max(np.abs(x - ex["x"]))
        X = x - x[0] - ex["c_off"] - ex["v_d"] * t
        A = first_period_amplitude(t, X)
        print(f"    sigma={sigma:5}: grid L={g.L:.0f}, N={g.N}; max|x_split - x_exact| = {err:.1e}; "
              f"v_d = {ex['v_d']:.4f} c; A_1st period = {A:.4f} = {A / R_PI:.4f} R_pi")
        traces.append((sigma, t, x, X, ex["v_d"]))
        res["A_traces"].append(dict(sigma=sigma, split_vs_exact=err, v_d=ex["v_d"], A=A))
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    for j, (sigma, t, x, X, vd) in enumerate(traces):
        ax[0].plot(t / np.pi, x, color=SERIES[j], label=rf"$\sigma={sigma:g}\,\bar\lambda_C$ ($v_d={vd:.2f}c$)")
        ax[1].plot(t / np.pi, X, color=SERIES[j], label=rf"$\sigma={sigma:g}\,\bar\lambda_C$")
    ax[0].set_ylabel(r"$\langle x\rangle$  [$\bar\lambda_C=\hbar/mc$]")
    ax[0].set_title(r"$\langle x\rangle(t)$, equal $\pm mc^2$ mix at rest ($\theta=\pi/2$)")
    ax[1].axhline(R_PI, color=GREY, ls="--", lw=1, label=r"$\pm R_\pi=\pm\hbar/2mc$")
    ax[1].axhline(-R_PI, color=GREY, ls="--", lw=1)
    for n in range(1, 5):
        for a in ax:
            a.axvline(n, color=GREY, ls=":", lw=0.8)
    ax[1].set_ylabel(r"$\langle x\rangle - \langle x\rangle_0 - v_d t$  [$\bar\lambda_C$]")
    ax[1].set_title(r"Trembling part; dotted: period $\pi\hbar/mc^2$ ($\omega=2mc^2/\hbar$)")
    for a in ax:
        a.set_xlabel(r"$t$  [$\pi\hbar/mc^2$ = one ZB period]")
        a.legend(loc="upper left")
    ax[1].set_ylim(-0.62, 1.0)
    ax[1].legend(loc="upper right", ncol=3, fontsize=7)
    save(fig, "k5/zb_1d_xt.png")


def part_b_width_scan(res):
    print("[B] width scan, theta = pi/2, p0 = 0")
    sig = np.logspace(np.log10(0.05), np.log10(50), 19)
    t = np.linspace(0, 6 * np.pi, 6 * 128 + 1)
    rows = []
    for sigma in sig:
        r = grid_run(sigma, 0.0, np.pi / 2, t)
        A = first_period_amplitude(t, r["X"])
        om = zero_cross_omega(t, r["v"] - r["v_d"])
        rows.append((sigma, A, om, r["v_d"]))
        print(f"    sigma={sigma:8.4f}  A = {A / R_PI:.5f} R_pi   omega_zc(0..6pi) = {om:.5f}   v_d = {r['v_d']:.5f}"
              f"   grid N={r['grid'][1]}, dx={r['grid'][2]:.4f}")
    rows = np.array(rows)
    # analytic (continuum) curve with the same amplitude definition, plus closed-form limits
    sd = np.logspace(np.log10(0.03), np.log10(80), 120)
    tA = np.linspace(0, np.pi, 513)
    A_an, invE3 = [], []
    for s in sd:
        an = analytic_1d(tA, s, 0.0, np.pi / 2, n=40001)
        A_an.append(first_period_amplitude(tA, an["X"]))
        invE3.append(an["invE3"])
    A_an, invE3 = np.array(A_an), np.array(invE3)
    # narrow-packet universal shape: X(t) -> |g(0)|^2 F(t),  F(t) = int sin(2Et)/(2E^3) dp
    pp = np.linspace(-400, 400, 400001)
    E = np.sqrt(1 + pp**2)
    F = np.array([np.trapezoid(np.sin(2 * E * tt) / (2 * E**3), pp) for tt in tA])
    kappa = (2 / np.sqrt(2 * np.pi)) * 0.5 * np.ptp(F) / R_PI     # A/R_pi = kappa * sigma
    print(f"    narrow-packet limit: A -> kappa * sigma * R_pi with kappa = {kappa:.4f} "
          f"(initial-amplitude estimate R_pi <E^-3> -> {4 / np.sqrt(2 * np.pi):.4f} sigma R_pi)")
    rel = np.interp(np.log(rows[:, 0]), np.log(sd), A_an)
    print(f"    max |A_grid - A_continuum| / R_pi = {np.max(np.abs(rows[:, 1] - rel)) / R_PI:.2e}")
    for s0 in [0.1, 0.5, 1.0, 2.0, 10.0]:
        wl = f"{1 - 3 / (8 * s0**2):.4f}" if s0 >= 2 else "n/a (sigma < 2)"
        print(f"    continuum A({s0}) = {np.interp(np.log(s0), np.log(sd), A_an) / R_PI:.4f} R_pi, "
              f"<E^-3> = {np.interp(np.log(s0), np.log(sd), invE3):.4f}, wide-limit 1 - 3/(8 s^2) = {wl}")
    res["B_width"] = dict(sigma=rows[:, 0].tolist(), A_over_Rpi=(rows[:, 1] / R_PI).tolist(),
                          omega_zc=rows[:, 2].tolist(), v_d=rows[:, 3].tolist(), kappa=kappa)
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.loglog(sd, A_an / R_PI, color=SERIES[0], label="analytic (per-momentum precession, same definition)")
    ax.loglog(sd, invE3, "--", color=SERIES[1], label=r"initial-amplitude estimate $\langle (mc^2/E)^3\rangle$")
    ax.loglog(sd, kappa * sd, ":", color=SERIES[2], label=rf"narrow limit ${kappa:.2f}\,\sigma/\bar\lambda_C$")
    ax.loglog(rows[:, 0], rows[:, 1] / R_PI, "o", color=SERIES[3], ms=5, label="measured (grid simulation)")
    ax.axhline(1.0, color=GREY, lw=1, ls="-.", label=r"$R_\pi=\hbar/2mc$")
    ax.set_ylim(0.02, 2)
    ax.set_xlabel(r"packet width $\sigma$  [$\bar\lambda_C$]")
    ax.set_ylabel(r"first-period ZB amplitude / $R_\pi$")
    ax.set_title(r"ZB amplitude vs packet width ($\theta=\pi/2$, $p_0=0$)")
    ax.legend(loc="lower right")
    save(fig, "k5/zb_1d_amp_vs_width.png")


def part_c_theta_p0(res):
    print("[C] mixing-angle scan (sigma = 10, p0 = 0) and momentum scan (sigma = 10)")
    sigma = 10.0
    t = np.linspace(0, 2 * np.pi, 513)
    ths = np.linspace(0, np.pi, 13)
    Ath = []
    for th in ths:
        r = grid_run(sigma, 0.0, th, t)
        Ath.append(first_period_amplitude(t, r["X"]))
    Ath = np.array(Ath)
    dev = np.max(np.abs(Ath - R_PI * np.abs(np.sin(ths)) * (1 - 3 / (8 * sigma**2))))
    print(f"    theta scan: max |A - R_pi |sin th| (1 - 3/(8 sigma^2))| = {dev:.2e}")
    p0s = np.linspace(0, 3, 13)
    out = {}
    for th, lab in [(np.pi / 2, "pi/2"), (0.0, "0"), (np.pi / 4, "pi/4")]:
        Ap, omz, vd = [], [], []
        for p0 in p0s:
            E0 = np.sqrt(1 + p0**2)
            tt = np.linspace(0, 3 * np.pi / E0, 769)     # 3 periods at frequency 2E0
            r = grid_run(sigma, p0, th, tt)
            Ap.append(first_period_amplitude(tt, r["X"], T=np.pi / E0))
            omz.append(zero_cross_omega(tt, r["v"] - r["v_d"]))
            vd.append(r["v_d"])
        Ap, omz = np.array(Ap), np.array(omz)
        E0 = np.sqrt(1 + p0s**2)
        pred = np.abs(np.sin(th) - p0s * np.cos(th)) / (2 * E0**3)
        okm = pred > 0.05 * R_PI                         # frequency only meaningful where there is trembling
        print(f"    theta={lab:5}: max|A - |sin th - p0 cos th|/(2E0^3)| = {np.max(np.abs(Ap - pred)):.2e};"
              f"  max|omega_zc/(2E0) - 1| (where A_pred > 0.05 R_pi) = {np.nanmax(np.abs(omz[okm] / (2 * E0[okm]) - 1)):.2e}")
        for p0, a, o, v in zip(p0s[::3], Ap[::3], omz[::3], np.array(vd)[::3]):
            print(f"        p0={p0:.2f}: A={a / R_PI:.4f} R_pi, omega={o:.4f} (2E0={2 * np.sqrt(1 + p0**2):.4f}), v_d={v:.4f}")
        out[lab] = dict(A=Ap, om=omz, pred=pred)
    res["C"] = dict(theta=ths.tolist(), A_theta_over_Rpi=(Ath / R_PI).tolist(), theta_maxdev=dev,
                    p0=p0s.tolist(), **{f"A_p0_theta_{k}": (v["A"] / R_PI).tolist() for k, v in out.items()},
                    **{f"omega_p0_theta_{k}": v["om"].tolist() for k, v in out.items()})
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 3.9))
    fig.suptitle(r"Wide packet $\sigma=10\,\bar\lambda_C$", y=1.02, fontsize=10)
    thd = np.linspace(0, np.pi, 200)
    ax[0].plot(thd / np.pi, np.abs(np.sin(thd)), color=SERIES[0], label=r"$|\sin\theta|$")
    ax[0].plot(ths / np.pi, Ath / R_PI, "o", color=SERIES[3], label="measured")
    ax[0].set_xlabel(r"mixing angle $\theta$  [$\pi$]")
    ax[0].set_ylabel(r"ZB amplitude / $R_\pi$")
    ax[0].set_title(r"Amplitude vs mixing ($p_0=0$)")
    ax[0].legend()
    pd = np.linspace(0, 3, 200)
    Ed = np.sqrt(1 + pd**2)
    for j, (lab, th) in enumerate([("pi/2", np.pi / 2), ("0", 0.0), ("pi/4", np.pi / 4)]):
        tl = {"pi/2": r"\pi/2", "0": "0", "pi/4": r"\pi/4"}[lab]
        ax[1].plot(pd, np.abs(np.sin(th) - pd * np.cos(th)) / (2 * Ed**3) / R_PI, color=SERIES[j],
                   label=rf"$\theta={tl}$: $|\sin\theta-p_0\cos\theta|/(2E_0^3)$")
        ax[1].plot(p0s, out[lab]["A"] / R_PI, "o", color=SERIES[j], ms=4)
    ax[1].set_xlabel(r"mean momentum $p_0$  [$mc$]")
    ax[1].set_ylabel(r"ZB amplitude / $R_\pi$")
    ax[1].set_title(r"Amplitude vs momentum (dots: measured)")
    ax[1].legend(fontsize=7)
    ax[2].plot(pd, 2 * Ed, color=SERIES[0], label=r"$2E_{p_0}/\hbar$")
    ax[2].axhline(2, color=GREY, ls="--", lw=1, label=r"$2mc^2/\hbar$")
    ax[2].plot(p0s, out["pi/2"]["om"], "o", color=SERIES[3], ms=5, label=r"measured, $\theta=\pi/2$")
    ax[2].plot(p0s[1:], out["0"]["om"][1:], "x", color=SERIES[1], ms=6, label=r"measured, $\theta=0$")
    ax[2].set_xlabel(r"mean momentum $p_0$  [$mc$]")
    ax[2].set_ylabel(r"trembling angular frequency  [$mc^2/\hbar$]")
    ax[2].set_title("Frequency vs momentum")
    ax[2].legend()
    save(fig, "k5/zb_1d_theta_p0.png")


def part_d_spectrum(res):
    print("[D] spectrum of <v>(t) - v_d (long window, t in [0, 400])")
    t = np.linspace(0, 400, 16001)
    cases = [(10.0, 0.0, np.pi / 2), (1.0, 0.0, np.pi / 2), (0.2, 0.0, np.pi / 2), (10.0, 1.0, np.pi / 2)]
    fig, ax = plt.subplots(figsize=(6.6, 4.0))
    out = []
    for j, (sigma, p0, th) in enumerate(cases):
        r = grid_run(sigma, p0, th, t, use_fft_x=False)
        y = r["v"] - r["v_d"]
        wpk, om, F = peak_omega(t, y)
        out.append(dict(sigma=sigma, p0=p0, omega_peak=wpk))
        print(f"    sigma={sigma:5}, p0={p0}: spectral peak at omega = {wpk:.4f}  (2E_p0 = {2 * np.sqrt(1 + p0**2):.4f})")
        m = (om > 1.0) & (om < 6)
        ax.plot(om[m], F[m] / F[m].max(), color=SERIES[j], label=rf"$\sigma={sigma:g}$, $p_0={p0:g}$: peak {wpk:.3f}")
    ax.axvline(2, color=GREY, ls="--", lw=1, label=r"$2mc^2/\hbar$")
    ax.axvline(2 * np.sqrt(2), color=GREY, ls=":", lw=1, label=r"$2E_{p_0=1}/\hbar=2\sqrt{2}\,mc^2/\hbar$")
    ax.set_xlabel(r"angular frequency $\omega$  [$mc^2/\hbar$]")
    ax.set_ylabel(r"cosine transform of $\langle v\rangle - v_d$ (normalised)")
    ax.set_title(r"Spectrum of the trembling velocity ($\theta=\pi/2$)")
    ax.legend()
    save(fig, "k5/zb_1d_spectrum.png")
    res["D_spectrum"] = out


def part_e_decay(res):
    print("[E] decay of the trembling by dephasing (long times)")
    fig, ax = plt.subplots(figsize=(6.8, 4.3))
    out = []
    cases = [(0.5, 0.0, np.pi / 2), (1.0, 0.0, np.pi / 2), (2.0, 0.0, np.pi / 2), (4.0, 0.0, np.pi / 2),
             (1.0, 1.0, 0.0)]
    for j, (sigma, p0, th) in enumerate(cases):
        tmax = 4000.0
        t = np.concatenate([np.linspace(0, 20, 2001)[:-1], np.geomspace(20, tmax, 6000)])
        r = grid_run(sigma, p0, th, t, use_fft_x=False)
        env = np.sqrt(r["X"] ** 2 + ((r["v"] - r["v_d"]) / 2) ** 2)
        # sparse cross-check against <x> from |psi(x)|^2 on the same grid
        ts = np.array([1.0, 50.0, 400.0, 3000.0])
        rs = grid_run(sigma, p0, th, ts, use_fft_x=True, t_grid=tmax)
        rb = grid_run(sigma, p0, th, ts, use_fft_x=False, t_grid=tmax)
        xchk = np.max(np.abs(rs["x"] - rb["x"]))
        t1 = max(40 * sigma**2, 100.0)
        m = t > t1
        slope = np.polyfit(np.log(t[m]), np.log(env[m]), 1)[0]
        lab = rf"$\sigma={sigma:g}$, $p_0={p0:g}$, $\theta={'0' if th == 0 else r'\pi/2'}$: slope {slope:.2f}"
        ax.loglog(t[1:], env[1:] / R_PI, color=SERIES[j], lw=1.2, label=lab)
        if p0 == 0:     # band-edge stationary phase: env -> R_pi sin(th) sqrt(2) sigma / sqrt(t)
            ta = t[t > 2 * sigma**2]
            ax.loglog(ta, np.sqrt(2) * sigma / np.sqrt(ta), color=GREY, ls=":", lw=1.4)
        out.append(dict(sigma=sigma, p0=p0, theta=th, slope=slope, fit_from=t1, xcheck=xchk))
        print(f"    sigma={sigma}, p0={p0}, theta={th:.3f}: late-time slope d ln(env)/d ln t = {slope:.3f}"
              f" (fit t > {t1:.0f});  |x_grid - x_Bloch| at sparse times = {xchk:.1e}; grid {r['grid'][1]}")
    ax.plot([], [], ":", color=GREY, lw=1.4,
            label=r"band-edge asymptote $\sqrt{2}\,(\sigma/\bar\lambda_C)\,(t\,mc^2/\hbar)^{-1/2}$")
    tt = np.geomspace(100, 4000, 10)
    ax.loglog(tt, 30 * tt**-1.5, "-.", color=GREY, lw=1, label=r"$\propto t^{-3/2}$")
    ax.set_ylim(1e-5, 2)
    ax.set_xlabel(r"$t$  [$\hbar/mc^2$]")
    ax.set_ylabel(r"trembling envelope / $R_\pi$")
    ax.set_title("Decay of the trembling (1D)")
    ax.legend(fontsize=7, loc="lower left")
    save(fig, "k5/zb_1d_decay.png")
    res["E_decay"] = out


def main():
    import sys
    style()
    parts = sys.argv[1:] or list("ABCDE")
    f = OUT / "zb1d_results.json"
    res = json.loads(f.read_text()) if (f.exists() and sys.argv[1:]) else {}
    res["A_traces"] = [] if "A" in parts else res.get("A_traces", [])
    si = si_units()
    print("SI: lambda_C-bar = {lambda_C_bar:.6e} m, R_pi = {R_pi:.6e} m, omega_ZB = {omega_ZB:.6e} rad/s, "
          "T_ZB = {T_ZB:.6e} s, f_ZB = {f_ZB:.6e} Hz, time unit hbar/mc^2 = {t_unit:.6e} s".format(**si))
    for p, fn in zip("ABCDE", [part_a_time_traces, part_b_width_scan, part_c_theta_p0, part_d_spectrum,
                               part_e_decay]):
        if p in parts:
            fn(res)
    res["SI"] = si
    f.write_text(json.dumps(res, indent=1, default=float))
    print("  data -> experiments/k5/zb/zb1d_results.json")


if __name__ == "__main__":
    main()
