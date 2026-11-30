"""K4.sa2 - H2 part 3: a classical 'speed limit' for signals.

For a real signal s(t) with one-sided power spectrum P(w) >= 0 (w >= 0, DC allowed), the
normalised autocorrelation of its analytic signal is a characteristic function
    C(tau) = sum_k P_k exp(i w_k tau) / sum_k P_k,      R(tau) = Re C(tau) = <s, s(.+tau)>/<s, s>.
This is exactly the quantum survival amplitude <psi|psi(t)> with E_k = hbar w_k.  So the quantum
speed limits are statements about Fourier transforms of non-negative spectra:
  (a) MT, complex:  |C(tau)| = 0  needs  tau >= pi/(2 sigma_w)     sigma_w = rms width of P (one-sided)
  (c) ML, complex:  |C(tau)| = 0  needs  tau >= pi/(2 <w>_+)        (ground = DC)
  (b) MT, real:     R(tau)  = 0  needs  tau >= pi/(2 w_rms)        w_rms^2 = <w^2>_+ (carrier included)
  (c') ML, real:    R(tau)  = 0  needs  tau >= c_R/<w>_+,  c_R = 1.380050 (see sa2_real_ml_constant.py)
  naive:            R(tau)  = 0  "needs" tau >= pi/(2 <w>_+)       -> not a theorem, tested here.
For signals where |C| never reaches 0 we compare the time of min|C| with the MT/Bhattacharyya bound
tau >= arccos(|C|min)/sigma_w.

Periodic signals: exact integer number of cycles (FFT lines exact, circular autocorrelation).
Transient signals (pulses, chirp, plucked string): zero-padded to 2N (linear autocorrelation).

Run from the project root:  .venv/bin/python experiments/k4/sa2_signals.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.optimize import brentq
from scipy.signal.windows import tukey

from common import INK2, SERIES, save, style

import matplotlib.pyplot as plt

rng = np.random.default_rng(42)
C_R = 1.3800501397  # 1/sin x*, tan(x*/2) = x*   (sa2_real_ml_constant.py)


def ml_tight(x):
    """min of p*phi (= <E-E0> t / hbar) over two-level states reaching 1 - F = x (see sa2_dictionary.py)."""
    phi = np.linspace(2 * np.arcsin(np.sqrt(x)) + 1e-12, np.pi, 200001)
    s2 = np.sin(phi / 2)**2
    p = (1 - np.sqrt(np.clip(1 - x / s2, 0, 1))) / 2
    return np.min(p * phi)


G75 = ml_tight(0.75)


# ---------------------------------------------------------------- waveforms
def wf_sine():
    fs, D = 10_000, 1.0
    t = np.arange(int(fs * D)) / fs
    return "sine 50 Hz", fs, np.sin(2 * np.pi * 50 * t), False, 0.02


def wf_mains():
    fs, D = 20_000, 1.0
    t = np.arange(int(fs * D)) / fs
    s = np.sin(2 * np.pi * 50 * t)
    for n, a in [(3, 0.05), (5, 0.04), (7, 0.03), (9, 0.015), (11, 0.01), (13, 0.007)]:
        s += a * np.sin(2 * np.pi * 50 * n * t + rng.uniform(0, 2 * np.pi))
    return "mains 50 Hz + harmonics (THD 7%)", fs, s, False, 0.02


def wf_biased():
    fs, D = 10_000, 1.0
    t = np.arange(int(fs * D)) / fs
    a = np.sqrt(0.6891 / 2)  # 2a^2 = -cos x*  -> optimal DC/AC ratio
    return f"sine 50 Hz on DC offset {a:.3f}", fs, a + np.sin(2 * np.pi * 50 * t), False, 0.02


def wf_square():
    fs, D = 100_000, 0.2
    t = np.arange(int(fs * D)) / fs
    s = np.zeros_like(t)
    for n in range(1, 1000, 2):  # band-limited: odd harmonics below fs/2
        s += (4 / np.pi) * np.sin(2 * np.pi * 50 * n * t) / n
    return "square wave 50 Hz (harmonics < 50 kHz)", fs, s, False, 0.02


def wf_rectified():
    fs, D = 20_000, 1.0
    t = np.arange(int(fs * D)) / fs
    return "full-wave rectified 50 Hz", fs, np.abs(np.sin(2 * np.pi * 50 * t)), False, 0.02


def wf_pluck():
    fs, D = 44_100, 2.0
    t = np.arange(int(fs * D)) / fs
    f0, beta = 110.0, 0.2
    s = np.zeros_like(t)
    for n in range(1, 41):
        a = np.sin(n * np.pi * beta) / n**2
        tau_n = 1.2 / (1 + 0.35 * (n - 1))
        s += a * np.exp(-t / tau_n) * np.sin(2 * np.pi * f0 * n * np.sqrt(1 + 1e-4 * n**2) * t)
    s *= np.minimum(1, t / 0.002)  # 2 ms attack
    return "plucked string A2 110 Hz (decaying)", fs, s, True, 0.02


def wf_gauss():
    fs = 100_000
    t = (np.arange(4096) - 2048) / fs
    return "Gaussian pulse, baseband, sigma 1 ms", fs, np.exp(-t**2 / (2 * 1e-3**2)) * (np.abs(t) < 0.02), True, 0.02


def wf_gabor():
    fs = 200_000
    t = (np.arange(8192) - 4096) / fs
    return "Gaussian RF pulse 10 kHz, sigma 0.3 ms", fs, np.exp(-t**2 / (2 * 0.3e-3**2)) * np.cos(2 * np.pi * 1e4 * t), True, 0.02


def wf_chirp():
    fs, D = 40_000, 0.05
    t = np.arange(int(fs * D)) / fs
    f1, f2 = 1000, 5000
    ph = 2 * np.pi * (f1 * t + 0.5 * (f2 - f1) / D * t**2)
    return "linear chirp 1-5 kHz, 50 ms", fs, np.sin(ph) * tukey(len(t), 0.2), True, 0.05


def bandnoise(lo, hi, fs=40_000, D=2.0):
    N = int(fs * D)
    X = np.fft.rfft(rng.standard_normal(N))
    fr = np.fft.rfftfreq(N, 1 / fs)
    X[(fr < lo) | (fr > hi)] = 0
    return np.fft.irfft(X, n=N), fs


def wf_lownoise():
    s, fs = bandnoise(0, 4000)
    return "band-limited noise 0-4 kHz", fs, s, False, 0.01


def wf_telnoise():
    s, fs = bandnoise(300, 3400)
    return "telephone-band noise 0.3-3.4 kHz", fs, s, False, 0.01


def wf_am():
    fs, D = 100_000, 0.2
    t = np.arange(int(fs * D)) / fs
    audio = (np.sin(2 * np.pi * 500 * t) + 0.6 * np.sin(2 * np.pi * 700 * t + 1.0)
             + 0.4 * np.sin(2 * np.pi * 1100 * t + 2.0)) / 2.0
    return "AM radio-like, 10 kHz carrier, m = 0.5", fs, (1 + 0.5 * audio) * np.cos(2 * np.pi * 1e4 * t), False, 0.01


def wf_dsb():
    fs, D = 100_000, 0.2
    t = np.arange(int(fs * D)) / fs
    return "DSB-SC: 10 kHz x 500 Hz (two equal tones)", fs, np.cos(2 * np.pi * 500 * t) * np.cos(2 * np.pi * 1e4 * t), False, 0.01


WAVEFORMS = [wf_sine, wf_mains, wf_biased, wf_square, wf_rectified, wf_pluck, wf_gauss, wf_gabor,
             wf_chirp, wf_lownoise, wf_telnoise, wf_am, wf_dsb]


# ---------------------------------------------------------------- analysis
def analyse(name, fs, s, pad, tau_max):
    N = len(s)
    M = 2 * N if pad else N
    S = np.fft.rfft(s, n=M)
    w = 2 * np.pi * np.fft.rfftfreq(M, 1 / fs)
    P = np.abs(S)**2
    P[1:] *= 2
    if M % 2 == 0:
        P[-1] /= 2
    P /= P.sum()
    # real autocorrelation on the lag grid (Wiener-Khinchin) and the analytic one
    Rg = np.fft.irfft(np.abs(S)**2, n=M)
    Rg /= Rg[0]
    Pfull = np.zeros(M)
    Pfull[:len(P)] = P
    Cg = np.fft.ifft(Pfull) * M
    lags = np.arange(M) / fs
    nmax = min(int(tau_max * fs), (N if pad else M // 2) - 1)
    Rg, Cg, lags = Rg[:nmax], Cg[:nmax], lags[:nmax]
    re_err = np.max(np.abs(Cg.real - Rg))

    mean = np.sum(P * w)
    wrms = np.sqrt(np.sum(P * w**2))
    sig = np.sqrt(max(wrms**2 - mean**2, 0))
    keep = P > 1e-9 * P.max()
    wmin = w[keep].min()

    Rfun = lambda x: np.dot(P, np.cos(w * x))
    Cabs = lambda x: abs(np.dot(P, np.exp(1j * w * x)))

    out = dict(name=name, mean=mean, wrms=wrms, sig=sig, wmin=wmin, re_err=re_err,
               lags=lags, R=Rg, C=np.abs(Cg), dcfrac=P[0], P=P[keep], w=w[keep])
    # first zero of R: first lag where R is genuinely negative (< -1e-9), then back up to the crossing
    neg = np.where(Rg < -1e-9)[0]
    if len(neg):
        j = neg[0]
        while j > 1 and Rg[j - 1] < 0:
            j -= 1
        a, b = lags[j - 1], lags[j]
        fa, fb = Rfun(a), Rfun(b)
        if fa <= 1e-13:
            out["tauR"] = a          # R vanishes (to rounding) exactly on the grid point
        elif fb >= 0:
            out["tauR"] = b
        else:
            out["tauR"] = brentq(Rfun, a, b, xtol=1e-15)
    else:
        out["tauR"] = np.nan
    out["Rmin"] = Rg.min()
    # |C|: exact zeros (refined local minimum < 1e-8), and first time |C| <= 1/2
    from scipy.optimize import minimize_scalar
    Ca = np.abs(Cg)
    out["tauC0"] = np.nan
    out["Cmin"] = Ca[1:].min()
    loc = np.where((Ca[1:-1] <= Ca[:-2]) & (Ca[1:-1] <= Ca[2:]) & (Ca[1:-1] < 1e-2))[0] + 1
    for k in loc:
        r = minimize_scalar(Cabs, bounds=(lags[k - 1], lags[k + 1]), method="bounded", options=dict(xatol=1e-15))
        if r.fun < 1e-8 and Ca[k:].max() > 1e-2:   # a genuine dip, not a decayed tail
            out["tauC0"], out["Cmin"] = r.x, r.fun
            break
    half = np.where(Ca <= 0.5)[0]
    if len(half):
        k = half[0]
        out["tauChalf"] = brentq(lambda x: Cabs(x) - 0.5, lags[k - 1], lags[k], xtol=1e-15)
    else:
        out["tauChalf"] = np.nan
    # bounds
    out["b_MTreal"] = np.pi / (2 * wrms)
    out["b_MLreal"] = C_R / mean
    out["b_naive"] = np.pi / (2 * mean)
    out["b_MTc"] = np.pi / (2 * sig) if sig > 0 else np.inf
    out["b_MLc"] = np.pi / (2 * mean)
    out["b_MLc_gnd"] = np.pi / (2 * (mean - wmin)) if mean - wmin > 0 else np.inf
    out["b_MTfid"] = np.arccos(0.5) / sig if sig > 0 else np.inf       # |C| = 1/2, F = 1/4: 75% change
    out["b_MLfid"] = G75 / mean                                         # tight ML for 75% change (sa2_dictionary)
    return out


def fmt(x, unit=1e-3):
    return "—" if not np.isfinite(x) else f"{x/unit:.4g}"


def main():
    style()
    print("=" * 110)
    print("Classical speed limits for real waveforms (times in ms; ratio = measured / bound, must be >= 1)")
    print("=" * 110)
    res = []
    for wf in WAVEFORMS:
        name, fs, s, pad, tmax = wf()
        o = analyse(name, fs, s, pad, tmax)
        res.append(o)
        print(f"\n  {name}:  <w>+ = {o['mean']:.4g} rad/s, w_rms = {o['wrms']:.4g}, sigma_w = {o['sig']:.4g}, "
              f"w_min = {o['wmin']:.4g}, DC power fraction = {o['dcfrac']:.3f}, max|ReC - R| = {o['re_err']:.1e}")
        if np.isfinite(o["tauR"]):
            print(f"    R = 0 first at tau0 = {o['tauR']*1e3:.5f} ms | ratios: MT-real {o['tauR']/o['b_MTreal']:.4f}, "
                  f"ML-real(1.380) {o['tauR']/o['b_MLreal']:.4f}, naive pi/(2<w>) {o['tauR']/o['b_naive']:.4f}"
                  f"   [<w>tau0 = {o['mean']*o['tauR']:.4f}, w_rms tau0 = {o['wrms']*o['tauR']:.4f}]")
        else:
            print(f"    R never reaches 0 in the window (min R = {o['Rmin']:.4f})")
        if np.isfinite(o["tauC0"]):
            print(f"    |C| = 0 exactly at tau = {o['tauC0']*1e3:.5f} ms (|C| = {o['Cmin']:.1e}) | ratios: MT-cplx {o['tauC0']/o['b_MTc']:.4f}, "
                  f"ML-cplx(gnd 0) {o['tauC0']/o['b_MLc']:.4f}, ML-cplx(gnd w_min) {o['tauC0']/o['b_MLc_gnd']:.4f}")
        else:
            print(f"    |C| never exactly 0 (min |C| in window = {o['Cmin']:.2e})")
        if np.isfinite(o["tauChalf"]):
            print(f"    |C| <= 1/2 (75% change) first at {o['tauChalf']*1e3:.5f} ms | ratios: MT-fid (pi/3)/sigma "
                  f"{o['tauChalf']/o['b_MTfid']:.4f}, ML-fid {G75:.4f}/<w> {o['tauChalf']/o['b_MLfid']:.4f}")
        else:
            print(f"    |C| never drops to 1/2")

    # ------------- summary table (markdown) -------------
    print("\n\nMarkdown table:\n")
    print("| waveform | τ₀ (R=0) ms | MT-real π/(2ω_rms) | ML-real 1.380/⟨ω⟩₊ | naive π/(2⟨ω⟩₊) | τ(|C|=½) ms | MT-fid (π/3)/σ | ML-fid g(0.75)/⟨ω⟩₊ | τ(|C|=0) ms | MT-cplx π/(2σ) | ML-cplx π/(2⟨ω⟩₊) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for o in res:
        r = lambda key, tk: (f"{o[tk]/o[key]:.3f}" if np.isfinite(o[tk]) and np.isfinite(o[key]) else "—")
        tC = fmt(o["tauC0"]) if np.isfinite(o["tauC0"]) else "never"
        tR = fmt(o["tauR"]) if np.isfinite(o["tauR"]) else f"never (min R {o['Rmin']:.2g})"
        tH = fmt(o["tauChalf"]) if np.isfinite(o["tauChalf"]) else "never"
        print(f"| {o['name']} | {tR} | {r('b_MTreal','tauR')} | {r('b_MLreal','tauR')} | {r('b_naive','tauR')} | "
              f"{tH} | {r('b_MTfid','tauChalf')} | {r('b_MLfid','tauChalf')} | "
              f"{tC} | {r('b_MTc','tauC0')} | {r('b_MLc','tauC0')} |")

    # ------------- figure 1: measured vs bound -------------
    fig, axs = plt.subplots(1, 2, figsize=(14.5, 6.2), gridspec_kw={"width_ratios": [1, 1.25]})
    kinds = [("b_MTreal", "tauR", "MT real: π/(2ω_rms)  [R = 0]", SERIES[0], "o"),
             ("b_MLreal", "tauR", "ML real: 1.380/⟨ω⟩₊  [R = 0]", SERIES[1], "s"),
             ("b_naive", "tauR", "naive π/(2⟨ω⟩₊)  [R = 0]  (not a theorem)", SERIES[7], "x"),
             ("b_MTfid", "tauChalf", "MT fidelity: (π/3)/σ_ω  [|C| = ½]", SERIES[2], "^"),
             ("b_MLfid", "tauChalf", f"ML fidelity (tight): {G75:.3f}/⟨ω⟩₊  [|C| = ½]", SERIES[6], "v"),
             ("b_MTc", "tauC0", "MT complex: π/(2σ_ω)  [|C| = 0]", SERIES[4], "D")]
    ax = axs[0]
    allv = []
    for key, tk, lab, col, mk in kinds:
        xs = [o[key] for o in res if np.isfinite(o[tk]) and np.isfinite(o[key])]
        ys = [o[tk] for o in res if np.isfinite(o[tk]) and np.isfinite(o[key])]
        ax.loglog(xs, ys, mk, color=col, ms=6, mfc="none" if mk not in ("x",) else col, mew=1.4, label=lab)
        allv += xs + ys
    lo, hi = min(allv) / 2, max(allv) * 2
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=1.0, label="y = x (bound saturated)")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel("bound (s)")
    ax.set_ylabel("measured first orthogonality time (s)")
    ax.set_title("Measured vs bound: everything on or above y = x\nexcept the naive real-signal π/(2⟨ω⟩₊)")
    ax.legend(loc="lower right", fontsize=7)

    ax = axs[1]
    names = [o["name"] for o in res]
    yy = np.arange(len(res))[::-1]
    for key, tk, lab, col, mk in kinds:
        for y, o in zip(yy, res):
            if np.isfinite(o[tk]) and np.isfinite(o[key]):
                ax.semilogx(o[tk] / o[key], y, mk, color=col, ms=6, mfc="none" if mk != "x" else col, mew=1.4)
        ax.plot([], [], mk, color=col, mfc="none" if mk != "x" else col, mew=1.4, label=lab)
    for y, o in zip(yy, res):
        if not np.isfinite(o["tauR"]):
            ax.text(0.72, y, "R never 0 →", va="center", fontsize=7, color=INK2)
    ax.axvline(1, color=INK2, lw=1.0)
    ax.set_yticks(yy, names, fontsize=7.5)
    ax.set_xlabel("measured / bound   (≥ 1 means the bound holds; = 1 means tight)")
    ax.set_title("Ratio per waveform")
    ax.set_xlim(0.7, 120)
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.1), ncol=2, fontsize=7)
    fig.tight_layout()
    save(fig, "k4/sa2_signals_bounds.png")

    # ------------- figure 2: example autocorrelations -------------
    pick = [0, 2, 3, 5, 9, 12]
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.2))
    for ax, k in zip(axs.flat, pick):
        o = res[k]
        span = min(o["tauR"] * 4, o["lags"][-1]) if np.isfinite(o["tauR"]) else o["lags"][-1] / 2
        if k == 12:
            span = 0.8e-3
        tt = np.linspace(0, span, 1200)
        Ct = np.exp(1j * np.outer(tt, o["w"])) @ o["P"] / o["P"].sum()   # direct sum, fine grid
        x = tt * 1e3
        ax.plot(x, Ct.real, color=SERIES[0], lw=1.4, label="R(τ) = Re C (real overlap)")
        ax.plot(x, np.abs(Ct), color=SERIES[1], lw=1.4, label="|C(τ)| (analytic signal)")
        if np.isfinite(o["tauR"]):
            ax.axvline(o["tauR"] * 1e3, color=SERIES[0], lw=0.8, ls=":")
        ax.axvline(o["b_MTreal"] * 1e3, color=SERIES[0], lw=0.8, ls="--", label="MT-real bound π/(2ω_rms)")
        ax.axvline(o["b_MLreal"] * 1e3, color=SERIES[2], lw=0.8, ls="--", label="ML-real bound 1.380/⟨ω⟩₊")
        if np.isfinite(o["tauC0"]):
            ax.axvline(o["b_MTc"] * 1e3, color=SERIES[4], lw=1.0, ls="--", label="MT-complex bound π/(2σ_ω)")
            ax.legend(loc="lower right", fontsize=7)
        ax.axhline(0, color=INK2, lw=0.5)
        ax.set_xlim(0, span * 1e3)
        ax.set_ylim(-1.05, 1.05)
        ax.set_title(o["name"], fontsize=9.5)
        ax.set_xlabel("lag τ (ms)")
        ax.set_ylabel("normalised overlap")
    axs.flat[0].legend(loc="lower left", fontsize=7)
    fig.tight_layout()
    save(fig, "k4/sa2_signals_examples.png")


if __name__ == "__main__":
    main()
