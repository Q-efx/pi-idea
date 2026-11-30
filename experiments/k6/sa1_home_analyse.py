"""See a tick at home: analyse an oscilloscope CSV export or a sound-card WAV recording.

K6.sa1 / B3.  Needs only numpy, scipy and matplotlib.

Typical use (from the project root):
    .venv/bin/python experiments/k6/sa1_home_analyse.py --demo
        makes synthetic example files (experiments/k6/sa1_demo_scope_pointer.csv, sa1_demo_scope_dc.csv,
        sa1_demo_soundcard.wav), analyses them and draws figures/k6/sa1_home_analysis_demo.png
    .venv/bin/python experiments/k6/sa1_home_analyse.py my_scope.csv            (time column + 1 or 2 channels)
    .venv/bin/python experiments/k6/sa1_home_analyse.py my_scope.csv --fs 10000  (no time column)
    .venv/bin/python experiments/k6/sa1_home_analyse.py my_recording.wav
    .venv/bin/python experiments/k6/sa1_home_analyse.py --make-wav quadrature_50Hz.wav --freq 50
        writes a stereo test tone (left = sine, right = cosine) for Experiment 1 on a sound card

What it measures
1. The pointer (two channels 90 degrees apart, e.g. the LP/HP RC pair or the stereo test tone):
   the angle of the point (ch1, ch2) is followed and its laps are counted. One lap = one pointer tick
   (20 ms at 50 Hz).
2. The change between the signal and a delayed copy of itself (one channel):
       R(tau) = sum s(t) s(t+tau) / sqrt(sum s(t)^2 * sum s(t+tau)^2)   (how alike they are, -1..1)
       change x(tau) = 1 - R(tau)^2                                     (0% = alike, 100% = "orthogonal")
   For a pure sine x = sin^2(omega tau): 0% -> 100% (a quarter period, 5 ms at 50 Hz) -> 0% (half a
   period, 10 ms).  That half period is one full turn (2 pi) of the RELATIVE phase between the +50 Hz
   and -50 Hz parts of the signal: the dial angle theta = 2 omega tau, x = sin^2(theta/2).
   The signal itself (the pointer) needs 20 ms to come back with the same sign.
3. With a DC offset (DC-coupled scope only; sound cards remove DC): the first 100% comes earlier and the
   10 ms return disappears.  The script compares with K4's limit tau >= 1.380/<omega> (claim 14).
The DC part is kept by default (needed for 3); use --remove-dc to subtract the mean.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.io import wavfile
from scipy.signal import lfilter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C_R = 1.3800501397          # K4 claim 15: 1/sin x*, tan(x*/2) = x*

try:                          # project plot style if available; plain matplotlib otherwise
    sys.path.insert(0, str(ROOT / "experiments"))
    from common import SERIES, style  # noqa: E402
except Exception:             # pragma: no cover
    SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]

    def style():
        pass

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


# ============================================================================ loading
def _floats(fields):
    try:
        return [float(f) for f in fields]
    except ValueError:
        return None


def load_csv(path, fs=None):
    """Return (fs, [channels]) from 'time,ch1[,ch2]' (or 'ch1[,ch2]' with fs given).

    Separators ',', ';' or tab; with ';' a decimal comma is accepted (German locale).  Text/header lines
    are skipped.  If the first column is a plain sample index (0, 1, 2, ..., as in some scope exports),
    give the sample rate with --fs."""
    rows = []
    for ln in Path(path).read_text(errors="replace").splitlines():
        if not ln.strip():
            continue
        sep = ";" if ";" in ln else ("\t" if "\t" in ln else ",")      # ';' is never a decimal mark
        fields = [f.strip() for f in ln.split(sep) if f.strip() != ""]
        if sep == ";":
            fields = [f.replace(",", ".") for f in fields]
        v = _floats(fields)
        if v is not None:
            rows.append(v)
    if not rows:
        raise ValueError("no numeric rows found")
    ncol = min(len(r) for r in rows)
    a = np.array([r[:ncol] for r in rows], float)
    first = a[:, 0]
    d = np.diff(first)
    is_axis = ncol >= 2 and len(d) > 0 and np.all(d > 0) and np.std(d) < 1e-3 * np.mean(d)
    is_index = is_axis and np.allclose(d, 1.0) and float(first[0]).is_integer()
    if fs is None:
        if not is_axis or is_index:
            raise ValueError("no time column found (or it is a sample index): give --fs (sample rate in Hz)")
        return float(1.0 / np.mean(d)), [a[:, k] for k in range(1, ncol)]
    chans = [a[:, k] for k in range(ncol)]
    return float(fs), (chans[1:] if is_axis else chans)


def load(path, fs=None):
    path = Path(path)
    if path.suffix.lower() == ".wav":
        rate, raw = wavfile.read(path)
        data = np.asarray(raw, float)
        if np.issubdtype(raw.dtype, np.integer):
            data /= float(np.iinfo(raw.dtype).max)
        chans = [data] if data.ndim == 1 else [data[:, k] for k in range(data.shape[1])]
        return float(rate), chans
    return load_csv(path, fs)


# ============================================================================ analysis
def fit_lines(s, fs, f1, nh=10):
    """Least-squares fit s ~ dc + sum_k Re(c_k e^{i 2 pi k f1 t}), k = 1..nh. Returns dc, c (complex), rms residual."""
    t = np.arange(len(s)) / fs
    cols = [np.ones_like(t)]
    for k in range(1, nh + 1):
        cols += [np.cos(2 * np.pi * k * f1 * t), np.sin(2 * np.pi * k * f1 * t)]
    M = np.column_stack(cols)
    coef, *_ = np.linalg.lstsq(M, s, rcond=None)
    c = coef[1::2] - 1j * coef[2::2]
    resid = s - M @ coef
    return float(coef[0]), c, float(np.sqrt(np.mean(resid ** 2)))


def main_frequency(s, fs):
    """Fundamental frequency: FFT peak as a seed, then the frequency that minimises the residual of a
    least-squares fit 'DC + 3 harmonics' (unbiased also for short records with a DC offset)."""
    from scipy.optimize import minimize_scalar
    x = s - np.mean(s)
    n = len(x)
    X = np.abs(np.fft.rfft(x * np.hanning(n)))
    k = int(np.argmax(X[1:])) + 1
    f0 = k * fs / n
    df = fs / n
    res = minimize_scalar(lambda f: fit_lines(s, fs, f, nh=3)[2], bounds=(max(f0 - 1.5 * df, 0.2 * f0), f0 + 1.5 * df),
                          method="bounded", options={"xatol": 1e-9 * f0})
    return float(res.x)


def autocorr(s, fs, tau_max, f1=None):
    """Normalised overlap of the signal with its delayed copy, for lags 0 .. tau_max.

    Every lag uses the same window length W, chosen as a whole number of periods of f1 (if given):
    overlaps that cover a fractional number of periods bias R by ~1/(number of periods) on short
    scope records (a 6-period record put the first zero at 5.05 ms instead of 5.00 ms)."""
    n = len(s)
    K = min(int(round(tau_max * fs)), n // 2)
    W = n - K
    if f1:
        per = fs / f1
        m = int(np.floor(W / per))
        if m >= 1:
            W = int(round(m * per))
    a = s[:W]
    ea = np.dot(a, a)
    R = np.empty(K + 1)
    for k in range(K + 1):
        b = s[k:k + W]
        R[k] = np.dot(a, b) / np.sqrt(ea * np.dot(b, b))
    return np.arange(K + 1) / fs, R


def _crossing(t, y, level, i0=0):
    """First index i >= i0 where y crosses `level` going down; linear interpolation."""
    for i in range(max(i0, 1), len(y)):
        if (y[i - 1] - level) > 0 >= (y[i] - level):
            return t[i - 1] + (t[i] - t[i - 1]) * (y[i - 1] - level) / (y[i - 1] - y[i])
    return np.nan


def spectrum_moments(s, fs, f1, nh=10):
    """Mean and rms angular frequency of the one-sided power spectrum INCLUDING DC (K4 claim 14),
    computed from the fitted lines (DC + nh harmonics), so broadband noise and window leakage do not
    enter.  Returns <omega>, omega_rms, DC power fraction, fraction of the power not in the lines."""
    dc, c, rr = fit_lines(s, fs, f1, nh)
    P = np.concatenate([[dc ** 2], np.abs(c) ** 2 / 2])
    w = 2 * np.pi * f1 * np.arange(nh + 1)
    tot = P.sum()
    P = P / tot
    return float(np.dot(P, w)), float(np.sqrt(np.dot(P, w ** 2))), float(P[0]), float(rr ** 2 / (tot + rr ** 2))


def analyse_signal(fs, chans, remove_dc=False, tau_max=None, which=0):
    s = np.asarray(chans[which], float)
    if remove_dc:
        s = s - s.mean()
    f1 = main_frequency(s, fs)
    T1 = 1.0 / f1
    tau_max = tau_max or 1.6 * T1
    tau, R = autocorr(s, fs, tau_max, f1)
    x = 1.0 - R ** 2
    out = dict(fs=fs, f1=f1, T1=T1, n=len(s), duration=len(s) / fs, tau=tau, R=R, x=x)
    out["tau_100"] = _crossing(tau, R, 0.0)                 # first R = 0: 100% change
    i100 = np.searchsorted(tau, out["tau_100"]) if np.isfinite(out["tau_100"]) else 0
    j = slice(0, max(i100 + int(0.1 * T1 * fs), 2))
    out["x_peak"] = float(np.max(x[j]))
    out["tau_peak"] = float(tau[j][np.argmax(x[j])])
    # first return of the change towards 0 (relative-phase tick): the first time after tau_100 that x drops
    # below 5%, refined to the local minimum of x there.  (For DC + sine x stays high at half a period and
    # only comes back near a full period.)
    out["tau_return"] = out["x_return"] = np.nan
    if np.isfinite(out["tau_100"]):
        idx = np.where((tau > out["tau_100"]) & (x < 0.05))[0]
        if len(idx):
            k = idx[0]
            while k + 1 < len(x) and x[k + 1] <= x[k]:
                k += 1
            out["tau_return"], out["x_return"] = float(tau[k]), float(x[k])
    # full return of the signal itself (same sign): max of R near one period
    win2 = (tau > 0.7 * T1) & (tau < 1.3 * T1)
    if np.any(win2):
        idx = np.where(win2)[0]
        kk = idx[np.argmax(R[idx])]
        out["tau_full"], out["R_full"] = float(tau[kk]), float(R[kk])
    wm, wrms, dcfrac, noisefrac = spectrum_moments(s, fs, f1)
    out.update(w_mean=wm, w_rms=wrms, dc_power_fraction=dcfrac, noise_fraction=noisefrac,
               bound_KR=C_R / wm if wm > 0 else np.nan,            # K4: tau_100 >= 1.380/<omega>
               bound_MTreal=np.pi / (2 * wrms) if wrms > 0 else np.nan,   # tau_100 >= pi/(2 omega_rms)
               naive=np.pi / (2 * wm) if wm > 0 else np.nan)
    return out


def analyse_pointer(fs, chans):
    """Two channels: amplitude ratio, phase difference, and laps of the point (ch1, ch2)."""
    a = np.asarray(chans[0], float) - np.mean(chans[0])
    b = np.asarray(chans[1], float) - np.mean(chans[1])
    f1 = main_frequency(a, fs)
    t = np.arange(len(a)) / fs
    ea = np.exp(-2j * np.pi * f1 * t)
    Za, Zb = np.dot(a, ea), np.dot(b, ea)
    ratio = abs(Zb) / abs(Za)
    dphi = np.angle(Zb / Za)                       # phase of ch2 relative to ch1
    xa = a / (np.sqrt(2) * np.std(a))
    yb = b / (np.sqrt(2) * np.std(b))
    ang = np.unwrap(np.arctan2(yb, xa))
    slope = np.polyfit(t, ang, 1)[0]
    laps_per_s = slope / (2 * np.pi)
    return dict(f1=f1, amp_ratio=float(ratio), phase_deg=float(np.rad2deg(dphi)), laps_per_s=float(laps_per_s),
                pointer_tick=float(1 / abs(laps_per_s)), t=t, xa=xa, yb=yb, ang=ang, a=a, b=b)


def report(name, sig, ptr=None):
    L = [f"== {name}: {sig['n']} samples at {sig['fs']:.0f} S/s ({1e3 * sig['duration']:.1f} ms)",
         f"   main frequency f = {sig['f1']:.4f} Hz -> period {1e3 * sig['T1']:.3f} ms",
         f"   first 100% change (signal and delayed copy 'orthogonal', R = 0) at tau = {1e3 * sig['tau_100']:.3f} ms"
         f"  (largest change {100 * sig['x_peak']:.3f}%)",
         f"   change comes back to {100 * sig['x_return']:.4f}% at tau = {1e3 * sig['tau_return']:.3f} ms"
         "  <- all relative phases lined up again (pure sine: half a period = one turn of the "
         "+f/-f relative phase = one dial tick)",
         f"   signal fully back (same sign) at tau = {1e3 * sig.get('tau_full', np.nan):.3f} ms, R = "
         f"{sig.get('R_full', np.nan):.5f}  <- one pointer tick",
         f"   DC share of the power: {100 * sig['dc_power_fraction']:.1f}% (noise/other: "
         f"{100 * sig['noise_fraction']:.2f}%); K4 limits for the first R = 0: "
         f"1.380/<omega> = {1e3 * sig['bound_KR']:.3f} ms, pi/(2 omega_rms) = {1e3 * sig['bound_MTreal']:.3f} ms "
         f"(naive pi/(2<omega>) = {1e3 * sig['naive']:.3f} ms, not a law)"]
    if ptr is not None:
        L += [f"   pointer: ch2/ch1 amplitude {ptr['amp_ratio']:.4f}, phase {ptr['phase_deg']:+.2f} deg, "
              f"{abs(ptr['laps_per_s']):.4f} laps per second -> pointer tick {1e3 * ptr['pointer_tick']:.3f} ms"]
    print("\n".join(L))
    return L


def plot(results, out_png):
    style()
    n = len(results)
    fig, axes = plt.subplots(n, 2, figsize=(10.5, 3.2 * n), squeeze=False)
    for i, (name, sig, ptr) in enumerate(results):
        ax = axes[i, 0]
        if ptr is not None:
            ax.plot(ptr["xa"], ptr["yb"], lw=0.6, color=SERIES[0], label="measured points (ch1, ch2), scaled")
            th = np.linspace(0, 2 * np.pi, 400)
            ax.plot(np.cos(th), np.sin(th), color="#191919", lw=0.8, ls="--", label="perfect circle")
            ax.set_aspect("equal")
            ax.set_xlabel("ch1 / amplitude")
            ax.set_ylabel("ch2 / amplitude")
            ax.set_title(f"{name}: pointer, {1e3 * ptr['pointer_tick']:.2f} ms per lap")
            ax.set_ylim(-1.25, 1.6)
            ax.legend(loc="upper center", fontsize=7, ncol=2)
        else:
            s = sig.get("raw")
            tt = np.arange(len(s)) / sig["fs"]
            m = tt < 3 * sig["T1"]
            ax.plot(1e3 * tt[m], s[m], color=SERIES[0], lw=1.0)
            ax.set_xlabel("time (ms)")
            ax.set_ylabel("recorded value")
            ax.set_title(f"{name}: recorded signal")
        ax = axes[i, 1]
        ax.plot(1e3 * sig["tau"], 100 * sig["x"], color=SERIES[1], lw=1.4, label="change x = 1 − R²")
        for key, lab, col in (("tau_100", "100%", SERIES[7]), ("tau_return", "back", SERIES[2])):
            v = sig[key]
            if np.isfinite(v):
                ax.axvline(1e3 * v, color=col, lw=0.9, ls=":", label=f"{lab}: {1e3 * v:.2f} ms")
        ax.set_xlabel("delay τ of the copy (ms)")
        ax.set_ylabel("change (%)")
        ax.set_ylim(-3, 108)
        ax.set_title(f"{name}: signal vs delayed copy")
        ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure -> {out_png}")


# ============================================================================ synthetic data (demo)
def generator(t, f=50.0, amp=2.0, dc=0.0, phase=0.3):
    return dc + amp * np.sin(2 * np.pi * f * t + phase)


def rc_pair(t, f=50.0, amp=2.0, R1=3.3e3, C1=1e-6, R2=3.3e3, C2=1e-6, phase=0.3):
    """Steady state of a low-pass (R1 then C1 to ground) and a high-pass (C2 then R2 to ground) fed by
    the same generator.  Ratio HP/LP = j omega R C: always 90 degrees apart when R1 C1 = R2 C2."""
    w = 2 * np.pi * f
    Hlp = 1 / (1 + 1j * w * R1 * C1)
    Hhp = 1j * w * R2 * C2 / (1 + 1j * w * R2 * C2)
    z = amp * np.exp(1j * (w * t + phase))
    # signal = Im(z): sin; apply complex gains
    return np.imag(Hlp * z), np.imag(Hhp * z)


def scope_capture(v, vdiv, rng, bits=8, ndiv=8, noise_lsb=1.5, offset_lsb=1.0):
    """8-bit oscilloscope: noise, a small offset error, quantisation and clipping to the screen."""
    fs_range = ndiv * vdiv
    lsb = fs_range / 2 ** bits
    y = v + rng.normal(0, noise_lsb * lsb, size=v.shape) + rng.uniform(-offset_lsb, offset_lsb) * lsb
    y = np.clip(np.round(y / lsb) * lsb, -fs_range / 2, fs_range / 2 - lsb)
    return y


def soundcard_capture(v, fs, rng, fc=20.0, full_scale=1.0, bits=16, noise_dbfs=-90.0, preroll=None):
    """AC-coupled (first-order high-pass at fc), 16-bit sound-card input. `v` must include a pre-roll."""
    k = 2 * np.pi * fc / fs
    a = 1.0 / (1.0 + k)
    y = lfilter([a, -a], [1.0, -a], v)                 # discrete first-order high-pass
    if preroll:
        y = y[preroll:]
    y = y / full_scale
    y = y + rng.normal(0, 10 ** (noise_dbfs / 20), size=y.shape)
    q = 2.0 ** (bits - 1)
    return np.clip(np.round(y * q), -q, q - 1) / q


def make_demo_files(outdir, rng):
    fs_s, D = 10_000.0, 0.12           # scope: 1200 points over 12 divisions of 10 ms
    t = np.arange(int(fs_s * D)) / fs_s
    lp, hp = rc_pair(t)
    ch1 = scope_capture(lp, 0.5, rng)
    ch2 = scope_capture(hp, 0.5, rng)
    p1 = outdir / "sa1_demo_scope_pointer.csv"
    np.savetxt(p1, np.column_stack([t, ch1, ch2]), delimiter=",", header="time_s,CH1_V,CH2_V", comments="",
               fmt="%.6e")
    v = generator(t, dc=0.5869838 * 2.0)
    ch = scope_capture(v, 1.0, rng)
    p2 = outdir / "sa1_demo_scope_dc.csv"
    np.savetxt(p2, np.column_stack([t, ch]), delimiter=",", header="time_s,CH1_V", comments="", fmt="%.6e")
    fs_a = 48_000
    pre = fs_a                          # 1 s pre-roll so the AC coupling has settled
    ta = np.arange(int(fs_a * 1.0) + pre) / fs_a
    va = 0.5 * np.sin(2 * np.pi * 50.0 * ta + 0.3)
    y = soundcard_capture(va, fs_a, rng, preroll=pre)
    p3 = outdir / "sa1_demo_soundcard.wav"
    wavfile.write(p3, fs_a, (y * 32767).astype(np.int16))
    return p1, p2, p3


def make_wav(path, freq=50.0, seconds=30.0, fs=48_000, level=0.5):
    """Stereo quadrature test tone: left = sine, right = cosine (90 degrees ahead)."""
    t = np.arange(int(fs * seconds)) / fs
    ramp = np.minimum(1.0, np.minimum(t, t[-1] - t) / 0.05)          # 50 ms fade in/out, no clicks
    L = level * ramp * np.sin(2 * np.pi * freq * t)
    Rt = level * ramp * np.cos(2 * np.pi * freq * t)
    wavfile.write(path, fs, (np.column_stack([L, Rt]) * 32767).astype(np.int16))
    print(f"wrote {path}: {seconds:.0f} s, {freq} Hz, left = sine, right = cosine, level {level}")


def run_files(paths, fs=None, remove_dc=False, out_png=None):
    results = []
    for p in paths:
        rate, chans = load(p, fs)
        sig = analyse_signal(rate, chans, remove_dc=remove_dc)
        sig["raw"] = np.asarray(chans[0], float)
        ptr = analyse_pointer(rate, chans) if len(chans) >= 2 else None
        report(Path(p).name, sig, ptr)
        results.append((Path(p).stem, sig, ptr))
    if out_png:
        plot(results, out_png)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="*", help="CSV (time, ch1[, ch2]) or WAV files")
    ap.add_argument("--fs", type=float, default=None, help="sample rate in Hz if the CSV has no time column")
    ap.add_argument("--remove-dc", action="store_true", help="subtract the mean before analysing")
    ap.add_argument("--demo", action="store_true", help="make and analyse synthetic example files")
    ap.add_argument("--make-wav", default=None, help="write a stereo quadrature test tone to this WAV file")
    ap.add_argument("--freq", type=float, default=50.0)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--out", default=None, help="figure file (PNG)")
    a = ap.parse_args()
    if a.make_wav:
        make_wav(a.make_wav, a.freq, a.seconds)
        return
    if a.demo:
        rng = np.random.default_rng(1)
        files = make_demo_files(HERE, rng)
        out = a.out or str(ROOT / "figures" / "k6" / "sa1_home_analysis_demo.png")
        (ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)
        run_files(files, out_png=out)
        return
    if not a.files:
        ap.print_help()
        return
    out = a.out or str(Path(a.files[0]).with_suffix("")) + "_ticks.png"
    run_files(a.files, fs=a.fs, remove_dc=a.remove_dc, out_png=out)


if __name__ == "__main__":
    main()
