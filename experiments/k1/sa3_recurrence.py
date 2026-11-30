"""K1.sa3 (a): the historic FPUT recurrence, alpha-FPUT, N=32, alpha=1/4, q_j = sin(j pi/33), p=0.

Prints: energy, epsilon, rel. energy errors, first recurrence time T_R/T_1 and closest-return share,
successive recurrence peaks (super-recurrence), Toda/Zabusky estimates (as quoted by Dauxois,
Peyrard & Ruffo, arXiv nlin/0501053, eq. 5), and a dt-halving check.
Figures: figures/k1/sa3_recurrence.png, figures/k1/sa3_superrecurrence.png
"""
import sys
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import fput as F  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

N, ALPHA, AMP = 32, 0.25, 1.0
T1 = F.T1(N)


def recurrence_peaks(t, e1, min_sep_T1=40.0):
    """Local maxima of the mode-1 share separated by >= min_sep_T1 periods, after the first dip."""
    spp = (t[1] - t[0]) / T1
    idx, _ = find_peaks(e1, distance=max(1, int(min_sep_T1 / spp)), prominence=0.2)
    return idx


def run(dt, n_T1, per_T1):
    n = int(n_T1 * per_T1) + 1
    return F.run_fput(N, ALPHA, 0.0, amp=AMP, t_max=n_T1 * T1, dt=dt, n_samples=n, full=True)


def main():
    style()
    print(f"N={N} alpha={ALPHA} amp={AMP}: T1 = 2pi/omega_1 = {T1:.3f} (2N = {2*N})")
    toda = 3 / (np.pi ** 1.5 * np.sqrt(2)) * N ** 1.5 / np.sqrt(AMP * ALPHA)
    zab = 0.31 * N ** 1.5 / np.sqrt(AMP * ALPHA)
    print(f"Toda estimate  T_R = {toda:.1f} x(2N) = {toda*2*N/T1:.1f} T1;  "
          f"Zabusky (0.31) = {zab:.1f} x(2N) = {zab*2*N/T1:.1f} T1")

    # ---- short run for the figure + first recurrence, dt and dt/2 ----
    res = {}
    for dt in (0.1, 0.05):
        t, Ek, err, info = run(dt, 400, 40)
        e = F.shares(Ek)
        idx = recurrence_peaks(t, e[:, 0])
        res[dt] = (t, Ek, e, idx)
        print(f"[dt={dt}] H0={info['H0']:.6f} eps=H/N={info['H0']/N:.3e}  sum E_k(0)={Ek[0].sum():.6f}"
              f"  rel_err={err:.2e}  min r={info['min_r']:.3f} (barrier at {-1/ALPHA})")
        print(f"   min mode-1 share before T_R: {e[:idx[0], 0].min():.3f};  recurrence peaks (t/T1, e1):",
              ", ".join(f"({t[i]/T1:.1f}, {e[i,0]:.4f})" for i in idx[:3]))
    t, Ek, e, idx = res[0.1]
    TR = t[idx[0]] / T1
    print(f"RESULT first recurrence T_R = {TR:.1f} T1 ; closest return e1 = {e[idx[0],0]*100:.2f} %")
    print(f"       T_R/Toda = {TR/(toda*2*N/T1):.3f} ; T_R/Zabusky = {TR/(zab*2*N/T1):.3f}")

    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    for k in range(5):
        ax.plot(t / T1, e[:, k], color=SERIES[k], lw=1.2, label=f"mode {k+1}")
    ax.axvline(TR, color="#999999", lw=0.8, ls="--")
    ax.annotate(f"return: {e[idx[0],0]*100:.1f}% in mode 1\nat t = {TR:.0f} T$_1$",
                xy=(TR, e[idx[0], 0]), xytext=(TR - 100, 0.93), fontsize=8,
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.8))
    ax.set_xlim(0, 400)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("time  t / T$_1$  (periods of mode 1)")
    ax.set_ylabel("energy share  E$_k$ / ΣE")
    ax.set_title("FPUT recurrence: α-chain, N = 32, α = 1/4, start in mode 1")
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5))
    save(fig, "k1/sa3_recurrence.png")

    # ---- long run: super-recurrence ----
    long = {}
    for dt in (0.1, 0.05):
        t, Ek, err, info = run(dt, 20000, 10)
        e1 = F.shares(Ek)[:, 0]
        idx = recurrence_peaks(t, e1)
        long[dt] = (t, e1, idx)
        best = idx[np.argmax(e1[idx][1:]) + 1] if len(idx) > 1 else idx[0]
        print(f"[long dt={dt}] t_max={t[-1]/T1:.0f} T1 rel_err={err:.2e} n_peaks={len(idx)} "
              f"min peak={e1[idx].min():.4f} at {t[idx[np.argmin(e1[idx])]]/T1:.0f} T1;"
              f" best later peak={e1[best]:.5f} at {t[best]/T1:.0f} T1 (= {t[best]/T1/TR:.2f} T_R)")
    t, e1, idx = long[0.1]
    pk_t, pk_e = t[idx] / T1, e1[idx]
    # refine the best super-recurrence peak with 50 samples per T1 (continue from t=0, window around it)
    jb = np.argmax(pk_e[1:]) + 1
    tb = pk_t[jb]
    _, _, _, inf0 = run(0.1, tb - 60, 1)
    q0, p0 = inf0["q"], inf0["p"]
    n = 120 * 50 + 1
    tt, Ekw, errw = F.run_fput(N, ALPHA, 0.0, state0=(q0, p0), t_max=120 * T1, dt=0.1, n_samples=n)
    ew = F.shares(Ekw)[:, 0]
    print(f"   refined best super-return: e1 = {ew.max()*100:.3f}% at {tb-60+tt[ew.argmax()]/T1:.1f} T1"
          f" (coarse {pk_e[jb]*100:.3f}%)")
    # refine the first return the same way
    tt, Ekw, errw = F.run_fput(N, ALPHA, 0.0, amp=AMP, t_max=200 * T1, dt=0.1, n_samples=200 * 50 + 1)
    ew = F.shares(Ekw)[:, 0]
    m = tt > 100 * T1
    print(f"   refined first return: e1 = {ew[m].max()*100:.3f}% at {tt[m][ew[m].argmax()]/T1:.2f} T1")
    # recurrence spacing
    sp = np.diff(pk_t)
    print(f"   mean spacing of recurrence peaks = {sp.mean():.1f} T1 (sd {sp.std():.1f})")
    # first super-recurrence: first peak after the minimum peak that exceeds the first peak
    imin = np.argmin(pk_e[: len(pk_e) // 2 + 1])
    later = np.where((np.arange(len(pk_e)) > imin) & (pk_e > pk_e[0]))[0]
    if len(later):
        j = later[0]
        print(f"RESULT super-recurrence: lowest peak {pk_e[imin]*100:.1f}% at {pk_t[imin]:.0f} T1; "
              f"first peak above the first return ({pk_e[0]*100:.2f}%) at {pk_t[j]:.0f} T1 = "
              f"{pk_t[j]/TR:.1f} T_R, value {pk_e[j]*100:.2f}%; max over run {pk_e[1:].max()*100:.3f}% at "
              f"{pk_t[1:][np.argmax(pk_e[1:])]:.0f} T1")
    # dt/2 agreement of peak sequence
    t2, e12, idx2 = long[0.05]
    m = min(len(idx), len(idx2), 60)
    print(f"   dt-halving: first {m} peak times max diff = {np.abs(t[idx[:m]]-t2[idx2[:m]]).max()/T1:.2f} T1,"
          f" peak values max diff = {np.abs(e1[idx[:m]]-e12[idx2[:m]]).max():.2e}")

    fig, ax = plt.subplots(figsize=(7.5, 3.6))
    ax.plot(t / T1, e1, color=SERIES[0], lw=0.3, alpha=0.35, label="mode-1 share E$_1$/ΣE")
    ax.plot(pk_t, pk_e, "o", ms=3, color=SERIES[1], label="peak of each recurrence")
    ax.set_xlabel("time  t / T$_1$")
    ax.set_ylabel("energy share of mode 1")
    ax.set_title("Recurrences of recurrences (super-recurrence), N = 32, α = 1/4")
    ax.set_xlim(0, t[-1] / T1)
    ax.set_ylim(0, 1.02)
    ax.legend(loc="lower right")
    save(fig, "k1/sa3_superrecurrence.png")

    scaling()


def scaling():
    """T_R/T_1 vs N and amplitude a (alpha fixed); compare with Toda's N^{3/2}/sqrt(a alpha) law."""
    print("Scaling check (alpha=1/4): N, a, eps=H/N, T_R/T1, Toda, ratio, closest return, rel_err")
    for n_ in (16, 32, 64):
        t1 = F.T1(n_)
        for a in (0.5, 1.0, 2.0):
            toda = 3 / (np.pi ** 1.5 * np.sqrt(2)) * n_ ** 1.5 / np.sqrt(a * ALPHA) * 2 * n_ / t1
            tm = 2.0 * toda
            t, Ek, err, info = F.run_fput(n_, ALPHA, 0.0, amp=a, t_max=tm * t1, dt=0.1,
                                          n_samples=int(tm * 40) + 1, full=True)
            e1 = F.shares(Ek)[:, 0]
            spp = (t[1] - t[0]) / t1
            idx, _ = find_peaks(e1, distance=max(1, int(0.4 * toda / spp)), prominence=0.1)
            idx = idx[t[idx] / t1 > 0.4 * toda]
            if len(idx):
                TR = t[idx[0]] / t1
                print(f"   N={n_:3d} a={a:.1f} eps={info['H0']/n_:.2e}  T_R={TR:7.1f}  Toda={toda:7.1f}  "
                      f"ratio={TR/toda:.3f}  return={e1[idx[0]]*100:.2f}%  err={err:.1e}")
            else:
                print(f"   N={n_:3d} a={a:.1f}: no clear recurrence peak  err={err:.1e}")


if __name__ == "__main__":
    main()
