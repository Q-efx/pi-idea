"""K8.sa4 D3 summary: tables and figures from experiments/k8/sa4_chain_{ed,kry,model}.csv (no dynamics).

    .venv/bin/python experiments/k8/sa4_chain_analyze.py        # ~3 s
Writes experiments/k8/sa4_chain_summary.txt, figures/k8/sa4_d3_meter.png, figures/k8/sa4_d3_factorisation.png.
Errors: standard errors over disorder realisations (the 3 starts of one realisation are averaged first).
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = ROOT / "experiments" / "k8"
G = np.exp(np.euler_gamma - 1)
K6 = {8: 0.737, 10: 0.781, 12: 0.888, 14: 0.895}      # K6 sa3 time-averaged meter, W = 1, mid starts
OUT = []


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def read(name):
    f = HERE / name
    if not f.exists():
        return None
    return np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)


def by_real(d, col, N, W=1.0):
    m = (d["N"] == N) & np.isclose(d["W"], W)
    reals = np.unique(d["real"][m])
    v = np.array([np.mean(d[col][m & (d["real"] == r)]) for r in reals])
    return v


def ms(v):
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan, 0
    return v.mean(), (v.std(ddof=1) / np.sqrt(v.size) if v.size > 1 else np.nan), v.size


def main():
    ed, kry, mod = read("sa4_chain_ed.csv"), read("sa4_chain_kry.csv"), read("sa4_chain_model.csv")
    rows = {}
    p("## D3: random-field XXZ chain, W = 1, mid starts (3 per realisation); meter = e^S/D over configurations")
    p("ED (N <= 14): exact diagonal-ensemble (time-averaged) meter vs the sampled estimator (K = 160 samples in "
      "[500, 4475]) and the Gaussian-LDOS envelope model")
    p("N   D      #real  exact DE meter     corrected est. - exact   raw est. - exact   model meter       exact/model   "
      "snapshot(K6 times)  ratio K6-style      ratio (sampled)")
    if ed is not None:
        for N in sorted(np.unique(ed["N"])):
            ex = by_real(ed, "ta_exact", N)
            cr = by_real(ed, "ta_corr", N) - ex
            rw = by_real(ed, "ta_raw", N) - ex
            mo = by_real(ed, "model_meter", N)
            sn = by_real(ed, "snap_late", N)
            r1 = by_real(ed, "ratio_exact", N)
            r2 = by_real(ed, "ratio_corr", N)
            D = int(ed["D"][ed["N"] == N][0])
            e = ms(ex)
            rl = by_real(ed, "snap_samples", N) / (G * ex)
            rows[N] = dict(D=D, meter=e, model=ms(mo), ratio=ms(r1), ratio_s=ms(r2), ratio_late=ms(rl), src="ED",
                           snap=ms(sn), bias=ms(cr), ratio_em=ms(ex / mo))
            p(f"{N:2d} {D:6d} {e[2]:4d}   {e[0]:.4f} ± {e[1]:.4f}    {ms(cr)[0]:+.4f} ± {ms(cr)[1]:.4f}      "
              f"{ms(rw)[0]:+.4f} ± {ms(rw)[1]:.4f}   {ms(mo)[0]:.4f} ± {ms(mo)[1]:.4f}   {ms(ex / mo)[0]:.4f}        "
              f"{ms(sn)[0]:.4f}            {ms(r1)[0]:.4f} ± {ms(r1)[1]:.4f}   {ms(r2)[0]:.4f} ± {ms(r2)[1]:.4f}")
    if kry is not None:
        p("")
        p("Chebyshev (N >= 16): sampled estimator of the time-averaged meter (no exact value available; the raw estimator "
      "is used because it matches the exact value best at N <= 14)")
        p("N   D       #real  raw est. (used)    corrected est.     half1 - half2       model meter       raw/model     "
          "snapshot(K6 times)  ratio (sampled)    cheb terms/step")
        for N in sorted(np.unique(kry["N"])):
            cr = by_real(kry, "ta_raw", N)
            cc = by_real(kry, "ta_corr", N)
            h = by_real(kry, "ta_half1", N) - by_real(kry, "ta_half2", N)
            mo = by_real(kry, "model_meter", N)
            sn = by_real(kry, "snap_late", N)
            r2 = by_real(kry, "ratio_corr", N)
            r3 = sn / (G * cr)        # K6-style ratio with the raw estimator in place of the exact time average
            rl = by_real(kry, "snap_samples", N) / (G * cr)
            D = int(kry["D"][kry["N"] == N][0])
            e = ms(cr)
            rows[N] = dict(D=D, meter=e, model=ms(mo), ratio_s=ms(r2), ratio=ms(r3), ratio_late=ms(rl), src="Krylov",
                           snap=ms(sn), ratio_em=ms(cr / mo))
            p(f"   N = {N}: factorisation ratio with the raw estimator: snapshots at K6's 24 times (200-2000) "
              f"{ms(r3)[0]:.4f} ± {ms(r3)[1]:.4f}; snapshots in [500, 4475] {ms(rl)[0]:.4f} ± {ms(rl)[1]:.4f}")
            p(f"{N:2d} {D:7d} {e[2]:4d}   {e[0]:.4f} ± {e[1]:.4f}   {ms(cc)[0]:.4f} ± {ms(cc)[1]:.4f}   {ms(h)[0]:+.4f} ± {ms(h)[1]:.4f}   "
              f"{ms(mo)[0]:.4f} ± {ms(mo)[1]:.4f}   {ms(cr / mo)[0]:.4f}        {ms(sn)[0]:.4f}            "
              f"{ms(r2)[0]:.4f} ± {ms(r2)[1]:.4f}   {int(np.median(kry['cheb_terms'][kry['N'] == N]))}")
    if mod is not None:
        p("")
        p("Envelope model alone (no dynamics), all realisations computed:")
        for N in sorted(np.unique(mod["N"])):
            mo = by_real(mod, "model_meter", N)
            e = ms(mo)
            p(f"   N = {N}: model meter {e[0]:.4f} ± {e[1]:.4f} ({e[2]} realisations)")
            rows.setdefault(N, {}).setdefault("model_only", e)
    a, b = 1.1667, None
    x = a ** 2 / (2 * a + 1)
    p(f"Asymptotic envelope model (N -> infinity, Gaussian, W = 1: r = var(eps_s)/sig^2 = (1/16 + 1/12)/(1/8) = {a:.4f}): "
      f"meter = {(1 + x) ** -0.5 * np.exp(x / (2 * (1 + x))):.4f}")
    (HERE / "sa4_chain_summary.txt").write_text("\n".join(OUT) + "\n")
    figures(rows, (1 + x) ** -0.5 * np.exp(x / (2 * (1 + x))))


def figures(rows, asym):
    if not rows:
        return
    style()
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    Ns = sorted(n for n in rows if "meter" in rows[n])
    for src, col, mk, lab in (("ED", SERIES[0], "o", "time-averaged meter, exact (ED)"),
                              ("Krylov", SERIES[1], "s", "time-averaged meter, Chebyshev + sampled (raw) estimator")):
        n_ = [n for n in Ns if rows[n]["src"] == src]
        if n_:
            ax.errorbar(n_, [rows[n]["meter"][0] for n in n_], yerr=[rows[n]["meter"][1] for n in n_], fmt=mk,
                        color=col, ms=6, capsize=3, label=lab)
    nm = sorted(n for n in rows if "model" in rows[n] or "model_only" in rows[n])
    ax.plot(nm, [rows[n].get("model", rows[n].get("model_only"))[0] for n in nm], "d--", color=SERIES[2],
            label="Gaussian-LDOS envelope model (same realisations)")
    n6 = sorted(K6)
    ax.plot(n6, [K6[n] for n in n6], "x", color=INK2, ms=7, label="K6 (sa3), 4-60 realisations")
    ax.axhline(asym, color=SERIES[2], ls=":", lw=1.2)
    ax.text(8.2, asym + 0.004, f"envelope model, N -> infinity: {asym:.3f}", color=SERIES[2], fontsize=7)
    ax.axhline(1.0, color=INK2, ls="-", lw=0.8)
    ax.set_xlabel("chain length N (Sz = 0 sector, D = C(N, N/2))")
    ax.set_ylabel("equality meter e^S / D of the time-averaged shares")
    ax.set_title("Quantum chain (W = 1): does the time-averaged meter reach 1?")
    ax.legend(fontsize=7, loc="lower right")
    save(fig, "k8/sa4_d3_meter.png")
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    for key, col, mk, lab in (("ratio", SERIES[0], "o", "snapshots at K6's 24 times in [200, 2000]"),
                              ("ratio_late", SERIES[1], "s", "snapshots at 160 times in [500, 4475]")):
        n_ = [n for n in Ns if key in rows[n]]
        if n_:
            ax.errorbar(n_, [rows[n][key][0] for n in n_], yerr=[rows[n][key][1] for n in n_], fmt=mk + "-",
                        color=col, capsize=3, label=lab)
    ax.axhline(1.0, color=INK2, lw=0.8)
    ax.set_xlabel("chain length N")
    ax.set_ylabel("snapshot meter / (e^(gamma-1) x time-averaged meter)")
    ax.text(8.1, 0.972, "time average: exact (ED) for N <= 14, raw sampled estimator for N >= 16", fontsize=7, color=INK2)
    ax.set_title("K6 claim 32: snapshot meter = e^(gamma-1) x time-averaged meter")
    ax.legend(fontsize=7, loc="upper right")
    save(fig, "k8/sa4_d3_factorisation.png")


if __name__ == "__main__":
    main()
