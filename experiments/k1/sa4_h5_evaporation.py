"""K1.sa4 H5.4 -- evaporation: escapers leave, the bound remainder tightens and heats.

Plummer sphere, Henon units (G = M = 1, E = -1/4, t_cr = 2 sqrt 2), N = 128,
softening eps = 0.02, conservative KDK leapfrog for ~180 crossing times.
Escaper: specific energy e_i = v_i^2/2 + phi_i > 0 (velocity relative to the
bound centre of mass) AND distance > R_FAR from the density centre.
Bound remainder: particles with e_i < 0 (one refinement pass); its own
internal energy E_b = K_b + U_b and kinetic energy per unit mass K_b / M_b.

Run:  .venv/bin/python experiments/k1/sa4_h5_evaporation.py
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.path.insert(0, str(HERE))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from sa4_nbody import accel, run_block, energies, virial_W, plummer, lagrangian_radii, density_centre, potentials  # noqa: E402

R_FAR = 4.0


def bound_set(x, v, m, eps):
    b = np.ones(len(m), bool)
    for _ in range(3):
        vc = np.average(v[b], axis=0, weights=m[b])
        phi = potentials(x[b], m[b], eps * eps)
        e = np.full(len(m), np.inf)
        e[b] = 0.5 * np.sum((v[b] - vc) ** 2, axis=1) + phi
        # particles already outside the subset: test against the subset's potential
        out = ~b
        if out.any():
            d = x[out][:, None, :] - x[b][None, :, :]
            ph = -np.sum(m[b][None, :] / np.sqrt(np.sum(d * d, axis=2) + eps * eps), axis=1)
            e[out] = 0.5 * np.sum((v[out] - vc) ** 2, axis=1) + ph
        b_new = e < 0
        if (b_new == b).all():
            break
        b = b_new
    return b, e


def evolve(n, eps, dt, t_end, seed, dt_out=1.0):
    rng = np.random.default_rng(seed)
    x, v = plummer(n, rng)
    m = np.full(n, 1.0 / n)
    K, U = energies(x, v, m, eps)
    v *= np.sqrt(abs(virial_W(x, m, eps * eps)) / (2 * K))
    a = np.zeros_like(x); accel(x, m, eps * eps, a)
    K, U = energies(x, v, m, eps); E0 = K + U
    nout = int(round(t_end / dt_out)); per = int(round(dt_out / dt))
    keys = ("t", "nesc", "Mb", "Eb_per_m", "Kb_per_m", "Kcore", "Khalo", "QWb", "r10", "r50", "dE")
    out = {k: np.zeros(nout + 1) for k in keys}

    def rec(j, t):
        K, U = energies(x, v, m, eps)
        b, e = bound_set(x, v, m, eps)
        c = density_centre(x[b], m[b], nmin=max(8, b.sum() // 4))
        r = np.sqrt(np.sum((x - c) ** 2, axis=1))
        vc = np.average(v[b], axis=0, weights=m[b])
        Kb, Ub = energies(x[b], v[b] - vc, m[b], eps)
        r10, r50, _ = lagrangian_radii(x[b], m[b], c)
        # core = innermost 20% of the bound mass, halo = outermost 50%; K per unit mass about the bound COM
        rb = r[b]; o = np.argsort(rb); nb = b.sum()
        vb = v[b] - vc; mb = m[b]
        core, halo = o[: max(2, nb // 5)], o[nb // 2:]
        out["Kcore"][j] = 0.5 * np.sum(mb[core] * np.sum(vb[core] ** 2, 1)) / mb[core].sum()
        out["Khalo"][j] = 0.5 * np.sum(mb[halo] * np.sum(vb[halo] ** 2, 1)) / mb[halo].sum()
        out["QWb"][j] = 2 * Kb / abs(virial_W(x[b], m[b], eps * eps))
        out["t"][j] = t; out["nesc"][j] = np.sum((e > 0) & (r > R_FAR))
        out["Mb"][j] = m[b].sum(); out["Eb_per_m"][j] = (Kb + Ub) / m[b].sum()
        out["Kb_per_m"][j] = Kb / m[b].sum(); out["r10"][j] = r10; out["r50"][j] = r50
        out["dE"][j] = abs(K + U - E0) / abs(E0)
    rec(0, 0.0)
    for j in range(1, nout + 1):
        run_block(x, v, m, a, eps * eps, dt, per, True, 0.0, 0, 1.0)
        rec(j, j * per * dt)
    return out


def main():
    t0 = time.time()
    n, eps, dt, t_end = 128, 0.02, 1e-3, 500.0
    t_cr = 2 * np.sqrt(2)
    r_h = 0.77
    t_rh = 0.138 * n * r_h ** 1.5 / np.log(0.11 * n)   # Spitzer half-mass relaxation time, G=M=1
    print(f"N={n}, eps={eps}, dt={dt}, t_end={t_end} = {t_end/t_cr:.0f} t_cr; "
          f"initial half-mass relaxation time t_rh ~ {t_rh:.1f} (Spitzer formula, ln(0.11 N))")
    runs = []
    for seed in (1, 2):
        o = evolve(n, eps, dt, t_end, seed)
        runs.append(o)
        k = len(o["t"]) // 10
        print(f"seed {seed}: max |dE/E| = {o['dE'].max():.1e};  escapers (e>0, r>{R_FAR}): "
              f"{int(o['nesc'][-1])}/{n} = {100*o['nesc'][-1]/n:.0f}%;  bound mass {o['Mb'][0]:.3f} -> {o['Mb'][-1]:.3f}")
        print(f"   bound remainder, first 10% vs last 10% of the run:  E_b/M_b {o['Eb_per_m'][:k].mean():.3f} -> "
              f"{o['Eb_per_m'][-k:].mean():.3f};  K_b/M_b {o['Kb_per_m'][:k].mean():.3f} -> {o['Kb_per_m'][-k:].mean():.3f};"
              f"  r10 {o['r10'][:k].mean():.3f} -> {o['r10'][-k:].mean():.3f};  r50 {o['r50'][:k].mean():.3f} -> {o['r50'][-k:].mean():.3f}")
        print(f"   core (inner 20% of bound mass) K per unit mass {o['Kcore'][:k].mean():.3f} -> {o['Kcore'][-k:].mean():.3f};"
              f"  halo (outer 50%) {o['Khalo'][:k].mean():.3f} -> {o['Khalo'][-k:].mean():.3f};"
              f"  bound 2K/|W| {o['QWb'][:k].mean():.2f} -> {o['QWb'][-k:].mean():.2f}")
        print(f"   r10 / eps at the end = {o['r10'][-k:].mean()/eps:.1f}  (core has collapsed to the softening scale"
              f" if this is ~1: binding energy there is softening-limited)")
    print(f"wall time {time.time()-t0:.0f} s")

    style()
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
    ax = axs[0]
    for o, s in zip(runs, (0, 1)):
        ax.plot(o["t"] / t_rh, 100 * o["nesc"] / n, color=SERIES[3], lw=1.6 - 0.6 * s, ls=["-", "--"][s],
                label=f"escapers, run {s+1}")
    ax.set_xlabel("time  [initial half-mass relaxation times]"); ax.set_ylabel("escaped particles  [% of N]")
    ax.set_title("Stars evaporate one by one")
    ax.legend(loc="upper left")
    ax = axs[1]
    w = 20
    sm = lambda y: np.convolve(y, np.ones(w) / w, mode="valid")
    for o, s in zip(runs, (0, 1)):
        ls = ["-", "--"][s]
        tt = sm(o["t"] / t_rh)
        ax.plot(o["t"] / t_rh, o["Eb_per_m"] / o["Eb_per_m"][0], color=SERIES[0], ls=ls, lw=1.4,
                label=f"binding energy per unit mass of the bound part, run {s+1}")
        ax.plot(tt, sm(o["Kcore"]) / o["Kcore"][:w].mean(), color=SERIES[1], ls=ls, lw=1.4,
                label=f"core 'temperature' (K per mass, inner 20%), run {s+1}")
        ax.plot(tt, sm(o["Khalo"]) / o["Khalo"][:w].mean(), color=SERIES[2], ls=ls, lw=1.0,
                label=f"halo 'temperature' (outer 50%), run {s+1}")
    ax.axhline(1, color=INK2, lw=0.8)
    ax.set_xlabel("time  [initial half-mass relaxation times]"); ax.set_ylabel("value / initial value")
    ax.set_title("Core: tighter and hotter. Halo: expands and cools")
    ax.legend(loc="upper left", fontsize=7)
    fig.suptitle(f"H5.4  Plummer N = {n}, ε = {eps}, conservative KDK, max |ΔE/E| = "
                 f"{max(o['dE'].max() for o in runs):.0e}", fontsize=10, color=INK2)
    save(fig, "k1/sa4_evaporation.png")


if __name__ == "__main__":
    main()
