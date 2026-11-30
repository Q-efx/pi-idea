"""K8.sa3 / C3: the rotational speed limit for spin j.

A rotation by angle phi about z is evolution with generator J_z and "time" phi (hbar = 1):
    psi(phi) = exp(-i phi J_z) psi,   A(phi) = <psi|psi(phi)> = sum_m p_m exp(-i m phi),
so Mandelstam-Tamm reads  dJ_z * phi >= arccos sqrt F   (orthogonal: dJ_z * phi_perp >= pi/2),
and Margolus-Levitin  (<J_z> - m_min) * phi_perp >= pi/2 (m_min = lowest occupied m).
Quantum Fisher information for a pure state and generator J_z: F_Q = 4 dJ_z^2 (Braunstein & Caves
1994), so MT is  phi_perp >= pi / sqrt(F_Q)  and the one-shot Cramer-Rao limit is dphi >= 1/sqrt(F_Q).

States (j = 1/2 ... 50), all rotated about z:
  cat       (|j,j> + |j,-j>)/sqrt2                 (= GHZ state of N = 2j spin-1/2)
  coherent  |j,j> along x (perpendicular to z)     (= N spin-1/2 all along x, a product state)
  Dicke     J_x eigenstate with the smallest |m|   (|j,0>_x for integer j)
  arm       one-arm interferometer (|1>|j,j> + |2>|j,j>)/sqrt2, generator P_1 (x) J_z
            (K4 claim 25b's neutron set-up for spin j)
Also: Fubini-Study path length vs distance (geodesic efficiency) and the Aharonov-Anandan
geometric phase of the cyclic evolutions (link to K3: great-circle Berry phase pi).

Run: OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa3_spin.py     (~20 s)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))
import matplotlib.pyplot as plt  # noqa: E402

from common import SERIES, save, style  # noqa: E402

HP = 0.5 * np.pi
OUT = ROOT / "experiments" / "k8" / "sa3_spin_results.json"
A99 = np.arccos(0.1)       # Fubini-Study angle for F = 0.01 (99% change)


def jmats(j):
    m = np.arange(j, -j - 1, -1)                      # m = j, j-1, ..., -j
    Jz = np.diag(m)
    jp = np.zeros((len(m), len(m)))
    for k in range(1, len(m)):
        jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    Jx = (jp + jp.T) / 2
    Jy = (jp - jp.T) / 2j
    return m, Jx, Jy, Jz


def states(j):
    m, Jx, Jy, Jz = jmats(j)
    d = len(m)
    cat = np.zeros(d, complex); cat[0] = cat[-1] = 1 / np.sqrt(2)
    if j == 0.5:
        cat = np.array([1, 1], complex) / np.sqrt(2)
    Ry = expm(-1j * HP * Jy)                           # z -> x
    top = np.zeros(d, complex); top[0] = 1
    coh = Ry @ top
    k0 = int(np.argmin(np.abs(m)))                     # smallest |m| (m = 0 or 1/2)
    mid = np.zeros(d, complex); mid[k0] = 1
    dicke = Ry @ mid
    return m, dict(cat=cat, coherent=coh, dicke=dicke)


def amp(m, p, phi):
    return np.exp(-1j * np.outer(np.atleast_1d(phi), m)) @ p


def real_amp(m, p, phi):
    """e^{i <m> phi} A(phi): real for distributions symmetric about their mean (all states used here)."""
    mz = p @ m
    return np.exp(1j * mz * np.atleast_1d(phi)) * amp(m, p, phi)


def first_angle(m, p, Fstar, phimax=2 * np.pi + 1e-9, exact_zero=False):
    """first phi with F <= Fstar, or (exact_zero) the first sign change of the real amplitude
    e^{i<m>phi} A(phi) (an odd-order, i.e. exact and robustly located, zero)."""
    W = m.max() - m.min()
    n = int(np.ceil(phimax * W / (2 * np.pi) * 400)) + 4001
    ph = np.linspace(1e-12, phimax, n)
    if exact_zero:
        Ar = real_amp(m, p, ph)
        assert np.max(np.abs(Ar.imag)) < 1e-10, "distribution not symmetric about its mean"
        a = Ar.real
        idx = np.nonzero(np.sign(a[1:]) * np.sign(a[:-1]) < 0)[0]
        if len(idx) == 0:
            return None, float(np.min(np.abs(a)))
        k = idx[0]
        z = brentq(lambda s: real_amp(m, p, s)[0].real, ph[k], ph[k + 1], xtol=1e-15)
        return z, abs(amp(m, p, z)[0]) ** 2
    F = np.abs(amp(m, p, ph)) ** 2
    j0 = np.nonzero(F <= Fstar)[0]
    if len(j0) == 0:
        return None, float(F.min())
    k = j0[0]
    return brentq(lambda s: abs(amp(m, p, s)[0]) ** 2 - Fstar, ph[k - 1], ph[k], xtol=1e-15), Fstar


def analyse(j):
    m, S = states(j)
    out = {}
    for name, psi in S.items():
        p = np.abs(psi) ** 2
        mz = p @ m
        dJ = np.sqrt(max(p @ m ** 2 - mz ** 2, 0.0))
        mmin = m[p > 1e-14].min()
        phz, _ = first_angle(m, p, 0.0, exact_zero=True)
        extra = {}
        if name == "coherent":
            # A(phi) = cos^{2j}(phi/2) exactly (zero of order 2j at pi; no sign change for integer j)
            ph = np.linspace(0, 2 * np.pi, 20001)
            dev = float(np.max(np.abs(real_amp(m, p, ph) - np.cos(ph / 2) ** (2 * j))))
            extra = dict(max_dev_from_cos2j=dev, zero_order=2 * j)
            phz = np.pi if dev < 1e-12 else phz
        ph99, _ = first_angle(m, p, 0.01)
        out[name] = dict(**extra, dJ=dJ, QFI=4 * dJ * dJ, mean_minus_min=mz - mmin,
                         phi_perp=phz, phi_99=ph99,
                         MT_ratio_perp=(dJ * phz / HP) if phz else None,
                         ML_ratio_perp=((mz - mmin) * phz / HP) if phz else None,
                         MT_ratio_99=dJ * ph99 / A99,
                         phi_perp_times_sqrtFQ_over_pi=(phz * 2 * dJ / np.pi) if phz else None)
    # one-arm interferometer: eigenvalues 0 (arm 2) and j (arm 1, m = j): A = (1 + e^{-i j phi})/2
    marm = np.array([0.0, j]); parm = np.array([0.5, 0.5])
    phz, _ = first_angle(marm, parm, 0.0, phimax=4 * np.pi + 1e-9, exact_zero=True)
    out["arm"] = dict(dJ=j / 2, phi_perp=phz, MT_ratio_perp=(j / 2) * phz / HP, predicted=np.pi / j)
    return out


def geometric(j):
    """Fubini-Study efficiency and Aharonov-Anandan phase of the cyclic evolutions."""
    m, S = states(j)
    res = {}
    # cat: cyclic at phi_c = pi/j (A = cos(j phi) = -1)
    for name, phic in [("cat", np.pi / j), ("coherent", 2 * np.pi)]:
        p = np.abs(S[name]) ** 2
        Ac = amp(m, p, phic)[0]
        mz = p @ m
        total = np.angle(Ac)
        dyn = -mz * phic
        # Bargmann (gauge-invariant) discretisation of the geometric phase
        K = 4000
        ph = np.linspace(0, phic, K + 1)
        psis = np.exp(-1j * np.outer(ph, m)) * S[name][None, :]
        prod = np.prod(np.einsum("ij,ij->i", psis[:-1].conj(), psis[1:]))
        prod *= np.vdot(psis[-1], psis[0])
        bargmann = -np.angle(prod)
        res[name] = dict(cycle_angle=phic, total_phase=float(total), dynamical=float(dyn),
                         geometric=float((total - dyn + np.pi) % (2 * np.pi) - np.pi),
                         geometric_bargmann=float((bargmann + np.pi) % (2 * np.pi) - np.pi), A_cycle=complex(Ac))
    # efficiency (FS distance / path length) at the orthogonal point of the cat and of the coherent state
    for name, phi in [("cat", np.pi / (2 * j)), ("coherent", np.pi)]:
        p = np.abs(S[name]) ** 2
        dJ = np.sqrt(p @ m ** 2 - (p @ m) ** 2)
        F = abs(amp(m, p, phi)[0]) ** 2
        res[name]["FS_efficiency_at_perp"] = float(np.arccos(np.sqrt(min(F, 1.0))) / (dJ * phi))
    return res


def main():
    js = [0.5, 1, 1.5, 2, 3, 5, 10, 20, 30, 50]
    table = {}
    print("=== rotation about z: first exact-orthogonality angle phi_perp and 99%-change angle phi_99 ===")
    print(f"{'j':>5} | {'cat phi_perp':>12} {'pi/2j':>8} {'MT':>8} {'phi99':>8} | {'coh phi_perp':>12} "
          f"{'MT':>7} {'phi99':>7} {'99/MT':>6} | {'Dicke phi_perp':>14} {'MT':>6} | {'arm':>7} {'pi/j':>7}")
    for j in js:
        r = analyse(j)
        table[str(j)] = r
        c, h, dk, a = r["cat"], r["coherent"], r["dicke"], r["arm"]
        dks = f"{dk['phi_perp']:.6f}" if dk["phi_perp"] else "never"
        dkr = f"{dk['MT_ratio_perp']:.4f}" if dk["phi_perp"] else "-"
        print(f"{j:5.1f} | {c['phi_perp']:12.9f} {np.pi / (2 * j):8.5f} {c['MT_ratio_perp']:8.6f} {c['phi_99']:8.5f} |"
              f" {h['phi_perp'] if h['phi_perp'] else float('nan'):12.9f} {h['MT_ratio_perp'] or float('nan'):7.3f}"
              f" {h['phi_99']:7.4f} {h['MT_ratio_99']:6.3f} | {dks:>14} {dkr:>6} | {a['phi_perp']:7.4f} {a['predicted']:7.4f}")
    print("\n  QFI (= 4 dJ^2) and the one-shot Cramer-Rao limit; N = 2j spin-1/2:")
    for j in js:
        c, h = table[str(j)]["cat"], table[str(j)]["coherent"]
        print(f"   j={j:5.1f} N={int(2 * j):3d}: F_Q cat {c['QFI']:9.1f} (N^2 = {(2 * j) ** 2:8.1f}),"
              f" coherent {h['QFI']:7.2f} (N = {2 * j:5.1f});  phi_perp*sqrt(F_Q)/pi: cat {c['phi_perp_times_sqrtFQ_over_pi']:.6f},"
              f" coherent {h['phi_perp_times_sqrtFQ_over_pi']:.4f}, Dicke "
              f"{table[str(j)]['dicke']['phi_perp_times_sqrtFQ_over_pi'] or float('nan'):.4f}")
    # asymptotics
    print("\n  large-j checks:")
    j = 50
    h = table["50"]["coherent"]
    print(f"   coherent phi_99 * sqrt(j) = {h['phi_99'] * np.sqrt(j):.5f}  vs sqrt(2 ln 100) = {np.sqrt(2 * np.log(100)):.5f}")
    print(f"   cat phi_99 * j = {table['50']['cat']['phi_99'] * 50:.6f}  vs arccos(0.1) = {A99:.6f}")
    dk = table["50"]["dicke"]
    from scipy.special import jn_zeros
    print(f"   Dicke phi_perp * (j+1/2) = {dk['phi_perp'] * 50.5:.5f}  vs first Bessel zero j01 = {jn_zeros(0, 1)[0]:.5f}")
    geo = {}
    print("\n=== geometry: Aharonov-Anandan phase of the cyclic evolution, FS efficiency at the orthogonal point ===")
    for j in [0.5, 1, 2, 5, 50]:
        g = geometric(j)
        geo[str(j)] = g
        c, h = g["cat"], g["coherent"]
        print(f"  j={j:4.1f}: cat cycle {c['cycle_angle']:.5f} rad: total {c['total_phase']:+.6f}, dyn {c['dynamical']:+.6f},"
              f" geometric {c['geometric']:+.6f} (Bargmann {c['geometric_bargmann']:+.6f}), FS eff {c['FS_efficiency_at_perp']:.6f}"
              f" | coherent cycle 2pi: geometric {h['geometric']:+.6f} (Bargmann {h['geometric_bargmann']:+.6f}),"
              f" FS eff at pi {h['FS_efficiency_at_perp']:.5f} (1/sqrt(2j) = {1 / np.sqrt(2 * j):.5f})")
    return table, geo


def figures(table):
    style()
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    j = 5
    m, S = states(j)
    ph = np.linspace(0, np.pi, 3001)
    for k, (name, lab) in enumerate([("cat", "cat (|5,5⟩+|5,−5⟩)/√2"), ("dicke", "Dicke |5,0⟩ along x"),
                                     ("coherent", "coherent |5,5⟩ along x")]):
        p = np.abs(S[name]) ** 2
        ax[0].plot(ph / np.pi, np.abs(amp(m, p, ph)) ** 2, color=SERIES[k], label=lab)
    ax[0].axvline(1 / (2 * j), color="#666666", ls=":", lw=1.2, label="π/(2j): fastest possible 100% change")
    ax[0].set_xlabel("rotation angle about z  (units of π)")
    ax[0].set_ylabel("overlap with the unrotated state  F")
    ax[0].set_title("Spin j = 5 turned about z: how much turn for a 100% change?")
    ax[0].legend(fontsize=7.5, loc="center right")
    rows = [table[k] for k in sorted(table, key=float)]
    jj = np.array(sorted(float(k) for k in table))
    cat_p = [r["cat"]["phi_perp"] for r in rows]
    cat_9 = [r["cat"]["phi_99"] for r in rows]
    coh_p = [r["coherent"]["phi_perp"] for r in rows]
    coh_9 = [r["coherent"]["phi_99"] for r in rows]
    dk_p = [r["dicke"]["phi_perp"] if r["dicke"]["phi_perp"] else np.nan for r in rows]
    ax[1].plot(jj, coh_p, "o-", color=SERIES[2], label="coherent: 100% change (always π)")
    ax[1].plot(jj, coh_9, "o--", color=SERIES[2], mfc="none", label="coherent: 99% change (~3.03/√j)")
    ax[1].plot(jj, dk_p, "s-", color=SERIES[1], label="Dicke: 100% change (~2.40/(j+½))")
    ax[1].plot(jj, cat_p, "o-", color=SERIES[0], label="cat: 100% change = π/(2j)")
    ax[1].plot(jj, cat_9, "o--", color=SERIES[0], mfc="none", label="cat: 99% change = 1.47/j")
    ax[1].set_xscale("log"); ax[1].set_yscale("log")
    ax[1].set_xlabel("spin j   (N = 2j spin-½ particles)")
    ax[1].set_ylabel("rotation angle needed (rad)")
    ax[1].set_title("Turn needed for a 100% (or 99%) change")
    ax[1].legend(fontsize=7, loc="lower left")
    save(fig, "k8/sa3_spin.png")


if __name__ == "__main__":
    t0 = time.time()
    table, geo = main()
    figures(table)
    OUT.write_text(json.dumps(dict(table=table, geometry=geo), indent=1,
                              default=lambda o: [o.real, o.imag] if isinstance(o, complex) else float(o)))
    print(f"\nresults -> {OUT}\nruntime {time.time() - t0:.1f} s")
