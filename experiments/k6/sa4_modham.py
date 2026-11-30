"""K6.sa4: size of the integrator's modified Hamiltonian vs the physical nonlinearity (alpha, eps=1e-3).

Three numbers per (scheme, dt):
  (1) dispersion error: for the harmonic chain every splitting scheme acts mode by mode; the one-step
      map of mode k is a 2x2 matrix whose rotation angle gives the numerical frequency w~_k.
      delta_k = w~_k/w_k - 1 (exact, no simulation). The physical nonlinear frequency shifts at
      alpha-FPUT energy density eps are O(alpha^2 eps) ~ 1e-3 (order of magnitude only).
  (2) energy error on the anchor trajectory (mode 1, p=0, E = eps*N) over t in [0, T_short]:
      max|H - H0|/H0 = size of H~ - H on the orbit, fitted as C dt^p.
  (3) physical nonlinear energy scales on the same orbit: <|H3|>/H (cubic part, sum alpha r^3/3) and
      <H4T>/H with H4T = sum alpha^2 r^4/6, the quartic difference between alpha-FPUT and the Toda
      lattice with the same cubic term (V_Toda = r^2/2 + alpha r^3/3 + alpha^2 r^4/6 + ...), i.e. the
      size of the non-integrable part that drives equipartition at low eps.
Also the late-time energy error of the finished 1e8 anchor campaigns (if present).

    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa4_modham.py      # ~40 s
Writes experiments/k6/sa4_modham.txt and figures/k6/sa4_dispersion.png.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import sa4_core as C  # noqa: E402
from common import style, save, SERIES, INK2  # noqa: E402

N, ALPHA, EPS = 32, 1.0, 1e-3
DTS = (0.4, 0.2, 0.1, 0.05, 0.025)
SCHEMES = ("y4", "y6a")


def num_freq(scheme, w, dt):
    """Numerical frequency of a harmonic oscillator under the composed DKD scheme (exact)."""
    Cc, Dd = C.drift_kick(scheme)
    M = np.eye(2)
    drift = lambda c: np.array([[1.0, c * dt], [0.0, 1.0]])
    kick = lambda d: np.array([[1.0, 0.0], [-d * dt * w * w, 1.0]])
    M = drift(Cc[0]) @ M
    for s in range(Dd.size):
        M = drift(Cc[s + 1]) @ kick(Dd[s]) @ M
    tr = np.trace(M) / 2
    return np.arccos(np.clip(tr, -1, 1)) / dt


def orbit_scales(scheme, dt, T=2e4):
    q, p = C.initial_state(N, ALPHA, 0.0, EPS * N, "anchor")
    q, p = q[None, :].copy(), p[None, :].copy()
    H0 = C.hamiltonian(q, p, ALPHA, 0.0)[0]
    Cc, Dd = C.drift_kick(scheme)
    S, w = C.mode_matrix(N), C.omegas(N)
    Es, Ec, rm = np.zeros((1, N)), np.zeros((1, N)), np.full(1, np.inf)
    tau = 0.4  # sample every 0.4 time units
    nsub = int(round(tau / dt))
    nb = int(T / tau)
    Hs, h3, h4 = np.empty(nb), np.empty(nb), np.empty(nb)
    for i in range(nb):
        C.advance_blocks(q, p, ALPHA, 0.0, dt, Cc, Dd, nsub, 1, S, w, Es, Ec, rm)
        Hs[i] = C.hamiltonian(q, p, ALPHA, 0.0)[0]
        r = np.diff(np.concatenate([[0.0], q[0], [0.0]]))
        h3[i] = np.sum(ALPHA * r ** 3 / 3)
        h4[i] = np.sum(ALPHA ** 2 * r ** 4 / 6)
    return np.max(np.abs(Hs - H0)) / H0, np.mean(np.abs(h3)) / H0, np.mean(h4) / H0


def main():
    w = C.omegas(N)
    lines = ["# K6.sa4 modified-Hamiltonian / dispersion check, alpha-FPUT N=32, eps=1e-3", ""]
    lines.append("## (1) relative dispersion error delta_k = w~_k/w_k - 1 (exact, harmonic part)")
    lines.append("scheme  dt     |delta| mode 1   mode 8    mode 16   mode 24   mode 32   max_k")
    disp = {}
    for sch in SCHEMES:
        for dt in DTS:
            d = np.array([num_freq(sch, wk, dt) / wk - 1 for wk in w])
            disp[(sch, dt)] = d
            lines.append(f"{sch:5s} {dt:6.3f}  {abs(d[0]):9.2e} {abs(d[7]):9.2e} {abs(d[15]):9.2e} "
                         f"{abs(d[23]):9.2e} {abs(d[31]):9.2e} {np.max(np.abs(d)):9.2e}")
    lines += ["", "## (2)+(3) on the anchor orbit, t in [0, 2e4]: energy error vs physical nonlinear scales",
              "scheme  dt     max|H-H0|/H0   <|H3|>/H    <H4_nonToda>/H"]
    errs = {}
    for sch in SCHEMES:
        for dt in DTS[1:]:
            e, h3, h4 = orbit_scales(sch, dt)
            errs[(sch, dt)] = e
            lines.append(f"{sch:5s} {dt:6.3f}  {e:12.2e}   {h3:9.2e}   {h4:9.2e}")
        dts = np.array(DTS[1:])
        ee = np.array([errs[(sch, d)] for d in dts])
        sl = np.polyfit(np.log(dts), np.log(ee), 1)[0]
        lines.append(f"   fitted energy-error order for {sch}: {sl:.2f}")
    lines += ["", "## late-time energy error of the 1e8 anchor campaigns (if finished)"]
    import sa4_runs as R
    S = R.specs()
    for name in S:
        if name.startswith("a_anchor") and (C.CKPT / f"{name}.npz").exists():
            r = C.Campaign(S[name]).results()
            lines.append(f"{name:22s} t={r['t'][-1]:.1e}  max relerr {r['relerr'][-1, 0]:.2e}")
    txt = "\n".join(lines)
    print(txt)
    (HERE / "sa4_modham.txt").write_text(txt + "\n")

    style()
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    k = np.arange(1, N + 1)
    for i, dt in enumerate((0.2, 0.1, 0.05, 0.025)):
        ax.semilogy(k, np.abs(disp[("y4", dt)]), "-", color=SERIES[i], label=f"y4, dt = {dt}")
    ax.semilogy(k, np.abs(disp[("y6a", 0.1)]), "--", color=SERIES[4], label="y6a, dt = 0.1")
    ax.axhline(1e-3, color=INK2, lw=1, ls=":")
    ax.text(1.5, 1.3e-3, "physical scale alpha^2*eps = 1e-3 (order of magnitude)", color=INK2, fontsize=8)
    ax.set_xlabel("mode number k")
    ax.set_ylabel("|numerical/true frequency - 1|")
    ax.set_title("Integrator distortion of the chain's dispersion relation")
    ax.legend(loc="lower right")
    save(fig, "k6/sa4_dispersion.png")


if __name__ == "__main__":
    main()
