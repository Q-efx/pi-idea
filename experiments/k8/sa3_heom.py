"""K8.sa3 / C1 (memory, optional part b): HEOM cross-check of the non-RWA (spin-boson type) result.

Claim checked: with counter-rotating terms (coupling sigma_x X instead of the RWA sigma_+ b + h.c.),
the qubit started in |e> does NOT become exactly orthogonal to |e>; near the RWA zero time the
residual excited population is ~0.75 (g/w0)^2 (sa3_memory.py, pseudomode + mesolve).

Independent method: qutip's HEOM solver with a bath whose correlation function is exactly that of a
damped pseudomode at T = 0,
      C(t) = <X(t) X(0)> = g^2 exp(-(lam + i wc) t),   t >= 0,   X = g (a + a^+)
(Lorentzian spectral density of half-width lam centred at wc, on the whole real axis; the pseudomode
mapping of Tamascelli et al., PRL 120, 030402 (2018), to verify).  Split into qutip's real/imaginary parts:
      C_R = g^2 e^{-lam t} cos(wc t) = (g^2/2) [e^{-(lam+i wc)t} + e^{-(lam-i wc)t}]
      C_I = -g^2 e^{-lam t} sin(wc t) = (-i g^2/2) e^{-(lam+i wc)t} + (i g^2/2) e^{-(lam-i wc)t}
System: H_S = w0 s+ s-, coupling operator Q = sigma_x, w0 = wc = 1.
Compared with: the same model as qubit + damped mode (Lindblad sqrt(2 lam) a), qutip mesolve.

Also (pure dephasing, analytic, no run needed): with any continuous spectral density the decoherence
function Gamma(t) = int J(w) coth(beta w/2) (1 - cos w t)/w^2 dw is > 0 for every t > 0, so a |+> start
never becomes exactly orthogonal (F >= (1 - e^{-Gamma})/2 > 0).

Run: OMP_NUM_THREADS=1 .venv/bin/python experiments/k8/sa3_heom.py     (~1-3 min)
"""
import json
import time
from pathlib import Path

import numpy as np
import qutip as qt
from qutip.solver.heom import BosonicBath, HEOMSolver

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "k8" / "sa3_heom_results.json"
OPTS = {"atol": 1e-10, "rtol": 1e-9, "nsteps": 100000, "store_states": False, "progress_bar": False}


def pseudomode(g, lam, tlist, ncut=12):
    a = qt.tensor(qt.qeye(2), qt.destroy(ncut))
    sm = qt.tensor(qt.sigmam(), qt.qeye(ncut))
    H = sm.dag() * sm + a.dag() * a + g * (sm + sm.dag()) * (a + a.dag())
    psi0 = qt.ket2dm(qt.tensor(qt.basis(2, 0), qt.basis(ncut, 0)))
    r = qt.mesolve(H, psi0, tlist, [np.sqrt(2 * lam) * a], e_ops=[sm.dag() * sm],
                   options={"atol": 1e-11, "rtol": 1e-10, "nsteps": 100000})
    return np.real(np.array(r.expect[0]))


def heom(g, lam, tlist, depth, wc=1.0):
    sm = qt.sigmam()
    H = sm.dag() * sm
    Q = qt.sigmax()
    v1, v2 = lam + 1j * wc, lam - 1j * wc
    bath = BosonicBath(Q, [g * g / 2, g * g / 2], [v1, v2], [-1j * g * g / 2, 1j * g * g / 2], [v1, v2])
    solver = HEOMSolver(H, bath, max_depth=depth, options=OPTS)
    rho0 = qt.ket2dm(qt.basis(2, 0))
    r = solver.run(rho0, tlist, e_ops=[sm.dag() * sm])
    return np.real(np.array(r.expect[0]))


if __name__ == "__main__":
    t0 = time.time()
    rows = []
    for g, lam in [(0.1, 0.02), (0.3, 0.06)]:
        tz = (np.pi / 2 + np.arcsin(lam / (2 * g))) / (g * np.sqrt(1 - (lam / (2 * g)) ** 2))   # RWA first zero
        tlist = np.arange(0, 1.6 * tz, 0.01)
        P_pm = pseudomode(g, lam, tlist, ncut=10 if g < 0.2 else 20)
        win = (tlist > 0.5 * tz) & (tlist < 1.5 * tz)
        j_pm = np.nonzero(win)[0][np.argmin(P_pm[win])]
        print(f"g/w0={g}, lam={lam}: pseudomode+mesolve min P_e near t1 = {P_pm[j_pm]:.5e} at t = {tlist[j_pm]:.2f} "
              f"(RWA t1 = {tz:.2f});  /(g/w0)^2 = {P_pm[j_pm] / g ** 2:.4f}", flush=True)
        for depth in ([4, 6, 8, 10] if g < 0.2 else [6, 9, 12]):
            ts = time.time()
            P_h = heom(g, lam, tlist, depth)
            jh = np.nonzero(win)[0][np.argmin(P_h[win])]
            dev = float(np.max(np.abs(P_h - P_pm)))
            rows.append(dict(g=g, lam=lam, depth=depth, Pmin_heom=float(P_h[jh]), t_heom=float(tlist[jh]),
                             Pmin_pseudomode=float(P_pm[j_pm]), max_dev_vs_pseudomode=dev,
                             runtime=time.time() - ts))
            print(f"   HEOM depth {depth:2d}: min P_e = {P_h[jh]:.5e} at t = {tlist[jh]:.2f};"
                  f" max|P_HEOM - P_pseudomode| over the run = {dev:.2e}  ({time.time() - ts:.1f} s)", flush=True)
    # ---- part 2: a PHYSICAL spin-boson bath (positive frequencies, antisymmetric J, thermal):
    # underdamped Brownian J(w) = lam^2 Gam w / ((w0^2 - w^2)^2 + Gam^2 w^2), qutip convention
    # C(t) = (1/pi) int_0^inf J(w) [coth(w/2T) cos wt - i sin wt] dw.  Near w0 it is a Lorentzian of
    # half-width Gam/2 with (1/pi) int J ~ lam^2/(2 w0) = g_eff^2: lam = sqrt(2) * 0.1, Gam = 0.04 gives the
    # same g_eff ~ 0.1 and width 0.02 as the first case above.
    from qutip.solver.heom import UnderDampedBath
    print("\nphysical underdamped (Brownian) spin-boson bath, Q = sigma_x, w0 = wb = 1, g_eff ~ 0.1, Gam/2 = 0.02:",
          flush=True)
    phys = []
    g_eff, lam_pm = 0.1, 0.02
    tz = (np.pi / 2 + np.arcsin(lam_pm / (2 * g_eff))) / (g_eff * np.sqrt(1 - (lam_pm / (2 * g_eff)) ** 2))
    tlist = np.arange(0, 1.6 * tz, 0.01)
    win = (tlist > 0.5 * tz) & (tlist < 1.5 * tz)
    for T in [0.1, 0.05]:
        for Nk, depth in [(2, 6), (3, 8), (4, 8), (3, 10)]:
            ts = time.time()
            bath = UnderDampedBath(qt.sigmax(), lam=np.sqrt(2) * g_eff, gamma=2 * lam_pm, w0=1.0, T=T, Nk=Nk)
            solver = HEOMSolver(qt.sigmam().dag() * qt.sigmam(), bath, max_depth=depth, options=OPTS)
            r = solver.run(qt.ket2dm(qt.basis(2, 0)), tlist, e_ops=[qt.sigmam().dag() * qt.sigmam()])
            P = np.real(np.array(r.expect[0]))
            j = np.nonzero(win)[0][np.argmin(P[win])]
            phys.append(dict(T=T, Nk=Nk, depth=depth, Pmin=float(P[j]), t=float(tlist[j]), runtime=time.time() - ts))
            print(f"   T={T:4.2f} Nk={Nk} depth={depth:2d}: min P_e near t1 = {P[j]:.5e} at t = {tlist[j]:.2f}"
                  f"  ({time.time() - ts:.1f} s)", flush=True)
    OUT.write_text(json.dumps(dict(pseudomode_vs_heom=rows, physical_underdamped=phys), indent=1))
    print(f"results -> {OUT}\nruntime {time.time() - t0:.1f} s")
