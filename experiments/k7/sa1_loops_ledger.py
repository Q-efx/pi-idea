"""K7.sa1 A4.2 - Energy ledger of two attracting circuits (coaxial circular loops).

Loop 1 (radius a1 = 0.5 m) is fixed; loop 2 (radius a2 = 0.3 m, mass 0.05 kg, on a
frictionless rail along the common axis) moves.  Because a2 < a1 it can pass through
loop 1 and oscillate.  Thin copper wire, radius w = 1 mm.
  Mutual inductance (Maxwell's formula for coaxial filaments; e.g. Jackson / Grover,
  to verify):  M = mu0 sqrt(a1 a2) [(2/k - k) K(k) - (2/k) E(k)],
               k^2 = 4 a1 a2 / ((a1+a2)^2 + z^2)        (checked here against the
               Neumann double integral and dM/dz against mpmath)
  Self-inductance of a thin ring: L = mu0 a (ln(8a/w) - 2 + Y), Y = 1/4 uniform current
  (to verify); the ledger does not depend on the value.
Force on loop 2: F = I1 I2 dM/dz (any circuit; at fixed I or fixed flux alike).
Field energy W = 1/2 L1 I1^2 + 1/2 L2 I2^2 + M I1 I2.

(a) constant currents (ideal current sources): source work = 2 dW, mechanical = dW
(b) constant fluxes (superconducting, R = 0, no source): mechanical = -dW
(c) real circuits: voltage sources + resistance: source = dW + dKE + Joule
Integrators:
  * discrete-gradient (energy-consistent) midpoint scheme for (a), (b): the force over
    a step is the exact finite difference of the energy -> ledger closes to round-off;
  * DOP853 (rtol 1e-13) with the ledger integrals as extra state variables, all cases.

Run:  .venv/bin/python experiments/k7/sa1_loops_ledger.py   (about 30 s)
"""
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipe, ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from common import SERIES, INK2, mu0, save, style  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

A1, A2, W_R = 0.5, 0.3, 1e-3
MASS = 0.05
I0 = 100.0
Z0 = 0.4
L1 = mu0 * A1 * (np.log(8 * A1 / W_R) - 1.75)
L2 = mu0 * A2 * (np.log(8 * A2 / W_R) - 1.75)


def M(z):
    k2 = 4 * A1 * A2 / ((A1 + A2) ** 2 + z * z)
    k = np.sqrt(k2)
    return mu0 * np.sqrt(A1 * A2) * ((2 / k - k) * ellipk(k2) - 2 / k * ellipe(k2))


def dMdz(z):
    s = (A1 + A2) ** 2 + z * z
    k2 = 4 * A1 * A2 / s
    k = np.sqrt(k2)
    K, E = ellipk(k2), ellipe(k2)
    fk = (2 - k2) * E / (k2 * (1 - k2)) - 2 * K / k2          # d/dk of the bracket (own derivation)
    return mu0 * np.sqrt(A1 * A2) * fk * (-k * z / s)


def M_neumann(z):
    f = lambda ph: np.cos(ph) / np.sqrt(A1 ** 2 + A2 ** 2 + z * z - 2 * A1 * A2 * np.cos(ph))
    return mu0 * A1 * A2 / 2 * quad(f, 0, 2 * np.pi, epsabs=0, epsrel=1e-13, limit=200)[0]


def M_mp(z):
    z = mp.mpf(z)
    k2 = 4 * mp.mpf(A1) * A2 / ((A1 + A2) ** 2 + z * z)
    k = mp.sqrt(k2)
    return mp.mpf(mu0) * mp.sqrt(mp.mpf(A1) * A2) * ((2 / k - k) * mp.ellipk(k2) - 2 / k * mp.ellipe(k2))


def W_I(z, I1, I2):
    return 0.5 * L1 * I1 ** 2 + 0.5 * L2 * I2 ** 2 + M(z) * I1 * I2


def currents_flux(z, Phi):
    m = M(z)
    det = L1 * L2 - m * m
    return (L2 * Phi[0] - m * Phi[1]) / det, (L1 * Phi[1] - m * Phi[0]) / det


def W_flux(z, Phi):
    I1, I2 = currents_flux(z, Phi)
    return 0.5 * (Phi[0] * I1 + Phi[1] * I2)


# ------------------------------------------------------------ discrete gradient
def dg_run(mode, I1, I2, R, dt, nsteps):
    """mode 'I' (constant currents) or 'Phi' (constant fluxes, R = 0)."""
    z, v = Z0, 0.0
    if mode == "I":
        energy = lambda zz: W_I(zz, I1, I2)
    else:
        Phi = (L1 * I1 + M(Z0) * I2, L2 * I2 + M(Z0) * I1)
        energy = lambda zz: W_flux(zz, Phi)
    W0 = energy(z)
    src = joule = mech = 0.0
    T, Z, V, Wf, S, J, KE, Mech = [0.0], [z], [v], [0.0], [0.0], [0.0], [0.0], [0.0]
    for n in range(nsteps):
        # solve for z_new: m (v_new - v) = dt * Fbar, z_new = z + dt (v + v_new)/2,
        # Fbar = -(E(z_new) - E(z)) / (z_new - z) for 'Phi';  +I1 I2 (M(z_new)-M(z))/(z_new - z) for 'I'
        def fbar(zn):
            dz = zn - z
            if abs(dz) < 1e-14:
                if mode == "I":
                    return I1 * I2 * dMdz(z)
                c1, c2 = currents_flux(z, Phi)
                return c1 * c2 * dMdz(z)
            if mode == "I":
                return I1 * I2 * (M(zn) - M(z)) / dz
            return -(energy(zn) - energy(z)) / dz

        def resid(zn):
            vn = 2 * (zn - z) / dt - v
            return MASS * (vn - v) - dt * fbar(zn)
        guess = z + v * dt
        zn = brentq(resid, guess - 0.05, guess + 0.05, xtol=1e-17, rtol=1e-15, maxiter=200)
        fb = fbar(zn)
        vn = v + dt * fb / MASS          # momentum equation exactly -> dKE = fb * (vn+v) dt/2 = fb * dz
        dW = energy(zn) - energy(z)
        if mode == "I":
            # each source supplies I_k * (EMF it must cancel) = I_k I_j dM over the step + R I_k^2 dt
            src += 2 * I1 * I2 * (M(zn) - M(z)) + R * (I1 ** 2 + I2 ** 2) * dt
            joule += R * (I1 ** 2 + I2 ** 2) * dt
        mech += fb * (zn - z)
        z, v = zn, vn
        T.append((n + 1) * dt); Z.append(z); V.append(v); Wf.append(energy(z) - W0); S.append(src); J.append(joule)
        KE.append(0.5 * MASS * v * v); Mech.append(mech)
    T, Z, V, Wf, S, J, KE, Mech = map(np.array, (T, Z, V, Wf, S, J, KE, Mech))
    resid_total = S - (Wf + KE + J)
    scale = np.max(np.abs(Wf))
    big = max(scale, np.max(np.abs(S)))           # relative to the largest booked term
    return dict(T=T, Z=Z, V=V, dW=Wf, src=S, joule=J, KE=KE, mech=Mech,
                ledger=float(np.max(np.abs(resid_total)) / big),
                mech_vs_field=float(np.max(np.abs(Mech - (Wf if mode == "I" else -Wf))) / scale),
                src_vs_2dW=float(np.max(np.abs(S - J - 2 * Wf)) / scale) if mode == "I" else None)


# ------------------------------------------------------------ DOP853 versions
def ode_run(mode, t_end, R=0.0, V_src=(0.0, 0.0)):
    """state: z, v, I1, I2, E_src, E_joule, E_net (= int (source power - Joule) dt).  mode 'I': currents fixed; 'Phi': R = 0, no source;
    'V': voltage sources V_src and resistance R."""
    Phi0 = (L1 * I0 + M(Z0) * I0, L2 * I0 + M(Z0) * I0)

    def rhs(t, y):
        z, v, I1, I2, es, ej, en = y
        m, mp_ = M(z), dMdz(z)
        F = I1 * I2 * mp_
        if mode == "I":
            dI1 = dI2 = 0.0
            emf_src = (I1 * I2 * mp_ * v + R * I1 * I1) + (I1 * I2 * mp_ * v + R * I2 * I2)
            joule = R * (I1 * I1 + I2 * I2)
        else:
            # [L1 m; m L2] dI/dt = Vsrc - R I - mp_ v [I2; I1]
            r1 = V_src[0] - R * I1 - mp_ * v * I2
            r2 = V_src[1] - R * I2 - mp_ * v * I1
            det = L1 * L2 - m * m
            dI1 = (L2 * r1 - m * r2) / det
            dI2 = (L1 * r2 - m * r1) / det
            emf_src = V_src[0] * I1 + V_src[1] * I2
            joule = R * (I1 * I1 + I2 * I2)
        return [v, F / MASS, dI1, dI2, emf_src, joule, emf_src - joule]

    y0 = [Z0, 0.0, I0, I0, 0.0, 0.0, 0.0]
    te = np.linspace(0, t_end, 2001)
    sol = solve_ivp(rhs, (0, t_end), y0, method="DOP853", rtol=1e-13, atol=[1e-16, 1e-16, 1e-12, 1e-12, 1e-18, 1e-18, 1e-18],
                    t_eval=te)
    z, v, I1, I2, es, ej, en = sol.y
    W = W_I(z, I1, I2)
    dW = W - W[0]
    KE = 0.5 * MASS * v * v
    resid = es - (dW + KE + ej)
    scale = max(np.max(np.abs(dW)), np.max(KE))
    big = max(scale, np.max(np.abs(es)))
    out = dict(t=sol.t, z=z, I1=I1, I2=I2, dW=dW, KE=KE, src=es, joule=ej, net=en,
               ledger=float(np.max(np.abs(resid)) / big),
               ledger_net=float(np.max(np.abs(en - dW - KE)) / scale), nfev=sol.nfev)
    if mode == "Phi":
        out["flux_drift"] = float(max(np.max(np.abs(L1 * I1 + M(z) * I2 - Phi0[0])) / Phi0[0],
                                      np.max(np.abs(L2 * I2 + M(z) * I1 - Phi0[1])) / Phi0[1]))
    return out


def main():
    print("=" * 78)
    print("K7.sa1 A4.2  Two coaxial loops: who pays for the attraction?")
    print("=" * 78)
    out = {}
    print(f"  L1 = {L1:.6e} H, L2 = {L2:.6e} H (thin ring, uniform current; formula to verify)")
    zs = [0.0, 0.1, 0.4, 1.0]
    chk = []
    for z in zs:
        mn = M_neumann(z)
        mm = float(M_mp(z))
        dnum = float(mp.diff(M_mp, z)) if z != 0 else 0.0
        chk.append((z, M(z), mn, mm, dMdz(z), dnum))
        print(f"   z = {z:4.2f} m: M = {M(z):.12e} H; Neumann integral {mn:.12e} (rel {abs(M(z)/mn-1):.1e}); "
              f"mpmath {abs(M(z)/mm-1):.1e}; dM/dz = {dMdz(z):+.10e} vs mpmath diff {dnum:+.10e}")
    out["M_checks"] = chk
    print(f"  attraction for parallel currents: F(z = {Z0}) = I^2 dM/dz = {I0**2*dMdz(Z0):+.4e} N (towards z = 0)")
    # discrete gradient
    dt, nst = 2e-3, 6000
    res_dg = {}
    for mode, R, lab in (("I", 0.0, "(a) constant currents, R = 0"), ("I", 1e-4, "(a') constant currents, R = 1e-4 Ohm"),
                         ("Phi", 0.0, "(b) constant fluxes (superconducting)")):
        r = dg_run(mode, I0, I0, R, dt, nst)
        res_dg[lab] = r
        k = np.argmax(np.abs(r["dW"]))
        extra = (f"; source - Joule = 2 dW to {r['src_vs_2dW']:.1e}" if mode == "I" else "")
        print(f"  discrete gradient {lab}: {nst} steps of {dt*1e3:.0f} ms; ledger residual {r['ledger']:.1e}; "
              f"mechanical = {'+' if mode == 'I' else '-'}dW to {r['mech_vs_field']:.1e}{extra}")
        print(f"     at the largest swing (t = {r['T'][k]:.2f} s, z = {r['Z'][k]:+.4f} m): dW_field = {r['dW'][k]*1e3:+.6f} mJ, "
              f"KE = {r['KE'][k]*1e3:.6f} mJ, source = {r['src'][k]*1e3:+.6f} mJ, Joule = {r['joule'][k]*1e3:.6f} mJ")
    out["discrete_gradient"] = {k: {kk: vv for kk, vv in v.items() if kk in ("ledger", "mech_vs_field", "src_vs_2dW")}
                                for k, v in res_dg.items()}
    # DOP853
    res_ode = {}
    Rr = 1e-4
    for mode, lab, kw in (("I", "(a) constant currents", {}), ("Phi", "(b) constant fluxes", {}),
                          ("V", "(c) voltage sources + R = 1e-4 Ohm", dict(R=Rr, V_src=(Rr * I0, Rr * I0)))):
        r = ode_run(mode if mode != "V" else "V", 12.0, **kw)
        res_ode[lab] = r
        extra = f", flux drift {r['flux_drift']:.1e}" if "flux_drift" in r else ""
        print(f"  DOP853 {lab}: |source - (dW + KE + Joule)| = {r['ledger']:.1e} of the largest term; "
              f"|int(source - Joule) - (dW + KE)| = {r['ledger_net']:.1e} of max(|dW|, KE) ({r['nfev']} rhs){extra}")
    out["dop853"] = {k: {kk: vv for kk, vv in v.items() if kk in ("ledger", "ledger_net", "nfev", "flux_drift")}
                     for k, v in res_ode.items()}
    rc = res_ode["(c) voltage sources + R = 1e-4 Ohm"]
    steady = Rr * 2 * I0 ** 2 * rc["t"][-1]
    print(f"     (c) after 12 s: source {rc['src'][-1]*1e3:.4f} mJ = field {rc['dW'][-1]*1e3:+.4f} + kinetic "
          f"{rc['KE'][-1]*1e3:.4f} + Joule {rc['joule'][-1]*1e3:.4f} mJ; (source - steady R I0^2 t) = "
          f"{(rc['src'][-1]-steady)*1e3:+.4f} mJ, (Joule - steady) = {(rc['joule'][-1]-steady)*1e3:+.4f} mJ")
    kmax = np.argmax(np.abs(rc["dW"]))
    net = rc["src"][kmax] - rc["joule"][kmax]
    print(f"     (c) at the largest field change (t = {rc['t'][kmax]:.2f} s): dW = {rc['dW'][kmax]*1e3:+.4f} mJ, "
          f"KE = {rc['KE'][kmax]*1e3:.4f} mJ; electrical input net of heat (source - Joule) = {net*1e3:+.4f} mJ "
          f"= {net/rc['dW'][kmax]:.4f} dW; currents {rc['I1'][kmax]:.3f} / {rc['I2'][kmax]:.3f} A "
          f"(L/R = {L1/Rr*1e3:.0f} / {L2/Rr*1e3:.0f} ms)")
    out["case_c_net_over_dW_at_max"] = float(net / rc["dW"][kmax])
    (HERE / "sa1_loops_ledger.json").write_text(json.dumps(out, indent=1, default=float))

    # ---------------------------------------------------------------- figure
    style()
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    ra = res_dg["(a) constant currents, R = 0"]
    ax = axs[0]
    ax.plot(ra["T"], ra["src"] * 1e3, color=SERIES[0], lw=2.0, label="work done by the current sources")
    ax.plot(ra["T"], ra["dW"] * 1e3, color=SERIES[1], lw=1.6, label="change of field energy  ΔW")
    ax.plot(ra["T"], ra["KE"] * 1e3, color=SERIES[2], lw=1.2, ls="--", label="kinetic energy of the moving loop")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("energy (mJ)")
    ax.set_title("(a) Constant current: sources pay 2ΔW, half moves the loop")
    ax.legend(loc="lower right", fontsize=7)
    rb = res_dg["(b) constant fluxes (superconducting)"]
    ax = axs[1]
    ax.plot(rb["T"], rb["dW"] * 1e3, color=SERIES[1], lw=1.6, label="change of field energy  ΔW")
    ax.plot(rb["T"], rb["KE"] * 1e3, color=SERIES[2], lw=1.6, label="kinetic energy of the moving loop")
    ax.plot(rb["T"], (rb["dW"] + rb["KE"]) * 1e3, color="#191919", lw=1.0, label="sum (constant)")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("energy (mJ)")
    ax.set_title("(b) Constant flux: the field itself pays")
    ax.legend(loc="lower right", fontsize=7)
    ax = axs[2]
    for k, (lab, r) in enumerate(res_dg.items()):
        if "(a')" in lab:          # 5 J of booked Joule heat: residual 5.5e-14 of the largest term (see log)
            continue
        sc = np.max(np.abs(r["dW"]))
        resid = np.abs(r["src"] - (r["dW"] + r["KE"] + r["joule"])) / sc
        ax.semilogy(r["T"][1:], np.maximum(resid[1:], 1e-18), color=SERIES[k], lw=0.8,
                    label=f"discrete gradient {lab.split(' ')[0]}")
    for k, (lab, r) in enumerate(res_ode.items()):
        sc = max(np.max(np.abs(r["dW"])), np.max(r["KE"]))
        resid = np.abs(r["net"] - (r["dW"] + r["KE"])) / sc     # booked net electrical input
        ax.semilogy(r["t"][1:], np.maximum(resid[1:], 1e-18), color=SERIES[k + 3], lw=0.8,
                    label=f"DOP853 {lab.split(' ')[0]}")
    ax.set_ylim(1e-18, 1e-9)
    ax.set_xlabel("time (s)")
    ax.set_ylabel("|(source − Joule) − (ΔW + KE)| / max(|ΔW|, KE)")
    ax.set_title("Ledger residuals")
    ax.legend(loc="upper left", fontsize=7, ncol=2)
    fig.tight_layout()
    save(fig, "k7/sa1_loops_ledger.png")


if __name__ == "__main__":
    main()
