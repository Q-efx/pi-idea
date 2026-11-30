"""K3.sa2 / H2 -- spin-s Mach-Zehnder interferometer: the 4pi return of spin 1/2.

Setup (hbar = 1).  A beam enters a Mach-Zehnder interferometer.
  arm 1: passes a field region in which the spin precesses by an angle phi about z
         (Larmor precession, H = omega*J_z for a time t, phi = omega*t)
  arm 2: no field -- this is the REFERENCE ARM
Both arms are recombined on a second beam splitter; we record the intensity in one output port.

    I(phi) = 1/2 (1 + Re <chi| R_z(phi) |chi>),      R_z(phi) = exp(-i phi J_z)

The phase that is measured is the RELATIVE phase between arm 1 and arm 2 (a global phase
would be invisible).  For a spin that is an eigenstate of J_z it is purely dynamical
(-m*phi from the Zeeman energy); for other directions it is the Aharonov-Anandan total
phase (dynamical + geometric, see berry_phase.py).  At phi = 2pi it is topological:
exp(-i 2pi J_n) = (-1)^(2s) * identity for ANY axis n.

Run from the project root:  .venv/bin/python experiments/k3/sa2/spin_interferometer.py
"""
import sys
from pathlib import Path

import numpy as np
import qutip as qt
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import style, save, SERIES, INK2  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / (Path(__file__).stem + "_out.txt")
_lines = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _lines.append(s)


def spin_coherent(s, theta, phi0):
    """|n, m=+s> for n = (theta, phi0): rotate |s, m=s> (qutip basis index 0 = m=+s)."""
    Jy, Jz = qt.jmat(s, "y"), qt.jmat(s, "z")
    up = qt.basis(int(2 * s + 1), 0)
    return ((-1j * phi0 * Jz).expm() * (-1j * theta * Jy).expm() * up).unit()


def interferometer_intensity(spin_rho, R):
    """Explicit two-path (x) spin Mach-Zehnder.  path basis |0>,|1>; BS = Hadamard.
    arm |0> gets the spin operator R, arm |1> is untouched (reference arm).
    Returns probability in output port |0>."""
    d = spin_rho.shape[0]
    BS = qt.Qobj(np.array([[1, 1], [1, -1]]) / np.sqrt(2))
    P0 = qt.basis(2, 0) * qt.basis(2, 0).dag()
    P1 = qt.basis(2, 1) * qt.basis(2, 1).dag()
    Iq = qt.qeye(d)
    Iq.dims = spin_rho.dims
    R = qt.Qobj(R.full(), dims=spin_rho.dims)
    U = qt.tensor(BS, Iq) * (qt.tensor(P0, R) + qt.tensor(P1, Iq)) * qt.tensor(BS, Iq)
    rho_in = qt.tensor(P0, spin_rho)
    rho_out = U * rho_in * U.dag()
    return float(np.real((qt.tensor(P0, Iq) * rho_out).tr()))


def main():
    log("=" * 78)
    log("K3.sa2 / H2: spin-s Mach-Zehnder interferometer, arm 1 precesses by phi about z")
    log("reference arm = arm 2 (no field).  hbar = 1.")
    log("=" * 78)

    # ---------------------------------------------------------------- 1. Larmor via sesolve
    log("\n[1] Larmor precession with qutip.sesolve, H = omega*J_z, omega = 1, t in [0, 4pi]")
    omega = 1.0
    tlist = np.linspace(0, 4 * np.pi, 401)
    dirs = {"along z (beta=0)": (0.0, 0.0),
            "perpendicular (x, beta=pi/2)": (np.pi / 2, 0.0),
            "tilted (beta=pi/3, phi0=0.7)": (np.pi / 3, 0.7)}
    for s in (0.5, 1.0):
        H = omega * qt.jmat(s, "z")
        for name, (th, ph0) in dirs.items():
            chi = spin_coherent(s, th, ph0)
            res = qt.sesolve(H, chi, tlist, options={"atol": 1e-12, "rtol": 1e-12, "nsteps": 100000})
            dev = max((res.states[k] - (-1j * omega * t * qt.jmat(s, "z")).expm() * chi).norm()
                      for k, t in enumerate(tlist))
            ov = {lbl: complex(chi.overlap(res.states[k])) for lbl, k in (("2pi", 200), ("4pi", 400))}
            log(f"  s={s:<3} {name:<30} max|psi_sesolve - R_z(wt)chi| = {dev:.1e}   "
                f"<chi|psi(2pi)> = {ov['2pi'].real:+.9f}{ov['2pi'].imag:+.1e}i   "
                f"<chi|psi(4pi)> = {ov['4pi'].real:+.9f}{ov['4pi'].imag:+.1e}i")
    log("  -> spin 1/2: overlap with the start state is -1 after one turn (2pi) and +1 after 4pi,")
    log("     for every direction.  spin 1: +1 already after 2pi.")

    # ---------------------------------------------------------------- 2. interferometer, spin 1/2 pure states
    log("\n[2] Spin 1/2 interferometer, pure initial states.  Prediction: I = (1+cos(phi/2))/2 for ALL directions")
    phis = np.linspace(0, 4 * np.pi, 801)
    rng = np.random.default_rng(1)
    s = 0.5
    Jz = qt.jmat(s, "z")
    tests = dict(dirs)
    for k in range(5):
        tests[f"random #{k}"] = (np.arccos(rng.uniform(-1, 1)), rng.uniform(0, 2 * np.pi))
    I_half = {}
    for name, (th, ph0) in tests.items():
        chi = spin_coherent(s, th, ph0)
        rho = chi * chi.dag()
        I = np.array([interferometer_intensity(rho, (-1j * p * Jz).expm()) for p in phis])
        I_half[name] = I
        dev = np.max(np.abs(I - 0.5 * (1 + np.cos(phis / 2))))
        Ipi = interferometer_intensity(rho, (-1j * np.pi * Jz).expm())
        ovpi = complex(chi.overlap((-1j * np.pi * Jz).expm() * chi))
        log(f"  {name:<30} beta={th:5.3f}  max|I - (1+cos(phi/2))/2| = {dev:.1e}   "
            f"I(2pi) = {I[400]:.2e}  I(4pi) = {I[800]:.12f}   at phi=pi: I={Ipi:.4f}, |<chi|R chi>|={abs(ovpi):.4f}")
    log("  -> the whole curve is direction-independent (Re<chi|R_z|chi> = cos(phi/2) for any chi).")
    log("     At phi = pi: along z the arms differ by a pure phase (|overlap| = 1, relative phase pi/2);")
    log("     perpendicular the arms are orthogonal (|overlap| = 0, which-path information) -- same I = 1/2.")

    # ---------------------------------------------------------------- 3. unpolarised, s = 1/2 ... 2
    log("\n[3] Unpolarised beam rho = 1/(2s+1): I = 1/2 (1 + chi_s(phi)/(2s+1)), chi_s = sum_m exp(-i m phi)")
    I_unpol = {}
    for s in (0.5, 1.0, 1.5, 2.0):
        d = int(2 * s + 1)
        Jz = qt.jmat(s, "z")
        rho = qt.qeye(d) / d
        I = np.array([interferometer_intensity(rho, (-1j * p * Jz).expm()) for p in phis])
        ms = np.arange(-s, s + 1)
        char = np.array([np.sum(np.exp(-1j * ms * p)).real for p in phis])
        I_th = 0.5 * (1 + char / d)
        dev = np.max(np.abs(I - I_th))
        # period: test 2pi and 4pi shifts (grid: 2pi = 400 steps)
        per2 = np.max(np.abs(I[400:] - I[:401]))
        period = "2pi" if per2 < 1e-10 else "4pi"
        I_unpol[s] = I
        log(f"  s={s:<3}  max|I - character formula| = {dev:.1e}   I(pi)={I[200]:.6f}  I(2pi)={I[400]:.6f}  "
            f"I(3pi)={I[600]:.6f}  I(4pi)={I[800]:.6f}   max|I(phi+2pi)-I(phi)| = {per2:.2e}  -> period {period}")
    log("  -> integer s: period 2pi, I(2pi) = 1 (no sign);  half-integer s: period 4pi, I(2pi) = 0 (full sign flip).")

    # pure random states of higher spin at phi = 2pi
    log("\n    pure random states (Haar), I(2pi) for each s (expect 0 for half-integer, 1 for integer):")
    for s in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0):
        d = int(2 * s + 1)
        vals = []
        for _ in range(20):
            chi = qt.rand_ket(d, seed=int(rng.integers(1 << 30)))
            vals.append(interferometer_intensity(chi * chi.dag(), (-1j * 2 * np.pi * qt.jmat(s, "z")).expm()))
        log(f"    s={s:<3}  I(2pi) over 20 random states: min {min(vals):.2e}  max {max(vals):.2e}")

    # ---------------------------------------------------------------- 4. general rule R_n(2pi) = (-1)^{2s}
    log("\n[4] General rule: R_n(2pi) = exp(-i 2pi n.J) = (-1)^(2s) * identity, any axis n")
    log("    (scipy.linalg.expm on qutip.jmat matrices; 50 random axes per s)")
    for s in np.arange(0.5, 3.01, 0.5):
        Jx, Jy, Jz = (qt.jmat(s, a).full() for a in "xyz")
        d = int(2 * s + 1)
        worst = 0.0
        for _ in range(50):
            n = rng.normal(size=3)
            n /= np.linalg.norm(n)
            R = expm(-2j * np.pi * (n[0] * Jx + n[1] * Jy + n[2] * Jz))
            worst = max(worst, np.max(np.abs(R - (-1) ** int(2 * s) * np.eye(d))))
        ph = (2 * np.pi * s) % (2 * np.pi)
        log(f"    s={s:<3}  max|R(2pi) - (-1)^(2s) 1| = {worst:.1e}   (-1)^(2s) = {(-1) ** int(2 * s):+d}   "
            f"phase per full turn 2pi*s mod 2pi = {ph:.6f} ({'= pi' if abs(ph - np.pi) < 1e-12 else '= 0'})")
    log("    eigenvalues of R_z(2pi) are exp(-i 2pi m), m = -s..s; m - s is an integer, so all equal exp(-i 2pi s).")
    log("    -> phase per full turn = 2pi*s (mod 2pi): exactly pi iff s is half-integer, 0 iff integer.")

    # ---------------------------------------------------------------- figure
    style()
    (HERE.parents[2] / "figures" / "k3" / "sa2").mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    x = phis / np.pi
    ax.plot(x, I_half["tilted (beta=pi/3, phi0=0.7)"], color=SERIES[0], lw=2.2,
            label="spin ½ (any pure direction, and unpolarised)")
    ax.plot(x, I_unpol[1.0], color=SERIES[1], label="spin 1, unpolarised")
    ax.plot(x, I_unpol[1.5], color=SERIES[2], ls="--", label="spin 3/2, unpolarised")
    # sesolve points for spin 1/2 (tilted state)
    chi = spin_coherent(0.5, np.pi / 3, 0.7)
    tl = np.linspace(0, 4 * np.pi, 33)
    res = qt.sesolve(omega * qt.jmat(0.5, "z"), chi, tl, options={"atol": 1e-12, "rtol": 1e-12})
    Ises = [0.5 * (1 + complex(chi.overlap(st)).real) for st in res.states]
    ax.plot(tl / np.pi, Ises, "o", ms=3.5, color=SERIES[0], mfc="white",
            label="spin ½, Larmor precession (sesolve)")
    for xv, txt in ((2, "2π: spin ½ flips sign"), (4, "4π: spin ½ back")):
        ax.axvline(xv, color=INK2, lw=0.9, ls=":")
        ax.text(xv - 0.05, 1.04, txt, ha="right", va="bottom", fontsize=7.5, color=INK2)
    ax.set_xlim(0, 4.05)
    ax.set_ylim(-0.02, 1.12)
    ax.set_xticks([0, 1, 2, 3, 4])
    ax.set_xticklabels(["0", "π", "2π", "3π", "4π"])
    ax.set_xlabel("precession angle φ in arm 1 (arm 2: no field)")
    ax.set_ylabel("output-port intensity I(φ)")
    ax.set_title("Spin interferometer: spin ½ needs 4π to come back, spin 1 only 2π")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.5)
    save(fig, "k3/sa2/h2_4pi_interference.png")

    OUT.write_text("\n".join(_lines) + "\n")
    print(f"  text -> {OUT}")


if __name__ == "__main__":
    main()
