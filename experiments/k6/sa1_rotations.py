"""K6.sa1 / T1b: the user's "2pi^-1 = -360 degrees", tested on numbers and on rotations.

Run from the project root:
    OMP_NUM_THREADS=1 .venv/bin/python experiments/k6/sa1_rotations.py

1. Numbers: (2pi)^-1, 2*pi^-1 (precedence: 2/pi), -2pi are three different numbers.
2. U(1) and SO(2): the inverse of a turn by theta is the turn by -theta, for every theta (machine precision);
   the logarithm (angle) turns products of turns into sums of angles: inverse <-> negation.
   R(+360 deg) = R(-360 deg) = identity: as group elements they are the same; only the path
   (winding number +1 or -1 on the covering line R -> SO(2)) remembers the sign.
3. Spin 1/2, SU(2), U(theta) = exp(-i theta sigma_z / 2): U(360 deg) = -1, U(720 deg) = +1.
   The spinor's phase e^{-i theta/2} makes only half a tick in one full rotation.
   The -1 is a global phase for a lone spinor; next to an unrotated copy (interferometer) it is visible.
Output: figures/k6/sa1_rotations.png
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments"))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.linalg import expm, logm  # noqa: E402

from common import INK2, SERIES, save, style  # noqa: E402

(ROOT / "figures" / "k6").mkdir(parents=True, exist_ok=True)
sz = np.array([[1, 0], [0, -1]], complex)
sx = np.array([[0, 1], [1, 0]], complex)
J = np.array([[0, -1], [1, 0]], float)   # generator of SO(2)


def R(theta):
    return expm(theta * J)            # = [[cos, -sin], [sin, cos]]


def U(theta, axis=sz):
    return expm(-0.5j * theta * axis)


def main():
    style()
    tw = 2 * np.pi
    print("1. numbers")
    print(f"   (2 pi)^-1 = {1 / tw:.6f}   2 pi^-1 = 2/pi = {2 / np.pi:.6f}   -2 pi = {-tw:.6f}   "
          f"1/360 = {1 / 360:.6f}")
    print("   -> '(2pi)^-1 = -2pi' is false for numbers (0.159 vs -6.283).")

    print("2. U(1) and SO(2)")
    th = np.linspace(-4 * np.pi, 4 * np.pi, 401)
    err_u1 = max(abs(1 / np.exp(1j * t) - np.exp(-1j * t)) for t in th)
    err_so2 = max(np.max(np.abs(np.linalg.inv(R(t)) - R(-t))) for t in th)
    print(f"   max |(e^(i t))^-1 - e^(-i t)| = {err_u1:.1e};  max |R(t)^-1 - R(-t)| = {err_so2:.1e}")
    a, b = 0.7, 1.9
    log_sum = np.real(logm(R(a) @ R(b)))[1, 0]
    print(f"   log(R(a) R(b)) angle = {log_sum:.12f} = a + b = {a + b:.12f}  (products -> sums)")
    print(f"   log(R(a)^-1) angle = {np.real(logm(np.linalg.inv(R(a))))[1, 0]:.12f} = -a  (inverse -> negation)")
    d_pm = np.max(np.abs(R(tw) - R(-tw)))
    d_id = np.max(np.abs(R(tw) - np.eye(2)))
    print(f"   |R(+360) - R(-360)| = {d_pm:.1e}, |R(360) - 1| = {d_id:.1e}: the same element (the identity)")
    # winding number on the covering line: lift a path of rotation matrices to a continuous angle
    for sign in (+1, -1):
        path = [R(sign * t) for t in np.linspace(0, tw, 721)]
        ang = np.unwrap([np.arctan2(m[1, 0], m[0, 0]) for m in path])
        print(f"   path to {'+' if sign > 0 else '-'}360 deg: lifted angle = {ang[-1] / tw:+.6f} turns "
              f"(winding number {round(ang[-1] / tw):+d}); end matrix = identity")

    print("3. spin 1/2 (SU(2))")
    for deg in (180, 360, 540, 720):
        t = np.deg2rad(deg)
        Um = U(t)
        print(f"   U({deg:3d} deg) = diag({Um[0, 0].real:+.3f}{Um[0, 0].imag:+.3f}i, "
              f"{Um[1, 1].real:+.3f}{Um[1, 1].imag:+.3f}i);  tr/2 = {np.trace(Um).real / 2:+.6f}")
    print(f"   |U(360) + 1| = {np.max(np.abs(U(tw) + np.eye(2))):.1e};  |U(720) - 1| = "
          f"{np.max(np.abs(U(2 * tw) - np.eye(2))):.1e};  |U(-360) - U(360)| = "
          f"{np.max(np.abs(U(-tw) - U(tw))):.1e}  (in SU(2), +360 and -360 ARE the same element: both -1)")
    # the -1 seen in an interferometer: arm 1 rotated by theta about z, arm 2 not; spin along z
    psi = np.array([1, 0], complex)
    Is = []
    for t in th:
        Is.append(abs((U(t) @ psi + psi).conj() @ (U(t) @ psi + psi)) / 4)
    Is = np.array(Is)
    i360 = np.argmin(abs(th - tw))
    i720 = np.argmin(abs(th - 2 * tw))
    print(f"   two-arm interferometer, spin along the axis, arm 1 rotated: I(360) = {Is[i360]:.2e}, "
          f"I(720) = {Is[i720]:.6f}  (dark at one turn, bright at two: K3/K4 #25b, Rauch/Werner 1975)")
    # a lone spinor: the -1 is invisible (probabilities in any basis unchanged)
    rng = np.random.default_rng(3)
    v = rng.normal(size=2) + 1j * rng.normal(size=2)
    v /= np.linalg.norm(v)
    Wb = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))[0]
    dP = np.max(np.abs(np.abs(Wb.conj().T @ (U(tw, sx) @ v)) ** 2 - np.abs(Wb.conj().T @ v) ** 2))
    print(f"   lone spinor rotated by 360 deg (any axis), probabilities in a random basis change by {dP:.1e}")

    # figure: one panel, three series vs rotation angle
    fig, ax = plt.subplots(figsize=(7.6, 4.0))
    deg = np.rad2deg(th)
    m = deg >= 0
    ax.plot(deg[m], [np.trace(R(t)).real / 2 for t in th[m]], color=SERIES[0],
            label="SO(2) turn of a pointer: tr/2 = cos θ  (back at 360°)")
    ax.plot(deg[m], [np.trace(U(t)).real / 2 for t in th[m]], color=SERIES[1],
            label="spin ½, SU(2): tr/2 = cos(θ/2)  (−1 at 360°, back at 720°)")
    ax.plot(deg[m], 2 * Is[m] - 1, color=SERIES[2], ls="--",
            label="interferometer contrast 2I−1 (rotated arm vs unrotated arm)")
    for x in (360, 720):
        ax.axvline(x, color=INK2, lw=0.8, ls=":")
    ax.set_xticks([0, 180, 360, 540, 720])
    ax.set_xlabel("rotation angle θ (degrees)")
    ax.set_ylabel("overlap with 'not rotated' (tr/2)")
    ax.set_ylim(-1.15, 1.45)
    ax.set_title("A full turn: back to start for a pointer, −1 for a spinor")
    ax.legend(loc="upper center", fontsize=7.5)
    save(fig, "k6/sa1_rotations.png")


if __name__ == "__main__":
    main()
