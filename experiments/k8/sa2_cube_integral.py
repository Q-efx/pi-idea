"""K8.sa2 B1b: integrate the renormalised local energy density T00(x) of the PEC cube over the
interior with a cut-off layer at the walls, and relate the result to K2's global finite
part E_K2 = pi/16 - Z3(2)/(16 pi^2) = +0.0916574270 hbar c / L.

Structure (derived on paper before computing; scratchpad K8.sa2 19:21, prediction P8):
  T00(x) = P_t + S_z(x,y) + S_y(x,z) + S_x(y,z)
  P_t = -Z3(2)/(16 pi^2) (pure translations, uniform); S_. = the three "edge" (double
  reflection) image classes, each depending on two coordinates only.  Face and corner classes
  cancel between E^2 and B^2.
  Integrating an edge class over its cross-section unfolds the image sum into an integral
  over the whole plane:  int_box S_z = (l_z/4) int_{R^2 minus strips} sum_{n3} Tr[G(u, 2 n3 L) sigma] d^2u
   * n3 = 0 (the edge's own images): -1/(pi^2 u^4), scale free -> pure divergence, no finite part;
     with the slab cut [delta, L-delta]: -(1/pi^2) Q(2 delta, 2 delta) per unit length,
     Q(a,b) = int_a^inf int_b^inf dx dy/(x^2+y^2)^2,  Q(a,a) = (pi-2)/(8 a^2).
   * n3 != 0 (images displaced along the edge): int d^2u = 1/(pi a^2), a = 2 L |n3|,
     sum -> pi/(12 L^2); x L/4 x 3 classes = +pi/(16 L).
  =>  E(delta) = -3(pi-2)/(32 pi^2) L/delta^2 + 3(pi-2)/(16 pi^2)/delta + E_K2 + O(delta).

Numerics: the 2D integrals of the edge-class function (Ewald, sa2_cube_lib) by tensor
Gauss-Legendre on panels graded geometrically towards the singular edges; fits in delta.
Second cut shape (anisotropic slab: delta on the x,y faces, 2 delta on the z faces) to test
that the finite part does not depend on the shape of the cut.  Direct 3D quadrature of the
full T00 at delta = 0.1 and 0.2 checks the class decomposition.
Run: .venv/bin/python experiments/k8/sa2_cube_integral.py   (~1-2 min)
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy import integrate

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import sa2_cube_lib as cl  # noqa: E402

PI = np.pi
Z32 = 16.5323159597617
E_K2 = PI / 16 - Z32 / (16 * PI ** 2)
P_T = -Z32 / (16 * PI ** 2)
t0 = time.time()


def graded_nodes(a, b, nper=16):
    """GL nodes/weights on [a, b] (a < b <= 1/2), panels graded geometrically from a."""
    edges = [a]
    w = a
    while edges[-1] + w < b:
        edges.append(edges[-1] + w)
        w *= 2
    edges.append(b)
    if len(edges) > 2 and edges[-1] - edges[-2] < 0.3 * (edges[-2] - edges[-3]):
        edges.pop(-2)
    x0, w0 = np.polynomial.legendre.leggauss(nper)
    X, W = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        X.append(0.5 * (hi - lo) * x0 + 0.5 * (hi + lo))
        W.append(0.5 * (hi - lo) * w0)
    return np.concatenate(X), np.concatenate(W)


def edge_integral(d1, d2, nper=16):
    """int over [d1, 1-d1] x [d2, 1-d2] of the edge-class function S(x1, x2) (symmetry x4)."""
    x1, w1 = graded_nodes(d1, 0.5, nper)
    x2, w2 = graded_nodes(d2, 0.5, nper)
    X1, X2 = np.meshgrid(x1, x2, indexing="ij")
    S = cl.edge_class_trace(X1.ravel(), X2.ravel()).reshape(X1.shape)
    return 4.0 * (w1 @ S @ w2)


def Q(a, b):
    """int_a^inf int_b^inf dx dy / (x^2 + y^2)^2."""
    inner = lambda x: (PI / (4 * x ** 3) - b / (2 * x ** 2 * (x ** 2 + b ** 2))
                       - np.arctan(b / x) / (2 * x ** 3))
    return integrate.quad(inner, a, np.inf, epsabs=0, epsrel=1e-13, limit=200)[0]


def E_cut(dx, dy, dz, nper=16):
    """int over [dx,1-dx] x [dy,1-dy] x [dz,1-dz] of T00 (class decomposition)."""
    lx, ly, lz = 1 - 2 * dx, 1 - 2 * dy, 1 - 2 * dz
    Iz = edge_integral(dx, dy, nper)
    Iy = edge_integral(dx, dz, nper)
    Ix = edge_integral(dy, dz, nper)
    return lx * ly * lz * P_T + lz * Iz + ly * Iy + lx * Ix


def E_div(dx, dy, dz):
    """Predicted divergent part: n3 = 0 self-images of the edges, -(1/pi^2) Q(2d_i, 2d_j) x length."""
    lx, ly, lz = 1 - 2 * dx, 1 - 2 * dy, 1 - 2 * dz
    return -(lz * Q(2 * dx, 2 * dy) + ly * Q(2 * dx, 2 * dz) + lx * Q(2 * dy, 2 * dz)) / PI ** 2


print("=" * 78)
print("Predictions (posted before computing):")
A_pred = -3 * (PI - 2) / (32 * PI ** 2)
B_pred = 3 * (PI - 2) / (16 * PI ** 2)
print(f"  E(delta) = A L/delta^2 + B/delta + C + O(delta),  A = {A_pred:+.12f},"
      f" B = {B_pred:+.12f}, C = E_K2 = {E_K2:+.12f}")
print(f"  closed form check Q(a,a) a^2 = {Q(1.0, 1.0):.15f} vs (pi-2)/8 = {(PI - 2) / 8:.15f}")
print("=" * 78)

# node-count convergence at the smallest delta
for nper in (12, 16, 24):
    print(f"  quadrature check, delta = 1e-3, {nper} GL nodes per panel: "
          f"I_edge = {edge_integral(1e-3, 1e-3, nper):.15e}")

# direct 3D quadrature of the full T00 (independent of the class bookkeeping)
print("\nDirect 3D quadrature of the full T00 vs class decomposition:")
for dl in (0.2, 0.1):
    x, w = graded_nodes(dl, 0.5, 12)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    T = cl.local_densities(np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1))["T00"]
    W = (w[:, None, None] * w[None, :, None] * w[None, None, :]).ravel()
    e3 = 8 * (W @ T)
    e2 = E_cut(dl, dl, dl)
    print(f"  delta = {dl}: 3D quadrature {e3:+.13f}   decomposition {e2:+.13f}   "
          f"diff {e3 - e2:+.1e}")

deltas = np.array([0.1, 0.07, 0.05, 0.035, 0.025, 0.018, 0.0125, 0.009, 0.0063, 0.0045, 0.0032,
                   0.0022, 0.0016, 0.0011])
rows = []
print("\nUniform slab cut [delta, 1-delta]^3 and anisotropic cut (delta, delta, 2 delta):")
print("   delta      E_uniform            E - div_exact - E_K2   E_aniso              "
      "E - div_exact - E_K2")
for dl in deltas:
    eu = E_cut(dl, dl, dl)
    ea = E_cut(dl, dl, 2 * dl)
    ru = eu - E_div(dl, dl, dl) - E_K2
    ra = ea - E_div(dl, dl, 2 * dl) - E_K2
    rows.append((dl, eu, ru, ea, ra))
    print(f"  {dl:.4f}  {eu:+.12e}  {ru:+.3e}            {ea:+.12e}  {ra:+.3e}")
rows = np.array(rows)

# free fits (no input from the prediction): E = A/d^2 + B/d + C + D d + F d^2
print("\nFree least-squares fits E(delta) = A/d^2 + B/d + C + D d + F d^2 (+ G d^3):")
for label, col in (("uniform", 1), ("anisotropic", 3)):
    d = rows[:, 0]
    for npow in (5, 6):
        M = np.stack([d ** -2, d ** -1, d ** 0, d, d ** 2, d ** 3][:npow], axis=1)
        coef = np.linalg.lstsq(M, rows[:, col], rcond=None)[0]
        print(f"  {label:11s} ({npow} terms): A = {coef[0]:+.10f}  B = {coef[1]:+.10f}  "
              f"C = {coef[2]:+.10f}")
A_an = -(Q(2, 2) + 2 * Q(2, 4)) / PI ** 2
print(f"  predicted: uniform A = {A_pred:+.10f}, B = {B_pred:+.10f}, C = {E_K2:+.10f};"
      f" anisotropic A = {A_an:+.10f}, C = {E_K2:+.10f}")
# remainder after subtracting the exactly known divergent part: should be E_K2 + O(delta)
for label, col in (("uniform", 2), ("anisotropic", 4)):
    d = rows[:, 0]
    print(f"  {label}: remainder/delta = " + " ".join(f"{v:.4f}" for v in rows[:, col] / d))
    for k in (3, 4, 5):
        M = np.stack([d ** j for j in range(k)], axis=1)
        coef = np.linalg.lstsq(M, rows[:, col], rcond=None)[0]
        print(f"    {k}-term polynomial fit: remainder - E_K2 -> {coef[0]:+.2e} "
              f"(slope {coef[1]:+.4f})")

with open(HERE / "sa2_cube_integral.csv", "w") as f:
    f.write("# K8.sa2 B1b: integral of T00 over the cube minus a wall layer; units hbar c / L\n")
    f.write("# remainder = E - (exact divergent edge self-image part) - E_K2  (-> 0 as delta -> 0)\n")
    f.write("delta,E_uniform,remainder_uniform,E_aniso,remainder_aniso\n")
    for r in rows:
        f.write(",".join(f"{v:.12e}" for v in r) + "\n")

# SI illustration
hbarc = 3.161526773e-26
for dl_m in (1e-6, 2e-8):
    print(f"  illustration L = 1 m, delta = {dl_m:.0e} m: divergent edge part "
          f"{(A_pred / dl_m ** 2 + B_pred / dl_m) * hbarc:+.2e} J vs finite part {E_K2 * hbarc:+.2e} J")

style()
fig, axs = plt.subplots(1, 2, figsize=(12, 4.3))
ax = axs[0]
ax.loglog(rows[:, 0], -rows[:, 1], "o", color=SERIES[0], label="−E(δ), numerical (uniform cut)")
dd = np.logspace(-3.1, -0.9, 100)
ax.loglog(dd, -(A_pred / dd ** 2 + B_pred / dd + E_K2), color="#191919", lw=1,
          label="−[A/δ² + B/δ + 0.0917] (prediction)")
ax.set_xlabel("cut-off layer δ / L")
ax.set_ylabel("−∫T⁰⁰ d³x  (ħc/L)")
ax.set_title("integrated local density diverges at the edges", fontsize=10)
ax.legend()
ax = axs[1]
ax.plot(rows[:, 0], rows[:, 2] + E_K2, "o-", color=SERIES[0], label="uniform cut [δ, L−δ]³")
ax.plot(rows[:, 0], rows[:, 4] + E_K2, "s-", color=SERIES[1], label="anisotropic cut (δ, δ, 2δ)")
ax.axhline(E_K2, color="#191919", ls=":", label="K2 global finite part +0.0916574")
ax.set_xlabel("cut-off layer δ / L")
ax.set_ylabel("E(δ) − (edge self-image divergence)  (ħc/L)")
ax.set_title("what is left is K2's number", fontsize=10)
ax.legend()
fig.tight_layout()
save(fig, "k8/sa2_cube_integral.png")
print(f"\nrun time {time.time() - t0:.1f} s")
