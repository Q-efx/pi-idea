"""K8.sa2 B1: where in a perfectly conducting cube does the EM zero-point energy sit?

Renormalised local densities u_E = eps0<E^2>/2, u_B = <B^2>/(2 mu0), T00 = u_E + u_B inside
a PEC cube of side L (free-space part subtracted), by the image sum with an Ewald split
(sa2_cube_lib.py).  Units hbar c / L^4 unless stated.

Checks
  C1  Ewald result independent of the splitting parameter alpha
  C2  plain truncated image sums (no Ewald) converge to the same numbers
  C3  independent cavity MODE sum with cutoff exp(-lam*omega), free part 3/(pi^2 lam^4)
      subtracted, extrapolated lam -> 0 (no images used at all)
  C4  parallel-plate limit (box A x A x d, A >> d): T00 -> -pi^2/(720 d^4), uniform
  C5  single flat wall: u_E -> +3/(32 pi^2 z^4), u_B -> -3/(32 pi^2 z^4), T00 finite
  C6  edge (quarter wedge): T00 -> -1/(16 pi^2 rho^4)  [Deutsch-Candelas at alpha = pi/2]
  C7  corner: T00 -> -27/(64 pi^2 R^4) along the body diagonal (three edges, no corner term)
Outputs: figures/k8/sa2_cube_energy_map.png, figures/k8/sa2_cube_asymptotics.png,
         experiments/k8/sa2_cube_linecuts.csv, experiments/k8/sa2_cube_slice.csv
Run:  .venv/bin/python experiments/k8/sa2_cube_local.py      (~1 min)
"""
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from common import style, save, SERIES, hbar, c  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import SymLogNorm, LogNorm  # noqa: E402
import sa2_cube_lib as cl  # noqa: E402

PI = np.pi
HBARC = hbar * c
t0 = time.time()


def hdr(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


# --------------------------------------------------------------------------------------
hdr("Key numbers: centre of the cube (units hbar c / L^4)")
centre = np.array([[0.5, 0.5, 0.5]])
d0 = cl.local_densities(centre, by_class=True)
uE0, uB0, T0 = d0["uE"][0], d0["uB"][0], d0["T00"][0]
print(f"u_E(centre) = {uE0:+.12f}")
print(f"u_B(centre) = {uB0:+.12f}")
print(f"T00(centre) = {T0:+.12f}    (SI, L = 1 m: {T0 * HBARC:+.4e} J/m^3)")
tr = d0["tr"]
trans = tr[(1, 1, 1)][0]
edge = sum(tr[k][0] for k in tr if np.prod(k) > 0 and k != (1, 1, 1))
face = sum(tr[k][0] for k in tr if sum(np.array(k) < 0) == 1)
corner = tr[(-1, -1, -1)][0]
Z32 = 16.5323159597617  # sum' |n|^-4 over Z^3 (K2 claim 10)
print(f"  by reflection class (Tr G sigma summed over the class; T00 = trans + edges):")
print(f"    translations (+,+,+): {trans:+.12f}   [-Z3(2)/(16 pi^2) = {-Z32 / (16 * PI ** 2):+.12f}]")
print(f"    3 edge classes      : {edge:+.12f}")
print(f"    3 face classes      : {face:+.12f}   (enter E^2 with -, B^2 with +)")
print(f"    corner class        : {corner:+.12f}")
print(f"  check: T00 = trans + edges = {trans + edge:+.12f}")
print(f"  plate comparison: -pi^2/720 = {-PI ** 2 / 720:+.6f} (plates 1 L apart); centre/plates = "
      f"{T0 / (-PI ** 2 / 720):.3f}")

# --------------------------------------------------------------------------------------
hdr("C1  Ewald: independence of the splitting parameter alpha")
pts = np.array([[0.5, 0.5, 0.5], [0.3, 0.2, 0.45], [0.5, 0.5, 0.01], [0.5, 0.01, 0.01],
                [0.02, 0.03, 0.05]])
res = [cl.local_densities(pts, alpha=al) for al in (0.6, 0.9, 1.4)]
for key in ("uE", "uB", "T00"):
    ref = res[1][key]
    dev = max(np.max(np.abs(r[key] - ref) / np.abs(ref)) for r in res)
    print(f"  {key}: max relative spread over alpha in (0.6, 0.9, 1.4) = {dev:.2e}")

# --------------------------------------------------------------------------------------
hdr("C2  plain truncated image sums at the centre (|r| <= 2M L, M = 10, 20, 40, 60)")
for M in (10, 20, 40, 60):
    E2, B2, _, _ = cl.brute_image_sum(centre[0], M)
    print(f"  M = {M:3d}: u_E = {E2 / 2:+.10f}  u_B = {B2 / 2:+.10f}  "
          f"dev = {E2 / 2 - uE0:+.2e}, {B2 / 2 - uB0:+.2e}")
print("  (the per-class 1/M tails cancel between classes at this symmetric point;"
      " residual = lattice-shell noise)")

# --------------------------------------------------------------------------------------
hdr("C3  independent check: cavity mode sum with exp(-lam omega) cutoff, lam -> 0")
mode_pts = [(np.array([0.5, 0.5, 0.5]), np.array([0.25, 0.22, 0.2, 0.18, 0.16, 0.14, 0.12, 0.1,
                                                   0.08, 0.06, 0.05, 0.04])),
            (np.array([0.3, 0.2, 0.45]), np.array([0.12, 0.11, 0.1, 0.09, 0.08, 0.07, 0.06, 0.05,
                                                   0.04, 0.035, 0.03])),
            (np.array([0.5, 0.25, 0.25]), np.array([0.16, 0.14, 0.12, 0.1, 0.09, 0.08, 0.07, 0.06,
                                                    0.05, 0.04, 0.035]))]
c3_rows = []
for x, lams in mode_pts:
    dimg = cl.local_densities(x[None, :])
    for kind, ref in (("E", dimg["E2"][0]), ("B", dimg["B2"][0])):
        vals = np.array([cl.mode_sum(x, lam, kind) - 3 / (PI ** 2 * lam ** 4) for lam in lams])
        ext = [np.polyfit(lams ** 2, vals, deg)[-1] for deg in (4, 5, 6)]
        print(f"  x = {x}, <{kind}^2>: mode-sum extrapolations (deg 4,5,6) = "
              f"{ext[0]:+.10f} {ext[1]:+.10f} {ext[2]:+.10f}; image sum = {ref:+.10f}; "
              f"rel. dev = {abs(ext[1] - ref) / abs(ref):.1e}")
        c3_rows.append(abs(ext[1] - ref) / abs(ref))
print(f"  worst relative deviation (deg 5): {max(c3_rows):.1e}")

# --------------------------------------------------------------------------------------
hdr("C4  parallel-plate limit: box A x A x d (d = 1), T00 at (A/2, A/2, z)")
print(f"  Brown-Maclay value -pi^2/720 = {-PI ** 2 / 720:+.12f}")
for A in (4.0, 8.0, 16.0, 32.0):
    zs = np.array([0.05, 0.2, 0.5])
    p = np.stack([np.full(3, A / 2), np.full(3, A / 2), zs], axis=1)
    dp = cl.local_densities(p, sides=(A, A, 1.0), alpha=0.9)
    rel = (dp["T00"] + PI ** 2 / 720) / (PI ** 2 / 720)
    print(f"  A = {A:5.1f}: T00(z=0.05,0.2,0.5) = {dp['T00']}, rel. dev = {rel}")
    if A == 32.0:
        # plates: u_E(z) = -pi^2/1440 + (3/(32 pi^2)) sum_n (z - n)^-4 ; closed form
        # sum_n (z-n)^-4 = pi^4 (1/sin^4 - 2/(3 sin^2))(pi z)
        sz = np.sin(PI * zs)
        uE_pl = -PI ** 2 / 1440 + 3 / (32 * PI ** 2) * PI ** 4 * (1 / sz ** 4 - 2 / (3 * sz ** 2))
        print(f"     u_E(z) = {dp['uE']}  plates closed form = {uE_pl}")

# --------------------------------------------------------------------------------------
hdr("C5-C7  approach to a face, an edge and a corner (cube); scaled by distance^4")
dists = np.array([1e-1, 3e-2, 1e-2, 3e-3, 1e-3])
paths = {
    "face": (np.array([0.5, 0.5, 0.0]), np.array([0.0, 0.0, 1.0])),
    "edge": (np.array([0.5, 0.0, 0.0]), np.array([0.0, 1.0, 1.0]) / np.sqrt(2)),
    "corner": (np.array([0.0, 0.0, 0.0]), np.array([1.0, 1.0, 1.0]) / np.sqrt(3)),
}
pred = {  # (uE, uB, T00) * d^4 * pi^2, leading order (derived before computing, see docstring)
    "face": (3 / 32, -3 / 32, None),
    "edge": (23 / 32, -25 / 32, -1 / 16),
    "corner": (293 / 128, -347 / 128, -27 / 64),
}
for name, (tgt, u) in paths.items():
    p = tgt[None, :] + dists[:, None] * u[None, :]
    dd = cl.local_densities(p)
    print(f"  {name}: predicted pi^2 d^4 x (u_E, u_B, T00) -> {pred[name]}")
    for i, dist in enumerate(dists):
        s = PI ** 2 * dist ** 4
        print(f"    d = {dist:.0e}: {s * dd['uE'][i]:+.8f} {s * dd['uB'][i]:+.8f} "
              f"{s * dd['T00'][i]:+.3e}   T00 = {dd['T00'][i]:+.6e}")
alpha_w = PI / 2
dc = -(PI ** 2 / alpha_w ** 2 + 11) * (PI ** 2 / alpha_w ** 2 - 1) / 720
print(f"  Deutsch-Candelas wedge coefficient at alpha = pi/2: pi^2 rho^4 T00 = {dc:+.6f} "
      f"(image result -1/16 = {-1 / 16:+.6f}); at alpha = pi (flat wall): "
      f"{-(1 + 11) * (1 - 1) / 720:+.1f}")
# face: T00 limit at the face centre and the finite remainders of u_E, u_B
zs = np.array([1e-2, 1e-3, 1e-4])
pf = np.stack([np.full(3, 0.5), np.full(3, 0.5), zs], axis=1)
dd = cl.local_densities(pf)
for i, z in enumerate(zs):
    print(f"  face centre, z = {z:.0e}: T00 = {dd['T00'][i]:+.10f}; u_E - 3/(32pi^2 z^4) = "
          f"{dd['uE'][i] - 3 / (32 * PI ** 2 * z ** 4):+.6f}; "
          f"u_B + 3/(32pi^2 z^4) = {dd['uB'][i] + 3 / (32 * PI ** 2 * z ** 4):+.6f}")

# --------------------------------------------------------------------------------------
hdr("Is T00 negative everywhere?  3D grid in one octant (by symmetry the whole cube)")
g = (np.arange(24) + 0.5) / 48.0  # (0, 0.5)
X, Y, Zg = np.meshgrid(g, g, g, indexing="ij")
P3 = np.stack([X.ravel(), Y.ravel(), Zg.ravel()], axis=1)
d3 = cl.local_densities(P3)
imax = np.argmax(d3["T00"])
print(f"  {len(P3)} points: max T00 = {d3['T00'][imax]:+.6f} at {P3[imax]}; "
      f"min T00 = {d3['T00'].min():+.4e}")
print(f"  fraction of the volume where T00 within 10% of the centre value: "
      f"{np.mean(np.abs(d3['T00'] / T0 - 1) < 0.1):.3f}; within a factor 2: "
      f"{np.mean(np.abs(d3['T00'] / T0) < 2):.3f}")
print(f"  u_E > 0 at {np.mean(d3['uE'] > 0):.3f} of grid points, u_B < 0 at {np.mean(d3['uB'] < 0):.3f}")

# --------------------------------------------------------------------------------------
hdr("Line cuts and slice (data files)")
dline = np.logspace(-3, 0, 181)
rows = []
cuts = {}
for name, (tgt, u) in paths.items():
    D = np.linalg.norm(np.array([0.5, 0.5, 0.5]) - tgt)
    dl = dline[dline <= D] if name != "face" else dline[dline <= 0.5]
    dl = np.append(dl, D) if dl[-1] < D else dl
    p = tgt[None, :] + dl[:, None] * u[None, :]
    dd = cl.local_densities(p)
    cuts[name] = (dl, dd)
    for i in range(len(dl)):
        rows.append((name, dl[i], *p[i], dd["uE"][i], dd["uB"][i], dd["T00"][i]))
with open(HERE / "sa2_cube_linecuts.csv", "w") as f:
    f.write("# K8.sa2 B1 line cuts from a face centre / edge midpoint / corner to the cube centre;"
            " d = distance from the wall element; densities in hbar c / L^4\n")
    f.write("path,d,x,y,z,uE,uB,T00\n")
    for r in rows:
        f.write(f"{r[0]},{r[1]:.6e},{r[2]:.6e},{r[3]:.6e},{r[4]:.6e},{r[5]:.10e},{r[6]:.10e},"
                f"{r[7]:.10e}\n")
print(f"  wrote {HERE / 'sa2_cube_linecuts.csv'} ({len(rows)} rows)")

n = 64  # octant grid on the slice z = 1/2, mirrored
q = (np.arange(n) + 0.5) / (2 * n)
QX, QY = np.meshgrid(q, q, indexing="ij")
PS = np.stack([QX.ravel(), QY.ravel(), np.full(QX.size, 0.5)], axis=1)
ds = cl.local_densities(PS)


def mirror(a):
    a = a.reshape(n, n)
    top = np.concatenate([a, a[::-1, :]], axis=0)
    return np.concatenate([top, top[:, ::-1]], axis=1)


full = {k: mirror(ds[k]) for k in ("uE", "uB", "T00")}
xs = np.concatenate([q, 1 - q[::-1]])
with open(HERE / "sa2_cube_slice.csv", "w") as f:
    f.write("# K8.sa2 B1 slice z = L/2; densities in hbar c / L^4\nx,y,uE,uB,T00\n")
    for i in range(2 * n):
        for j in range(2 * n):
            f.write(f"{xs[i]:.6f},{xs[j]:.6f},{full['uE'][i, j]:.8e},{full['uB'][i, j]:.8e},"
                    f"{full['T00'][i, j]:.8e}\n")
print(f"  wrote {HERE / 'sa2_cube_slice.csv'} ({(2 * n) ** 2} rows)")

# --------------------------------------------------------------------------------------
style()
fig, axs = plt.subplots(2, 3, figsize=(13.5, 8.6))
titles = {"uE": "electric part ½ε₀⟨E²⟩", "uB": "magnetic part ⟨B²⟩/2μ₀", "T00": "total T⁰⁰"}
norm = SymLogNorm(linthresh=0.1, linscale=0.6, vmin=-1e3, vmax=1e3, base=10)
for ax, key in zip(axs[0], ("uE", "uB", "T00")):
    if key == "T00":   # negative everywhere: show -T00 on a log scale to resolve the interior
        im = ax.pcolormesh(xs, xs, -full[key].T, cmap="Blues",
                           norm=LogNorm(vmin=0.2, vmax=1e3), shading="nearest", rasterized=True)
        ax.set_title("total: −T⁰⁰ (T⁰⁰ < 0 everywhere), z = L/2", fontsize=10)
        cs = ax.contour(xs, xs, -full[key].T, levels=[0.3, 0.5, 1, 3, 10], colors="k",
                        linewidths=0.5)
        ax.clabel(cs, fontsize=6, fmt="%g")
        cb = fig.colorbar(im, ax=ax, shrink=0.85)
        cb.set_label("−T⁰⁰ in ħc/L⁴ (log)", fontsize=8)
        ax.set_aspect("equal")
        ax.set_xlabel("x / L")
        ax.set_ylabel("y / L")
        ax.grid(False)
        continue
    im = ax.pcolormesh(xs, xs, full[key].T, cmap="RdBu_r", norm=norm, shading="nearest",
                       rasterized=True)
    ax.set_aspect("equal")
    ax.set_title(f"{titles[key]}, slice z = L/2", fontsize=10)
    ax.set_xlabel("x / L")
    ax.set_ylabel("y / L")
    ax.grid(False)
    cs = ax.contour(xs, xs, full[key].T, levels=[-1, -0.5, -0.3, 0.3, 0.5, 1], colors="k",
                    linewidths=0.5)
    ax.clabel(cs, fontsize=6, fmt="%g")
    cb = fig.colorbar(im, ax=ax, shrink=0.85)
    cb.set_label("ħc/L⁴ (symlog)", fontsize=8)
labels = {"face": "towards a face centre", "edge": "towards an edge midpoint",
          "corner": "towards a corner"}
for ax, name in zip(axs[1], ("face", "edge", "corner")):
    dl, dd = cuts[name]
    ax.plot(dl, dd["uE"], color=SERIES[1], label="½ε₀⟨E²⟩")
    ax.plot(dl, dd["uB"], color=SERIES[0], label="⟨B²⟩/2μ₀")
    ax.plot(dl, dd["T00"], color="#191919", lw=2.2, label="T⁰⁰ (sum)")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=0.1, linscale=0.6)
    ax.axhline(0, color="#999999", lw=0.6)
    ax.set_xlabel(f"distance from the {name} / L  (cube centre at right end)")
    ax.set_ylabel("energy density (ħc/L⁴, symlog)")
    ax.set_title(f"line cut {labels[name]}", fontsize=10)
    ax.legend(loc="upper right" if name == "face" else "lower right")
fig.suptitle("Where the zero-point energy sits in a perfectly conducting cube "
             "(renormalised: free space = 0)", fontsize=12)
fig.tight_layout()
save(fig, "k8/sa2_cube_energy_map.png")

fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.0))
for ax, name in zip(axs, ("face", "edge", "corner")):
    dl, dd = cuts[name]
    s = PI ** 2 * dl ** 4
    ax.plot(dl, s * dd["uE"], color=SERIES[1], label="π² d⁴ · ½ε₀⟨E²⟩")
    ax.plot(dl, s * dd["uB"], color=SERIES[0], label="π² d⁴ · ⟨B²⟩/2μ₀")
    ax.plot(dl, s * dd["T00"], color="#191919", lw=2.2, label="π² d⁴ · T⁰⁰")
    pe, pb, pt = pred[name]
    for val, col in ((pe, SERIES[1]), (pb, SERIES[0]), (pt, "#191919")):
        if val is not None:
            ax.axhline(val, color=col, ls=":", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(f"distance d from the {name} / L")
    ax.set_ylabel("π² d⁴ × density (units ħc)")
    ax.set_title({"face": "face: ±3/32, T⁰⁰ → 0", "edge": "edge: T⁰⁰ → −1/16 (wedge π/2)",
                  "corner": "corner (diagonal): T⁰⁰ → −27/64"}[name], fontsize=10)
    ax.legend(fontsize=7)
fig.suptitle("Near-wall laws (dotted: leading-order image predictions)", fontsize=11)
fig.tight_layout()
save(fig, "k8/sa2_cube_asymptotics.png")

print(f"\nrun time {time.time() - t0:.1f} s")
