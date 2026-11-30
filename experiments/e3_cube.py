"""E3 - The 1 m x 1 m x 1 m cube.

A) Ledger: a 1 m^3 cube inside a closed 3 m^3 room. The cube holds fuel
   (chemical energy) that slowly turns into heat; heat diffuses out through the
   cube's walls. Every joule crossing each wall face is booked.
   -> the CONTENTS of the cube do not stay at 100%;
      contents + 'exported through the walls' do, to rounding error.

B) 'Pump it empty - something refills it': a ladder of what is left in 1 m^3.

C) Equalisation and the '98%': two cubes trade energy randomly (total exactly
   fixed). They equalise on average, but every cube fluctuates by ~1/sqrt(n)
   for n particles. 98% (a 2% wobble) means a cube of only ~2,500 particles.
"""
import numpy as np

from common import GRID, INK2, SERIES, c, hbar, sigma_SB, save, style
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

rng = np.random.default_rng(7)


# ------------------------------------------------------------------ A) ledger
def ledger():
    n, dx = 30, 0.1                        # 3 m room, 10 cm cells
    D, kappa, dt, t_end = 0.005, 1 / 30, 0.25, 600.0
    s = slice(10, 20)                      # the 1 m^3 cube
    V = dx**3
    u = np.full((n, n, n), 100.0)          # heat [J/m^3], room in equilibrium
    fuel = np.zeros_like(u)
    fuel[s, s, s] = 1000.0                 # chemical energy [J/m^3]

    cube = np.zeros((n, n, n), bool); cube[s, s, s] = True
    E_heat0 = u[cube].sum() * V
    E_chem0 = fuel[cube].sum() * V
    E_cube0 = E_heat0 + E_chem0
    E_room0 = (u.sum() + fuel.sum()) * V

    steps = int(t_end / dt)
    rec = np.empty((steps + 1, 4))         # t, heat_in, chem_in, exported
    exported = 0.0
    rec[0] = 0, E_heat0, E_chem0, 0
    snap = None
    for k in range(1, steps + 1):
        # face fluxes (J per step) between neighbouring cells, axis by axis
        div = np.zeros_like(u)
        for ax in range(3):
            q = -D * np.diff(u, axis=ax) / dx * dx**2 * dt       # flux from i to i+1
            # cube boundary faces on this axis: between 9|10 (inflow positive) and 19|20
            sl_lo = [s, s, s]; sl_lo[ax] = 9
            sl_hi = [s, s, s]; sl_hi[ax] = 19
            exported += -q[tuple(sl_lo)].sum() + q[tuple(sl_hi)].sum()
            pad = [(0, 0)] * 3
            pad[ax] = (1, 0); qin = np.pad(q, pad)
            pad[ax] = (0, 1); qout = np.pad(q, pad)
            div += qout - qin
        burn = kappa * fuel * dt
        fuel -= burn
        u = u - div / V + burn
        rec[k] = k * dt, u[cube].sum() * V, fuel[cube].sum() * V, exported
        if abs(k * dt - 60) < dt / 2:
            snap = u[:, :, n // 2].copy()

    t, heat, chem, exp = rec.T
    ledger_err = np.max(np.abs(heat + chem + exp - E_cube0)) / E_cube0
    room_err = abs((u.sum() + fuel.sum()) * V - E_room0) / E_room0
    print("=" * 78)
    print("E3a The 1 m^3 cube ledger (3D diffusion + chemical -> heat)")
    print("=" * 78)
    print(f"  cube at start: {E_cube0:.1f} J  ({E_chem0:.0f} J chemical + {E_heat0:.0f} J heat)")
    for tt in (0, 60, 200, 600):
        i = int(tt / dt)
        print(f"  t={tt:4.0f}s  inside={100*(heat[i]+chem[i])/E_cube0:6.2f}%  "
              f"[chem {100*chem[i]/E_cube0:5.1f}% heat {100*heat[i]/E_cube0:5.1f}%]  "
              f"exported={100*exp[i]/E_cube0:6.2f}%  sum={100*(heat[i]+chem[i]+exp[i])/E_cube0:.10f}%")
    print(f"  worst ledger error (inside + exported vs start): {ledger_err:.1e}")
    print(f"  whole closed room total drift:                   {room_err:.1e}")

    style()
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axs[0]
    ax.stackplot(t, 100 * chem / E_cube0, 100 * heat / E_cube0, 100 * exp / E_cube0,
                 colors=[SERIES[1], SERIES[0], SERIES[2]], alpha=0.9, edgecolor="#ffffff", linewidth=0.8,
                 labels=["chemical, inside the cube", "heat, inside the cube", "exported through the walls"])
    ax.set_xlim(0, t[-1]); ax.set_ylim(0, 102)
    ax.set_xlabel("time (s)"); ax.set_ylabel("% of the cube's starting energy")
    ax.set_title("Contents change; contents + what crossed the walls = 100%")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3)
    ax = axs[1]
    cmap = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
    im = ax.imshow(snap.T, origin="lower", extent=[0, 3, 0, 3], cmap=cmap)
    ax.plot([1, 2, 2, 1, 1], [1, 1, 2, 2, 1], color=SERIES[1], lw=1.6)
    ax.text(1.5, 2.06, "the 1 m³ cube", ha="center", fontsize=8, color=INK2)
    ax.set_xlabel("x (m)"); ax.set_ylabel("y (m)"); ax.grid(False)
    ax.set_title("Heat leaving the cube (slice, t = 60 s)")
    cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.set_label("heat (J/m³)", color=INK2, fontsize=8)
    cb.outline.set_visible(False)
    fig.tight_layout()
    save(fig, "e3_cube_ledger.png")


# ------------------------------------------------------------ B) vacuum ladder
def vacuum_ladder():
    p0, T0, gamma, V = 101325.0, 293.15, 1.4, 1.0
    a_rad = 4 * sigma_SB / c
    G = 6.67430e-11
    H0 = 67.4e3 / 3.0857e22
    rho_crit = 3 * H0**2 / (8 * np.pi * G)
    u_lambda = 0.685 * rho_crit * c**2
    casimir = lambda d: np.pi**2 * hbar * c / (240 * d**4)

    print("\n" + "=" * 78)
    print("E3b Pump the cube empty - what refills it?  (1 m^3)")
    print("=" * 78)
    rows = [
        ("air at 20 C, 1 atm (thermal energy of the gas)", f"{p0*V/(gamma-1)/1e3:.0f} kJ"),
        ("open an evacuated cube: work the atmosphere does", f"{p0*V/gamma/1e3:.1f} kJ  -> inflowing air ends at "
         f"{gamma*T0-273.15:.0f} C"),
        ("hard vacuum, walls at 20 C: thermal light refills it", f"{a_rad*T0**4*1e6:.2f} uJ  (within ~3 ns)"),
        ("deep space, 2.725 K microwave background", f"{a_rad*2.725**4:.2e} J"),
        ("dark energy (if a cosmological constant)", f"{u_lambda:.1e} J  - the same in EVERY m^3, always"),
        ("absolute zero: zero-point energy of fields", "not measurable alone, only differences:"),
        ("   Casimir pull between plates 1 um apart", f"{casimir(1e-6)*1e3:.2f} mPa"),
        ("   Casimir pull between plates 10 nm apart", f"{casimir(1e-8)/p0:.2f} atm"),
    ]
    for k, v in rows:
        print(f"  {k:52s} {v}")
    print("  -> you can never make the cube 'empty'. The one entry that is literally the")
    print("     same in every cube at every time is dark energy; because of it, the TOTAL")
    print("     energy of the expanding universe is not conserved (more cubes, same density).")


# ------------------------------------------------- C) equalisation and the 98%
def exchange(eps, idx_a, idx_b):
    """random pairwise split of energy between particles idx_a[k] <-> idx_b[k]"""
    tot = eps[idx_a] + eps[idx_b]
    r = rng.random(tot.size)
    eps[idx_a], eps[idx_b] = r * tot, (1 - r) * tot


def two_cubes(n, sweeps, p_wall=0.01):
    eps = np.concatenate([np.full(n, 2.0), np.zeros(n)])   # cube A hot, cube B 'empty'
    A, B = np.arange(n), np.arange(n, 2 * n)
    share = np.empty(sweeps + 1); share[0] = 1.0
    total0 = eps.sum()
    for k in range(sweeps):
        for cube in (A, B):                               # collisions inside each cube
            p = rng.permutation(cube); exchange(eps, p[0::2], p[1::2])
        m = max(1, int(p_wall * n))                       # a few collisions through the wall
        exchange(eps, rng.choice(A, m, replace=False), rng.choice(B, m, replace=False))
        share[k + 1] = eps[A].sum() / eps.sum()
    return share, eps, abs(eps.sum() - total0) / total0


def equalise():
    print("\n" + "=" * 78)
    print("E3c Equalisation and the '98%'")
    print("=" * 78)
    sweeps = 1500
    small, _, d1 = two_cubes(2_500, sweeps)
    big, eps_big, d2 = two_cubes(250_000, sweeps)
    print(f"  total energy drift: {max(d1, d2):.1e} (exactly 100% throughout)")
    print(f"  cube A share at the end: small cubes (2,500 particles) {100*small[-1]:.1f}%, "
          f"large (250,000) {100*big[-1]:.2f}%")
    eq = small[700:]
    print(f"  small cube's own energy wobbles by +/- {100*eq.std()/eq.mean():.2f}% around equilibrium")

    # fluctuation vs cube size, from one big equilibrated gas
    M = 2_000_000
    eps = rng.exponential(1.0, M)
    for _ in range(20):
        p = rng.permutation(M); exchange(eps, p[0::2], p[1::2])
    ns = np.unique(np.logspace(0, 4.3, 18).astype(int))
    rel = []
    for n in ns:
        cells = eps[: (M // n) * n].reshape(-1, n).sum(1)
        rel.append(cells.std() / cells.mean())
    rel = np.array(rel)
    print("  relative fluctuation of a cube's energy  ~ 1/sqrt(n):")
    for n, r in zip(ns[::4], rel[::4]):
        print(f"     n = {n:6d}:  {100*r:7.3f}%   (1/sqrt(n) = {100/np.sqrt(n):7.3f}%)")
    n_air = 101325 / (1.380649e-23 * 293.15)
    print(f"  2% wobble ('98%') <=> n = 2,500 particles;  1 m^3 of air has n = {n_air:.1e}"
          f" -> wobble {100/np.sqrt(n_air):.0e}%")

    style()
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
    ax = axs[0]
    x = np.arange(sweeps + 1)
    ax.plot(x, 100 * big, color=SERIES[0], lw=2.0, label="cube A (starts hot), 250,000 particles")
    ax.plot(x, 100 - 100 * big, color=SERIES[2], lw=2.0, label="cube B (starts empty), 250,000 particles")
    ax.plot(x, 100 * small, color=SERIES[1], lw=0.9, label="cube A, only 2,500 particles (wobbles)")
    ax.set_xlabel("time (collision rounds)"); ax.set_ylabel("share of total energy (%)")
    ax.set_title("Hot cube + empty cube equalise")
    ax.legend(loc="upper right")
    ax = axs[1]
    hist, edges = np.histogram(eps_big, bins=60, range=(0, 8), density=True)
    mids = 0.5 * (edges[1:] + edges[:-1])
    ax.bar(mids, hist, width=edges[1] - edges[0], color=SERIES[0], edgecolor="#ffffff", linewidth=0.6,
           label="simulated particles")
    ax.plot(mids, np.exp(-mids), color=SERIES[1], lw=2.0, label="Boltzmann  e^(-E/kT)")
    ax.set_yscale("log"); ax.set_xlabel("particle energy / average"); ax.set_ylabel("probability density")
    ax.set_title("Equal on average, not equal shares")
    ax.legend()
    ax = axs[2]
    ax.loglog(ns, 100 * rel, "o", color=SERIES[0], ms=5, label="simulation")
    nn = np.logspace(0, 4.5, 50)
    ax.loglog(nn, 100 / np.sqrt(nn), color=SERIES[1], lw=1.6, label="1/√n")
    ax.axhline(2, color=INK2, lw=0.8); ax.axvline(2500, color=INK2, lw=0.8)
    ax.annotate("2% wobble = '98%'\nat n ≈ 2,500", (2500, 2), xytext=(6, 8), textcoords="offset points",
                fontsize=8, color=INK2)
    ax.set_xlabel("particles in the cube (n)"); ax.set_ylabel("energy fluctuation (%)")
    ax.set_title("How exact is the 100%?")
    ax.legend(loc="lower left")
    for a in axs:
        a.grid(True, which="major", color=GRID)
    fig.tight_layout()
    save(fig, "e3_equalise.png")


if __name__ == "__main__":
    ledger()
    vacuum_ladder()
    equalise()
