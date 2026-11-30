"""E1 - Reconstructing the forgotten teenage formula from its units.

Ingredients the user remembers: P = U*I, E = m c^2, a circle (pi, 2*pi*r),
rotation / movement, force (newton) and time (seconds).

1. What does each half-remembered unit actually measure?
2. Brute force: which simple formulas built from the ingredients land on each unit?
   (Shows the trap: every unit is reachable, usually in several ways.)
3. The candidate chains, dimension-checked.
"""
from itertools import product

import numpy as np

# dimension vectors over SI base units (kg, m, s, A)
BASE = ("kg", "m", "s", "A")


def dim(kg=0, m=0, s=0, A=0):
    return np.array([kg, m, s, A])


N = dim(kg=1, m=1, s=-2)
M = dim(m=1)
S = dim(s=1)
J = N + M
W = J - S

REMEMBERED = {
    "N*m/s":   (N + M - S,     "watt = power (just P = U*I again)"),
    "N*s":     (N + S,         "momentum (e.g. E/c = m*c)"),
    "N*m*s":   (N + M + S,     "action / angular momentum  <- unit of Planck's constant h"),
    "N/(m*s)": (N - M - S,     "W/m^2 = intensity, energy flux (sunlight per m^2)"),
    "N/s":     (N - S,         "'yank' = rate of change of force"),
    "N*s/m":   (N + S - M,     "kg/s = damping coefficient / mass flow"),
    "N":       (N,             "force"),
    "N*m":     (N + M,         "energy (joule) or torque"),
}

# ingredients of the teenage calculation
INGR = {
    "P(=UI)": W,
    "m": dim(kg=1),
    "c": dim(m=1, s=-1),
    "r": M,
    "T": S,
}


def fmt_dim(v):
    parts = []
    for name, p in zip(BASE, v):
        if p == 1:
            parts.append(name)
        elif p != 0:
            parts.append(f"{name}^{p}")
    return "*".join(parts) or "1"


def fmt_mono(exps):
    num, den = [], []
    for (name, _), p in zip(INGR.items(), exps):
        if p == 0:
            continue
        tgt = num if p > 0 else den
        tgt.append(name if abs(p) == 1 else f"{name}^{abs(p)}")
    s = "*".join(num) or "1"
    if len(den) == 1:
        s += "/" + den[0]
    elif den:
        s += "/(" + "*".join(den) + ")"
    return s


def main():
    print("=" * 78)
    print("E1  What do the remembered units mean?")
    print("=" * 78)
    for u, (v, meaning) in REMEMBERED.items():
        print(f"  {u:9s} = {fmt_dim(v):18s} -> {meaning}")

    print("\nBrute force: monomials P^a m^b c^d r^f T^g, exponents in -2..2")
    names = list(INGR)
    vecs = np.array([INGR[n] for n in names])
    hits = {u: [] for u in REMEMBERED}
    total = 0
    for exps in product(range(-2, 3), repeat=len(names)):
        if not any(exps):
            continue
        total += 1
        d = np.asarray(exps) @ vecs
        for u, (v, _) in REMEMBERED.items():
            if np.array_equal(d, v):
                hits[u].append(exps)
    print(f"  {total} candidate formulas scanned")
    for u in REMEMBERED:
        hs = sorted(hits[u], key=lambda e: (sum(map(abs, e)), e))
        ex = ", ".join(fmt_mono(e) for e in hs[:3])
        print(f"  {u:9s}: {len(hs):3d} formulas, simplest: {ex}")
    print("  -> every remembered unit is reachable many ways; the units alone")
    print("     cannot identify the original formula (and prove nothing).")

    print("\nCandidate chains (each dimension-checked):")
    chains = [
        ("P = U*I = E/t, E = m c^2, distance = one circle 2*pi*r, P = F*v",
         "F = U*I*T/(2*pi*r) = m c^2/(2*pi*r)", W + S - M, N),
        ("same, divided by the time T once more",
         "F/T = m c^2/(2*pi*r*T)", J - M - S, N - S),
        ("energy per area per time through a circle",
         "S = U*I/(pi r^2)", W - 2 * M, N - M - S),
        ("energy * period of one turn (phase-space area)",
         "E*T = m c^2 * T", J + S, N + M + S),
        ("naive: E -> pi, t -> 2*pi*r inside P = E/t",
         "P = pi/(2*pi*r) = 1/(2r)", -M, W),
    ]
    for story, formula, got, want in chains:
        ok = "OK " if np.array_equal(got, want) else "BROKEN"
        print(f"  [{ok}] {formula:34s} units {fmt_dim(got):14s} | {story}")
    print("  The naive substitution breaks units; it only becomes consistent if you")
    print("  restore the two constants physicists set to 1 on purpose:")
    print("     time <-> length   needs a speed:   t = 2*pi*r / c       (c = 1)")
    print("     energy <-> angle  needs hbar:      E*t = phase * hbar   (hbar = 1)")
    print("  That consistent version is followed up in e5_ring.py.")


if __name__ == "__main__":
    main()
