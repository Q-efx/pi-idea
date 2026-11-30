"""E6 - Numerology calibrator: how easy is it to 'find' a constant with pi?

Build a modest space of formulas made of pi and small whole numbers, then ask:
how often does a RANDOM number get matched to 0.01%? If random numbers get
matched about as often as famous constants, a match means nothing.
"""
from itertools import product

import numpy as np

rng = np.random.default_rng(1)


def formula_space():
    vals, names = [], []
    for p, q, k in product(range(1, 13), range(1, 13), range(-6, 7)):
        if np.gcd(p, q) == 1:
            vals.append(p / q * np.pi**k); names.append(f"{p}/{q}*pi^{k}")
    for p, q, k in product(range(1, 13), range(1, 13), range(-11, 12, 2)):
        if np.gcd(p, q) == 1:
            vals.append(p / q * np.pi**(k / 2)); names.append(f"{p}/{q}*pi^({k}/2)")
    for a, b, d, f in product(range(0, 6), range(0, 6), range(0, 6), range(-3, 4)):
        if a or b or d:
            vals.append(a * np.pi**3 + b * np.pi**2 + d * np.pi + f)
            names.append(f"{a}pi^3+{b}pi^2+{d}pi{f:+d}")
    vals = np.array(vals)
    keep = (vals >= 1) & (vals <= 1e4)
    return vals[keep], [n for n, k in zip(names, keep) if k]


def matches(target, vals, names, tol):
    rel = np.abs(vals / target - 1)
    idx = np.where(rel < tol)[0]
    return sorted(((rel[i], names[i]) for i in idx))


def main():
    print("=" * 78)
    print("E6  Numerology calibrator")
    print("=" * 78)
    vals, names = formula_space()
    print(f"  formula space: {len(vals)} expressions of pi and small integers with values 1..10,000")
    famous = {"proton/electron mass ratio": 1836.15267343, "1/fine-structure constant": 137.035999177}
    for name, x in famous.items():
        m = matches(x, vals, names, 1e-4)
        best = ", ".join(f"{n} ({r*100:.4f}%)" for r, n in m[:3]) or "none"
        print(f"  {name:28s} {x:<14}: {len(m)} match(es) within 0.01%: {best}")
    for tol in (1e-3, 1e-4, 1e-5):
        targets = np.exp(rng.uniform(np.log(1), np.log(1e4), 20000))
        srt = np.sort(vals)
        j = np.clip(np.searchsorted(srt, targets), 1, len(srt) - 1)
        nearest = np.minimum(np.abs(srt[j] / targets - 1), np.abs(srt[j - 1] / targets - 1))
        print(f"  random numbers matched within {tol*100:g}%: {100*np.mean(nearest < tol):5.1f}%")
    print("  -> with a few thousand formulas, a 'match' to a few digits is expected by chance.")
    print("     Confession: the third formula family (a*pi^3+b*pi^2+d*pi+f) was added BECAUSE")
    print("     I knew 4pi^3+pi^2+pi ~ 137 - choosing the search after seeing the answer is")
    print("     exactly the trap. Famous coincidences come from huge searches; only hits get told.")
    print("     A real law predicts NEW numbers before you look (like E5's hydrogen and Sun).")


if __name__ == "__main__":
    main()
