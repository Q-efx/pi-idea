"""Pilot selected antithetic angles for circular integration.

Every method receives 128 function calls per trial.  The adaptive method
spends 32 of them on a discarded pilot and estimates with 96 fresh calls.
The target is the uniform circle mean, not the unnormalised integral.
"""

import math

import numpy as np


BUDGET = 128
TRIALS = 192
ANGLES = np.array([math.pi, math.pi / 2, math.pi / 4])
SPLIT = (41, 43, 44)  # near-equal, pairwise coprime, sum 128
CASES = {
    "odd_harmonics": ((1, 1.0, 0.0), (3, 0.0, 0.7), (2, 0.2, 0.0)),
    "twofold": ((2, 1.0, 0.0), (6, 0.0, 0.6), (1, 0.15, 0.0)),
    "fourfold": ((4, 1.0, 0.0), (12, 0.0, 0.4), (2, 0.1, 0.0)),
    "mixed_parity": ((1, 1.0, 0.0), (2, 1.0, 0.0), (4, 0.0, 0.4)),
    "grid_alias_128": ((128, 1.0, 0.0), (2, 0.3, 0.0)),
    "split_alias": ((41, 1.0, 0.0), (43, 1.0, 0.0)),
    "split_single_alias": ((41*43, 1.0, 0.0),),
}


def _function(x, terms):
    y = np.ones_like(x, dtype=float)
    for k, cosine, sine in terms:
        y += cosine * np.cos(k * x) + sine * np.sin(k * x)
    return y


def _pair_mean(x, angle, terms):
    return np.mean((_function(x, terms) + _function(x + angle, terms)) / 2)


def _grid(n, rng):
    return (np.arange(n) + rng.random()) * (2*math.pi/n)


def alias_sweep():
    """Scan 1 + cos(kx), k=1..1800, one reproducible set of rotations.

    The median rejects one corrupted grid. Its guarantee ends at 41*43.
    """
    rng = np.random.default_rng(907)
    k = np.arange(1, 1801)[:, None]
    def errors(n):
        return np.cos(k*_grid(n, rng)).mean(axis=1)
    split = np.median([errors(n) for n in SPLIT], axis=0)
    full = errors(BUDGET)
    assert np.max(np.abs(split[:41*43-1])) < 1e-10
    for method, e in [('split_median', split), ('rotated_grid', full)]:
        print("ALIAS", method, "max_abs_1_1762", float(np.max(np.abs(e[:1762]))),
              "failed_1_1800", (1+np.flatnonzero(abs(e)>1e-10)).tolist())


def run():
    """Return aggregate held-out errors, with all pilot calls budgeted."""
    assert BUDGET % 2 == 0 and TRIALS > 1
    assert sum(SPLIT) == BUDGET
    alias_sweep()
    pilot_pairs = 8
    pilot_calls = pilot_pairs * (1 + len(ANGLES))
    production_calls = BUDGET - pilot_calls
    assert pilot_calls == 32 and production_calls > 0 and production_calls % 2 == 0
    results = []
    for case_index, (case, terms) in enumerate(CASES.items()):
        errors = {name: [] for name in ("iid", "fixed_pi", "adaptive", "rotated_grid",
                                         "split_median", "stratified")}
        counts = np.zeros(len(ANGLES), dtype=int)
        for trial in range(TRIALS):
            # Separate child streams ensure the pilot never sees evaluation points.
            streams = np.random.SeedSequence([20261230, case_index, trial]).spawn(6)
            pilot_rng, iid_rng, pair_rng, grid_rng, split_rng, strat_rng = map(np.random.default_rng, streams)
            base = pilot_rng.uniform(0, 2 * math.pi, pilot_pairs)
            base_values = _function(base, terms)  # 8 calls, shared by candidates
            pilot_scores = []
            for angle in ANGLES:
                paired = (base_values + _function(base + angle, terms)) / 2
                pilot_scores.append(float(np.var(paired, ddof=1)))
            choice = int(np.argmin(pilot_scores))
            counts[choice] += 1

            iid_x = iid_rng.uniform(0, 2 * math.pi, BUDGET)
            errors["iid"].append(float(np.mean(_function(iid_x, terms)) - 1))
            # A common production stream makes the fixed/adaptive comparison paired.
            paired_x = pair_rng.uniform(0, 2 * math.pi, BUDGET // 2)
            errors["fixed_pi"].append(float(_pair_mean(paired_x, math.pi, terms) - 1))
            errors["adaptive"].append(float(
                _pair_mean(paired_x[:production_calls // 2], ANGLES[choice], terms) - 1
            ))
            rotation = grid_rng.uniform(0, 2 * math.pi / BUDGET)
            grid_x = rotation + 2 * math.pi * np.arange(BUDGET) / BUDGET
            errors["rotated_grid"].append(float(np.mean(_function(grid_x, terms)) - 1))
            means = [np.mean(_function(_grid(n, split_rng), terms)) for n in SPLIT]
            errors["split_median"].append(float(np.median(means)-1))
            sx = (np.arange(BUDGET)+strat_rng.random(BUDGET)) * (2*math.pi/BUDGET)
            errors["stratified"].append(float(np.mean(_function(sx, terms))-1))

        iid_rmse = float(np.sqrt(np.mean(np.square(errors["iid"]))))
        assert iid_rmse > 0 and int(counts.sum()) == TRIALS
        for method, values in errors.items():
            values = np.asarray(values)
            rmse = float(np.sqrt(np.mean(values ** 2)))
            row = {
                "case": case,
                "method": method,
                "budget": BUDGET,
                "trials": TRIALS,
                "pilot_evals": pilot_calls if method == "adaptive" else 0,
                "estimate_evals": production_calls if method == "adaptive" else BUDGET,
                "truth": 1.0,
                "bias": float(np.mean(values)),
                "variance": float(np.var(values, ddof=1)),
                "rmse": rmse,
                "rmse_ratio_iid": rmse / iid_rmse,
                "pi_rate": float(counts[0] / TRIALS) if method == "adaptive" else float(method == "fixed_pi"),
                "half_pi_rate": float(counts[1] / TRIALS) if method == "adaptive" else 0.0,
                "quarter_pi_rate": float(counts[2] / TRIALS) if method == "adaptive" else 0.0,
            }
            assert row["pilot_evals"] + row["estimate_evals"] == BUDGET
            assert all(math.isfinite(v) for v in (row["bias"], row["variance"], rmse))
            results.append(row)
    assert all(set(row) == set(results[0]) for row in results)
    return results
