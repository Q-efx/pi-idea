"""Deterministic command shaping for a damped, unit-gain oscillator.

For x'' + 2*zeta*omega*x' + omega**2*x = omega**2*u, each positive
command increment produces a decaying step-error phasor. The metric is
the amplitude of that phasor at a shared deadline, per unit final command.
It is a linear-model test, not a claim that pi itself improves control.
"""

import math

import numpy as np


ZETA = 0.05
FREQUENCIES = (1.0, 1.6)  # rad/s; distinct resonances in arbitrary units


def _half_turn(omega):
    return math.pi / (omega * math.sqrt(1 - ZETA**2))


def _two(omega, delay):
    """Best nonnegative two-impulse weights at a prescribed delay."""
    p = np.exp((-ZETA * omega + 1j * omega * math.sqrt(1 - ZETA**2)) * delay)
    # Minimize |w0*p + (1-w0)|, with w0 in [0,1].
    w0 = float(np.clip(-np.real(p - 1) / abs(p - 1) ** 2, 0, 1))
    return np.array([w0, 1 - w0])


def _three_nonpi(omega, half_turn):
    """Exactly cancel one nominal mode using non-half-turn pulse spacing."""
    times = np.array([0.0, 0.8 * half_turn, 1.6 * half_turn])
    s = -ZETA * omega + 1j * omega * math.sqrt(1 - ZETA**2)
    p = np.exp(s * (2 * half_turn - times))
    matrix = np.vstack((p.real, p.imag, np.ones(3)))
    weights = np.linalg.solve(matrix, [0.0, 0.0, 1.0])
    assert np.all(weights >= -1e-12)
    return times, weights


def _pulses(weights, times, deadline, omega, zeta):
    wd = omega * math.sqrt(1 - zeta**2)
    s = -zeta * omega + 1j * wd
    return complex(np.dot(weights, np.exp(s * (deadline - times))))


def _ramp(deadline, omega, zeta):
    s = -zeta * omega + 1j * omega * math.sqrt(1 - zeta**2)
    return complex(np.expm1(s * deadline) / (s * deadline))


def run():
    """Return flat JSON-compatible rows; no files, randomness, or output."""
    f1, f2 = FREQUENCIES
    h1, h2 = _half_turn(f1), _half_turn(f2)
    k1, k2 = math.exp(-ZETA * f1 * h1), math.exp(-ZETA * f2 * h2)
    two = np.array([1.0, k1]) / (1 + k1)
    three = np.convolve(two, two)
    dual_w = np.kron(np.array([1.0, k1]) / (1 + k1),
                     np.array([1.0, k2]) / (1 + k2))
    dual_t = np.array([0.0, h2, h1, h1 + h2])
    nonpi_t, nonpi_w = _three_nonpi(f1, h1)
    # Each tuple has the same observation deadline within its budget group.
    schedules = [
        ("one_half_turn", "step", h1, [0.0], [1.0]),
        ("one_half_turn", "pi_two", h1, [0.0, h1], two),
        ("one_half_turn", "nonpi_two", h1, [0.0, 0.8 * h1], _two(f1, 0.8 * h1)),
        ("one_half_turn", "linear_ramp", h1, None, None),
        ("two_half_turns", "step", 2 * h1, [0.0], [1.0]),
        ("two_half_turns", "pi_three", 2 * h1, [0.0, h1, 2 * h1], three),
        ("two_half_turns", "nonpi_three", 2 * h1, nonpi_t, nonpi_w),
        ("two_half_turns", "linear_ramp", 2 * h1, None, None),
        ("two_modes", "step", h1 + h2, [0.0], [1.0]),
        ("two_modes", "dual_convolution", h1 + h2, dual_t, dual_w),
        ("two_modes", "four_uniform", h1 + h2,
         np.linspace(0, h1 + h2, 4), np.full(4, 0.25)),
        ("two_modes", "linear_ramp", h1 + h2, None, None),
    ]
    rows = []
    for budget, method, deadline, times, weights in schedules:
        if times is not None:
            times = np.asarray(times, dtype=float)
            weights = np.asarray(weights, dtype=float)
            assert np.all(weights >= -1e-12) and abs(sum(weights) - 1) < 1e-12
            assert np.all(times >= 0) and np.all(times <= deadline + 1e-12)
            delay_area = float(weights @ times)  # integral of 1-u(t)
            completion = float(max(times))
            count = len(times)
        else:
            delay_area, completion, count = deadline / 2, deadline, 0
        for mode, nominal in enumerate(FREQUENCIES, start=1):
            for case, scale, zeta in (("nominal", 1.0, ZETA),
                                      ("freq_minus_10pct", 0.9, ZETA),
                                      ("freq_plus_10pct_damping_08", 1.1, 0.08)):
                omega = nominal * scale
                phasor = (_ramp(deadline, omega, zeta) if times is None else
                          _pulses(weights, times, deadline, omega, zeta))
                amplitude = abs(phasor) / math.sqrt(1 - zeta**2)
                plain = math.exp(-zeta * omega * deadline) / math.sqrt(1 - zeta**2)
                row = dict(budget=budget, method=method, mode=mode, case=case,
                           nominal_omega=nominal, omega=omega, zeta=zeta,
                           deadline=deadline, completion_time=completion,
                           delay_area=delay_area, impulse_count=count,
                           residual_amplitude=amplitude,
                           residual_vs_step=amplitude / plain)
                assert all(math.isfinite(v) for v in row.values() if isinstance(v, float))
                rows.append(row)
    # Analytical zeros, DC gain, and an independent two-pulse cancellation check.
    assert abs(_pulses(two, np.array([0, h1]), h1, f1, ZETA)) < 1e-12
    assert abs(_pulses(three, np.array([0, h1, 2 * h1]), 2 * h1, f1, ZETA)) < 1e-12
    assert abs(_pulses(nonpi_w, nonpi_t, 2 * h1, f1, ZETA)) < 1e-12
    for omega in FREQUENCIES:
        assert abs(_pulses(dual_w, dual_t, h1 + h2, omega, ZETA)) < 1e-12
    assert len(rows) == 72 and all(row.keys() == rows[0].keys() for row in rows)
    return rows
