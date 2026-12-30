"""Equal-mass Kepler binary: eccentricity creates odd temporal GW harmonics.

Units: a = GM = mean motion = 1; the fixed period is 2*pi. The common
distance and reduced-mass prefactor is omitted from h_plus. For an observer
normal to the orbital plane, h_plus = d²(x²-y²)/dt² =
2*(vx²-vy²+x*ax-y*ay). This is a temporal, not a mass-exchange, asymmetry.
"""

import numpy as np


def _orbit(mean_anomaly, eccentricity):
    """Solve Kepler's equation and return position, velocity, acceleration."""
    e = eccentricity
    E = np.array(mean_anomaly, dtype=float, copy=True)
    for _ in range(12):
        delta = (E - e * np.sin(E) - mean_anomaly) / (1 - e * np.cos(E))
        E -= delta
        if np.max(np.abs(delta)) < 2e-15:
            break
    c, s = np.cos(E), np.sin(E)
    radius = 1 - e * c
    x, y = c - e, np.sqrt(1 - e * e) * s
    vx, vy = -s / radius, np.sqrt(1 - e * e) * c / radius
    ax, ay = -x / radius**3, -y / radius**3
    residual = float(np.max(np.abs(E - e * s - mean_anomaly)))
    return x, y, vx, vy, ax, ay, residual


def _strain(orbit):
    x, y, vx, vy, ax, ay = orbit[:6]
    return 2 * (vx * vx - vy * vy + x * ax - y * ay)


def run():
    """Return six flat, JSON-compatible diagnostic records, one per e."""
    samples = 8192
    M = 2 * np.pi * np.arange(samples) / samples
    dt = 2 * np.pi / samples
    circular = _strain(_orbit(M, 0.0))
    circle_error = float(np.max(np.abs(circular + 4 * np.cos(2 * M))))
    assert circle_error < 1e-12
    rows = []
    for e in (0.0, 0.01, 0.03, 0.05, 0.1, 0.2):
        orbit = _orbit(M, e)
        h = _strain(orbit)
        # Independently differentiate velocities at neighboring mean anomalies.
        forward = _orbit(M + dt, e)
        backward = _orbit(M - dt, e)
        ax_fd = (forward[2] - backward[2]) / (2 * dt)
        ay_fd = (forward[3] - backward[3]) / (2 * dt)
        h_fd = 2 * (orbit[2] ** 2 - orbit[3] ** 2
                    + orbit[0] * ax_fd - orbit[1] * ay_fd)
        fd_error = float(np.linalg.norm(h - h_fd) / np.linalg.norm(h))
        half_error = float(np.linalg.norm(h - np.roll(h, samples // 2))
                           / np.linalg.norm(h))
        power = np.abs(np.fft.rfft(h)) ** 2
        power[0] = 0.0
        power[-1] *= 0.5  # one-sided Parseval weighting at the Nyquist bin
        total = float(np.sum(power))
        odd_fraction = float(np.sum(power[1::2]) / total)
        residual = orbit[6]
        assert residual < 1e-12 and fd_error < 2e-6
        assert abs(half_error - 2 * np.sqrt(odd_fraction)) < 1e-12
        rows.append({
            "eccentricity": float(e),
            "samples": int(samples),
            "period": float(2 * np.pi),
            "half_period_relative_rms": half_error,
            "odd_harmonic_power_fraction": odd_fraction,
            "harmonic_1_power_fraction": float(power[1] / total),
            "harmonic_2_power_fraction": float(power[2] / total),
            "harmonic_3_power_fraction": float(power[3] / total),
            "kepler_residual_max": float(residual),
            "finite_difference_relative_rms": fd_error,
            "circular_analytic_max_error": circle_error,
        })
    return rows


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2))
