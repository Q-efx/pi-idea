# Gravity tests G3, G4 and G5

Run from the repository root with Python 3.12 and NumPy 2.5.4. No random data, optional plotting packages, network data or GPUs are needed. All tests run by default and write CSVs and a checksummed summary to `gravity345_data` in the current directory.

```sh
uv run --no-project --python 3.12 --with numpy==2.5.4 python -u experiments/gravity345/run.py
```

With those dependencies installed, `python experiments/gravity345/run.py` also works. Leave Python assertions enabled. Use a fresh output directory for comparisons.

## Predictions and tests fixed before the full simulation

1. **G3**. Matched coplanar rotors at 90 degrees will have a vector 2f residual below 1e-10 of in-phase at radius/range 0.2 in the plane. DC, 4f and the tidal tensor will survive. Sweep phase for the harmonic law, check the radial component separately against Ross et al. (2107.00141), vary geometry and perturb masses, and test a different midpoint null. Acceleration harmonics are in units of total GM/R² and tidal harmonics in GM/R³. Midpoint data instead use G = 1, pair mass 1 and center distances 0.45.
2. **G4**. At the same luminosity evaluation budget, a uniform phase grid should improve on uniform time for this accelerating chirp. Regrouping the same phase nodes into full orbits should leave energies unchanged within 5e-13 relative per orbit. Compare total errors and per-bin errors, using analytic endpoints, two rules and a logarithmic x control. Separately integrate the shrinking orbit numerically and perturb the flux by 1 percent.
3. **G5**. Seconds should lose to mass units on mass-only holdouts. Test whether counting cycles beats both mass-scaled time and a control aligned by symmetric-mass-ratio times phase, by median fractional waveform RMS on joint holdouts. Require agreement in direction for both 1.5PN implementations at the finer grid. Count paired wins too. Test two resolutions, isolate mass ratio and spin, and include a frequency-aligned interpolation whose exactness for T2 is by construction.

All three tests use synthetic, idealized systems. Simulation errors quantify the numerical procedure inside a model. They do not measure its physical accuracy.

## Follow-up fixed before rerunning

The original log-x control used global endpoints when exporting per-bin reference energies. The corrected version checks all exported sums and boundaries against the requested grids. For G5, test whether aligning by ηφ still lowers the median error compared with interpolation at equal ητ, scaling both phase and time by η in both methods. Check both models. The 48 joint systems represent 24 dimensionless shapes at two masses, so they are paired deterministic tests, never independent random draws.

## Fractional-orbit follow-up

When integrating in time inside phase bins, predict that quarter and eighth orbits will successively lower midpoint error beyond the half-orbit result at 16, 24 and 32 flux calls per orbit. At 24 calls also test thirds and sixths. Compare two-node Gauss as a roundoff-sensitive diagnostic. Per-case timings include grid construction and integration, one warmup and nine timed calls, with order alternated. Timings vary across runs, so the hash of the subdivision CSV will also change.
