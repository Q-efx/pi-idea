# Kickoff K1: Return or equalise? The energy circle in many dimensions

Read `research/00_PROGRAM.md` first; its rules apply here.

**You own:** `experiments/k1/`, `figures/k1/`, `research/results/K1_results.md`.

## Why this track

The user's idea has two pictures that pull in opposite directions:

- **"π: a circle with no start and no end."** The energy distribution keeps cycling and comes back.
- **"The universe equalises its cubes."** The energy spreads out and stays spread, maybe at "98%".

E2 showed that with two forms of energy the state is a point on a unit circle that keeps going round. With N forms, the shares aᵢ = √(Eᵢ/E) satisfy Σaᵢ² = 1, so the state is a point on the unit sphere S^(N−1). The question is what that point *does* over time, and what decides between "return" and "equalise".

**Central question:** When energy is shared among many forms, when does it circle back, and when does it equalise? Where, if anywhere, does π set the rhythm?

## Hypotheses to test

**H1: The π-rhythm of the energy split.** For a 1D oscillator with a *symmetric* potential V(x) = V(−x), the kinetic/potential split repeats every half period (π in phase). For asymmetric potentials it repeats only every full period.
- Test the harmonic oscillator, pendulum (small and large amplitude), quartic, Morse and Toda potentials.
- Measure the period of the split against the period of the motion.
- Explain the result: is it symmetry, or "energy ∝ amplitude²"?

**H2: Linear systems return but never equalise.** For N linearly coupled oscillators, the share vector moves quasi-periodically on S^(N−1).
- It comes arbitrarily close to its start again (Poincaré), but never equalises.
- Its time-averaged shares are fixed by the initial normal-mode content, not equal.
- Test N = 2, 3, 8 and 32.
- Visualise N = 3 as a path on the sphere.

**H3: Nonlinearity decides (FPUT).** Use the Fermi–Pasta–Ulam–Tsingou chain (α and/or β version, N ≈ 16–64) with energy put into the lowest mode.
- At low energy you should see **recurrence**, meaning return. Reproduce the historic recurrence.
- Above a threshold energy density you should see **equipartition**, meaning equalise, with a Boltzmann-like spread.
- Measure "how equalised" with a spectral entropy or an effective number of modes, normalised to 0…1, which gives the user a "%" measure.
- Map that value against energy density and N.
- Ask whether equalisation ever stops at a fixed value such as 98%, or always heads to 100% with fluctuations.

**H4: Fixed shares from the virial theorem.**
- For a potential U ∝ rⁿ, the theorem predicts 2⟨K⟩ = n⟨U⟩, so the shares are fixed rationals: harmonic 50/50; Kepler/Coulomb K = −E, U = 2E.
- Verify by simulation.
- Is any natural share π-related? Predict "no, only rationals from n". Report honestly.

**H5: Gravity does not equalise.**
- Simulate a small self-gravitating N-body system (2D or 3D, softened, N about 50–200, symplectic integrator).
- Show the negative heat capacity: it heats up as it loses energy, and clumps form instead of spreading out.
- This is the cosmological "complication" behind the claim that the universe does not simply equalise.

**H6: Recurrence times.**
- Estimate the Poincaré recurrence time for (a) a 3-mode system, (b) the FPUT chain and (c) 1 m³ of air, to order of magnitude (with a reference for the method).
- Compare with the age of the universe.
- Interpret: returning in principle versus equalising in practice. This is the honest reconciliation of the circle with the arrow of time.

## Suggested subagent split (2–4)

| Subagent | Scope |
|---|---|
| SA1 | single nonlinear oscillators (H1, H4) |
| SA2 | coupled linear systems and FPUT (H2, H3); the heaviest numerics; keep N moderate |
| SA3 | gravity N-body and recurrence estimates (H5, H6) |

At the end, optionally ask a Fable reviewer to attack your claims.

## Deliverables

- `research/results/K1_results.md`, following the template.
- A figure that the user will love: the share-vector path on a sphere, return (linear) next to equalise (FPUT, high energy).
- A plain-language answer to: **"Is the universe a circle or an arrow, and where does the 98% come from?"**

## Pitfalls

- Integrator artefacts can fake equalisation or energy drift (see E2's Euler). Use symplectic integrators and report the energy error.
- "Equipartition" is a statement about time averages and ensembles; be precise.
- FPUT literature is large. Cite only what you verify.
