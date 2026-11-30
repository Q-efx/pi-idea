# Kickoff K5: The π ring. Rings of circulating energy (the *Contact* rings)

Read `research/00_PROGRAM.md` first; its rules apply here.

**You own:** `experiments/k5/`, `figures/k5/`, `research/results/K5_results.md`.

## Why this track

The user's teenage calculation reminded them of the rotating rings in *Contact*. In E5 (`experiments/e5_ring.py`) we built a ring of circulating energy: energy E = m_e·c² going round at speed c, carrying charge e. P = U·I appears literally: U = E/e, I = e/T.

| Reading | Radius | Spin L | Magnetic moment μ |
|---|---|---|---|
| **π per trip** (half a phase turn per full trip; the user's π) | ħ/(2mc) | **ħ/2**, the electron's true spin | μ_B/2, half too small |
| **2π per trip** | ħ/(mc) | ħ, too big | μ_B, right |

In both readings the classical ring has g = 1, while nature has g = 2.00232. The factor 2 historically needed Dirac's equation.

Curiosities to check:
- The radius ħ/(2mc) is also the textbook amplitude scale of the Dirac electron's **Zitterbewegung**, which trembles at angular frequency 2mc²/ħ.
- A **Kerr–Newman** solution with the electron's mass, charge and spin has a ring singularity of radius a = J/(Mc) = ħ/(2mc) and g = 2 (attributed to Carter, 1968).

Verify all of these; do not assume them.

**Central question:** Can a ring of circulating energy with the π condition reproduce *both* spin ħ/2 and magnetic moment ≈ μ_B? What does the Dirac equation itself say about this circulation? Is the π ring a meaningful picture or a coincidence of scales?

## Hypotheses to test

**H1: Zitterbewegung is the π ring.**
- Numerically solve the free 1D Dirac equation (split-step Fourier, natural units, then convert) for a wave packet that mixes positive- and negative-energy components.
- Measure the trembling frequency and amplitude of ⟨x⟩(t), and compare with 2mc²/ħ and ħ/(2mc).
- If feasible, do 2D (or the 3D spin structure): is the trembling *circular* in the plane perpendicular to the spin, as zitterbewegung models of the electron claim?
- Report exactly what the simulation shows, including how the amplitude depends on the packet width (it does).

**H2: The g-factor of rings.**
- For a rotating charged ring, g = (charge/mass ratio of the current) × geometry, which gives 1 classically.
- Systematically explore what breaks g = 1:
  - charge on the rim but mass-energy partly in the fields
  - relativistic rotation
  - charge and energy circulating at different radii or speeds
- Can any *self-consistent* configuration give g = 2 with L = ħ/2?
- Kerr–Newman: verify μ = Q·a, J = M·a·c, a = J/(Mc), hence g = 2. Compute a for electron parameters and compare with ħ/(2mc).
- Note honestly that it is a naked singularity for the electron, not an accepted electron model.

**H3: Hestenes-type zitterbewegung models** (literature: D. Hestenes, "The zitterbewegung interpretation of quantum mechanics", ~1990; verify).
- Reconstruct what such models assume (light-speed helical motion, radius ħ/(2mc), frequency 2mc²/ħ) and calculate L and μ yourself.
- Do they get g = 2? Why or why not? Note especially that 2mc²/ħ is *twice* the de Broglie frequency. How does that factor enter the current I = e·f?

**H4: The constraint map.**
- Treat the ring parameters as unknowns: radius, phase per trip, circulation speed v ≤ c, fraction of energy that circulates, and whether charge co-moves with the energy.
- Impose L = ħ/2 and μ = 1.00116·μ_B. Find the solution set, if any, and plot it.
- State what physical assumption each solution requires. A clean "impossible classically because …" is a valid, valuable result.

**H5: Other particles.**
- Apply the π ring to the muon, tau, proton and neutron. The neutron is neutral but has μ ≠ 0, and the proton has g ≈ 5.586. Where it fails is informative: composite structure.
- Compare predicted and measured magnetic moments, with values from CODATA via `scipy.constants`.
- Predict first, then compare.

## Suggested subagent split (2–4)

| Subagent | Scope |
|---|---|
| SA1 | Dirac Zitterbewegung simulation (H1); keep grids modest, 1D first |
| SA2 | ring, Kerr–Newman and Hestenes analysis (H2, H3), with sympy |
| SA3 | constraint map and other particles (H4, H5) |

Optionally ask a Fable reviewer to attack H1–H3. Read `@K5` messages from K4 (the speed-limit cross-link) and K3 (spin and phase).

## Deliverables

- `research/results/K5_results.md`, following the template.
- A Zitterbewegung figure with the measured amplitude and frequency against the π-ring values.
- A constraint-map figure.
- A plain-language answer to: **"Is the electron a tiny Contact ring, and what does π have to do with it?"**

## Pitfalls

- Zitterbewegung amplitude depends on the wave-packet composition. Do not claim a universal radius without showing the dependence.
- Keep "model gets X right" separate from "model is physically correct". The classical ring is not the electron.
- Watch the units: Gaussian versus SI forms of Kerr–Newman.
