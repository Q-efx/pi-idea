# Kickoff K3: π as a phase. When does going once around give exactly π?

Read `research/00_PROGRAM.md` first; its rules apply here.

**You own:** `experiments/k3/`, `figures/k3/`, `research/results/K3_results.md`.

## Why this track

The user picked π (not 2π) to stand for "100%, energy and endless time" on a circle. Two places where *exactly π* appears when something goes once around have already turned up (E4/E5):

1. The ground state of an oscillator encloses a phase-space area πħ. The "empty" state is not empty.
2. Spin ½: turning an electron by a full circle (2π) shifts its quantum phase by π (a factor −1). This was measured in neutron interferometry in the 1970s; give the exact references only if verified.

Physics has a precise machinery for "the phase picked up when going around": Maslov indices in semiclassical quantisation, the Berry (geometric) phase, and the Aharonov–Bohm phase. This track checks whether the user's π is the *same* π in these places, and what it does physically.

**Central question:** When a system goes once around a closed loop, when does it pick up exactly π, and what physical consequence follows (zero-point energy, sign flips, interference)? Are these one phenomenon or several that only look alike?

## Hypotheses to test

**H1: The Maslov π creates the zero-point energy.**
- Semiclassical EBK quantisation reads ∮p dq = 2πħ(n + μ/4).
  - Each smooth turning point contributes a phase π/2.
  - Each hard wall contributes π.
- So a smooth oscillator has total phase **π per cycle**, which gives E = (n + ½)ħω. The vacuum energy ½ħω would then be the energetic price of a phase π.
- Test against exact numerical eigenvalues (finite differences or shooting) for:
  - the harmonic oscillator (EBK exact)
  - the quartic and Morse potentials
  - the particle in a box (two walls, μ = 4, giving n + 1, exact)
  - the half-oscillator (one wall plus one smooth turning point, μ = 3, giving n + ¾)
- Show that the offsets match the turning-point phases, and quantify the EBK errors.

**H2: Spin ½ and the 4π return.**
- Simulate spin-½ precession and an interferometer in which one arm's spin is rotated by an angle φ.
- Show that the interference flips sign at φ = 2π and returns at 4π.
- Compare with spin 1 (no flip at 2π).
- Derive the general rule: the phase per full turn is 2π·s for spin s, so it equals π exactly for half-integer s.

**H3: The Berry phase.**
- Transport a spin-½ adiabatically around a loop of field directions.
- Verify numerically that the Berry phase equals −½ × the solid angle. A great-circle loop (solid angle 2π) gives exactly **π**.
- Also show Aharonov–Bohm: a phase of π for half a flux quantum.
- Also show the sign flip of an electronic wavefunction around a conical intersection, using a 2×2 model Hamiltonian.

**H4: Same π or look-alikes?** There are three candidates:
- the π period of the energy split in E2
- the Maslov π in H1
- the spin/Berry π in H2 and H3

Analyse whether these share a mechanism. For example, a two-level system rotating on the Bloch sphere: a Bloch angle θ maps to an amplitude angle θ/2, which is the double cover. The energy split goes as cos². The Maslov phase and Berry phase are both geometric phases in some sense.

Give the honest map: which ones are one phenomenon, which are only analogous, and which are coincidence.

**H5: The cube's vacuum.** Every electromagnetic mode of K2's 1 m³ cube is an oscillator with zero-point energy ½ħω. If H1 holds, that energy is "one Maslov π per mode". State it precisely, and post to `@K2`.

## Suggested subagent split (2–4)

| Subagent | Scope |
|---|---|
| SA1 | EBK and Maslov numerics (H1, H5) |
| SA2 | spin, interferometry, Berry and Aharonov–Bohm (H2, H3); qutip is available |
| SA3 | the conceptual map of the π's (H4); analytic; a Fable reviewer is valuable here |

## Deliverables

- `research/results/K3_results.md`, following the template.
- A figure showing EBK offsets against turning-point type, and one showing the 4π interference.
- A plain-language answer to: **"Is the user's π the phase of going once around, and does it really make the vacuum non-empty?"**

## Pitfalls

- "Phase" means different things (dynamical, geometric, Maslov). Name which one each time.
- Global phases are unobservable. Only relative phases in interference count. Make every claimed phase measurable in your setup.
- Do not over-unify. "Same π" must be shown, not asserted.
