# Kickoff K2: The cube and the vacuum. What fills 1 m³, and where does π enter?

Read `research/00_PROGRAM.md` first; its rules apply here.

**You own:** `experiments/k2/`, `figures/k2/`, `research/results/K2_results.md`.

## Why this track

The user's core image is a **1 m × 1 m × 1 m cube** that is "always 100%", even when pumped empty, because something refills it.

E3 built a ledger and a "vacuum ladder" with rough numbers. This track goes into the physics of the cube itself:
- its electromagnetic modes
- its thermal light
- its zero-point energy
- its energy accounting with fields
- what happens to the cube in an expanding universe

The 1 m³ box is exactly the setting physicists use to derive blackbody radiation and the Casimir effect, so the user's cube is the right object.

**Central question:** What fills the cube when everything is pumped out? Which parts of the "100%" are local and conserved, and which are not? Where does π actually enter: geometry, counting, or something deeper?

## Hypotheses to test

**H1: π comes from counting modes in the cube.**
- Enumerate the standing electromagnetic modes of a perfectly conducting 1 m³ cube exactly: integer triples, the polarisation rules for TE and TM, and the zero-index rules.
- Compare the count with Weyl's law, N(ω) ≈ V·ω³/(3π²c³), plus surface and edge corrections. Find the literature form; mark it "to verify" if you are unsure.
- Show where π enters: the volume of an octant of a sphere in the integer lattice.

**H2: Thermal light in the cube.**
- Fill the exact modes with Bose–Einstein occupation and compute U(T) for the cube.
- Compare with a·T⁴·V (Stefan–Boltzmann, whose constant contains π⁵ via ζ(4) = π⁴/90).
- Find the temperature below which the finite 1 m cube deviates by more than 1% from T⁴. The cube's lowest mode then freezes out, and the cube "remembers" it is a cube.
- Also give the cube's photon number and heat capacity at 20 °C and at 2.725 K.

**H3: Zero-point energy and Casimir.**
- The sum ½ħω over the cube's modes diverges. With a smooth cutoff, split it into volume, surface and edge terms plus a finite remainder.
- (a) Reproduce the parallel-plate result E/A = −π²ħc/(720·d³) numerically from mode sums with an exponential cutoff, and show the finite part does not depend on the cutoff.
- (b) Attempt the interior Casimir energy of a perfectly conducting cube.
  - Some literature reports a *positive* (repulsive) value of order 0.09·ħc/L. Verify or refute it, and state your confidence and method.
  - This is a genuinely hard numerical problem. A clear partial result with honest error bars is worth more than an overclaim.

**H4: The ledger with fields.**
- Run an FDTD (Yee) simulation (2D or 3D, modest grid) of an electromagnetic pulse crossing a region standing in for the cube.
- Verify the local law ∂u/∂t + ∇·S = −J·E as a numerical ledger, the field version of E3.
- Add a lossy material (conductivity σ) inside the cube, so that electromagnetic energy turns into heat (−J·E). This is "forms change, total ledger stays".

**H5: The cube in an expanding universe.**
- Integrate the Friedmann equations (flat ΛCDM, current Planck-like parameters) and track the energy inside a *comoving* 1 m³ cube for radiation (falls ∝ 1/a), matter (constant) and Λ (grows ∝ a³).
- Show that the local fluid equation d(ρc²V) = −p·dV holds for each component, so the "missing" or "extra" energy is pressure work.
- Explain why global energy is not conserved in general relativity while the local ledger ∇_μT^{μν} = 0 still is. This is the precise version of the user's "100% per cube".

**H6 (stretch): the deepest "empty".** Combine H2, H3 and H5 into the definitive version of E3's vacuum ladder for 1 m³: what is truly irremovable, what is only a reference choice, and what is measurable as a difference.

## Suggested subagent split (2–4)

| Subagent | Scope |
|---|---|
| SA1 | mode counting, Weyl law, thermal light and finite size (H1, H2) |
| SA2 | Casimir mode sums (H3); the hardest numerics; plates first, cube second |
| SA3 | FDTD ledger (H4) |
| SA4 | cosmology (H5) |

Optionally ask a Fable reviewer to check the Casimir work.

## Deliverables

- `research/results/K2_results.md`, following the template.
- An "anatomy of an empty cube" figure or table.
- A plain-language answer to: **"Can the cube ever be empty, and is it really always 100%?"**

## Pitfalls

- Zero-point energy *differences* are physical; absolute zero-point energies depend on the cutoff. Never quote a divergent number as physical.
- Mind the sign conventions for the Casimir energy and the pressure.
- Λ: say "if dark energy is a cosmological constant".
