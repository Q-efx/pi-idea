# Kickoff K4: π as a 100% change. Is there a law "energy × time ≥ π·something"?

Read `research/00_PROGRAM.md` first; its rules apply here.

**You own:** `experiments/k4/`, `figures/k4/`, `research/results/K4_results.md`.

## Why this track

The user wanted π to represent **"100%", energy and time** together. There is a candidate for a *real* law with exactly that shape:

- **The Bloch sphere.** A qubit state and a completely different (orthogonal, "100% changed") state sit at antipodal points, separated by an **angle π**. The probability of finding the old state after a rotation by angle θ is cos²(θ/2), which reaches 0% at θ = π.
- **Quantum speed limits.**
  - Mandelstam–Tamm (1945): the time to reach an orthogonal state is t⊥ ≥ π·ħ / (2·ΔE), where ΔE is the energy spread.
  - Margolus–Levitin (1998): t⊥ ≥ π·ħ / (2·⟨E − E₀⟩), where ⟨E − E₀⟩ is the mean energy above the ground state.

  Verify the exact forms and years; they are standard results, but check them.

So a 100% change requires **energy × time ≥ π·ħ/2**. This track checks how literally this is the user's idea, what it implies for a 1 m³ cube, and how it connects to the classical energy circle (E2) and the π ring (E5).

**Central question:** Is there a genuine, measurable law where π links energy, time and "100% change"? What does it say about the user's cube and ring?

## Hypotheses to test

**H1: The speed limits hold, and equal-weight two-level superpositions saturate them.**
- Numerically evolve random states under random Hamiltonians (dimension 2–64). Measure the first time to orthogonality, or to minimal fidelity if orthogonality is never reached, and compare with both bounds.
- Show the scatter plot against the "π line".
- Identify which states saturate the bounds, and prove it analytically in the two-level case.

**H2: The classical energy circle is the same cos² law.**
- In E2's LC circuit, 100% of the energy moves from capacitor to coil in a quarter period and back by a half (phase π).
- In a two-level quantum system, the probability to remain is cos²(ΔE·t/2ħ), which hits 0% when the phase difference reaches π.
- Make the mapping precise: what plays ΔE, and what plays ħ.
- Is there a classical "speed limit" for a complete change, for example for orthogonality of classical signals (time–bandwidth: how long until a signal is orthogonal to its earlier self, given its spectral width)? Test with real waveforms.

**H3: The percent ↔ angle dictionary.**
- Generalise "100% change" to "x% change". Fidelity-based speed limits (Bhattacharyya angle) give a minimum time for any target overlap.
- Build the user's dictionary precisely: x% change ↔ angle on the circle (Bloch angle θ = 2·arccos√(1 − x)) ↔ minimum energy × time.
- Test it numerically.
- Is this the honest, precise version of "π represents 100%"? Argue for or against.

**H4: The cube's ultimate limits.**
- For a 1 m³ cube of (a) air, (b) water, (c) 1 kg of anything, compute the maximum number of 100% changes per second, 2E/(πħ). Lloyd's "ultimate laptop" (2000) gives about 5×10⁵⁰ per second for 1 kg; verify.
- Compute the Bekenstein bound on the information a cube can hold (it contains a 2π), and the Bremermann limit.
- Explain what these mean in plain words, and which energy E is the right one (rest energy versus energy above the ground state). This subtlety matters; be careful.

**H5: Mixed and open systems.**
- With qutip, test the bounds for mixed states and for a damped system: does the "100% change" still have a π price?
- Report which generalised bounds you used and whether they held.

**H6: The cross-link to the π ring.**
- E5's π ring has phase π per trip, so E·T_trip = πħ, which gives T_trip = πħ/E.
- The Margolus–Levitin minimum time is πħ/(2E).
- Is the π-ring trip time exactly twice the ML limit, meaning the ring changes "as fast as physics allows" up to a factor 2? Work out what *orthogonal* means for the ring, if anything, and post the result to `@K5`.

## Suggested subagent split (2–4)

| Subagent | Scope |
|---|---|
| SA1 | speed-limit numerics, pure, mixed and open (H1, H5) |
| SA2 | classical analogue and the percent ↔ angle dictionary (H2, H3) |
| SA3 | cube limits and the ring cross-link (H4, H6) |

Then a Fable reviewer, because this track is the most likely to produce a headline claim, so it needs the hardest scrutiny.

## Deliverables

- `research/results/K4_results.md`, following the template.
- A "π line" figure: measured orthogonalisation times against the bounds.
- The percent ↔ angle ↔ energy × time dictionary as a table.
- A plain-language answer to: **"Is 'π = 100%' a real law of physics in some precise sense?"**

## Pitfalls

- ΔE (spread) and ⟨E − E₀⟩ (mean above ground) are different. Rest energy mc² is not "available" energy for these bounds unless justified.
- An orthogonal state may never be reached. Handle that case.
- The Bloch angle π corresponds to the Hilbert-space (Fubini–Study) angle π/2. Be explicit about which "π" you mean.
