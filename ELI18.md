# π as 100%, for an 18-year-old

## The idea

The original idea, about 20 years old, makes five claims:

1. The energy in any 1 m³ cube is always 100%; only its forms change.
2. Pump the cube empty and something refills it.
3. The universe equalises its cubes, perhaps to 98% rather than exactly 100%.
4. π stands for 100%, for energy and for endless time at once, because a circle has no start or end while time keeps running.
5. A half-remembered teenage formula built from P = U·I, E = mc² and 2πr gave something in newtons and seconds, which recalled the rotating rings in *Contact*.

A later addition was the "tick": 2π is one full circle, one tick lasts 60 s, and 2π = mc².

## How it was tested

All tests are Python simulations in [experiments/](experiments/) (numpy, scipy, sympy, qutip, numba). Six baseline experiments (E1 to E6, see [README.md](README.md)) cover an LC circuit at 50 Hz, an energy ledger for a 1 m³ cube, a quantum particle in a box, a charged light-speed ring and a numerology calibrator. Eight research tracks (K1 to K8) followed, each run as a Claude session with two to four subagents and a senior reviewer told to attack the draft. The rules are in [research/00_PROGRAM.md](research/00_PROGRAM.md):

- Check dimensions everywhere. π is a pure number, so only ratios such as E/E_total or t/T can become π.
- Write predictions into the shared scratchpad before comparing with measured values.
- Label every claim ESTABLISHED, VERIFIED, NEW-OBSERVATION, SPECULATIVE or REFUTED.
- No numerology. E6 sets the baseline: a few thousand formulas built from π and small integers match a random number to 0.01% in 5.6% of cases.

Integrators had to conserve energy by construction. A naive Euler step created 81% extra energy in three turns of the LC circuit.

## Findings

The literal claim "π = 100% of the energy" is refuted and there is no new law here. Most of the intuitions map onto established physics once π is read as a phase angle instead of an amount of energy.

The closest match to "π = 100%" is the quantum speed limit. A 50/50 superposition of two energy levels becomes orthogonal (100% different) when the relative phase reaches π, and any system needs ΔE·t ≥ πħ/2 = h/4 to do the same (Mandelstam-Tamm 1945, Margolus-Levitin 1998). There were no violations in 13,000 sampled states, and K8 found the bound still holds under time-dependent driving and baths with memory. A partial change x sits at Bloch angle θ with x = sin²(θ/2), so the percent scale on the circle is not linear. The π comes from ħ = h/2π, so the law itself can be written without it. The LC circuit is an exact classical twin: its energy split cos²θ repeats every π, which is why 50 Hz mains gives 100 Hz flicker.

In consistent units the tick becomes mc² × T = h, Planck's relation. An electron ticks every 8.1·10⁻²¹ s, and a 60 s tick belongs to an energy of 1.1·10⁻³⁵ J. Only energy differences tick observably; a caesium clock counts 9,192,631,770 of them per second. For a 50/50 two-level state, half a tick (π) is the 100% change and a full tick (2π) brings it back.

The cube holds 100% only as a ledger, dE/dt = −∮S·dA. The books close to 6·10⁻¹⁵ in E3, 10⁻¹⁴ in a 2D field simulation and 10⁻¹³ with a moving wall (K8). An expanding universe has no conserved global total, because dark energy keeps a constant density while the volume grows.

The cube can't be emptied, and the vacuum doesn't pull (K7). Air rushing in is pushed by the outside pressure, which can hold up at most 10.35 m of water at sea level and less on a mountain, as Périer measured in 1648. The inrush reaches 137 °C from 72.4 kJ of atmospheric work. Take the air out as well and thermal radiation from the walls refills the cube in about 3 ns. Below that sit the microwave background, dark energy (5.3·10⁻¹⁰ J in every m³) and zero-point energy, which only shows up as differences such as the Casimir force. On Earth about 6·10⁻⁵ J/m³ always passes through, mostly dark matter if it is made of weakly interacting particles. Inside an ideal conducting cube the zero-point energy sits below the free-space value at every point K8 computed.

Equalisation holds on average, with fluctuations of about 1/√n. A 2% wobble needs a cube of only about 2,500 particles, while 1 m³ of air is steady to 2·10⁻¹³. The Fermi-Pasta-Ulam-Tsingou (FPUT) chain returns 98.1% of its energy after 153 swings in the 1955 set-up, but anywhere from 92.9% to 99.0% under other settings, so 98% is not universal. An equalised snapshot scores only e^(γ−1) ≈ 0.655 on the e^S/N equality measure (time averages reach 1), and chaotic quantum chains show the same factor (K6).

The π ring carries m_e·c² at light speed with a phase of π per trip. That gives radius ħ/(2mc) and spin ħ/2, though the spin follows from the set-up by arithmetic (L = E·r/c), and the magnetic moment is only μ_B/2 (g = 1). A full turn per trip fixes the moment and breaks the spin. Nature has g = 2.0023. The 2 needs Dirac's equation, and the remaining anomaly (g−2)/2 = 0.0011597 is mostly QED's first term, α/2π = 0.0011614. As a particle model the ring is refuted (K5), and adding a π twist to a spinor ring does not produce g = 2 either (K8).

The π's that do appear are not one phenomenon. The zero-point ½ħω (a phase of π per swing), spin ½ (a 2π rotation gives −1) and the Berry phase share arithmetic but not a mechanism, so "all one π" is refuted (K3).

The teenage formula can't be recovered from its units, because each remembered unit can be reached by six to nine simple formulas. The most natural chain gives F = mc²/(2πr).

## Further reading

- [README.md](README.md): the baseline experiments E1 to E6 with figures
- [research/RESULTS.md](research/RESULTS.md): synthesis of K1 to K5 and the full claims ledger
- [research/results/](research/results/): one results file per track, K1 to K8
