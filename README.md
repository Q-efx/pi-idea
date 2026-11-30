# π as 100%: playing with a 20-year-old idea

The starting point is the conversation in `Energieerhaltung Erklärt.pdf`:

- In any 1 m³ cube the energy is always "100%"; only its forms change.
- If you pump the cube empty, something refills it.
- The universe tries to equalise its cubes.
- 100% is represented by π: a circle has no start or end, while time keeps running.
- A half-remembered teenage formula built from P = U·I, E = mc² and 2πr gave something with **newtons and seconds**.

All numbers below come from the scripts in `experiments/`, run with `.venv/bin/python experiments/run_all.py`. The full output is in `results.txt`.

## Research round 1 (five parallel tracks)

A deeper program followed these first experiments; see `research/`.
- The synthesis is in **`research/RESULTS.md`**.
- Per-track results are in `research/results/K1…K5_results.md`.
- The kickoff briefs are in `research/kickoff/`, and the shared notes in `research/SCRATCHPAD.md`.

**Headline:** π is not an amount of energy. In the simplest (two-level) case it is the half-turn of a phase difference that makes a state 100% different. That case sets a proven, measured speed limit for every system: energy spread × time ≥ h/4 = πħ/2.

## Verdict

The idea is not new physics, and there is no hidden law in "energy = π". The intuitions behind it are good, though, and each of them has an exact counterpart in physics:

| Your intuition | What physics calls it | Where it is tested |
|---|---|---|
| "The cube is always 100%" | **Local conservation**: the change inside equals what crosses the walls | E3a (ledger exact to 6·10⁻¹⁵) |
| "Forms change, the total stays" | The state is a point on a **unit circle** (cos²θ + sin²θ = 1) | E2 |
| "A circle with no start or end, time runs on" | **Phase**: θ = ωt grows forever but wraps around the circle. Energy *is* a rotation speed, E = ħω | E2, E4 |
| "π, not 2π, is the full cycle" | The **energy split repeats every half-turn π**, which is why a lamp on 50 Hz mains flickers at 100 Hz | E2 |
| "Energy × time on a circle" | **Phase-space area** E·T, with unit N·m·s; quantum physics counts it in steps of h | E2, E5 |
| "Pump it empty, something refills it" | Atmospheric work, thermal radiation, dark energy, **zero-point energy** (Casimir) | E3b |
| "It equalises, maybe to 98%" | **Second law** and Boltzmann statistics, with fluctuations of about 1/√n | E3c |
| Rotating rings (*Contact*) | A ring of circulating energy gets the electron's spin **or** its magnetic moment right, never both: the factor 2 that needed Dirac's equation | E5a |

## The idea written as formulas

1. **Ledger (what "100% per cube" really means):**
   d/dt E_cube = −∮ S·dA over the cube's walls. What is inside plus what has crossed the walls is always 100%; the contents alone are not.
2. **Energy circle:** with aᵢ = √(Eᵢ / E_total), the sum Σ aᵢ² = 1. The state lives on a unit circle (two forms) or a unit sphere (more forms). For two forms, a₁ = cos θ and a₂ = sin θ, with θ = ωt growing without end.
3. **Quantum version:** ψ = Σ cₙ φₙ e^(−iEₙt/ħ), with Σ|cₙ|² = 1 at every instant. Each energy is a pointer turning at speed Eₙ/ħ, and one full turn takes T = h/E.

## Where π appears naturally (not by choice)

- **The energy split has period π.** E_C/E = cos²θ repeats every half-turn. Current and voltage need 2π; energy needs only π (E2: 50 Hz becomes 100 Hz).
- **The empty state fills an area of π.** A harmonic oscillator's ground state, E₀ = ħω/2, traces a phase-space circle of area exactly πħ. Even "empty" encloses π.
- **Spin ½.** Turning an electron or neutron by one full circle (2π) shifts its quantum phase by π (a factor −1). This was measured with neutrons in 1975. In the ring model, "half a phase turn (π) per full trip (2πr)" gives an angular momentum of exactly ħ/2.

## The forgotten formula (E1)

It cannot be recovered with certainty. Every remembered unit can be reached by 6–9 different simple formulas built from the ingredients, so the units alone prove nothing. The most natural chain is

  P = U·I = E/t, with E = mc² and one circle as the distance, P = F·v
  ⇒ **F = U·I·T / (2πr) = mc² / (2πr)**

This is a force in newtons, with the seconds hidden in T. The other readings of the remembered units are:

| Unit | Meaning |
|---|---|
| N·m/s | Watt: the formula went in a circle back to P = U·I |
| N·m·s | **Action / angular momentum, the unit of Planck's constant** |
| N/(m·s) | W/m², the unit of sunlight per square metre (E5c gets the Sun's 5772 K from it) |

The literal substitution "E → π, t → 2πr" breaks units. It becomes consistent once the two constants physicists deliberately set to 1 are restored:

- **t = 2πr / c** turns time into length.
- **E·t = phase·ħ** turns energy into an angle.

That consistent version is the ring model in E5.

## Experiments

### E2: The energy circle (LC circuit at 50 Hz)
![energy circle](figures/e2_energy_circle.png)

- The two energy shares sum to 1 within 2·10⁻¹⁶.
- The split repeats at 100 Hz, not 50 Hz.
- The phase-space area equals E·T within 0.02%.
- A naive simulation (Euler) creates **81% extra energy from nothing in 3 turns**. Conservation has to be built into the maths, which is a lesson in itself.

### E3: The 1 m³ cube
![cube ledger](figures/e3_cube_ledger.png)

Fuel burns inside the cube and the heat flows out. The contents fall to 12.5%, while contents plus exported energy stay at 100.0000000000%.

**Pump it empty: what refills 1 m³?**

| What is left | Energy |
|---|---|
| Air at 20 °C | 253 kJ |
| Open an evacuated cube: the atmosphere does work on the inflowing air, which reaches **137 °C** | 72.4 kJ |
| Hard vacuum with walls at 20 °C: thermal light refills it in about 3 ns | 5.6 µJ |
| Deep space (microwave background) | 4·10⁻¹⁴ J |
| **Dark energy** | 5.3·10⁻¹⁰ J, the same in every m³ at every time |
| At absolute zero: zero-point energy, visible only through differences | Casimir pull of 1.3 mPa at 1 µm, 1.3 atm at 10 nm |

Dark energy is the one thing that literally behaves like "every cube always has the same energy". Precisely because of it, the *total* energy of the expanding universe is **not** conserved: more cubes appear, each with the same density.

![equalise](figures/e3_equalise.png)

- Cubes equalise their *average*, but individual particles follow Boltzmann statistics rather than equal shares.
- A cube's energy wobbles by about 1/√n.
- **"98%" (a 2% wobble) means a cube of only about 2,500 particles.** One m³ of air (2.5·10²⁵ molecules) is exact to about 2·10⁻¹³.

### E4: The quantum circle
![quantum](figures/e4_quantum_circle.png)

- The total probability stays at 1.000000000.
- The probability inside the "cube" swings between 1.5% and 78%, exactly balanced by the flow across its edge.
- Adding +1000 to *every* energy changes nothing measurable (a change of 10⁻¹³). Only energy **differences** are observable, which is also why vacuum energy shows up only as the Casimir *difference*.

### E5: Putting it together consistently, compared with measurement
![ring](figures/e5_ring_vs_measured.png)

The ring model carries energy m_e·c² around a ring at light speed, with charge e. P = U·I comes back literally.

| | Full phase turn per trip | π per trip (your π) |
|---|---|---|
| Radius | 3.86·10⁻¹³ m | 1.93·10⁻¹³ m |
| U, I, P = U·I | 511 kV, 19.8 A, 10.1 MW | 511 kV, 39.6 A, 20.2 MW |
| Force holding it on the circle | **0.212 N** | 0.424 N |
| Angular momentum (N·m·s) | ħ (measured: ħ/2) ✗ | **ħ/2** ✓ |
| Magnetic moment I·πr² | **μ_B** (measured: 1.00116 μ_B) ✓ | μ_B/2 ✗ |

- A classical ring always has g = 1, but nature has g = 2.0023. That factor 2 is exactly where classical pictures fail and Dirac's equation (1928) is needed.
- The leftover 0.116% is quantum electrodynamics, whose first term is α/(2π) = 0.0011614 (measured: 0.0011597).
- Curiosity only: a Kerr–Newman ring singularity with the electron's mass, charge and spin has radius ħ/(2mc), the same as the π ring, and g = 2 (Carter 1968). It is a naked singularity, not an accepted electron model.

Textbook "closed circle" conditions hit measured values:

- Bohr's 2πr = nλ gives hydrogen's ionisation energy as **13.5983 eV** (measured: 13.5984 eV) and its red line as 656.47 nm (measured: 656.46 nm).
- σ = 2π⁵k⁴/(15h³c²) together with the measured 1361 W/m² gives the Sun's surface temperature as **5772 K** (IAU: 5772 K).

### E6: Numerology calibrator

- A few thousand formulas built from π and small integers match a *random* number to 0.01% in 5.6% of cases.
- They do "find" m_p/m_e ≈ 6π⁵ and 1/α ≈ 4π³ + π² + π. However, the search was chosen *knowing* those answers, and that is exactly the trap.

## Traps to keep in mind

- **π has no unit.** It cannot replace a joule or a second; only ratios (E/E_total, t/T) can become numbers.
- **Matching units proves nothing.** Every unit can be reached by several formulas.
- **"100%" needs "of what?"** The contents of a cube are not conserved; the ledger is.
- **Global energy is subtle in an expanding universe.** Dark energy breaks the "total stays constant" rule.
- **A match to a known constant means little** unless the formula predicted it *before* you looked.

## Run

```bash
.venv/bin/python experiments/run_all.py   # all experiments, ~20 s
.venv/bin/python experiments/e5_ring.py    # or any single one
```

Requirements are in `requirements.txt` (numpy, scipy, sympy, matplotlib).
