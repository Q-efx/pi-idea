# Kickoff K7: Does emptiness pull? Gravity, magnetism and the vacuum, plus the ring's g from dynamics

**Created:** 2026-11-30, at the user's request, after K6 ("ticks") finished.

**Read first, in this order:**
1. `research/00_PROGRAM.md`: the rules. They are binding, except for the few points changed in §6 below.
2. `research/RESULTS.md`: the round-1 synthesis.
3. `research/results/K6_results.md`: the latest round (ticks; FPUT; quantum equalisation).
4. `research/results/K2_results.md` (the cube and the vacuum: what refills it, Casimir) and `research/results/K5_results.md` (the π ring, g-factor, Dirac packets). Skim `K1_results.md` H5 (gravity clumps) and `K3_results.md` (zero-point π).
5. `/README.md` E3 (the cube ledger and the "pump it empty" ladder).
6. The tail of `research/SCRATCHPAD.md` (the K6 finish entry, any `[USER]` or `@K7` entries).

**You own:**
- `experiments/k7/`
- `figures/k7/`
- `research/results/K7_results.md`
- appends to `research/SCRATCHPAD.md`, tagged `[K7]`, or `[K7.sa1]` … for subagents.

## 1. Why this round

The program has tested the user's ideas 1, 3, 4 and 5 deeply (rounds K1–K6). One intuition was never tested head-on. In the user's words (`00_PROGRAM.md` §1, item 2):

> If you pump everything out (a vacuum), *something else* replaces it: the "pull to fill the vacuum", gravity, magnetism…

K2 answered *what* refills a pumped-out cube (air, thermal light, the microwave background, dark energy, zero-point fields). It did not test the *mechanism* the user names: is there a **pull** from emptiness, and are gravity and magnetism that pull?

**Central question:** When something rushes into an emptied region, or two things attract, is anything *pulling from the empty side*? Or is it always a **push** from what is outside, or an **attraction between things that are present**? Where does each of the user's three candidates (suction, gravity, magnetism) actually get its force and its energy?

**Working hypothesis to test (H0, may be refuted):** *Emptiness never pulls.* Every "refill" is a push from the surroundings. Every attraction is between things that are present: masses, currents, and the field modes *outside* a Casimir gap. Gravity does the opposite of refilling: it empties voids further. The energy that fills every cube equally (dark energy) pushes cubes apart.

Standing user instruction from round 1 (still in force): ignore the remembered final unit N/(m·s), and never reverse-engineer formulas to hit a unit.

## 2. Part A — the pull of the vacuum (priority)

### A1 — Refilling is a push (suction)
- **Hydrodynamic refill.** Gas released into vacuum (1D Euler, a shock-tube / rarefaction set-up).
  - Measure the front speed. Textbook expectation: 2c₀/(γ−1) ≈ 1.7 km/s for air at 20 °C (to verify; Landau & Lifshitz, *Fluid Mechanics*, rarefaction into vacuum, section to verify).
  - Show where the force on each fluid parcel comes from (the pressure gradient behind it). Show that nothing acts from the vacuum side.
- **Refilling the evacuated 1 m³ cube** (E3 found 137 °C).
  - Derive and simulate the final temperature in the hydrodynamic limit (expected γT₀ for a rigid insulated cube).
  - Do the same in the molecular-effusion limit (a pinhole; a different value; derive it, with internal degrees of freedom).
  - Book the extra energy as the work p₀V₀ done by the *outside* air.
  - A small molecular simulation (ideal or hard-sphere gas, DSMC-style) should show that molecules do not speed up when they enter the vacuum.
- **Torricelli.** Water rises at most p_atm/(ρg) = 10.33 m (mercury 760 mm), and less on a mountain: about 7.1 m at 700 hPa.
  - If emptiness pulled with a strength of its own, the limit would not follow the weather and the altitude.
  - Historical sources (Torricelli 1643; Pascal and Périer, Puy de Dôme 1648) are to verify.
  - Optional: a safe one-line home demo (a straw, or an upturned glass of water with a card).

### A2 — Is gravity a pull of emptiness?
- **Le Sage "push gravity"** (shadowing of an isotropic flux of particles). Take the *best* version seriously, then derive what it needs:
  - G in terms of the flux and the absorption per kilogram;
  - the absorbed power per kilogram (heating of the Earth);
  - the drag on a moving planet (orbit decay);
  - the self-shielding of large bodies, which breaks "mass adds up" unless the absorption is tiny.
  - *Expected:* inverse-square attraction comes out, but the heating and drag bounds exclude it by many orders of magnitude.
  - Historical critiques (Maxwell 1875; Poincaré 1908) and gravitational-shielding bounds (e.g. lunar laser ranging) are to verify. Derive your own numbers first.
- **Universality.**
  - Gravity acts identically on all materials. The Eötvös parameter is below ~10⁻¹⁵ (MICROSCOPE final result, 2022; to verify).
  - Every known vacuum-fluctuation force (Casimir, van der Waals, Casimir–Polder) depends on the material and falls as 1/d³ … 1/d⁷.
  - Compute both forces for two 1 cm gold spheres, or plates, against distance. Find where gravity wins.
  - The material-dependent Casimir numbers come from B2 below.

### A3 — What does emptiness do gravitationally?
- **Voids.** In a uniform self-gravitating medium (Newtonian, expanding Einstein–de Sitter background) an underdense sphere acts like a *negative* mass *relative to the background*.
  - *Prediction:* the void expands faster than its surroundings and deepens towards δ = −1; matter piles up in its rim, with shell crossing at a linear δ of about −2.8.
  - Sources to verify: Fillmore & Goldreich 1984; Bertschinger 1985; Sheth & van de Weygaert 2004.
  - Use the exact spherical-shell model. Optionally confirm with N-body; `experiments/k1/sa4_nbody.py` may be imported.
  - The observed "dipole repeller" (Hoffman et al. 2017, to verify) is the real-sky version.
  - **Sign test:** gravity never refills a void; it empties it. This is the same arrow as K1 H5 (clumping).
- **Dark energy in the cube** (K2's "the same in every m³").
  - Its active gravitational mass density is ρ + 3p/c² = −2ρ_Λ < 0, so it accelerates things apart: a = (Λc²/3)·r, about 3·10⁻³⁶ m/s² at 1 m (Λ ≈ 1.1·10⁻⁵² m⁻²; to verify).
  - The one energy that literally fills every cube equally pushes rather than pulls.

### A4 — Magnetism: a stress, not a suction
- **Two parallel wires.** Integrate the Maxwell stress tensor over a plane between them. Recover F/ℓ = μ₀I²/(2πd); the π is the circle around a wire.
- **Energy ledger.**
  - At *constant current* the source supplies twice the field-energy change; half becomes mechanical work.
  - At *constant flux* the field energy itself pays.
  - Close the ledger to machine precision, as K2 did for the cube.
- **Pressure balance.**
  - A magnetic flux tube in a gas obeys p_gas + B²/(2μ₀) = p_outside.
  - The field is one more "form" in the cube's 100%: a pressure across field lines and a tension along them.
  - Ask whether any term behaves like a pull of empty space.

**Where π enters Part A** (note it; do not chase it):
- 4πG and μ₀/(2π): Gauss's law and the circle;
- π²/240 in the Casimir pressure: the mode count.

K2's verdict (π from geometry and counting) is the expected answer.

## 3. Part B — leftovers worth doing (in priority order)

### B1 (K5 open #1): g from dynamics, and spin and orbit as two ticks
- **Set-up.** A Dirac 4-spinor in a weak uniform B along z, translation-invariant in z: a 2D (x, y) grid with 4 components, symmetric gauge.
- **Method.** Split-step:
  - the kinetic step exact in k-space (α·p + βm);
  - the potential step exp(ie α·A(x) dt), exact because (α·A)² = A².
  - `experiments/k5/zb/zbcore.py` and `experiments/k5/dirac3d/dcore.py` may be imported.
- **Measure** the spin-precession frequency ω_s against the cyclotron frequency ω_c (eB/m in natural units), for a positive-energy packet with spin along x.
  - *Prediction:* g = 2ω_s/ω_c = 2, up to O(eB/m²) and O(v²) corrections, for all packet widths.
  - Use eB/m² ≈ 0.01–0.05. The Schwinger critical field is B_c = m²c²/(eħ) = 4.4·10⁹ T.
  - Report ⟨Σ⟩ and ⟨βΣ⟩ separately (K5 found the moment follows ⟨βΣ⟩).
- **Link to K6 ("returning = ticks lining up").**
  - For g = 2 exactly, the spin turns exactly as fast as the momentum in a magnetic field: two ticks that line up for ever (helicity conserved; BMT equation, to verify).
  - The real electron's 2.0023 (QED) means they drift apart at the "anomaly frequency" ω_a = a·eB/m.
  - That drift is what muon g−2 experiments count (Fermilab, to verify).
  - Verify the lock-step numerically for a moving packet.
  - Do **not** chase α/2π: it comes from QED loops, not from Dirac's equation (K5 rule).
- **Contrast:** K5's light-speed π ring has g = 1, so its "spin tick" would run at half the orbit tick.

### B2 (K2 open #1): real walls — the one genuine "vacuum pull"
- **Method.** Lifshitz formula at 293 K for gold plates, in the Drude and the plasma models. Parameters are to verify; often quoted: ω_p ≈ 9.0 eV, γ ≈ 35 meV.
- **Measure** the pressure from 0.1 to 10 µm, the ratio to the ideal −π²ħc/(240 d⁴), the thermal regime beyond ħc/(k_BT) ≈ 7.8 µm, and the Drude-vs-plasma difference.
  - That difference is an experimental controversy (Decca et al.; Sushkov et al. 2011; to verify). Report it; do not adjudicate it.
- **Sign:** identical bodies attract (Kenneth & Klich 2006, to verify).
- **Interpretation for A2/H0.** This attraction is real, but it is a *difference* effect: the field modes outside the gap push harder than the reduced set inside. Say whether that is "emptiness pulling" or "the outside pushing", and why.
- `experiments/k2/sa2_casimir/` may be imported.

### B3 (small; the lead does these if time allows)
- (a) β-FPUT, mode-1 start, ε = 0.01 at N = 16, 32, 64. K1 saw N = 64 equalise; K6 saw N = 32 frozen to 10⁹. Find where the frozen state breaks. The q-breather stability criterion (Flach et al., to verify) is relevant.
  - `experiments/k6/sa4_core.py` may be imported (read `experiments/k6/sa4_report.md` first).
- (b) Literature check for K6 claims 13–14 (return-tick envelope; off-midpoint cap). Attempt a proof of K6 claim 15 (the MT-side envelope).
- (c) K3 open #2: a *measured* zero-point difference. Compare the H₂ vs D₂ dissociation energies D₀ with ½ħΔω plus anharmonic corrections, using spectroscopic constants (NIST, to verify). This is the everyday visibility of the Maslov π.

### Deferred unless the user asks (list them as deferred in your results, with the reason)
- K3 + K5: a spinor ring with a π holonomy.
- K5 #4: quantising a charged string loop.
- K2 #3–#5: a 3D FDTD ledger with a moving wall; the local ⟨T^{μν}⟩ in the cube; massive neutrinos in the cosmic ledger.
- K3 #4: Na₃.
- K4 #4–#5: non-Markovian baths; ML for Zitterbewegung in QFT.
- K6: α-FPUT beyond 5·10⁸ with the 6th-order integrator; the unexplained ν ≈ 0.75; quantum chains at N ≥ 16 (Krylov).
- K1 #4: N-body gravity without softening.

## 4. Suggested subagent split (2–4, launched in ONE message, `run_in_background: false`)

| Subagent | Scope | Writes to |
|---|---|---|
| SA1 | A1, A4 (suction is a push; magnetism is a stress and a ledger) | `experiments/k7/sa1_*`, `figures/k7/sa1_*` |
| SA2 | A2, A3 (Le Sage, universality, voids, dark energy) | `experiments/k7/sa2_*`, `figures/k7/sa2_*` |
| SA3 | B2 (Lifshitz, real walls, 293 K), plus the Casimir side of A2's universality comparison | `experiments/k7/sa3_*`, `figures/k7/sa3_*` |
| SA4 | B1 (g from dynamics; spin and orbit ticks) | `experiments/k7/sa4_*`, `figures/k7/sa4_*` |

**Each subagent brief should include:**
- its hypotheses;
- the files it may write;
- a pointer to `00_PROGRAM.md` §3 (honesty rules);
- "predict before comparing";
- the CPU budget;
- a request to return a ≤ 60-line report and to write `experiments/k7/saN_report.md`.

**The lead (you):**
- B3 if time allows.
- **Before** launching the subagents, posts predictions for H0 and A1–A4, B1, B2.
- Re-runs every subagent script, and re-verifies the key numbers with independent code (`experiments/k7/k7_verify.py`, as K6 did).
- Draws the headline figure.
- Writes the results file.
- Consults a senior reviewer (Agent, `model: "fable"`) on the draft and records what changed.

## 5. Deliverables
1. `research/results/K7_results.md`, following the template in `00_PROGRAM.md` §7.
2. **A plain-language answer** to: *"Does emptiness pull? What actually moves air into a vacuum, what is gravity doing, and what is magnetism doing?"*
3. **A headline figure: "push or pull?"**
   - One row per phenomenon: air refilling the cube, Torricelli's column, two masses, a cosmic void, dark energy in the cube, Casimir plates, two currents.
   - For each, show what acts (a push from outside, an attraction between present things, or a repulsion), and the size of the effect for a 1 m / 1 m³ set-up on a log scale.
   - Follow the plot style of `common.py`. Look at the figure before citing it.
4. **A figure of B1:** the spin and orbit "ticks" in lock-step for g = 2, against a hypothetical g = 1 ring.

## 6. Rules for this round (changes to `00_PROGRAM.md`; everything else there is binding)
- **Ownership.** Your track ID is **K7**. You own only the paths listed at the top.
- **Do not edit** round-1 or K6 files: `README.md`, `RESULTS.md`, `00_PROGRAM.md`, other kickoffs, `K1`–`K6` results, or `experiments/e*.py` / `k1`–`k6` scripts.
- **Reusing code.** You may *import* any existing script. If you need to change one, copy it into `experiments/k7/` first.
- **CPU.** Check `uptime`.
  - If no other session is running, use up to 3 concurrent single-threaded runs (`OMP_NUM_THREADS=1` etc.).
  - Each run must stay ≤ 5 min and ≤ 2 GB; checkpoint longer runs.
  - Checkpoint folders named `*_ckpt/` and `*.npz` files are git-ignored. Keep anything that must survive (e.g. result tables) as `.txt` / `.csv` / `.json`.
- **Git.** No commits.
- **Scratchpad.**
  - Post a start entry with your plan and predictions, prediction entries before each key comparison, milestones, and a finish entry.
  - Use the real clock (`date`) in every header.
  - Check the tail for `[USER]` or `@K7` messages at milestones.

## 7. Pitfalls
- **"Suction" is a pressure difference.** A vacuum exerts zero pressure. Do not let "the vacuum pulls" slip back in through the wording.
- **Voids are not negative mass.** They act like negative mass *relative to the background* (the Jeans-swindle subtlety). Say so wherever you use the analogy.
- **Dark energy's "repulsion"** is the ρ + 3p < 0 source term in the acceleration equation, not a force between two objects. Its size at 1 m is absurdly small; say that too.
- **Casimir** is a difference effect. The ideal cube's interior sign problem (K2 #14) is not to be reopened; use plates and pistons.
- **Le Sage.** Do not strawman it. Use the strongest version (inelastic absorption is required for a shadow; partly elastic versions weaken both the heating and the force) and derive the constraints yourself.
- **Dirac g.** g = 2 is exact in Dirac theory. The measured 2.0023 needs QED. Do not chase α/2π.
- **Units and numerology.** Dimension-check G, μ₀, ħ and Λ. A π-formula that matches a constant counts for nothing unless it is derived (E6).
- **References.** Never invent them; write "to verify". Every reference in this brief is from memory and must be checked: Landau–Lifshitz, Torricelli/Pascal/Périer, Maxwell 1875, Poincaré 1908, MICROSCOPE 2022, Fillmore–Goldreich, Bertschinger, Sheth–van de Weygaert, Hoffman et al. 2017, BMT, Fermilab g−2, Kenneth–Klich, Decca, Sushkov, Flach, NIST H₂/D₂ constants.

## 8. Done means
- H0 and every item of Part A are tested, refuted, or explicitly deferred with a reason. B1 and B2 are tested or deferred with a reason; B3 is done or deferred.
- The results file is complete, its figures exist, and its scripts re-run cleanly from the project root.
- A finish entry is in the scratchpad.
- Hours are fine. Depth and honesty beat breadth. Refuted hypotheses, including H0 itself, are valuable.
