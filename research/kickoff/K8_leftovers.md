# Kickoff K8: Leftovers II — rings, the cube's interior, speed limits and equalisation

**Created:** 2026-11-30, at the user's request, after K6 ("ticks") finished. **K7** ("Does emptiness pull?", `research/kickoff/K7_pull_of_the_vacuum.md`) runs as a separate session, possibly *at the same time*. Read §6 on how the two share the machine and the scratchpad.

**Read first, in this order:**
1. `research/00_PROGRAM.md`: the rules. They are binding, except for the few points changed in §6 below.
2. `research/RESULTS.md`: the round-1 synthesis, especially "Open questions and next round".
3. `research/results/K6_results.md`: the latest round, especially its "Open questions" and "Review record".
4. The "Open questions & suggested next experiments" sections of `research/results/K1_results.md` … `K5_results.md`, plus the parts each item below points to.
5. `/README.md` (E2: E·T = phase-space area; E3: the cube ledger).
6. The tail of `research/SCRATCHPAD.md`: the K6 finish entry, any `[K7]`, `[USER]` or `@K8` entries.

**You own:**
- `experiments/k8/`
- `figures/k8/`
- `research/results/K8_results.md`
- appends to `research/SCRATCHPAD.md`, tagged `[K8]`, or `[K8.sa1]` … for subagents.

## 1. Why this round

Rounds K1–K6 closed the main questions about the user's idea ("π as 100%", the cube, return or equalise, ticks). Each round left a list of harder calculations "deferred" or "open". This round does them. K7 does the new question about the vacuum's "pull", plus the Dirac g-factor in a magnetic field and real-metal Casimir plates; those are **not** yours.

**Central question:** *Does any earlier conclusion change when the harder, deferred calculations are done?* Four lines, one per part:
- **A, rings (the user's *Contact* rings):** can a π twist on a ring of *spinning* charge give the electron's g = 2, where K5's plain π ring gave g = 1?
- **B, inside the cube:** *where* in the 1 m³ cube does the zero-point energy sit? Does the cube's "100% ledger" stay closed when a wall moves, and what stays fixed while it moves?
- **C, speed limits:** can memory in an environment, or a cleverly timed drive, restore or speed up the "100% change" beyond what K4 found?
- **D, equalisation:** do the open FPUT and quantum-chain cases from K6 settle?

Standing user instruction (still in force): ignore the remembered final unit N/(m·s), and never reverse-engineer formulas to hit a unit.

**Depth beats breadth.** The list below is long on purpose, so that you can choose. Do Parts A–D in priority order inside each part. Defer, with a reason, anything you cannot do well. A clean "deferred" is better than a rushed result.

## 2. Part A — rings (K3 + K5 leftovers)

### A1 (K3 #5, K5): a spinor ring with a π holonomy. Does g change?
- **Background.** K5 found that a light-speed charged ring with "π per trip" has spin ħ/2 but g = 1 (`RESULTS.md` master ledger #19–24). K5's Dirac packets reach g → 2 from the spin densities. K3 suggested putting a π holonomy on a ring of *spinor* fields. That is a guess, to be tested.
- **Model (choose and define precisely).** A Dirac particle confined to a thin ring of radius R:
  - e.g. 2D Dirac in polar coordinates with infinite-mass ("neutrino billiard") boundary conditions (Berry & Mondragon 1987, to verify);
  - or a 3D Dirac particle in a toroidal well.
  - Two kinds of π holonomy:
    - (i) an Aharonov–Bohm flux Φ₀/2 through the ring;
    - (ii) the geometric spin-connection π that a spinor tied to the tangent picks up per turn.
- **Measure** for the lowest positive-energy states, with R from ≫ λ̄_C down to ≈ λ̄_C:
  - J_z;
  - the magnetic moment μ = ½∫ r × j, with j = e ψ†αψ;
  - g = (2m/e)·μ/J.
  - Watch gauge invariance (kinetic vs canonical angular momentum under the flux).
- **Predict first** (no prediction is given here on purpose). Compare with K5's ring (g = 1) and the free Dirac value (g = 2).

### A2 (K5 #2): the self-stressed charged ring
- K5's toy: half the energy circulates at c, a string binder holds it, and g = 2 at f = 0.4994, r = 1.00116 ħ/(mc).
- Add the ring's *own* electromagnetic stresses (Coulomb self-repulsion and magnetic self-pinch, O(α)). Re-solve the force balance and the virial (von Laue) condition, and see how far g moves from 2.
- The self-energy depends on the ring's thickness (logarithmically). Report the dependence and do not tune it.
- **Do not chase α/2π.** The anomaly comes from QED loops, not from a classical ring (K5 rule).

### A3 (K5 #4): quantising a charged string loop (short, literature first)
- Does the lowest state of a closed relativistic string loop have J = ½ and g = 2?
- Expected from the literature: a bosonic string has integer J; half-integer J needs worldsheet fermions (RNS superstrings); the g-factor of string states has been studied (Ferrara, Porrati & Telegdi 1992 argue g = 2 at tree level, to verify).
- Answer from verified sources, plus at most a small semiclassical calculation (a rotating loop's J and E). Do not build string theory.

## 3. Part B — inside the cube (K2 leftovers)

### B1 (K2 #4): where in the cube does the zero-point energy sit?
- **Compute** the renormalised local energy density ⟨T⁰⁰(x)⟩ = ½(ε₀⟨E²⟩ + ⟨B²⟩/μ₀) of the electromagnetic vacuum inside a perfectly conducting cube.
  - Use the image-sum Green's function of a rectangular cavity (method to verify, e.g. Lukosz 1971), with the free-space part subtracted.
  - Show ⟨E²⟩ and ⟨B²⟩ separately.
  - Plot a slice through the centre and line cuts towards a face, an edge and a corner.
- **Checks:**
  - the parallel-plate limit is uniform, −π²ħc/(720 d⁴) (Brown & Maclay 1969, to verify);
  - near a single flat wall ⟨E²⟩ and ⟨B²⟩ diverge with opposite signs while T⁰⁰ stays finite (to verify);
  - near an edge T⁰⁰ ∝ 1/ρ⁴ (wedge result, Deutsch & Candelas 1979, to verify).
- **Relate to K2.** K2 found a *global* finite part of +0.0917 ħc/L for the cube (K2 #10). Integrate the local density over the interior with a cut-off layer at the walls, and explain the relation to the global number. The two need not agree: surface and edge terms are removed differently.
- **The user's question:** is the cube's vacuum energy "the same everywhere" (100% in every corner)? Predict first.

### B2 (K2 #3): a ledger with a moving wall, and what stays fixed
- **Set-up.** A cavity with one slowly moving perfect mirror. Start in 1D (the exact solution with Moore's function, Moore 1970, to verify; or FDTD with a moving boundary), then 2D or 3D if feasible.
- **Ledger.** Field energy inside + work done on the moving wall by radiation pressure = constant, to machine precision (as K2's static ledger: 10⁻¹⁴).
- **Adiabatic invariant.** For slow motion each mode keeps E/ω, i.e. its phase-space area E·T (E2!) and its number of quanta. The energy changes, the "ticks per cycle" do not (Rayleigh / Ehrenfest adiabatic invariance, to verify). Measure how well E/ω is conserved against the wall speed.
- **Fast or resonant motion** (wall oscillating at twice a mode frequency): parametric pumping of energy into the field. This is the classical analogue of the dynamical Casimir effect, observed in a superconducting circuit (Wilson et al., Nature 2011, to verify). Show that the ledger still closes; the energy comes from whatever moves the wall.
- **Link to K6:** the tick length h/E changes as the wall moves, but E·T is conserved. Say what that means for "a tick".

### B3 (K2 #5, optional): the cosmic ledger with massive neutrinos, and a bound cube
- Move neutrinos from the radiation to the matter column as they cool. Add a *bound* (non-expanding) cube inside the expanding universe and show that its own ledger closes.
- Optional; defer if time is short.

## 4. Part C — speed limits in open and driven systems (K4 leftovers)

### C1 (K4 #4): memory and drives
- **Driving.** Can a time-dependent drive reach a 100% change faster than K4's static price?
  - Prediction from theory: no. The time-dependent Mandelstam–Tamm form ∫ΔE(t)dt ≥ πħ/2 holds (Anandan & Aharonov 1990).
  - Find an optimal drive under a bounded energy spread (the quantum brachistochrone, Carlini et al. 2006, to verify). Show that it saturates the bound and never beats it.
- **Memory.** K4 found that any Markovian dephasing removes a qubit's exact 100% point. Test a *non-Markovian* environment: a qubit coupled to one damped cavity mode (pseudomode), or a spin-boson bath with qutip's HEOM solver.
  - Can memory make the qubit exactly orthogonal again at isolated times?
  - Can the qubit alone appear to "speed up" (Deffner & Lutz 2013, to verify)?
  - Check that the system + environment never violates the total-system bound.

### C2 (K4 #3): Levitin–Toffoli's tight family
- Construct the family that reaches max(MT, ML) when ⟨E−E₀⟩ ≠ ΔE (Levitin & Toffoli, PRL 103, 160502 (2009), as cited in K4). Verify its tightness numerically.

### C3 (K4 #6): the rotational speed limit for spin j
- K4 found that the neutron's 4π experiment saturates ΔJ·φ ≥ πħ/2 (claim 25b).
- Generalise to spin j: a "cat" state (|j, j⟩ + |j, −j⟩)/√2 becomes 100% different after a turn of only π/(2j), while a spin coherent state needs much more.
- Connect to the Heisenberg limit of quantum metrology (quantum Fisher information, to verify), and to the geometric (Berry-phase) version with K3's results.
- In the user's language: how small a turn makes a 100% change, and what does that cost?

## 5. Part D — equalisation (K1 and K6 leftovers)

**D1 (K6 #3):** β-FPUT, mode-1 start, ε = 0.01, at N = 16, 32, 64.
- K1 saw N = 64 equalise; K6 saw N = 32 frozen to 10⁹. Find where the frozen state breaks.
- Test the q-breather stability criterion (Flach, Ivanchenko & Kanakov 2005/2006, to verify; K6 found R = 6.4 yet stable, open whether the criterion applies to q₀ = 1).
- Use ensembles (K6 lesson: single trajectories are chaotic draws).

**D2 (K6 #4):** α-FPUT, ε = 10⁻³, N = 32.
- Control K6's 5·10⁸–10⁹ phase with the 6th-order integrator (≥ 4 seeds).
- Measure the N-dependence of the equipartition time (N = 16, 64).
- `experiments/k6/sa4_core.py` and `sa4_runs.py` may be imported. Read `experiments/k6/sa4_report.md` first.

**D3 (K6 #2):** the quantum chain at N = 16, 18.
- Use Krylov time evolution, since full diagonalisation of the Sᶻ = 0 sector at N = 16, D = 12,870, exceeds the 2 GB limit.
- Does the time-averaged equality meter tend to 1? Does K6's factorisation "snapshot = 0.655 × time average" (K6 claim 32) hold at larger N?
- `experiments/k6/sa3_chain.py` may be imported.

**D4 (K6 #5, small):** the unexplained ν ≈ 0.75 return exponent for generic p = 0 starts at moderate δ (K6 B4, `experiments/k6/sa2_b4_return.py`).

## 6. Part E — small items (the lead, if time allows)
- **E1 (K6 open #1).** Search the literature for K6 claims 13–14 (return-tick envelope; off-midpoint cap). Attempt a proof, or a counter-example, for K6 claim 15 (the MT-side envelope).
- **E2 (K3 #2).** A *measured* zero-point difference. Compare the H₂ vs D₂ dissociation energies D₀ with ½ħΔω plus anharmonic corrections, using spectroscopic constants (NIST, to verify). This is the everyday visibility of the Maslov π.
- **E3 (K3 #1).** The sign (−1)^N of the metaplectic group Mp(2N) vs Spin(N): a derivation note (source: Littlejohn, Phys. Rep. 138 (1986), to verify).

**Deferred unless the user asks** (list them as deferred in your results, with the reason):
- K3 #3: the Gouy factor 2;
- K3 #4: Na₃;
- K4 #5: Margolus–Levitin for Zitterbewegung in QFT;
- K1 #4: N-body gravity without softening;
- the home tick experiment with real data (needs the user's measurements).

## 7. Suggested subagent split (2–4, launched in ONE message, `run_in_background: false`)

| Subagent | Scope | Writes to |
|---|---|---|
| SA1 | A1, A2, A3 (rings) | `experiments/k8/sa1_*`, `figures/k8/sa1_*` |
| SA2 | B1, B2 (B3 optional) (inside the cube) | `experiments/k8/sa2_*`, `figures/k8/sa2_*` |
| SA3 | C1, C2, C3 (speed limits) | `experiments/k8/sa3_*`, `figures/k8/sa3_*` |
| SA4 | D1–D4 (equalisation; the only CPU-heavy part) | `experiments/k8/sa4_*`, `figures/k8/sa4_*` |

**Each subagent brief should include:**
- its hypotheses;
- the files it may write;
- a pointer to `00_PROGRAM.md` §3 (honesty rules);
- "predict before comparing";
- the CPU budget from §8;
- permission to defer an item with a reason;
- a request to return a ≤ 60-line report and to write `experiments/k8/saN_report.md`.

**The lead (you):**
- **Before** launching the subagents, posts predictions for A1, A2, B1, B2, C1, C3, D1, D3. Each needs a sign or a number, not "we will see".
- Part E if time allows.
- Re-runs every subagent script, and re-verifies the key numbers with independent code (`experiments/k8/k8_verify.py`, as K6 did).
- Draws the figures (§9).
- Writes the results file.
- Consults a senior reviewer (Agent, `model: "fable"`) on the draft and records what changed.

## 8. Rules for this round (changes to `00_PROGRAM.md`; everything else there is binding)
- **Ownership.** Your track ID is **K8**. You own only the paths listed at the top.
- **Do not edit** files of other rounds or tracks: `README.md`, `RESULTS.md`, `00_PROGRAM.md`, any kickoff, `K1`–`K7` results, `experiments/e*.py`, or `experiments/k1`–`k7/`.
- **K7 runs in parallel.**
  - Do not do K7's items: the vacuum "pull" (suction, Torricelli, Le Sage, voids, dark energy, magnetic stress), the Dirac packet's g in a magnetic field, and the real-metal (Lifshitz) Casimir plates.
  - If you need one of its results, read `research/results/K7_results.md` once it exists, or ask in the scratchpad with `@K7`.
- **Reusing code.** You may *import* any existing script. If you need to change one, copy it into `experiments/k8/` first.
- **CPU.** Check `uptime` before every heavy run.
  - While K7 is running (its `[K7]` scratchpad entries have no finish entry yet, or the 1-min load is ≥ 2), use **at most 2** concurrent single-threaded runs. Otherwise use up to 3.
  - Prefix runs with `OMP_NUM_THREADS=1` etc. Each run must stay ≤ 5 min and ≤ 2 GB; checkpoint longer runs.
  - Checkpoint folders named `*_ckpt/` and `*.npz` files are git-ignored. Keep anything that must survive (result tables) as `.txt` / `.csv` / `.json`.
- **Git.** No commits.
- **Scratchpad.**
  - Post a start entry with your plan and predictions, prediction entries before each key comparison, milestones, and a finish entry.
  - Use the real clock (`date`) in every header.
  - Check the tail for `[USER]` or `@K8` messages at milestones.

## 9. Deliverables
1. `research/results/K8_results.md`, following the template in `00_PROGRAM.md` §7.
2. **A plain-language answer** to: *"Did anything we concluded before change when the harder calculations were done?"* Include one short paragraph each on rings, the cube, speed limits and equalisation.
3. **A scoreboard table.** Every open or deferred item from `RESULTS.md` and K1–K6, each with its status after K8: settled, changed, still open (why), assigned to K7, or deferred (why).
4. **Figures** (follow the plot style of `common.py`; look at every figure before citing it):
   - **the cube's vacuum energy map** (B1): a slice through the cube with line cuts to a face, an edge and a corner;
   - **the moving-wall ledger** (B2): field energy, work on the wall and their sum, with E/ω per mode;
   - **ring g vs ring radius** (A1): with and without the π holonomy, with K5's g = 1 ring and the free Dirac g = 2 marked.

## 10. Pitfalls
- **Spinor rings.** Define J, spin and μ operators precisely. In 2D, the Dirac "spin" σ_z is a representation choice. Use kinetic, not canonical, momentum with a flux (gauge invariance). Infinite-mass boundary conditions avoid Klein-paradox artefacts.
- **Local Casimir densities.** The divergences at perfect walls are artefacts of perfect conductors (real metals cut them off). Report them, but do not read them as physical infinities. The integral of the local density is not the global finite part.
- **Moving mirrors.** Watch numerical dispersion at a moving boundary. Separate the slow (adiabatic) from the fast (parametric) regime, and keep v ≪ c unless you treat relativity fully.
- **Non-Markovian "speed-ups"** are relative to a reduced-state bound. The total system's bound cannot be beaten. Say which bound you test.
- **FPUT.**
  - Single trajectories are chaotic draws (K6 claim 36); judge convergence on ensembles.
  - Long runs need ensembles, two integrator families and Lyapunov exponents.
  - At very weak nonlinearity the integrator's modified Hamiltonian can matter (K1 #24, K6 claim 38).
- **Krylov evolution.** Check the accuracy against full diagonalisation at N = 14. A time average from finitely many samples has its own error.
- **No numerology.** No new π-matches without a derivation (E6). **References:** never invent them. Every reference in this brief is from memory and is "to verify".

## 11. Done means
- Every item of Parts A–D is tested, refuted, or explicitly deferred with a reason. Part E is done or deferred.
- The scoreboard covers every open item listed in `RESULTS.md` and in K1–K6.
- The results file is complete, its figures exist, and its scripts re-run cleanly from the project root.
- A finish entry is in the scratchpad.
- Hours are fine. Depth and honesty beat breadth. Refuted hypotheses are valuable.
