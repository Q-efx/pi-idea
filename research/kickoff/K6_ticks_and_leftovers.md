# Kickoff K6: Ticks — π as the full turn, and the leftovers of round 1

**Created:** 2026-11-30, at the user's request, after round 1 (K1–K5) finished.

**Read first, in this order:**
1. `research/00_PROGRAM.md`: the rules. They are binding, except for the few points changed in §6 below.
2. `research/RESULTS.md`: the round-1 synthesis. Read especially *"Addendum: your tick"* and *"Open questions and next round"*.
3. `/README.md` and `/results.txt`: the baseline experiments E1–E6.
4. Round-1 track results, as needed (`research/results/K1_results.md` … `K5_results.md`). K1 covers return/equalise and recurrence, K3 the phase, K4 speed limits, K5 the π ring.
5. The tail of `research/SCRATCHPAD.md`, especially the `[K1] 14:25` entry about the user's tick formula.

**You own:**
- `experiments/k6/`
- `figures/k6/`
- `research/results/K6_results.md`
- appends to `research/SCRATCHPAD.md`, tagged `[K6]`, or `[K6.sa1]` … for subagents.

## 1. The user's new input (verbatim)

> u. to the power of(-1) = (2*pi*1)(hoch-1)
> u. the the power of(-1) = 2(hoch-1)  *pi(hoch-1)*  1(hoch-1)
> u( to the the power of-1) = 0,5*0,31...*1
> = 0,159
> Smallest:
> 0,00277
> 2pi( to the power of-1) = 0,6366
> 2pi = 360 degree = 100%e(Energy) 6,2
> 2pi(hoch-1) = -360 degree = -100 |= 0,63
> 60 sec. is a tick (new type) 60sec. = 2pi... full circle... = a tick
> 2pi = 360 degree
> 2pi(hoch-1) = -360 degree
> 2pi = m*c(hoch2)
> 2pi = Nm * c. to the power of 2
> 2pi = 100Nm *c.hoch2 |= 100Nm*100(m/s).to the power of 2
> 100Nm * 100 m.to the power of 2/s to the power of 2
> = 10.000Nm(m to the power of 2/s. to the power of 2
> = 10.000N/s. to the power of 2*m
> = 10K N/(2pi) to the power of 2 = 10k N/t(tick)m
>
> thats it, simple as e = mc²

("hoch" is German for "to the power of".)

### What round 1 already established about it (K1 assessment; orchestrator addendum in `RESULTS.md`)

**Correct**
- 1/(2π) = 0.159 (one radian as a fraction of a turn).
- 1/360 = 0.00277 (one degree as a fraction of a turn).
- 2/π = 0.6366 is what "2pi⁻¹" evaluates to. Brackets matter: (2π)⁻¹ = 0.159.

**"2π⁻¹ = −360°"**
- Wrong for the *number* 2π: 1/(2π) ≠ −2π.
- Right for a *rotation* written as e^{iθ}: (e^{i·2π})⁻¹ = e^{−i·2π}. Here the angle sits in the exponent, and the inverse is a turn backwards.

**"60 s = 2π = a tick"**
- A fine definition: a pointer that turns once per minute, ω = 2π/60 s.
- This is E2's θ = ωt: time runs on while the pointer wraps.

**"2π = mc²"**
- As written it is dimensionally impossible: a pure number cannot equal joules.
- **Consistent form: mc² × (one tick) = h**, i.e. E·T/ħ = 2π. So the tick length is set by the energy:
  - electron: 8.09·10⁻²¹ s (the E5 ring);
  - a 60 s tick: ΔE = h/60 s = 1.1·10⁻³⁵ J, or a mass of 1.23·10⁻⁵² kg.

**The rest of the chain**
- c² = 8.99·10¹⁶ m²/s², not 100.
- N·m × m²/s² = N·m³/s².
- Replacing s² with (2π)² mixes an angle with a time.

**Combined with K4 (two-level, 50/50 state)**
- One **tick** = h/ΔE is a full 2π of relative phase. At that point the state is back where it started (0% change).
- **Half a tick** (π) is the moment of 100% change.
- In between, the change is x = sin²(θ/2), so it runs 0% → 100% → 0% in every tick.

**Standing user instruction from round 1 (still in force):** ignore the remembered final unit, N/(m·s), and never reverse-engineer formulas to hit a unit.
- The new chain again ends in N/(tick·m). Dimension-check it once, label it, and do not chase it.
- E1 showed that every remembered unit is reachable by many formulas.

## 2. Central question

**If time is counted in ticks (one full 2π turn of a phase):**
- What does a tick measure?
- What sets its length?
- What does it cost to count ticks?
- Is "returning" (K1) simply the moment when all the ticks line up?

## 3. Part A — ticks (priority)

### T1 — The tick dictionary
**Claim to test:** E = h × (ticks per second), the Planck relation. Energy can be counted in ticks per second; spectroscopy quotes energies in Hz.

**Tick table.** Dimension-check every row:

| System | Expected tick |
|---|---|
| 50 Hz mains (E2) | 20 ms. The energy split repeats every *half* tick, 10 ms, which is why lamps flicker at 100 Hz. |
| Cs-133 hyperfine transition | SI second ≡ 9,192,631,770 ticks. Verify against the SI Brochure, 9th ed. |
| Hydrogen 1S–2S | ≈ 2.466·10¹⁵ Hz (to verify) |
| Electron Compton tick | 8.09·10⁻²¹ s |
| The user's 60 s tick | ΔE = h/60 s |

**Observability**
- A single pointer's full tick is **unobservable**: e^{i2π} = 1. A single sharp energy never changes (`RESULTS.md`).
- Only *relative* ticks, i.e. energy differences, are observable (E4, K4).
- Test this, and state honestly what it means for "2π = mc²". The mc² tick of a lone particle is not directly visible.
- Claims of a "Compton clock" exist (to verify; they are contested). Do not overclaim.

**T1b — the user's "2π⁻¹ = −360°"**
- *Prediction:* the rule holds exactly for rotation operators (U(1) or SO(2)), where the logarithm turns multiplication of turns into addition of angles. It fails for the number 2π.
- Add the spin-½ twist (K3): a 360° rotation is only *half* a tick of a spinor's phase (it gives −1). The full tick takes 720°.

### T2 — How many ticks can energy buy?
- Margolus–Levitin: at most 4⟨E−E₀⟩/h complete (100%) changes per second, with E₀ the lowest *occupied* level. Mandelstam–Tamm: ΔE·t ≥ h/4.
- *Prediction:* full ticks per second ≤ 2⟨E−E₀⟩/h, with equality only for 50/50 two-level states.
- Verify with K4's state ensembles. You may import from `experiments/k4/`; read K4's results first.
- Interpret for the user: how many ticks per second 1 J could buy at most. The "ultimate computation" bound is Lloyd, Nature 2000 (to verify).
- State clearly that ticks are bought by energy *above the lowest occupied level*, not by mc² itself.

### T3 — Ticks need an arrow (link to K1)
- **Model:** a clock that *counts* ticks must be irreversible. Use a biased random walk on an N-state ring, where one lap is one tick, driven by a free-energy drop (affinity) A per lap.
- **Measure:**
  - precision 𝒮 = ⟨n⟩²/Var(n) of the tick count;
  - entropy produced per tick, Σ.
- **Test:** the thermodynamic uncertainty relation 𝒮 ≤ Σ_total/(2k_B) (Barato & Seifert, PRL 2015; to verify).
- **Before simulating,** derive and post to the scratchpad:
  - the precision of a uniform N-state ring as a function of A and N;
  - the A → 0 limit.
- **Message to test:** a perfectly reversible circle (A = 0), i.e. the user's "circle without start or end", never ticks forward on average. Counting time needs an arrow, and every tick costs entropy.
- **Optional:** autonomous quantum clocks (Erker et al., PRX 2017; to verify).

### T4 — Return = all ticks line up (link to K1 H6, E4)
- **Particle in a box (E_n ∝ n²).** Every pointer completes a whole number of ticks at T_rev = 4mL²/(πħ). E4 found 4/π in units ħ = m = L = 1, to 1e-14. Harmonic oscillator: every period.
- **Generic, incommensurate spectra:** the ticks never line up exactly, only nearly, with Kac-type waiting times (K1 #17: τ ∝ δ^−(d−1)).
- **Test:** a box with a perturbed spectrum E_n ∝ n² + εn³. Measure revival quality vs ε and the near-return statistics. Do they follow K1's exponents?

## 4. Part B — leftovers of round 1 (in priority order)

**B1 (K1 + K4): quantum equalisation.**
- System: an isolated quantum chain (e.g. a random-field spin chain, N ≤ 14 spins, exact diagonalisation within 2 GB), or a GOE random matrix.
- Test whether snapshot shares follow **Porter–Thomas** (the quantum Boltzmann spread), and how the diagonal-ensemble (time-averaged) shares compare with thermal ones.
- Compare quantum return times with the classical ones (K1 #32).
- Prediction first.

**B2 (K1): never or not yet.** Do low-energy FPUT chains (α at ε = 10⁻³, β at ε = 0.01, N = 32) ever equalise?
- K1 #24 found the α result dt-dependent: ξ(10⁸) = 0.550 / 0.426 / 0.358 at dt = 0.2 / 0.1 / 0.05.
- Use `experiments/k1/fput.py` by import (it supports `state0` continuation), or a 6th-order integrator copied into `experiments/k6/`.
- Use dt ≤ 0.025 with checkpointed chunks of ≤ 5 min each.
- Run ≥ 8 random-phase seeds.
- Compute the maximal Lyapunov exponent (two-trajectory renormalisation or the tangent map).
- Decide whether the slow rise is physics or integrator.

**B3 (K4): "See a tick at home".** Write a protocol for the user:
- Equipment: a function generator (DC + 50 Hz) and an oscilloscope, or a phone audio app.
- Include simulated expected traces showing the 0% → 100% → 0% change per tick.
- No hardware is available here: design and simulate only.

**B4 (K1, small; if time):**
- Derive the exact strong-coupling time-average shares (23/16 and 17/16 in units of 1/(N+1)).
- Derive the ν = 3/2 return exponent for a site-1 start.
- Check the literature for the shear-pair criterion of the π rhythm.

**Deferred unless the user asks** (heavy and off the tick theme; list them as deferred in your results):
- K5: g from dynamics (a 3D Dirac packet in a weak B field; a quantised string loop).
- K2: real-wall Casimir piston, and a 3D FDTD ledger with a moving wall.
- K3 + K5: a spinor ring with a π holonomy.

## 5. Suggested subagent split (2–4, launched in ONE message, `run_in_background: false`)

| Subagent | Scope | Writes to |
|---|---|---|
| SA1 | T1, T1b, T2, B3 | `experiments/k6/sa1_*`, `figures/k6/sa1_*` |
| SA2 | T3 (ring clock, TUR) | `experiments/k6/sa2_*`, `figures/k6/sa2_*` |
| SA3 | T4, B1 (revivals, quantum equalisation) | `experiments/k6/sa3_*`, `figures/k6/sa3_*` |
| SA4 | B2 (FPUT never or not yet) | `experiments/k6/sa4_*`, `figures/k6/sa4_*` |

**Each subagent brief should include:**
- its hypotheses;
- the files it may write;
- a pointer to `00_PROGRAM.md` §3 (honesty rules);
- "predict before comparing";
- a request to return a ≤ 60-line report and to write `experiments/k6/saN_report.md`.

**The lead (you):**
- Draws the headline figure.
- Re-verifies the key numbers with independent code, as K1 did with `k1_verify.py`.
- Writes the results file.
- Consults a senior reviewer (Agent, `model: "fable"`) on the draft and records what changed.

## 6. Rules for this round (changes to `00_PROGRAM.md`; everything else there is binding)

- **Ownership.** Your track ID is **K6**. You own only the paths listed at the top.
- **Do not edit** round-1 files: `README.md`, `RESULTS.md`, `00_PROGRAM.md`, other kickoffs, `K1`–`K5` results, or `experiments/e*.py` / `k1`–`k5` scripts.
- **Reusing code.** You may *import* any existing script (`experiments/common.py`, `experiments/k1/fput.py`, `experiments/k4/…`). If you need to change one, copy it into `experiments/k6/` first.
- **CPU.** Check `uptime`.
  - If no other session is running, use up to 3 concurrent single-threaded runs (`OMP_NUM_THREADS=1` etc.).
  - Each run must stay ≤ 5 min and ≤ 2 GB; checkpoint longer runs.
- **Git.** No commits.
- **Scratchpad.** Start entry with your plan and predictions; prediction entries before each key comparison; milestones; finish entry. Check its tail at milestones for `[USER]` or `@K6` messages.

## 7. Deliverables

1. `research/results/K6_results.md`, following the template in `00_PROGRAM.md` §7.
2. **A plain-language answer** to: *"What is a tick, what does it cost, and is 'returning' just all ticks lining up?"*
3. **A figure the user will love: "the tick dial".**
   - One turn of the relative phase, with the 0% → 100% → 0% change (x = sin²(θ/2)) drawn around the dial.
   - Beside it, the tick table on a logarithmic time axis: electron 8·10⁻²¹ s … Cs 1.09·10⁻¹⁰ s … mains 20 ms … the user's 60 s.
   - Follow the plot style of `common.py`. Look at the figure before citing it.
4. The "see a tick at home" protocol (B3), as a section of the results file.

## 8. Pitfalls

- **π has no unit; 2π is an angle; a tick is a time.** The only bridge between energy and angle is ħ (E·T = h). Never equate an angle with an energy.
- **Full tick vs half tick.** The full tick (2π) brings the state back to the start; the half tick (π) makes it 100% different. For spin ½, a 360° rotation is only half a phase tick.
- **Observability.** A lone sharp energy's tick is unobservable. Only differences tick visibly.
- **Units.** "Energy in Hz" is a unit convention (h = 1), not a discovery. Say so kindly.
- **Numerology.** Coincidences in tick lengths or degrees (60 s, 360°, 100 m/s = 360 km/h …) mean nothing unless derived. Apply E6's rule.
- **Integrators.** At weak nonlinearity, integrator artefacts can fake slow equalisation (K1 #24).
- **References.** Never invent them; write "to verify". Several here (Lloyd 2000, Barato–Seifert 2015, Erker 2017, Compton clock, H 1S–2S digits) are from memory and must be checked.

## 9. Done means

- Every item in §3 is tested, refuted, or explicitly deferred with a reason. B1–B2 are tested or deferred with a reason; B3–B4 are done or deferred.
- The results file is complete, its figures exist, and its scripts re-run cleanly from the project root.
- A finish entry is in the scratchpad.
- Hours are fine. Depth and honesty beat breadth. Refuted hypotheses are valuable.
