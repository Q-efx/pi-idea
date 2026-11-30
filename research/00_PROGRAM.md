# Research program: "π as 100%"

**Owner:** the user (idea), orchestrated by Claude.
**Started:** 2026-11-30.

**Documents**

| File | Role |
|---|---|
| this file | rules every session follows |
| `kickoff/K1…K5` | one research track each |
| `SCRATCHPAD.md` | shared working notes, append-only |
| `results/K#_results.md` | each track's own results |
| `RESULTS.md` | the final synthesis, written by the orchestrator |

## 1. The idea, in the user's own words (condensed)

1. Energy is never lost, only transformed. So in any limited space, say a **1 m × 1 m × 1 m cube**, the energy is "always 100%", just in different forms.
2. If you pump everything out (a vacuum), *something else* replaces it: the "pull to fill the vacuum", gravity, magnetism…
3. The universe always tries to **equalise** its cubes. The equalised value might not be exactly 100%, maybe 98%.
4. Represent 100% by **π**: a circle has no start and no end. π should stand for *energy*, *100%* and *an endless time scale* at once.

   Time is **not** cyclic; it keeps running. π is a *representation*, not the literal value of the energy.
5. The user once combined P = U·I, E = mc² and 2πr into something about rotation, force and time. It reminded them of the rotating rings in the film *Contact*.

**New instruction from the user: ignore the remembered final unit of that old formula.** Do not reverse-engineer formulas to hit a unit. Work with the *idea of π*.

## 2. What is already established (see `/README.md`, scripts `experiments/e1…e6`)

**E2: the energy circle.** With two energy forms, the state (√(E₁/E), √(E₂/E)) lies on a unit circle. The angle θ = ωt grows forever and wraps around. The energy *split* repeats every **π** (a lamp on 50 Hz mains flickers at 100 Hz). The phase-space area of one cycle is E·T.

**E3: the cube.**
- The contents of the cube are *not* conserved. Contents plus what crossed the walls is conserved exactly.
- You can never empty the cube. The ladder runs: atmospheric work → thermal light → microwave background → dark energy (the same in every m³ at every time) → zero-point energy (Casimir).
- Cubes equalise only on *average*. They fluctuate by about 1/√n, so "98%" corresponds to about 2,500 particles.

**E4: quantum.** The total probability is always 100%, and each energy is a pointer turning at E/ħ. Only energy *differences* are observable. The ground state of an oscillator fills a phase-space area πħ.

**E5: the "π ring".**
- Energy m_e·c² circulates at speed c, carrying charge e, with **half a phase turn (π) per full trip (2πr)**. This gives r = ħ/(2mc) and spin **ħ/2**, but a magnetic moment of only μ_B/2 (g = 1).
- With a full turn per trip instead, the magnetic moment is right but the spin is 2ħ/2.
- Nature has g ≈ 2.0023.
- Closed-circle conditions also give hydrogen at 13.5983 eV and the Sun at 5772 K.

**E6: numerology.** A few thousand π-formulas match a random number to 0.01% in about 6% of cases. A match means nothing unless it is predicted first.

The working reframing that this program tests: **π is the measure of a complete cycle or a 100% change.** Energy is a rotation rate, and time runs on while the phase wraps. The tracks:

| Track | Question |
|---|---|
| **K1** | Return or equalise? Energy shared among many forms: does it circle back or spread out? |
| **K2** | The cube and the vacuum: what fills 1 m³, and where does π enter? |
| **K3** | π as a phase: when does going once around give exactly π, and what does that π do (zero-point energy, spin, Berry phase)? |
| **K4** | π as a 100% change: is there a real law "energy × time ≥ π·(something)" for a complete change? (quantum speed limits) |
| **K5** | The π ring: rings of circulating energy, Zitterbewegung, the g-factor; can a ring get both spin and magnetic moment right? |

## 3. Honesty rules (non-negotiable)

1. **Check dimensions** of every formula you write down; π is a pure number.
2. **Label every claim** in your results with one status:
   - `ESTABLISHED`: textbook physics, name the source
   - `VERIFIED`: you reproduced it numerically here
   - `NEW-OBSERVATION`: a result or connection you found that you have not seen stated; say how sure you are
   - `SPECULATIVE`
   - `REFUTED`: tested and false; these are valuable, report them
3. **Predict before you compare.** Write the prediction into the scratchpad *before* running the comparison with a measured value.
4. **No numerology.** A π-formula matching a constant counts for nothing unless it comes from a derivation or mechanism. If you search formula spaces, report the size of the search and the chance hit rate (as in E6).
5. **Never invent references.** If you are unsure of a paper, value or year, write "to verify" instead of guessing.
6. **Encourage where earned, correct where needed.** The user is curious and not a physicist. Write the summary of your results file in plain language.

## 4. Engineering rules (5 sessions share 4 CPU cores, 23 GB RAM)

- **Python:** `/home/rene/GIT/idea-pi/.venv/bin/python`. Installed packages: numpy, scipy, sympy, matplotlib, qutip, mpmath, pandas, tqdm and numba.
  - Install more only if necessary (`.venv/bin/pip install X`) and note it in the scratchpad.
  - Never upgrade or remove existing packages.
- **Threads:** run heavy scripts with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1`.
  - Keep a single run under about 5 minutes and about 2 GB of RAM.
  - Use a coarser grid first; scale up only if the result needs it.
- **Your files:** each track owns `experiments/k#/`, `figures/k#/` and `research/results/K#_results.md`.
  - Do **not** edit other tracks' files, the root `README.md`, `experiments/e*.py`, or this program file.
  - You may *import* `experiments/common.py` (shared constants and plot style) but must not modify it.
- **Plot style:** import `style`, `save` and `SERIES` from `common.py` (add `experiments/` to `sys.path`).
  - Pass `save()` a path like `"k1/fig.png"`, and create `figures/k#/` first.
  - Use one y-axis per chart and a legend whenever there are two or more series. Look at every figure you produce before citing it.
- **No git** commits or pushes, and no network services. Literature lookups via web search are fine; cite exactly what you found.

## 5. The scratchpad protocol (`research/SCRATCHPAD.md`)

**Append only**, with a shell heredoc so that parallel sessions never overwrite each other:

```bash
cat >> /home/rene/GIT/idea-pi/research/SCRATCHPAD.md <<'EOF'

### [K3] 2026-11-30 15:20 · EBK vs exact, quartic oscillator
- prediction: EBK with Maslov ½ within 1% for n ≥ 1
- result: 0.3% at n=1, 0.02% at n=5 → VERIFIED (experiments/k3/ebk.py)
- @K2: the zero-point ½ħω per mode comes from the Maslov π; you may want this for the cube vacuum.
EOF
```

- Never use Edit or Write on the scratchpad, never rewrite it, and never delete lines.
- Post at least:
  - a **start** entry with your plan
  - a **prediction** entry before each key comparison
  - **milestones**
  - anything another track can use (address it with `@K#`)
  - a **finish** entry
- Read the scratchpad at each milestone (`tail -n 150`) and react to messages addressed to you. The user may also post `[USER]` entries; follow them.

## 6. Subagents inside each session

- Each session should use **2–4 subagents** (Agent tool) for independent sub-questions.
  - Launch them in **one message** so they run concurrently (`run_in_background: false`).
  - Each subagent gets a narrow, self-contained brief: the hypothesis, the files it may write (a sub-path of your directories), the honesty rules (point it to this file), and what to return.
  - Subagents do not spawn further agents. They may append to the scratchpad, tagged `[K#.sa1]` etc.
- **You own the result.** Re-run or spot-check every number a subagent reports before it goes into your results file.
- Before finalising, you may consult a senior reviewer: an Agent with `model: "fable"`, given your draft results file and asked to attack it. Record what changed.

## 7. Results file template (`research/results/K#_results.md`)

```
# K# — <title> — results
Status: done | partial (why)
## Plain-language summary (≤ 12 lines, for the user)
## Claims ledger
| # | claim | status | evidence (script / number / figure) |
## Experiments (one subsection each: question, method, result, figure)
## What failed / refuted
## Connections to other tracks (and to the π idea)
## Open questions & suggested next experiments
## Files
```

## 8. Done means

- Every hypothesis in your kickoff is addressed: tested, refuted, or explicitly deferred with a reason.
- The results file is complete, its figures exist, and its scripts re-run cleanly from the project root.
- A finish entry is in the scratchpad.

There is no hurry; hours are fine. Depth and honesty beat breadth.
