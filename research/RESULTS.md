# Results: "π as 100%"

**Status:** round 1 complete (2026-11-30).
- Five parallel research sessions (K1–K5) ran, each with 2–4 subagents and its own Fable senior review.
- The orchestrator spot-checked every track and re-derived several key numbers.
- A final adversarial cross-track review (Fable) was applied; the record is at the end.

**Details per track:** `results/K1_results.md` … `K5_results.md`. Working notes are in `SCRATCHPAD.md`; the baseline experiments E1–E6 are in `/README.md`.

## Plain-language summary

You wanted π to stand for three things at once: **energy**, **100%** and **endless time**. These three come apart, and each lands on something real. They are not what the original idea said, though: the literal version, "π = 100% *of the energy*", is refuted.

| Your meaning of π | What it turned out to be | How solid |
|---|---|---|
| **100%** | **In the simplest case,** an even 50/50 mix of two energy levels, a *complete* change (a state 100% different from before) happens exactly when their **relative phase has turned half a circle, π**.<br>• On the qubit's sphere of states, the 100%-different state sits exactly opposite (angle π). In the mathematicians' angle between states, that same point is π/2.<br>• With more levels the required phases differ (e.g. steps of 2π/3 for three equal levels), and most states never become exactly 100% different.<br>• The two-level case sets the **minimum time for every system**: energy spread × time ≥ h/4 (= πħ/2). This is a speed limit: Mandelstam–Tamm 1945, Margolus–Levitin 1998, measured directly in 2021. | Established law, re-checked here (no violations in 13,000 states) |
| **Energy** | Energy **differences** (the spread) set **how fast** that relative phase turns, ΔE/ħ. A system with one sharp energy never changes at all, however much energy it has. | Established |
| **Endless time** | The phase winds on for ever while time runs forward; "100% different" is a point it passes, not a place it stays. Time itself is not cyclic, as you said. This is the standard picture; it was used here rather than tested. | Standard physics |

**So the closest established law that links π, energy, time and "100%" is the quantum speed limit.** It is a *reinterpretation* of your idea (π as an angle of change, not an amount of energy), not a confirmation of it. Note that the law itself can be written without π, as h/4; the π appears because ħ = h/2π.

**What else held up:**
- **The cube.** "Always 100%" is exactly true as a *ledger*: what is inside, plus what crossed the walls, plus what turned into heat.
  - In a simulated light field the books close to 10⁻¹⁴ (a 2D simulation residual).
  - In the expanding universe they close cube by cube, but there is no fixed grand total.
  - On Earth the cube can never be fully emptied. About 6·10⁻⁵ J per m³ always streams through, mostly dark matter, *if* dark matter is weakly interacting particles (a galaxy-scale average).
- **Your half-turn π per trip in the ring** is the same statement as "spin ħ/2". That is an identity (L = E·r/c rewritten), so it is true by construction, not a prediction. It matches the *size* of the electron's spin, not where spin comes from.

**What did not survive:**
- "π = 100% of the energy".
- A universal "98%". Several different 98%s showed up, and each depends on the set-up.
- The π ring as a literal model of the electron.
- "All the π's are the same π".

## Track results

| Track | Question | Headline | Details |
|---|---|---|---|
| **K1** | Return or equalise? | **Both, in a sense: an arrow is a circle too big to complete.**<br>• Any isolated system with a finite phase-space volume returns arbitrarily close to almost any start (Poincaré).<br>• For 1 m³ of air a rough estimate is about 10^(10²⁶) (in any time unit). That number assumes ergodicity and perfect isolation, so it is SPECULATIVE as physics.<br>• Whether the universe is such a circle is not known. Gravity runs the other way: clusters heat up and clump.<br>• The energy split repeats every π for the mirror-symmetric wells tested and needs the full period for the asymmetric ones. "Energy ∝ amplitude²" as the cause is **refuted**.<br>• "98%" is not universal: FPUT's 98.1% return varies from 92.9% to 99.0% with the settings. | `results/K1_results.md` |
| **K2** | The cube and the vacuum | • The ledger closes to 10⁻¹⁴ (2D FDTD) and to 10⁻¹² per comoving cube; there is **no conserved global total**.<br>• What can't be removed on Earth is about 6·10⁻⁵ J/m³ (dark matter, *if* weakly interacting particles).<br>• The ideal cube's zero-point finite part is +0.0917 ħc/L, but treating it as an outward force is **refuted as an inference**. For a lone ideal cube the force is ill-defined; a Casimir piston is always pulled in.<br>• The cube's thermal light drops below 98% of the T⁴ law only below 17 mK.<br>• Every π in the cube comes from a circle or sphere; none stands for "100%". | `results/K2_results.md` |
| **K3** | π as a phase | **π is the phase of a sign flip (e^{iπ} = −1), but there is not one π.**<br>• **(a) The oscillator family:** a quarter turn at each smooth turning point gives π per swing, which *restates* the zero-point ½ħω. In the harmonic case, E2's half-period energy split is an adjacent rung of the same mathematical tower.<br>• **(b) The spin family:** spin ½ (a 2π turn gives −1), the great-circle Berry phase and conical intersections share one structure with three different protections.<br>• (a) and (b) are analogous, not identical. Aharonov–Bohm's π is a tuned value. Outside the harmonic case, E2's π-rhythm is plain mirror symmetry, independent of the Maslov π.<br>• "All one π" is **refuted**. | `results/K3_results.md` |
| **K4** | π as a 100% change | **Yes, in one precise sense:** a 100% (orthogonal) change requires ΔE·t ≥ πħ/2 and ⟨E−E₀⟩·t ≥ πħ/2, with E₀ the lowest *occupied* level.<br>• No violations in 13,000 states.<br>• Only 50/50 two-level states run at the limit.<br>• E2's LC circuit is an exact classical two-level analogue that runs at the limit; there ħ drops out, leaving frequency × time.<br>• An x% change sits at Bloch angle θ with x = sin²(θ/2), which is not linear. | `results/K4_results.md` |
| **K5** | The π ring (*Contact*) | • "π per trip" ⇔ spin ħ/2 is an identity: the spin's *size*, not its quantum origin.<br>• A plain π ring carries at most half the electron's magnetic moment.<br>• A **toy** with half the energy circulating and half in a string binder fits spin, moment and g = 2 together at radius ħ/(mc). Its physical reading is SPECULATIVE; the string trick was used by Lynden-Bell (2004).<br>• In Dirac's theory the moment follows the spin-density operator (⟨βΣ_z⟩), not the trembling motion. The Zitterbewegung has the π-ring radius (an upper limit), speed and trip time.<br>• The π ring as a particle model is **refuted**. | `results/K5_results.md` |

Two figures summarise the program.

![K1](../figures/k1/k1_sphere_return_vs_equalise.png)

![K4](../figures/k4/sa1_pi_line.png)

## Cross-track synthesis: where π really lives

1. **π as the half-turn of a two-level relative phase: the closest match to your "100%"** (K4; links to K3, E2 and K5).
   - Two energy components turn at E₁/ħ and E₂/ħ. When their difference reaches π, a 50/50 state is completely different: |0⟩+|1⟩ becomes |0⟩−|1⟩.
   - With more components the condition differs, but this two-level case sets the minimum time for any system.
   - **Classical echo:** the same cos² law moves 100% of an LC circuit's energy from capacitor to coil. This link is exact for the harmonic (mirror-symmetric) oscillator; asymmetric classical wells need a full period (K1).
   - **Dirac echo:** in single-particle Dirac theory, the ± parts of a Zitterbewegung state become orthogonal after half a π-ring trip. A real free electron in quantum field theory has no such ± mix (K4 #25, K5).
2. **π as the phase of a sign flip** (K3). The two families are listed in the K3 row above, plus Aharonov–Bohm's tuned π. They share arithmetic ("a half-turn of something whose square has gone fully round"), not a mechanism.
3. **π from geometry and counting.** The cube's π's are solid angles, standing-wave round trips (kL = nπ) and the thermal circle in imaginary time (K2). They are real, but bookkeeping.
4. **Where π does *not* live:**
   - in the long-run *shares* of energy among forms. Power-law wells give rationals n/(n+2) and other wells give continuous functions of energy. One π-containing share was *derived* (pendulum at 90°: π/ϖ²), but it is balanced by the lemniscate constant ϖ.
   - in "how equal" a system gets (98% is not a constant);
   - in the amount of energy.

**The one-line answer:** π is not *how much* energy there is. In the simplest case it is *how far a phase difference has turned* when something has changed completely, and that case sets the speed limit for everything. Energy *differences* say how fast it turns, and time keeps running while it does.

### Addendum: your "tick" (user input to K1 after round 1)

**Your proposal:** "2π = one full circle = one tick, and 2π = mc²". K1 checked it, and the orchestrator re-computed the numbers.

**The consistent form is mc² × (one tick) = h**, i.e. the pointer turns 2π per tick (the Planck relation, E = h/T). The tick is therefore set by the energy, not chosen freely:
- for an electron it lasts 8.09·10⁻²¹ s (the E5 ring);
- a 60 s tick would need a mass of 1.23·10⁻⁵² kg.

The literal "2π = mc²" cannot hold: 2π has no unit, while mc² is in joules.

**Together with K4, this gives your two numbers distinct, compatible jobs.** For the *phase difference* between two energy levels (50/50 state):
- one **tick** (2π) is h/ΔE, after which the state is back where it started (0% change);
- **half a tick** (π) is the moment of 100% change.
- The change in between is x = sin²(θ/2): 0% → 100% → 0% per tick, for ever, while time runs on.

## Master claims ledger (headline claims only; the full ledgers are in the track files)

| # | Claim | Status | Track | Evidence |
|---|---|---|---|---|
| 1 | A complete (orthogonal) change needs ΔE·t ≥ πħ/2 (MT) and ⟨E−E₀⟩·t ≥ πħ/2 (ML, E₀ = lowest occupied level); only 50/50 two-level states saturate | ESTABLISHED + VERIFIED | K4 | 0 violations in 8,400 + 1,600 + 3,000 states; `experiments/k4/` |
| 2 | "π = 100%" read as "a 100% change is a two-level relative-phase half-turn, priced at ≥ h/4" | NEW-OBSERVATION *as a formulation* of the user's idea; the physics is ESTABLISHED | K4 #17 | — |
| 3 | x% change ↔ Bloch angle θ with x = sin²(θ/2); 100% ↔ θ = π (Fubini–Study angle π/2) | ESTABLISHED + VERIFIED | K4 | `figures/k4/sa2_dictionary.png` |
| 4 | E2's LC circuit is a two-level analogue that saturates the limit; ħ cancels (frequency × time) | VERIFIED | K4 | `figures/k4/sa2_lc_qubit.png` |
| 5 | Local energy ledger closes (2D FDTD 10⁻¹⁴; per comoving cube 10⁻¹²); no conserved global energy in an expanding universe | ESTABLISHED + VERIFIED | K2 | `experiments/k2/sa3_fdtd`, `sa4_cosmo` |
| 6 | Ideal-cube interior Casimir finite part +0.0916574 ħc/L (2.9·10⁻²⁷ J) | VERIFIED (two methods, two codes; orchestrator re-derived the coefficient). Literature value 0.0916 seen in a review; originals to verify | K2 #10 | `experiments/k2/sa2_casimir` |
| 7 | "That positive energy pushes the walls out": refuted as an inference; ill-defined for a lone ideal cube; a Casimir piston is always attracted (Hertzberg et al. 2005) | REFUTED / NOT SUPPORTED / ESTABLISHED + VERIFIED | K2 #14a–c | `figures/k2/sa2_piston_force.png` |
| 8 | A 1 m cube's thermal light drops below 99% / 98% of aT⁴V under 24.27 / 16.93 mK | VERIFIED | K2 | `figures/k2/sa1_thermal_ratio.png` |
| 9 | Irremovable content of an "empty" cube on Earth ≈ 6·10⁻⁵ J/m³, dominated by dark matter (if weakly interacting particles; halo average) | VERIFIED arithmetic; ranking NEW-OBSERVATION (simple) | K2 #27 | `experiments/k2/vacuum_anatomy.py` |
| 10 | EBK with turning-point phases is exact for harmonic and Morse (offset ½: π per cycle ⇔ ½ħω), half-oscillator (¾) and box (1); only asymptotic for generic wells (quartic E₀ 18% low). The ½ħω is *restated*, not explained | ESTABLISHED + VERIFIED | K3 | `experiments/k3/verify_k3.py` (34/34; orchestrator re-ran it) |
| 11 | Spin-½ interferometer is dark at 2π and back at 4π; great-circle Berry phase π; Aharonov–Bohm π at half a flux quantum | ESTABLISHED + VERIFIED | K3 | `figures/k3/` |
| 12 | "All the π's are one phenomenon" | **REFUTED** (Morse vs walled-oscillator double dissociation) | K3 | `experiments/k3/h4_dissociation.py` |
| 13 | Energy split repeats every π for the mirror-symmetric wells tested, only every period for the asymmetric ones; "energy ∝ amplitude²" as the cause | VERIFIED (on examples) / **REFUTED** | K1 | piecewise well A_odd = 0.252 at all E |
| 14 | Long-run shares: rationals n/(n+2) for power laws; continuous functions of E otherwise; no natural π share (one derived π/ϖ² case) | ESTABLISHED + VERIFIED | K1 | `figures/k1/sa1_h4_shares.png` |
| 15 | FPUT (textbook 1955 set-up) returns 98.1% to mode 1 after 153 swings; a universal 98% | VERIFIED / **REFUTED** (92.9–99.0% across settings) | K1 | `figures/k1/sa3_recurrence.png` |
| 16 | An equalised snapshot scores ≈ e^{γ−1} = 0.655 on the e^S/N meter; only time averages reach 100% | ESTABLISHED (Cretegny et al. 1998) + VERIFIED | K1 | `figures/k1/sa3_xi_time_beta.png` |
| 17 | 1 m³ of air: Poincaré/Kac recurrence ~10^(10²⁶) | method ESTABLISHED; SPECULATIVE as physics | K1 #33 | `experiments/k1/sa4_h6_air.py` |
| 18 | Self-gravitating clusters heat up as they lose energy and clump (only the core heats after evaporation) | ESTABLISHED + VERIFIED | K1 | `figures/k1/sa4_heat_capacity.png` |
| 19 | Light-speed ring: phase π per trip ⇔ L = ħ/2 | VERIFIED (identity, by construction) | K5 #16, K4 | `experiments/k5/` |
| 20 | One sign of charge at v ≤ c gives μ ≤ (ec/2)⟨r⊥⟩, so the π ring carries ≤ μ_B/2 | VERIFIED; NEW-OBSERVATION in this use, likely known | K5 #17 | `figures/k5/constraint_map.png` |
| 21 | A light ring with a string binder fits L = ħ/2 and μ = μ_e only at f = 0.4994, r = 1.00116 ħ/(mc), still π per trip | VERIFIED (algebra; orchestrator re-derived); physical reading SPECULATIVE | K5 #18 | `figures/k5/constraint_map.png` (b) |
| 22 | Self-bound charged light ring: g = 1 + v²/c² | NEW-OBSERVATION in this form (may be known) | K5 | `experiments/k5/` |
| 23 | Dirac: the moment follows ⟨βΣ_z⟩, not the trembling. Circular-Zitterbewegung state has μ = μ_B but total J_z = 0; line state has J_z = ½, μ = 0 | VERIFIED | K5 #8 | `figures/k5/zb_3d_orbits.png` |
| 24 | π ring as an electron / particle model | **REFUTED** (electron and muon ×0.4994 of measured μ, proton ×0.18, neutron 0, no 2P splitting) | K5 | `figures/k5/particles_moments.png` |

## What was refuted (worth as much as what held)
- π = 100% *of the energy* (K4).
- A linear percent scale on the circle (K4).
- "Energy ∝ amplitude²" as the reason for the π rhythm (K1).
- A universal 98% (K1).
- "All one π" (K3).
- "π/2 per turning point is exact" for generic wells (K3).
- "The cube's positive Casimir energy pushes the walls apart" (K2): refuted as an inference.
- The π ring as a particle model (K5).
- "Light-speed circular motion alone gives g = 2" (K5's own calculation gives g = 1; whether Hestenes' paper assumes g = 2 is still to verify).
- A universal trembling radius (K5).
- "The whole remaining star cluster heats after stars escape" (K1: only the core heats).

## Was anything new found?

**No new law of physics.** Every headline result is established physics, reproduced numerically and reframed in the user's terms.

A few small observations are labelled NEW-OBSERVATION with modest confidence; any of them may already be known:
- the shear-pair criterion for the π rhythm (K1 #5);
- strongly nonlinear chains equalise slightly *less* than Boltzmann (0.647 vs 0.655), explained by a two-gamma model (K1 #22);
- g = 1 + v²/c² for a self-bound light ring, and the von Laue argument that a string binder forces g ≥ 2 (K5; Lynden-Bell already used the string);
- the one-sign moment bound μ ≤ (ec/2)⟨r⊥⟩ in this use (K5 #17, likely known);
- the ranking of a cube's irremovable contents (K2);
- the formulation of "π = 100%" as the two-level speed-limit half-turn (K4 #17).

The real-signal orthogonality constant 1.380 (K4 #15) is elementary and very likely known, so it carries no headline weight.

**What this round established** is conceptual. The closest established physics to "π = energy + 100% + endless time" is the quantum speed limit. That holds once π is read as the *angle of a complete change* (two-level case) rather than as an amount of energy. It is a reinterpretation that keeps the spirit of the idea and drops its literal claim.

## Open questions and next round (candidates)
1. **A bench demonstration** (K4): a function generator (DC + 50 Hz) and an oscilloscope can show the real-signal "100% change" limit. Something to do at home.
2. **Never or not yet?** (K1): do low-energy FPUT chains ever equalise? This needs long, step-converged runs and Lyapunov exponents.
3. **Quantum equalisation** (K1 + K4): in an isolated quantum chain, do snapshot shares follow Porter–Thomas? How do quantum return times compare?
4. **g from dynamics** (K5): precess a 3D Dirac packet in a weak B field, and quantise a charged string loop. Does J = ½, g = 2 come out?
5. **Real walls** (K2): a Casimir piston with plasma-model metal at room temperature, and a 3D FDTD ledger with a moving wall.
6. **The spinor ring** (K3 + K5): put a π holonomy on a ring of spinor fields and see whether g changes.

## Cross-track review record

A senior reviewer (Fable) attacked the first draft of this file against the five track files. It found the numbers faithfully transcribed but the framing overreaching. All points were accepted and fixed:

1. **(critical)** "A complete change is a half-turn π" holds only for two-level 50/50 states. This is now stated, along with the 2π/3 three-level counter-example and the fact that most states never reach 100%.
2. "Energy sets the turning speed" is now "energy *differences* (spread)".
3. "Exact, measured counterpart" is now "closest established law; a reinterpretation, not a confirmation", with the h/4 form restored.
4. The Zitterbewegung row was corrected: the circular-ZB state has μ = μ_B and J_z = 0. The earlier "no magnetic moment" was wrong.
5. Status upgrades were reverted:
   - the cube Casimir value is VERIFIED, with originals to verify;
   - the binder toy's physical reading is SPECULATIVE;
   - the recurrence time is SPECULATIVE as physics;
   - 1.380 is "very likely known";
   - the Casimir refutation is "as an inference".
6. The Poincaré wording was made precise (isolated, finite phase-space volume, almost every start, arbitrarily close). "Whether the universe is such a circle is not known" was restored.
7. The LC ↔ quantum link is now marked exact only for the harmonic, mirror-symmetric case.
8. The single-particle-Dirac caveat was added to Zitterbewegung orthogonality.
9. The ring's spin ħ/2 is now called an identity, not a success.
10. Row 10 separates the offsets: π per cycle ⇔ ½ħω only for offset ½, and the energy is "restated".
11. The K3 families are stated as in K3 #24–26, and Aharonov–Bohm is listed separately.
12. Dropped conditions were restored:
    - dark-matter "if" and halo average;
    - "2D simulation residual";
    - "qubit sphere";
    - "for the wells tested";
    - the derived π/ϖ² share;
    - "time: used, not tested";
    - Hestenes attribution "to verify";
    - "K2 did not refute 98%".

    The new-observation list was completed with K1 #22, K5 #15 and K5 #17.
