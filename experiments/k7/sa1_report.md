# K7.sa1 report: A1 (is refilling a push or a pull?) and A4 (magnetism as a field stress)

Status: done. A1.1–A1.4 and A4.1–A4.3 tested; open items are listed at the end. All scripts are deterministic (fixed seeds), single-threaded, and each runs in under 90 s.

## Plain-language answer (for the user)
- **Air rushing into a vacuum is pushed from behind; nothing pulls from the empty side.** Every bit of air is pushed forward by the higher-pressure air behind it. The vacuum in front pushes back with exactly zero.
  - The front air is the *least* accelerated, not the most.
  - All the forward momentum the gas gains is exactly the push the back wall gives it (checked to 15 digits).
- **The refilled cube's 137 °C comes from that push.** The outside air does work p₀V₀ = 72.4 kJ shoving the air in. This needs quiet outside air; if the outside air itself is shaken (a 1D tube), the result is about 73 °C instead.
  - If molecules leak in one by one through a pinhole, there is no shove. The cube warms to at most 79 °C and cools back to 20 °C.
  - Even then, the faster molecules simply arrive more often; nothing pulls them in.
- **Suction has a limit set by the weight of the outside air** (10.3 m of water at sea level, about 7.1 m at 700 hPa).
  - Galileo thought the limit was a fixed "force of the vacuum". Périer's 1648 mountain measurement showed that it falls with altitude, which a pull of the void would not do.
- **Magnetic attraction is a tension in the field that is present between and around the wires,** like stretched rubber bands. Where the field is zero, there is no stress at all.
  - Who pays depends on the circuit. Batteries pay twice the field-energy change (half of it moves the wire), or, in a superconducting loop, the field energy itself pays.

## Claims ledger (status · evidence)
| # | claim | status | evidence |
|---|---|---|---|
| 1 | Own exact Riemann solver reproduces the p\* values in Toro's table. Worst 0.2% (test 2; the table gives 3 digits). | VERIFIED | `sa1_euler_core.py` self-test |
| 2 | Centred fan into vacuum (own derivation, same as ESTABLISHED textbook result: Toro ch. 4, section to verify; vacuum-edge relation in Ketcheson–Mandli–LeVeque *Riemann Problems and Jupyter Solutions*, online Euler chapter, read at snippet level). Air at 20 °C: c₀ = 343.23 m/s, edge 2c₀/(γ−1) = 1716.16 m/s, ρ ∝ (edge distance)⁵. Threshold positions ξ(ρ/ρ₀ = 1e-2, 1e-3, 1e-4, 1e-6) = 896.30, 1198.86, 1389.77, 1586.22 m/s. | ESTABLISHED + derived | `sa1_vacuum_front.py` |
| 3 | Exact parcel law (own derivation): a parcel with mass μ between it and the edge starts at t₁ = μ/(ρ₀c₀), then c = c₀(t₁/t)^((γ−1)/(γ+1)) and Du/Dt = 2c/((γ+1)t) = −(1/ρ)∂p/∂x. No finite-mass parcel ever reaches 2c₀/(γ−1); at time t only 1e-12·ρ₀c₀t of gas moves faster than 99% of it. | NEW-OBSERVATION as a formulation (standard physics; sure) | `sa1_vacuum_lagrange.py` |
| 4 | Lagrangian parcel chain (force = p_behind − p_in front, p = 0 beyond the edge). Edge parcel at 2 ms: 0.770 / 0.928 / 0.977 / 0.993 × 1716 m/s for smallest parcels of 1e-3 / 1e-6 / 1e-9 / 1e-12 of the column. Fan interior: u within 4.5e-4 (1.1e-4 with finer zoning); Du/Dt within 1e-3 of claim 3. | VERIFIED | `sa1_vacuum_lagrange.py`, fig `sa1_vacuum_lagrange.png` |
| 5 | Acceleration is largest at the fan's rear (head), 2c₀/((γ+1)t), and exactly 0 at the vacuum edge. | VERIFIED | same; Eulerian parcels (mass coordinate): Du/Dt = −(1/ρ)∂p/∂x to 1e-3, within 1.2% of exact (`sa1_vacuum_forces.py`) |
| 6 | Momentum ledger, wall at −1 m, vacuum on the right: d/dt∫ρu dx = p_wall − 0. Residual: Eulerian 5.0e-15 relative (energy 3.8e-15) over 10 ms including the wall reflection; chain 4.6e-16. Exact fan: ∫ρu dx = p₀t (quad, 2.2e-16). KE grows at 2p₀c₀/(3γ−1) = 0.625 p₀c₀ (own closed form), paid by internal energy. | VERIFIED | `sa1_vacuum_forces.py`, `sa1_vacuum_lagrange.py` |
| 7 | Eulerian threshold fronts. ρ/ρ₀ = 1e-2 converges (Richardson 896.24 vs 896.30 m/s); 1e-3 within 9 m/s. 1e-4 converges slowly (+145 → +38 m/s for N = 500 → 8000). 1e-6 does not converge by N = 8000 and lies **ahead** of the true edge (≈2020–2075 m/s). Cause: spurious entropy (×10–1000) in the last ~1e-5 of the mass from cell averaging next to vacuum. A numerical artefact, absent in the Lagrangian chain. The vacuum threshold (1e-30…1e-8 ρ₀) changes the fronts by ≤ 0.6 m/s. | VERIFIED (numerics) | `sa1_vacuum_front.py`, fig `sa1_vacuum_front.png` |
| 8 | Quiet-reservoir refill of a rigid insulated cube: T̄ = γT₀ = 410.41 K (137.26 °C), m = ρ₀V/γ = 0.8601 kg, U_end = p₀V/(γ−1) = 253.3 kJ = 180.9 kJ (those molecules outside) + 72.4 kJ (p₀V₀). Same for 5 inflow laws (fill time 0.57–88 s), mixed or unmixed (T̄/γT₀ − 1 ≤ 6e-16, exact by construction). Textbook energy balance (source to verify). | ESTABLISHED + VERIFIED | `sa1_cube_refill.py`, fig `sa1_cube_refill.png` |
| 9 | No-mixing limit (own derivation): each parcel arrives at T₀ and is then compressed, T = T₀q^(−(γ−1)/γ) with q = entry pressure / p₀ = mass fraction already inside. First in = hottest. 18.7% of the mass ends > 200 °C, 3.4% > 500 °C. | NEW-OBSERVATION as a formula (standard idea; sure) | same |
| 10 | Quasi-1D Euler cube (throat ledgers 2e-14–5e-14). Throat κ = 0.1 / 0.03 with a quiet reservoir: T̄ = 0.9998 / 1.0000 γT₀. **Uniform tube** (outside air itself shaken): T̄ = 346.33 K = 0.844 γT₀ (73 °C), m = 1.18 ρ₀V/γ. So γT₀ needs quiet outside air (inflow stagnation enthalpy = c_pT₀). | VERIFIED; uniform-tube number NEW-OBSERVATION (setup-specific; 1D, dx = 1 cm) | `sa1_cube_euler.py`, fig `sa1_cube_euler.png` |
| 11 | Work done on the gas that ends inside, by the gas behind it, at its material surface. κ = 0.03: 69.80 kJ/m² vs p₀V₀ = 69.27 (+0.8%); tracking residual −0.77% (numerical energy transport across a mass-coordinate surface); implied by the energy balance 69.262. Uniform tube: only 38.9 vs 85.6 kJ/m² (pushed at a rarefied pressure). | VERIFIED (to ~1%) | same |
| 12 | Effusion (pinhole ≪ λ): energy per crossing molecule (f+1)/2·kT (flux-weighted 2kT + internal), vs (f+2)/2·kT hydrodynamically. First gas at 6/5·T₀ = 78.6 °C (air, f = 5) or 4/3·T₀ = 117.7 °C (monatomic). T falls monotonically to T₀; end state N₀, T₀, p₀ (U = 253.3 kJ, no p₀V₀ term). The surplus peaks at 0.157 N₀kT₀ and is carried back out by the faster leaving molecules. | ESTABLISHED kinetic theory (flux-weighted 2kT; source to verify) + VERIFIED | `sa1_cube_refill.py` |
| 13 | λ(1 atm, 20 °C) = 64.9 nm (viscosity definition, μ = 1.81e-5 Pa s, to verify) / 65.7 nm (hard spheres, d = 0.37 nm, to verify). Hole λ/10 → e-folding fill time 2.6e14 s ≈ 8.3 Myr (d = λ: 83,000 yr). Walls set T in ms (a molecule crosses the cube in ~2 ms). | estimate | same |
| 14 | Real walls (assumed hA = 60 W/K): a 1 cm² fill peaks at 37 °C, 10 cm² at 107 °C, 100 cm² at 132 °C. Afterwards the cube holds the full 1.204 kg at 20 °C: the 72.4 kJ leave as heat. | SPECULATIVE (assumed h) | same |
| 15 | DSMC (5e5 hard spheres, 1D-3V, NTC; 5.5e7 collisions). Σmv − Σmv₀ − wall impulse = 5e-13 (3.5e-18 relative, exact sums); energy conserved to round-off; per-molecule v − v₀ = Σkicks + wall to 7e-14. Momentum gained 154.12 vs p₀t = 154.90 (−0.5%, statistical). | VERIFIED | `sa1_dsmc.py`, fig `sa1_dsmc.png` |
| 16 | Free flight: the 251 front molecules (x > 2c₀t) have the same mean v_x now and at the start (3.159). The former vacuum fills by **selection only**; n = ½erfc(x/(√2σt)) matches. With collisions: 911 front molecules; 91.2% of their forward momentum gained in collisions, 93.6% of that from partners that started behind them; 71% of their KE gained, exactly what the rest lost. | VERIFIED | same |
| 17 | Collisions make the front **faster** than free flight. Quantile fronts (q·n₀c₀t beyond), q = 1e-2: 1.71–1.72 c₀ vs Euler 1.735 vs free flight 1.425. Thin tail (q ≤ 1e-3) runs ahead of Euler (2.41 vs 2.29 at q = 1e-3), still drifting at c₀t = 800 λ. Fastest molecule 3.45 c₀t > 3c₀. T⊥ freezes at the edge while T_x falls. | VERIFIED (sim); interpretation SPECULATIVE (freeze-out) | `sa1_dsmc.py`, `sa1_dsmc_long.py` |
| 18 | Torricelli: water 20 °C 10.351 m (10.112 m with p_v); 700 hPa (ISA 3012 m) 7.151 / 6.912 m; ρ = 1000: 10.332 / 7.138 m; Hg 760.0 mm. A fixed-strength "pull of the void" would give the same height at every altitude and in every weather. Observed: Périer, 19 Sept 1648, garden 711.7 mm vs summit 627.1 mm, Δ 84.6 mm (via a secondary source; to verify). ISA predicts 83.4–87.7 mm. | ESTABLISHED + computed | `sa1_torricelli.py`, fig `sa1_torricelli.png` |
| 19 | History. Galileo, *Two New Sciences* (1638): pump limit 18 braccia read as the strength of the vacuum. Torricelli to Ricci, 11 June 1644 (Magie, *A Source Book in Physics*, 1935; read): "the force comes from without". Magdeburg hemispheres: diameter 35.5–50 cm (sources disagree) → 10–20 kN of outside-air push. | ESTABLISHED (as cited) | web pages listed in the log |
| 20 | Two wires: the mid-plane ∫T_xx gives ∓μ₀I²/(2πd) to ≤ 1.3e-16. Circle around one wire: spectral convergence, 2.6e-16 at n = 32. Big circle around both: 7e-24 N/m. Parallel: field lines cross the plane (tension); B = 0 at the midpoint, so the "pull" is carried above and below. Antiparallel: field lies in the plane (pressure), strongest between the wires. π enters through B = μ₀I/(2πr), the circle around the wire. | ESTABLISHED (Griffiths §8.2, edition to verify) + VERIFIED | `sa1_maxwell_stress.py`, fig `sa1_maxwell_stress.png` |
| 21 | Coaxial loops (M from Maxwell's elliptic formula = Neumann integral to 2e-15; dM/dz = mpmath to 10 digits). (a) Constant I: source − Joule = 2ΔW to 5.6e-15, mechanical = ΔW to 2.8e-15. (b) Constant Φ: KE = −ΔW to 1.7e-22. Ledgers 1.3e-14 / 1.8e-14 / 5.5e-14 with the discrete-gradient integrator; DOP853 1.2e-12 / 4.4e-12 / 3.6e-13 (case c: voltage sources + R; net electrical input = 1.98 ΔW at the largest swing). | ESTABLISHED (textbook energy theorem) + VERIFIED | `sa1_loops_ledger.py`, fig `sa1_loops_ledger.png` |
| 22 | Magnetic pressure B²/2μ₀ and tension B²/μ₀. 1 T: 3.979e5 Pa = 3.93 atm, 398 kJ in 1 m³ (1.57 × the air's 253 kJ). 50 µT: 0.99 mPa. 0.5046 T ↔ 1 atm. A 0.3 T umbra needs ≥ 36 kPa outside gas pressure, i.e. a balance deeper than τ = 1 (Wilson depression; Löptien et al. 2020, A&A 635, A202, abstract read: magnetic pressure plus curvature force balance the pressure deficit). Magnetic buoyancy: Parker 1955, ApJ 121, 491 (ADS abstract read); the tube is pushed up by the heavier surroundings. | ESTABLISHED + computed | `sa1_maxwell_stress.py` |
| 23 | No term in A1–A4 acts like a pull of empty space. The vacuum side contributes p = 0; magnetic stresses are ∝ B², vanish where B = 0, and are properties of the field that is present. | conclusion from 1–22 | — |

## The lead's predictions, scored (from the START entry, 10:00)
- **P-A1a: held.** c₀ = 343.23 and edge 1716.16 m/s. ρ ∝ distance⁵. 1e-6 threshold at 1586 m/s in the exact fan. Du/Dt = 2c/((γ+1)t), max at the rear, 0 at the edge. Ledger to machine precision (5e-15). The numerical 1e-6 front sits *ahead* of the edge, not behind it (numerical artefact, claim 7).
- **P-A1b: partly failed.** "137.3 °C *whatever the inflow details*" held for every quiet-reservoir case and failed for the 1D uniform tube (73 °C). Stratification (first in hottest), 1/γ and 72.4 kJ held. Effusion held: 78.6 / 117.7 °C, monotone, end T₀ and p₀, no surplus. λ: the lead's 68 nm vs my 64.9–65.7 nm (definition-dependent, ~5%). "Fill time ≫ years" held (8.3 Myr).
- **P-A1c: held,** with one nuance: 6.4% of the front's collisional gain came from partners that started *ahead* of them, so "only from behind" is 94%, not 100%.
- **P-A1d: held:** 10.35 / 10.11 / 7.15 / 6.91 m, 760 mm, ≈ 8 cm (84.6 mm).
- **P-A4: held.** One exception: the DOP853 ledger in case (b) is 4.4e-12, above the 1e-12 target; the discrete-gradient integrator meets it (≤ 5.5e-14).

## My own failed predictions (START entry 10:11 and later)
- **P1:** the 1e-6 numerical front was predicted to *lag*; it leads. The "first non-empty cell" runs at ≈ 2875 m/s for every N, not at Δx/Δt.
- **P2:** one comparison at 1.2% (> 1%), at the fan head.
- **P5:** the uniform tube is −15.6%, not −2…−10% (the direction held).
- **(d) of the 10:37 entry:** the material-surface closure is 7.7e-3, not ≤ 1e-3.
- **P7 / 10:47 entry:** "approaches Euler from above" failed (the bulk front approaches from below). "q = 1e-3 turns over by c₀t = 800" failed (still rising).
- **Process note:** one header time was typed before reading the clock; corrected in the scratchpad.

## Open issues
- The Eulerian near-vacuum entropy error. It might be cured by reconstructing in entropy or characteristic variables; I did not try.
- The DSMC Euler limit of the thin front needs c₀t ≳ 1e4 λ. There is also a 0.8% dependence on particles per cell at q = 1e-2 (1.708 vs 1.722).
- κ = 0.3 cube case: Helmholtz sloshing has not damped by 0.25 s.
- References still "to verify": Toro and Landau–Lifshitz sections; Bird (1994); Périer's primary text; hemisphere size; maximal inspiratory pressure ≈ 100 cmH₂O (straw ≈ 1 m); μ_air; the ring self-inductance formula; Earth's field range; photospheric pressure.

## Re-run (from the project root, `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python experiments/k7/<script>`)
| script | runtime | outputs |
|---|---|---|
| sa1_euler_core.py (self-test) | 1 s | — |
| sa1_vacuum_front.py | 85 s | .json/.log, fig sa1_vacuum_front.png |
| sa1_vacuum_lagrange.py | 2 s | .json/.log, fig sa1_vacuum_lagrange.png |
| sa1_vacuum_forces.py | 21 s | .json/.log, fig sa1_vacuum_forces.png |
| sa1_cube_refill.py | 6 s | .json/.log, fig sa1_cube_refill.png |
| sa1_cube_euler.py | 78 s | .json/.log, fig sa1_cube_euler.png |
| sa1_dsmc.py | 26 s | .json/.log, fig sa1_dsmc.png |
| sa1_dsmc_long.py | 63 s | .json/.log |
| sa1_torricelli.py | 2 s | .json/.log, fig sa1_torricelli.png |
| sa1_maxwell_stress.py | 3 s | .json/.log, fig sa1_maxwell_stress.png |
| sa1_loops_ledger.py | 2 s | .json/.log, fig sa1_loops_ledger.png |
