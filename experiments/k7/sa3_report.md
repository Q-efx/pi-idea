# K7.sa3: real-wall Casimir (Lifshitz, gold, 293 K) and Casimir vs gravity
Status: done (B2.1–B2.4 and the Casimir side of A2). Own Lifshitz code, validated to ≤ 1e-11. Literature was checked by web search, and the sources are listed at the end.

## Plain-language summary
- Between two real gold plates at room temperature, the pull is about half the ideal-mirror value at 0.1 µm (0.43–0.44) and about 0.76–0.90 of it at 1 µm. Beyond about 8 µm it is mostly a classical *thermal* effect that grows relative to the ideal law. The two textbook models for gold (Drude and plasma) differ by up to a factor of 2. This is exactly what the Decca and Sushkov experiments disagree about.
- The force needs the walls. It falls to zero as the walls become transparent (∝ χ₁χ₂) or lose their electrons (∝ ħω_p/d³). It is carried almost entirely by frequencies the walls can reflect. The materials set its sign: identical walls always attract, and suitable unlike walls with a liquid between them repel.
- "The outside pushes harder" and "the gap is under tension" are the same arithmetic, differing by a constant that cancels. "Emptiness pulls" is not a fair description: what attracts are the walls, through the field between them.
- Two 1 cm gold spheres: their gravity beats their Casimir attraction once the gap exceeds 0.20 µm. For 1 mm gold plates the crossover is 10.7 µm (Drude) or 13.5 µm (plasma). Casimir depends on the material at the 10–85% level (Au vs Si); gravity does not, to 10⁻¹⁵.

## Claims ledger (T = 293 K, ω_p = 9.0 eV, γ = 35 meV; P_id = −π²ħc/(240d⁴); P < 0 is attraction)
| # | claim | status | evidence |
|---|---|---|---|
| 1 | The Lifshitz code reproduces the ideal limit: −Pd⁴/ħc = 0.041123351671 = π²/240 (relative error 2e-16); F matches −π²ħc/720d³ to 1e-9 | VERIFIED | `sa3_validate.py` V1 |
| 2 | Ideal metal at 293 K: Matsubara+quadrature equals an independent image×Matsubara double sum (derived here; n-sums in closed form) to ≤ 4e-16 for d = 0.05–100 µm. It equals the low-T form −π²ħc/240d⁴ − π²(k_BT)⁴/45(ħc)³ to 2e-16 (d ≤ 0.3 µm) and the classical form −ζ(3)k_BT/(4πd³) to 3e-5 at 10 µm (2e-16 at ≥ 30 µm) | VERIFIED. The asymptotic forms are ESTABLISHED (Brown & Maclay 1969 treat finite T; exact equation numbers to verify) | V2 |
| 3 | The low-T thermal term for ideal plates is exactly minus the black-body radiation pressure p_bb = u/3 outside: a literal outside push by thermal photons | VERIFIED (arithmetic + V2) | V2 |
| 4 | T → 0: the sum becomes the integral (ideal follows (16/3)(d/λ_T)⁴; plasma to 2e-11 at 1 K). Drude converges only slowly (−1.1% at 30 K, −1e-4 at 1 K, d = 1 µm), because its TE n = 0 term is absent at every T > 0 | VERIFIED. The link to the Nernst-theorem debate is to verify | V3 |
| 5 | Plasma, T = 0: P/P_id = 1 − 16δ/3d + 24δ²/d² − 87(δ/d)³, δ = c/ω_p = 21.9 nm (the first two coefficients are recalled from the literature, to verify; the third is fitted here) | VERIFIED numerically | V4 |
| 6 | Convergence: Matsubara cut ycut 60/80/100 and two quadrature rules agree to ≤ 1e-8 (10 nm) and ≤ 2e-11 (≥ 0.1 µm). P = −dF/dd to ≤ 7e-7. With a non-dispersive medium in the gap, P_id/√ε₃ is exact to 1e-10 | VERIFIED | V5, V6, V8 |
| 7 | P/P_id at 293 K: **0.1 µm**: plasma 0.4425, Drude 0.4333 (−5.75 / −5.63 Pa). **1 µm**: plasma 0.8956, Drude 0.7591 (−1.164 / −0.987 mPa). **10 µm**: plasma 2.957, Drude 1.488. At T = 0 the values are 0.4425/0.4366, 0.8937/0.8777 and 0.9884/0.9769 | VERIFIED | `sa3_gold.txt`; Fig. `figures/k7/sa3_ratio.png`; `sa3_pressure_table.csv` |
| 8 | Thermal regime (d ≳ λ_T = ħc/k_BT = 7.815 µm): the n = 0 term with r = 1 gives ζ(3)k_BT/(8πd³) per polarisation. Plasma keeps TE and TM, so −ζ(3)k_BT/(4πd³)·(1 − 3δ/d); computed 0.99350 vs 0.99342 at 10 µm. Drude has r_TE(0) = 0 (εξ² → 0), so only TM survives: exactly half (1.00005 at 10 µm, 1.000000 at ≥ 15 µm). No ħ appears: this is a classical thermal force | VERIFIED; ESTABLISHED (e.g. Sushkov et al. quote ζ(3)/8 and ζ(3)/4 RkT/d²) | `sa3_gold.txt` |
| 9 | The Drude–plasma difference is almost entirely the plasma TE n = 0 term: at 1 µm −13.65% of P_id, of which −13.08% is TE₀ and −0.56% comes from n ≥ 1. At 0.1 µm: −0.91% = −0.51% (TE₀) − 0.41%. At 10 µm: −146.9% = TE₀. TM n = 0 is identical in both models | VERIFIED | `sa3_gold.txt` |
| 10 | The Drude ratio is non-monotonic, with a minimum of ≈ 0.64·P_id near 3 µm | VERIFIED; NEW-OBSERVATION, low novelty (surely in the literature) | Fig. `sa3_ratio.png` |
| 11 | Decca range (160–750 nm): predicted (P_p − P_D)/P_p = 3.1% → 11.6% (ΔP = 34 → 0.41 mPa). The Drude thermal change is −9.9% of P_D(0), which is 11.0% of P_D(293 K), at 750 nm, and 15.6% at 1 µm. This matches Decca's "11% at 750 nm, up to 16% at ≤ 1 µm" if their ratio is relative to P(T) (definition inferred) | VERIFIED (pure models); the comparison is literature | `sa3_gold.txt`; Fig. `sa3_experiments.png` |
| 12 | Sushkov range (0.7–7 µm, R = 15.6 cm, PFA): F_p/F_D = 1.19 → 1.99. Their fitted patch force πε₀RV²/d (V = 5.4 mV) is 0.19·F_D at 0.7 µm and 9.3·F_D at 7 µm, and exceeds the Drude Casimir force beyond 1.6 µm | VERIFIED (arithmetic from their fit parameters) | same |
| 13 | Identical walls attract at every gap (R = r² ≥ 0 term by term; max P on 41 gaps from 10 nm to 1 mm is < 0) | VERIFIED; ESTABLISHED in general by Kenneth & Klich, PRL 97, 160401 (2006) | `sa3_walls.txt` W5 |
| 14 | The sign belongs to the materials. A TOY Au(Drude) \| bromobenzene-like \| silica-like system (ε ordering Au > Br > SiO₂ below 4.34 eV) repels over the whole 2 nm–5 µm range, with \|P\| = 5.6% of the Au\|Br\|Au attraction at 100 nm. Au\|Br\|Au, SiO₂\|Br\|SiO₂ and Au\|vac\|SiO₂ attract | VERIFIED for the toy only; the phenomenon is ESTABLISHED (Munday, Capasso & Parsegian, Nature 457, 170 (2009)) | W5; Fig. `figures/k7/sa3_sign.png` |
| 15 | Dilute walls ε = 1 + χ: −Pd⁴/(ħcχ²) → 23/(640π²) = 0.0036412 (computed 0.0036408 at χ = 1e-4, deviation ∝ χ). This is the pairwise sum of Casimir–Polder 1/r⁷ forces (derived in the report: ∫∫ over two half-spaces, χ = 4πNα) | VERIFIED; CP law ESTABLISHED (Casimir & Polder, Phys. Rev. 73, 360 (1948)) | W1; Fig. `figures/k7/sa3_walls.png` |
| 16 | Plasma walls with ω_p → 0 at d = 1 µm, T = 0: P → −0.007810 ħω_p/d³ (non-retarded surface-plasmon limit, derived: −(ħ/8π²d³)∫dξ Li₃(Δ²)); P/P_nr = 1.0000 at ω_p ≤ 1 meV | VERIFIED | W2 |
| 17 | At 293 K the *local* conductor models keep the TM n = 0 term (0.1488·P_id at 1 µm) for any ω_p > 0, because ε(0) = ∞ for any carrier density. This is an artefact of local response at vanishing carrier density (Debye screening ignored), not a vacuum force; it still needs conducting walls | VERIFIED (numerics); interpretation SPECULATIVE-to-ESTABLISHED (literature on drifting/Debye carriers to verify) | W2 |
| 18 | Which modes carry the force: at d ≥ 0.1 µm, ≥ 99.99% of P comes from ξ < ω_p (94% at 10 nm). Modes the walls cannot reflect contribute nothing: the walls supply the cutoff | VERIFIED | W3 |
| 19 | Bookkeeping (i) = (ii): zero-point radiation pressure of the modes inside vs outside ideal plates with cutoff f(λω). Both are ∝ λ⁻⁴ (2.5e8 × \|P_C\| at λ = d/100), and p_in − p_out → −π²ħc/240d⁴ with error ∝ λ² for exponential and Gaussian cutoffs. Subtracting the common p_out gives reading (ii): a gap tension, outside 0 | VERIFIED; (ii) ESTABLISHED (Brown & Maclay, Phys. Rev. 184, 1272 (1969); their explicit T_μν values to verify) | W4 |
| 20 | Spheres R = 1 cm (Au, M = 80.84 g, F_g = 1.0905e-9 N): gravity wins for d > 0.2014 µm (Drude) / 0.2056 µm (plasma); ideal PFA alone gives 0.2320 µm. R = 0.5 cm: 0.420 / 0.437 µm (≈ 1/R). PFA error ~ d/R ≈ 2e-5, negligible | VERIFIED (PFA, R_eff = R/2) | `sa3_gravity.txt`; Fig. `figures/k7/sa3_gravity.png` |
| 21 | 1 mm plates (σ = 19.3 kg/m², 2πGσ² = 1.5621e-7 Pa): gravity wins for d > 10.739 µm (Drude) / 13.509 µm (plasma), against 9.551 µm from the T = 0 ideal law. Both sit in the classical regime: d_x = (ζ(3)k_BT/(4π·2πGσ²))^{1/3} for plasma and 2^{-1/3} times that for Drude. **Where gravity takes over depends on the disputed material model; gravity itself does not** | VERIFIED | same |
| 22 | Second materials. Spheres R = 1 cm: Al 0.787/0.843 µm (Drude/plasma), Si 0.643 µm. Plates: Al 39.9/50.2 µm, Si 38.3 µm | VERIFIED | same |
| 23 | "Casimir Eötvös parameter" (gold source; equal-mass, equal-area test plates): η(Au vs Si) = 0.28–0.30 at 0.1 µm, 0.49/0.64 at 1 µm, and → 0.2123/0.8488 (Drude/plasma) at d ≫ λ_T (analytic: Li₃(0.8446)/ζ(3) = 0.808). η(Au vs Al) = 0.06 at 0.1 µm and 0.011 at 1 µm, then → 0 exponentially (Drude: all local conductors share r_TM(0) = 1, r_TE(0) = 0) or as ≈ 7 nm/d (plasma). Gravity: \|η\| ≲ 1e-15 (MICROSCOPE 2022, quoted, to verify; sa2 checks it) | VERIFIED (numbers); NEW-OBSERVATION, moderate confidence, framing only: the thermal Casimir force is "universal among conductors" but tells conductors from dielectrics | `sa3_eotvos_table.csv`, Fig. `sa3_gravity.png` (c) |
| 24 | Unlike gravity (∝ mass), the Casimir force scales with facing area and the material response, not with mass. Any "η" for it depends on the chosen shapes (equal-mass Si vs Au spheres: η = 0.003–0.66, with an accidental near-zero at 1 µm for plasma) | VERIFIED; ESTABLISHED in substance | same |
| 25 | Atoms: London C₆/r⁶ (material-dependent C₆) becomes retarded Casimir–Polder U = −23ħcα₁α₂/(4πr⁷) (α in volume units), still ∝ the product of the two polarisabilities | ESTABLISHED (Casimir & Polder 1948); the dilute-wall limit of claim 15 is its pairwise sum | W1 |

## B2.2 controversy (reported, not adjudicated)
- **Decca, López, Fischbach, Klimchitskaya, Krause & Mostepanenko**, PRD 75, 077101 (2007), arXiv:hep-ph/0703290. Micromechanical torsional oscillator; sphere R = 151.3 µm; plate pressure from the dynamic PFA method over 160–750 nm. Claimed: the Drude approach is excluded at 95% confidence over 160–750 nm (99% at 160–700, 99.9% at 210–620), and the total relative error runs from 0.19% (160 nm) to 9.0% (750 nm). Consistent with the plasma (impedance) approach; also Annals Phys. 318, 37 (2005), arXiv:quant-ph/0503105. The EPJ C 51, 963 (2007) abstract states 99.9% exclusion at 210–620 nm. The predicted difference here is 3.1–11.6%, above their stated error at both ends.
- **Sushkov, Kim, Dalvit & Lamoreaux**, Nat. Phys. 7, 230 (2011), arXiv:1011.5219. Torsion pendulum; lens R = 15.6 cm; 0.7–7 µm. Fit: Casimir + πε₀RV²_rms/d (V_rms = 5.4 mV) + constant. Results: Drude at 300 K χ² = 1.04, plasma at 300 K 32, Drude at T = 0 23, plasma at T = 0 43, so "plasma excluded". Our numbers show why this is delicate: the fitted electrostatic term is larger than the Casimir force over most of the range (claim 12).
- **Critique:** Klimchitskaya, Bordag, Fischbach, Krause & Mostepanenko, IJMPA 26, 3918 (2011), arXiv:1108.5696. They argue the errors are underestimated, the data above 3 µm favour plasma, and the PFA formulation is inadequate. Not judged here.

## B2.4 interpretation (for H0)
Three descriptions give one number:
- (i) every mode pushes on every face, and the walls' presence makes the inside push slightly less (W4);
- (ii) after subtracting free space, the gap holds negative energy density and a negative zz-stress (tension), while outside is zero (Brown–Maclay);
- (iii) retarded van der Waals forces between the walls' fluctuating charges. This is Lifshitz / Schwinger–DeRaad–Milton source theory (Ann. Phys. 115, 1 (1978)) and Jaffe, PRD 72, 021301 (2005), hep-th/0503158, who argues Casimir forces are computable without zero-point energy and vanish as α → 0.

(i) and (ii) differ by one stress constant, equal on both sides of each plate. No force measurement can tell them apart; only gravity sees an absolute level, and that level is unsolved (K2 #29). Claims 15–18 favour the "present things" reading: no walls, no force, and the walls decide the sign and which frequencies count.

**Verdict:** "emptiness pulls" is not fair. "The gap is at lower pressure than outside" is fair, in the same sense as Torricelli's tube: a difference relative to the surroundings. H0 survives for Casimir, with the honest caveat that in bookkeeping (ii) the renormalised gap stress is literally a tension.

## Predictions scored
**Lead (K7 START).**
- P-B2: at 0.1 µm, plasma 0.47 ± 0.05 HELD (0.4425); D/p 0.98 ± 0.01 HELD (0.979).
- At 1 µm: plasma 0.90 ± 0.03 HELD (0.896); Drude 0.76 ± 0.03 HELD (0.759). "Missing TE n = 0 = 14.9%" is PARTLY right: that is the ideal-metal value; for gold the TE₀ term is 13.1% and the total gap 13.65%.
- At 10 µm: plasma 2.95 ± 0.05 HELD (2.957); Drude 1.48 ± 0.03 HELD (1.488).
- "Identical bodies attract" HELD.
- P-A2: M = 0.081 kg HELD; spheres 0.20 ± 0.03 µm HELD (0.201/0.206), ideal PFA 0.23 HELD (0.232); plates 2πGσ² = 1.56e-7 HELD, 13.5/10.7 µm HELD (13.51/10.74). "Au vs another material differs at O(10–100%)" HELD for Au–Si (28–85% at d ≥ 0.1 µm) but FAILS for metal pairs at large d (Au–Al → 0).
- P-H0 (Casimir part): the two readings are equivalent bookkeeping, and the material dependence points to the walls: HELD (claims 15–19).

**Mine (failed):**
- (1) plasma 0.49 ± 0.04 at 0.1 µm (got 0.4425: the small-δ expansion is useless at δ/d = 0.22);
- (2) Sushkov F_p/F_D at 7 µm 1.85 ± 0.1 (got 1.987);
- (3) a sign change of the toy repulsion at ≈ 5–16 nm (none down to 2 nm: the low-frequency Au contrast dominates);
- (4) Si sphere crossover 0.75 ± 0.08 µm (got 0.643);
- (5) Drude/plasma sphere crossovers "within 1%" (they differ by 2.0%);
- (6) η(Au, Si) plasma at 1 µm in 0.2–0.6 (got 0.637).

All other predictions held, including 1 µm and 10 µm gold, the Decca 750 nm thermal effect, the patch crossover, the Au plates and Al crossovers, and the η limits.

## Limitations / open issues
- Pure Drude/plasma ε without interband terms. Against the Lambrecht–Reynaud optical-data T = 0 η_F (0.48, 0.81, 0.96 at 0.1, 0.5, 3 µm) the plasma values are 0.4425, 0.806, 0.962: −8% at 0.1 µm, < 1% at ≥ 0.5 µm. Below ~0.2 µm, use tabulated data.
- Other simplifications: half-spaces (thin films not treated), no roughness, no patches in our own numbers, local response only, intrinsic-Si oscillator (doped Si would change η at large d), PFA for spheres.
- The toy bromobenzene/silica permittivities (and their 3.8 / 5.4 / n values) are from memory and labelled toy. Real IR resonances and ionic screening of the n = 0 term are omitted.
- MICROSCOPE η is quoted, not checked here (sa2 checks it). Exact equation numbers in Bordag et al. (OUP 2009) and in Brown–Maclay are to verify.

## References checked (web, 2026-12-01; what was read)
- Lambrecht & Reynaud, EPJ D 8, 309 (2000), arXiv:quant-ph/9907105 (ar5iv): Au ω_p = 9.0 eV (solid-state), γ = 35 meV (fit to Palik); Al 11.5 eV / 50 meV; the η_F/η_E table.
- Pirozhenko & Lambrecht, PRA 77, 013811 (2008), arXiv:0801.3392, eq. 6 (ar5iv): Si ε∞ = 1.035, ε₀ = 11.87, ω₀ = 6.6e15 rad/s (attributed to Bergström 1997).
- Decca et al. PRD 75, 077101 (ar5iv text), EPJ C 51, 963 and Annals 318, 37 (abstracts).
- Sushkov et al. (ar5iv text); Klimchitskaya et al. 2011 (abstract); Kenneth & Klich (arXiv:quant-ph/0601011 listing); Munday et al. (Harvard/Nature listing).
- Jaffe (arXiv listing); Brown & Maclay (bibliographic and abstract only); Casimir & Polder (citation lists); Schwinger–DeRaad–Milton (INSPIRE abstract).
- ρ_Au = 19.3 g/cm³ (RSC periodic table, HyperPhysics; CRC 19.28–19.32 second-hand). ρ_Si = 2.33, ρ_Al = 2.70 are to verify (used only for the sphere crossovers of claim 22).

## Re-run (from the project root, single-threaded; total ≈ 25 s, ≤ 150 MB)
```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k7/sa3_validate.py   # 1.7 s -> sa3_validate.txt
.venv/bin/python experiments/k7/sa3_gold.py       # 12 s  -> sa3_gold.txt/.json, sa3_pressure_table.csv, sa3_full_table.csv, figs sa3_ratio, sa3_experiments
.venv/bin/python experiments/k7/sa3_walls.py      # 5 s   -> sa3_walls.txt/.json, figs sa3_walls, sa3_sign
.venv/bin/python experiments/k7/sa3_gravity.py    # 5 s   -> sa3_gravity.txt/.json, sa3_eotvos_table.csv, fig sa3_gravity
```
Library: `experiments/k7/sa3_lifshitz.py` (materials, reflection coefficients, finite-T and T = 0 pressure and free energy).
