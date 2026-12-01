# K7.sa2 report: A2 (Le Sage push gravity, universality) and A3 (voids, Λ)

**Status:** done. Three deterministic scripts (fixed seeds; the logs differ only in printed wall-clock times).

**Re-run** from the project root with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python …`:
- `experiments/k7/sa2_lesage.py`: 14 s. Writes `sa2_lesage_log.txt`, `sa2_lesage_results.json` and the figures `figures/k7/sa2_lesage_map.png` and `sa2_lesage_spheres.png`.
- `experiments/k7/sa2_voids.py`: 20 s. Writes `sa2_voids_log.txt`, `sa2_voids_results.json` and the figures `sa2_voids_evolution.png` and `sa2_voids_selfsimilar.png`.
- `experiments/k7/sa2_lambda.py`: 0.1 s. Writes `sa2_lambda_log.txt` and `sa2_lambda_results.json`.

## Plain-language summary
- **Push gravity (Le Sage).** "Gravity is a push from a flux of particles that bodies shade from each other" does give an exact 1/r² law.
  - But the shading has to destroy the particles' energy, so it heats every body.
  - The flux also brakes every moving body.
  - Pushing heating and braking down together needs strong absorption (κ ≥ 1.3·10⁵ m²/kg). Gravity is not measurably shielded, which demands κ ≤ 10⁻²³ m²/kg.
  - The two requirements miss each other by a factor of 10²⁸. Even if it worked, it would be a push from outside, not a pull of emptiness.
- **Universality.** Gravity pulls titanium and platinum alike to 3 parts in 10¹⁵. Vacuum-fluctuation forces depend on the material at the tens-of-percent level.
- **Voids.** Gravity makes an isolated empty region emptier, never fuller.
  - It pulls the rim matter *less* than the average, so it does not pull it back. Nothing pushes from inside the void.
  - A void is refilled only when it sits inside a bigger lump that collapses. The matter then falls toward the lump's mass, not into the emptiness.
- **Dark energy.** The one energy that fills every cube equally pushes things apart: 3.3·10⁻³⁶ m/s² per metre of separation. That is 2·10²⁵ times weaker than the pull of 1 kg at 1 m.

## Claims ledger
| # | claim | status | evidence |
|---|---|---|---|
| 1 | Isotropic flux (momentum intensity J, Pa/sr), absorption κ per kg. G = κ²J for thin bodies (exact 1/r²). Heating P/m = 2πGw/κ (w ≪ c) or 4πGc/κ (massless). Drag a = −(16π/3)(G/κw)·v. Orbit-decay time τ_d/2 with τ_d = 3κw/(16πG) | VERIFIED (derived; units checked in code; drag coefficient −4/3 by Galilean quadrature, −16π/3 with the exact Lorentz transform, both to 1e-6) | `sa2_lesage.py` |
| 2 | Heating × drag rate = (32π²/3)G²/κ², independent of w. Heat ≤ 47 TW/M_⊕ (7.9e-12 W/kg) and orbit decay ≥ 4.57 Gyr together need κ ≥ κ* = 1.31e5 m²/kg | VERIFIED (algebra) | log, fig `sa2_lesage_map.png` |
| 3 | Shielding bounds on κ:<br>• Earth not opaque: 9.4e-12 (3-layer Earth, central column 1.07e11 kg/m²)<br>• Laplace's 1e-7 (as reported by Poincaré): 9.4e-19<br>• lab: 4.3e-15<br>• LLR eclipse (Eckhardt 1990): 1e-22<br>• LLR Earth–Moon equivalence principle: **1.3e-23** (mine; 2σ of (−0.8 ± 1.3)e-13, with 1−m_eff/m = κ·3.08e10 kg/m² for Earth and κ·4.4e9 for the Moon) | bounds: ESTABLISHED (sources below). The LLR-EP conversion: NEW-OBSERVATION (simple; likely known, not found) | log |
| 4 | Gap: κ* / (best bound) = 1e28. At the best bound the heating × drag product is short by 1e56. A massless flux there heats at 2e22 W/kg and decays Earth's orbit in 5e-14 yr | VERIFIED | `sa2_lesage_results.json` |
| 5 | Partly elastic variants, with isotropic re-emission at speed βw: G ∝ (1−β), heating per unit G ×(1+β), drag per unit G ×1/(1−β). Fully elastic (β = 1): the re-emission exactly fills the shadow, so G = 0. Full absorption is the strongest version | VERIFIED (derived). ESTABLISHED in words: Maxwell 1875 (elastic gives no force); Poincaré 1908 (partial elasticity "would come to the same thing") | report §A2 |
| 6 | For two uniform spheres, the shadow force is **exactly** G·m₁,eff·m₂,eff/d² at every non-overlapping separation, with m_eff = (1/κ)∫(1−e^{−κΣ})dA. Self-shielding keeps 1/r² but breaks additivity and universality: m_eff/m depends on size and density | NEW-OBSERVATION. Proof (§A2) plus two independent Monte-Carlo estimators: \|MC − formula\| ≤ 0.11% (≤ 1.6σ) for d/R = 2.05–20 and κρR = 0, 0.1, 0.5. High confidence; may be known in the Le Sage literature | fig `sa2_lesage_spheres.png` |
| 7 | Poincaré's lower bound w ≥ 24·10¹⁷c is reproduced to a factor 2 (1.2·10¹⁸c) by claim 1 with Laplace's bound and τ_d = 9 Gyr. His heating figures (10²⁶ °/s; "10²⁰ × the Sun's output") are 1e6 below mine and inconsistent with each other by ~1e7 | VERIFIED (speed); heating not reconciled | log |
| 8 | MICROSCOPE η(Ti,Pt) = [−1.5 ± 2.3(stat) ± 1.5(syst)]·10⁻¹⁵, i.e. no violation at 2.7·10⁻¹⁵. Eöt-Wash η_⊕(Be–Ti) = (0.3 ± 1.8)·10⁻¹³, (Be–Al) = (−0.7 ± 1.3)·10⁻¹³. LLR Earth–Moon (−0.8 ± 1.3)·10⁻¹³ | ESTABLISHED (refs below) | — |
| 9 | Exact top-hat shell crossing in EdS: δ_lin = **−2.7172**, 1+δ = 0.2047, comoving radius ×1.6967, η = 3.4875, H_in/H = 4/3 exactly. The often-quoted −2.81 (Sheth & vdW 2004) is wrong: it is the value at their "η ≈ 3.53", which does not solve their own eq. A29 | VERIFIED (mpmath root; the N-shell code first crosses at a = 2.725 for δ₀ = −1, a 0.3% discreteness delay). Agrees with Jennings, Li & Hu 2013 (arXiv:1304.6087, App. A: η_sc = 3.488, 0.2047, 1.697, −2.717, "a correction to … Sheth & van de Weygaert (2004)"; found after computing). SvdW = arXiv:astro-ph/0311260, App. A | `sa2_voids_log.txt` |
| 10 | Interior expansion H_in/H = 1 + g/3 with g = −dln(1+δ)/dln\|δ_lin\| = (9/2)(sinh η − η)sinh η/(cosh η−1)² − 3. It rises monotonically from 1 to 3/2 (empty limit) | VERIFIED (analytic; N-shell gives 1.4998 at a = 300) | log |
| 11 | Shells cross only where the enclosed linear deficit falls more steeply than q⁻². Crossing needs s = −dln\|Δ\|/dln q > 2 (s·g/3 = 1 with g < 3/2) | VERIFIED (derived). Fits FG84's steep/gentle distinction; their exact threshold: to verify | — |
| 12 | Sign test, isolated voids (top-hat, Gaussian, compensated):<br>• density inside comoving r = 0.5 falls monotonically over 25 snapshots to a = 300, reaching 3e-4, 1e-4 and 1e-4 of the mean;<br>• peculiar acceleration is outward for 100% of shells inside the rim;<br>• total acceleration −GM(<r)/r² is inward for every shell at every time | VERIFIED | fig `sa2_voids_evolution.png` (d) |
| 13 | **A void inside a collapsing cloud is refilled.** Density inside r = 0.5 falls to 0.109 of the mean (a = 1.88), then rises to 18.6 (a = 1.90) and 174 (a = 2.16) as the cloud's wall falls through. "Gravity never refills a void" holds only for isolated voids. The refill is attraction toward present mass | VERIFIED (N-shell; stopped when radial orbits reach the centre). Process ESTABLISHED (void-in-cloud, Sheth & vdW 2004) | fig (d) |
| 14 | After shell crossing the uncompensated rim grows self-similarly in comoving radius as a^{1/3} (physical r ∝ t^{8/9}). Measured slopes: top-hat 0.346 (a = 30–300) and 0.341 (100–300); Gaussian 0.340 | VERIFIED to ~3% (still converging). Scaling from dimensional analysis | fig `sa2_voids_selfsimilar.png` |
| 15 | A compensated void does **not** freeze in comoving size: its rim grows as a^{0.20} (a = 100–300). This matches an energy-conserving EdS blast wave, R ∝ t^{4/5} | NEW-OBSERVATION (one run; low–medium confidence); comparison with Bertschinger 1985 to verify | fig `selfsimilar` |
| 16 | Λ = 3Ω_ΛH₀²/c² = 1.091e-52 m⁻². ρ + 3p/c² = −2ρ_Λ = −1.17e-26 kg/m³. r̈ = (Λc²/3)r with Λc²/3 = 3.27e-36 s⁻². At 1 m this is 4.9e-26 × the pull of 1 kg at 1 m. At 1 AU it is 8.2e-23 × the Sun's pull | VERIFIED (three equal forms, to 1e-12). Inputs ESTABLISHED (Planck 2018 VI, as K2) | `sa2_lambda_log.txt` |
| 17 | Zero-gravity radius (GM/(Ω_ΛH₀²))^{1/3}:<br>• 1 kg: 2.7e8 m (in an otherwise empty Λ universe)<br>• Sun: 111 pc<br>• 1e12 M_☉: 1.11 Mpc<br>• Local Group, 3.2–3.7e12 M_☉: 1.64–1.72 Mpc<br>Chernin et al. place the surface in the 1.1–1.6 Mpc gap with ρ_v = 0.72e-29 g/cm³. Their M = 0.9e12(R/Mpc)³ M_☉ is reproduced: 0.891e12 | VERIFIED (arithmetic). Literature ESTABLISHED (arXiv:0902.3871) | log |

## A2 — derivation notes, history, sources
- **Shadow.**
  - A thin body of mass M removes the fraction κΣ along each ray. The intensity deficit integrated over its solid angle, seen from distance r, is J·κM/r².
  - A second body of mass m absorbs κm of that net beam, so F = κ²J·mM/r².
  - Units: (m²/kg)²·(kg m⁻¹ s⁻² sr⁻¹)·sr = m³ kg⁻¹ s⁻² ✓.
  - Heating: 4πκJ·(T/p) per kg, where T/p = w/2 for slow particles and c for massless ones.
  - Drag: in the body's frame the oncoming flux is stronger. The force is −(4/3)σn m_p w v (Galilean), and the same −(16π/3)σJv/c holds for radiation once the mass increase from absorbed energy is included.
- **Proof of claim 6.**
  - For a sphere, the absorbed fraction 1−e^{−κΣ(b)} depends only on the impact parameter b. An Abel inversion therefore gives a spherically symmetric density ρ̃ whose column along every line is (1−e^{−κΣ})/κ.
  - The force is J·∫_lines(κΣ̃₁)(κΣ̃₂)·û, an identity between lines and pairs of points valid for disjoint bodies. It equals κ²J·∫∫ρ̃₁ρ̃₂ û/r² dV dV.
  - The shell theorem then gives G·m̃₁m̃₂/d² with m̃ = m_eff.
  - Consequence: Le Sage is tested by universality (equivalence-principle tests), not by the shape of the force law.
- **Maxwell 1875 ("Atom", Encyclopaedia Britannica 9th ed. vol. 3, pp. 38–47; I read the Wikisource transcription):**
  - Elastic corpuscles: "the explanation of gravitation … falls to the ground".
  - Inelastic corpuscles: "the amount of heat so generated would in a few seconds raise it, and in like manner the whole material universe, to a white heat".
  - The energy needed per pound is "at least millions of millions of foot-pounds per second".
  - Drag: the corpuscles would act "as a resisting medium" unless very fast.
  - Kelvin's escape (vortex corpuscles carrying energy away as vibration) does not explain why bodies stay at moderate temperatures.
- **Poincaré 1908 (*Science et Méthode*; read in Halsted's translation, *The Foundations of Science*, Science Press 1913, "The Theory of Lesage", pp. 517–520, on a Gutenberg mirror):**
  - Elastic corpuscles: "the compensation would be perfect".
  - Laplace showed attraction is weakened by "at most one ten-millionth part" through the Earth.
  - Following Darwin, he finds w ≥ 24·10¹⁷c, heating of "10²⁶ degrees a second", and "the earth could not long stand such a régime".
  - Imperfect elasticity gives "results [no] less fantastic". A light-wave version needs a speed of c, so its drag is "inadmissible".
  - Darwin 1905 (Proc. R. Soc. A 76, 387): cited by Poincaré; I did not read it (to verify).
- **Shielding bounds** (as quoted by Wikipedia, "Gravitational shielding"; the originals were not read):
  - Eckhardt, PRD 42, 2144 (1990): h ≲ 1e-22 m²/kg.
  - Williams, Turyshev & Boggs, IJMPD 18, 1129 (2009): h = (3 ± 5)e-22.
  - Unnikrishnan & Gillies, PRD 61, 101101 (2000): 4.3e-15.
  - Majorana's claimed coefficient (~7e-12 cm²/g): to verify.
  - In Le Sage, Majorana's h is exactly κ.
- **Other inputs.**
  - LLR equivalence principle: Williams, Turyshev & Boggs, CQG 29, 184004 (2012), arXiv:1203.2150 (abstract read).
  - Earth heat flow: 47 ± 2 TW, Davies & Davies, Solid Earth 1, 5 (2010) (abstract read).
  - Age of the solar system: 4.57 Gyr, reference to verify.
  - Earth model: a 3-layer approximation to PREM. The layer densities are my approximations and the mantle density is fixed by M_⊕; Dziewonski & Anderson 1981 to verify. The uniform-Earth values are also logged.

## A2.2 — universality (literature; the Casimir numbers are sa3's)
- **Gravity.**
  - Touboul et al., PRL 129, 121102 (2022), arXiv:2209.15487 (abstract and records read): η(Ti,Pt) as in claim 8. The reference Pt–Pt pair gave a null result with a statistical error of 1.1e-15.
  - Wagner, Schlamminger, Gundlach & Adelberger, CQG 29, 184002 (2012), arXiv:1207.2442, Table 3 (read).
  - Schlamminger et al., PRL 100, 041101 (2008): the Be–Ti result. Its η is the Table 3 value above.
- **Vacuum-fluctuation forces** depend on each body's polarisability and dielectric function, and the power law depends on the geometry:
  - plates: pressure ∝ 1/d⁴;
  - atom–wall potential: 1/d³ (non-retarded) to 1/d⁴ (retarded);
  - atom–atom potential: London 1/r⁶ to Casimir–Polder 1/r⁷.
  - These are textbook results (Casimir & Polder 1948; exact reference to verify).
  - sa3 finds Au vs Si Casimir differences of 20–60% at 1 µm (an "η" of 0.2–0.6), against gravity's ≤ 3e-15.
- **For Le Sage,** self-shielding produces an η ∝ κ(ρL)_body. MICROSCOPE's cm-size masses then bound κ only at ~1e-16–1e-17 m²/kg (test-mass geometry not checked), far weaker than LLR.

## A3 — voids and Λ: method and caveats
- **Exact model.** Shells with E = −(10/27)q²Δ_L (units t₀ = 1, a = t^{2/3}, GM = (2/9)q³) follow the cycloid or hyperbolic parametric solution. Background refs (titles/abstracts read): Bertschinger 1985, ApJS 58, 1 (holes; thin dense shell); Fillmore & Goldreich 1984, ApJ 281 (voids; steep → shells, gentle → smooth; pages to verify).
- **N-shell code.**
  - 6000–12000 shells. Each shell feels −G[M_inside + ½m_self]/r², re-sorted at every force call, which is exact for spherical symmetry including after crossing.
  - KDK leapfrog with dt = 5e-4·t. Before crossing the error is 4e-5 in r and scales as eps² (checked with 2e-3, 1e-3 and 5e-4).
  - Profiles (Δ_L = mean linear contrast inside q at a = 1):
    - top-hat δ₀ = −1;
    - Gaussian (local δ = −3e^{−q²});
    - compensated (Δ = −3e^{−q²}; it has an overdense ridge);
    - void-in-cloud (Δ = −4e^{−q²} + 1.2e^{−(q/4)²}).
- **Rim density.**
  - Just outside the top-hat edge before crossing, 1+δ = (1+δ_in)/(1−g): 1.20, 2.38, 7.3 and 90 at δ_lin = −1, −2, −2.5 and −2.7. It diverges at crossing.
  - After crossing the rim is a caustic. Its binned peak (≈ 4–22 ρ̄ for comoving bins 0.013–0.016 wide) depends on the resolution and should not be quoted as a physical number.
- **"Negative mass", the Jeans-swindle caveat.**
  - A void has positive mass. Every shell is pulled inward (claim 12).
  - It behaves like a negative mass −|ΔM| only *relative to the Hubble flow*. The peculiar field obeys ∇²φ = 4πGa²ρ̄δ, sourced by the density *difference*.
  - Dropping the mean density from Poisson's equation is inconsistent in a static infinite medium (the Jeans swindle). In an expanding background it is legitimate, because the mean density is spent on ä/a in the Friedmann equation (discussion e.g. Kiessling 2003: to verify).
  - Also, the matter *outside* a spherical void exerts no net force on it (shell theorem). The outward drift is purely "less inward pull from inside".
- **Same arrow as K1 H5.** Under gravity, contrasts grow in both directions: lumps clump (K1 H5) and holes empty.
- **Dipole Repeller** (Hoffman, Pomarède, Tully & Courtois, Nature Astronomy 1, 0036 (2017), arXiv:1702.02483; abstract read):
  - In the Cosmicflows-2 Wiener-filtered velocity field, the local flow is dominated by one attractor (associated with Shapley) and one previously unidentified repeller.
  - The repeller is predicted to be associated with a void, and the bulk flow is aligned with it. Abstract: "the bulk flow is aligned with the repeller at a distance of 16,000 ± 4,500 km s⁻¹" (distance in velocity units).
  - The Univ. Hawaiʻi press release attributes our motion roughly equally to attraction by overdensities and "lack of attraction" by the underdensity. That is the same relative-repulsion caveat.
- **Λ caveat.**
  - The "push" is the ρ + 3p/c² < 0 source term in the acceleration (Raychaudhuri/Friedmann) equation. It acts as a relative (tidal) acceleration between *any* two test bodies, ∝ their separation and independent of their masses.
  - It is not a force between two objects.
  - K2 link: a comoving cube's Λ energy grows ∝ a³ while doing −p dV work (K2 claim 24). The filler that is equal everywhere does nothing to "equalise"; it only stretches.

## The lead's A2/A3 predictions, scored
- **G = κ²J, P/m = 4πGc/κ or 2πGw/κ, drag (16π/3)Gv/(κw): held exactly.**
  - Opacity bound 1.4e-11: held for a uniform Earth (1.42e-11); the 3-layer Earth gives 9.4e-12.
  - P/m ≥ 1.8e10 W/kg: held (1.77e10 uniform; 2.7e10 for the 3-layer Earth).
  - "21 orders" above Earth's heat flow: held (3.4e21).
  - τ_d ≤ 0.12 yr: held (0.121 yr for a uniform Earth).
  - κ* ≈ 9e4 and "6e15 × the opacity bound": held to a factor 1.5. I get 1.3e5 and 1.4e16 because I require orbit decay τ_d/2 ≥ 4.57 Gyr.
  - The lead's window statement used only the opacity bound. The real gap (LLR) is 10²⁸ in κ.
- **Eötvös "≲ 1e-15": held in order of magnitude.** The actual 1σ bound is 2.7e-15.
- **Voids:**
  - **δ_lin = −2.81 ± 0.02: FAILED.** The value is −2.717, 4.7 of the stated σ away; the predicted number was a literature error.
  - δ = −0.80 ± 0.01: held (−0.795).
  - ×1.71 ± 0.02: held (1.697).
  - H_in > H, → 1.5H: held (4/3 at crossing).
  - "δ decreases monotonically (gravity never refills)": held for isolated voids; **FAILED for a void-in-cloud** (claim 13).
- **Λ = 1.09e-52, a = 3.27e-36 m/s², Sun's zero-gravity radius 111 pc: held.**

## My failed predictions
- P5: δ_lin = −2.81 (it is −2.717) and ×1.71 (it is 1.697). I had copied the literature value.
- P5: "a compensated void freezes in comoving size". It does not: its rim grows as a^{0.20}.
- **Held:** P1 (all formulas); P2 (elastic variants); P3 (gap ≥ 26 orders; it is 28); P4 (two spheres within 2%; the formula is in fact exact); P5's H_in/H = 1.33 (exactly 4/3); P6 (void-in-cloud refills); P7 (Λ numbers; Local Group 1.64–1.72 Mpc with Planck values vs observed gap 1.1–1.6 Mpc).

## Open issues / deferred
- **N-body cross-check of the voids:** not done. The spherical shell code is exact for the problem posed, and an N-body run would test only asphericity. Deferred as not cheap relative to its value.
- **Void-in-cloud:** stopped when radial orbits reach the centre. Halo formation would need angular momentum, and it is not needed for the sign test.
- **Compensated slope 1/5:** needs a check against Bertschinger 1985 (collisionless vs gas) and a longer run.
- **Not reconciled:** Poincaré's heating numbers.
- **Originals not read:** Eckhardt 1990, Majorana, Darwin 1905 and Kiessling 2003 (marked "to verify"). Also check the Schlamminger 2008 η in the PRL itself.
- **ΛCDM shell crossing:** JLH 2013 give δ_v = −2.731 in ΛCDM; not recomputed here.
