# K5 — The π ring: rings of circulating energy, Zitterbewegung and the g-factor — results
Status: done

## Plain-language summary (≤ 12 lines, for the user)
**Is the electron a tiny *Contact* ring?** Not literally. Your π matches the *size* of the electron's spin (ħ/2), though not its quantum nature.
1. For a ring of light-speed energy, "π of phase per trip" is arithmetically the same as "angular momentum ħ/2". So the π ring gets the spin's size right by construction, not by luck.
2. The magnetic moment is a separate question. With charge of one sign moving at most at light speed, a ring of radius ħ/(2mc) can never reach the electron's moment, whatever it is made of. The charge has to sit at least ħ/(mc) from the axis.
3. E5 forgot something: light does not go in a circle by itself. Relativity says whatever holds it (a "binder" under tension) carries at least half as much energy as the light, and at least as much if the binder is a string.
   - In that string limit the ring gets **both** spin ħ/2 and moment μ_B. Half the energy circulates (still turning π per trip), half sits in the string, and the radius is ħ/(mc).
   - This is one consistent toy, not something nature forces.
4. Dirac's equation shows a smeared cousin of this. In an electron at rest, charge and energy both swirl slowly around the spin axis, the charge twice as fast as the energy (in wide packets). That factor is g = 2. There is no light-speed ring inside.
5. The famous trembling (Zitterbewegung) has exactly the π-ring size ħ/(2mc), speed c and trip time πħ/mc², but only in states that mix in "negative-energy" parts; its perfect circle has zero total spin.
   - A real electron's *average* position does not tremble, and its magnetic moment does not come from trembling.
   - A position fuzz of ħ/(2mc) in each direction does remain, and hydrogen's spectrum sees it (the Darwin term).
6. Measurements: a g = 1 ring would erase hydrogen's 11 GHz fine-structure splitting, and it gets every measured moment wrong (electron and muon ×0.4994, proton ×0.18, neutron 0).

## Claims ledger
Units: λ̄_C = ħ/(mc) = 386.16 fm; R_π = ħ/(2mc) = λ̄_C/2 = 193.08 fm; μ_B = eħ/(2m). g ≡ 2Mμ/(qL) with M = total energy/c².

| # | claim | status | evidence (script / number / figure) |
|---|---|---|---|
| 1 | Free Dirac Zitterbewegung (ZB) at rest trembles at ω = 2mc²/ħ, period πħ/mc² = 4.0467e-21 s (= the π-ring trip time). A moving packet trembles at 2E_p0/ħ instead | ESTABLISHED (Schrödinger 1930; volume/pages to verify) + VERIFIED | zb/zb1d.py: peak 2.000–2.005; 2E_p0 to 1e-3 (p0 ≤ 3); verify_k5.py A: 1.995 (bin 0.016) |
| 2 | ZB amplitude, defined as the first-period half peak-to-peak of ⟨x⟩ after removing the drift, for a Gaussian with ψ†ψ of standard deviation σ: per momentum R_π·sin(θ − arctan p/mc)·(mc²/E_p)². R_π is only an upper limit (wide packet, equal ± mix, at rest). A = R_π sinθ (1 − 3/(8σ²)) for σ ≫ λ̄_C; A ≈ 1.11 (σ/λ̄_C) R_π for σ ≪ λ̄_C. (In 1D the equal-mix spinor at t = 0 is a v = +c eigenstate, so narrow packets mostly drift.) | VERIFIED | figures/k5/zb_1d_amp_vs_width.png. sa1: A/R_π = 0.056, 0.119, 0.488, 0.772, 0.936, 0.985, 0.997 at σ/λ̄_C = 0.05…10.8. My quadrature: 0.0556, 0.1193, 0.4878, 0.7724, 0.9358, 0.9853, 0.9968 |
| 3 | The trembling dies away by dephasing: envelope ∝ t^(−1/2) in 1D, t^(−1) in 2D, t^(−3/2) in 1D spin-up with p0 = 1 | VERIFIED | zb_1d_decay.png, slope −0.500 |
| 4 | A packet with only positive (or only negative) energy has no trembling of ⟨x⟩ | ESTABLISHED + VERIFIED | zb1d_checks: ⟨v⟩ constant to 1e-16 |
| 5 | 2D Dirac: the trembling is a circle (axis ratio 1.0003) of radius R_π·√(1−⟨σz⟩²) at speed c·√(1−⟨σz⟩²); the sign of m sets the sense. The literal π ring (R_π, c, period πħ/mc²) appears only for ⟨σz⟩ = 0, wide packets, transiently | VERIFIED | zb_2d_traj.png |
| 6 | 3D at rest, mixing a positive-energy part with spin ŝ_u and a negative-energy part with spin ŝ_w: same spins → trembling on a **line along the spin**; opposite spins → a circle ⊥ z, radius R_π√(1−⟨Σz⟩²), so the full-size circle has ⟨Σ⟩ = 0 and total J_z = 0; otherwise an ellipse whose normal is ∥ ŝ_u − ŝ_w for any weights | VERIFIED (analytic + 64³ grid + my exact 4×4 checks) | zb_3d_orbits.png; verify_k5.py B, B2 |
| 7 | "ZB is circular in the plane perpendicular to the spin" (Huang/Hestenes-type pictures), tested on the Dirac ⟨x⟩ trembling | REFUTED for spin = ⟨Σ⟩ (the spin part of the conserved J). Holds at equal weights if "spin" means ⟨βΣ⟩ = ⟨ψ̄Σψ⟩ (the spin tensor, closer to Hestenes' spin bivector); in hole language the w↓ part is a spin-up positron. Which meaning those authors intend: to verify | claim 6; B2: at weights 0.91/0.09 the normal stays ∥ ŝ_u − ŝ_w while ⟨βΣ⟩ turns |
| 8 | The magnetic moment follows ⟨βΣz⟩, not the trembling. Circular-ZB state (u↑ + w↓): μ = μ_B, total J_z = 0. Line-ZB state (u↑ + w↑): J_z = ½, μ = 0. Non-trembling positive-energy electron: μ = μ_B, J_z = ½ | VERIFIED | dirac3d/mixed.py: μ = 0.99505 μ_B and 0 (σ = 10); verify_k5.py B: ⟨βΣz⟩ = 1 and 0 |
| 9 | The ZB centroid circle (radius ħ/2mc at c) carries ½⟨r⟩×⟨cα⟩ = μ_B/2, exactly the E5 π-ring value. The true ½⟨r×cα⟩ = μ_B because ⟨r×α⟩ ≠ ⟨r⟩×⟨α⟩ | VERIFIED; NEW-OBSERVATION (link to E5; low significance, kinematic) | mixed.py: 0.496–0.497 μ_B; sa1: m⟨r⟩×⟨v⟩ = (ħ/2)⟨βΣ⟩ exactly at equal weights |
| 10 | H1 "ZB is the π ring": the geometry (size, speed, period) is right for one special ± superposition; the picture is wrong for the electron's spin and moment. The R_π *scale* survives as the size of the operator-level position fuzz (claim 27) | REFUTED as an electron model; VERIFIED as geometry | claims 2–9, 27 |
| 11 | An equal ± superposition first becomes orthogonal at πħ/(2mc²) = half the ZB period, saturating the Mandelstam–Tamm bound. Packets: t*/(π/2) = 0.99875 (σ = 10), 0.903 (σ = 1) | VERIFIED (sa1; agrees with K4 H6) | zb/crosslink.py, zb_crosslink.png |
| 12 | If the charge current is everywhere proportional to the energy flux, j = (q/E)·S, then g = 1 exactly, for any shape, radius, speed or relativistic rotation (two-line identity) | ESTABLISHED (classical gyromagnetic ratio) + VERIFIED (sympy) | rings/a1_a2_general_g.py |
| 13 | Self-fields of the charged light-speed π ring are O(α): Coulomb 1.46%, magnetic 1.00%, field angular momentum 2.0% of ħ/2 (wire radius = r_e); 12–24% even at the Planck length. They cannot make the factor 2 | VERIFIED (closed forms; field quadrature to 1e-4; my analytic identity L_field = 2U_B R/c) | rings/a3_self_fields.py, rings_self_fields.png |
| 14 | A ring of charged matter held only by its own hoop tension has τ0 = (v/c)²ε0 and **g = 1 + v²/c²**: its energy moves at v/(1+v²/c²) while the charge moves at v. g → 2 as v → c, but v = c itself is only a limit, not a solution; O(α) self-fields neglected | VERIFIED (sa2 + my sympy; the reviewer re-derived it); NEW-OBSERVATION for us (moderately sure; may be known) | rings/a4_stresses.py, rings_g_vs_speed.png; verify_k5.py D |
| 15 | Light-speed energy E_n held by a static, uncharged binder: von Laue (∫T^ij = 0) plus the dominant energy condition give binder energy ≥ E_n for a string (g ≥ 2; = 2 when tension = energy density) and ≥ E_n/2 for a membrane (g ≥ 3/2). EM fields cannot be the binder (their stress has positive trace) | ESTABLISHED tool (von Laue / relativistic virial theorem) + NEW-OBSERVATION application. The string with tension = energy density is already used by Lynden-Bell, PRD 70, 105017 (2004) | rings/a4_stresses.py |
| 16 | For any light-speed ring, phase per trip of the circulating energy = 2πL/ħ (just L = E r/c rewritten). So "π per trip" ⇔ L = ħ/2, and phase per trip of the *total* energy = π·g. This matches the spin's size, not its two-valued quantum nature | VERIFIED (identity) | verify_k5.py G; K4 found the same identity |
| 17 | Moment bound: with charge of one sign, every carrier at v ≤ c, and μ = ½∫r×j, we get μ ≤ (ec/2)⟨r_⊥⟩. So μ_e = 1.00116 μ_B needs ⟨r_⊥⟩ ≥ 1.00116 λ̄_C = 2.0023 R_π, and the π ring saturates its own bound at μ_B/2. Holds for the one-particle Dirac current (ρ ≥ 0 and the current's size never exceeds cρ); not a QFT statement | VERIFIED (elementary inequality); NEW-OBSERVATION in this use, likely known | constraint_map.py; Dirac packets use ≤ 72.1% of the bound (σ = 0.26 λ̄_C) |
| 18 | H4 solution set: a light ring with a string binder, charge riding on the light, fits L = ħ/2 **and** μ = μ_e only at circulating fraction f = 1/g = 0.49942 and radius 1.00116 λ̄_C; the circulating energy turns exactly π per trip. Other solutions need charge without energy (a charge ring at ≥ λ̄_C moving at c) or both signs of charge (Kerr–Newman-like) | VERIFIED (algebra); physical reading SPECULATIVE (a toy with assumed static binder and charge on the null part, not an electron model) | figures/k5/constraint_map.png |
| 19 | Kerr–Newman with the electron's M, Q, J: a = J/(Mc) = 1.930796e-13 m = R_π (automatic once J = ħ/2 and M = m); μ = Q·a·c (SI) = μ_B; g = 2 with **no** 0.116% anomaly. Naked: a/(GM/c²) = 2.85e44 | ESTABLISHED (g = 2: Carter, Phys. Rev. 174, 1559 (1968), quoted via Lynden-Bell 2004) + VERIFIED. As an electron model: SPECULATIVE / not accepted | rings/b_kerr_newman.py; verify_k5.py F |
| 20 | Kerr–Newman with G → 0 (Appell field): the equivalent source is a negatively charged disk σ = −Qa/[2π(a²−ρ²)^{3/2}] rotating rigidly at Ω = c/a, plus an infinitely charged positive rim moving at c. This fixes Q and μ only; M and J need a matter model (Lynden-Bell's disk + string gives g = 3.46). ⟨r_⊥⟩ is undefined for infinite ± charges, so the Kerr–Newman point in the constraint map is schematic | VERIFIED; matches Lynden-Bell (2004) | rings_kn_disk_source.png |
| 21 | Hestenes-type kinematics. Light-like circle with r = ħ/(2mc), ω = 2mc²/ħ: L = ħ/2, μ = μ_B/2 (g = 1). Same speed at the de Broglie frequency mc²/ħ: radius doubles, L = ħ, μ = μ_B (still g = 1). Switching the frequency (the brief's "factor 2 in I = e·f") moves between E5's two readings; it never produces g = 2 | VERIFIED (kinematics) | rings/c_hestenes.py; verify_k5.py G |
| 21b | Hestenes assumes exactly this circle: ω_e = 2m_e c²/ħ and λ_e = ħ/(2m_e c) (arXiv:0802.2728, eqs. 56, 58; Found. Phys. 20, 1213 (1990)) | ESTABLISHED (literature statement, eqs. 56/58 read verbatim via ar5iv) | — |
| 22 | In Hestenes (2008) the moment enters as (q/m_e)·S (eq. 141), i.e. g = 2 is assumed, not derived | SPECULATIVE (sa2's reading; I could not confirm it verbatim) | arXiv:0802.2728 |
| 23 | Dirac positive-energy spin-up packet at rest: charge and energy both circulate azimuthally. g = 2 is the ratio of the spin-term coefficients: ½∇×(ψ†βΣψ) in the Gordon current vs ¼∇×(ψ†Σψ) in the Belinfante momentum. Gaussian packets rotate rigidly with Ω_charge = ħ/(2mσ²) = 2Ω_energy for σ ≫ λ̄_C (ratio 1.993 at σ = 10); the rigidity is a property of the Gaussian. Bulk speeds ≪ c (0.05c at r = σ = 10λ̄_C) | ESTABLISHED in spirit (Gordon, Z. Phys. 50, 630 (1928); Belinfante, Physica 6, 887 (1939); Ohanian, Am. J. Phys. 54, 500 (1986)) + VERIFIED; rigid-rotation phrasing NEW-OBSERVATION for us | dirac3d/circulation.py, dirac_circulation.png |
| 24 | For that Gaussian packet μ_z/μ_B = ⅓⟨(2E+mc²)mc²/E²⟩ (0.225, 0.733, 0.950, 0.995 at σ = 0.2, 1, 3, 10 λ̄_C) and J_z = ħ/2 exactly; μ → μ_B only for σ ≫ λ̄_C | VERIFIED (3 routes by sa3 + my own grid: 0.7328, 0.9502, 0.9951, J_z = 0.50000) | dirac_mu_vs_width.png; verify_k5.py C |
| 25 | π ring applied to other particles, μ = qħ/(4M): 0.4994 × measured for e and μ, 0.179 for p, 0 for n (measured −1.913 μ_N); tau not measured | REFUTED for every measured particle | particles.py, particles_moments.png |
| 26 | Hydrogen as a g-meter: the 2P3/2–2P1/2 splitting is (g − 1)·α⁴m_r c²/32 (Thomas precession; m_r = reduced mass). g = 1 gives 0 MHz; g = 2 gives 10 943 MHz; measured g_e gives 10 969 MHz; literature (a QED theory value) ≈ 10 969 MHz | ESTABLISHED physics (Thomas 1926; (g−1) factor e.g. Jackson §11.8, to verify) + VERIFIED arithmetic; g = 1 REFUTED | particles.py |
| 27 | At rest the odd part of the Dirac position, iħβα/(2mc), has (δx_i)² = R_π² on each axis. Summed: 3R_π² = (3/4)λ̄_C², exactly the smearing that reproduces the Darwin term. So hydrogen sees an isotropic R_π fuzz. A single planar ring of radius R_π has only R_π² (1/3): a wrong geometry, not a wrong size | VERIFIED (operator identity, verify_k5.py B2) + ESTABLISHED heuristic (Darwin term ↔ ZB; source to verify). The reviewer recalls that with an anomalous moment the Darwin coefficient scales as (g − 1): to verify | particles.py, verify_k5.py |
| 28 | Nucleons: π-ring quarks give exactly half the Dirac-quark moments (μ_p = 1.5, μ_n = −1.0 μ_N at m_q = m_p/3; Dirac quarks 3.0, −2.0; measured 2.793, −1.913). The ratio −2/3 is the same for both, so nucleon moments alone cannot tell g = 1 from g = 2 while m_q is fitted | ESTABLISHED (naive quark model) + VERIFIED arithmetic | particles.py |

## Experiments

### X1. Zitterbewegung in 1D, 2D, 3D (H1; K5.sa1, re-checked)
- **Question.** Is the Dirac trembling the π ring (radius ħ/2mc, frequency 2mc²/ħ)? How does it depend on the packet?
- **Method.**
  - Free Dirac equation in natural units, solved by split-step Fourier; checked against the exact k-space propagator (error ∝ dt^2.001).
  - Scans of packet width σ, ± mixing angle θ and mean momentum p0. 2D on 256² grids. 3D analytically (Fierz identities) and on 64³ grids.
  - My re-check used momentum quadrature for 1D and exact 4×4 Heisenberg operators for 3D.
- **Result.**
  - The frequency 2mc²/ħ and the radius ħ/(2mc) both appear, but only for a wide packet at rest that is a 50/50 mix of positive- and negative-energy parts. R_π is then the maximum, not a universal size.
  - Narrow packets tremble less (∝ σ) and mostly drift away at up to 0.88c. The trembling always decays.
  - In 2D the trembling is a circle; in 3D a line, a circle or an ellipse, depending on the spins of the two parts. The full-size circle has zero total J_z.
  - At operator level the R_π scale is always there: the odd position has (δx_i)² = R_π² per axis.
- **Figures.**
  - `figures/k5/zb_1d_xt.png`: ⟨x⟩(t) for 4 widths, with R_π and the period πħ/mc² marked.
  - `figures/k5/zb_1d_amp_vs_width.png`: amplitude vs width, grid and analytic.
  - `figures/k5/zb_2d_traj.png`, `figures/k5/zb_3d_orbits.png`.
  - Also `zb_1d_checks.png`, `zb_1d_spectrum.png`, `zb_1d_decay.png`, `zb_1d_theta_p0.png`, `zb_crosslink.png`.

### X2. Where Dirac's charge and energy actually flow (central question; K5.sa3, re-checked)
- **Question.** What does the Dirac equation itself say about "circulating energy and charge"?
- **Method.**
  - 3D positive-energy spin-up Gaussian packets at rest, computed three ways: FFT grids (32³–96³), an exact radial form, and closed forms in momentum space.
  - Computed: the current j = cψ†αψ and its Gordon split, the Belinfante momentum density P, μ_z = ½∫(r×j)_z, and J_z.
- **Result.**
  - Both charge and energy swirl around the spin axis, the charge at twice the energy's angular velocity in wide packets (ratio 1.993 at σ = 10).
  - g_hydro = 2⟨H⟩μ/(eJ) → 2 (1.9975 at σ = 10).
  - μ reaches μ_B only for packets much wider than λ̄_C, far below light speed. No light-speed ring exists anywhere in the packet.
  - Mixed ± states (X1) have the same μ as the pure packet when ⟨βΣz⟩ = 1, whether or not they tremble.
- **Figures.** `figures/k5/dirac_circulation.png`, `figures/k5/dirac_mu_vs_width.png`, `figures/k5/dirac_mixed_zb.png`.

### X3. What breaks g = 1 in rings; Kerr–Newman; Hestenes (H2, H3; K5.sa2, re-checked)
- **Question.** Can a ring of circulating energy reach g = 2 with L = ħ/2? How do Kerr–Newman and zitter models do it?
- **Method.** sympy derivations, field quadratures, the boosted 1+1 stress tensor of a moving string element, von Laue's theorem, the dominant energy condition, and the literature.
- **Result.**
  - Co-moving charge and energy always give g = 1, and self-fields shift that only by O(α).
  - Stress is what changes g: a self-bound ring has g = 1 + v²/c²; light held by a tension binder has g ≥ 2 (string) or ≥ 3/2 (membrane).
  - Kerr–Newman's g = 2 at radius R_π comes with a negative disk plus an infinite positive rim.
  - Hestenes-type kinematics give g = 1; the 2 is put in by assumption (claim 22, to verify verbatim).
- **Figures.** `figures/k5/rings_g_vs_speed.png`, `figures/k5/rings_self_fields.png`, `figures/k5/rings_kn_disk_source.png`.

### X4. The constraint map (H4; my own)
- **Question.** Treat ring radius, phase per trip, speed ≤ c, circulating fraction and charge placement as unknowns. Which configurations give L = ħ/2 and μ = 1.00116 μ_B?
- **Method.** Two general constraints, the moment bound (claim 17) and the binder bound (claim 15), plus the light-ring identity (claim 16). The Dirac packets from X2 are overlaid.
- **Result.**
  - Panel (a): nothing with one sign of charge inside radius ħ/(2mc) reaches μ_e. The π ring sits on its bound at μ_B/2, Dirac packets lie below the bound, and Kerr–Newman (schematic) lies in the one-sign-forbidden region.
  - Panel (b): in the (f, r) plane, the spin curve (π per trip) and the moment line cross at f = 0.49942, r = 1.00116 λ̄_C. That point is just inside what a string binder allows (f ≤ ½). E5's rings (f = 1, no binder) lie where no binder can hold them.
  - The clean "impossible because…": a ring whose charge rides with all of its energy cannot have g ≠ 1, and a single-sign charge inside R_π cannot exceed μ_B/2.
  - In this toy, g − 2 would correspond to a binder carrying 0.116% of E more than its tension minimum. Nothing in the toy fixes that number; quantum electrodynamics does (α/2π). I do not claim a mechanism.
- **Figure.** `figures/k5/constraint_map.png`.

### X5. Other particles and hydrogen (H5; my own; predictions P8 and P11–P13 posted before running)
- **Method.** CODATA values via `scipy.constants`; standard order-α⁴ hydrogen formulas; the naive quark model.
- **Result.**
  - Every measured moment refutes g = 1 (claim 25). The cleanest refutation is hydrogen: a g = 1 electron has no 2P fine-structure splitting at all, against ≈ 10.97 GHz.
  - The proton's π-ring radius (0.105 fm) is 8× smaller than its measured charge radius (0.841 fm).
  - The neutron's moment requires charged constituents.
  - The Darwin term matches an isotropic R_π fuzz (claim 27), not a planar ring.
- **Figure.** `figures/k5/particles_moments.png`.

## What failed / refuted
- **H1 as an electron model.**
  - A real electron at rest (positive energy) has no trembling of its average position.
  - The perfect ZB circle belongs to a state with J_z = 0.
  - The moment does not come from the trembling (claims 4, 6–10).
- **"Circular ZB in the plane ⊥ spin"** is refuted when spin means ⟨Σ⟩: with parallel spins the trembling is a line along the spin. It survives at equal weights if spin means ⟨βΣ⟩ (claim 7).
- **"Universal ZB radius ħ/2mc"** is refuted. For ⟨x⟩ it is an upper limit that depends on the packet (claim 2). It is exact only for the operator-level fuzz (claim 27).
- **E5's π ring as a complete model.** g = 1 everywhere it can be tested (claims 25, 26), and it ignored what bends the light (claims 15, 18).
- **Hestenes-type g = 2 from kinematics.** The kinematics give g = 1 (claim 21).
- **Corrections to my own predictions.**
  - **P10(b).** I predicted g ≥ 2 for any binder, but a membrane allows g down to 3/2 (sa2), so g = 2 is not forced by relativity alone.
  - **P12.** I read "a ring of R_π gives 1/3 of the Darwin term" as a refutation of the R_π scale. The reviewer showed that the Darwin term *is* R_π per axis, so the mismatch is geometric, not one of size.
  - **sa1's PRED 8.** sa1 guessed that the ± overlap only reaches a small nonzero minimum near T/2. In fact it crosses zero; this was corrected before K4 used it.
- **Numerical traps, found and fixed.**
  - Under-resolved grids inflate the 1D trembling by up to 3×.
  - A Hann window shifted a spectral peak.
  - A fixed-window orbit fit faked a 0.9% ellipticity.
- **Corrections after the senior (Fable) review.** The review found no fatal errors; it re-derived the tension ring, the binder bounds, the (g−1) factor and the ZB numbers and got the same results. Changes made:
  - **Summary.** Toned down: π gives the spin's size, not its quantum nature; "never" now carries "one sign of charge"; the binder now reads "at least half, a string at least as much"; Dirac is a "smeared cousin", not "the same bookkeeping"; "does not tremble" now refers to the average position.
  - **Claim 7.** Relabelled; spin ⟨Σ⟩ vs ⟨βΣ⟩ distinguished; normal ∥ ŝ_u − ŝ_w checked at unequal weights.
  - **Claim 27.** Reframed as the isotropic R_π fuzz (operator identity added to verify_k5.py).
  - **Claims 12 and 15.** Relabelled as established tools.
  - **Claim 14.** v → c marked as a limit.
  - **Claims 19 and 20.** Kerr–Newman caveats added: a = R_π is automatic; the Appell source fixes only Q and μ; the map point is schematic (figure label changed).
  - **Claim 21.** The "factor 2 = g gap" sentence was numerology and was replaced.
  - **Claims 21b and 22.** Literature statements split out and labelled.

## Connections to other tracks (and to the π idea)
- **The π idea.** "Half a phase turn per full trip" gives exactly the spin's *size*: for a light-speed ring, phase per trip = 2πL/ħ, so π ⇔ ħ/2.
  - The quantum side of spin ½ (a 2π rotation multiplies the state by e^{iπ} = −1, seen with neutrons, see K3) is a different π that a classical ring does not have.
  - The magnetic moment depends on how much of the energy moves with the charge, and the ring's π says nothing about that.
- **K4 (speed limits).** K4 found the same identity independently. The ± superposition behind the Zitterbewegung reaches an orthogonal state at T_trip/2 = πħ/(2mc²), saturating Mandelstam–Tamm, so one ring trip is two complete changes of that state.
- **K3 (π as a phase).** The ZB circle and the spin-½ sign flip are different π's: one is the period of a ± beat, the other a holonomy. The π ring conflates them.
  - K3 reports (experiments/k3/sa3/ring_jt.py) that the E5 π ring is a quantum ring with a twisted boundary condition γ = π. Its ħ/2 is the smallest |p_θ| allowed by the twist (a ±ħ/2 doublet), and the twist leaves g = 1.
  - In a real spin SU(2) forces the π (R(2π) = −1); in the ring it is put in by hand. This agrees with claim 16: the ring copies the spin's size, not its origin.
- **K2 (vacuum).** Visible trembling of ⟨x⟩ needs negative-energy components, which in field theory belong to pair creation. The operator-level R_π fuzz, seen in hydrogen as the Darwin term, is the trace that remains for a lone electron.
- **"100% and equalising."** In the binder ring (X4) the circulating and the static energy split 50/50 (f = 0.4994). That is the ring's bookkeeping, not evidence for a universal 50% law.

## Open questions & suggested next experiments
1. Put a 3D Dirac packet in a weak uniform B field and measure the spin precession directly. This gives g from dynamics rather than from densities; expect 2 for all packet widths.
2. Build a fully self-consistent classical charged null ring with a string binder, including its own EM stresses (O(α)), and see how far g moves from 2. Do not chase α/2π, which comes from QED loops.
3. Literature:
   - Is g = 1 + v²/c² for a self-bound charged ring known?
   - Read Lynden-Bell (2004) §IV and Hestenes (2008) eq. 141 verbatim.
   - Check what Huang (1952) means by spin (Σ or βΣ).
   - Pin down the source of the Darwin ↔ ZB heuristic, the (g−1) scaling of the Darwin term, and the measured (not only theory) 2P fine-structure value.
4. Quantise a charged string loop with tension equal to energy density. Does its lowest state have J = ½ and g = 2?

## Files
- **Lead scripts.** All re-run from the project root in under 5 s each.
  - `experiments/k5/verify_k5.py`: independent re-checks, plus the review checks (B2) → `verify_k5_log.txt`
  - `experiments/k5/constraint_map.py` (H4) → `figures/k5/constraint_map.png`, `constraint_map_log.txt`
  - `experiments/k5/particles.py` (H5, hydrogen) → `figures/k5/particles_moments.png`, `particles_log.txt`
- **sa1 (ZB), `experiments/k5/zb/`.**
  - `NOTES.md`, `zbcore.py`, `zb1d_checks.py`, `zb1d.py`, `zb2d.py`, `zb3d.py`, `crosslink.py`, `*_results.json`
  - Figures: `figures/k5/zb_*.png`. Takes about 7 min in total.
- **sa2 (rings), `experiments/k5/rings/`.**
  - `NOTES.md`, `a1_a2_general_g.py`, `a3_self_fields.py`, `a4_stresses.py`, `b_kerr_newman.py`, `c_hestenes.py`
  - Figures: `figures/k5/rings_*.png`.
- **sa3 (Dirac densities), `experiments/k5/dirac3d/`.**
  - `NOTES.md`, `dcore.py`, `radial.py`, `packet_3d.py`, `scan_width.py` (run `packet_3d.py` first), `circulation.py`, `mixed.py`, plus logs and JSON
  - Figures: `figures/k5/dirac_*.png`.
- **Running.** Run everything single-threaded: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 .venv/bin/python <script>`.
