# K3.sa3 notes: one table of "π"s (evidence for H4: same π or look-alikes?)

Author: K3.sa3, 2026-11-30. Scripts in this folder (`gouy.py`, `ho_period.py`, `ring_jt.py`), figures in
`figures/k3/sa3/`. Rows 5–7 use the results of K3.sa2 (`experiments/k3/sa2/`) as posted in the scratchpad; I did not re-run them.

**Words used in the table**
- **forced**: π is fixed by topology, quantisation or symmetry. You cannot move it continuously without changing a discrete feature, such as:
  - the number of turning points or caustics,
  - whether the loop encircles the degeneracy,
  - whether the spin is half-integer.
- **tuned**: π is one special value of a continuous parameter.
- **2:1 / square root**: the phase-carrying amplitude is a "square root" of a quadratic quantity, so the amplitude turns at half the angle of the quadratic quantity. That quadratic quantity is the observable, the Bloch vector, or the real 2×2 coupling.
- Every phase is quoted **relative to an explicit reference**. A phase with no reference is global and is marked as unobservable.

## The table

| # | "π" | what goes once around | kind of phase | forced / tuned | 2:1 square root? | measurable relative phase (reference) | evidence here |
|---|---|---|---|---|---|---|---|
| 1 | **E2 energy-split period** (share cos²θ repeats after Δθ = π) | phase-space circle (q, p) of one oscillator | **not a phase at all**: a period of a quadratic observable | forced for exactly harmonic motion (pure algebra, cos² = (1+cos2θ)/2). Not topological. | yes, read backwards: the observable is the *square* of the circling coordinates, so it runs at 2× the angle | none needed: observed directly as the 2ω flicker (100 Hz on 50 Hz mains) | `ho_period.py` B2(i): the share has Fourier content only at 0 and 2ω; f(t+T/2) = f(t) to 2e-13 |
| 2 | **HO / Maslov offset** E = ħω(n+½) | classical orbit, with 2 smooth turning points | Maslov phase π/2 per turning point (caustic), so π per cycle in the semiclassical wave | **forced**: a count of caustics (Maslov index 2). Exact for the HO, asymptotic otherwise (see K3.sa1) | yes: the WKB amplitude is √(classical density) ∝ |p|^{−1/2}, and choosing the square-root branch at a caustic gives e^{−iπ/2}; this is the metaplectic structure | the ½ħω alone is unobservable (energy zero). It shows up as a *difference* when the confinement changes: traps ω vs 2ω for t = 2π/ω give relative phase π for every state; Gouy (row 4) | `ho_period.py`: overlap of the two arms = −1.0000000000 for 4 different states |
| 3 | **HO U(T) = −𝟙** | a full 2π rotation of phase space | dynamical phase e^{−i(n+½)2π} = −1 for every n, so the evolution operator is −𝟙 | forced *given* exact harmonicity. Broken by any anharmonicity (λx⁴: eigenphases spread ∝ λ(2n²+2n+1)) | **yes**: the 2π rotation in Sp(2,ℝ) lifts to −1 in Mp(2), its double cover. Tower of periods: quadratic observables π, Wigner function 2π, ψ 4π | **global** for an isolated oscillator, so unobservable alone. Measurable against a reference with different or no confinement (row 2 arms, row 4) | `ho_period.py` B1: ⟨ψ0\|ψ(T)⟩ = −1 to 1e-13 (4 states, two methods); W(T) = W(0) to 7e-14; anharmonic fidelity 0.82–0.96 at λ = 1e-3 |
| 4 | **Gouy phase** | passage through a focus = half a GRIN ray period (closed loop: one full GRIN period = 2 foci) | Maslov phase at a caustic: −π/2 per transverse dimension per focus | **forced**: the total through a focus is −dπ/2 for every beam profile tested; only the *shape* of the transition depends on the profile | yes: the Fresnel prefactor (k/2πiz)^{d/2} and the Gaussian (1/q)^{d/2}. In 1D this is a square root whose branch moves by e^{−iπ/2} through the focus | **yes, directly**: interference against a plane wave of the same k (Gouy 1890). Through a focus u → e^{−iπ/2}·(x → −x) per dimension, i.e. image inversion | `gouy.py`: Gaussian/HG to 1e-14; non-Gaussian −0.49998π (1D), −0.99999π (2D); GRIN u(Z_p) = −u(0) (1D), +u(0) (2D) |
| 5 | **spin-½, 2π rotation** | a closed loop in SO(3) (rotation by 2π) | e^{−i2πs} = −1, the same for every spin direction | **forced** (topological: π₁(SO(3)) = ℤ₂; SU(2) is the double cover) | **yes**: the Bloch vector is quadratic in the spinor; spinor angle = ½ the rotation angle | rotated arm vs unrotated arm of a neutron interferometer (Rauch et al. 1975; Werner et al. 1975) | K3.sa2 (`spin_interferometer.py`): flip at 2π, return at 4π |
| 6 | **Berry phase on a great circle** | closed loop of field direction, solid angle Ω = 2π | geometric phase −sΩ = −π for s = ½ | **tuned** in general (Ω is continuous; π needs a great circle). Forced to {0, π} only when the Hamiltonian is real / time-reversal symmetric | yes, through spin ½ (half the solid angle) | the loop vs a zero-area loop, or the loop vs its reverse (2γ); spin echo or interferometer | K3.sa2: −½Ω to 1e-6; the great-circle π equals the frame's R(2π) = −1 |
| 7 | **Aharonov–Bohm at Φ₀/2** (Φ₀ = h/e) | closed path around a flux tube, with B = 0 on the path | AB phase eΦ/ħ, linear in Φ | **tuned** (Φ is continuous). π and 0 are the only time-reversal-symmetric values | **no**: linear in the flux, no squaring | the fringe shift between the two paths, relative to Φ = 0 | K3.sa2: I = cos²(πΦ/Φ₀), zero at Φ₀/2 |
| 8 | **conical intersection** (E⊗e Jahn–Teller) | loop of nuclear coordinates around the degeneracy | Berry phase π: the real electronic eigenvector changes sign (Longuet-Higgins sign change) | **forced** (real H, loop encircles an odd number of intersections: ℤ₂) | **yes**: the eigenvector angle is ½ the coupling angle; the circle double-covers itself (z ↦ z²) | the nuclear motion sees a twisted boundary condition γ = π, which gives j ∈ ℤ+½: a ground doublet and level ordering (Ham 1987); Na₃ pseudorotation spectrum (Delacrétaz et al. 1986) | `ring_jt.py`: j = ±½ ground doublet for k = 2…8; [H, L_z+½σ_y] = 1e-13; π-created ZPE ≈ 1/(8k²)·(1 + 3/2k² + …) |
| 9 | **twisted ring** ψ(θ+2π) = e^{iγ}ψ(θ) | the ring coordinate | boundary-condition, AB or Berry phase γ | **tuned** (γ is continuous). If γ comes from row 8 it is forced to π | only if γ is inherited from a 2:1 source (row 8, or spin) | energy shift relative to γ = 0: E₀ = ħ²/8I at γ = π, doubly degenerate | `ring_jt.py` C1: E₀(π) = 0.1249999599 (N = 1600), splitting 3e-10 |

**Dimension checks**
- ħ²/I is in J.
- In the Jahn–Teller (JT) units ħ = m = ω = 1, 1/(8ρ₀²) means ħ²/(8mρ₀²), in J.
- The Gouy rate (m+½)/(z_R(1+z²/z_R²)) is in rad/m.
- The GRIN map is t ↔ z, ħ/m ↔ 1/k, ω ↔ g, with g in 1/m and gz dimensionless.

## Critical reading: what is really one thing, what is analogy

1. **Rows 2, 3 and 4 are one phenomenon** (VERIFIED here, ESTABLISHED in the literature).
   - The paraxial ↔ Schrödinger map is an identity, and a graded-index (GRIN) medium *is* the harmonic oscillator. So:
     - the Gouy phase through one focus = U(T/2) = e^{−iπ/2}·parity, per dimension;
     - a full GRIN period = U(T) = −1 per dimension;
     - the per-mode offset (m+½) is the oscillator's zero-point ½.
   - The ½ always comes from a square root: the Fresnel or Gaussian prefactor, or the WKB half-density.
   - Simon & Mukunda (1993) identify the Gouy effect as a geometric phase of the Sp(2,ℝ)/SU(1,1) geometry (abstract verified).
   - Feng & Winful (2001) trace it to the transverse momentum spread caused by confinement (abstract verified).
   - Caveat I found: with the curvature-free envelope, the Gouy rate equals ⟨k⊥²⟩/k, *twice* ⟨k⊥²⟩/(2k) (virial-like: E = 2⟨T⟩ in the lens-transformed frame; `gouy.py` A1c, ratio 2.0000). How Feng–Winful define ⟨k⊥²⟩ so that the factor works out: **to verify** against the full paper.
2. **Rows 8 and 9 are one phenomenon** (VERIFIED).
   - The Jahn–Teller nuclear motion *is* a ring (trough radius ρ₀ = k) with twist γ = π.
   - The exact vibronic levels match the adiabatic model with that twist to 2.7e-6 at k = 8. They differ from the no-twist model by the π-created zero-point energy, 2.0e-3 = 1.025 × 1/(8k²).
   - The difference between rows 8 and 9: in row 8 the π is forced; in the bare ring it is tuned.
3. **Rows 5 and 6 are one phenomenon** (K3.sa2: the great-circle Berry π is the rotating frame's R(2π) = −1).
4. **The common thread of rows 2–6 and 8: a half-angle (2:1) map on one loop.** This is an algebraic identity, not a shared physical mechanism.
   - Restricted to a single one-parameter loop, each −1 is the double cover of a circle: the amplitude angle is half the angle of the quadratic object. Examples:
     - spinor: β/2;
     - CI eigenvector: φ/2;
     - HO: e^{−iθ(n+½)}.
   - But the groups and the reasons differ:
     - SU(2) → SO(3) is the *universal* cover (π₁(SO(3)) = ℤ₂), so half-integer spin *must* give −1.
     - Sp(2,ℝ) has π₁ = ℤ, so Mp(2) is only *one* of infinitely many covers. The oscillator lands on the double cover because the symmetric quadratic generator ½(x²+p²) has spectrum n+½, a consequence of [x, p] = iħ.
     - The CI sign comes from the *reality* (time-reversal symmetry) of the electronic Hamiltonian.
   - So: the same 2:1 algebra, but three different reasons why the cover is double. My label for "it is all one π": SPECULATIVE / analogy at the group level, real at the level of the half-angle map.
5. **Row 1 (E2) is the same squaring map read backwards. It is not a phase.**
   - The energy share is quadratic in the circling coordinates, so its period is π.
   - In the quantum oscillator the tower is:
     - quadratic observables: π;
     - Wigner function and linear observables: 2π;
     - amplitude: 4π.
   - So E2's π and the spin/Maslov π are two ends of the same 2:1 ladder:
     - E2: the *observable* returns at half a turn of the amplitude.
     - spin/Maslov: the *amplitude* returns only after two turns of the observable.
   - What connects them is the algebra of squaring. Nothing is "picked up" in E2, and no reference is needed to see it.
6. **Rows 7 and 9 (and 6 in general) are tuned π's.**
   - The only thing that singles out π in them is time-reversal symmetry, which allows exactly 0 or π.
   - When a forced π exists (rows 5 and 8), it is the TRS-compatible value that nature cannot avoid.
7. **"π creates a zero-point energy" holds in two different carriers with the same mathematics.**
   - The same quantisation-condition statement covers both: a phase π around the loop shifts the quantised action by ħ/2.
     - HO: ∮p dq = 2πħ(n+½), so ½ħω.
     - Ring/JT: p_θ = ħ(n+½), so ħ²/(8I).
   - But the π has different origins:
     - Maslov (caustics in phase space) for the HO;
     - Berry (electronic sign in configuration space) for JT;
     - a tuned flux for the bare ring.
   - Same consequence, different source. I would not call these "the same π" without qualification.
8. **Dimension count matters.** U(T) = (−1)^d for an isotropic oscillator in d dimensions:
   - 2D GRIN gives **+1** (`gouy.py`: ‖u(Z_p) − u(0)‖ = 3e-5);
   - a 3D oscillator gives −1.
   - The "spin-½-like" −1 is per degree of freedom, unlike spin, where −1 belongs to the whole rotation.

## Measurability

| π | how to see it (relative phase and reference) |
|---|---|
| HO −1 | Global for an isolated oscillator. A state-independent π appears between two arms held for T = 2π/ω in traps ω and 2ω. That π is (½ħ·2ω − ½ħω)·T/ħ, the zero-point energy *difference*. Against a free arm the overlap is state-dependent (0.16–0.49), so there is no clean phase. |
| Gouy | Relative to the unfocused plane wave of the same k. Through a focus every profile gains −dπ/2. |
| JT | No phase is measured directly. The consequence is spectroscopic: a twofold ground state, half-integer j, and the band ratio (E_{5/2}−E_{1/2})/(E_{3/2}−E_{1/2}) → 3 (integer j: → 4). |

The JT band-ratio test is clean only at large k:

| k | band ratio | integer-j model |
|---|---|---|
| 2 | 2.46 | 3.16 |
| 4 | 2.94 | 3.93 |
| 8 | 2.997 | 3.997 |

At k = 2 even the integer-j model gives 3.16, so the robust signature at every k is the ground-state degeneracy.

## References

**Verified by web search** (bibliographic record or abstract; full texts not read):
- L. G. Gouy, "Sur une propriété nouvelle des ondes lumineuses", C. R. Acad. Sci. Paris 110, 1251 (1890). Verified via the reference list of RP Photonics' "Gouy phase shift" page; original not seen.
- S. Feng, H. G. Winful, "Physical origin of the Gouy phase shift", Opt. Lett. 26, 485–487 (2001), doi 10.1364/OL.26.000485. Abstract: confinement leads to a transverse momentum spread, which shifts the expected axial propagation constant.
- R. Simon, N. Mukunda, "Bargmann invariant and the geometry of the Güoy effect", Phys. Rev. Lett. 70, 880–883 (1993), doi 10.1103/PhysRevLett.70.880. Abstract: the Gouy phase is a geometric phase (hyperbolic geometry).
- F. S. Ham, "Berry's geometrical phase and the sequence of states in the Jahn-Teller effect", Phys. Rev. Lett. 58, 725–728 (1987), doi 10.1103/PhysRevLett.58.725.
- G. Delacrétaz, E. R. Grant, R. L. Whetten, L. Wöste, J. W. Zwanziger, "Fractional quantization of molecular pseudorotation in Na₃", Phys. Rev. Lett. 56, 2598–2601 (1986), doi 10.1103/PhysRevLett.56.2598.
- "Studies of the Jahn-Teller effect II. The dynamical problem", Proc. R. Soc. A 244, 1–16 (1958), doi 10.1098/rspa.1958.0022.
  - Title, journal and pages verified.
  - Authors Longuet-Higgins, Öpik, Pryce, Sack: from a citing reference list (K3.sa2); I could not open the publisher page.

**ESTABLISHED (textbook):**
- The metaplectic group Mp(2n,ℝ) is the connected double cover of Sp(2n,ℝ), and π₁(Sp(2n,ℝ)) = ℤ.
  - Verified against the Wikipedia and nLab "metaplectic group" entries.
  - Standard book: G. B. Folland, *Harmonic Analysis in Phase Space*, Princeton University Press (1989). Its existence is verified via MathWorld's bibliography; I have not checked the chapter.
- SU(2) → SO(3) double cover: any QM textbook (e.g. Sakurai). Not separately searched.

**From K3.sa2's verified list:** Rauch et al., Phys. Lett. A 54, 425 (1975); Werner et al., PRL 35, 1053 (1975); Berry, Proc. R. Soc. A 392, 45 (1984); Aharonov & Bohm, Phys. Rev. 115, 485 (1959).

**To verify:**
- Siegman, *Lasers* (1986), for Gouy phase in resonator mode frequencies.
- Persistent-current references for the twisted ring.
- The exact Feng–Winful formula (the factor-2 question above).
