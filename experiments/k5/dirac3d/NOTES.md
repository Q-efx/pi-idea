# K5.sa3: how charge and energy circulate inside free Dirac wave packets

Question: what does the Dirac equation itself say about "circulating energy and charge", and where does g = 2 come from?
The classical π ring (E5) has spin ħ/2 but μ = μ_B/2, so g = 1.

Units: ħ = m = c = e = 1, so λ̄_C = 1, μ_B = 1/2 and J is in units of ħ. Dirac representation, H = α·p + β.
Charge is taken as +1; the sign of e flips μ but leaves g unchanged.

## Reproduce (from the project root, single-threaded, each run < 3 min, < 1.2 GB)

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k5/dirac3d/packet_3d.py    # tasks 1-5 on 3D FFT grids, convergence  (~30 s)
.venv/bin/python experiments/k5/dirac3d/scan_width.py   # task 6, needs packet_3d_results.json    (~150 s)
.venv/bin/python experiments/k5/dirac3d/circulation.py  # task 5 figure                             (~10 s)
.venv/bin/python experiments/k5/dirac3d/mixed.py        # task 7, Zitterbewegung states             (~100 s)
```

| file | content |
|---|---|
| `dcore.py` | 3D FFT grid, spinors, all densities, Gordon/Belinfante/Huang splits, k-space formulas |
| `radial.py` | exact semi-analytic radial form of the same packet (independent route) |
| `packet_3d.py` → `packet_3d_results.json`, `packet_3d_log.txt` | tasks 1–5 + convergence ladders |
| `scan_width.py` → `scan_width_results.json`, `scan_width_log.txt` | σ scan, bound, massless limit |
| `circulation.py` → `circulation_log.txt` | circulation figure |
| `mixed.py` → `mixed_results.json`, `mixed_log.txt` | mixed ±energy states |
| figures | `figures/k5/dirac_circulation.png`, `figures/k5/dirac_mu_vs_width.png`, `figures/k5/dirac_mixed_zb.png` |

## 1. The state

ψ(k) = φ(k)·u(k,↑), with φ = exp(−k²σ²), so the position spread is σ per axis. The spinor is
u(k,↑) = √((E+1)/2E)·(χ↑, σ·k χ↑/(E+1)), the canonical (Newton–Wigner / Foldy–Wouthuysen) spin-up spinor.

- The lower component holds k_z χ↑ (L_z = 0) and k₊χ↓ (L_z = +1). Both have J_z = ½, so the packet is an exact J_z = ½ eigenstate.
- The packet is not an eigenstate of L_z or Σ_z separately.
- Position space, derived with ∫d³k e^{ik·x} k F(k) = i x̂ 4π∫k³F j₁(kr)dk:

  ψ(x) = ( f(r) χ↑ , i (σ·r̂) g(r) χ↑ ),
  f = c∫k² n φ j₀(kr) dk, g = c∫k³ n φ/(E+1) j₁(kr) dk, c = 4π/(2π)^{3/2}.

- Consequences:
  - ρ = f² + g² is **spherically symmetric**.
  - j = 2fg sinθ φ̂ is purely azimuthal: no radial current at t = 0, because the packet is at its waist.
  - All velocity-field ratios depend on r only.

## 2. Derivations (each checked pointwise on the grid)

**Gordon decomposition, Hamiltonian form.** Use ψ = β(i∂_t ψ) − βα·pψ and α_kβα_j = −β(δ_kj + iε_kjl Σ_l):

ψ†αψ = Re(ψ†βpψ)/m [convection] + (1/2m)∇×(ψ†βΣψ) [spin] + (1/2m)∂_t(ψ†(−iβα)ψ) [polarisation].

This is the spatial part of Gordon's covariant identity ψ̄γ^μψ = (i/2m)[ψ̄∂^μψ − (∂^μψ̄)ψ] + (1/2m)∂_ν(ψ̄σ^{μν}ψ). The polarisation term comes from σ^{k0}.
- It is **not** negligible for a packet. Its moment is μ_pol = −⟨k²/(6E²)⟩, which follows from ⟨r×Q⟩ growing linearly in t, with u†(−iβα)u = (k×ẑ)/E.
- The identity holds pointwise on the grid to 1e-14 (relative), and to 6e-6 on the coarsest resolved σ = 0.2 grid.
- Moments, using ∫r×(∇×M) = 2∫M:
  - μ_spin = ½⟨βΣ_z⟩
  - μ_conv = ½Re⟨βL_z⟩
  - μ_pol = ¼ d/dt⟨(r×(−iβα))_z⟩

**Belinfante (symmetric) momentum density.** The symmetric T^{0k} is the mean of the canonical momentum density T^{0k} = Re ψ†pψ and the canonical energy flux T^{k0} = Re ψ†αHψ. With α_k(α·p) = p_k + iε_kjl Σ_l p_j and Re(ψ†αβψ) = 0:

P = ½Re[ψ†pψ + ψ†αHψ] = Re(ψ†pψ) + ¼∇×(ψ†Σψ).

- In SI the spin term is (ħ/4)∇×(ψ†Σψ). Dimensions: J·s·m⁻⁴ = (kg·m/s)/m³ ✓.
- The spin term contributes ∫r×¼∇×(ψ†Σψ) = ½⟨Σ⟩ = S. So ∫r×P = ⟨L⟩ + ⟨S⟩ = J.
- Both forms of P agree pointwise to 1e-14.
- Energy density: ε = Re ψ†Hψ.
- The canonical energy flux alone gives ∫r×T^{k0} = L + 2S. Measured: 0.928 = 0.072 + 0.856 at σ = 1. It is not J. Only the symmetric tensor has J as its moment.

**Where the factor 2 lives.** In SI:
- j_spin = (eħ/2m)∇×(ψ†βΣψ), units A/m² ✓
- P_spin = (ħ/4)∇×(ψ†Σψ)

For a slow packet βΣ ≈ Σ and ε ≈ mc²ρ, so (j_spin/e)/(P_spin c²/mc²) = 2 exactly. The coefficient of the spin term is ½ in the charge current but ¼ in the momentum.

**k-space closed forms** (averages over |φ|², E = √(1+k²)). These were derived before the numerics and confirmed to 1e-14:
- ⟨Σ_z⟩ = ⟨(E+2)/3E⟩, ⟨βΣ_z⟩ = ⟨(2E+1)/3E⟩, ⟨L_z⟩ = ⟨(E−1)/3E⟩
- μ_conv = −⟨(E−1)/6E⟩, μ_spin = ⟨(2E+1)/6E⟩, μ_pol = −⟨k²/6E²⟩
- **μ_z/μ_B = ⅓⟨(2E+1)/E²⟩**
  - wide packets: ≈ 1 − 1/(2σ²)
  - σ → 0: ≈ (4/3)√(2/π)σ

**Bound.** n·α has eigenvalues ±1, so |j| ≤ ρc pointwise. Hence μ_z = ½∫r_⊥ j_φ ≤ ½ec⟨r_⊥⟩.

## 3. Results: pure positive-energy spin-up packet

Values are from the radial route, which agrees with the 3D grid to ≤ 2e-8 in μ. "Fraction of bound" is μ/(½⟨r_⊥⟩). "v_q/v_E (r=σ)" is the velocity-field ratio at r = σ.

| σ [λ̄_C] | μ_z/μ_B | J_z | ⟨Σ_z⟩ | ⟨βΣ_z⟩ | ⟨H⟩ | g_hydro (M=⟨H⟩) | 2mμ/(eJ) | v_q/v_E (r=σ) | fraction of bound |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | 0.0555 | 0.5 | 0.386 | 0.693 | 16.00 | 1.774 | 0.111 | 1.583 | 0.655 |
| 0.2 | 0.2246 | 0.5 | 0.525 | 0.762 | 4.139 | 1.859 | 0.449 | 1.598 | 0.716 |
| 0.264 | 0.291 | 0.5 | 0.574 | 0.787 | 3.216 | 1.871 | 0.582 | | **0.7207 (max)** |
| 0.5 | 0.4914 | 0.5 | 0.710 | 0.855 | 1.919 | 1.886 | 0.983 | 1.652 | 0.685 |
| 1 | 0.7328 | 0.5 | 0.856 | 0.928 | 1.305 | 1.913 | 1.466 | 1.754 | 0.546 |
| 3 | 0.9502 | 0.5 | 0.975 | 0.987 | 1.040 | 1.977 | 1.900 | 1.934 | 0.250 |
| 10 | 0.99505 | 0.5 | 0.9975 | 0.9988 | 1.0037 | 1.9975 | 1.990 | 1.9927 | 0.0793 |
| 20 | 0.99875 | 0.5 | 0.9994 | 0.9997 | 1.0009 | 1.9994 | 1.9975 | 1.9981 | 0.0398 |
| σ→0 | (4/3)√(2/π)σ | 0.5 | 1/3 | 2/3 | | 16/(3π) = 1.698 | → 0 | ≈ 1.58 | 0.6057 |

**Gordon split** (contributions to μ_z/μ_B; spin / convection / polarisation / total):

| σ | spin | convection | polarisation | total |
|---|---|---|---|---|
| 0.2 | +0.762 | −0.238 | −0.300 | 0.225 |
| 1 | +0.928 | −0.072 | −0.124 | 0.733 |
| 10 | +0.9988 | −0.0012 | −0.0025 | 0.9951 |

**Huang-type split** of ½⟨r×α⟩_z into an interband part (Λ₊rΛ₋ × Λ₋αΛ₊) and an intraband part, in μ_B. The imaginary parts are < 1e-17.

| σ | interband | intraband |
|---|---|---|
| 0.2 | 0.162 | 0.062 |
| 1 | 0.681 | 0.052 |
| 10 | 0.9938 | 0.0012 |

**Circulation picture (wide packet).**
- Charge and energy both rotate **rigidly**: Ω_q = j_φ/(ρr_⊥) → 1/(2σ²) and Ω_E = P_φc²/(εr_⊥) → 1/(4σ²).
- At σ = 10: Ω_q·σ² = 0.4963 and Ω_E·σ² = 0.2491, flat in r.
- The charge velocity field is twice the energy velocity field: 2 − (j/ρ)/(Pc²/ε) ≈ 0.74/σ².
- Then μ = ½Ω_q⟨r_⊥²⟩ = ½·(1/2σ²)·2σ² = ½ = μ_B and J = Ω_E⟨r_⊥²⟩ = ½.
- Bulk speeds are tiny (v_q = 0.05c at r = σ = 10). There is no light-speed ring.

**Surprises (not predicted).**
1. The fraction of the bound used is non-monotonic. It peaks at 0.7207 at σ = 0.264. Reaching μ_B under the bound would need ⟨r_⊥⟩ ≥ λ̄_C, but Dirac packets reach μ ≈ μ_B only when they are wide (σ ≫ λ̄_C), where they use ≈ 0.80/σ of the bound.
2. For σ ≲ 1 the local energy density ε = Re ψ†Hψ becomes **negative** in the outer tail. At σ = 0.2 that region holds 1.2 % of the charge and −0.5 % of the energy, starting at r ≈ 0.97. So Pc²/ε is not a velocity there; |Pc²/ε| reaches 65c.
3. The local charge speed |j|/ρ = 2fg/(f²+g²) reaches exactly c on the sphere where f = g:

   | σ | radius where |j|/ρ = c | charge outside it |
   |---|---|---|
   | 0.5 | r = 1.54 | 7 % |
   | 1 | r = 4.06 | 0.35 % |
   | 10 | r = 200 (by extrapolation) | — |

## 4. Mixed states at rest

σ = 10 on a 48³ grid with L = 140, checked on 64³ with L = 200. Equal weights, exact free evolution over two ZB periods. Here w(k,s) is the negative-energy spinor with lower 2-spinor χ_s.

| state | ⟨Σ_z⟩ | ⟨βΣ_z⟩ | J_z | μ_z/μ_B, constant in t | centroid motion | ½(⟨r⟩×⟨cα⟩)_z / μ_B |
|---|---|---|---|---|---|---|
| pure u↑ | 0.9975 | 0.9988 | 0.5 | 0.99505 | none | 0 |
| (a) u↑ + w↓ | 0.0000 | 0.9988 | 0.0000 | **0.99505** (= pure, exactly) | circle in xy, radius 0.497 ≈ ħ/2mc, ω = 2mc²/ħ | 0.496–0.497 ≈ **½** |
| (b) u↑ + w↑ | 0.9975 | 0.0000 | 0.5 | **0.0000** (exactly, all t) | line along z, amplitude 0.497 | 0 |

- At σ = 3 and σ = 1, μ(a) = μ(pure) and μ(b) = 0 still hold. The ZB amplitude falls to 0.47 at σ = 3, and at σ = 1 the trembling dephases.
- Why the cross terms drop out of μ in (a): (r×α)_z commutes with J_z, and the two parts have J_z = +½ and −½. Only the mean position ⟨r⟩ circles.
- The product of the circling centroid and the circling mean velocity gives the **classical π-ring value μ_B/2 (g = 1)**. The true ½⟨r×cα⟩ is μ_B because ⟨r×α⟩ ≠ ⟨r⟩×⟨α⟩.
- Answer: **the magnetic moment does not need the visible trembling.**
  - μ tracks ⟨βΣ_z⟩.
  - A trembling circle can come with J = 0 and μ = μ_B, as in state (a).
  - A state with spin ½ can have μ = 0 and linear trembling, as in state (b).
  - A non-trembling state has μ = μ_B.
  - The moment is "Zitterbewegung" only in the operator sense: it comes from the interband parts of r and α.

## 5. Convergence evidence

- **3D ladders** (`packet_3d_log.txt`):
  - μ is independent of N to 1e-9 once k_max σ ≳ 3.5 (σ = 0.2: N = 64 and 96 at L = 12 agree to 1e-15).
  - The error versus the k-space value is set by the box L: 2e-8 → 2e-10 (σ = 0.2, L = 12 → 16), 4e-10 → 3e-14 (σ = 1, L = 20 → 30).
  - J_z = ½ to ≤ 2e-9.
  - Belinfante J converges more slowly on under-resolved grids, because the curl of products aliases: 1.9e-3 at 48³ for σ = 0.2, 7e-8 at 96³.
  - ⟨r_⊥⟩ on the grid has a small quadrature error from the cusp of √(x²+y²) on the z-axis: −0.03 % to −0.4 % for dx/σ = 0.2–0.8. The bound fractions quoted above therefore use the radial route.
- **Radial route**: doubling nodes or changing r_max moves μ, ⟨r_⊥⟩ and J by ≤ 2e-13.
- **Massless limit**: exact quadrature with the Dawson function. It reproduces μ/σ = (2/3)√(2/π) to 6 digits.
- **Mixed states**: the 48³ and 64³ grids give the same μ, ⟨Σ_z⟩ and ⟨βΣ_z⟩ to ≤ 1e-11, and the same ZB amplitudes (0.49746, 0.49750) to 5 digits. Over the run, |ΔJ_z| ≤ 3e-6 at σ = 1, because the box becomes marginal as the packet spreads.

## 6. Literature

Only bibliographic data and abstracts were seen, not full texts.
- W. Gordon, "Der Strom der Diracschen Elektronentheorie", Z. Phys. **50**, 630–632 (1928), doi:10.1007/BF01327881.
  - Confirmed via a Wikipedia mirror ("Gordon decomposition"). The form used here was derived independently and checked numerically.
- F. J. Belinfante, "On the spin angular momentum of mesons", Physica **6**, 887–898 (1939), doi:10.1016/S0031-8914(39)90090-X.
  - Confirmed via Scilit and zbMATH listings.
- H. C. Ohanian, "What is spin?", Am. J. Phys. **54**(6), 500–505 (1986), doi:10.1119/1.14580.
  - Confirmed via OSTI (vol, issue, DOI) and citing papers (pages). One citing paper (arXiv physics/0308027) gives the year as 1985.
  - Abstract (OSTI): following Belinfante, spin is "an angular momentum generated by a circulating flow of energy in the wave field of the electron". The magnetic moment is a circulating flow of charge. Neither is "internal".
  - His exact Dirac momentum-density formula was **not** seen. A secondary summary says he uses M = μ_B ψ†Σψ (to verify).
  - Our numbers agree with his picture and make it quantitative. The energy current carries J = ½ (exactly). The charge current carries μ = ½⟨βΣ⟩ + (convection + polarisation). In wide packets the charge circulates twice as fast as the energy.
  - For relativistic packets (σ ≲ λ̄_C) the moment falls below μ_B and the simple M = μ_Bψ†Σψ picture fails: βΣ ≠ Σ, and the convection and polarisation terms are not small.
- K. Huang, "On the Zitterbewegung of the Dirac Electron", Am. J. Phys. **20**(8), 479–484 (1952), doi:10.1119/1.1933296.
  - Confirmed via CiNii and citing papers.
  - Abstract (via search): he studies ⟨r⟩ and ⟨r×ṙ⟩ in a wave packet. ZB "may be looked upon as a circular motion about the direction of the electron spin". Spin is the "orbital angular momentum" of this motion, and the ZB current gives the intrinsic magnetic moment. His stated radius: to verify.
  - Our numbers agree with Huang **in the operator sense**: 99.4 % of μ at σ = 10 is interband.
  - They **refute the literal centroid picture** (state (a) vs (b) above):
    - the moment exists without any visible trembling;
    - the circular-trembling state has J_z = 0;
    - the circling centroid alone carries only μ_B/2.

## 7. Claims (status labels per research/00_PROGRAM.md)

| # | claim | status |
|---|---|---|
| C1 | Gordon split ψ†αψ = convection + ½∇×(ψ†βΣψ) + ½∂_t(ψ†(−iβα)ψ); Belinfante P = Re ψ†pψ + ¼∇×(ψ†Σψ) | ESTABLISHED (Gordon 1928, Belinfante 1939; exact forms here derived) + VERIFIED pointwise to 1e-14 |
| C2 | packet φ·u(k,↑): J_z = ½ for every σ; μ_z/μ_B = ⅓⟨(2E+1)/E²⟩ (1 − 1/2σ² wide; 0.225 at σ = 0.2) | VERIFIED (3 independent routes). Closed form: NEW-OBSERVATION for us; probably in the literature, not found |
| C3 | g = 2 is the ratio of the spin-term coefficients, ½ (charge) vs ¼ (momentum). Wide packets rotate rigidly, Ω_q = 2Ω_E = 1/(2σ²); g_hydro → 2 | VERIFIED; the rigid-rotation phrasing is NEW-OBSERVATION (moderately sure it is known in spirit: Ohanian) |
| C4 | g_hydro = 2⟨H⟩μ/(eJ) falls to 16/(3π) ≈ 1.70 as σ → 0; with M = m it falls to 0 | VERIFIED; the 16/(3π) is a Gaussian-moment artefact, not physics |
| C5 | μ ≤ ½ec⟨r_⊥⟩ holds at every σ; at most 72 % of the bound is used (σ ≈ 0.26 λ̄_C); 0.61 in the massless limit; ≈ 0.80/σ wide | VERIFIED |
| C6 | Local ε = Re ψ†Hψ < 0 in the outer tail of narrow positive-energy packets; local |j|/ρ = c on the sphere f = g | VERIFIED; NEW-OBSERVATION for us (the non-positive Dirac energy density is generally known) |
| C7 | μ does not need visible ZB: the circular-ZB state (a) has μ = μ_B with J = 0; (b) has J = ½ with μ = 0; μ follows ⟨βΣ_z⟩ | VERIFIED |
| C8 | The ZB centroid circle (radius ħ/2mc at c) carries ½⟨r⟩×⟨cα⟩ = μ_B/2, i.e. exactly the π-ring g = 1 value | VERIFIED; NEW-OBSERVATION (link to E5) |
| C9 | Huang's "spin/moment = ZB" holds only as an operator statement (the moment is interband); the literal circling-centroid picture fails | VERIFIED (numbers) / literature reading from the abstract only |

Caveats:
- This is a single-particle Dirac theory of free packets; there is no QED (no anomaly).
- The numbers depend on the spinor choice. The canonical spin is used here, and a helicity basis would give different finite-σ values.
- "Velocity field" Pc²/ε is meaningless where ε ≤ 0.
