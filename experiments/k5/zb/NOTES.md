# K5.sa1: Is Zitterbewegung the π ring? (hypothesis H1)

Units: ħ = m = c = 1. Then λ̄_C = ħ/(mc) = 1, R_π = ħ/(2mc) = 0.5, the ZB angular frequency is 2mc²/ħ = 2, and the ZB period is πħ/mc² = π.

SI values (scipy.constants, electron):

| quantity | value |
|---|---|
| λ̄_C | 3.861593e-13 m |
| R_π | 1.930796e-13 m |
| ω_ZB = 2mc²/ħ | 1.552688e21 rad/s |
| f_ZB | 2.471180e20 Hz |
| T_ZB = πħ/mc² | 4.046650e-21 s |
| τ⊥ = πħ/2mc² | 2.023325e-21 s |
| ħ/mc² (time unit) | 1.288089e-21 s |

## Reproduce (from the project root; total about 7 min, one job at a time)

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k5/zb/zb1d_checks.py   # ~5 s  : solver checks      -> zb_1d_checks.png
.venv/bin/python experiments/k5/zb/zb1d.py          # ~3 min: 1D physics          -> zb_1d_{xt,amp_vs_width,theta_p0,spectrum,decay}.png
.venv/bin/python experiments/k5/zb/zb2d.py          # ~30 s : 2D, 256^2 grids     -> zb_2d_traj.png
.venv/bin/python experiments/k5/zb/zb3d.py          # ~20 s : 3D 4-spinor, 64^3   -> zb_3d_orbits.png
.venv/bin/python experiments/k5/zb/crosslink.py     # ~5 s  : orthogonality time  -> zb_crosslink.png
```

`zb1d.py A B C D E` reruns only the selected parts. The numbers are also written to `zb{1d,2d,3d}_results.json`. The shared code is in `zbcore.py`.

## 1. Analytic expectation (derived before the numerics; see the scratchpad entries `[K5.sa1]`)

### Free 1D Dirac equation

H = σ_x p + σ_z. For a single momentum p, H_p = E_p (n_p·σ) with n_p = (p, 0, 1)/E_p.

- In the Heisenberg picture dσ/dt = 2E_p n_p × σ, so the Bloch vector **precesses about n_p at rate 2E_p**.
- The velocity v = σ_x commutes with p. Hence ⟨v⟩(t) = ∫|ψ_p|² s_x^{(p)}(t) dp holds **exactly**, and ⟨x⟩(t) follows by integration (Ehrenfest).
- For ψ = Gaussian × χ(θ) = (cos θ/2, sin θ/2) with Bloch vector s = (sin θ, 0, cos θ):

```
<x>(t) = x0 + v_d t + ∫|g(p)|² a_p sin(2E_p t) dp
a_p    = (sinθ − p cosθ)/(2E_p³) = sin(θ − arctan p)/(2E_p²)       [× ħ/(mc) in SI]
v_d    = ⟨p (p sinθ + cosθ)/E_p²⟩
```

Dimension check: in SI, a_p = (ħ/2mc)·(mc²/E)²·sin(angle between s and n_p), which is a length.

**Wide packet at rest:** amplitude R_π sinθ (1 − 3/(8σ²)).

**Narrow packet:** X(t) → |g(0)|² F(t). The first-period amplitude is then A → κ·(σ/λ̄_C)·R_π sinθ with **κ = 1.1136**, computed numerically from F(t) = ∫ sin(2E t)/(2E³) dp. The cruder "initial" estimate R_π sinθ⟨(mc²/E)³⟩ gives 1.596 instead of 1.11.

**Decay:** stationary phase at the band edge (p = 0, ω = 2) gives envelope → R_π sinθ·√2·(σ/λ̄_C)·(ħ/(mc²t))^{1/2}, a t^(−1/2) law in 1D. In general the law is t^(−d/2): t^(−1) in 2D and t^(−3/2) in 3D. If the amplitude vanishes linearly at p = 0 (θ = 0, p0 ≠ 0), the law becomes t^(−3/2) in 1D.

### 3D at rest

Take ψ = (a u, b w) with 2-spinors u, w. Then ⟨r⟩(t) − centre = Im[a* b A e^{2it}] with A = u†σw. Fierz identities give:

- A·A = (u†w)²
- |A|² = 2 − |u†w|²
- Re A × Im A = −(ŝ_u − ŝ_w)/2

So the orbit is an ellipse with semi-axes 2|ab| R_π · (1, √(1 − |u†w|²)), traversed right-handedly about ŝ_u − ŝ_w:

- **line** if w ∝ u (same spin)
- **circle** if u ⊥ w (opposite spins)

## 2. Checks

All checks are in `zb1d_checks.py`, figure `zb_1d_checks.png`.

| check | result |
|---|---|
| Split-step (Strang: α·p exact in k space, β+V exact in x space) vs exact propagator exp(−iH_k t) = cos(E t) − i sin(E t) H_k/E; σ=2, p0=0.5, complex spinor, T=4π | error ∝ dt^**2.001**. ‖Δψ‖ = 2.5e-5 and max\|Δ⟨x⟩\| = 3.8e-5 at dt = 0.0061. In the time-trace figure (dt = π/1600): max\|x_split − x_exact\| ≤ 4.9e-6. |
| Grid ⟨x⟩ (from \|ψ(x)\|²) vs per-k Bloch formula vs continuum quadrature | agree to ≤ 6e-15 (three parameter sets). |
| Constant potential V0 = 0.37 | split-step gives exp(−iV0T)·ψ to 7.5e-14, so the potential slot is wired correctly. |
| Resolution, σ = 0.05 | A/R_π = 0.055607 for every dx ≤ 0.04 (k_Nyq ≥ 8σ_p), L = 40 or 80. **Under-resolved grids inflate the ZB**: 0.0847 at k_Nyq = 2σ_p and 0.178 at k_Nyq = σ_p. Production grids use k_Nyq ≥ 18σ_p. |
| Control: P₊ψ or P₋ψ (single-sign energy) | peak-to-peak ⟨v⟩ ≤ 7e-16; ⟨x⟩ is linear to 9e-15. **No trembling.** |
| 1D long-time runs (per-k formula) vs FFT ⟨x⟩ on the same grid | ≤ 2e-13 |

## 3. Results

Status labels follow 00_PROGRAM.md.

### 1D (`zb1d.py`)

**Frequency at rest: VERIFIED.**
- Zero-crossing frequency over the first 3 periods: 2.0001 (σ = 50) to 2.0025 (σ = 10) to 2.031 (σ ≈ 1.6). It equals 2⟨E⟩ early on.
- Spectral peak of ⟨v⟩−v_d (one-sided cosine transform over t ≤ 400): 2.0019 (σ = 10), 2.0051 (σ = 1), 2.0052 (σ = 0.2). The bin width is 0.016.
- The peak sits at the band edge 2mc²/ħ for all widths: a 1/√(ω−2) van-Hove edge with a tail to higher ω for narrow packets.

**Moving packet: VERIFIED. This contradicts the plain "2mc²/ħ".**
- The frequency is 2E_{p0}/ħ: the measured zero-crossing ω/2E0 − 1 is ≤ 1.2e-3 for p0 ∈ [0, 3] at σ = 10. For example ω = 6.322 vs 2E0 = 6.325 at p0 = 3.
- The amplitude is |sinθ − p0 cosθ|/(2E0³), measured to ≤ 1.9e-3 R_π. At θ = π/2, p0 = 3 it is 0.032 R_π.
- With θ = 0 (spin-up spinor (1,0)) a moving packet trembles even though it does not at rest. The maximum is 0.385 R_π at p0 = 1/√2.
- At p0 = tanθ the amplitude vanishes, because the spinor is then the exact positive-energy spinor.

**Amplitude vs mixing angle: VERIFIED.** At σ = 10, p0 = 0: A = R_π|sinθ|(1 − 3/(8σ²)) to 3.2e-6. θ = 0 gives no trembling.

**Amplitude vs width: VERIFIED.** First-period half peak-to-peak, θ = π/2, p0 = 0:

| σ/λ̄_C | 0.05 | 0.1 | 0.23 | 0.5 | 1.08 | 2.3 | 5 | 10.8 | 50 |
|---|---|---|---|---|---|---|---|---|---|
| A/R_π | 0.0556 | 0.119 | 0.251 | 0.488 | 0.772 | 0.936 | 0.985 | 0.997 | 0.99985 |
| drift v_d/c | 0.884 | 0.771 | 0.584 | 0.344 | 0.142 | 0.041 | 0.0097 | 0.0021 | 0.0001 |

The grid matches the continuum analytic curve to 1.2e-4 R_π. **R_π is the upper bound, reached only for wide packets** (σ ≳ 3λ̄_C). Narrow packets give A ≈ 1.11 (σ/λ̄_C) R_π, and they mostly run away at nearly c instead of trembling. Figure: `zb_1d_amp_vs_width.png`.

**Decay: VERIFIED.**
- Fitted late-time slope −0.500 for σ = 0.5, 1, 2, 4. The envelope matches √2 σ t^(−1/2) R_π.
- θ = 0, p0 = 1: fast decay (the ± parts separate in space), then slope −1.500.
- The dephasing onset is t ≈ 2σ²/λ̄_C² · ħ/mc². For σ = 10λ̄_C that is ≈ 2.6e-19 s, about 64 ZB periods.

### 2D (`zb2d.py`, H = σ·p + σ_z, 256² grids)

**Circle: VERIFIED.** Wide packet at rest, σ = 5:
- a/b = 1.0003; the fitted ω = 2.0195 equals 2⟨E⟩.
- Radius = 0.980·R_π√(1−⟨σ_z⟩²) for ⟨σ_z⟩ = 0, ±0.5, 0.866: radii 0.4902, 0.4245, 0.2451.
- Mean speed = 0.99c·√(1−⟨σ_z⟩²).
- The factor 0.98 = 1 − 2σ_p² is the width correction; σ = 10 gives 0.995.
- The orbit passes through the start point. Its centre lies at R_π(−sinφ, cosφ)·(width factor) relative to the start, so the start velocity points along the in-plane Bloch vector.

**Sense of rotation: VERIFIED.** It is counter-clockwise about +z for +m and clockwise for −m; the sign of the mass term sets it.

**Narrow packets: VERIFIED.** The orbit becomes a slightly elliptic inward spiral. Fitted semi-axes / R_π:

| σ | 0.25 | 0.5 | 1 | 2 | 5 | 10 |
|---|---|---|---|---|---|---|
| major | 0.104 | 0.303 | 0.648 | 0.888 | 0.980 | 0.995 |
| minor | 0.088 | 0.287 | 0.633 | 0.881 | 0.980 | 0.995 |

The analytic quadrature agrees to 1e-3. For σ ≲ 0.5 the orbit is no longer an ellipse: the fit residual is 0.36 to 0.58.

**Decay: VERIFIED.** The 2D decay slope is −1.000 (radial quadrature).

**The literal π ring: VERIFIED, with conditions.** Radius R_π, speed c and period πħ/mc² occur only for ⟨σ_z⟩ = 0, an equal ± energy mixture, in the wide-packet limit, and only transiently.

### 3D spin structure (`zb3d.py`, Dirac representation, 64³, σ = 4)

The Fierz identities hold to ≤ 2e-15 on 2000 random pairs.

Grid semi-axes are uniformly 0.962 × analytic (the width factor at σ = 4). Orientations match the analytic prediction to |cos| = 1.0000.

| case | analytic orbit | grid (σ=4) | ⟨Σ⟩ | ⟨βΣ⟩ |
|---|---|---|---|---|
| u = w = ↑, equal | **line along z**, half-length R_π | 0.962 R_π, along z | (0,0,1) | 0 |
| u = w = ↑, \|a\|²=0.8 | line along z, 0.8 R_π | 0.770 R_π | (0,0,1) | (0,0,0.6) |
| u = w = +x, equal | line along x | along x | (1,0,0) | 0 |
| u = ↑, w = ↓, equal | **circle in xy**, R_π, right-handed about +z | 0.962/0.954 R_π, normal +z | **0** | (0,0,1) |
| u = ↑, w = ↓, \|a\|²=0.8 | circle in xy, 0.8 R_π = R_π√(1−⟨Σz⟩²) | 0.770/0.763 R_π | (0,0,0.6) | (0,0,1) |
| u = ↑, w = +x, equal | ellipse (R_π, 0.707 R_π); major axis (1,0,1)/√2 ∥ ⟨Σ⟩; normal (−1,0,1)/√2 ∥ ⟨βΣ⟩ | (0.962, 0.675) R_π, same axes | (½,0,½) | (−½,0,½) |
| random u, w | ellipse, normal predicted | normal matches to 1.0000 | | |

- **Circle radius vs ⟨Σz⟩ (opposite spins): VERIFIED.** The circle radius is R_π√(1 − ⟨Σ_z⟩²), exact at rest (to 1e-16).
- **Width dependence: VERIFIED.** The opposite-spin circle has semi-axes 0.77/0.73 (σ = 1.5), 0.86/0.83 (σ = 2), 0.962/0.954 (σ = 4) and 0.990/0.988 (σ = 8) in units of R_π. The small O(σ_p²) ellipticity is elongated along the initial velocity, as in 2D.

**Answer to "is the ZB circular in the plane ⊥ the spin?"**

With spin read as ⟨Σ⟩, the standard Dirac spin, the general claim is **REFUTED**:
- When the ± parts have the same spin, the trembling is **linear and along the spin**.
- The circle needs opposite spins in the ± parts. Its radius R_π√(1−⟨Σ_z⟩²) shrinks as the net spin grows, so the full R_π circle has ⟨Σ⟩ = 0.
- For a general equal mixture, ⟨Σ⟩ lies *in* the orbit plane, along the major axis.

What does hold is narrower: for equal weights the orbit normal is ∥ ⟨βΣ⟩ (∝ ŝ_u − ŝ_w).

**NEW-OBSERVATION (moderate confidence, low significance).** At equal weights the kinematic product m⟨r⟩×⟨v⟩ = (ħ/2)⟨βΣ⟩ exactly (checked on 2000 random spinors). This is not a conserved angular momentum, because ⟨p⟩ = 0. It fails for unequal weights. It is the π-ring arithmetic m·R_π·c = ħ/2 again.

### Cross-link with K4 (`crosslink.py`, `zb_crosslink.png`)

- **Two-level, VERIFIED/ESTABLISHED arithmetic.** For (|+mc²⟩+|−mc²⟩)/√2 the overlap is cos(mc²t/ħ). It is first orthogonal at **τ⊥ = πħ/(2mc²) = 2.0233e-21 s, exactly half the ZB period**. This saturates Mandelstam–Tamm (ΔE = mc²) and, for the two-level system, Margolus–Levitin with E_min = −mc². The free Dirac spectrum is unbounded below, so Margolus–Levitin is not meaningful for packets.
- At τ⊥ the particle is back at its 1D centre with velocity reversed (⟨v⟩: +1 → −0.995 at σ = 10). In 2D it sits at the antipode of the ZB circle, λ̄_C from the start.
- After one full ZB period ψ → −ψ0, a global phase of exactly π: E·T/ħ = mc²·(πħ/mc²)/ħ. This is the E5 "half phase turn per trip", but it is a restatement of T = πħ/mc², not new physics.
- **Packets.** The overlap is real for θ = π/2, so it passes through zero exactly:

| σ | t*/(π/2) | τ_MT/(π/2) | MT bound |
|---|---|---|---|
| 10 | 0.99875 | 0.99875 | saturated |
| 1 | 0.903 | 0.894 | not quite saturated |
| 0.3 | 0.602 | 0.515 | t*/τ_MT = 1.17 |

- With unequal mixing (θ = π/3) the state is never orthogonal: min|overlap| = 0.4994 ≈ |cosθ|.

## 4. What did not work or contradicts the brief's expectations

- **"Frequency 2mc²/ħ".** This holds only for packets at rest. A moving packet trembles at 2E/ħ, and narrow packets show a broad spectrum above 2mc²/ħ, with the peak at the band edge.
- **"Amplitude of order ħ/2mc".** This is an upper bound, reached only for wide packets with an equal ± mix at rest. The amplitude scales as sinθ, √(1−⟨σz⟩²) or 2|ab|, falls as (mc²/E)² per momentum, and narrow packets give A ≈ 1.11 σ/λ̄_C · R_π. It always decays in time (t^(−d/2)).
- **"Circle ⊥ spin".** This is refuted for the Dirac spin ⟨Σ⟩; see the 3D section.
- **My own PRED 8 detail was wrong** and was corrected before running: the packet overlap reaches exactly zero, not a nonzero minimum π/(16σ²).
- **Method lessons, fixed in the scripts:**
  - A PCA orbit measure over a fixed window [0, π] gave a spurious 0.9% ellipticity, because ω = 2.02 ≠ 2. It was replaced by a least-squares ellipse fit with ω free.
  - A Hann window on a decaying ⟨v⟩ biased the spectral peak (2.816 vs 2.828). It was replaced by a one-sided cosine transform.
  - Linear interpolation across oscillations had faked a grid-vs-formula mismatch; the comparison is now made at identical times.
- **Physics caveat (to verify in the literature).** All ZB here needs negative-energy components. A positive-energy-only state shows none (the control above). Thaller's book reportedly interprets ZB as particle–antiparticle interference; I confirmed this only through a secondary citation.

## 5. Literature (checked by web search, 2026-11-30)

- Gerritsma, Kirchmair, Zähringer, Solano, Blatt, Roos, "Quantum simulation of the Dirac equation", *Nature* **463**, 68–71 (2010), doi:10.1038/nature08688, arXiv:0909.0674. **Confirmed.** This is a 1D Dirac simulation with one trapped ⁴⁰Ca⁺ ion; it measured ZB for different ± superpositions.
- E. Schrödinger (1930), Sitzungsber. Preuss. Akad. Wiss., Phys.-Math. Kl. The paper is confirmed via secondary sources as the origin of ZB. The volume and pages (vol. 24, p. 418?) are **to verify**.
- B. Thaller, *The Dirac Equation*, Springer (Texts and Monographs in Physics, 1992). **Confirmed** as a book; the ZB section and pages are to verify.
- The width dependence and decay of ZB for Gaussian packets are surely in the literature (e.g. Lock, Am. J. Phys. 1979: **to verify**). I did not verify any specific prior statement of κ = 1.11 or of the √2σ t^(−1/2) envelope.
