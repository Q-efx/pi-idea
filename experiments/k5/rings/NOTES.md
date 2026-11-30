# K5.sa2: rings, g-factor, Kerr–Newman, Hestenes (H2, H3)

Definitions: g ≡ 2Mμ/(qL), M = E/c², where E is the total lab energy of the closed stationary system (its invariant mass). R_π = ħ/(2m_e c) = 1.9308e-13 m and λ̄_C = ħ/(m_e c) = 2R_π.

## Reproduce (from the project root, single-threaded, each run takes under 25 s)

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
.venv/bin/python experiments/k5/rings/a1_a2_general_g.py   # A1 theorem + counterexamples, A2 split
.venv/bin/python experiments/k5/rings/a3_self_fields.py    # A3 -> figures/k5/rings_self_fields.png
.venv/bin/python experiments/k5/rings/a4_stresses.py       # A4 -> figures/k5/rings_g_vs_speed.png
.venv/bin/python experiments/k5/rings/b_kerr_newman.py     # B1, B2 -> figures/k5/rings_kn_disk_source.png
.venv/bin/python experiments/k5/rings/c_hestenes.py        # C2
```

## Claims

| # | claim | status | evidence |
|---|---|---|---|
| A1 | If j = (q/E)·S everywhere, then μ = (q/2M)L, so g = 1 exactly, for any shape, radius or speed. Here M = E_total/c², with all γ factors included. Measured against the constituents' rest masses instead, g = 1/γ for a single-speed ring. | VERIFIED (sympy identity; 2000 random relativistic packets give g = 1.000000000000000) | a1 |
| A1′ | g ≠ 1 needs charge per energy to be non-uniform, or j not parallel to S. Example: a rigid disk of identical charged particles has g_E = ⟨γ⟩⟨r²⟩/⟨γr²⟩ < 1 (0.80 at a rim speed of 0.99c). | VERIFIED | a1 |
| A2 | Charge on R_q at v_q, a fraction f of the energy circulating on R_E at v_E: g = v_qR_q/(f·v_E R_E). Co-moving charge gives g = 1/f. μ = μ_B needs v_qR_q = ħ/m, so R_q ≥ λ̄_C. If everything co-rotates, L = ħ/2 then forces E_carrier ≤ E/2, and the rest of the energy must circulate less (a binder). | VERIFIED (algebra) | a1 |
| A3 | Self-fields of the charged light-speed ring: U_E = (α/π)ln(8R/a_w)·mc², U_B = (α/π)(ln(8R/a_w) − 2)·mc², L_f = (2α/π)(ln(8R/a_w) − 2)·(ħ/2), so L_f = 2U_B R/c. At a_w = r_e these are 1.46%, 1.00% and 2.0%; at a_w = Planck length they are 12%, 12% and 24%. Doubling the spin would need a_w ≈ 7e-107 m. | VERIFIED (field quadrature agrees with the closed forms to about 1e-4, a_w/R = 1e-2…1e-8) | a3, rings_self_fields.png |
| A3′ | Fields without a binder, at fixed E = mc²: g = 1/(1 − 2α/π) = 1.00467. This is an O(α) shift and does not match Schwinger's α/2π. | VERIFIED (algebra); not a mechanism | a3 |
| A4i | A self-bound relativistic string has τ0 = β²ε0, u = ε0(1+β²), p = βε0/c, and energy-transport speed βc/(1+β²). So g = 1 + v²/c² against E/c² (γ against the constituent rest energy). With L = ħ/2 and E = m_e c²: R = R_π(1+β²)/β and μ = μ_B(1+β²)/2. As v → c: R = λ̄_C, μ = μ_B, g = 2. | VERIFIED (sympy plus an independent 4-tensor quadrature, 6 digits) | a4, rings_g_vs_speed.png |
| A4ii | Null energy E_n held by a static binder, with the charge riding on the null energy: g = E/E_n. von Laue plus the DEC give: string binder E_b ≥ E_n, so g ≥ 2 (equality when τ = ε); membrane or bulk binder E_b ≥ E_n/2, so g ≥ 3/2. EM fields never provide in-plane tension: the sum of their two smallest principal stresses is ≥ 0. | VERIFIED (sympy; 2e5 random E,B) | a4 |
| A4iii | For any light-speed ring with L = ħ/2: E_circ·T_trip = πħ exactly, and E_total·T/ħ = π·g. So g = 2 means the circulating half turns by π per trip and the total turns by 2π, at R = λ̄_C. | VERIFIED (algebra) / NEW-OBSERVATION in this phrasing (the string-binder trick itself is in Lynden-Bell 2004, see below) | a4 |
| B1 | Kerr–Newman: a = J/(Mc) and μ = Q·a·c in SI, μ = Q·a in Gaussian units, so g = 2. For the electron a = R_π exactly and μ = μ_B exactly (no anomaly). GM/c² = 6.76e-58 m, r_Q = 1.38e-36 m, a/(GM/c²) = 2.85e44, (a² + r_Q²)/(GM/c²)² = 8.1e88. The singularity is naked, and r_Q > GM/c² on its own. | VERIFIED; KN as electron model: SPECULATIVE / not accepted | b |
| B2 | Appell field (principal branch, cut on the disk ρ < a). Disk charge σ = −Qa/[2π(a²−ρ²)^{3/2}] < 0 everywhere; current K/σ = cρ/a (rigid rotation, Ω = c/a); singular positive rim, enclosed charge Qa/√(a²−ρ1²) → ∞, moving at exactly c; total μ = Qa. Not superluminal (|K| ≤ c|σ|), but it has negative charge and a singular rim with infinite field energy (∝ 1/d). | VERIFIED (jumps to 5e-15; Gauss and Ampère loops; far-field dipole) | b, rings_kn_disk_source.png |
| C1 | Hestenes 1990 assumes the electron moves on a light-like helix with ω0 = 2mc²/ħ and r0 = ħ/(2mc) (diameter λ̄_C), and spin S = m ω0 r0² = ħ/2. He *asserts* that the circulation explains the magnetic moment, but in the text I extracted he does not compute it. Hestenes 2008 (arXiv:0802.2728) *defines* the dipole moment as (q/m_e)S (eq. 141), which is g = 2 by construction, and in Sec. IX.A writes that the zitter Lagrangian "appears to presume the electron magnetic moment". | literature, as read | — |
| C2 | Kinematics at r = ħ/2mc, ω = 2mc²/ħ, v = c gives L = ħ/2 and μ = μ_B/2, so g = 1. At the de Broglie frequency mc²/ħ (r = ħ/mc) it gives L = ħ and μ = μ_B, so g = 1. The ZB/de Broglie frequency ratio of 2 is exactly the g gap. g = 2 comes from an extra assumption, not from the kinematics. | VERIFIED (sympy) | c |

Comparison with [K5] P10, which I read only after posting my own A4 result: I agree with all of P10. Points P10 did not cover are the membrane-binder bound g ≥ 3/2, the identity E_total·T/ħ = π·g, and the fact that EM fields cannot supply binding.

## Literature

Confirmed means I opened the record or text myself.

- B. Carter, "Global structure of the Kerr family of gravitational fields", Phys. Rev. 174, 1559–1571 (1968). The bibliographic record is confirmed (INSPIRE). The g = 2 statement is confirmed only second-hand: Lynden-Bell 2004 quotes "Carter's observation… all Kerr metrics have the same gyromagnetic ratio, 2, as the Dirac electron". I did not read Carter's text.
- W. Israel, "Source of the Kerr metric", Phys. Rev. D 2, 641–646 (1970). The abstract (INSPIRE) describes a disk source spanning the ring singularity. Negative surface densities and an infinite positive rim are reported by a secondary source (R. Bock, arXiv:0806.1674), so these details are to verify in Israel's original.
- D. Lynden-Bell, "A magic electromagnetic field", astro-ph/0207064 (2002, conference proceedings): G = 0 limit of KN, g = 2, "charges of both signs" near light speed. Also D. Lynden-Bell, "Electromagnetic magic: the relativistically rotating disk", Phys. Rev. D 70, 105017 (2004), gr-qc/0410109, which gives the same σ = −qa/[2π(a²−r²)^{3/2}] and Ω = c/a as B2. That paper balances the edge stress with "a string loop… with energy per unit length equal to its tension"; the loop's energy equals the field energy at equilibrium, and g becomes 3.46 for his disk. This is the same binder mechanism as A4ii.
- A. Burinskii, "The Dirac–Kerr–Newman electron", Grav. Cosmol. 14, 109–122 (2008), arXiv:hep-th/0507109 (record confirmed; content not studied). "Microgeon with Kerr metric" (1974) is to verify.
- D. Hestenes, "The zitterbewegung interpretation of quantum mechanics", Found. Phys. 20, 1213–1232 (1990), DOI 10.1007/BF01889466. Confirmed; the text was read from the author's PDF.
- D. Hestenes, "Zitterbewegung in quantum mechanics", Found. Phys. 40, 1–54. The year (2009 online / 2010 issue) is to verify. I read the arXiv preprint 0802.2728 (2008).
- A. O. Barut and N. Zanghi, "Classical model of the Dirac electron", Phys. Rev. Lett. 52, 2009–2012 (1984). The record is confirmed; I did not read the text, so its g claims are to verify.
