# C2a — symbolic derivation of the five diagram classes

**Target (state in all outputs):** this measures the NON-SINGLET SU(2)
orientation / Skyrme coefficient (pion-direction legs, alternating flavour). Exact
Goldstone-ness makes `A0_total = 0` an EXACT requirement once the full set is
included. It does NOT measure the anomalous U(1)_A singlet (eta) sector.

Status of this note: framework, vertex structure, zero-momentum Dirac reductions,
and the BOX + CONTACT prefactors are derived and machine-verified below. The
TRIANGLE/BUBBLE/SUNSET flavour weights + symmetry factors follow the same scheme
and are completed before the MC of those classes is coded (P4 is the machine test).

## 1. Framework

Integrate out the constituent fermion with mass term `M(x) = m exp(i γ5 θ)`,
`θ = τ·π/f`. The pion effective action is
`W = −Tr ln(∂̸+m+ΔM) = const − Tr ln(1 + S ΔM)`,
`S = (∂̸+m)^{-1}`, `ΔM = m(iγ5θ − θ²/2 − iγ5θ³/6 + θ⁴/24 + …)`.
Expanding `−Tr ln(1+SΔM) = Σ_n [(−1)^n/n] Tr[(SΔM)^n]`, the 4-π part collects all
vertex compositions with four external θ's on one fermion loop.

## 2. Vertices (Dirac ⊗ flavour) — rider-#2 identities MACHINE-VERIFIED

Using `(τ·π)² = π² 𝟙` (the ε-term `i ε_abc π_a π_b τ_c` vanishes, antisym×sym):

| vertex | expression | Dirac | flavour (external legs) | m |
|---|---|---|---|---|
| V1 | `i m γ5 θ` | γ5 | `τ·π`  (1 leg, triplet) | m¹ |
| V2 | `−(m/2) π²` | 𝟙 | `π²` = δ-pair (2 legs, **singlet**) | m¹ |
| V3 | `−(i m/6) γ5 π²(τ·π)` | γ5 | δ-pair + `τ` leg (3 legs) | m¹ |
| V4 | `+(m/24) (π²)²` | 𝟙 | two δ-pairs (4 legs, **singlet**) | m¹ |

Verified: `(τ·π)²=π²𝟙`, `(τ·π)³=π²(τ·π)`, `(τ·π)⁴=(π²)²𝟙`.

## 3. Diagram classes (leg partition of the 4 external π's; #props = #vertices)

| class | vertices | props | Dirac vertex seq | m-power |
|---|---|---|---|---|
| BOX | (V1,V1,V1,V1) | 4 | γ5,γ5,γ5,γ5 | m⁴ |
| TRIANGLE | (V1,V1,V2) | 3 | γ5,γ5,𝟙 | m³ |
| BUBBLE | (V2,V2) | 2 | 𝟙,𝟙 | m² |
| SUNSET | (V1,V3) | 2 | γ5,γ5 | m² |
| CONTACT | (V4) | 1 | 𝟙 | m¹ |

All classes with ≥2 propagators contribute at O(k⁴); omitting them is H2. Their
different m-powers are physical — the loop `∫d⁴p S^n ~ [mass]^{4−n}` compensates,
so every class's A0 ~ [mass]⁴ and they can cancel. (Hence the common `1/f⁴` and the
per-class `m^n` must both be kept; one may NOT pull out a uniform `m⁴`.)

## 4. Zero-external-momentum Dirac reductions — MACHINE-VERIFIED

At `k→0` all propagators equal `S(p)=(−ip̸+m)/(p²+m²)`; the Dirac trace collapses
(`γ5 S γ5 = (ip̸+m)/(p²+m²)`, so `γ5Sγ5·S = 1/(p²+m²)`):

| class | `Tr_Dirac` at k=0 | verified |
|---|---|---|
| BOX  `Tr[(γ5S)⁴]` | `4/(p²+m²)²` | ✓ (max err 2e-13) |
| TRIANGLE `Tr[γ5Sγ5S·𝟙S]` | `4m/(p²+m²)²` | ✓ |
| BUBBLE `Tr[S²]` | `4(m²−p²)/(p²+m²)²` | ✓ |
| SUNSET `Tr[(γ5S)²]` | `4/(p²+m²)` | ✓ |
| CONTACT `Tr[S]` | `4m/(p²+m²)` | ✓ |

## 5. Flavour weights

External non-singlet assignment (matching the lineage box): legs `(0,1,2,3)`
carry `(τ¹,τ²,τ¹,τ²)`. Flavour weight of a loop ordering = `Tr_f[` product of the
leg τ's in loop order `]`, with V2/V4/V3 δ-pairs enforcing same-flavour partners.

**BOX (anchor) — MACHINE-VERIFIED:** the three inequivalent necklaces give
`Tr_f[τ¹τ²τ¹τ²]=−2`, `Tr_f[τ¹τ²τ²τ¹]=+2`, `Tr_f[τ¹τ¹τ²τ²]=+2` — exactly the
lineage `(−2,+2,+2)`. Uses `Tr[τ^aτ^bτ^cτ^d]=2(δ_abδ_cd−δ_acδ_bd+δ_adδ_bc)`.

**CONTACT — k-independent, derived:** a single vertex routes NET zero external
momentum through the one propagator, so `A0_contact` is the only contribution and
it is `k`-independent (contributes to A0 only, never O(k⁴)). Flavour/leg factor:
`(1/24)·δ⁴(π²)²` gives `(1/24)·8·Σ_{3 pairings}δδ = (1/3)·1` for `(1,2,1,2)`.
With the Tr-ln coefficient `(−1)^1/1` and `m·Tr[S]`:
`A0_contact = −(4m²/3)∫ d̃⁴p /(p²+m²)`  (`d̃⁴p ≡ VOL/(2π)⁴` MC measure).

## 6. Next (to complete this note before coding the class MC)
- TRIANGLE/BUBBLE/SUNSET: flavour weights (δ-pair placements for (1,2,1,2)) and
  symmetry factors from the multinomial expansion of `Tr[(SΔM)^n]` × the `1/n`
  necklace factor × the vertex `{i,−1/2,−i/6,1/24}` coefficients.
- Semi-analytic zero-momentum `A0_total` cancellation as a P4 pre-check (uses the
  verified §4 reductions), then the full momentum-routed MC and the P4 gate.
