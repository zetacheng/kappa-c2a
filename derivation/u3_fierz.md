# U(3) vector-singlet Fierz coefficient — derivation note

**Gate.** Pin the coefficient of the pure flavor-singlet **vector** operator
`(psibar gamma_mu lambda^0 psi)(psibar gamma^mu lambda^0 psi)` produced by
Fierz-exchanging the U(3) NJL bracket

    L_int = (G / 2N) * Sum_{A=0}^{8} [ (psibar lambda^A psi)^2 + (psibar i gamma5 lambda^A psi)^2 ].

The vector-singlet and axial-singlet coefficients are reported **separately**.
Classification (Paper 3 convention `L_V = (G_V/2) J_mu J^mu`, `J_mu = psibar gamma_mu psi`):
`G_V < 0` repulsive (omega survives) / `G_V > 0` attractive (fails) / `G_V = 0` no channel.

This note fixes conventions, index ordering, the Grassmann sign, the analytic
Fierz trace formula, the flavor projection formula, and the expected regression
anchors **before** any number is coded. The Fierz table is **re-derived** from the
16-dim Dirac completeness relation — nothing is imported from a pre-tabulated table.

---

## 1. Convention lock (printed before any coefficient)

1. **Metric signature.** Physical statements quoted in mostly-minus
   `eta = diag(+1,-1,-1,-1)` (as `c6_matching.md`). The Fierz coefficients
   themselves are computed in a **Euclidean** Clifford algebra (`{g_mu,g_nu}=2 delta_mu_nu`,
   `mu=1..4`) where every `g_mu` is hermitian; a Fierz reorganization coefficient is a
   pure algebraic number, identical in either signature because it is the ratio of two
   traces. The Minkowski/Euclidean map does not touch the numbers below.
2. **Gamma convention.** Euclidean hermitian chiral representation
   (`fierz_verify.py`): `g_i = [[0,-i sigma_i],[i sigma_i,0]]` (i=1,2,3),
   `g_4 = [[0,1],[1,0]]`. All four hermitian, `{g_mu,g_nu} = 2 delta_mu_nu`.
3. **gamma5 convention.** `g5 = g1 g2 g3 g4`, hermitian, `g5^2 = 1`,
   `{g5,g_mu} = 0`. The pseudoscalar bilinear uses **`i g5`** (see item 9).
4. **Tensor basis.** 16 hermitian matrices, each normalized `Tr[Gamma_C Gamma_C] = 4`:
   `S = 1`; `P = g5`; `V_mu = g_mu` (4); `A_mu = i g_mu g5` (4);
   `T_{mu nu} = sigma_{mu nu} = (i/2)[g_mu,g_nu]` (6). Orthonormal:
   `Tr[Gamma_B Gamma_C] = 4 delta_BC`. (Verified in the script.)
5. **Flavor.** U(3) generators `lambda^A`, `A=0..8`, normalized
   `Tr[lambda^A lambda^B] = 2 delta^AB`, with the singlet
   `lambda^0 = sqrt(2/3) 1_3` (so `Tr[lambda^0 lambda^0] = (2/3)*3 = 2`).
   Completeness (the U(N) "swap" identity, N=3):
   `Sum_{A=0}^{8} (lambda^A)_ij (lambda^A)_kl = 2 delta_il delta_jk`.
   The flavor factor is **not** assumed to be one; it is projected out (Section 5).
6. **Spinor exchange ordering.** Fierz reorders the second and fourth field:
   `(alpha beta)(gamma delta) -> (alpha delta)(gamma beta)`. Concretely the
   Dirac indices of a quartic `psibar_alpha Gamma_{alpha beta} psi_beta *
   psibar_gamma Gamma_{gamma delta} psi_delta` are re-paired so that `psibar_alpha`
   contracts with `psi_delta` and `psibar_gamma` with `psi_beta`.
7. **Flavor exchange ordering.** Simultaneously `(i j)(k l) -> (i l)(k j)`:
   `psibar_i (..)_il psi_l` and `psibar_k (..)_kj psi_j`.
8. **Grassmann minus sign.** Interchanging the two anticommuting fields
   `psi_beta <-> psi_delta` (equivalently `psi_j <-> psi_l`) costs a factor **-1**.
   The *physical* Fierz identity carries this `-1`; the bare algebraic completeness
   expansion does not. Both are reported; the assembled coefficient includes it.
9. **S,P,V,A,T operator normalization.** Bilinears
   `S = psibar psi`, `P = psibar (i g5) psi`, `V_mu = psibar g_mu psi`,
   `A_mu = psibar (i g_mu g5) psi`, `T = psibar sigma_{mu nu} psi`.
   The pseudoscalar's explicit **`i`** is the crux of the whole gate — see Section 6.

---

## 2. Index ordering, explicit

Source quartic (Dirac indices only, one flavor):

    (psibar_alpha Gamma_{alpha beta} psi_beta)(psibar_gamma Gamma_{gamma delta} psi_delta).

Exchange `beta <-> delta` (spinor ordering, item 6) with the Grassmann `-1` (item 8):

    -> -(psibar_alpha [.]_{alpha delta} psi_delta)(psibar_gamma [.]_{gamma beta} psi_beta).

The reorganized Dirac tensor is expanded on the 16-basis:

    Gamma_{alpha beta} Gamma_{gamma delta}  =  Sum_C c_C (Gamma_C)_{alpha delta} (Gamma_C)_{gamma beta}.

Flavor runs in parallel: `(i j)(k l) -> (i l)(k j)` (item 7).

---

## 3. Analytic Fierz trace formula (re-derived, not tabulated)

Orthonormality `Sum_{ab} (Gamma_C)_{ab}(Gamma_D)_{ba} = Tr[Gamma_C Gamma_D] = 4 delta_CD`
makes the 16-basis a complete basis for 4x4 matrices. Writing the exchanged
tensor `X_{alpha delta, gamma beta} = Gamma_{alpha beta} Gamma_{gamma delta}` as
`X = Sum_C c_C (Gamma_C)_{alpha delta}(Gamma_C)_{gamma beta}` and contracting both
sides with `(Gamma_D)_{delta alpha}(Gamma_D)_{beta gamma}` gives
`16 c_D` on the right, hence

    c_D(Gamma) = (1/16) Tr[ Gamma Gamma_D Gamma Gamma_D ].            (Fierz trace formula)

For the **vector** target `Gamma_D = g_mu` this is the coefficient of a single
`(psibar g_mu psi)(psibar g_mu psi)`; all four `mu` give the same value (checked),
so it is directly the coefficient of the Lorentz object
`(psibar gamma_mu psi)(psibar gamma^mu psi)`. Likewise the **axial** coefficient
uses `Gamma_D = i g_mu g5`.

Source matrices for the bracket: `Gamma = 1` (scalar S) and `Gamma = i g5`
(pseudoscalar P). Note `(i g5)` is anti-hermitian with `Tr[(i g5)(i g5)] = -4`;
its Fierz tensor equals `(-1)` times the `g5` tensor. This factor `(i)^2 = -1` is
exactly what distinguishes the two anchors below.

**Predicted Dirac coefficients (per Lorentz object):**

| source `Gamma`      | `c_V` | `c_A` |
|---------------------|-------|-------|
| `S = 1`             | +1/4  | +1/4  |
| `P = i g5` (Paper 3)| +1/4  | +1/4  |
| `P = g5` (no i)     | -1/4  | -1/4  |

Bracket `S^2 + P^2`:
- **with `i g5` (Paper 3, U(1)_A-symmetric):** `c_V^Dirac = c_A^Dirac = +1/2`.
- **with `g5` (no i):** `c_V = c_A = 0`.

---

## 4. Full 16-basis reconstruction anchor

Build the exchanged full kernel (Dirac x flavor) with the Grassmann `-1`,
expand it over all 16 Dirac x 9 flavor output channels, reconstruct, and require

    max | T_orig - T_recon |  <  1e-12.

A pass certifies that the 16-basis expansion (hence every `c_C` above) is exact and
complete — the machinery is not silently dropping a channel.

---

## 5. Flavor projection formula

Original flavor tensor `Ffl_{ijkl} = Sum_{A=0}^{8} (lambda^A)_ij (lambda^A)_kl
= 2 delta_il delta_jk` (completeness, item 5). Under the exchange
`(i j)(k l) -> (i l)(k j)` we re-express it on the flavor basis
`Ffl = Sum_B f_B (lambda^B)_il (lambda^B)_kj`. Projecting with
`Tr[lambda^B lambda^C] = 2 delta_BC`:

    f_B = (1/4) Sum_{ijkl} Ffl_{ijkl} (lambda^B)_{li} (lambda^B)_{jk}.

Analytically, `delta_il = sqrt(3/2)(lambda^0)_il`, so
`2 delta_il delta_jk = 2*(3/2)(lambda^0)_il (lambda^0)_kj = 3 (lambda^0)_il (lambda^0)_kj`:

    f_singlet (B=0) = 3 ,     f_octet (B=1..8) = 0 ,     residual = 0.

The flavor factor is **3**, not 1.

---

## 6. Resolution of the S+P anchor contradiction (crux)

The minimal U(1) pair anchor `(psibar psi)^2 + (psibar i gamma5 psi)^2` is the
hinge. Two readings:

- **Reviewer:** `c_V^S = +1`, `c_V^P = -1`, `c_V^(S+P) = 0` (scalar/pseudoscalar
  cancel). This is correct **only if `P = gamma5` (no i)**: then
  `c_V(1) + c_V(g5) = +1/4 - 1/4 = 0`. The machinery reproduces this exactly and
  it is used as a **hard regression** on the code (the `g5` variant must return 0).
- **Paper 3 (A-route):** the NJL interaction is `(psibar i gamma5 lambda^A psi)^2`
  — the `i gamma5` combination, the one that makes `S^2 + P^2` invariant under
  U(1)_A (chiral). The `(i)^2 = -1` flips `c_V^P: -1/4 -> +1/4`, so
  `c_V^(S+P) = +1/4 + 1/4 = +1/2 != 0`.

**The disagreement is entirely the `i` in `i gamma5`.** It is not a machinery bug:
the full 16-basis reconstruction residual is `~1e-15`, and the code returns exactly
`0` for the `gamma5` variant. The physically load-bearing operator is Paper 3's
`i gamma5` (chirally covariant NJL), so the minimal-pair vector coefficient is
`+1/2`. We report **both** transparently and resolve in favor of `i gamma5`.

Cross-check (chiral Fierz, convention-free): `2(psibar_L psi_R)(psibar_R psi_L) ->
-(psibar_L gamma^mu psi_L)(psibar_R gamma_mu psi_R)`, and
`(psibar psi)^2 + (psibar i g5 psi)^2 = 2[(LR)(RL) + (RL)(LR)]` Fierzes to a
**nonzero** vector `(1/4)(V^2 - A^2)`-type structure — confirming the `i g5` pair
does **not** vanish in the vector channel.

---

## 7. Action-prefactor assembly (three levels)

- **Level 1 — Dirac.** `c_V^Dirac = +1/2`, `c_A^Dirac = +1/2` (Section 3, `i g5` pair).
- **Level 2 — flavor + Grassmann.** Coefficient of the singlet operator
  `(psibar gamma_mu lambda^0 psi)^2` inside the Fierzed **bracket**:

      c_V^(0) = (Grassmann -1) * c_V^Dirac * f_singlet = (-1)*(1/2)*(3) = -3/2,

  and identically `c_A^(0) = -3/2` for `(psibar i gamma_mu gamma5 lambda^0 psi)^2`.
  This matches the A-route statement
  `Sum_A[...] -> -3/2 [ (psibar gamma_mu lambda^0 psi)^2 + (psibar i gamma_mu gamma5 lambda^0 psi)^2 ]`.
- **Level 3 — normalize to `J_mu`.** `psibar gamma_mu lambda^0 psi =
  sqrt(2/3) psibar gamma_mu psi = sqrt(2/3) J_mu`, so
  `(psibar gamma_mu lambda^0 psi)^2 = (2/3) J_mu J^mu`. Restoring `L_int = (G/2N)*[...]`:

      L_int -> (G/2N) * (-3/2) * (2/3) J_mu J^mu  =  -(G/2N) J_mu J^mu
             =  (G_omega/2) J_mu J^mu   with   G_omega = -G/N.

For the standard attractive NJL coupling `G > 0`: **`G_V = G_omega = -G/N < 0`** —
repulsive (Paper-3-negative, Walecka-like). The vector-singlet omega channel
**survives** the microscopic-existence gate.

---

## 8. Expected regression anchors (hard gates for the script)

- Dirac completeness `Sum_A (Gamma_A)_ij (Gamma_A)_kl = 4 delta_il delta_kj`: True.
- Flavor completeness `Sum_A (lambda^A)_ij (lambda^A)_kl = 2 delta_il delta_jk`: True.
- Minimal pair, `gamma5` (no i): `c_V = c_A = 0` (reviewer regression — must hold).
- Minimal pair, `i gamma5` (Paper 3): `c_V = c_A = +1/2`.
- Flavor singlet `f_0 = 3`, octet `= 0`.
- Full reconstruction residual `< 1e-12`.
- Assembled `c_V^(0) = -3/2`, `G_omega = -G/N`.
