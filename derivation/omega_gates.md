# Omega gates — can the framework supply its own stabilizing vector?

Branch `omega-gate` off `c6-gate`. The c6 Walecka sign-assert
(`scripts.c6_gate.walecka_regression`) is imported and asserted at the top of
`scripts/omega_gates.py`; no static-energy sign is emitted unless it passes.
Signature: mostly-minus (as fixed in `c6_matching.md`). Euclidean loop machinery
(fierz_verify gammas). Symbolic derivations here are committed before the numerics.

Context: the C6 verdict established that Paper 3's four-fermion vector channel
(positive subcritical `G_V`) PROMOTES collapse. A healthy massive omega coupled
`g w_mu B^mu` would stabilize (`C6_w = +g^2/2 m_w^2 > 0`). Does the framework
GENERATE such a vector? Three gates.

## Gate O1 — kinetic health of the isoscalar vector channel

**Object.** Vacuum polarization of the isosinglet current `J^mu = psibar gamma^mu
psi` from the fermion loop:
`Pi^{mu nu}(q) = -Int d^4p/(2pi)^4 Tr[gamma^mu S(p) gamma^nu S(p+q)]`,
Euclidean `S(q)=(-i q.gamma+m)/(q^2+m^2)`.

**Induced action and the healthy criterion (symbolic).** Integrating out the
fermion coupled as `S_int = Int w_mu psibar gamma^mu psi`, the Tr-ln expansion
gives the quadratic effective action
`W[w] = -Tr ln(d-slash + m + i w-slash)`, quadratic part
`W2 = -(1/2) Int Tr[S w-slash S w-slash] = (1/2) Int w_mu Pi^{mu nu} w_nu`,
with exactly `Pi^{mu nu} = -Int Tr[gamma^mu S gamma^nu S]` (the definition coded).
By current conservation `Pi^{mu nu}=(q^2 delta^{mu nu}-q^mu q^nu)Pi(q^2)`
(transverse). For `q=(0,0,0,Q)` and the transverse component `mu=nu=0`,
`Pi^{00}=Q^2 Pi(Q^2)`, so `W2 = (1/2)|w_0|^2 Q^2 Pi(Q^2)`. A HEALTHY (non-ghost)
transverse mode requires `W2 > 0`, i.e.

    Z_V := Pi(0) = c2 > 0    (healthy)  ;   Z_V < 0  =>  ghost.

**Zero-momentum trace (symbolic anchor).** `gamma^0 p-slash gamma^0 = 2 p_0
gamma^0 - p-slash` (Euclidean Clifford). Hence
`Tr[gamma^0 S(p) gamma^0 S(p)] = (-8 p_0^2 + 4 p^2 + 4 m^2)/(p^2+m^2)^2`;
angular-averaging `<p_0^2>=p^2/4` gives numerator `2 p^2 + 4 m^2 > 0`, so
`Pi^{00}(0) = -Int (2p^2+4m^2)/(p^2+m^2)^2 < 0` -- a NEGATIVE cutoff-artifact
"photon mass" `c0` (gauge-violation of the sharp cutoff), removed by the fit
`Pi^{00}(Q)=c0+c2 Q^2+c4 Q^4`. The physical, transverse coefficient is `c2`.

**Numeric extraction** (`ZV()`): fit `Pi^{00}(Q)` at several small `Q`, read `c2`
at two cutoffs. `c2` is log-divergent (`~(1/12 pi^2)ln(Lambda^2/m^2)`), sign-stable.

RESULT (m=0.30, uniform ball, two cutoffs):
- `Z_V = c2 = +0.0296 (Lambda=2)`, `+0.0404 (Lambda=4)` -- POSITIVE, grows ~log,
  magnitude tracking the standard `(1/12 pi^2)ln(Lambda^2/m^2)`;
- `c0 < 0` as derived (cutoff artifact).

**READING O1: Z_V > 0 => HEALTHY induced kinetics (non-ghost)** -- the textbook
fermion-loop expectation, confirmed and cutoff-stable.

Side by side (both in the report):
- isoscalar vector `Z_V > 0` (HEALTHY);
- CP1 Berry-connection Maxwell coefficient `= 32 N kappa_U = 32*3*(-17/1152 pi^2)
  = -0.1435 < 0` (GHOST, from the measured negative `kappa_U`).
These are DIFFERENT objects: the isoscalar vacuum polarization is healthy; the
CP1 Berry Maxwell term is a ghost.

## Gate O2 — repulsive static kernel anywhere in the four-fermion vector sector?

**Object.** With Paper 3's convention `+(G_V/2)J^2`, `G_V>0` subcritical, the
RPA-resummed static density-density interaction
`V_eff(q) = G_V / (1 - G_V Pi_V(q))`, scanned `q = 0 ... ~m`.

`Pi_V(q)` is the gauge-invariant static (`q^0=0`) density-density polarization =
`Pi^{00}(q0=0, q-vec)`. By the transverse Ward identity `Pi^{00}(q0=0)=q-vec^2
Pi(q^2) >= 0` (physical), so the sharp-cutoff artifact `c0=Pi^{00}(0)` is removed:
`Pi_V(Q) = Pi^{00}(Q) - c0 = c2 Q^2 + ... > 0`.

**Subcriticality => sign locked (symbolic).** The pole condition is
`1/G_V = Pi_V(q)`. Subcritical means `G_V < G_crit = 1/max_q Pi_V(q)`, hence
`1 - G_V Pi_V(q) > 0` for all `q`. With `G_V > 0` and a positive denominator,

    V_eff(q) = G_V / (1 - G_V Pi_V(q)) > 0   for all q,

and moreover `V_eff >= G_V` (resummation ENHANCES, never flips). By the c6
bookkeeping the resummed static energy is `~ -(V_eff/2)(J^0)^2 < 0` -- attractive
at every `q`. RPA cannot manufacture repulsion from an attractive contact.

Quantitatively, over the physical range `q <= m`, `Pi_V(q) ~ c2 q^2` is tiny
(`~10^-3`), so `G_crit` is large (`~ few x 10^2`) and even a near-critical `G_V`
leaves `V_eff` positive. **READING O2: V_eff(q) > 0 (ATTRACTIVE) for all q in the
subcritical regime => the four-fermion route is CONCLUSIVELY DEAD; stabilization
requires a DISTINCT vector field.**

## Gate O3 — the in-framework omega: hidden U(1)_V of the orientation layer

The orientation layer's `U(2) = SU(2) x U(1)_V`. HLS-style, the `U(1)_V` supports a
composite isoscalar vector `w_mu`, DISTINCT from the CP1 Berry connection (the
SU(2)/U(1) coset field) and from the four-fermion channel.

### (a) Induced kinetic coefficient Z_w — trace structure (symbolic, committed)

**Key distinction from the CP1 Berry Maxwell = 32 N kappa_U.** The CP1 Berry
connection `a_mu = -i z^dag d_mu z` is COMPOSITE in the pion field; its induced
kinetic term arises from the pion effective action's O(k^4) (Skyrme) part, hence
`~ kappa_U < 0` (ghost). The `U(1)_V` field is instead an HLS gauge field the
quark sees through a COVARIANT DERIVATIVE `D_mu psi = (d_mu - i w_mu Q_V) psi`,
`Q_V` = isoscalar generator (flavour identity, baryon-number-like). Its vertex is
`i gamma^mu Q_V` (a conserved isoscalar vector current), so its self-energy is the
LEADING O(q^2) VACUUM POLARIZATION -- the O1 object, NOT the O(k^4) Skyrme term:

    Pi_w^{mu nu}(q) = -N_c Tr_f[Q_V^2] Int Tr_D[gamma^mu S gamma^nu S]
                    = N_c Tr_f[Q_V^2] * Pi^{mu nu}_{O1}(q).

By the same W2=(1/2) w Pi w argument as O1,

    Z_w = N_c Tr_f[Q_V^2] * Z_V  (Z_V from O1, > 0),   sign(Z_w) = sign(Z_V) > 0.

`N_c Tr_f[Q_V^2] > 0` is a positive multiplicity; it cannot flip the sign. So
`Z_w > 0` (HEALTHY), and it does NOT equal `32 N kappa_U` (different order in the
derivative expansion; opposite sign). Numeric confirms `Z_w > 0` at two cutoffs.

### (b) Coupling to the topological current g_w (WZ / Goldstone-Wilczek)

The isoscalar vector current matches the baryon current with the C6 anchor result
`c_GW = 1` (unit baryon charge, anomaly-type, finite, cutoff-independent -- verified
at two cutoffs in `c_gw_loop.py`). Hence the WZ term `g_w w_mu B^mu` has
`g_w  proportional to  c_GW = 1 != 0`, finite and cutoff-independent. So `g_w != 0`:
the U(1)_V vector IS coupled to topology (no disconnect).

### Reading and E(R) assembly

`Z_w > 0` and `g_w != 0`  =>  **IN-FRAMEWORK OMEGA EXISTS** (a healthy composite
isoscalar vector coupled to baryon number). Then (c6 bookkeeping, Walecka-signed)
`C6_w = +g_w^2/(2 m_w^2) > 0` (repulsive core), and

    E(R) = A R  -  |B|/R  +  C/R^3,
      A ~ f^2 (>0),  |B| ~ |kappa_U| (>0, from the NEGATIVE Skyrme term that drives
      collapse),  C = C6_w * (Int(B0)^2 scaling) > 0.

For ANY `C > 0`, `E'(R) = A + |B|/R^2 - 3C/R^4 = 0` gives `A x^2 + |B| x - 3C = 0`
(`x=R^2`) with the unique positive root
`R_star^2 = (-|B| + sqrt(|B|^2 + 12 A C))/(2A) > 0`: a stable minimum EXISTS.
The SIGN structure (A>0, |B|>0, C>0) is fixed by this computation. The quantitative
`R_star` and its validity-window placement (`R_star >> a`) additionally require the
lattice `f` (-> A) and the vector screening mass `m_w` (-> C), reported as
parametric inputs.
