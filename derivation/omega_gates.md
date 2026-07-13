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
