# C6 gate — static baryon-current matching (derivation)

Delivers the coefficient `C6` in
`Delta E_static = C6 * Int d^3x (B^0)^2`
as an explicit function of the Paper-3 vector coupling `G_V`, with its SIGN MAP.
Scripts: `scripts/c6_gate.py` (bookkeeping), `scripts/c_gw_loop.py` (anchor #1).

## Signature convention (stated once, used everywhere)

**Mostly-minus:** `eta_{mu nu} = diag(+1,-1,-1,-1)`, so `g^{00}=+1`, `g^{ii}=-1`.
A static vector `V^mu=(V^0,0,0,0)` has `V_mu V^mu = g_{00}(V^0)^2 = +(V^0)^2`.
For a Lagrangian density with NO time derivatives (a potential term), the
Hamiltonian density is `H = pi*phidot - L = -L`, hence

    Delta E = - Int d^3x  L_eff        (static energy rule)

This rule is validated three ways below: (a) Legendre/`T^0_0`, (b) Euclidean
action of the static configuration, and (c) the Walecka omega regression, which
MUST reproduce repulsion `+g^2 n^2/(2 M_V^2)`.

## Step 1 — Goldstone-Wilczek matching (anchor #1)

The fermion loop `<J^mu(q) pi^a pi^b pi^c>` with one `gamma^mu` (baryon-current)
vertex and three `V1 = i m gamma5 tau.pi` vertices induces the topological
current. Its leading (three-momentum) epsilon-structure matches the topological
baryon current

    B^mu = eps^{mu nu rho sig} Tr[L_nu L_rho L_sig] / (24 pi^2),   L_mu = U^dag d_mu U.

**Tree reference.** With `U=exp(i tau.pi)` (f=1, code convention), `L_mu = i tau^a
d_mu pi^a + O(pi^2)` and `Tr[tau^a tau^b tau^c] = 2 i eps_{abc}`, so
`Tr[L_nu L_rho L_sig] = 2 eps_{abc} d_nu pi^a d_rho pi^b d_sig pi^c` and

    B^mu = (1/12 pi^2) eps^{mu nu rho sig} eps_{abc} d_nu pi^a d_rho pi^b d_sig pi^c.

For the test configuration `mu=0`, pions `(flav 1,2,3)` with momenta along the
orthogonal axes `1,2,3` of magnitude `a`, the 4-point coefficient (three
functional derivatives, 3! equal assignments) is

    B^0_ref = (1/12 pi^2) * 3! * eps^{0123} eps_{123} (i a)^3 = - i a^3 / (2 pi^2).

**Loop side (numeric, `c_gw_loop.py`).** `Gamma^0 = -(i m)^3 Int d^4p/(2pi)^4
sum_{3! orderings} Tr_f[tau tau tau] Tr_D[gamma^0 S g5 S g5 S g5 S]`, Euclidean
`S(q)=(-i q.gamma + m)/(q^2+m^2)`. Define `c_GW = Gamma^0 / B^0_ref`.

RESULT (importance-QMC, a->0 and Rmax->inf extrapolations):
- cutoff scan m=0.30: c_GW = 0.980, 0.997, 0.9988, 0.9989 at Rmax=1,2,4,8
  (converged by Rmax=4: anomaly-type FINITE, cutoff-independent);
- m-independence: c_GW(0.30)=c_GW(0.15) to <0.1% (topological);
- a->0 extrapolation (Rmax=4): **c_GW = 0.9999 +- 0.0005**, imaginary part 0.

**HARD GATE PASSED: c_GW = 1 (unit baryon charge), real, cutoff-independent.**
The microscopic vector current matches the topological baryon current with unit
coefficient: `J^mu_top = B^mu`.

## Step 2 — integrate out the subcritical HS vector

Paper-3 convention (fixed input):
`L_V = (G_V/2)(psibar gamma_mu psi)^2`, HS `L_HS = A_mu J^mu - A_mu A^mu/(2 G_V)`,
vector pole `1/G_V = Pi_V(q)`, subcritical (small POSITIVE G_V, no pole).

The auxiliary `A_mu` has no independent kinetic term at leading (contact) order;
its EOM is `A^mu = G_V J^mu`. Substituting reproduces the original four-fermi:

    Delta L_eff = (G_V/2) J_mu J^mu.

With the topological piece `J^mu = c_GW B^mu` (Step 1; other pieces are orthogonal
to the static hedgehog and drop):

    Delta L_eff = (G_V/2) c_GW^2 B_mu B^mu.

**O(q^2) correction (subcriticality).** Restoring the vector's momentum
dependence, `A_mu = J_mu/(1/G_V - Pi_V(q))`. Subcritical => `1/G_V > Pi_V(0)`, so
`M_V^2_eff = 1/G_V - Pi_V(0) > 0` (no pole) and the propagator is
`G_V[1 + O(q^2/M_V^2_eff)]`. For a static long-wavelength core `q^2/M_V^2_eff << 1`,
so the contact term dominates; the correction is a fractional `O(q^2 G_V)` and
does not affect the sign.

## Step 3 — static energy bookkeeping (anchor #2 = Walecka)

Static hedgehog winding: only `B^0 != 0`, `B^i = 0`. Then
`B_mu B^mu = g_{00}(B^0)^2 = +(B^0)^2` (mostly-minus). So

    Delta L_eff = (G_V/2) c_GW^2 (B^0)^2   (static),
    Delta E = - Int Delta L_eff = -(G_V/2) c_GW^2 Int (B^0)^2.

Two independent routes agree (`c6_gate.py`):
(a) Legendre/`T^0_0 = -L` for a potential term;
(b) Euclidean action `S_E = E*T = -S_M(static)` => `E = -Int L`.

**WALECKA REGRESSION (mandatory anchor #2).** Same bookkeeping on the omega toy
`L = -g A_mu J^mu - (1/4)F^2 + (M_V^2/2)A_mu A^mu`, static like charges, contact
limit: `A^0 = g J^0/M_V^2`, `L_eff = -(g^2/2 M_V^2)(J^0)^2`, so

    Delta E = +(g^2/2 M_V^2) Int (J^0)^2   =  REPULSION   (both routes agree).

Matches `+g^2 n^2/(2 M_V^2)`. The sign pipeline is therefore trusted.

Note the crucial contrast that settles the dispute: omega EXCHANGE induces a
four-fermi with a NEGATIVE coefficient, `L_eff = -(g^2/2M_V^2)(J^0)^2` (repulsion),
whereas Paper 3 POSTULATES `L_V = +(G_V/2)(J^0)^2` with `G_V > 0` -- the OPPOSITE
(attractive) sign. Paper 3's own note confirms it: small positive G_V is
"attraction in the particle-hole channel."

## Step 4 — result and sign map

    C6 = -(G_V/2) c_GW^2,    c_GW = 1    =>    C6 = -G_V/2.

    sign(C6) = -sign(G_V).

- `G_V > 0` (Paper 3 subcritical): **C6 < 0**.
- `G_V < 0`: C6 > 0.
- `G_V = 0`: C6 = 0.

For Paper 3's positive subcritical `G_V`, `C6 < 0`: the vector channel is
ATTRACTIVE in the baryon-density channel and promotes collapse of a shrinking
topological core. Reviewer B's sign expectation held; Reviewer A's Walecka-omega
intuition would apply only to the OPPOSITE (negative-`G_V`, omega-exchange) sign,
not to Paper 3's postulated positive attractive `G_V`.
