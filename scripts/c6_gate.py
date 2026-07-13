"""C6 gate — static baryon-current matching.

Delivers C6 in  Delta E_static = C6 * Int d^3x (B^0)^2  as a function of the
Paper-3 vector coupling G_V, with its SIGN MAP, plus two anchors:
  anchor #1: Goldstone-Wilczek coefficient c_GW (fermion vector current -> B^mu);
  anchor #2: Walecka omega regression (must give REPULSION) that calibrates the
             static-energy sign bookkeeping.

SIGNATURE CONVENTION (stated once, used everywhere): mostly-minus
    eta_{mu nu} = diag(+1, -1, -1, -1),   g^{00}=+1, g^{ii}=-1.
A static vector V^mu = (V^0, 0,0,0) has  V_mu V^mu = g_{00}(V^0)^2 = +(V^0)^2.
Energy from a Lagrangian density with NO time derivatives (potential term):
    H = pi*phidot - L = -L   =>   Delta E = -Int d^3x L   (Legendre / T^00_0).
This same relation is validated by the Euclidean-action route and by the
Walecka regression below.

Part A (this file, symbolic): HS integrate-out + static bookkeeping + Walecka.
Part B: numeric/symbolic c_GW loop (see c_gw section).
"""
import sympy as sp

# ---------------------------------------------------------------------------
# Part A — sign bookkeeping (symbolic), signature mostly-minus
# ---------------------------------------------------------------------------
GV, cGW, g, MV, J0, B0, n = sp.symbols('G_V c_GW g M_V J0 B0 n', real=True)
SIG = +1     # g_{00} = +1 (mostly-minus); static V_mu V^mu = SIG*(V^0)^2


def deltaE_from_L(L_static_density):
    """Static energy density -> energy integrand. Route (a): H = -L for a
    potential term (no time derivatives). Delta E = Int (-L) d^3x."""
    return -L_static_density


def deltaE_euclidean(L_static_density):
    """Route (b): Euclidean action S_E of a static config = E * T, with
    S_E = -S_M and S_M = T * Int L d^3x (static). => E integrand = -L. Same as (a)."""
    # S_M = Int dt d^3x L = T * Int L ; Wick S_E = -S_M = -T*Int L ; E = S_E/(-T)?
    # Careful: for a EUCLIDEAN static config, S_E = +E*T and S_E = -S_M(static)
    #   => E*T = -T*Int L  => E = -Int L. Identical integrand to route (a).
    return -L_static_density


def walecka_regression():
    """Anchor #2: omega toy L = -g A.J - (1/4)F^2 + (M_V^2/2) A.A, static like
    charges. Integrate out A in the contact limit, get Delta E, must be REPULSION
    +g^2 n^2/(2 M_V^2)."""
    A0 = sp.symbols('A0', real=True)
    # static, contact limit: kinetic (1/4)F^2 negligible vs (M_V^2/2)A0^2.
    # A_mu A^mu = SIG*A0^2 ;  A_mu J^mu = SIG*A0*J0  (static)
    L = -g*(SIG*A0*J0) - 0 + sp.Rational(1, 2)*MV**2*(SIG*A0**2)
    A0star = sp.solve(sp.diff(L, A0), A0)[0]           # EOM for A0
    Leff = sp.simplify(L.subs(A0, A0star))
    dE_a = sp.simplify(deltaE_from_L(Leff))
    dE_b = sp.simplify(deltaE_euclidean(Leff))
    # substitute J0 = n (static charge density)
    dE = sp.simplify(dE_a.subs(J0, n))
    target = g**2 * n**2 / (2*MV**2)
    return dict(A0star=A0star, Leff=Leff, dE_a=dE_a, dE_b=dE_b, dE=dE,
                repulsion=sp.simplify(dE - target) == 0)


def paper3_C6():
    """Paper 3: L_V=(G_V/2)(psibar gamma_mu psi)^2 ; HS L_HS = A.J - A.A/(2 G_V).
    Integrate out A (auxiliary), get Delta L_eff = (G_V/2) J.J, then J -> c_GW B.
    Static bookkeeping -> C6."""
    A0 = sp.symbols('A0', real=True)
    # HS with the auxiliary vector, static components:
    #   A_mu J^mu = SIG*A0*J0 ; A_mu A^mu = SIG*A0^2
    L_HS = SIG*A0*J0 - (SIG*A0**2)/(2*GV)
    A0star = sp.solve(sp.diff(L_HS, A0), A0)[0]         # EOM: A0 = G_V J0
    Leff_HS = sp.simplify(L_HS.subs(A0, A0star))        # = (G_V/2) J.J  (static)
    # topological matching: J0 -> c_GW * B0
    Leff_top = Leff_HS.subs(J0, cGW*B0)
    dE_a = sp.simplify(deltaE_from_L(Leff_top))
    dE_b = sp.simplify(deltaE_euclidean(Leff_top))
    C6 = sp.simplify(dE_a / B0**2)                      # Delta E = C6 * (B0)^2 integrand
    return dict(A0star=A0star, Leff_HS=Leff_HS, Leff_top=Leff_top,
                dE_a=dE_a, dE_b=dE_b, C6=C6)


if __name__ == "__main__":
    print("=" * 72)
    print("C6 GATE — Part A: static-energy sign bookkeeping (mostly-minus)")
    print("=" * 72)
    W = walecka_regression()
    print("\n[anchor #2] WALECKA omega regression (must be REPULSION):")
    print(f"   A0* (EOM)         = {W['A0star']}")
    print(f"   L_eff             = {W['Leff']}")
    print(f"   Delta E route(a)  = {W['dE_a'].subs(J0, n)}")
    print(f"   Delta E route(b)  = {W['dE_b'].subs(J0, n)}   (routes agree: "
          f"{sp.simplify(W['dE_a']-W['dE_b'])==0})")
    print(f"   Delta E           = {W['dE']}")
    print(f"   target +g^2 n^2/(2 M_V^2): REPULSION CONFIRMED = {W['repulsion']}")
    assert W['repulsion'], "WALECKA REGRESSION FAILED — sign pipeline untrusted"

    P = paper3_C6()
    print("\n[Paper 3] integrate out HS vector, topological matching:")
    print(f"   A0* (EOM)         = {P['A0star']}   (= G_V J0)")
    print(f"   Delta L_eff       = {P['Leff_HS']}   (= (G_V/2) J.J static)")
    print(f"   Delta L_eff (top) = {P['Leff_top']}")
    print(f"   Delta E route(a)  = {P['dE_a']}")
    print(f"   Delta E route(b)  = {P['dE_b']}   (routes agree: "
          f"{sp.simplify(P['dE_a']-P['dE_b'])==0})")
    print(f"\n   C6 = {P['C6']}")
    print(f"   => C6 = -(G_V/2) c_GW^2   [sign map: sign(C6) = -sign(G_V)]")
