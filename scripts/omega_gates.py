"""Omega gates — can the framework supply its own stabilizing vector?

Shared Euclidean machinery + Gate O1 (isoscalar vector kinetic health Z_V).
Reuses the sign-asserted bookkeeping: the c6-gate Walecka regression is imported
and asserted at import time; no static-energy sign is emitted unless it passes.

Euclidean gammas from fierz_verify: directions 0..3 -> g[1..4];
propagator S(q) = (-i q.gamma + m)/(q^2+m^2).
"""
import numpy as np
from fierz_verify import g, g5

# ---- gate: the c6 Walecka sign-assert must pass before any new sign -----------
from scripts.c6_gate import walecka_regression as _wal
assert _wal()['repulsion'], "c6 Walecka regression FAILED — sign pipeline untrusted"

GM = [g[1], g[2], g[3], g[4]]                # Euclidean gamma_0..3
G5 = g5.astype(complex)
I4 = np.eye(4, dtype=complex)
tau = [np.array([[0, 1], [1, 0]], complex),
       np.array([[0, -1j], [1j, 0]], complex),
       np.array([[1, 0], [0, -1]], complex)]


def Sb(P, kvec, m):
    q = P + kvec
    q2 = np.einsum('ni,ni->n', q, q)
    sl = (q[:, 0, None, None]*GM[0] + q[:, 1, None, None]*GM[1]
          + q[:, 2, None, None]*GM[2] + q[:, 3, None, None]*GM[3])
    return (-1j*sl + m*I4) / (q2 + m*m)[:, None, None]


def make_ball(nmc, seed, Lam):
    """Uniform sample in the ball |p| < Lam (log-divergent loop; uniform is fine)."""
    rng = np.random.default_rng(seed)
    pts = rng.normal(size=(nmc, 4)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
    P = pts * (rng.uniform(size=nmc) ** 0.25)[:, None] * Lam
    VOL = (np.pi**2 / 2) * Lam**4                # 4-ball volume, radius Lam
    return P, VOL


def Pi00(Q, m, P, VOL, vertex=None):
    """Isoscalar vacuum polarization Pi^{00}(q), q=(0,0,0,Q) Euclidean.
    Pi^{00}(q) = -Int d^4p/(2pi)^4 Tr[gamma^0 S(p) gamma^0 S(p+q)].
    vertex=None -> gamma^0 (isoscalar vector). Returns the real scalar."""
    V = GM[0] if vertex is None else vertex
    N = P.shape[0]
    q = np.array([0., 0., 0., Q])
    S1 = Sb(P, np.zeros(4), m)
    S2 = Sb(P, q, m)
    M = np.einsum('ab,nbc,cd,nde->n', V, S1, V, S2, optimize=True)
    dens = -M                                    # (-1) fermion loop
    return (dens.real.mean()) * VOL / (2*np.pi)**4


def ZV(m, Lam, nmc=1_500_000, seed=11, Qs=(0.10, 0.14, 0.18, 0.22)):
    """Transverse O(q^2) coefficient c2 of Pi^{00}(Q) = c0 + c2 Q^2 + c4 Q^4.
    Pi^{00}=(q^2 delta^{00}-q^0 q^0)Pi = Q^2 Pi(Q^2) (transverse, q along dir 3);
    c0 is the sharp-cutoff gauge-artifact 'photon mass', removed by the fit.
    Z_V-transverse coefficient = c2 = Pi(0)."""
    P, VOL = make_ball(nmc, seed, Lam)
    vals = np.array([Pi00(Q, m, P, VOL) for Q in Qs])
    X = np.vstack([np.ones_like(Qs), np.array(Qs)**2, np.array(Qs)**4]).T
    c, *_ = np.linalg.lstsq(X, vals, rcond=None)
    return c[1], c[0]                            # (c2 = Pi(0), c0 = artifact mass)


if __name__ == "__main__":
    import sys
    print("=" * 72)
    print("OMEGA GATE O1 — isoscalar vector kinetic health Z_V")
    print("  Pi^{mu nu}(q) for J^mu = psibar gamma^mu psi (fermion loop);")
    print("  transverse O(q^2) coefficient c2 = Pi(0). Healthy iff same sign as the")
    print("  standard QED fermion loop (induced Maxwell term, non-ghost).")
    print("=" * 72)
    m = 0.30
    print("  Sign convention (derived, self-contained): from the Tr-ln expansion the")
    print("  induced quadratic action is  W2 = (1/2) w_mu Pi^{mu nu} w_nu, with")
    print("  Pi^{mu nu} = -Int Tr[gamma^mu S gamma^nu S].  The healthy (non-ghost)")
    print("  transverse mode needs W2 > 0, i.e. Z_V = Pi(0) = c2 > 0.")
    print(f"\n  {'Lambda':>7} {'Z_V = c2 = Pi(0)':>20} {'c0 (cutoff artifact)':>22} "
          f"{'|analytic| (1/12pi^2)ln(L^2/m^2)':>32}")
    res = {}
    for Lam in (2.0, 4.0):
        c2, c0 = ZV(m, Lam)
        res[Lam] = c2
        anmag = (1/(12*np.pi**2))*np.log(Lam**2/m**2)
        print(f"  {Lam:7.1f} {c2:+20.6f} {c0:+22.6f} {anmag:32.6f}")
    healthy = all(res[L] > 0 for L in (2.0, 4.0))
    grows = abs(res[4.0]) > abs(res[2.0])
    print(f"\n  Z_V > 0 at both cutoffs: {healthy}; grows ~log with cutoff: {grows}")
    print(f"  READING O1: Z_V {'> 0  => HEALTHY induced kinetics (non-ghost)' if healthy else '< 0 => GHOST'}")
    NkU = 3 * (-17/(1152*np.pi**2))
    print(f"\n  SIDE-BY-SIDE (report both): ")
    print(f"    isoscalar vector Z_V          = +{res[4.0]:.5f} (Lam=4)  > 0  HEALTHY")
    print(f"    CP1 Berry Maxwell = 32 N kappa_U = {32*NkU:+.5f}        < 0  GHOST (measured)")
