# kappa-c2a

**C2a — first chirally-consistent measurement of the Skyrme coefficient
`kappa_U`** (the dark-energy chain's foundation, Paper 5 campaign).

Measures the **non-singlet SU(2) orientation / Skyrme coefficient**
(pion-direction legs, alternating-flavour pattern), for which exact
Goldstone-ness makes `A0_total = 0` an **exact** requirement. It does **not**
measure the anomalous U(1)_A singlet (eta) sector, where the anomaly
legitimately generates a potential and `A0 != 0`.

Continuum sharp-cutoff Monte-Carlo proxy (skyrme_sign2 lineage).

## Status / gates (pre-registered 2026-07-10)

| stage | gate | status |
|---|---|---|
| STARTUP | reproduce pilot P3 (constant-included fit, NMC=4e5, seed 11) | **PASS** |
| derivation | 5 diagram-class flavour weights + symmetry factors (symbolic) | pending |
| P4 | A0 cancellation: \|A0_total\| < 3x MC error with all classes | pending |
| scan | production kappa_U(m) scan | pending |
| P6 | regulator/routing cross-check | pending |
| P7 | fitted log-slope vs analytic heat-kernel coefficient | pending |
| verdict | kill criterion S_mono = 640 kappa_U vs [140, 550] | pending |

Do not proceed past a failed gate; do not produce kappa numbers past a failure.

## Files

- `fierz_verify.py` — lineage: Euclidean gamma matrices, 16-element basis,
  Fierz matrix (imported for `g`, `g5`).
- `skyrme_sign2.py` — lineage: box-only Skyrme MC (pre-P3: NMC=800k, no-constant
  fit — the P2 leakage-prone version).
- `startup_regression.py` — constant-included fit reproducing P3:
  `A0 = box(k=0)`-dominated L^0 coefficient, clean L^4 -> `kappa_raw`.

```bash
python startup_regression.py      # ~2 min; must print PASS
```

## Root-cause hypotheses for the old 9x normalization spread
- **H1** kinematic contamination (k/m > 1 outside the derivative-expansion radius)
- **H2** missing seagull/contact diagrams of the exponential vertex
- **H3** vertex normalization convention (the m^4 factor) — settled by P1: the
  axial Ward identity gives `m Pi_P(0) = -<psibar psi>` exactly, so
  `kappa_U = m^4 kappa_raw`.
