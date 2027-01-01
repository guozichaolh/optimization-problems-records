# Problem 50a (Quantum Max Cut): $C_{50a} \ge 313021/500000 = 0.626042^*$

Standalone exact rational certificate and dual algorithmically orthogonal zero-float pure-Python 3 stdlib verifiers certifying
$$C_{50a} \ge \frac{313021}{500000} = 0.626042$$
on all general edge-weighted graphs, strictly improving `[Col2026-50a-v2]` ($156507/250000 = 0.626028^*$; 100k-point infimum $0.626029278$) by $+1.40 \times 10^{-5}$ (80k-grid curve infimum $0.6260433390$ at $s = -0.3336000$).

## Key Structural Advance: Conical-Collar Axisymmetric 3D Gaussian Maps

Variational Euler-Lagrange optimization of axisymmetric 3D Gaussian maps reveals a polar $\sin\theta = \sqrt{1 - \cos^2\theta}$ boundary layer: shifting the equatorial component $\rho \mapsto \rho + \gamma$ maps the polar axis onto a conical collar $\Theta_0(r) = \arctan(\beta(r)/a(r)) > 0$, boosting $e_\Theta$ correlation without sacrificing $v$-$v$ correlation. Using only **2 rational parameters per shell** $(a_m, \beta_m)$ over 20 radial shells (`cc20_main`, `cc20_hi`), the denominator $D_m(\sin\theta) = a_m^2(1 - \sin^2\theta) + (\beta_m + \sin\theta)^2$ is quadratic and unconditionally positive, enabling degree $\le 15$ Chebyshev enclosures with exact $\ell_1$ residuals $\le 3.3 \times 10^{-13}$.

## Reproducing All Checks

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c50a_v1.py certificates/cert_c50a_v2.json
python3 -B -O -I -S -W error verify_c50a_v2.py certificates/cert_c50a_v2.json
python3 tests/test_verify_c50a.py
```

## Contents

- `certificates/cert_c50a_v2.json` — 12-component (`9 exp_unif + 3 hyb_cont`) exact rational certificate (`weight_den = 10^10`, `k_max = 40`).
- `verify_c50a_v1.py` — Independent zero-float, zero-division, zero-assert verifier V1 (binary $2^{96}$, Störmer–Gauss $\pi$, base-2 $\exp$, Newton `isqrt`, $Q_m(-1) > 0$, $b$-first Wallis + Chebyshev recurrence, Kronecker Pauli, forward Horner, L-to-R DFS).
- `verify_c50a_v2.py` — Independent zero-float, zero-division, zero-assert, zero-`fractions` verifier V2 (decimal $10^{28}$, Machin $\pi$, base-3 $\exp$, binary-search `isqrt`, $Q_m(+1) > 0$, $a$-first Wallis + direct monomial $T_k(2s-1)$, bit-op Pauli, reverse Horner, R-to-L stack).
- `audit_verifiers_ast.py` — Static AST audit confirming 0 float/division/assert/banned-import violations and 0 shared non-`main` definitions.
- `tests/test_verify_c50a.py` — 17-case test suite (1 positive control + 16 planted-error negative controls dual-rejected by both V1 and V2).
- `PROOF.md`, `REVIEW_OPINION.md`, `SUBMISSION_NOTE.md`, `VERIFICATION_LOG.txt`, `SHA256SUMS.txt`.

## AI-Assistance Disclosure

Prepared with AI assistance under Zichao Guo's direction, review, and local replay. Marked `*` pending independent third-party replay.
