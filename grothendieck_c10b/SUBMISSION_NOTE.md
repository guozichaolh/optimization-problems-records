# Submission Note: Constant 10b ($K_G^{\mathbb{C}} < 140489573/100000000 = 1.40489573$)

## Summary
This self-contained verification package establishes the first certified sub-$1.404896$ upper bound on the complex Grothendieck constant:

$$C_{10b} \;=\; K_G^{\mathbb{C}} \;\le\; 1.404895728542410 \;<\; \frac{140489573}{100000000} \;=\; 1.40489573$$

via an exact rational 86-branch convex combination (77 `RealRho`, 2 signed `DMono`, and 7 SVD-orthonormalized 24-scale conjugate-symmetrized `SmoothZeroQuad` Laguerre-Gaussian kernels over weight denominator $10^{15}$, truncation cutoff $R = 640$). This improves on `[Col2026-10b-v2]` ($35122407/25000000 = 1.40489628^*$) by **$-5.50 \times 10^{-7}$** ($-5.478 \times 10^{-7}$ at $1/M_{\mathrm{lo}}$) and on Palomar-registered `[Du2026-10b-v2]` ($7024483/5000000 = 1.4048966$) by **$-8.70 \times 10^{-7}$**.

## Contents
- `certificates/c10b_record.json` — Exact rational 86-branch certificate (`schema: c10b_exact_rational_v1`, zero decimal/float literals).
- `verify_c10b.py` — Standalone pure-Python-3-stdlib zero-float verifier V1 (binary $2^{112}$ fixed-point intervals, Machin 2-term $\pi$, alternating $\exp(-y)$, adaptive-bisection Cauchy circle cover, 2nd-order complex-convexity tangent-chord SZQ disk proof, exact Eulerian infinite tail).
- `verify_c10b_v2.py` — Independent, algorithmically orthogonal pure-Python-3-stdlib zero-float verifier V2 (decimal $10^{36}$ fixed-point, zero `fractions` import, Størmer–Gauss 3-term $\pi$, reciprocal $1/\exp(+y)$, octant-reduced Cauchy circle cover, 2nd-order scalar $|H(u)|^2 \le 1$ MVT-tightened midpoint-Taylor SZQ disk proof, Vandermonde rising-binomial infinite tail).
- `audit_verifiers_ast.py` — Cross-verifier AST audit confirming 0 float/complex literals, 0 `ast.Div` (`/`), 0 `assert`, 0 banned math/scientific imports, `fractions` banned in V2, and 0 shared non-`main` top-level definitions between V1 and V2.
- `tests/test_verify_c10b.py` — Dual-verifier unit test suite (AST cross-audit, dual certification & strict SOTA improvement, 15-digit V1/V2 agreement, and 7 planted-error negative controls independently rejected by both V1 and V2).
- `PROOF.md` — Complete mathematical proof specification and dual-verification comparison table.
- `REVIEW_OPINION.md` — Independent adversarial technical audit (`APPROVED`).
- `VERIFICATION_LOG.txt` — Full local replay output under hardened `python3 -B -O -I -S`.
- `SHA256SUMS.txt` — LF-normalized SHA-256 checksums for all files in the bundle.

## Reproducibility Commands
```bash
python3 -B -O -I -S audit_verifiers_ast.py
python3 -B -O -I -S verify_c10b.py certificates/c10b_record.json
python3 -B -O -I -S verify_c10b_v2.py certificates/c10b_record.json
python3 -B -m unittest -v tests/test_verify_c10b.py
```

## AI-Assistance Disclosure
The SVD-orthonormalized 24-scale `SmoothZeroQuad` Dantzig-Wolfe optimization, exact rational certificate generation, dual algorithmically orthogonal zero-float Python 3 stdlib verifiers (`verify_c10b.py`, `verify_c10b_v2.py`), AST cross-audit, and documentation were prepared with AI assistance, building on the complex Gaussian rounding framework of `[H1987]`, `[Du2026-10b-v2]`, `[Tir2026-10b-v4]`, and `[Col2026-10b-v2]`. All verification replays, AST audits, and negative controls were executed locally and pass with exit code 0. Marked `*` pending independent third-party replay.
