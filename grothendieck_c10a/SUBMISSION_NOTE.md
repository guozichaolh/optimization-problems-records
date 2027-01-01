# Submission Note: Constant 10a ($K_G^{\mathbb{R}} < 177959611/100000000 = 1.77959611$)

## Summary
This self-contained verification package establishes a new certified upper bound on the real Grothendieck constant:

$$C_{10a} \;=\; K_G^{\mathbb{R}} \;\le\; 1.779596106813121 \;<\; \frac{177959611}{100000000} \;=\; 1.77959611$$

by combining the 5-coordinate periodic Gaussian rounding kernel ($A = 73/10, L = 24$, 40 odd Chebyshev terms, 27 phase harmonics, $P(z) = 0.90534776 z - 0.09465224 z^3$, $N = 361, B_* = 721, K = 68, k = 22$) with **105 high-degree sparse Dantzig–Wolfe odd arcsine corrections** ($\deg Q_\nu \le 227$, $M_{\mathrm{arc}} = 7301$, exact weight denominator $10^{14}$). This improves upon `[Tir2026-10a-v3]` ($35591953/20000000 = 1.77959765^*$) by **$-1.54 \times 10^{-6}$** ($-1.5356 \times 10^{-6}$ at $1/W_{\mathrm{lo}}$) and upon `[vN2026-10a-UB]` ($1.77959778489^*$) by **$-1.6749 \times 10^{-6}$**.

## Contents
- `certificates/c10a_record.json` — Exact rational certificate (`schema: c10a-periodic-5d-kronecker-v1`, 105 odd arcsine corrections up to degree 227, zero float literals).
- `verify_c10a.py` — Standalone pure-Python-3-stdlib zero-float, zero-assert verifier (Machin $\pi$ at $2^{-960}$, Bernstein $E_3$ GL-36 quadrature over 2,952 nodes, signed Kronecker integer arithmetic, sparse 2nd-order Taylor 120-bit angle-interval strip certification, exact Laurent contour and Cauchy arcsine tail bounds, built-in AST self-audit, and 16/16 adversarial negative controls).
- `tests/test_verify_c10a.py` — Unit test suite (`8/8` passing).
- `PROOF.md` — Complete mathematical proof specification and certified error budget table.
- `REVIEW_OPINION.md` — Independent adversarial technical audit (`APPROVED`).
- `VERIFICATION_LOG.txt` — Complete local replay output under hardened `python3 -B -O -I -S`.
- `SHA256SUMS.txt` — LF-normalized SHA-256 checksums for all files in the bundle.

## Reproducibility Commands
```bash
python3 -B -O -I -S verify_c10a.py --cert certificates/c10a_record.json
python3 -B -m unittest -v tests/test_verify_c10a.py
```

## AI-Assistance Disclosure
The sparse high-degree Dantzig–Wolfe arcsine column-generation solver, exact rational certificate, sparse 2nd-order Taylor angle-interval strip prover in `verify_c10a.py`, unit tests, and documentation were prepared with AI assistance, building on the 5-coordinate periodic Gaussian rounding framework and zero-float verification architecture of `[vN2026-10a-UB]` and `[Tir2026-10a-v3]`. All verification replays, AST self-audits, unit tests, and 16/16 adversarial negative controls were executed locally and pass with exit code 0. Marked `*` pending independent third-party replay.
