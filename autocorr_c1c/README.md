# Certified Upper Bound for the Barnard–Steinerberger Autocorrelation Constant ($C_{1c} \le 20537/50000 = 0.410740$)

This self-contained package certifies the unconditional upper bound
$$C_{1c} \le \frac{20537}{50000} = 0.410740,$$
strictly improving the prior best upper bound $205371/500000 = 0.410742^*$ (`[Xu2026-1c]`) by $1/500000 = 2.0 \times 10^{-6}$.

## Quick Verification (Zero Dependencies, Zero Floats, Zero Asserts)

Requires only Python 3.11+ standard library:

```bash
python3 -B -O -I -S audit_verifiers_ast.py
python3 -B -O -I -S verify_c1c_v1.py certificates/c1c_record.json
python3 -B -O -I -S verify_c1c_v2.py certificates/c1c_record.json
python3 -B -O -I -S tests/test_verify_c1c.py
```

## Package Structure
- `certificates/c1c_record.json` — Exact rational certificate (`schema: c1c_fejer24_v2`, 56 signed trigonometric minorants, degree-24 positive-Fourier cosine kernel $P$ with $B \le 36$, 17-row monotone radius-gap plan).
- `verify_c1c_v1.py` — Standalone pure-Python-3-stdlib zero-float verifier V1 (`fractions.Fraction`, Machin $\pi$, Maclaurin trig intervals, exact integer Bernstein subdivision, binary box coverage).
- `verify_c1c_v2.py` — Independent, algorithmically orthogonal pure-Python-3-stdlib zero-float, zero-`fractions` verifier V2 (raw `(num, den)` pairs, Størmer–Gauss $\pi$, complex-squaring trig intervals, Möbius–Descartes positivity, alternate-order box & ternary $\ell$ splitting).
- `audit_verifiers_ast.py` — Cross-verifier AST auditor confirming 0 violations in V1/V2, `fractions` banned in V2, and 0 shared non-`main` definitions.
- `tests/test_verify_c1c.py` — Positive control + 12 planted-error negative controls dual-rejected by both V1 and V2.
- `solve_c1c_record.py` — Reproducible HiGHS LP generator (requires `numpy` and `scipy`).
- `PROOF.md` — Complete mathematical proof detailing all five analytic tightenings over `[Xu2026-1c]`.
- `REVIEW_OPINION.md` — Adversarial technical audit (`APPROVED`).
- `SUBMISSION_NOTE.md` — Concise submission summary and AI-assistance disclosure.
- `VERIFICATION_LOG.txt` — Full local verification replay log.
- `SHA256SUMS.txt` — LF-normalized SHA-256 checksums for all files in the bundle.
