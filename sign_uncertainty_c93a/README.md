# Unconditional Zero-Float Certified Upper Bound for Problem 93a ($C_{93} < 0.303219928565^*$)

Unconditional, self-contained compactly supported degree-7 Bernstein spline certificate for the 1D positive sign uncertainty constant (`teorth/optimizationproblems` Problem `93a`):

$$
C_{93} = A_+(1)^2 \le \frac{1{,}905{,}187}{2{,}000{,}000\,\pi} < \frac{303{,}219{,}928{,}565}{10^{12}} = 0.303219928565^* < 0.303220.
$$

## Quick Reproduction (Python 3 stdlib only, zero external packages)

```bash
python3 -B -O -I -S -W error verify_c93a_v1.py c93a_certificate.json
python3 -B -O -I -S -W error verify_c93a_v2.py c93a_certificate.json
python3 audit_verifiers_ast.py
python3 test_negative_controls.py
```

## Package Contents

- `c93a_certificate.json` -- Exact 64-bit dyadic integer degree-7 Bernstein spline on $[0, 20]$ ($M = 80$ pieces, $560$ integers, exact $C^1/C^2$ at all non-integer knots, zero JSON floats).
- `verify_c93a_v1.py` -- Zero-float, zero-`/`, zero-`assert` pure-stdlib verifier V1 (binary $2^{128}$, Machin $\pi$, binomial Bernstein, dyadic bisection).
- `verify_c93a_v2.py` -- Orthogonal pure-stdlib verifier V2 (`fractions`/`math`/`decimal`/`ast`/`re` banned; decimal $10^{40}$, Stormer-Gauss $\pi$, de Casteljau, rotation-stepped trig, 3-way trisection).
- `audit_verifiers_ast.py` -- Static AST & hygiene auditor verifying 0 shared helpers, 0 floats, 0 `ast.Div`, 0 `assert`, 0 banned imports, 0 CR bytes.
- `test_negative_controls.py` -- 12-case hostile mutation test suite dual-rejected by both V1 and V2.
- `PROOF.md`, `REVIEW_OPINION.md`, `SUBMISSION_NOTE.md`, `VERIFICATION_LOG.txt`, `SHA256SUMS.txt`.

## AI Assistance Disclosure

Gemini (Google) assisted with the $L = 20$ Fejer-tail cutting-plane LP, exact $C^1/C^2$ integer quantization, dual zero-float verifier construction, and documentation under the author's direction.
