# Certified Upper Bound for the Pleijel Constant of the Square ($C_{114} = \mathrm{Pl}(Q) < 0.68820198$)

This repository artifact provides a self-contained mathematical proof, exact rational certificate, and two algorithmically orthogonal zero-float Python 3 verifiers certifying

$$
\nu(u) < \frac{199}{200}\frac{\pi q}{j^2}, \qquad \mathrm{Pl}(Q) \le \frac{199}{200}\frac{4}{j^2} < \frac{34410099}{50000000} = 0.68820198,
$$

where $Q = (0, 1)^2$ and $j = j_{0,1} \approx 2.4048255577$ is the first positive zero of $J_0$. This improves the previous upper bound $< 0.688894$ (`[Sch2026-114a]`, deficit $1/250$) by $+25.0\%$ in the Pleijel deficit ($1/250 \to 1/200$).

## Contents

- `PROOF.md`: Complete standalone proof (Bessel bracket, Hausdorff angular fourth-moment theorem, decoupled smoothstep cutoff $h(r) = r^2(3-2r)$ and weight $f(r) = r^7(\frac{7}{2} - \frac{3}{2}r - r^2)$, level-set $\arcsin$/series/Padé decay theorem, per-$r$ variance linearization, and exact rational AM-GM final contradiction).
- `certificates/cert_c114a_record.json`: Compact exact rational certificate (`8,279` bytes; all numbers stored as exact integer `[numerator, denominator]` pairs).
- `verify_c114a_v1.py`: Zero-float pure-stdlib verifier V1 using `fractions.Fraction` and exact integer 1D/2D Bernstein basis transformation with division-free integer de Casteljau subdivision (`179` leaves across `40` checks, ~`65 ms`).
- `verify_c114a_v2.py`: Zero-float pure-stdlib verifier V2 (`fractions` banned; pure arbitrary-precision `int` pairs) using an orthogonal algorithm: exact integer local Taylor-model enclosures via Horner synthetic-division shift to $[-1, 1]$ and $[-1, 1]^2$ (`654` boxes across `40` checks, ~`515 ms`).
- `audit_verifiers_ast.py`: Static AST auditor verifying zero `float` literals, zero `float()`/`eval()`/`exec()` calls, zero `ast.Div` (`/`), zero `assert` statements, strict import whitelists, and zero shared non-`main` top-level function definitions between V1 and V2.
- `test_c114a_suite.py`: End-to-end test suite (AST audit + positive control + 20 surgical dual-rejected adversarial tamper tests).
- `generate_certificate.py`: Reproducible synthesis script (uses `numpy`, `scipy`, `highspy`; not needed for verification).
- `REVIEW_OPINION.md`: Independent adversarial technical review record and post-fix re-audit verification.
- `SHA256SUMS.txt`: LF-normalized SHA-256 manifest of all deliverable files.

## Verification Commands (Zero Dependencies, Pure Python 3 Stdlib)

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c114a_v1.py certificates/cert_c114a_record.json
python3 -B -O -I -S -W error verify_c114a_v2.py certificates/cert_c114a_record.json
python3 -B -O -I -S -W error test_c114a_suite.py
```

## AI Assistance & Verification Disclosure

This proof, certificate synthesis, dual zero-float verification suite, and adversarial review were prepared with AI assistance (Google Gemini / Antigravity). All numerical certificates were mechanically checked by both independent zero-float Python 3 verifiers and all 20 negative-control tests; no independent third-party human refereeing is claimed yet (hence submitted with an asterisk `*` per `teorth/optimizationproblems` guidelines).
