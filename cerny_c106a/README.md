# Černý Reset Threshold Constant: $C_{106} < 219/2000 = 0.1095$

Self-contained, zero-float, dual-orthogonal exact rational certificate proving
$$
C_{106} = \limsup_{n \to \infty} \frac{R_n}{n^3} < \frac{219}{2000} = 0.1095,
$$
strictly improving the previous best upper bound $439/4000 = 0.10975$ ([Sch2026-106a]) by $-1/4000 = -0.00025$.

## Contents

- `PROOF.md` — Complete mathematical proof of $C_{106} < 219/2000$.
- `certificates/cert_c106a_record.json` — Pure integer-pair rational certificate (zero floating-point literals; 20 `low_r0` intervals on $[0, 0.014]$, 3 `low_rpos` intervals on $(0, 0.014]$, 23 `mid_high` intervals on $[0.014, 0.108]$, plus convexity endpoint check on $[0.108, 1/4]$).
- `verify_c106a_v1.py` — Independent zero-float verifier V1 (`fractions.Fraction`, pure stdlib, zero `assert`, zero `/`).
- `verify_c106a_v2.py` — Orthogonal zero-float verifier V2 (pure `(num, den)` integer-pair arithmetic, **`fractions` banned**, zero `assert`, zero `/`, zero shared non-`main` function names with V1).
- `audit_verifiers_ast.py` — Static AST auditor enforcing zero-float/zero-Div/import-whitelist rules and V1/V2 orthogonality.
- `test_c106a_suite.py` — Full verification suite (1 AST audit + 2 positive controls + 21 dual-rejected negative controls).
- `REVIEW_OPINION.md` — Independent adversarial review of the proof, monotonicity arguments, and verification artifacts.
- `SHA256SUMS.txt` — LF-normalized SHA-256 checksums for all deliverable files.

## Reproduction

Requires Python 3.10+ (standard library only, no third-party packages):

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c106a_v1.py
python3 -B -O -I -S -W error verify_c106a_v2.py
python3 -B -O -I -S -W error test_c106a_suite.py
```

All four commands exit with code `0`.

## Disclosure

AI assistance (Gemini) was used to search for the optimal rational partition, refine the exact cubic reserve and `Tail2` peak-bracketing bounds, and draft the proof and independent verifiers. All mathematical claims are mechanically verified from scratch by both orthogonal zero-float verifiers with zero floating-point arithmetic.
