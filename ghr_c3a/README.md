# Problem `3a` (Gyarmati–Hennecart–Ruzsa Sum–Difference Constant $C_{3a}$) — World Record Upper Bound

**Certified Bound (All Finite Abelian Groups, `max_witness_scale = 1`):**
$$
C_{3a} \le \frac{186742211462140}{143371105730913} = 1.302509389950778\ldots^*
$$
- **Prior SOTA (`[Pan2026-3a]`):** $\frac{37417236348254}{28708618174017} = 1.303345083398\ldots^*$
- **Improvement:** $-8.356934 \times 10^{-4}$ (first certified bound below $1.303$ across all finite abelian groups)
- **Certificate:** `certificates/cert_c3a_record.json` (47,702 bytes, pure integer JSON, zero floats)

## Quick Verification (< 0.2 seconds, pure Python 3 stdlib)

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c3a_v1.py certificates/cert_c3a_record.json
python3 -B -O -I -S -W error verify_c3a_v2.py certificates/cert_c3a_record.json
python3 -B -O -I -S -W error tests/test_verify_c3a.py
```

Both `verify_c3a_v1.py` and `verify_c3a_v2.py` are standalone, zero-float, zero-division, zero-`assert` pure-stdlib verifiers with zero shared non-`main` function definitions (`verify_c3a_v2.py` also bans `fractions`). The certificate also passes the unmodified upstream verifier `verify_c3a_ub_v2.py` from `[Pan2026-3a]` / `[Tir2026-3a-v2]`.

## Repository Contents

- `certificates/cert_c3a_record.json` — Exact integer LP dual certificate (`grid_N = 30`, `max_witness_scale = 1`, 164 subspaces, 5 active 3-copy non-Shannon cuts, 4 shifted grid cuts).
- `verify_c3a_v1.py` — Standalone zero-float verifier V1 (`fractions.Fraction` rational arithmetic, direct CMI expansion).
- `verify_c3a_v2.py` — Standalone orthogonal verifier V2 (`fractions` banned, `math.gcd` exact reduction, closed-form mask tables).
- `audit_verifiers_ast.py` — AST static auditor enforcing zero floats, zero `/` division, zero `assert`, pure stdlib imports, and 0 shared non-`main` definitions.
- `tests/test_verify_c3a.py` — 15-case test suite (1 positive + 14 planted-error negative controls dual-rejected by V1 and V2).
- `PROOF.md` — Full mathematical proof and soundness analysis.
- `REVIEW_OPINION.md` — Independent adversarial audit report.
- `SUBMISSION_NOTE.md` — Upstream PR note and AI-assistance disclosure.
- `VERIFICATION_LOG.txt` — Recorded machine verification transcript.
- `SHA256SUMS.txt` — Cryptographic checksums of all package files.
