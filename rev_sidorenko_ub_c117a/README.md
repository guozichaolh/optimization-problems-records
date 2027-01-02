# Reverse Sidorenko Constant ($C_{117}$) Upper Bound: $C_{117} \le 179/125 = 1.432$

This package provides a self-contained proof, compact dyadic preorder certificate, and two algorithmically orthogonal pure-stdlib zero-float Python 3 verifiers establishing:

$$
e(P)\,e(\overline{P}) \;\le\; \left(\frac{179}{125}\right)^{k-1} k!
\qquad\Longrightarrow\qquad
C_{117} \;\le\; \frac{179}{125} = 1.432
$$

for every finite poset $P$ of dimension at most two on $k \ge 1$ elements and its conjugate $\overline{P}$, improving the previous best upper bound $73/50 = 1.46^*$ ([Gup2027-117a]) by $-7/250 = -0.028$.

## Contents

- `PROOF.md` — Complete mathematical proof: unified monotone territory rule $M$, normal-form reduction, monotone four-piece cutoff, exact Fubini piecewise-cubic factorization, and 16-corner multilinear box certification.
- `c117a_cert.json` — Exact dyadic preorder partition certificate for $c = 179/125$ (`182` P1 leaves, `344,442` P0 leaves, `3,408` symmetry-pruned leaves).
- `cert_3_2_control.json` — Compact positive-control certificate for $c = 3/2$ (`22` P1 leaves, `606` P0 leaves).
- `verify_c117a_v1.py` — Independent zero-float verifier V1 (exact scaled-integer piecewise-cubic Simpson quadrature).
- `verify_c117a_v2.py` — Independent zero-float verifier V2 (forbids `fractions` and `math`; exact scaled-integer direct symbolic polynomial antiderivative integration + exact 2D/4D dyadic measure conservation).
- `audit_verifiers_ast.py` — Strict AST auditor verifying zero floats, zero `/` (`ast.Div`), zero `assert`, forbidden imports, and zero shared non-`main` definitions between V1 and V2.
- `test_c117a_suite.py` — Regression suite running the AST audit, positive control (`3/2`), and `22/22` planted-error negative controls against both V1 and V2.
- `REVIEW_OPINION.md` — Adversarial technical audit of the proof, certificate, and dual verifiers.
- `SHA256SUMS.txt` — Pure-LF SHA-256 manifest for all files in the bundle.

## Reproducing All Checks

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error test_c117a_suite.py
python3 -B -O -I -S -W error verify_c117a_v1.py c117a_cert.json
python3 -B -O -I -S -W error verify_c117a_v2.py c117a_cert.json
```

## AI Assistance & Verification Disclosure

This result, mathematical proof, certificate generator, and dual zero-float verifiers were developed with AI assistance under the contributor's direction. All certificate inequalities, tree partition completeness checks, AST audits, and negative controls were mechanically executed and verified locally in pure-stdlib zero-float Python 3; no independent third-party replay is claimed yet, so the bound should carry the `*` marker.
