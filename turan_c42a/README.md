# Certified Lower Bound $C_{42a} \ge 1261/2500 = 0.5044$

This package provides a self-contained, zero-float, computer-assisted proof that Turan's pure power sum constant (Erdos Problem #519) satisfies

$$R_n \ge \frac{1261}{2500} = \frac{5044}{10000} = 0.5044 \qquad \text{for all } n \ge 1,$$

and hence $C_{42} \ge 1261/2500 = 0.5044$, strictly improving the prior record `5043/10000 = 0.5043` (`[Tir2026-42a-v4]`) by `+0.00010`.

## Key Mathematical Improvement

We introduce the **Free-Gauge Coupled $(h, M_2)$ Variance Theorem**: because the centered weight deviations satisfy $\sum_{j=m}^{k-1} \Delta_j = 0$, the gauge constant $c_{\mathrm{cp}}$ in $\sum_{j=m}^{k-1} ((j/k - c_{\mathrm{cp}}) + \lambda_{\mathrm{cp}}(H_{j,k-1} - 1))^2 < K_{\mathrm{var}}(k-m)$ drops out completely from the final upper bound on $M_2$. Jointly optimizing $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}})$ reduces $K_{\mathrm{var}}$ by **27.5%** from `1/25 = 0.040` to **`29/1000 = 0.029`** for two exact families:
- **Family 1**: $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}}, K_{\mathrm{var}}) = (57/100,\, 3/10,\, 29/1000)$,
- **Family 2**: $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}}, K_{\mathrm{var}}) = (29/50,\, 7/25,\, 29/1000)$.

Both families are proved for all integers $1 \le m < k$ via exact integer SOS + Positivstellensatz polynomial identities checked from first principles inside both independent verifiers.

## Verification Instructions (Pure Python 3 Stdlib, Zero Floats)

```bash
# 1. AST zero-float / zero-div / zero-assert / orthogonality audit
python3 audit_verifiers_ast.py

# 2. Positive control + 12 planted-error negative controls (all dual-rejected)
python3 tests/test_verify_c42a.py

# 3. Independent Verifier V1 (exact integer binary scale SC = 2^40)
python3 verify_c42a_v1.py certificates/manifest.json

# 4. Algorithmically Orthogonal Verifier V2 (exact integer decimal scale BASE = 10^15)
python3 verify_c42a_v2.py certificates/manifest.json
```

## Package Contents

- `PROOF.md` — Complete self-contained mathematical proof and SOS / Positivstellensatz certificates.
- `verify_c42a_v1.py` — Pure Python 3 stdlib zero-float verifier at binary scale $2^{40}$ (0 AST violations).
- `verify_c42a_v2.py` — Algorithmically orthogonal pure Python 3 stdlib zero-float verifier at decimal scale $10^{15}$ (0 AST violations, 0 shared non-`main` definitions with V1).
- `audit_verifiers_ast.py` — Automated AST auditor enforcing zero floats, zero `/`, zero `assert`, zero `math`/`fractions`/`decimal`/external libs, and 0 shared non-`main` definitions.
- `tests/test_verify_c42a.py` — Positive control + 12 planted-error negative controls dual-rejected by both V1 and V2.
- `certificates/manifest.json` and `certificates/slabs/slab_00.txt.xz` .. `slab_26.txt.xz` — 27-slab preorder binary tree certificate (`36,513,648` leaves, max depth `57`, LZMA2 compressed, max slab `20.76 MB`).
- `GenC42a/` — .NET 10 C# multi-threaded generator source code (`Program.cs`, `GenC42a.csproj`).
- `REVIEW_OPINION.md` — Adversarial review and audit checklist.
- `VERIFICATION_LOG.txt` — Verbatim machine-verified run logs.
- `SHA256SUMS.txt` — Cryptographic checksums of all package files.

## AI-Assistance Disclosure

This bound, the Free-Gauge Coupled $(h, M_2)$ Variance Theorem, the certificate generator, and the dual zero-float verification suite were developed with AI assistance. All mathematical identities and every leaf of the 8-dimensional branch-and-bound proof are independently verified from first principles by two AST-audited, zero-float pure-Python 3 stdlib verifiers (`verify_c42a_v1.py` and `verify_c42a_v2.py`).
