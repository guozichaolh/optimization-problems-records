# Certified Lower Bound $C_{50a} \ge 625827/1000000 = 0.625827$ for Quantum Max Cut

This package provides a self-contained, zero-float, computer-assisted proof that the polynomial-time approximation ratio for Quantum Max Cut on general graphs satisfies

$$C_{50a} \;\ge\; \frac{625827}{1000000} \;=\; 0.625827,$$

strictly improving the prior record `78227/125000 = 0.625816*` (`[Col2026-50a]`) by `+1.10 × 10^-5` (`+1.17 × 10^-5` in curve infimum: `0.62582825` vs `0.62581652`), while reducing the certificate to a **100% continuous 13-component exact rational mixture** (`5,049` bytes, `47` breakpoints, `15,140` gap-free leaves, zero Edmonds matching polytopes, zero threshold jumps).

## Key Structural Advance

We introduce **continuous-threshold high-$c$ hybrid partial-singlet mixtures (`hyb_ps_unif`)**: sampling $\tau \sim \mathrm{Unif}[\tau_a, \tau_b] \subseteq [1/2, 1)$ over exact Pythagorean Bloch triples such as `(112, 15, 113)` ($c = 112/113$, $s_c = 15/113$, exploiting the $O(\sqrt{\varepsilon})$-vs-$O(\varepsilon)$ gain-to-loss scaling $1/s_c \to \infty$ as $c \to 1$) and `(35, 12, 37)`. Since $\tau_a \ge 1/2$, $M_\tau = \{e : z_e > \tau\}$ is deterministically vertex-disjoint by `[PT21]` star monogamy, and the events $\{\tau < z_e\}$ and $\{\tau < 1 - z_e\}$ are mutually disjoint, eliminating both `d2_unif` and point-threshold cliffs.

## Verification Instructions (Pure Python 3 Stdlib, Zero Floats)

```bash
python3 -B -O -I -S audit_verifiers_ast.py
python3 -B -O -I -S tests/test_verify_c50a.py
python3 -B -O -I -S verify_c50a_v1.py certificates/cert_c50a_record.json
python3 -B -O -I -S verify_c50a_v2.py certificates/cert_c50a_record.json
```

## Package Contents

- `PROOF.md` — Complete mathematical derivation of `hyb_ps_unif` and exact interval bounds.
- `certificates/cert_c50a_record.json` — 13-component exact rational certificate (`5,049` bytes, `weight_den = 10^8`, `k_max = 36`, `r_wallis = 72`).
- `verify_c50a_v1.py` — Pure Python 3 stdlib zero-float verifier (binary $2^{96}$, Störmer–Gauss $\pi$, Newton `isqrt`, left-to-right DFS; `0` AST violations).
- `verify_c50a_v2.py` — Algorithmically orthogonal verifier (`fractions` banned, decimal $10^{28}$, Machin $\pi$, 4-step squaring $\exp$, binary-search `isqrt`, bit-op Pauli/Bell checks, reverse Horner, right-to-left DFS; `0` AST violations, `0` shared non-`main` defs with V1).
- `audit_verifiers_ast.py` — AST security and orthogonality auditor.
- `tests/test_verify_c50a.py` — Positive control + 13 planted-error negative controls (all 13/13 dual-rejected by V1 and V2).
- `REVIEW_OPINION.md`, `SUBMISSION_NOTE.md`, `VERIFICATION_LOG.txt`, `SHA256SUMS.txt`.

## AI-Assistance Disclosure

This bound, the continuous-threshold high-$c$ `hyb_ps_unif` optimization, and the dual zero-float verification suite were developed with AI assistance under Zichao Guo's direction, review, and local replay, building on the Level-2 Quantum Lasserre SDP and commuting-circuit / rank-1 partial-singlet framework of `[PT21]`, `[Eri50a2026b]`, `[NW2026-50a]`, `[Son2026-50a]`, `[Iqb2026u]`, `[Tir2026-50a-v2]`, and `[Col2026-50a]`. Marked `*` pending independent third-party replay.
