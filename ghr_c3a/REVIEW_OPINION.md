# Independent Adversarial Audit Opinion (`ghr_c3a`)

## Verdict: ACCEPT (Zero-Float Exact Integer Certificate Verified Across All Finite Abelian Groups)

### 1. Mathematical & Soundness Checks
- **Torsion Generality**: `max_witness_scale = 1` is strictly enforced by both V1 and V2 (`v1_req(max_scale == 1, ...)` and `z_check(max_scale == 1, ...)`). Every subspace determination witness uses strictly integer coefficients with target scale `1`, so no 2-torsion-free or odd-order restriction is invoked. The bound holds for **all finite abelian groups**.
- **No Unjustified $H(X) = H(Y)$ Symmetry**: The 2D grid $g(i, j)$ and 3-copy cone keep $H(X)$ and $H(Y)$ distinct. Only the subspace lattice and candidate non-Shannon cuts are closed under $X \leftrightarrow Y$ mirroring; the certificate never equates $H(X)$ and $H(Y)$.
- **Exact Cancellation**: Every non-anchor grid variable $g(i, j)$ and every subspace variable $h(u)$ cancels to exact integer `0`, leaving $P_{\mathrm{int}} \cdot L \le Q_{\mathrm{int}}$ with $P_{\mathrm{int}} = 99999999999686$ and $Q_{\mathrm{int}} = 143371105730913$, yielding
  $$
  C_{3a} \le 2 - \frac{P_{\mathrm{int}}}{Q_{\mathrm{int}}} = \frac{186742211462140}{143371105730913} = 1.302509389950778\ldots^*.
  $$
- **Upstream Compatibility**: Verified directly against the unmodified upstream `verify_c3a_ub_v2.py` script from `[Pan2026-3a]` / `[Tir2026-3a-v2]`.

### 2. Software Engineering & Anti-Bug Audits
- **AST Static Audit (`audit_verifiers_ast.py`)**: `0` violations across both V1 and V2 (no `float`, no `/` division, no `assert`, no third-party imports, `fractions` banned in V2), and `0` shared non-`main` function definitions.
- **Negative Control Suite (`tests/test_verify_c3a.py`)**: `15/15 PASS` — 1 positive control plus 14 adversarial mutations (negative grid/cone weights, tampered `P_int`/`Q_int`, `max_witness_scale = 2`, corrupted anchor/NS5/submod witnesses, corrupted NS5 mask coefficient, invalid $S_3$ permutation, corrupted `m5_new` parameter, dropped grid row, Python `bool`-as-`int` injection, and JSON float injection), all dual-rejected by both V1 and V2 under `-B -O -I -S -W error`.
- **Hygiene**: LF line endings across all files, zero private paths or credentials, reproducible in `< 0.2 s` on pure Python 3 stdlib.
