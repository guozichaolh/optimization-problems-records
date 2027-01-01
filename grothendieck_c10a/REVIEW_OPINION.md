# Independent Adversarial Technical Audit: Constant 10a ($K_G^{\mathbb{R}}$)

**Verdict: `APPROVED`**

## 1. Scope of Audit
This adversarial audit reviewed the mathematical proof specification (`PROOF.md`), the standalone pure-Python-3-stdlib zero-float verifier (`verify_c10a.py`), the exact rational certificate (`certificates/c10a_record.json`), and the unit test suite (`tests/test_verify_c10a.py`).

## 2. Line-by-Line Mathematical & Implementation Audit

### 2.1 Convex Combination & Exact Rational Simplex
- **Check:** `load_strict_json` rejects all JSON float literals, `NaN`/`Infinity`, and duplicate keys via `parse_float`, `parse_constant`, and `object_pairs_hook`.
- **Check:** `close_bound_from_CM` verifies strict integer positivity of `weight_main` and all 105 `arcsin_corrections[i].weight_num`, and enforces `w_main + sum(w_arc) == weight_den == 10^14`.
- **Result:** PASS.

### 2.2 High-Degree Odd Arcsine Corrections ($\deg Q_\nu \le 227$) & Sparse Strip Certification
- **Check (Wiener Norm & Oddness):** Every `Q` dictionary is checked to contain only canonical positive odd integer keys (`k_s == str(deg_k)` and `deg_k & 1 == 1`) with exact integer $\ell_1$ norm $\sum |q_k| \le Q_{\mathrm{den}}$, guaranteeing real-valued odd hyperplane rounding realizability on $[-1, 1]$.
- **Check (Strip Condition $|\operatorname{Re} Q_\nu(z)| < 1$ on $|z| \le R_* = 1003/1000$):** `verify_strip_poly` uses exact 2nd-order Taylor interval bisection in 120-bit fixed-point integers over $\theta \in [0, \pi/2]$ (covering $[0, 2\pi]$ by odd cosine symmetry $\cos(k(\pi - \theta)) = -\cos(k\theta)$ and the full closed disk $|z| \le R_*$ by the harmonic maximum principle). Trigonometric evaluations use `cos_sin_fp` at `F_BITS = 180` (certified error $< 2^{-168}$), with explicit outward rounding for both $f(\theta_0)$ and $f'(\theta_0)$ plus the exact 2nd-derivative upper bound $L_2 = \sum k^2 |q_k| R_*^k$.
- **Check (Cauchy Arcsine Tail beyond $M_{\mathrm{arc}} = 7301$):** `close_bound_from_CM` explicitly verifies $R_*^{\max_\nu \deg Q_\nu} < 3$ in exact `Fraction` arithmetic ($1.003^{227} < 1.98 < 3$). Since $|\operatorname{Re} Q_\nu| < 1$ implies $|\operatorname{Re}\arcsin Q_\nu| < \pi/2$ and $|\operatorname{Im}\arcsin Q_\nu| \le |Q_\nu| \le R_*^{\deg Q_\nu}$, the bound $|(2/\pi)\arcsin Q_\nu(z)| \le 1 + (2/\pi) R_*^{\deg Q_\nu} < 3$ is mathematically unconditional.
- **Result:** PASS.

### 2.3 Main 5D Periodic Kernel, Bernstein $E_3$ Quadrature & Signed Kronecker Arithmetic
- **Check:** Exact Machin $\pi$ (`2^-960`), 36-point Gauss–Legendre nodes/weights via sign bracketing of $P_{36}$, Fourier tail $< 2 \times 10^{-20}$ (`J_four = 100, N = 361`), Taylor tail $< 10^{-20}$, Bernstein $E_3$ adaptive panel bisection (2,952 nodes, error $\le 10^{-16}$), signed Kronecker 4th-power assembly with exact dropped-pair mass accounting (`drop_mass = 7.12e-10`), and complementary contour bound (`R = 57/50, K = 68, k = 22`) all pass with strict outward rounding.
- **Result:** PASS.

### 2.4 AST Zero-Float Self-Audit, Hardened Replay & Adversarial Negative Controls
- **AST Audit:** `run_ast_audit` confirms 0 float/complex literals, 0 banned calls (`float`, `round`, `complex`), 0 `assert` statements, 0 integer true-division leaks, 0 negative powers, and 0 banned math/scientific imports.
- **Hardened Execution:** Runs cleanly under `python3 -B -O -I -S` with site-packages disabled and assertions stripped.
- **Negative Controls:** All **16/16** planted-error negative controls (weight-sum mismatch, zero weight, $\ell_1 > 1$, arcsine strip violation, even degree, $P$ contour strip violation, overclaimed UB `1.77959600`, SOTA non-beat `35591953/20000000`, corrupted $C_{10}$ and $M_0$, float JSON, duplicate JSON keys, favorable-direction $C_{10}$ inflation and $M_0$ deflation, upstream $E_3$ panel blowup, and upstream Kronecker overflow) are rejected cleanly with exact diagnostic messages.
- **Unit Tests:** `tests/test_verify_c10a.py` passes `8/8`.

## 3. Audit Conclusion
No mathematical, numerical, or implementation defects were found. The certified upper bound $C_{10a} = K_G^{\mathbb{R}} \le 1.779596106813121 < 177959611/100000000 = 1.77959611$ is unconditionally sound and approved for public archival and upstream submission.
