# Adversarial Review & Verification Audit (`turan_c42a`)

## 1. Scope of Audit

This audit scrutinizes every mathematical, algorithmic, and software-engineering link in the certified proof of
$$R_n \ge \frac{1261}{2500} = \frac{5044}{10000} = 0.5044 \qquad (\forall n \ge 1)$$
for Turan's pure power sum constant $C_{42a}$ (`teorth/optimizationproblems` Problem `42a`).

## 2. Mathematical Soundness Checks

1. **Induction & Global Parameter Consistency**:
   - $q = 5044/10000$, $c = 96525/100000$: checked in exact integer arithmetic that $q^2 < 4 c^2 (1 - c^2)$ (`5044^2 * 100000^4 < 4 * 96525^2 * (100000^2 - 96525^2) * 10000^2`).
   - $t_{\max} = (q - 1/2)/r < 6223/10^6$: checked via $2 (2 \cdot 5044 - 10000)^2 \cdot 10^{12} < 6223^2 \cdot 20000^2$.
   - Harmonic tail exponent $\alpha = 5/8$, $\lambda = 41/500$: exact directed interval check verifies $(41/500) r + \sqrt{\xi} \le 1/8$, $2000/533 > 1/(1 - r)$, exact polynomial monotonicity and step-ratio inequalities for $c_{\mathrm{Harm}}(m)$ ($m \ge 100$), and exact big-integer check $40 \, c_{\mathrm{Harm}}(100)^8 \le 97 \cdot 101^4 \cdot 99$.
2. **Free-Gauge Coupled $(h, M_2)$ Variance Theorem**:
   - **Gauge invariance**: Because $\Delta_j = w_j - \bar{w}$ has zero sum $\sum_{j=m}^{k-1} \Delta_j = 0$, subtracting any constant $c_{\mathrm{cp}}$ from $j/k$ does not alter $\sum_{j=m}^{k-1} (j/k) \Delta_j$. Hence $c_{\mathrm{cp}}$ legitimately drops out of the final upper bound $b_2 \le \sqrt{K_{\mathrm{var}} v_M \mathrm{remNum}} + \lambda_{\mathrm{cp}} \mathrm{lin}_{\mathrm{hi}}$.
   - **Sign handling of $\mathrm{lin}_{\mathrm{hi}}$**: When $\mathrm{lin}_{\mathrm{hi}} < 0$, both verifiers compute `ceil_div(3 * lin_hi, 10)` (Family 1) and `ceil_div(7 * lin_hi, 25)` (Family 2), rounding **upward** (toward $0$) so $b_{2,\mathrm{hi}}$ remains a sound upper bound.
   - **Universal validity for all $1 \le m < k$**:
     - $m = 1$: $B_k(1, 1+y) > 0$ for $y \ge 0$; $r \in \{1, 2, 3, 4\}$ verified exactly with rational $H_{1,r}$; $r \ge 5$ uses $H_{1,r} \ge H_{1,5} = 137/60 > 2$ and verifies all coefficients of $q_1(5 + y)$ are strictly positive.
     - $m \ge 2$, Case 2a ($H^* \ge r/m$): exact divisibility by $r$ verified; subtracting two explicit integer-coefficient SOS squares from $G_{2a}(2+m_1, 1+r_1)$ leaves all nonnegative integer coefficients and strictly positive constant term (`28248` for Family 1, `14124` for Family 2).
     - $m \ge 2$, Case 2b ($D(m, r) > 0$): subtracting $\frac{3}{50} m \, D$ (Family 1) or $\frac{2}{25} m \, D$ (Family 2) from $G_{2b}$ and shifting to $(2+m_1, 1+r_1)$ leaves all nonnegative integer coefficients and strictly positive constant term.
3. **Slab Partition & Directed Rounding**:
   - All 27 slabs partition $[0, 6223/10^6]$ contiguously (`tLo == cur_t` from `0` to `6223`), with zero gaps and zero overlaps.
   - Every slab independently verifies `iHi` (exact big-integer 5th-vs-8th power inequality), `vLo`/`vHi` (monotone fixed point), and outer-arc exclusion (`Re(y) > 0`, `|Im(y)| <= 44/100`).
   - Every leaf verifies a complete preorder binary split tree with exact stack balance (no truncated trees, no trailing tokens) and directed outward rounding on every arithmetic operation.

## 3. Orthogonality & Anti-Cheat Controls

- **Dual Independent Verifiers**:
  - `verify_c42a_v1.py`: binary fixed-point scale $2^{40}$, tuple-based interval functions, Newton `isqrt_floor`.
  - `verify_c42a_v2.py`: decimal fixed-point scale $10^{15}$, class-based `DecIv` arithmetic, binary-search `int_sqrt_dn`, Pascal-triangle binomial shift, independent `2^40 -> 10^15` outward enclosure conversion.
- **AST Audit (`audit_verifiers_ast.py`)**: 0 violations in V1, 0 violations in V2, 0 shared non-`main` top-level definitions. Bans floats, `/`, `assert`, `math`, `fractions`, `decimal`, `numpy`, `scipy`, `sympy`, `ctypes`, `subprocess`, `eval`, `exec`.
- **Negative-Control Suite (`tests/test_verify_c42a.py`)**: 1 positive control + 12 planted-error negative controls (wrong `q`, short coverage, slab gap, bad `iHi`, bad `vHi`, bad `vLo`, truncated tree, trailing token, bad split dim, forged Rule 0 leaf, flipped Rule 3 separating hyperplane, invalid `m2Mode`) — **12/12 dual-rejected by both V1 and V2**.

## 4. Verdict

All release gates pass with zero waivers. The certified lower bound $R_n \ge 1261/2500 = 0.5044$ is mathematically sound, mechanically verified by two orthogonal zero-float verifiers, and ready for public archival and upstream submission.
