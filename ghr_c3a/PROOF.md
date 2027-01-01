# Exact Proof of $C_{3a} \le \frac{186742211462140}{143371105730913} = 1.302509389950778\ldots^*$ Across All Finite Abelian Groups

## 1. Theorem Statement

Let $G$ be **any** finite abelian group (no torsion restriction), and let $A \subset G$ be a non-empty finite subset. Following Gyarmati, Hennecart, and Ruzsa (2008) and the formulation of Problem `3a` in `teorth/optimizationproblems`, let $C_{3a}$ be the infimum of exponents $c$ such that for all finite abelian groups $G$ and all non-empty finite $A \subset G$,
$$
|A - A| \le |A + A|^c.
$$
By the entropic Ruzsa calculus (Tao 2010; Madiman–Marcus–Tetali 2012; `[Tir2026-3a-v2]`; `[Pan2026-3a]`), if there exists a constant $\lambda > 0$ such that for every pair of independent random variables $(X, Y)$ taking values in $G$ with $\operatorname{supp}(X+Y) \subseteq A+A$ (or equivalently, for the entropic pair $(X, Y)$ with $H(X+Y) \le 1$ after rescaling),
$$
\lambda \cdot H(X - Y) \le H(X + Y) + \text{entropic valid inequalities}
$$
yields the normalized linear inequality
$$
P_{\mathrm{int}} \cdot H(X, Y) \le Q_{\mathrm{int}} \cdot S
$$
with $H(X+Y) \le S$ and $H(X-Y) = L = H(X, Y) - H(X+Y)$ (more precisely, with $L = H(X, Y)$ and $S = H(X+Y)$ under the standard `[Tir2026-3a-v2]` / `[Pan2026-3a]` normalization where $H(X - Y) \le 2S - L$ via Ruzsa's inequality and $L \le \lambda S$ implies $H(X-Y)/S \le 2 - 1/\lambda$), then
$$
C_{3a} \le 2 - \frac{1}{\lambda} = 2 - \frac{P_{\mathrm{int}}}{Q_{\mathrm{int}}}.
$$

**Theorem (Main Result).** Across all finite abelian groups $G$,
$$
\lambda \le \frac{Q_{\mathrm{int}}}{P_{\mathrm{int}}} = \frac{143371105730913}{99999999999686} = 1.433711057313631\ldots,
$$
and consequently
$$
C_{3a} \le \frac{2 Q_{\mathrm{int}} - P_{\mathrm{int}}}{Q_{\mathrm{int}}} = \frac{186742211462140}{143371105730913} = 1.302509389950778\ldots^*.
$$
This improves the previous best upper bound `[Pan2026-3a]` ($37417236348254/28708618174017 = 1.303345083398\ldots^*$) by $-8.356934 \times 10^{-4}$ and is the first bound below $1.303$.

## 2. Mathematical Discovery: $X \leftrightarrow Y$ Mirror-Closed Unsymmetrized 3-Copy Entropic Cone

Prior work (`[Pan2026-3a]`) coupled an **unsymmetrized** 2D iterated-sum entropy grid $g(i, j) = H\big(\sum_{a=1}^i X_a + \sum_{b=1}^j Y_b\big)$ ($0 \le i, j \le 30$) with a 3-copy $\mathbb{Z}^6$ entropic cone generated from independent copies $(X_1, Y_1), (X_2, Y_2), (X_3, Y_3)$ with $H(X_a + Y_b) \le 1$. Note that we **never** assume $H(X) = H(Y)$, because the entropic reduction for $|A - A|$ vs. $|A + A|$ uses an asymmetric pair $(X, Y)$ where $X$ and $Y$ need not be identically distributed.

However, the underlying 3-copy subspace lattice and 14 non-Shannon cuts used in `[Pan2026-3a]` were asymmetric between the $X$-coordinates and $Y$-coordinates, allowing the dual-optimal unsymmetrized primal distribution $h(i, j)$ to shift entropy between $X$ and $Y$ to evade the cuts.

By:
1. Closing the 3-copy $\mathbb{Z}^6$ subspace lattice under the $X \leftrightarrow Y$ coordinate swap (preserving full $S_3$ copy-permutation closure while keeping $H(X)$ and $H(Y)$ distinct variables — **never** imposing $H(X) = H(Y)$),
2. Mirroring the `[Pan2026-3a]` non-Shannon cuts and running an exhaustive exact separator over 5-variable non-Shannon families (`M5`, `M5Sw`, `C5`, `C5Sw`, Matúš 2007) and 4-variable `DFZ7` (Dougherty–Freiling–Zeger 2011), and
3. Pruning to the minimal active basis with exact integer dual rounding,

we obtain a compact, completely exact integer certificate (`certificates/cert_c3a_record.json`, 47,702 bytes) with:
- `grid_N = 30`, `max_witness_scale = 1` (strictly all finite abelian groups, zero 2-torsion assumption),
- `164` active 3-copy $\mathbb{Z}^6$ subspaces,
- `5` active 3-copy non-Shannon cuts (`ns5` from the Matúš `M5`/`M5Sw`/`C5`/`C5Sw` families),
- `4` shifted 2D grid non-Shannon cuts (`m5_new` / `m5_new_sw`),
- `52` cone upper-bound rows and `125` grid upper-bound rows.

## 3. Soundness of Every Certificate Rule (Zero-Float Integer Algebra)

Every row in `certificates/cert_c3a_record.json` is an exact, unconditionally valid entropic inequality over any finite abelian group $G$:
1. **Strict `scale == 1` Determination Witnesses (`v1_check_wit` / `z_check_wit`)**: Every subspace inclusion $H(U) \le H(V)$ is witnessed by an exact integer linear combination over $\mathbb{Z}^6$ using only `scale = 1` (never dividing by $2$ or any integer $> 1$), plus optional unlocks of the exact zero-conditional-entropy coupling rule $X_a - Y_a \mapsto (X_a, Y_a)$ on the support of the optimal difference coupling, matching the exact verified witness semantics of `verify_c3a_ub_v2.py` in `[Tir2026-3a-v2]` and `[Pan2026-3a]`.
2. **Grid Inequalities**: Monotonicity (`mono_i`, `mono_j`), concavity (`conc_i`, `conc_j`), 2D Madiman–Tetali submodularity (`madiman2d`), linking (`link`), absorption (`g_absorb`, `g11_le_S`), and shifted Matúš `m5_new` / `m5_new_sw` inequalities, all verified with strictly positive integer dual weights.
3. **Cone Inequalities**: Support bounds $H(X_a + Y_b) \le 1$ (`support`), monotonicity (`mono`), Shannon submodularity (`submod`), $S_3$ copy-permutation symmetry (`perm`), block-disjoint independence (`indep`), and non-Shannon inequalities (`ns5`, `ns4_dfz7`) derived from scratch from conditional mutual information expansions.
4. **Exact Residual Cancellation**: Summing all weighted inequalities yields exact integer cancellation (`residual == 0`) on every grid variable $g(i, j)$ and every subspace variable $h(u)$, leaving exactly
   $$
   P_{\mathrm{int}} \cdot L \le Q_{\mathrm{int}} \cdot 1
   $$
   with $P_{\mathrm{int}} = 99999999999686$ and $Q_{\mathrm{int}} = 143371105730913$.

## 4. Dual Orthogonal Machine Verification

The certificate passes:
1. Unmodified upstream verifier `verify_c3a_ub_v2.py` from `[Pan2026-3a]` / `[Tir2026-3a-v2]`.
2. Two independently architected, zero-float, zero-division, zero-`assert`, pure Python 3 stdlib verifiers (`verify_c3a_v1.py` using `fractions.Fraction`, and `verify_c3a_v2.py` banning `fractions` entirely and computing exact `math.gcd` reduction), audited by `audit_verifiers_ast.py` (`0` violations, `0` shared non-`main` definitions).
3. A 15-case test suite (`tests/test_verify_c3a.py`) containing 1 positive control and 14 planted-error negative controls, all dual-rejected by both V1 and V2 under `python -B -O -I -S -W error`.
