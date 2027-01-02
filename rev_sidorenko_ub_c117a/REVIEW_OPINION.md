# Independent Adversarial Audit — `rev_sidorenko_ub_c117a` ($C_{117} \le 179/125 = 1.432$)

## Audit Scope
Full line-by-line review of `PROOF.md`, `c117a_cert.json`, `verify_c117a_v1.py`, `verify_c117a_v2.py`, `audit_verifiers_ast.py`, and `test_c117a_suite.py`.

## 1. Mathematical Soundness Checks
1. **Territory divider validity (M1):** For every valid continuous-system configuration ($a_i \le t_i \le b_i$, $t_1 \le \dots \le t_m$), $c = \max(a_{i+1}, t_i)$ and $e = \min(b_i, t_{i+1})$ both lie in $[t_i, t_{i+1}]$, as do $\frac{3t_i+t_{i+1}}{4}$ and $\frac{t_i+3t_{i+1}}{4}$. Hence $M_i \in [t_i, t_{i+1}]$, guaranteeing $\mu_i = M_i - M_{i-1} \ge 0$ and $\sum_{i=1}^m \mu_i = b_m - a_1$. No hidden assumptions on $c \le e$. **PASS.**
2. **Pointwise nonnegativity of $\rho$:** For $g \in [\max(a_2, s), \min(b_2, u)]$, $M(g, u; a_3, b_2) \ge g$ and $M(s, g; a_2, b_1) \le g$, so $\rho(s, u) \ge 0$ everywhere. **PASS.**
3. **Normal-form reduction (Lemma 2):**
   - Step A ($b_1 < a_2$ or $a_3 > b_2$) relies strictly on coordinatewise monotonicity (M2) and $s' \le a_2 \le g$, preserving $N, D$ and non-increasing $R$. **PASS.**
   - Step B ($\tau > a_2$ or $t' < b_2$) relies strictly on $M$ depending on $(w_l, w_r)$ only through $(c, e) = (\max(w_l, x), \min(w_r, y))$. Verified directly from the closed form of $M$. **PASS.**
   - Step C relies on affine equivariance (M3). **PASS.**
4. **Monotone four-piece cutoff & symmetry (Lemma 3):**
   - Reversal symmetry $M(1-y, 1-x; 1-w_r, 1-w_l) = 1 - M(x, y; w_l, w_r)$ holds identically, justifying pruning $b_{1,\mathrm{lo}} + a_{3,\mathrm{lo}} \ge 1$ (mode `S`) and deducing (P2) from (P1). **PASS.**
   - Monotone tail dominance (M4) holds for $s \le -1$ and $u \ge 2$ purely from (M2), without needing exact saturation. **PASS.**
5. **Exact Fubini kink completeness (Section 5):** All 12 possible slope kinks of the piecewise-cubic integrand $F(g)$ in `r9216_fubini_v1` / `r18432_fubini_v2` and all 10 possible kinks of the slice integrand in `r9216_slice_s_v1` / `r18432_slice_s_v2` were re-derived from scratch against every `max`/`min` term. No missing kinks. Integer divisibility by 6 (`G = 6 << e_max`) guarantees every `/3` kink is even and every midpoint `(ga + gb) >> 1` is exact. **PASS.**
6. **16-corner multilinear certificate (Lemma 4):** All 9 disjoint sub-rectangle bounds on $[\tau, b_1] \times [a_3, t']$ have the correct convexity/concavity orientation (secant above / tangent below for $\alpha, \beta$; tangent above / secant below for $\gamma, \delta$), all 9 coefficients are nonnegative, and inductive application of Lemma 14 across $(\alpha, \beta, \gamma, \delta) \in [0, 1]^4$ is airtight. **PASS.**

## 2. Software & Certification Audit
- **AST hygiene:** `audit_verifiers_ast.py` reports 0 violations for V1 (`27` defs), 0 violations for V2 (`32` defs, `fractions` and `math` forbidden), 0 shared non-`main` definitions, 0 floats, 0 `ast.Div`, 0 `assert`. **PASS.**
- **Algorithmic orthogonality:** V1 uses scaled-integer piecewise-cubic Simpson quadrature (`9216 * R`); V2 uses scaled-integer direct symbolic polynomial antiderivative integration (`18432 * R`) plus exact 2D/4D dyadic measure conservation (`vol == 1`). **PASS.**
- **Adversarial controls:** `test_c117a_suite.py` passes positive control (`3/2`) and rejects `22/22` planted-error negative controls in both V1 and V2. **PASS.**
- **Full headline certification:** Both V1 and V2 independently accept `c117a_cert.json` ($179/125 = 1.432$, `182` P1 leaves, `344,442` P0 leaves, `3,408` symmetry-pruned leaves, `P3 rho = 179/256`). **PASS.**

## Final Verdict
**ACCEPT** — Zero mathematical, algorithmic, or implementation defects found. Ready for public timestamp archival and upstream PR submission.
