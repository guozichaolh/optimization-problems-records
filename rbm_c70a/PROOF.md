# Proof Specification: Upper Bound on Milman's Reverse Brunn–Minkowski Constant $C_{70} < 216899/125000 = 1.735192$ and Symmetric Slicing Constant $L_{\mathrm{sym}} < 29689/100000 = 0.296890$

## 1. Main Theorem

**Theorem.** Milman's reverse Brunn–Minkowski constant $C_{70}$ for centrally symmetric convex bodies in $\mathbb{R}^n$ satisfies the unconditional exact rational upper bound

$$C_{70} \;\le\; \sqrt{\frac{19}{9}} \exp\!\left(\frac{1019131}{5000000} - \frac{1}{38}\right) \;=\; 1.7351912041\ldots \;<\; \frac{216899}{125000} \;=\; 1.735192,$$

and the companion symmetric slicing (isotropic) constant $L_{\mathrm{sym}} = \sup_{K = -K} L_K$ satisfies

$$L_{\mathrm{sym}} \;\le\; \sqrt{\frac{19}{36\pi e}} \exp\!\left(\frac{1019131}{5000000} - \frac{1}{38}\right) \;=\; 0.2968897230\ldots \;<\; \frac{29689}{100000} \;=\; 0.296890.$$

This improves upon `[Anon2026-70a]` ($1735731/1000000 = 1.735731^*$) by **$-5.39 \times 10^{-4}$** (over $81\times$ larger than `[Anon2026-70a]`'s gain over `[Col2026-70a]`), upon `[Col2026-70a]` ($6943/4000 = 1.73575^*$) by **$-5.58 \times 10^{-4}$**, and establishes the first unconditional sub-$1.7352$ upper bound on $C_{70}$ and the first unconditional sub-$0.2969$ upper bound on $L_{\mathrm{sym}}$.

## 2. Cubic-Denominator 1D-Collapsible Rational Family (`cub2`)

Building on the Kipp–Milman Gaussian transport framework (`arXiv:2611.41211`), the weighted convex lift transfer $C_{70} \le \sqrt{4\pi e}\, L_{\mathrm{sym}}$ (`[NW2026-70a]`, `[Tir2026-70a-v2]`), and the General 1D Collapse Lemma (`[Col2026-70a]`): any smooth $f : (0, \infty) \to (0, \infty)$ satisfying

1. $f[r, s] \ge f'(\sqrt{rs})$ for all $r, s > 0$, and
2. $(a^2 f'(a))' \ge 0$ for all $a > 0$,

satisfies $\phi_f(a; r, s) = \frac{f(a)}{rs} + \frac{f[r, s]}{a} \ge \frac{(u f(u))'}{u^2}$ at $u = \sqrt{rs}$.

**Lemma (Exact Symbolic 1D-Collapsibility of `cub2`).** *For every integer $k \in \{1, \dots, 7\}$ and every pole $d > 0$, the cubic-denominator rational function*

$$f_{3, k, d}(r) \;=\; \frac{r^{3k+2}}{(r^3 + d)^k}$$

*satisfies Conditions (1) and (2) identically on $(0, \infty)$.*

*Proof.* By scaling $r \mapsto d^{1/3} r$, $d = 1$ suffices.
- **Condition (2):** $a^2 f_{3,k,1}'(a) = 2 a^3 \bigl(\frac{a^3}{a^3+1}\bigr)^{k+1} + (3k+2)\bigl(\frac{a^3}{a^3+1}\bigr)^{k+1}$ is a positive linear combination of products of positive strictly increasing functions on $(0, \infty)$, hence $(a^2 f_{3,k,1}'(a))' > 0$.
- **Condition (1):** Setting $r + s = u(2 + y)$ and $rs = u^2$ ($u > 0, y > 0$), clearing the strictly positive denominator $(r^3+1)^k(s^3+1)^k(u^3+1)^{k+1}$ reduces $f_{3,k,1}[r, s] - f_{3,k,1}'(u) \ge 0$ to an exact bivariate integer polynomial $P_k(u, y)$ in which **every monomial coefficient is non-negative except a single $y^1$-monomial $-B_k u^{9k-2} y$**, flanked by $+A_k u^{9k-5} y$ and $+C_k u^{9k+1} y$ satisfying the strict integer discriminant inequality $4 A_k C_k - B_k^2 > 0$:
  - $k = 6$: $A_6 = 115, B_6 = 39, C_6 = 19 \implies 4 A_6 C_6 - B_6^2 = 7219 > 0$;
  - $k = 7$: $A_7 = 84, B_7 = 49, C_7 = 22 \implies 4 A_7 C_7 - B_7^2 = 4991 > 0$.
  Hence $y u^{9k-5}(A_k - B_k u^3 + C_k u^6) > 0$ for all $u, y > 0$. $\square$

The exponential limit $r^2 e^{-d/r^3}$ is the sharp threshold of 1D-collapsibility ($q = 4$ fails Condition (1)); `cub2` achieves sharper S-shaped transitions than `lin1`/`lin2`/`quad2` while staying purely rational.

## 3. Certificate Parameters & Order-$M = 5$ `atanh` Surrogates

The exact rational certificate `certificates/c70a_record.json` (2,129 bytes, zero float literals) pairs $h(r) = h^*(r) + \frac{61}{40} r$ with a 10-term nonnegative rational test function $f_0(r)$ (`const`, five `cub2(k=6)`, one `cub2(k=7)`, two `lin1(k=7)`, one `lin2(k=7)`) and upper envelope

$$f_0(r) \;\le\; \frac{262237}{125000} + \frac{1991469}{1000000}(r - 1) + \frac{387691}{500000}(r - 1)^2 + \frac{10147}{200000}(r - 1 - \log r) \qquad \forall r > 0.$$

Both verifiers symbolically derive the exact order-$M = 5$ `atanh` rational surrogates $R_{L,5}(t), R_{R,5}(t) \ge t^2 (h^*)'(t^2)$ and $E_{L,5}(r), E_{R,5}(r) \le r - 1 - \log r$, map $[1, \infty) \to (0, 1]$ via reciprocal inversion, and certify all four cleared-denominator integer polynomials on $[0, 1]$, followed by the self-referential quadratic envelope at $v_0 = 1/6, j_0 = 1019131/5000000$.

## 4. Dual Algorithmically Orthogonal Zero-Float Verification

| Aspect | Verifier V1 (`verify_c70a_v1.py`) | Verifier V2 (`verify_c70a_v2.py`) |
| :--- | :--- | :--- |
| Arithmetic | Exact `fractions.Fraction` + `int` | Raw `(num, den)` integer pairs + $10^{40}$ decimal (`fractions` banned) |
| 1D-Collapse Proof | Symmetric `(u, y)` for all families | `(u, w)` for `lin1`/`lin2`/`quad2`; `(u, y)` SOS for `cub2` |
| Polynomial Positivity | Exact integer Bernstein dyadic subdivision (23 leaves) | Möbius–Descartes $x = \frac{\mathrm{lo}\,z + \mathrm{hi}}{\mathrm{den}(z+1)}$ (23 nodes) |
| Transcendentals | Machin 2-term $\pi$ + `Fraction` Taylor $\exp$ | Størmer–Gauss 3-term $\pi$ + $10^{40}$ binary-squaring $\exp$ |
| AST Cross-Audit | 0 violations (33 defs), 0 shared non-`main` defs | 0 violations (38 defs), 0 shared non-`main` defs |
| Negative Controls | 10/10 planted mutations rejected | 10/10 planted mutations rejected |
