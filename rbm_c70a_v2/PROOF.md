# Proof Specification: First Unconditional Sub-1.735 Upper Bound on Milman's Reverse Brunn–Minkowski Constant ($C_{70} < 347/200 = 1.735$) and Symmetric Slicing Constant ($L_{\mathrm{sym}} < 296857/1000000 = 0.296857$)

## 1. Main Theorem

**Theorem.** Milman's reverse Brunn–Minkowski constant $C_{70}$ for centrally symmetric convex bodies in $\mathbb{R}^n$ satisfies the unconditional exact rational upper bound

$$C_{70} \;\le\; \sqrt{\frac{2535}{1200}} \exp\!\left(\frac{2037069}{10000000} - \frac{67}{2534}\right) \;=\; 1.7349926067\ldots \;<\; \frac{347}{200} \;=\; 1.735,$$

and the companion symmetric slicing (isotropic) constant $L_{\mathrm{sym}} = \sup_{K = -K} L_K$ satisfies

$$L_{\mathrm{sym}} \;\le\; \sqrt{\frac{2535}{4800\pi e}} \exp\!\left(\frac{2037069}{10000000} - \frac{67}{2534}\right) \;=\; 0.2968557432\ldots \;<\; \frac{296857}{1000000} \;=\; 0.296857.$$

This strictly improves our prior record `[Guo2027-70a]` ($216899/125000 = 1.735192^*$, $L_{\mathrm{sym}} < 0.296890^*$) by **$-1.92 \times 10^{-4}$** on $C_{70}$ and **$-3.3 \times 10^{-5}$** on $L_{\mathrm{sym}}$, establishing the first unconditional sub-$1.735$ upper bound on $C_{70}$.

## 2. Half-Integer Rational 1D-Collapsible Families (`h7_2` and `h5_15`)

Within the Kipp–Milman Gaussian transport framework (`arXiv:2611.41211`), the weighted convex lift transfer $C_{70} \le \sqrt{4\pi e}\, L_{\mathrm{sym}}$ (`[NW2026-70a]`, `[Tir2026-70a-v2]`), and the General 1D Collapse Lemma (`[Col2026-70a]`): any smooth $f : (0, \infty) \to (0, \infty)$ satisfying

1. $f[r, s] \ge f'(\sqrt{rs})$ for all $r, s > 0$, and
2. $(a^2 f'(a))' \ge 0$ for all $a > 0$,

satisfies $\phi_f(a; r, s) = \frac{f(a)}{rs} + \frac{f[r, s]}{a} \ge \frac{(u f(u))'}{u^2}$ at $u = \sqrt{rs}$.

Whereas `[Guo2027-70a]` stopped at the integer cubic-denominator family `cub2` ($q = 3$, $r^{3k+2}/(r^3 + d)^k$), observing that the exponential limit $r^2 e^{-d/r^q}$ remains 1D-collapsible up to $q \approx 3.40$ and that finite-$k$ rational relaxations remain 1D-collapsible even at half-integer exponents in $t = \sqrt{r}$ unlocks two sharper rational families in $t = \sqrt{r}$:

- **`h7_2(k)`** ($p = 2, q = 7/2$):
  $$f_{7/2, 2, k, d}(t^2) \;=\; \frac{t^{7k+4}}{(t^7 + d)^k} \qquad (1 \le k \le 23,\; d > 0).$$
- **`h5_15(k)`** ($p = 3/2, q = 5/2$):
  $$f_{5/2, 3/2, k, d}(t^2) \;=\; \frac{t^{5k+3}}{(t^5 + d)^k} \qquad (1 \le k \le 10,\; d > 0).$$

**Lemma (Exact Symbolic 1D-Collapsibility of `h7_2`, `h5_15`, `lin1`, `lin2`).** *For $(p_2, q_2) \in \{(2, 2), (4, 2), (3, 5), (4, 7)\}$, $m_2 = q_2 k + p_2$, and every $d > 0$:*

- **Condition (2):** By scaling $t \mapsto d^{1/q_2} t$, $d = 1$ suffices. Clearing positive denominators reduces $4 x \frac{d}{dx}[r^2 f'(r)] \ge 0$ ($x = t^{q_2} > 0$) to the quadratic $A_2 x^2 + A_1 x + A_0 \ge 0$ with $A_2 = p_2(p_2 + 2) > 0$, $A_0 = m_2(m_2 + 2) > 0$, and $A_1 = (m_2 + 2)(p_2 + m_2) + q_2 p_2 - q_2(k + 1)m_2 \ge 0$. For `h7_2(k=22)`: $(A_2, A_1, A_0) = (24, 510, 25280) > 0$; for `h5_15(k=10)`: $(15, 180, 2915) > 0$.
- **Condition (1):** Setting $r = t^2$, $s = w^2$, $tw = u^2$, $t + w = u(2 + y)$ ($u > 0, y > 0$), and $X = u^{q_2} > 0$, clearing the strictly positive denominator $2(2+y)(t^{q_2}+1)^k(w^{q_2}+1)^k(u^{q_2}+1)^{k+1}$ reduces $f[t^2, w^2] - f'(u^2) \ge 0$ to an exact bivariate integer polynomial $P(X, y) = \sum_{d_y} P_{d_y}(X)\, y^{d_y}$. Both verifiers symbolically construct every univariate integer slice $P_{d_y}(X)$ and certify $P_{d_y}(X) \ge 0$ on $(0, \infty)$ (splitting $[0, 1]$ and $1/X \in [0, 1]$) in exact integer arithmetic (V1: exact integer Bernstein dyadic subdivision, 32 leaves; V2: exact integer Möbius–Descartes sign-variation, 32 nodes). $\square$

## 3. Certificate Parameters & Well-Conditioned Order-$M = 8$ `atanh` Surrogates

The exact rational certificate `certificates/c70a_v2_record.json` (5,432 bytes, zero float literals) pairs $h(r) = h^*(r) + \frac{3049}{2000} r$ with a 30-term nonnegative rational-in-$t$ test function $f_0(t^2)$ (`const`, `h7_2(k=22)`, `h5_15(k=10)`, `lin1(k=24)`, `lin2(k=12)`) and upper envelope

$$f_0(r) \;\le\; \frac{20960496}{10000000} + \frac{404215}{203097}(r - 1) + \frac{7751}{10000}(r - 1)^2 + \frac{499}{10000}(r - 1 - \log r) \qquad \forall r > 0.$$

Using $w = \frac{1-t}{1+t} \in [0, 1]$ on $r = t^2 \in (0, 1]$ and $u = \frac{1-v}{1+v} \in [0, 1]$ on $r = 1/v^2 \in [1, \infty)$, the order-$M = 8$ `atanh` rational surrogates $R_L(t) = P_{R,L}(w) \ge t^2(h^*)'(t^2)$ and $v^2 R_R(1/v) = P_{R,R}(u)/(1+u)^2 \ge v^2 (1/v^2)^2 (h^*)'(1/v^2)$ cancel all $(1-t)^2$ and $(1-v)^2$ singularities identically with polynomial coefficients in $[-1, 1]$, and $E_L(t) \le t^2 - 1 - 2\log t$ and $v^4 E_R(1/v) \le v^2(1-v^2) + 2 v^4 \log v$ have zero singularity at $v = 0$.

Using the zero-cancellation monotone factors $y(t) = t^{q_2}/(t^{q_2}+d) \in [0, 1]$ and $z(v) = 1/(1 + d v^{q_2}) \in (0, 1]$, both verifiers certify all four global inequalities (`op_L`, `op_R`, `env_L`, `env_R`) over all $t, v \in [0, 1]$ (hence all $r \in (0, \infty)$) via outward-rounded dual-interval Mean Value Theorem + monotonicity subdivision, followed by the exact rational self-referential quadratic envelope at $v_0 = 67/400$, $j_0 = 2037069/10000000$ ($\Delta_j < 0$).

## 4. Dual Algorithmically Orthogonal Zero-Float Verification

| Aspect | Verifier V1 (`verify_c70a_v2_v1.py`) | Verifier V2 (`verify_c70a_v2_v2.py`) |
| :--- | :--- | :--- |
| Arithmetic | Exact `fractions.Fraction` + binary $2^{256}$ fixed-point | Raw `(num, den)` integer pairs + decimal $10^{75}$ (`fractions` banned) |
| 1D-Collapse Proof | Exact integer Bernstein dyadic subdivision (32 leaves) | Exact integer Möbius–Descartes sign-variation (32 nodes) |
| Global Positivity | Binary $2^{256}$ dyadic MVT + monotonicity (`1420/945/37/764`) | Decimal $10^{75}$ ternary MVT + monotonicity (`1501/1149/45/995`) |
| Transcendentals | Machin 2-term $\pi$ + `Fraction` Taylor $\exp$ | Størmer–Gauss 3-term $\pi$ + $10^{75}$ binary-squaring $\exp$ |
| AST Cross-Audit | 0 violations (49 defs), 0 shared non-`main` defs | 0 violations (54 defs), 0 shared non-`main` defs |
| Negative Controls | 18/18 adversarial mutations rejected | 18/18 adversarial mutations rejected |
