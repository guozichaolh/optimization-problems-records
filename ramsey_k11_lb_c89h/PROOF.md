# Self-Contained Lower Bound for the Ramsey Multiplicity Constant of $K_{11}$ ($C_{89h}$)

## Theorem

Let $C_{89h} = c_{11}$ be the Ramsey multiplicity constant of $K_{11}$:

$$
C_{89h} := \lim_{n \to \infty} \frac{\min k_{11}}{\binom{n}{11}} = \inf_{W} \bigl( t(K_{11}, W) + t(K_{11}, 1 - W) \bigr),
$$

where the infimum ranges over all measurable symmetric graphons $W : [0,1]^2 \to [0,1]$. Then

$$
C_{89h} \ge \frac{392105107}{10^{40}} = 3.92105107 \times 10^{-32}.
$$

This improves the prior catalogued lower bound $1/\binom{184756}{11} \approx 4.66 \times 10^{-51}$ (Erdős–Szekeres 1935) by a factor of $8.414 \times 10^{18}$ (nearly 19 orders of magnitude). The entire proof is self-contained and does not rely on any external unrefereed certificates.

---

## 1. Off-Diagonal Objective and Base-Case Cut

For integers $k, l \ge 2$ and $\gamma > 0$, define the off-diagonal weighted Ramsey multiplicity infimum

$$
F_{k,l}(\gamma) := \inf_{W} \bigl( R_k(W) + \gamma B_l(W) \bigr),
$$

where $R_k(W) := t(K_k, W)$ and $B_l(W) := t(K_l, 1 - W)$ denote the red and blue $k$-clique and $l$-clique homomorphism densities. By color symmetry ($W \mapsto 1 - W$),

$$
F_{k,l}(\gamma) = \gamma \, F_{l,k}(\gamma^{-1}).
$$

Every path downward from $(11, 11)$ under the recursion $(k, l) \leftarrow \{(k-1, l), (k, l-1)\}$ terminates on the boundary

$$
\mathcal{B} = \{(2, 7), (2, 8), (2, 9), (2, 10), (2, 11)\} \;\cup\; \{(3, 6), (4, 6), (5, 6)\}.
$$

We certify exact rational lower bounds on $\mathcal{B}$ from two elementary, self-contained sources: $N = 6$ Flag Algebra sum-of-squares certificates on $\{(3,6), (4,6), (5,6)\}$, and exact Moon–Moser convexity on $\{(2,l) : 7 \le l \le 11\}$.

---

## 2. $N = 6$ Flag Algebra Sum-of-Squares Base Bounds

Let $\mathcal{G}_6$ be the set of all $156$ unlabeled graphs on $6$ vertices. For any graphon $W$, averaging over uniformly random $6$-vertex samples yields a probability distribution $x \in \Delta(\mathcal{G}_6)$ such that $R_k(W) = \sum_{G \in \mathcal{G}_6} x_G R_k(G)$ and $B_l(W) = \sum_{G \in \mathcal{G}_6} x_G B_l(G)$ for all $2 \le k, l \le 6$.

For each type $\sigma$ on $s \in \{0, 2, 4\}$ labeled vertices (1 type for $s=0$, 2 types for $s=2$, and all 11 unlabeled 4-vertex types for $s=4$; $14$ types total), let $\mathcal{F}_\sigma$ be the set of flags on $m = (6 + s)/2$ vertices extending $\sigma$, and let $P_\sigma[G]$ be the exact rational flag-product matrix averaged over all $6! / ((m-s)!)^2$ ordered embeddings ($20$ for $s=0$, $180$ for $s=2$, $720$ for $s=4$). For any positive integer weights $w_{\sigma,r} > 0$, integer denominator $D > 0$, and integer vectors $v_{\sigma,r} \in \mathbb{Z}^{|\mathcal{F}_\sigma|}$, the averaged square

$$
\mathrm{SOS}(G) := \frac{1}{D} \sum_{\sigma, r} w_{\sigma,r} \, v_{\sigma,r}^T P_\sigma[G] v_{\sigma,r}
$$

satisfies $\sum_{G \in \mathcal{G}_6} x_G \, \mathrm{SOS}(G) = \frac{1}{D} \sum_{\sigma,r} w_{\sigma,r} \, \mathbb{E}_\sigma\bigl[\langle v_{\sigma,r}, f_\sigma \rangle^2\bigr] \ge 0$ for every graphon $W$. Because every term is explicitly a positive-weighted square, positive semidefiniteness holds identically by construction without Cholesky decomposition or floating-point eigenvalue bounds. Therefore,

$$
F_{k,l}(\gamma) \ge \min_{G \in \mathcal{G}_6} \bigl( R_k(G) + \gamma B_l(G) - \mathrm{SOS}(G) \bigr).
$$

Our certificate `c89h_cert.json` contains $30$ exact integer-SOS certificates ($10$ rational knots $\gamma_i$ each for $(3,6)$, $(4,6)$, and $(5,6)$), giving in particular $F_{3,6}(1) \ge 1.81038879 \times 10^{-2}$, $F_{4,6}(1) \ge 1.30250797 \times 10^{-3}$, and $F_{5,6}(1) \ge 1.43017105 \times 10^{-4}$.

---

## 3. Exact Moon–Moser Convexity Base Bounds for $(2, l)$

For any graphon $W$ with red edge density $p = R_2(W) \in [0, 1]$ and blue edge density $q = B_2(W) = 1 - p$, the classical Moon–Moser inequality (1962) implies by induction on $l \ge 2$ that

$$
B_l(W) \ge \prod_{j=1}^{l-1} \max(0,\, j q - (j - 1)) = \prod_{j=1}^{l-1} \max(0,\, 1 - j p).
$$

For $p \ge \frac{1}{l-1}$, we trivially have $R_2 + \gamma B_l \ge p \ge \frac{1}{l-1}$. On $[0, \frac{1}{l-1}]$, define

$$
f_{l,\gamma}(p) := p + \gamma \prod_{j=1}^{l-1} (1 - j p).
$$

For $p \in [0, \frac{1}{l-1})$, writing $g(p) = \prod_{j=1}^{l-1}(1 - j p) > 0$, direct differentiation gives

$$
g''(p) = g(p) \sum_{1 \le i \ne j \le l-1} \frac{i j}{(1 - i p)(1 - j p)} > 0,
$$

so $f_{l,\gamma}$ is strictly convex on $[0, \frac{1}{l-1}]$. Hence:
- if $f'_{l,\gamma}(0) \ge 0$, then $\min_{[0, 1/(l-1)]} f_{l,\gamma} = f_{l,\gamma}(0) = \gamma$;
- if $f'_{l,\gamma}(\frac{1}{l-1}) \le 0$, then $\min_{[0, 1/(l-1)]} f_{l,\gamma} = f_{l,\gamma}(\frac{1}{l-1}) = \frac{1}{l-1}$;
- otherwise, for any rationals $0 \le p_L \le p_R \le \frac{1}{l-1}$ with $f'_{l,\gamma}(p_L) \le 0 \le f'_{l,\gamma}(p_R)$, the unique minimizer lies in $[p_L, p_R]$ and convexity yields

$$
\min_{p \in [0, 1/(l-1)]} f_{l,\gamma}(p) \ge \max\Bigl( f_{l,\gamma}(p_L) + f'_{l,\gamma}(p_L)(p_R - p_L),\; f_{l,\gamma}(p_R) + f'_{l,\gamma}(p_R)(p_L - p_R) \Bigr).
$$

This certifies all $50$ Moon–Moser knots ($10$ knots each for $l = 7, 8, 9, 10, 11$) in exact rational arithmetic.

---

## 4. Disjointness Neighborhood Recursion and Convex-Polynomial Certification

**Lemma (Neighborhood Disjointness).** For every graphon $W$ and integer $k \ge 2$, let $t(x) := \int_0^1 W(x, y)\,dy$ be the red degree of $x \in [0, 1]$, and let $R_x$ (resp. $B_x$) denote the normalized graphon induced on the red (resp. blue) neighborhood of $x$. Then

$$
\int_0^1 \Bigl( t(x)^k R_{k-1}(R_x) + (1 - t(x))^k R_k(B_x) \Bigr)\,dx \le R_k(W).
$$

*Proof.* Sample $k + 1$ independent uniform vertices $(v_1, \dots, v_k, w) \in [0, 1]^{k+1}$, and condition on the event $E_R$ that $(v_1, \dots, v_k)$ forms a red $K_k$ (which has probability $R_k(W)$). Consider the two events:
- $A := \{ w v_1 \text{ is red} \}$, which has joint probability $\mathbb{P}(E_R \cap A) = \int_0^1 t(v_1) \cdot t(v_1)^{k-1} R_{k-1}(R_{v_1})\,dv_1 = \int_0^1 t(x)^k R_{k-1}(R_x)\,dx$;
- $B := \{ w v_1, \dots, w v_k \text{ are all blue} \}$, which has joint probability $\mathbb{P}(E_R \cap B) = \int_0^1 (1 - t(w))^k R_k(B_w)\,dw$.

Since $w v_1$ cannot be both red and blue, $A \cap B = \emptyset$, so $\mathbb{P}(E_R \cap A) + \mathbb{P}(E_R \cap B) \le \mathbb{P}(E_R) = R_k(W)$. $\square$

Applying the Lemma symmetrically to blue cliques of size $l$ gives $\int_0^1 \bigl( t(x)^l B_l(R_x) + (1 - t(x))^l B_{l-1}(B_x) \bigr)\,dx \le B_l(W)$. Multiplying by $\gamma > 0$ and adding yields, for every $k, l \ge 3$:

$$
F_{k,l}(\gamma) \ge \inf_{t \in [0, 1]} \Bigl[ t^k F_{k-1,l}\bigl(\gamma t^{l-k}\bigr) + (1 - t)^k F_{k,l-1}\bigl(\gamma (1 - t)^{l-k}\bigr) \Bigr].
$$

In particular, when $k = l$ and $\gamma = 1$, color symmetry ($F_{k,k-1}(1) = F_{k-1,k}(1)$) and $\min_{t \in [0,1]}(t^k + (1-t)^k) = 2^{1-k}$ give $F_{k,k}(1) \ge 2^{1-k} F_{k-1,k}(1)$.

For general $(k, l, \gamma)$ with $k \le l$, any finite list of proved knots $\{(\gamma_i, L_i)\}$ for $F_{k',l'}$ implies three elementary affine lower bounds $a + b u \le F_{k',l'}(u)$ with $a, b \ge 0$:
1. **Constant** ($u \ge \gamma_i$): $F_{k',l'}(u) \ge L_i$ ($a = L_i, b = 0$).
2. **Linear** ($0 \le u \le \gamma_i$): $F_{k',l'}(u) \ge (L_i / \gamma_i) u$ ($a = 0, b = L_i / \gamma_i$).
3. **Secant** ($\gamma_i \le u \le \gamma_j$, provided $a = \frac{\gamma_j L_i - \gamma_i L_j}{\gamma_j - \gamma_i} \ge 0$ and $b = \frac{L_j - L_i}{\gamma_j - \gamma_i} \ge 0$): writing $u = (1 - \lambda)\gamma_i + \lambda \gamma_j$ with $\lambda \in [0, 1]$ gives $R_{k'} + u B_{l'} = (1-\lambda)(R_{k'} + \gamma_i B_{l'}) + \lambda(R_{k'} + \gamma_j B_{l'}) \ge a + b u$.

On each subinterval $[t_a, t_b] \subseteq [0, 1]$ of a contiguous rational partition covering $[0, 1]$, substituting valid nonnegative affine bounds $a_1 + b_1 u \le F_{k-1,l}(u)$ on $[\gamma t_a^{l-k}, \gamma t_b^{l-k}]$ and $a_2 + b_2 u \le F_{k,l-1}(u)$ on $[\gamma (1-t_b)^{l-k}, \gamma (1-t_a)^{l-k}]$ yields

$$
P(t) := a_1 t^k + b_1 \gamma t^l + a_2 (1 - t)^k + b_2 \gamma (1 - t)^l,
$$

which has $P''(t) \ge 0$ identically on $[0, 1]$ because $a_1, b_1, a_2, b_2, \gamma \ge 0$ and $k, l \ge 3$. By convexity:
- if $P'(t_a) \ge 0$, then $\min_{[t_a, t_b]} P = P(t_a)$;
- if $P'(t_b) \le 0$, then $\min_{[t_a, t_b]} P = P(t_b)$;
- for any rational $t_m \in [t_a, t_b]$, $\min_{[t_a, t_b]} P \ge P(t_m) + \min\bigl(P'(t_m)(t_a - t_m),\; P'(t_m)(t_b - t_m)\bigr)$.

Chaining $298$ certified cascade steps in topological order from $l = 6$ to $(11, 11)$ yields:
- $C_{89c} = c_6 \ge 4.46928453 \times 10^{-6}$,
- $C_{89d} = c_7 \ge 4.52250378 \times 10^{-10}$,
- $C_{89e} = c_8 \ge 1.27654063 \times 10^{-14}$,
- $C_{89g} = c_9 \ge 8.44963230 \times 10^{-20}$,
- $c_{10} \ge 1.23922423 \times 10^{-25}$,
- $C_{89h} = c_{11} \ge \dfrac{392105107}{10^{40}} = 3.92105107 \times 10^{-32}$.

---

## 5. Independent Zero-Float Verification and AI Disclosure

All finite steps ($156$ unlabeled 6-vertex graphs, $14$ flag product tables, $30$ integer-SOS Flag Algebra certificates, $50$ Moon–Moser convexity certificates, and $298$ cascade certificates) are independently verified from scratch with zero floating-point arithmetic by two separately written Python 3 standard-library verifiers sharing zero non-`main` functions:
- `verify_c89h_v1.py`: uses `fractions.Fraction`, degree-bucketed canonicalization of $\mathcal{G}_6$, zero `float`, zero `assert`.
- `verify_c89h_v2.py`: pure-integer `(num, den)` arithmetic banning `fractions`, `math`, and `/` (`ast.Div`), incremental vertex-extension enumeration of $\mathcal{G}_6$ with 1-WL canonicalization, zero `float`, zero `assert`.
- `audit_verifiers_ast.py`: AST-enforces all zero-float, zero-assert, import, and zero-shared-code invariants.
- `test_c89h_suite.py`: verifies AST audit, positive controls, and $20/20$ targeted adversarial negative controls rejected by both verifiers under `python -B -O -I -S -W error`.

**Disclosure**: Prepared with AI assistance (Google Gemini) for SDP synthesis, exact rational rounding, verifier implementation, and drafting; all mathematical proofs, exact rational certificates, and dual zero-float verification runs were audited and verified before submission.
