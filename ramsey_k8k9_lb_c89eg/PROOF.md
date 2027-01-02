# Self-Contained Lower Bounds for the Ramsey Multiplicity Constants of $K_8$ ($C_{89e}$) and $K_9$ ($C_{89g}$)

## Main Theorem

Let $C_{89e} = c_8$ and $C_{89g} = c_9$ denote the Ramsey multiplicity constants of $K_8$ and $K_9$:

$$
c_n := \lim_{N \to \infty} \frac{\min k_n}{\binom{N}{n}} = \inf_{W} \bigl( t(K_n, W) + t(K_n, 1 - W) \bigr),
$$

where the infimum ranges over all measurable symmetric graphons $W : [0,1]^2 \to [0,1]$. Assuming only Goodman's theorem ($c_3 \ge 1/4$) and the certified (un-asterisked) $K_6$ Ramsey multiplicity lower bound of Pinho (`[Pin2026r3]`, $C_{89c} \ge 8280981029 / 250000000000000$), we prove:

$$
C_{89e} = c_8 \ge \frac{30539}{10^{16}} = 3.0539 \times 10^{-12}, \qquad
C_{89g} = c_9 \ge \frac{3383}{4 \times 10^{19}} = 8.4575 \times 10^{-17}.
$$

These improve the prior catalogued lower bounds (`[Sha2026-89eL]` $304/10^{14} = 3.04 \times 10^{-12*}$ and `[Sha2026-89gL]` $7.75 \times 10^{-17*}$) by **$+0.457\%$** for $K_8$ and **$+9.129\%$** for $K_9$, while eliminating all $N=8$ flag algebra certificates and all unrefereed external dependencies.

---

## 1. Stationary Finite-Model Reduction and Weighted Objectives

For integers $p, q \ge 2$ and rational weight $g > 0$, define

$$
V_{p,q}(g) := \inf_{W} \bigl( R_p(W) + g B_q(W) \bigr),
$$

where $R_p(W) := t(K_p, W)$ and $B_q(W) := t(K_q, 1 - W)$. By colour swap ($W \mapsto 1 - W$), $V_{p,q}(g) = g V_{q,p}(g^{-1})$. Moreover, monotonicity in clique order gives $V_{p,q}(g) \ge V_{p',q'}(g)$ whenever $p \le p'$ and $q \le q'$.

By standard blow-up compactness, it suffices to prove $R_p + g B_q \ge T$ on every finite symmetric weighted model $(W, \mu)$ with edge weights $W_{ab} \in [0, 1]$, $B_{ab} = 1 - W_{ab}$, and vertex probability distribution $\mu$ minimizing $M := R_p + g B_q$ over the simplex. For any supported vertex $a \in \operatorname{supp}(\mu)$, let $x_a := \sum_b \mu_b W_{ab}$ and $y_a := 1 - x_a$ be its red and blue degrees, and let $H_R(a)$ and $H_B(a)$ be the conditional probabilities that $a$ together with $p-1$ (resp. $q-1$) independent draws forms a red $K_p$ (resp. blue $K_q$), so that $R_p = \mathbb{E}[H_R]$ and $B_q = \mathbb{E}[H_B]$.

**Lemma 1 (KKT Stationarity and Clique-Extension Bounds).** At a simplex minimizer $\mu$ of $M = R_p + g B_q$ with $p \le q$:
1. For every $a \in \operatorname{supp}(\mu)$, first-order KKT optimality gives
   $$p H_R(a) + q g H_B(a) = p R_p + q g B_q \le q M.$$
   Setting $u_r := p/q \in (0, 1]$, we have $u_r H_R(a) + g H_B(a) = M - (1 - u_r) R_p$ identically on $\operatorname{supp}(\mu)$, as well as $H_R(a) \le \frac{q}{p} M$ and $H_B(a) \le \frac{M}{g}$.
2. For any integer $h \ge 2$ satisfying $q T h^{p-1} \le p$ and any $k \ge 2$ satisfying $T k^{q-1} \le g$, whenever $M < T$:
   - Every red $K_p$-free extension bound in $N_R(a)$ obeys $R_{p+1} \le R_p / h$ with deficit $\delta_R := \frac{h-1}{h p}$;
   - Every blue $K_q$-free extension bound in $N_B(a)$ obeys $B_{q+1} \le B_q / k$ with deficit $\delta_B := \frac{k-1}{k q}$.

For any finite family of already-proved inequalities $\{(w_i, t_i)\}$ for $(p, q)$, the pair $(R_p(U), B_q(U))$ lies in the convex region $\{(r, s) \ge 0 : r + w_i s \ge t_i\}$, whose extreme points $\mathcal{H}_{p,q}$ are computed exactly in rational arithmetic. Every linear lower bound $\alpha R_p(U) + \beta B_q(U)$ with $\alpha, \beta \ge 0$ is minimized at a vertex of $\mathcal{H}_{p,q}$.

---

## 2. Base Certificates: $N=7$ Flag Algebra SOS, `[Pin2026r3]` $c_6$, and Moon–Moser

Our induction chain starts from three exact sources:

1. **Goodman's Theorem and `[Pin2026r3]` $c_6$**:
   $$R_3 + B_3 \ge \frac{1}{4}, \qquad R_6 + B_6 \ge \frac{8280981029}{250000000000000}.$$
   The latter is the certified (un-asterisked) $C_{89c}$ lower bound `[Pin2026r3]`.

2. **Self-Contained $N = 7$ Flag Algebra Integer-Factor SOS Certificates (23 certificates)**:
   Let $\mathcal{G}_7$ be the set of all $1{,}044$ unlabeled graphs on $7$ vertices (verified from scratch by orbit-stabilizer completeness $\sum_{G \in \mathcal{G}_7} 7! / |\operatorname{Aut}(G)| = 2^{21}$). We use all $39$ rooted types $\sigma$ of size $k \in \{1, 3, 5\}$ with extension size $m = (7 - k)/2 \in \{3, 2, 1\}$ ($1$ type for $k=1$, $4$ for $k=3$, $34$ for $k=5$). For each type $\sigma$, an integer factor matrix $L_\sigma \in \mathbb{Z}^{r_\sigma \times |\mathcal{F}_\sigma|}$ defines a positive semidefinite matrix $Q_\sigma = L_\sigma^T L_\sigma \succeq 0$ identically by construction. Averaging over all unordered splits $\{U, U'\}$ of the remaining $2m$ vertices (with exact integer multipliers $36, 4, 1$ clearing the common denominator $2520$) yields a nonnegative graphon functional $\mathrm{SOS}(G) \ge 0$, proving
   $$R_a + g B_b \ge \frac{1}{2520 \, S_{\mathrm{int}}^2} \min_{G \in \mathcal{G}_7} \Bigl( 2520 \, S_{\mathrm{int}}^2 (R_a(G) + g B_b(G)) - \mathrm{SOS}_{\mathrm{int}}(G) \Bigr).$$
   The certificate `c89eg_cert.json` provides $23$ such exact $N=7$ certificates covering $(3,7)$ (4 knots), $(4,7)$ (6 knots), $(5,7)$ (7 knots), $(5,6)$ (4 knots), and $(5,5)$ (2 knots).

3. **Exact Moon–Moser Convexity Certificates (91 certificates)**:
   For any graphon with red edge density $p = R_2 \in [0, 1]$ and $l \in \{3, \dots, 9\}$, Moon–Moser (1962) gives $B_l \ge \prod_{j=1}^{l-1} \max(0, 1 - j p)$. On $[0, \frac{1}{l-1}]$, $f_{l,\gamma}(p) = p + \gamma \prod_{j=1}^{l-1}(1 - j p)$ is strictly convex; on $[\frac{1}{l-1}, 1]$, $p + \gamma B_l \ge \frac{1}{l-1}$. Certifying either a boundary sign condition or an exact rational bracket $0 \le p_L \le p_R \le \frac{1}{l-1}$ with $f'_{l,\gamma}(p_L) \le 0 \le f'_{l,\gamma}(p_R)$ gives the exact tangent lower bound
   $$V_{2,l}(\gamma) \ge \max\bigl(f_{l,\gamma}(p_L) + f'_{l,\gamma}(p_L)(p_R - p_L),\; f_{l,\gamma}(p_R) + f'_{l,\gamma}(p_R)(p_L - p_R)\bigr).$$

---

## 3. Four Exact Cascade Engines (110 Rows, 5,780 Rational Segments)

All $110$ cascade rows are verified in strict topological order (every row uses only previously proved bounds):

### 3.1 Ordinary Stationary Neighbourhood Induction (`ORD`, 52 rows)
For $3 \le p \le q$ and integers $h, k \ge 1$ with $q T h^{p-1} \le p$ and $T k^{q-1} \le g$, setting $a = \frac{h}{1 + (p-1)h}$ (with $a_R = p a, b_R = (p-1)a$ if $h > 1$, else $1, 1$) and $b = \frac{k}{1 + (q-1)k}$ (with $a_B = q b, b_B = (q-1)b$ if $k > 1$, else $1, 1$), the vertex-level neighbourhood decomposition proves $V_{p,q}(g) \ge T$ whenever for every $(r, s) \in \mathcal{H}_{p-1,q}$ and $(m, f) \in \mathcal{H}_{p,q-1}$,
$$a_R r x^p + g b_B s x^q + b_R m (1 - x)^p + g a_B f (1 - x)^q - T \ge 0 \qquad \forall x \in [0, 1].$$
V1 proves this by exact integer Bernstein subdivision; V2 proves it by exact convexity/derivative bracketing.

### 3.2 Asymmetric Inner-Decomposition Exchange for $(7, 7, g)$ (`INNER_EX7`, 9 rows)
To reach sharp $(7,7,g)$ bounds without any $N=8$ flag algebra, we combine KKT stationarity ($H_R(a) + g H_B(a) = M < T$, $T h^6 \le 1$, $T k^6 \le g$) with:
- Piecewise-linear nondecreasing reweighting budgets $L_R(x), L_B(y) > 0$, balancing weight $H(x) := \max(y - d_R + L_R(x),\, K(x - d_B + L_B(y)))$ with slacks $Q_R(x) = H(x) - (y - d_R + L_R(x)) \ge 0$ and $Q_B(x) = H(x) - K(x - d_B + L_B(y)) \ge 0$;
- Inner decomposition inside $N_R(a)$ (parameterized by $b_{1R}, b_{2R}, \beta_R, \rho_R$) splitting the $J=0$ blue $K_7$ term and $J \ge 1$ red $K_6$ term across the common neighbourhood $U_{ab} = N_R(a) \cap N_R(b)$ (bounded via $\mathcal{H}_{5,7}$), the mixed neighbourhood $V_{ab} = N_R(a) \cap N_B(b)$ (bounded solely by `[Pin2026r3]` $R_6 + B_6 \ge c_6$), and the direct $N_R(a)$ pairing (bounded via $\mathcal{H}_{6,7}$), together with the blue-side mirror inside $N_B(a)$;
- For any $x > 0$, the exact inner-clique degree bound $B_8(N_R(a)) \le \frac{1}{k x} B_7(N_R(a))$ yields $\rho_R \le \frac{6 k x}{6 k x + 1}$ (and symmetrically $\rho_B \le \frac{6 h y}{6 h y + 1}$), valid on all of $[0, 1]$;
- Monotone nondecreasing polynomial tapers $\beta_B(x), \beta_R(y) \in [0, 1]$ on the codegree-reweighted tangent slopes $A_B(x) = \beta_B(x)^5 A_{B0}$, $B_B(x) = \beta_B(x)^6 B_{B0}$ (and $A_R(y), B_R(y)$), which preserve the rearrangement hypothesis of the Edge-Exchange Lemma while eliminating boundary penalties as $x \to 0$ or $y \to 0$.

This single zero-$N=8$ engine certifies $9$ sharp $(7,7,g)$ bounds ($g \in \{1, 1.45, 1.5, 1.85, 2, 3, 4, 6, 10\}$), including $c_7 \ge 52923 / 2500000000000 = 2.11692 \times 10^{-8}$.

### 3.3 Tapered Asymmetric Codegree-Reweighted Edge Exchange (`ASYM_EX`, 47 rows)
For $3 \le p \le q$ and $g > 0$, using $u_r = p/q \le 1$, any global floor $H(x) \ge m_{\mathrm{lb}} \ge 0$ yields
$$M \mathbb{E}[H] = \mathbb{E}\bigl[(u_r H + (1 - u_r)\mathbb{E}[H]) H_R + g H H_B\bigr] \ge \mathbb{E}\bigl[(u_r H + (1 - u_r) m_{\mathrm{lb}}) H_R + g H H_B\bigr],$$
absorbing $(1 - u_r) m_{\mathrm{lb}}$ into $d'_R := d_R + (1 - u_r) m_{\mathrm{lb}}$. Codegree reweighting on red and blue edges maps the reserved clique budgets $(\xi_R, \kappa_R)$ and $(\xi_B, \kappa_B)$ through the concave exchange function
$$\Theta_r(u, V) := \begin{cases} u, & u \le V, \\ (u^{r-1} V)^{1/r}, & u > V. \end{cases}$$
Because $p \le q$, any global tangent $c_1 u^{p-1} + c_2 u^{q-1} \ge A_0 u - B_0$ verified for all $u \ge 0$ scales homogeneously for every $\beta \in [0, 1]$ as
$$c_1 t^{p-1} + c_2 t^{q-1} \ge (\beta^{q-2} A_0) t - \beta^{q-1} B_0 \qquad \forall t \ge 0.$$
Monotone tapers $\beta_B(x)$ (nondecreasing in $x$) and $\beta_R(y)$ (nondecreasing in $y$) preserve the Edge-Exchange rearrangement inequality across all of $[0, 1]$.

### 3.4 Tapered Symmetric Codegree-Reweighted Edge Exchange (`SYM_EX`, 2 rows: $n=8$ and $n=9$)
For $p = q = n \in \{8, 9\}$ and $g = 1$, colour symmetry reduces the degree domain to $x \in [1/2, 1]$ (with $y = 1 - x \in [0, 1/2]$). The majority side uses constant slope $a_0$ and the minority side uses a monotone nonincreasing-in-$x$ (hence nondecreasing-in-$y$) taper $\beta_{\min}(x) \in [0, 1]$ with $a_{\min} = \beta_{\min}^{n-2} a_0 \le a_0$, $b_{\min} = \beta_{\min}^{n-1} b_0$, ensuring the unified slope function on $[0, 1]$ is globally nondecreasing. Partitioning $[1/2, 1]$ into $129$ exact rational segments (with $N_z = 240$) and applying exact affine minorants on each segment certifies:
- **$n = 8$ (`89e`)**: $h = 44$, $T = 30539 / 10^{16} = 3.0539 \times 10^{-12}$ ($T \cdot 44^7 \approx 0.975 < 1$);
- **$n = 9$ (`89g`)**: $h = 101$, $T = 3383 / (4 \times 10^{19}) = 8.4575 \times 10^{-17}$ ($T \cdot 101^8 \approx 0.916 < 1$).

---

## 4. Dual Orthogonal Zero-Float Verification

All claims are checked from `c89eg_cert.json` by two completely independent pure-stdlib Python 3 verifiers sharing zero non-`main` function names and zero floating-point operations:

- **`verify_c89eg_v1.py`**: Uses `fractions.Fraction`, exact Newton integer $r$-th roots, and exact integer **Bernstein convex-hull bounds** (`inner_z_bernstein_v1`, `inner_t_k7_bernstein_v1`, `bernstein_subdivide_v1`).
- **`verify_c89eg_v2.py`**: Strictly bans `fractions`, `math`, `decimal`, `float`, `assert`, and `/` (`ast.Div`) — using pure `(num, den)` integer pairs, binary-search integer $r$-th roots, and **midpoint-tangent + concavity-endpoint lower bounds** (`inner_z_tangent_v2`, `inner_t_k7_tangent_v2`, `verify_ord_convex_v2`).
- **`audit_verifiers_ast.py`**: Mechanically verifies zero AST violations and zero shared non-`main` function names between V1 and V2.
- **`test_c89eg_suite.py`**: Executes the AST audit, positive controls on both V1 and V2, and **20 targeted adversarial negative controls** (verifying that both V1 and V2 reject every corrupted certificate).

### Reproduction Commands

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c89eg_v1.py c89eg_cert.json
python3 -B -O -I -S -W error verify_c89eg_v2.py c89eg_cert.json
python3 -B -O -I -S -W error test_c89eg_suite.py
```

---

## 5. AI Assistance Disclosure

The proof architecture, optimization of the $N=7$ flag algebra SDP and tapered exchange cascade, exact rational certificate synthesis, dual zero-float verification scripts, negative control suite, and proof write-up were developed with substantial AI assistance and mechanically verified end-to-end by both independent zero-float Python 3 verifiers and the 20-case adversarial test suite.
