# Unconditional Upper Bound $C_{20c} < 588599/100000 = 5.88599^*$ on the KLS Constant

## 1. Main Theorem

**Theorem 1 (KLS Constant & Universal Isotropic Log-Concave Poincaré Bound).**
Let $C_{20c}$ denote the Kannan–Lovász–Simonovits (KLS) constant (equivalently the universal isotropic log-concave Cheeger constant), and let $C_P^{\mathrm{iso}}$ denote the universal isotropic log-concave Poincaré constant. Then unconditionally:

1. **Universal Poincaré Constant (Pillar 2):**
   $$C_P^{\mathrm{iso}} \le 13.753947679329 < 13.754$$
   improving the previous best unconditional bound $13.767065778090$ (`[Col2026-20c]`) by $-0.013118$.

2. **Buser-Ledoux Spectral Transfer Constant (Pillar 3):**
   $$C_{\mathrm{buser}} \le 2.518898230590$$

3. **Combined KLS Constant:**
   $$C_{20c} \le \sqrt{C_{\mathrm{buser}} \cdot C_P^{\mathrm{iso}}} \le 5.885982880803 < \frac{588599}{100000} = 5.88599^*$$
   improving the previous best unconditional record $< 588867/100000 = 5.88867^*$ (`[Col2026-20c]`) by $-0.00268$, and establishing the first unconditional sub-$5.886$ upper bound on $C_{20c}$.

---

## 2. Three-Pillar Reduction & Exact Mathematical Architecture

The proof combines three completely independent, exact rational certificates verified by two orthogonal zero-float engines (`verify_c20c_v1.py` and `verify_c20c_v2.py`), plugging directly into the Lean-4-formalized `KLS15` framework (Hongru Zhao, `doi:10.5281/zenodo.23516248`) and the spectral Buser–Ledoux theorem of `[Iqb2026r]` (Proposition 4.1 / Lemma 4.2):

### Pillar 1: Strictly Concave Rational-Pole Quartic Barrier at $J = 92{,}150$
Following `KLS15` (`OriginalCubic4013023465`, $H = 802604693/2000000$, `GenericVariableBarrierAssembly.ScalarVariableBarrierShape`, `RawCubicQuarticTransfer.RawCubicQuarticBarrier`), we construct an explicit strictly decreasing, strictly concave barrier $\phi : [0,1] \to (0,1]$ of the form
$$\phi(u) = 1 - \sum_{k \ge 1} p_k u^k - \sum_{j} \frac{q_j u^{m_j}}{1 - b_j u}, \qquad p_k > 0,\ q_j > 0,\ 0 < b_j < 1,\ m_j \ge 2.$$
Because every term subtracted from $1$ has strictly positive first and second derivatives on $[0,1]$, $\phi$ is automatically strictly decreasing and strictly concave, with $\phi(0)=1$, $\phi(1) > 0$, and $-\phi'(u) > 0$ strictly increasing on $[0,1]$.

Our certificate achieves **$J = 92{,}150$** (a $-1{,}250$ improvement over `[Col2026-20c]`'s $J = 93{,}400$, within $0.23\%$ of the exact Pillar 1 ODE saddle-node limit $J_{\min} \approx 91{,}939.561$) using 2 polynomial terms and 7 rational-pole terms, certified on a gap-free cover of **$1{,}827$ exact dyadic intervals** $[u_L, u_R] \subseteq [0,1]$ with explicit rational $\alpha \in (0,1)$ per interval via outward-rounded monotonicity enclosures:
$$\frac{-\phi'(u_L)}{\phi(u_L)} \left[\alpha \frac{J}{H}\phi(u_R) - \left(\frac{44}{1-\alpha} - 32\right) u_R - 2\sqrt{\frac{384 u_R}{H}}\right] > 29 + \frac{2\left(\sqrt{176 H u_R} + \sqrt{110592}\right)}{\sqrt{J\phi(u_R)}}.$$
By strict concavity of $\phi$, the exact tangent line at $u_0 = 1169/1250$ yields a valid global linear upper bound $\phi(u) \le \phi(u_0) + \phi'(u_0)(u - u_0)$, producing the certified quartic-transfer coefficients
$$A_{\sup} = \frac{J(-\phi'(u_0))}{16H} \approx 16.986723, \qquad B_{\sup} = \frac{J(\phi(u_0) - u_0\phi'(u_0))}{576} \approx 277.285142,$$
lowering the effective quartic slope $B_{\sup} - A_{\sup} H/36$ to $87.929255$ (down $-4.059$ from `[Col2026-20c]`'s $91.988$).

### Pillar 2: Weighted Appell–Hermite Budget & $N=375$-Stage Exact Quadratic Bellman Certificate
Following `KLS15` (`RawCubicQuarticWeightedBudget.ScalarCertificate`, `ExactQuadraticCapBellmanCertificates`, `WeightedOrbitBellmanTail`), we instantiate the weighted Appell–Hermite hierarchy at truncation **$M = 360$** (up from $M = 260$) and Bellman depth **$N = 375$** (up from $N = 275$), with exact rational parameters $K \approx 12.07636$, $C = 1/4$, $c \approx 27.76064$, positive weight profile $t_2=1, t_3,\dots,t_M$, Young profile $y_2,\dots,y_M$, splitting profile $\alpha_2,\dots,\alpha_{2M-1}$, tail parameter $\alpha_{\mathrm{tail}} \le \alpha_{2M-1}$, and sparse cubic-coupling weights $\zeta_d \ge 0$ ($d < M$).

Both verifiers check every inequality required by `KLS15` in exact rational / outward-rounded fixed-point arithmetic:
1. **Cubic coupling caps**: $r_3(b)\zeta_b < 1$ with $r_3(b) = \frac{6(3b-2)}{b(b+1)(b+2)}$.
2. **All finite degrees $5 \le d \le 2M-1$**: $K \frac{t_{d-1}}{t_d} \alpha_{d-1} d^2 - \mathrm{dloss}(d) - 1 - \mathrm{cost}(d) - c > 0$.
3. **Infinite degree tail ($d \ge 2M$)**: $Q_2 > 0$ and $-(F_0 + 1 + c) - Q_1^2 / (4 Q_2) > 0$.
4. **Head budget ($d \in \{2,3,4\}$)**: $\mathrm{cmc}_3, \mathrm{cmc}_4 > 0$ and $c C - (2 c_{2h} t_2 / K^2 + \max(\mathrm{hb}_1, \mathrm{hb}_2)) > 0$, coupling directly to Pillar 1's $(H, A_{\sup}, B_{\sup})$.
5. **$N=375$-stage Bellman SOS recursion**: terminal line $(a_N, b_N) = (t_M, -t_M)$; for every stage $0 \le i < N$, $a_i \ge 0$, $a_{i+1} > 0$, $a_i + b_i \le 0$, $\mu_i \ge 0$, and either ($\mu_i = 0$): $a_i \le w_i$ and $4 a_{i+1}(-b_i) \ge (b_{i+1}-a_i)^2$, or ($\mu_i > 0$): $\Delta_i = \mu_i(4a_{i+1}-\mu_i) > 0$ and $\Delta_i(-b_i - \mu_i \cdot 2/K^2) \ge a_{i+1}(w_i-a_i)^2 + \mu_i(w_i-a_i)(b_{i+1}-w_i) + \mu_i(b_{i+1}-w_i)^2$.
6. **Initial contradiction**: $q \ge 1$, $a_0 q + b_0 > 0$, and $q(a_0 q + b_0) > C$, yielding
   $$C_P^{\mathrm{iso}} \le 1 + K q = 13.753947679329\dots$$

### Pillar 3: Clean-Room $K=37$-Atom Spectral Buser–Ledoux Certificate
Following `[Iqb2026r]` (Proposition 4.1 & Lemma 4.2), for any $a > 0$, $w_0 > 1$, and positive atomic pairs $\{(s_k, c_k)\}_{k=1}^K$ satisfying
$$\Phi_w(u) := w_0\left(1 - e^{-au}\right) + \sum_{k=1}^K c_k u e^{-s_k u} > 1 \qquad \forall\, u \ge 1,$$
one obtains the unconditional Buser–Ledoux constant bound
$$C_{\mathrm{buser}} \le \frac{I(w)^2}{\pi}, \qquad I(w) = 2 w_0 \sqrt{a} + \sum_{k=1}^K \frac{c_k}{\sqrt{s_k}}.$$
Our clean-room certificate uses $a = 1/500000$, $u_{\mathrm{tail}} = 8{,}800{,}000$, and $K = 37$ positive atoms:
- **Tail ($u \ge u_{\mathrm{tail}}$)**: Since $w_0(1 - e^{-au})$ is strictly increasing and all atom terms are positive, $w_0(1 - e^{-a u_{\mathrm{tail}}}) > 1$ certifies $\Phi_w(u) > 1$ on $[u_{\mathrm{tail}}, \infty)$.
- **Compact domain $[1, u_{\mathrm{tail}}]$**: Note that $g_0(u) = w_0(1 - e^{-au})$ is strictly concave ($g_0'' < 0$), while each atom $g_k(u) = c_k u e^{-s_k u}$ has second derivative $g_k''(u) = c_k s_k (s_k u - 2) e^{-s_k u}$. Setting $z = s_k u$, the function $f(z) = (z-2)e^{-z}$ is non-positive on $[0,2]$, strictly increasing on $[2,3]$, and strictly decreasing on $[3,\infty)$ with global maximum $e^{-3}$ at $z=3$. Thus on every subinterval $[u_L, u_R]$ of length $h = u_R - u_L$, $\Phi_w(u) \ge \min(\Phi_w(u_L), \Phi_w(u_R)) - \frac{h^2}{8}\sum_{s_k u_R > 2} c_k s_k \max_{[s_k u_L, s_k u_R]} f(z)$. Adaptive subdivision certifies $\Phi_w(u) > 1$ globally across $[1, u_{\mathrm{tail}}]$ (940 binary leaves in V1; 1,207 ternary leaves in V2), yielding $C_{\mathrm{buser}} \le 2.518898230590$.

---

## 3. Orthogonal Dual Zero-Float Verification & Reproducibility

All computations in `certificates/c20c_record.json` (103,929 bytes, SHA-256 `0f7ce2ba8ad0c5911fee946fc5592c9994b5eda9adccba0dcf3e410f90733249`) are stored as exact integer pairs `[num, den]` with zero floating-point literals. Two structurally independent pure-stdlib Python 3 verifiers confirm every inequality under `python3 -B -O -I -S -W error`:

- **`verify_c20c_v1.py`** (24 top-level defs): `fractions.Fraction` exact arithmetic, base-10 $10^{24}$ outward-rounded fixed-point, Machin's formula for $\pi$, base-2 geometric seeding + binary secant-curvature bisection for Pillar 3.
- **`verify_c20c_v2.py`** (36 top-level defs): `fractions` and `math` completely banned; raw `(num, den)` integer pairs with hand-rolled Euclidean GCD, binary $2^{80}$ outward-rounded fixed-point (including outward-rounded Pillar 2 convolution sums), Størmer–Gauss 3-term formula for $\pi$, base-3 geometric seeding + ternary (3-way) secant-curvature subdivision for Pillar 3.
- **`audit_verifiers_ast.py`**: Static AST audit confirms **0 violations** (zero `float`, zero `ast.Div` `/`, zero `assert`, zero non-stdlib imports) and **0 shared non-`main` top-level function definitions** between V1 and V2.
- **`test_c20c_suite.py`**: Confirms 1/1 positive control accepted and **18/18 adversarial negative controls** (float injection, schema mismatch, SOTA/target tampering, Pillar 1 $H$/sign/gap/$J$/tangent tampering, Pillar 2 degree/$\zeta$/$\alpha_{\mathrm{tail}}$/head-budget/Bellman-terminal/SOS/$q$ tampering, Pillar 3 tail/$\Phi_w$ tampering) dual-rejected by both V1 and V2.

To reproduce from the package root:
```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c20c_v1.py
python3 -B -O -I -S -W error verify_c20c_v2.py
python3 -B -O -I -S -W error test_c20c_suite.py
```
