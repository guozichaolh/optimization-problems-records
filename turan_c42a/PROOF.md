# Self-Contained Proof of $C_{42a} \ge 1261/2500 = 0.5044$

## 1. Main Theorem

**Theorem.** Let $R_n = \inf_{z_1, \dots, z_n \in \mathbb{C},\, |z_1| = 1} \max_{1 \le k \le n} \left|\sum_{j=1}^n z_j^k\right|$ denote Turan's pure power sum constant (Erdos Problem #519). Then for every integer $n \ge 1$,
$$R_n \ge \frac{1261}{2500} = \frac{5044}{10000} = 0.5044,$$
and consequently $C_{42} = \inf_{n \ge 1} R_n \ge 1261/2500 = 0.5044$.

This strictly improves the prior lower bound $5043/10000 = 0.5043$ (`[Tir2026-42a-v4]`) by $+10^{-4}$ while keeping the entire verification strictly zero-float, zero-true-division, and independently cross-checked by two algorithmically orthogonal pure-Python 3 stdlib verifiers (`verify_c42a_v1.py` at binary scale $2^{40}$ and `verify_c42a_v2.py` at decimal scale $10^{15}$).

---

## 2. Analytic Framework & Global Exact Identities

Fix $q = 5044/10000 = 1261/2500$, $r = 1/\sqrt{2}$, $\xi = q^2 - 1/4 = 441936/10^8$, and $c = 96525/100000 = 3861/4000$. Assume for contradiction that there exists a minimal counterexample $(z_1, \dots, z_n)$ with $z_1 = 1$ and $\max_{1 \le k \le n} |s_k| \le q$, where $s_k = \sum_{j=1}^n z_j^k$. Following the Makai–Andersson–Turan inductive reduction on the Newton–Girard weights $w_j$ and harmonic tail parameters (as formulated in `[Tir2026-42a-v4]`):

1. **Induction threshold $h \ge c$**:
   $$q^2 = \frac{5044^2}{10000^2} < 4 c^2 (1 - c^2) = 4 \left(\frac{96525}{100000}\right)^2 \left(1 - \left(\frac{96525}{100000}\right)^2\right),$$
   verified in exact integer arithmetic (`5044^2 * 100000^4 < 4 * 96525^2 * (100000^2 - 96525^2) * 10000^2`).
2. **Upper bound on $t = s - r$**:
   $$t_{\max} = \frac{q - 1/2}{r} = 0.0044\sqrt{2} < \frac{6223}{10^6},$$
   verified via $2 (2 \cdot 5044 - 10000)^2 \cdot 10^{12} < 6223^2 \cdot (2 \cdot 10000)^2$.
3. **Harmonic tail exponent $\alpha = 5/8$, $\lambda = 41/500$**:
   $$\frac{41}{500} r + \sqrt{\xi} \le \frac{1}{8}, \qquad \frac{2000}{533} > \frac{1}{1 - r},$$
   and for $c_{\mathrm{Harm}}(m) = \prod_{j=1}^m (1 + 5/(8j))$, the exact polynomial monotonicity and step-ratio inequalities hold for all $m \ge 100$, together with the exact big-integer check
   $$40 \, c_{\mathrm{Harm}}(100)^8 \le 97 \cdot 101^4 \cdot 99.$$
   Hence on any slab $t \in [t_{\mathrm{lo}}, t_{\mathrm{hi}}]$, $1/k \le i_{\mathrm{hi}}$ whenever
   $$40 \, i_{\mathrm{hi}}^5 \ge 97 \, (c_0 \, t_{\mathrm{hi}})^8, \qquad c_0 = \frac{r + 41/500}{5/8} + \max\!\left(\frac{1}{1 - r}, \frac{2000}{533}\right).$$
4. **3-term SOS telescoping lower bound on $h = |U_k|/V_k$**:
   For every $B_0 \in (0, 8)$ (we use $B_0 \in \{24, 36, 44, 56, 68\}/100$ for $h$-tightening and $\{48, 58, 68\}/100$ for coupled $M_2$-bounds), $2 B_0 - B_0^2/4 > 0$, yielding the exact telescoping inequality between $1 - h$ and the harmonic deviation $\sum_{j=m}^{k-1}(H_{j,k-1} - 1)\Delta_j$.

---

## 3. Main Analytic Improvement: Free-Gauge Coupled $(h, M_2)$ Variance Theorem

In the coupled $(h, M_2)$ upper bound for $M_2 = \sum_{j=m}^{k-1} (j/k) w_j$, the centered weight deviations $\Delta_j = w_j - \bar{w}$ satisfy $\sum_{j=m}^{k-1} \Delta_j = 0$. Therefore, for **any** real gauge constant $c_{\mathrm{cp}} \in \mathbb{R}$ and any coupling weight $\lambda_{\mathrm{cp}} > 0$,
$$\sum_{j=m}^{k-1} \frac{j}{k}\Delta_j = \sum_{j=m}^{k-1} \left(\frac{j}{k} - c_{\mathrm{cp}}\right)\Delta_j = \sum_{j=m}^{k-1} \left[\left(\frac{j}{k} - c_{\mathrm{cp}}\right) + \lambda_{\mathrm{cp}}(H_{j,k-1} - 1)\right]\Delta_j - \lambda_{\mathrm{cp}} \sum_{j=m}^{k-1}(H_{j,k-1} - 1)\Delta_j.$$
By Cauchy–Schwarz, if there exists a uniform constant $K_{\mathrm{var}}$ such that
$$\sum_{j=m}^{k-1} \left(\left(\frac{j}{k} - c_{\mathrm{cp}}\right) + \lambda_{\mathrm{cp}}(H_{j,k-1} - 1)\right)^2 < K_{\mathrm{var}} (k - m) \qquad \forall\, 1 \le m < k,$$
then $b_2 \le \sqrt{K_{\mathrm{var}} \cdot v_M \cdot \mathrm{remNum}} + \lambda_{\mathrm{cp}} \cdot \mathrm{lin}_{\mathrm{hi}}$, where $c_{\mathrm{cp}}$ drops out completely from the final bound.

The prior bound `[Tir2026-42a-v4]` used $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}}) = (11/20, 1/4)$ with $K_{\mathrm{var}} = 1/25 = 0.040$. Optimizing the free gauge $c_{\mathrm{cp}}$ jointly with $\lambda_{\mathrm{cp}}$ reduces $K_{\mathrm{var}}$ by **27.5%** to $29/1000 = 0.029$:

**Theorem (Free-Gauge Coupled Variance Lemma).** For all integers $m \ge 1$ and $r = k - m \ge 1$, the strict inequality
$$\Delta(m, r, H) := K_{\mathrm{var}} r - \sum_{j=m}^{k-1} \left(\left(\frac{j}{k} - c_{\mathrm{cp}}\right) + \lambda_{\mathrm{cp}}(H_{j,k-1} - 1)\right)^2 > 0$$
holds for both:
- **Family 1**: $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}}, K_{\mathrm{var}}) = \left(\frac{57}{100},\, \frac{3}{10},\, \frac{29}{1000}\right)$,
- **Family 2**: $(c_{\mathrm{cp}}, \lambda_{\mathrm{cp}}, K_{\mathrm{var}}) = \left(\frac{29}{50},\, \frac{7}{25},\, \frac{29}{1000}\right)$.

### Exact Algebraic Proof (Verified Mechanically in Both V1 and V2)

Let $H = H_{m,k-1} = \sum_{t=m}^{k-1} 1/t$. Using the exact finite summation identities
$$\sum_{j=m}^{k-1} H_{j,k-1} = r - (m-1)H, \qquad \sum_{j=m}^{k-1} j H_{j,k-1} = \frac{r(2m+r+1)}{4} - \frac{m(m-1)}{2} H,$$
$$\sum_{j=m}^{k-1} H_{j,k-1}^2 = 2r - (2m-1)H - (m-1)H^2,$$
we obtain the exact quadratic representation in $H$:
$$k^2 \Delta(m, r, H) = \lambda_{\mathrm{cp}}^2 k^2 (m-1) H^2 + k B_k(m, r) H + C_{\mathrm{const}}(m, r),$$
where $B_k(m, r)$ and $C_{\mathrm{const}}(m, r)$ are explicit bivariate polynomials with rational coefficients.

1. **Case $m = 1$**: Here $m - 1 = 0$, so $k^2 \Delta(1, r, H) = (r + 1) B_k(1, r) H_{1,r} + C_{\mathrm{const}}(1, r)$.
   - For both families, $B_k(1, 1 + y)$ has all strictly positive coefficients for $y \ge 0$, so $B_k(1, r) > 0$ for all $r \ge 1$.
   - For $r \in \{1, 2, 3, 4\}$, $\Delta(1, r, H_{1,r}) > 0$ is verified directly with exact rational $H_{1,r}$.
   - For all $r \ge 5$, $H_{1,r} \ge H_{1,5} = 137/60 > 2$, and the shifted polynomial $q_1(5 + y) := 2(6 + y) B_k(1, 5 + y) + C_{\mathrm{const}}(1, 5 + y)$ has all strictly positive coefficients for $y \ge 0$.

2. **Case $m \ge 2$**: Since $\lambda_{\mathrm{cp}}^2 (m - 1) > 0$, $\Delta(m, r, H)$ is strictly convex in $H$ with unique global minimum at $H^* = -B_k / (2 \lambda_{\mathrm{cp}}^2 k (m - 1))$, while $H = H_{m,k-1} \le r/m$. Define $D(m, r) := 2 \lambda_{\mathrm{cp}}^2 k (m - 1) r + m B_k(m, r)$.
   - **Subcase 2a ($H^* \ge r/m \iff D(m, r) \le 0$)**: $\Delta(m, r, H) \ge \Delta(m, r, r/m)$. Let $G_{2a}(m, r) = k^2 m^2 \Delta(m, r, r/m) / r$ (exact divisibility by $r$ is verified symbolically), and shift $(m, r) = (2 + m_1, 1 + r_1)$ with $m_1, r_1 \ge 0$:
     - **Family 1** ($30000 \, G_{2a}(2 + m_1, 1 + r_1)$): subtracting
       $$m_1 r_1 (53 m_1 - 51 r_1)^2 + r_1 (50 m_1 - 50 r_1)^2$$
       leaves a polynomial with all nonnegative integer coefficients and constant term $28248 > 0$.
     - **Family 2** ($15000 \, G_{2a}(2 + m_1, 1 + r_1)$): subtracting
       $$m_1 r_1 (38 m_1 - 34 r_1)^2 + r_1 (50 m_1 - 34 r_1)^2$$
       leaves a polynomial with all nonnegative integer coefficients and constant term $14124 > 0$.
   - **Subcase 2b ($H^* < r/m \iff D(m, r) > 0$)**: $\Delta(m, r, H) \ge \Delta(m, r, H^*) = G_{2b}(m, r) / (4 \lambda_{\mathrm{cp}}^2 k^2 (m - 1))$, where $G_{2b} = 4 \lambda_{\mathrm{cp}}^2 (m - 1) C_{\mathrm{const}} - B_k^2$.
     - **Family 1**: $G_{2b}(m, r) - \frac{3}{50} m \, D(m, r)$, shifted to $(2 + m_1, 1 + r_1)$, has all nonnegative coefficients and positive constant term (`11097 / 250000 > 0`).
     - **Family 2**: $G_{2b}(m, r) - \frac{2}{25} m \, D(m, r)$, shifted to $(2 + m_1, 1 + r_1)$, has all nonnegative coefficients and positive constant term (`123669 / 2343750 > 0`).

Since $m > 0$ and $D(m, r) > 0$ in Subcase 2b, $G_{2b}(m, r) > 0$. Thus $\Delta(m, r, H) > 0$ for all $1 \le m < k$. $\blacksquare$

---

## 4. Slab Partition & Adaptive 8D Branch-and-Bound Verification

The interval $t \in [0, 6223/10^6]$ is partitioned into **27 contiguous slabs**. On each slab:
- $i_{\mathrm{hi}}$ is certified by the exact big-integer 5th-vs-8th power harmonic inequality;
- $(v_{\mathrm{lo}}, v_{\mathrm{hi}})$ are certified by monotone fixed-point contraction;
- Outer-arc exclusion certifies $\mathrm{Re}(y) > 0$ and $|\mathrm{Im}(y)| \le 44/100$;
- The 8-dimensional box $[v_{\mathrm{lo}}, v_{\mathrm{hi}}] \times [0, i_{\mathrm{hi}}] \times [0, 1]^2 \times [-1, 1] \times [c, 1] \times [-44/100, 44/100] \times [t_{\mathrm{lo}}, t_{\mathrm{hi}}]$ is covered by a complete preorder binary split tree whose leaves are refuted by Rules 0–3 using directed-rounding exact integer interval arithmetic (with $M_2$ modes `8..10` implementing Family 1 and `11..13` implementing Family 2).

Both independent verifiers (`verify_c42a_v1.py` at binary scale $2^{40}$ and `verify_c42a_v2.py` at decimal scale $10^{15}$) verify every global identity, every slab bound, and every leaf of the certificate from first principles with zero floating-point operations.
