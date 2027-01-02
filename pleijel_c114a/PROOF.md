# A Certified Upper Bound $\mathrm{Pl}(Q) < 0.68820198$ for the Pleijel Constant of the Square

## Main Theorem

Let $Q = (0, 1)^2$ be the unit square and let $j = j_{0,1} \approx 2.4048255577$ denote the first positive zero of the Bessel function $J_0$. For every nonzero real Dirichlet eigenfunction $u$ of $-\Delta$ on $Q$ with eigenvalue $\pi^2 q$, the number of nodal domains $\nu(u)$ satisfies

$$
\nu(u) < \frac{199}{200}\frac{\pi q}{j^2}.
$$

Consequently, for every real orthonormal Dirichlet eigenbasis $\mathcal{B} = (u_k)$ on $Q$, the Pleijel constant $C_{114} = \mathrm{Pl}(Q) = \sup_{\mathcal{B}} \limsup_{k \to \infty} \nu(u_k)/k$ satisfies

$$
\mathrm{Pl}(Q) \le \frac{199}{200}\frac{4}{j^2} < \frac{34410099}{50000000} = 0.68820198.
$$

This increases the certified Pleijel deficit $\varepsilon = 1 - \nu(u) \pi j^2 / (\pi^2 q)$ by $+25.0\%$ relative to `[Sch2026-114a]` ($1/250 \to 1/200$), lowering the upper bound on $\mathrm{Pl}(Q)$ from $< 0.688894$ to $< 0.68820198$. The proof allows arbitrary eigenspace multiplicities, coefficients, interior singular zeros, and multiply connected nodal domains (holes).

Every analytic inequality in the final contradiction is reduced to exact rational polynomial nonnegativity on $[0, 1]$ or $[0, 1]^2$ and independently certified with zero floating-point arithmetic by two algorithmically orthogonal pure-stdlib Python 3 verifiers:
- `verify_c114a_v1.py`: exact `fractions.Fraction` algebra + exact integer 1D/2D Bernstein basis transformation with division-free integer de Casteljau bisection (`179` leaves across `40` checks);
- `verify_c114a_v2.py`: pure arbitrary-precision `int` arithmetic (`fractions` banned) + exact integer local Taylor-model enclosures via Horner synthetic-division shift to $[-1, 1]$ and $[-1, 1]^2$ (`654` boxes across `40` checks).

---

## Overview of New Analytical Ingredients

Building on the level-curve turning and angular fourth-moment framework of `[Sch2026-114a]`, four new structural ingredients unlock the $+25.0\%$ jump in the Pleijel deficit:

1. **Decoupled smoothstep cutoff $T_i = \delta h(r) C_i$ and domain weight $f(r)$**:
   In `[Sch2026-114a]`, the single monomial choice $f(r) = r^5$ and $T_i = \delta r C_i$ forced $p(t) = t A_i / E(0) = (j\delta/2) y$ to remain strictly positive as $r \to 0$, trapping the cutoff at $\delta < 1/j \approx 0.4158$. Choosing the cubic smoothstep $h(r) = r^2(3 - 2r)$ (so $h(r)/r = r(3-2r) \to 0$ as $r \to 0$, $h(1) = 1$, $h'(1) = 0$) together with the decoupled weight $f(r) = r^7(\tfrac{7}{2} - \tfrac{3}{2}r - r^2)$ (so $f(1) = 1$, $f'(1) = \tfrac{7}{2} < 5$, $0 \le f(r) \le h(r) \le 1$) removes the $\delta < 1/j$ barrier completely, allowing $\delta = 59/100 = 0.59$ while simultaneously keeping the hole-loss, traceless-curvature, and $L_*$ defect constants small.

2. **Sharp level-set $\arcsin$/series/Padé decay theorem**:
   Using only the monotonicity $a(u) \ge a(t)$ for $u \in [0, s] \subseteq [0, t]$ inside $-(E^2)' \ge 8\pi u a(u)$, we prove the unconditional differential bound
   $$
   -\log \frac{a(t)}{A_i} \ge b \int_0^1 \frac{du}{\sqrt{1 - (b p x) u^2}} \ge b\, S_3(b p x), \qquad S_3(\lambda) = 1 + \frac{\lambda}{6} + \frac{3\lambda^2}{40} + \frac{5\lambda^3}{112},
   $$
   combined with the exact rational Padé lower bound $e^w \ge (1 + w/2 + w^2/12)/(1 - w/2 + w^2/12)$ for $w \ge 0$ (whose proof is the 3-line derivative identity $g'''(w) = \frac{w^2}{12} e^w \ge 0$). This closes over $80\%$ of the gap between the elementary $e^{-b}$ estimate and the exact Bessel disk $J_0$ up to $\delta = 0.59$, tightening both $R(t)^2/(r C_i^2)$ and the tail probability in $\mathrm{Var}(g)$.

3. **Exact Hausdorff angular fourth-moment theorem and AM-GM joint coupling**:
   Exploiting the odd reflection symmetry of Dirichlet eigenfunctions on $Q = (0,1)^2$, the angular law of frequencies is invariant under $\theta \mapsto -\theta$ and $\theta \mapsto \pi - \theta$, so the three angular moments are real Chebyshev expectations of $X = \cos(2\theta) \in [-1, 1]$: $c_1 = m_1$, $c_2 = 2m_2 - 1$, $c_3 = 4m_3 - 3m_1$ with $\mu = c_1^2, \rho = c_2^2, \sigma = c_3^2$. Applying Cauchy–Schwarz to $(1 \pm X) \ge 0$ yields the exact degree-3 Hausdorff moment bounds $(m_2 \pm m_3)(1 \pm m_1) \ge (m_1 \pm m_2)^2$. Substituting $m_1 = u \in [0,1]$, $m_2 = u^2 + (1 - u^2)v$ ($v \in [0,1]$) algebraically cancels both denominators $(1 \pm u)$ and proves $\rho + \sigma - 5\mu \le 1$ (certified at $M_* = 100001/100000$), sharpening `[Sch2026-114a]`'s $2\,\mathrm{Var}(|Z|^2) + \|(1+\Delta)B\|_2^2 \le 8.05$ to $8$. Moreover, five exact rational AM-GM tangent linearizations couple $\mathrm{Var}(|Z|^2) \le 1+\rho$, $\|(1+\Delta)B\|_2^2 = 5 - 5\mu - \rho + \sigma$, $\langle |Z|^4 \rangle \le 2+\rho$, and the $(e_v, e_h)$ defect split with zero square roots in the final contradiction.

4. **Per-$r$ combined variance linearization with optimal centering $\mu_*$ and exact closed-form polynomial integrals**:
   Using exact bivariate rational polynomials $\bar{x}(r,y), \underline{R}_2(r,y), F(r,y)$, every level-set integral in $y \in [0,1]$ evaluates analytically as an exact polynomial in $r$. Centering $g = 2\Psi/\delta$ at $\mu_* = 5951/10000$ (above $\mu_1$) and combining $V(r) = v_0(r) + (\mu_r - \mu_*)^2 - \mathrm{rec}(r)$ per domain parameter $r$ before linearizing in $(1-r)$ cuts the variance $r$-drift penalty by an order of magnitude while keeping the $E_1$ integrand $F(r,y) - \gamma r/c_+$ inside the $y$-integral.

---

## 1. Bessel Zero Bracket and Torus Fourth Moments

### 1.1 Exact Bessel Zero Bracket

For $x > 0$,
$$
J_0(x) = \sum_{n=0}^{\infty} \frac{(-1)^n (x/2)^{2n}}{(n!)^2}, \qquad -J_0'(x) = J_1(x) = \sum_{n=0}^{\infty} \frac{(-1)^n (x/2)^{2n+1}}{n!(n+1)!}.
$$
Whenever $0 < x^2 < 8$, the terms of $J_1(x)$ alternate and decrease strictly in magnitude from $n=0$ onward, so $J_1(x) > \frac{x}{2}(1 - \frac{x^2}{8}) > 0$; thus $J_0$ is strictly decreasing on $(0, \sqrt{8})$. For the same range $0 < x^2 < 8$, the terms of $J_0(x)$ alternate and decrease strictly in magnitude for all $n \ge 1$ since $\frac{(x/2)^2}{(n+1)^2} < \frac{2}{4} < 1$. Therefore every odd partial sum $S_{2M+1}(x)$ is a strict lower bound on $J_0(x)$ and every even partial sum $S_{2M}(x)$ is a strict upper bound.

With
$$
j_- = \frac{240482555}{10^8}, \qquad j_+ = \frac{240482556}{10^8}, \qquad c_- = \frac{j_-^2}{4}, \qquad c_+ = \frac{j_+^2}{4},
$$
exact rational evaluation verifies $j_+^2 < 8$, $S_{15}(j_-) > 0$, and $S_{16}(j_+) < 0$, certifying $j_- < j < j_+$ and $c_- < c := j^2/4 < c_+$.

### 1.2 Reflection Symmetry and Fourth Moments

Dilate $Q = (0,1)^2$ by $\pi\sqrt{q}$ so its area is $A = \pi^2 q$ and $-\Delta u = u$. Normalize $\langle u^2 \rangle = 1$, where $\langle \cdot \rangle$ denotes normalized area average on the dilated square (equivalently on the doubled torus $\mathbb{T}^2 = (\mathbb{R}/2\pi\sqrt{q}\mathbb{Z})^2$ obtained by odd reflection across $x_1 = 0$ and $x_2 = 0$). Define
$$
w = |\nabla u|, \qquad H = D^2 u, \qquad Z = (u_{11} - u_{22}, 2 u_{12}), \qquad B = |Z|^2 - u^2 = 2(|H|^2 - u^2).
$$
Since $u$ is real and odd in both coordinates on $\mathbb{T}^2$, its Fourier series $u(x) = \sum_{|k|=1} \hat{u}(k) e^{i k \cdot x}$ satisfies $\sum_{|k|=1} |\hat{u}(k)|^2 = 1$ and $|\hat{u}(\pm k_1, \pm k_2)| = |\hat{u}(k_1, k_2)|$. Let $\theta \in [0, 2\pi)$ be the angle of a signed frequency $k$ drawn with probability $|\hat{u}(k)|^2$. By invariance under $\theta \mapsto -\theta$, $\mathbb{E}[\sin(2n\theta)] = 0$ for all $n \ge 1$. Setting $X = \cos(2\theta) \in [-1, 1]$ and $m_r = \mathbb{E}[X^r]$, we have the exact real angular moments
$$
c_1 = \mathbb{E}[e^{2i\theta}] = m_1, \qquad c_2 = \mathbb{E}[e^{4i\theta}] = 2m_2 - 1, \qquad c_3 = \mathbb{E}[e^{6i\theta}] = 4m_3 - 3m_1,
$$
with $\mu = c_1^2$, $\rho = c_2^2$, $\sigma = c_3^2$.

Every zero-sum quadruple of unit vectors $k_1 + k_2 + k_3 + k_4 = 0$ pairs into opposites (a nonzero chord midpoint uniquely determines its unit-circle chord). Hence for all moments of orders $2$ and $4$ of $u, \nabla u, Z$, the distinct unoriented wave pairs $\{k_i, -k_i\}$ of mean square $p_i = 2|\hat{u}(k_i)|^2$ ($\sum p_i = 1$) behave identically to independent uniform phases. As shown in `[Sch2026-114a, §1]`, this gives the exact identities:
$$
\langle w^2 \rangle = \langle |Z|^2 \rangle = 1, \qquad \langle B \rangle = 0, \qquad \langle u^4 \rangle = 3 - \frac{3}{2}\sum_i p_i^2 \le 3,
$$
$$
\langle w^2 |Z|^2 \rangle = 1 - \frac{1}{2}\sum_i p_i^2 \le 1, \qquad \langle |Z|^4 \rangle = 2 + \rho - \frac{3}{2}\sum_i p_i^2 \le 2 + \rho,
$$
and consequently $\mathrm{Var}(u^2) \le 2$ and $\mathrm{Var}(|Z|^2) \le 1 + \rho$.

Furthermore, for $k, l$ drawn independently from $|\hat{u}(\cdot)|^2$ with $t = k \cdot l = \cos(\theta_k - \theta_l)$ and $|k + l|^2 = 2 + 2t$, the bilinear Fourier multiplier of $B = |Z|^2 - u^2$ is $2(t^2 - 1)$ (which vanishes at $k = \pm l$, i.e. $t = \pm 1$), and $(1 + \Delta)$ acts on $e^{i(k+l)\cdot x}$ by $1 - (2 + 2t) = -(1 + 2t)$. Because every nonzero sum $\xi = k + l$ of distinct unit vectors $k \ne \pm l$ has exactly two ordered representations $(k, l)$ and $(l, k)$ with equal summands, Parseval's identity and sign symmetry $t \leftrightarrow -t$ yield the exact identity
$$
\|(1 + \Delta) B\|_2^2 = 8\,\mathbb{E}\bigl[(1 - t^2)^2 (1 + 4t^2)\bigr] = 5 - 5\mu - \rho + \sigma. \tag{1}
$$

### 1.3 Exact Hausdorff Angular Moment Theorem

**Lemma 1 (Hausdorff Moment Bound).** *For every probability law of $X \in [-1, 1]$ with $c_1 = m_1$, $c_2 = 2m_2 - 1$, $c_3 = 4m_3 - 3m_1$,*
$$
\rho + \sigma - 5\mu = c_2^2 + c_3^2 - 5 c_1^2 \le M_* := \frac{100001}{100000}. \tag{2}
$$
*(In fact the sharp maximum is $1$, attained at $X \equiv 0$ and at $\mathbb{P}(X = 1/2) = 2/3, \mathbb{P}(X = -1) = 1/3$.)*

*Proof.* Replacing $X$ by $-X$ preserves $(\mu, \rho, \sigma)$, so we may assume $m_1 \in [0, 1]$. If $m_1 = 1$, then $X = 1$ a.s., giving $\mu = \rho = \sigma = 1$ and $\rho + \sigma - 5\mu = -3 \le M_*$. For $m_1 \in [0, 1)$, we have $m_1^2 \le m_2 \le 1$, so we write $u = m_1 \in [0, 1)$ and $v = (m_2 - u^2)/(1 - u^2) \in [0, 1]$, whence $m_2 = u^2 + (1 - u^2)v$. Since $1 + X \ge 0$ and $1 - X \ge 0$ a.s., Cauchy–Schwarz gives
$$
(m_2 + m_3)(1 + m_1) = \mathbb{E}[(1+X)X^2]\,\mathbb{E}[1+X] \ge \bigl(\mathbb{E}[(1+X)X]\bigr)^2 = (m_1 + m_2)^2,
$$
$$
(m_2 - m_3)(1 - m_1) = \mathbb{E}[(1-X)X^2]\,\mathbb{E}[1-X] \ge \bigl(\mathbb{E}[(1-X)X]\bigr)^2 = (m_1 - m_2)^2.
$$
Substituting $m_1 = u$ and $m_2 = u^2 + (1 - u^2)v$, the factors $1 \pm u$ cancel algebraically:
$$
m_1 + m_2 = (1 + u)\bigl(u + (1 - u)v\bigr), \qquad m_1 - m_2 = (1 - u)\bigl(u - (1 + u)v\bigr).
$$
Hence $m_3 \in [m_3^{\mathrm{lo}}(u, v), m_3^{\mathrm{hi}}(u, v)]$ where both endpoints are exact polynomials on $[0, 1]^2$:
$$
m_3^{\mathrm{lo}}(u, v) = (1 + u)\bigl(u + (1 - u)v\bigr)^2 - m_2, \qquad m_3^{\mathrm{hi}}(u, v) = m_2 - (1 - u)\bigl(u - (1 + u)v\bigr)^2.
$$
Therefore $c_3 = 4 m_3 - 3 u \in [c_3^{\mathrm{lo}}(u, v), c_3^{\mathrm{hi}}(u, v)]$, so $c_3^2 \le \max\bigl((c_3^{\mathrm{lo}})^2, (c_3^{\mathrm{hi}})^2\bigr)$. Both bivariate polynomials $M_* - \bigl(c_2(u,v)^2 + c_3^{\mathrm{lo}}(u,v)^2 - 5u^2\bigr)$ and $M_* - \bigl(c_2(u,v)^2 + c_3^{\mathrm{hi}}(u,v)^2 - 5u^2\bigr)$ are certified nonnegative on $[0, 1]^2$ by both verifiers (`hausdorff_lo`, `hausdorff_hi`). $\square$

---

## 2. Nodal Domain Decomposition and Level-Set Identities

Put $A_0 = \pi j^2$. For each nodal domain $D_i$ of $u$, let $v = |u|$ on $D_i$, $A_i = |D_i| = s_i A_0$, $d_i = s_i - 1$, $r_i = 1/s_i \in (0, 1]$, and $M_i = \int_{D_i} v^2$. By positivity of $v$ on $D_i$, the first Dirichlet eigenvalue of $D_i$ is $1$, so Faber–Krahn gives $s_i \ge 1$ and $d_i \ge 0$. Suppose for contradiction that
$$
\varepsilon := 1 - \frac{\nu A_0}{A} = \langle 1 - r_i \rangle = \frac{1}{A}\sum_i d_i A_0 \le e := \frac{1}{200}.
$$
Within a single domain $D_i$, let $a(t) = |\{x \in D_i : v(x) > t\}|$ and $E(t) = \int_{\{v > t\}} v$. By real analyticity of $u$, the critical set $\{w = 0\}$ has measure zero, so $a$ and $E$ are absolutely continuous and strictly decreasing on $[0, \max v]$. For almost every regular level $t \in (0, \max v)$, let $P(t)$ be the total length of $\{v = t\}$ and $P_0(t) = 2\sqrt{\pi a(t)}$. Coarea, the divergence theorem, Cauchy–Schwarz, and isoperimetry give:
$$
L(t) = -a'(t) = \int_{v=t}\frac{ds}{w}, \qquad E(t) = \int_{v=t} w\,ds, \qquad E'(t) = -t L(t) = t a'(t), \qquad E(t) L(t) \ge P(t)^2 \ge 4\pi a(t).
$$
With $C_i = E(0)/(2\pi j)$, $R(t) = E(t)/P_0(t)$, and $H_i = A_0 C_i^2 / M_i$, we have the standard identities and inequalities from `[Sch2026-114a, §2]`:
$$
D(t) := R(t)^2 L(t) - E(t) = D_v(t) + D_h(t), \qquad D_v = \int_{v=t}\frac{(w - R)^2}{w}\,ds \ge 0, \qquad D_h = 2R(P - P_0) \ge 0,
$$
$$
\int_0^{\max v} D(t)\,dt \le d_i M_i, \qquad R(t)^2 \le \frac{M_i}{4\pi}, \qquad \frac{M_i}{A_0} \le C_i^2 \le \frac{c\, s_i M_i}{A_0}, \tag{3}
$$
$$
H_i = 1 + \frac{2}{M_i}\int_0^{\max v} \frac{t\,a(t)}{E(t)} D(t)\,dt, \qquad 1 \le H_i \le 1 + 2d_i \le r_i^{-2}, \qquad M_i^2 \le \frac{A_0 H_i}{c}\int_{D_i} u^4. \tag{4}
$$

---

## 3. Decoupled Smoothstep Cutoff and Sharp Level-Set Decay Theorem

Fix the exact rational parameters and polynomials on $r \in [0, 1]$:
$$
\delta = \frac{59}{100}, \qquad \theta = \frac{1}{10}, \qquad \gamma = 1 - \theta^2 = \frac{99}{100}, \qquad \beta = \frac{1}{1 + \theta} = \frac{10}{11},
$$
$$
h(r) = r^2(3 - 2r), \qquad f(r) = r^7\left(\frac{7}{2} - \frac{3}{2}r - r^2\right).
$$
Both verifiers certify $h(1) = f(1) = 1$, $h(r)/r^2 > 0$, $0 \le f(r) \le h(r) \le 1$ on $[0, 1]$. On each domain $D_i$ (writing $r = r_i \in (0, 1]$ and $C = C_i > 0$), set
$$
T_i = \delta h(r) C_i, \qquad W = \left(1 - \frac{v}{T_i}\right)_+.
$$
For $t = T_i y$ ($y \in [0, 1]$), define the dimensionless variables $x(t) = a(t)/A_i$,
$$
b(t) = \frac{4\pi t}{E(0)} = \frac{2\delta}{j} h(r) y \in [b_-(r, y), b_+(r, y)], \qquad p(t) = \frac{t A_i}{E(0)} = \frac{j\delta}{2} \frac{h(r)}{r} y \in [p_-(r, y), p_+(r, y)],
$$
where $k_- = 2\delta/j_+$, $z_- = j_-\delta/2$, $z_+ = j_+\delta/2$, $b_-(r,y) = k_- h(r) y$, $p_-(r,y) = z_- r(3-2r) y$, and $p_+(r,y) = z_+ r(3-2r) y$.

### 3.1 Non-Circular Proof That $T_i < \max v$

On $[0, \min(T_i, \max v))$, $-a'(s) = L(s) \ge 4\pi a(s)/E(s) \ge 4\pi a(s)/E(0)$, so $a(s) \le A_i e^{-b(s)} \le A_i e^{-b_-(r, s/T_i)} \le A_i \bigl(1 - b_-(r, s/T_i) + \tfrac{1}{2}b_-(r, s/T_i)^2\bigr)$ (since $e^{-w}$ is decreasing and $e^{-w} \le 1 - w + w^2/2$ unconditionally for all $w \ge 0$, with $1 - w + w^2/2 \ge 1/2 > 0$). Integrating $E'(s) = s a'(s)$ by parts gives $E(t) = E(0) - \int_0^t a(s)\,ds + t a(t)$. If $\max v \le T_i$, taking $t \uparrow \max v$ would yield
$$
0 = \frac{E(\max v)}{E(0)} \ge 1 - \frac{1}{E(0)}\int_0^{T_i} A_i\!\left(1 - b_-(r, s/T_i) + \frac{b_-(r, s/T_i)^2}{2}\right)ds = 1 - p(T_i)\!\left(1 - \frac{b_-(r,1)}{2} + \frac{b_-(r,1)^2}{6}\right) \ge 1 - p_+(r,1)\!\left(1 - \frac{b_-(r,1)}{2} + \frac{b_-(r,1)^2}{6}\right) > 0,
$$
where the final strict positivity on $[0, 1]$ is certified (`cutoff_valid`). Hence $T_i < \max v$, and $a(t) > 0$, $E(t) > 0$ on $[0, T_i]$.

### 3.2 Sharp $\arcsin$/Series/Padé Decay Theorem

**Lemma 2 (Level-Set Decay and Slope Lower Bound).** *For all $(r, y) \in [0, 1]^2$ and $t = T_i y$:*
$$
x(T_i y) = \frac{a(T_i y)}{A_i} \le \bar{x}(r, y), \qquad \frac{R(T_i y)^2}{r C_i^2} \ge \underline{R}_2(r, y) \ge 1, \tag{5}
$$
*where $\bar{x}(r,y)$ and $\underline{R}_2(r,y)$ are the exact bivariate rational polynomials stored in the certificate.*

*Proof.* Fix $t = T_i y \in (0, T_i]$. Since $-(E(s)^2)' = 2 s E(s) L(s) \ge 8\pi s a(s)$ a.e. and $a(u) \ge a(t)$ for all $u \in [0, s] \subseteq [0, t]$, integrating from $0$ to $s$ yields
$$
E(s)^2 \le E(0)^2 - 8\pi \int_0^s u\,a(u)\,du \le E(0)^2 - 4\pi s^2 a(t) = E(0)^2\left(1 - b(t) p(t) x(t)\,(s/t)^2\right).
$$
Since $E(t) > 0$, we have $\lambda := b(t)p(t)x(t) \in (0, 1)$. Dividing $-a'(s)/a(s) \ge 4\pi/E(s)$ and integrating over $s \in [0, t]$ (substituting $s = t u$) gives
$$
-\log x(t) = \int_0^t \frac{-a'(s)}{a(s)}\,ds \ge b(t) \int_0^1 \frac{du}{\sqrt{1 - \lambda u^2}} = b(t)\sum_{n=0}^{\infty} \frac{\binom{2n}{n}}{4^n(2n+1)}\lambda^n \ge b_-(r,y)\,S_3\bigl(b_-(r,y)\,p_-(r,y)\,x(t)\bigr),
$$
where $S_3(\lambda) = 1 + \frac{1}{6}\lambda + \frac{3}{40}\lambda^2 + \frac{5}{112}\lambda^3$ has strictly positive coefficients.

Next, for all $w \in [0, 1]$, define $g(w) = (1 - \frac{w}{2} + \frac{w^2}{12}) e^w - (1 + \frac{w}{2} + \frac{w^2}{12})$. Direct differentiation gives $g(0) = g'(0) = g''(0) = 0$ and $g'''(w) = \frac{w^2}{12} e^w \ge 0$, so $g(w) \ge 0$; since $1 - \frac{w}{2} + \frac{w^2}{12} > 0$, we obtain the exact Padé lower bound
$$
e^w \ge \frac{1 + w/2 + w^2/12}{1 - w/2 + w^2/12} \qquad (w \ge 0).
$$
Both verifiers certify on $[0, 1]^2$ that $0 < \underline{x}(r, y) \le \bar{x}(r, y) \le 1$, $0 \le L(r, y) \le 1$, $L(r, y) \le b_-(r, y)\,S_3\bigl(b_-(r, y)\,p_-(r, y)\,\underline{x}(r, y)\bigr)$, and
$$
\bar{x}(r, y)\!\left(1 + \frac{L}{2} + \frac{L^2}{12}\right) \ge 1 - \frac{L}{2} + \frac{L^2}{12}.
$$
If $x(T_i y) > \bar{x}(r, y)$, then $x(T_i y) > \underline{x}(r, y)$, so $b_- S_3(b_- p_- x(T_i y)) \ge L(r, y)$, whence
$$
1 \ge x(T_i y)\,\exp\bigl(b_- S_3(b_- p_- x(T_i y))\bigr) > \bar{x}(r, y)\,e^{L(r,y)} \ge \bar{x}(r, y)\,\frac{1 + L/2 + L^2/12}{1 - L/2 + L^2/12} \ge 1,
$$
a contradiction. Thus $x(T_i y) \le \bar{x}(r, y)$ everywhere on $[0, 1]^2$.

For the slope lower bound, set $\bar{\phi}(r, y) := \frac{1}{y}\int_0^y \bar{x}(r, s)\,ds$ and $A_{\mathrm{bar}}(r, y) := 1 - p_+(r, y)\bar{\phi}(r, y)$. Since $x(s)$ is decreasing on $[0, t]$, $\frac{1}{t}\int_0^t x(s)\,ds - x(t) \ge 0$, and $p(t) \le p_+(r, y)$, we have
$$
\frac{E(t)}{E(0)} = 1 - p(t)\!\left(\frac{1}{t}\int_0^t x(s)\,ds - x(t)\right) \ge 1 - p_+(r, y)\bigl(\bar{\phi}(r, y) - x(t)\bigr) = A_{\mathrm{bar}}(r, y) + p_+(r, y)\,x(t).
$$
Both verifiers certify $A_{\mathrm{bar}}(r, y) > 0$ on $[0, 1]^2$. Dividing by $\sqrt{x(t)}$ and squaring,
$$
\frac{R(t)^2}{r C_i^2} = \frac{(E(t)/E(0))^2}{x(t)} \ge \frac{(A_{\mathrm{bar}} + p_+ x(t))^2}{x(t)}.
$$
For $x \in (0, \bar{x}]$, the function $\psi(x) = (A_{\mathrm{bar}} + p_+ x)^2 / x$ satisfies: (i) unconditionally by AM-GM, $\psi(x) \ge 4 p_+ A_{\mathrm{bar}}$; and (ii) whenever $A_{\mathrm{bar}} \ge p_+ \bar{x}$, $\psi$ is decreasing on $(0, \bar{x}]$, so $\psi(x) \ge (A_{\mathrm{bar}} + p_+ \bar{x})^2/\bar{x}$. Both verifiers certify on every subbox of $[0, 1]^2$ that either ($A_{\mathrm{bar}} - p_+ \bar{x} \ge 0$ and $(A_{\mathrm{bar}} + p_+ \bar{x})^2 - \bar{x}\underline{R}_2 \ge 0$) or $4 p_+ A_{\mathrm{bar}} - \underline{R}_2 \ge 0$, together with $\underline{R}_2 \ge 1$. $\square$

---

## 4. Lower Bound on $K$ from Turning of Level Curves

As in `[Sch2026-114a, §§3–4]`, the vector field $\mathbf{V} = (\Delta v)\nabla v - D^2 v \nabla v$ satisfies $\operatorname{div}\mathbf{V} = -B/2$ and outward flux $\kappa w^2$ on regular superlevels $\{v > t\}$. Since $\langle B \rangle = 0$ and $1 - W = 0$ on $\partial D_i$, integrating $(1 - f(r_i) + f(r_i) W) B/2$ over each $D_i$ gives the exact identity
$$
K := \frac{1}{2}\bigl\langle \bigl(1 - f(r) + f(r) W\bigr) B \bigr\rangle = \frac{1}{A}\sum_i \frac{f(r_i)}{T_i}\int_0^{T_i}\int_{v=t} \kappa w^2\,ds\,dt. \tag{6}
$$
Define the separate velocity and perimeter/hole defect averages
$$
e_v := \frac{1}{A}\sum_i C_i^{-2}\int_0^{T_i} D_v(t)\,dt, \qquad e_h := \frac{1}{A}\sum_i C_i^{-2}\int_0^{T_i} D_h(t)\,dt.
$$
By (3), $e_v \ge 0$, $e_h \ge 0$, and $e_v + e_h \le \frac{1}{A}\sum_i d_i A_0 = \varepsilon \le e$.

Writing $\kappa w = (v + \zeta)/2$ with $|\zeta| \le |Z|$ and replacing $w^2$ by $R^2 + (w^2 - R^2)$ inside (6) yields the turning main term plus trace, hole, and traceless errors:

1. **Turning main term and trace-loss offset**:
   By Gauss–Bonnet on a regular superlevel with $n$ holes, $\int \kappa\,ds \ge 2\pi(1 - n)$. Averaging (5) over $y \in [0, 1]$ and using $2\pi C_i^2 = \frac{2}{j^2} H_i M_i \ge \frac{2}{j_+^2} H_i M_i$, the positive turning contribution is at least $\langle m(r) H_i u^2 \rangle$, where
   $$
   m(r) := \frac{2}{j_+^2}\, r f(r) \int_0^1 \underline{R}_2(r, y)\,dy.
   $$
   For $t \le T_i$, $E(t)/E(0) \ge 1 - p_+(r, 1)\bar{\phi}(r, 1) \ge 0$ (`one_m_zphi`), so by Cauchy–Schwarz and $H_i \ge 1$, $T_i a(t)/E(t) \ge T_i E(t)/M_i \ge k_- h(r)\bigl(1 - z_+ r(3-2r)\bar{\phi}(r, 1)\bigr) H_i \ge k_- h(r)\bigl(1 - z_+ r(3-2r)\bar{\phi}(r, 1)\bigr)$. Using (4) for $H_i - 1$ offsets part of the trace loss $\frac{1}{2} f(r) \int_0^{T_i}(t/T_i) D(t)\,dt$: with
   $$
   \mathrm{off}_{\mathrm{rel}}(r) := \frac{4 k_-}{j_+^2} r h(r)\!\left(\int_0^1 \underline{R}_2(r, y)\,dy\right)\!\bigl(1 - z_+ r(3-2r)\bar{\phi}(r, 1)\bigr),
   $$
   both verifiers certify $\frac{1}{2} - \mathrm{off}_{\mathrm{rel}}(r) \ge 0$ (`half_m_off`), so the net trace loss is at most $\bigl\langle (\frac{1}{2} - \mathrm{off}_{\mathrm{rel}}(r)) \frac{f(r)}{r}(1 - r) u^2 \bigr\rangle$.

2. **Hole loss**:
   Because $Q$ is simply connected and $v = |u|$ is superharmonic ($-\Delta v = v > 0$) on $D_i$, the signed continuation equal to $v$ on $D_i$ cannot attain an interior positive minimum or nonnegative interior zero inside any bounded hole of $\{v > t\}$ (strong minimum principle), so every hole contains a complete opposite-sign nodal domain of area $\ge A_0$. Thus isoperimetry gives $P - P_0 \ge 2\pi j n$ and $2\pi R^2 n \le R D_h / (2j)$. By (3), $R/C_i \le j/2$, so the hole loss per level is at most $\frac{f(r)}{4\delta h(r)} D_h$. By Cauchy–Schwarz and (4),
   $$
   \frac{1}{A}\sum_i \frac{f(r_i)^2}{h(r_i)^2} C_i^2 \int_0^{T_i} D_h\,dt \le \frac{1}{A}\sum_i \frac{f(r_i)^2}{h(r_i)^2}\frac{d_i H_i^2}{c}\int_{D_i} u^4 \le \frac{3}{c_-}\sup_{r\in[0,1]}\frac{f(r)^2 (1-r)}{h(r)^2 r^5} \le \bar{Y},
   $$
   certified by `Y_cap`. Hence the total hole loss is at most $\frac{1}{4\delta}\sqrt{e_h \bar{Y}}$.

3. **Traceless error**:
   By coarea and Cauchy–Schwarz, the traceless part $\frac{1}{2\delta}\bigl\langle 1_{v<T_i} \frac{w-R}{C_i}\frac{f(r)}{h(r)}(w+R)\zeta\bigr\rangle$ is bounded by $\frac{1}{2\delta}\sqrt{e_v \cdot \langle 1_{v<T_i} z_0(r)(w+R)^2 |Z|^2 \rangle}$ with $z_0(r) := (f(r)/h(r))^2 \in [0, 1]$. For all $w, R \ge 0$, AM-GM gives $z_0(w+R)^2 \le 4 w^2 + \tau(z_0) R(R - w)_+$ where $\tau(z_0) = 8 - 4z_0 - 4\sqrt{(1-z_0)(4-z_0)} = \frac{4 z_0}{2 - z_0 + \sqrt{(1-z_0)(4-z_0)}}$. Using $R^2 \le M_i/(4\pi)$, (3), (4), and $\langle u^4 \rangle \le 3$,
   $$
   \langle 1_{v<T_i} \tau^2 R^2 (R-w)_+^2 \rangle \le 3 \sup_{r\in[0,1]} \frac{\tau(z_0(r))^2 (1-r)}{r^3} \le \bar{\tau}.
   $$
   Writing $K_\tau := \bar{\tau}/3$, $H_\tau := 8 - 9z_0 + 2z_0^2$, $T := \frac{16(1-r)}{K_\tau r^3} z_0^2$, and using $(2 - z_0 + \sqrt{(1-z_0)(4-z_0)})^2 = H_\tau + 2(2-z_0)\sqrt{(1-z_0)(4-z_0)}$ together with the identity $H_\tau^2 - 4(2-z_0)^2(1-z_0)(4-z_0) = z_0^2$, the inequality $\tau(z_0)^2(1-r) \le K_\tau r^3$ holds whenever either **(Clause A)** $H_\tau - T \ge 0$ or **(Clause B)** $16(1-r)(2H_\tau - T) - K_\tau r^3 \ge 0$. Clearing the strictly positive denominator $D_0(r)^2 = (h(r)/r^2)^4 = (3-2r)^4$ reduces both clauses to pure polynomials in $r$, certified by `tau_cap`. Since $\langle w^2 |Z|^2 \rangle \le 1$ and $\langle |Z|^4 \rangle \le 2 + \rho$, Cauchy–Schwarz gives
   $$
   \text{traceless error} \le \frac{1}{2\delta}\sqrt{e_v\bigl(4 + \sqrt{(2+\rho)\bar{\tau}}\bigr)}.
   $$

Combining the turning term and all three errors yields
$$
K \ge \left\langle \left[m(r) - \left(\frac{1}{2} - \mathrm{off}_{\mathrm{rel}}(r)\right)\frac{f(r)}{r}(1-r)\right] u^2 \right\rangle - \frac{1}{2\delta}\sqrt{e_v\bigl(4 + \sqrt{(2+\rho)\bar{\tau}}\bigr)} - \frac{1}{4\delta}\sqrt{e_h \bar{Y}}. \tag{7}
$$

---

## 5. Upper Bound on $K$ from the Scalar Spectral Test $\Psi$

Let $F(r, y)$ be the exact bivariate polynomial in the certificate; both verifiers certify $0 < F(r, y) \le 1$, $F(r, y)\underline{R}_2(r, y) \ge 1$, and $F(r, y) \ge \gamma r / c_+$ on $[0, 1]^2$. On each domain $D_i$, define $\Psi(v)$ by $\Psi(0) = \Psi'(0) = 0$ and
$$
\Psi''(v) = \frac{f(r)}{r C_i^2}\, W(v/T_i)\, F(r, v/T_i) \quad (0 \le v \le T_i), \qquad \Psi''(v) = 0 \quad (v > T_i).
$$
Then $\Psi''(v) R(v)^2 \ge f(r) W(v/T_i)$ on $[0, T_i]$. Putting $I = \frac{1}{2}\langle \Psi'' w^2 B \rangle$ and using $1 - a^2/\gamma \le 2\beta(1 - a)$ for $a = w/R$ (from squaring $a - (1 - \theta)$) yields
$$
K \le \frac{I}{\gamma} - \frac{1}{2}\langle (1 - f(r)) u^2 \rangle + \langle L_* |Z|^2 \rangle + E_1, \qquad L_* := \frac{1}{2}(1 - f(r)) + \beta f(r) W (1 - w/R),
$$
with $E_1 := \frac{1}{2\gamma}\langle (\Psi'' w^2 - \gamma f(r) W) u^2 \rangle$.

### 5.1 Tight $E_1$ Bound (Retaining $F(r,y)$ Inside the Integral)

On each regular level $t = T_i y \in (0, T_i)$, $L(t) \ge E(t)/R(t)^2 \ge E(t)/(c_+ C_i^2)$ by (3) and $E(t) \le E(0)$. Since $F(r, y) - \gamma r / c_+ \ge 0$ (`F_ge_grc`), integrating over $t \in [0, T_i]$ and using $T_i^3 E(0)/(2 C_i^2) = \pi j \delta^3 h(r)^3 C_i^2 \le \frac{j_+ \delta^3}{4} \frac{h(r)^3}{r} M_i$ gives
$$
E_1 \le \sup_{r\in[0,1]} \frac{j_+ \delta^3}{4\gamma}\,\frac{f(r) h(r)^3}{r^2} \int_0^1 y^2(1-y)\!\left(F(r, y) - \frac{\gamma r}{c_+}\right)dy \le \bar{E}_1,
$$
certified by `E1_cap`.

### 5.2 Separated $(e_v, e_h)$ Moments of $L_*$

Using the exact level identities $\int_{v=t}(1 - w/R)/w = (D_v + D_h/2)/R^2$, $\int_{v=t}(1 - w/R)^2/w = D_v/R^2$, and $R^2 \ge r C_i^2$, each domain $D_i$ with $d_i = d_{v,i} + d_{h,i} + d_{\mathrm{rem},i}$ (where $d_{m,i} = (C_i^2 A_0)^{-1}\int_0^{T_i} D_m\,dt$) satisfies:
$$
\langle L_* \rangle \le \sup_{r\in[0,1]}\!\left[\frac{1 - f(r)}{2(1-r)} + \beta \frac{f(r)}{r}\right] \varepsilon \le \bar{L}_1\, e,
$$
$$
\langle L_*^2 \rangle \le \bar{L}_{2,v}\, e_v + \bar{L}_{2,h}\, (e - e_v),
$$
where $\bar{L}_{2,v} \ge \sup_r \left[\frac{(1-f)^2}{4(1-r)} + (\beta(1-f) + \beta^2 f)\frac{f}{r}\right]$ and $\bar{L}_{2,h} \ge \sup_r \left[\frac{(1-f)^2}{4(1-r)} + \frac{\beta(1-f)}{2}\frac{f}{r}\right]$ (`L1_cap`, `L2v_cap`, `L2h_cap`; note that the $d_{\mathrm{rem},i}$ coefficient $\frac{(1-f)^2}{4(1-r)}$ is $\le L_{2,h}(r)$ everywhere). Centering $|Z|^2$ gives
$$
\langle L_* |Z|^2 \rangle \le \bar{L}_1\, e + \sqrt{\bigl(\bar{L}_{2,v}\, e_v + \bar{L}_{2,h}(e - e_v)\bigr)(1 + \rho)}. \tag{8}
$$

---

## 6. Spectral Integration by Parts and Per-$r$ Combined Variance Bound

Because $\Psi(0) = \Psi'(0) = 0$ and $\Psi \in C^{1,1}$ on each nodal domain (vanishing quadratically at $\partial D_i$), extending $\Psi(v)$ to $\mathbb{T}^2$ introduces no boundary or singular-zero seam terms (`[Sch2026-114a, §6]`), giving
$$
2 I = \langle \Psi (1 + \Delta) B \rangle + \langle (v \Psi' - \Psi) B \rangle. \tag{9}
$$
Define the exact polynomials
$$
p_r(r) = \int_0^1 2(1-t)F(r,t)\,dt, \qquad b_r(r) = \int_0^1 2t(1-t)F(r,t)\,dt, \qquad D_r(r,y) = \int_y^1 2t(1-t)F(r,t)\,dt.
$$
On domain $D_i$, $v\Psi' - \Psi$ increases from $0$ to the plateau $H_r^* = \frac{\delta^2}{2}\frac{f(r)h(r)^2}{r} b_r(r)$ at $v = T_i$ and stays constant above $T_i$. Both verifiers certify $b_1 - \frac{f(r)h(r)^2}{r} b_r(r) \ge 0$ (`H_star_mono`), so $H_r^* \le H_1^* = \frac{\delta^2}{2} b_1$. Subtracting $H_1^*$ using $\langle B \rangle = 0$ and applying $B \ge -u^2$ (with $u^2 = T_i^2 y^2$ below $T_i$ and $C_i^2 A_i \le c_+ r^{-2} M_i$) yields
$$
\frac{1}{2\gamma}\langle (v\Psi' - \Psi) B \rangle \le \frac{\delta^2}{4\gamma}\left\langle \left(b_1 - \frac{f(r)h(r)^2}{r} b_r(r)\right) u^2 \right\rangle + \overline{\mathrm{drop}},
$$
where $\overline{\mathrm{drop}} \ge \sup_{[0,1]^2} \frac{\delta^4 c_+}{4\gamma} \frac{f(r) h(r)^4}{r^3} y^2 D_r(r, y)$ (`drop_cap`).

For the first term of (9), set $g = 2\Psi / \delta = g_0 + \xi$, where with $x = v/C_i$ and $y = v/T_i$,
$$
g_0 = \frac{f(r) h(r)}{r} p_r(r) x - \delta \frac{f(r) h(r)^2}{r} b_r(r), \qquad \xi = \delta \frac{f(r) h(r)^2}{r}\,\tilde{\xi}_r(r, y)\,1_{y<1}, \qquad \tilde{\xi}_r(r,y) = 2\int_y^1 (t-y)(1-t)F(r,t)\,dt.
$$
Let $\mathbb{E}_i$ denote the normalized area average on $D_i$. Since $\mathbb{E}_i[x] = 2r/j$ and $\mathbb{E}_i[x^2] = r/H_i \le r$, we have $\mu_r := \mathbb{E}_i[g_0] = f(r)h(r)\frac{2}{j}p_r(r) - \delta\frac{f(r)h(r)^2}{r} b_r(r)$ and
$$
\mathrm{Var}_i(g_0) \le v_0(r) := \left(\frac{f(r)h(r)}{r}\right)^2 r\, p_r(r)^2 \left(1 - \frac{4r}{j_+^2}\right).
$$
Fix the rational centering constant $\mu_* = 5951/10000$. Writing $H(r, y) := \xi \cdot (2\mu_* - 2g_0 - \xi)$ for $y \in [0, 1]$ (with $H(r, 1) \equiv 0$), we have the exact identity
$$
\mathbb{E}_i[(g - \mu_*)^2] = \mathrm{Var}_i(g_0) + (\mu_r - \mu_*)^2 - \mathbb{E}_i[H(r, v/T_i)].
$$
Both verifiers certify $2\mu_* - 2g_0 - \xi > 0$ (`gap_H_pos`) and $-\partial_y H(r, y) \ge 0$ (`neg_dH_nonneg`) on $[0, 1]^2$, and $H(r, 1) \equiv 0$. By Stieltjes integration by parts and Lemma 2 ($\Pr_i[v/T_i > y] = a(T_i y)/A_i \le \bar{x}(r, y)$),
$$
\mathbb{E}_i[H(r, v/T_i)] = \int_0^1 \bigl(-\partial_y H(r, y)\bigr)\bigl(1 - \Pr_i[v/T_i > y]\bigr)\,dy \ge \int_0^1 \bigl(-\partial_y H(r, y)\bigr)\bigl(1 - \bar{x}(r, y)\bigr)\,dy =: \mathrm{rec}(r).
$$
Replacing $2/j$ in $\mu_r$ by the exact reciprocal midpoint $j_-^{-1} + j_+^{-1} = \frac{1}{2}(2/j_- + 2/j_+)$ defines $\mu_{\mathrm{mid}}(r) := f(r)h(r)(j_-^{-1} + j_+^{-1}) p_r(r) - \delta\frac{f(r)h(r)^2}{r} b_r(r)$. For every $j \in [j_-, j_+]$, $\bigl|\frac{2}{j} - (j_-^{-1} + j_+^{-1})\bigr| \le \Delta_\mu := j_-^{-1} - j_+^{-1}$ holds identically. Since $0 \le f(r)h(r)p_r(r) \le 1$ (`fhp_lo`, `fhp_hi`) and $|\mu_{\mathrm{mid}}(r) - \mu_*| \le 1$ (`mu_mid_lo`, `mu_mid_hi`), we have $|\mu_r - \mu_{\mathrm{mid}}(r)| \le \Delta_\mu$ and $(\mu_r - \mu_*)^2 \le (\mu_{\mathrm{mid}}(r) - \mu_*)^2 + 2\Delta_\mu + \Delta_\mu^2$. Defining the exact polynomial $V_{\mathrm{mid}}(r) := v_0(r) + (\mu_{\mathrm{mid}}(r) - \mu_*)^2 - \mathrm{rec}(r)$ and certifying $\bar{V}_s \ge 0$ and $(V_{\mathrm{mid}}(r) - V_{\mathrm{mid}}(1))/(1-r) \le \bar{V}_s$ (`Vs_cap`), averaging over domains (using $\varepsilon \le e$ and $\bar{V}_s \ge 0$) yields
$$
\mathrm{Var}(g) \le \langle (g - \mu_*)^2 \rangle \le V_{\mathrm{mid}}(1) + \bar{V}_s\, e + 2\Delta_\mu + \Delta_\mu^2 \le \bar{V}. \tag{10}
$$
Since $(1 + \Delta)B$ has zero mean, Cauchy–Schwarz gives $\frac{1}{2\gamma}\langle \Psi (1 + \Delta)B \rangle \le \frac{\delta}{4\gamma}\sqrt{\bar{V}}\,\|(1 + \Delta)B\|_2$.

---

## 7. Exact Rational AM-GM Linearization and Final Contradiction

Define the domain-defect polynomial
$$
P(r) := m(1) - m(r) - \frac{1}{2}(1 - f(r)) + \left(\frac{1}{2} - \mathrm{off}_{\mathrm{rel}}(r)\right)\frac{f(r)}{r}(1-r) + \frac{\delta^2}{4\gamma}\left(b_1 - \frac{f(r)h(r)^2}{r} b_r(r)\right).
$$
Notice $P(1) = 0$. Both verifiers certify $P(r)/(1-r) \le \bar{P}_1$ (`P1_cap`), on every subinterval either $P(r)/(1-r) \le 0$ or $(1-r)(P(r)/(1-r))^2 \le \bar{P}_2$ (`P2_cap`), and $\bar{q}_1^2 \ge 2\bar{P}_2 e$. Since $\mathrm{Var}(u^2) \le 2$, centering $u^2$ after majorizing $P$ by $P_+$ gives $\langle P u^2 \rangle \le \bar{P}_1 e + \bar{q}_1$.

Combining (7), (8), (9), and (10) forces
$$
m(1) \le \bar{P}_1 e + \bar{q}_1 + \bar{L}_1 e + \bar{E}_1 + \overline{\mathrm{drop}} + T_{35}(e_v, e_h; \mu, \rho, \sigma),
$$
where, writing $N_B := \|(1+\Delta)B\|_2^2 = 5 - 5\mu - \rho + \sigma \ge 0$,
$$
T_{35} := \sqrt{\bigl(\bar{L}_{2,v} e_v + \bar{L}_{2,h}(e - e_v)\bigr)(1 + \rho)} + \frac{\delta}{4\gamma}\sqrt{\bar{V}\, N_B} + \frac{1}{2\delta}\sqrt{e_v\bigl(4 + \sqrt{(2+\rho)\bar{\tau}}\bigr)} + \frac{1}{4\delta}\sqrt{e_h \bar{Y}}.
$$
For any five positive rational scales $s_1, s_2, s_3, s_4, s_5 > 0$, applying $\sqrt{ab} \le \frac{a}{2s} + \frac{s b}{2}$ five times (and $e_h \le e - e_v$) gives
$$
T_{35} \le C_0 + \kappa_v e_v + \lambda_\rho \rho + \lambda_B N_B,
$$
where
$$
\lambda_\rho = \frac{s_1}{2} + \frac{s_3 s_4}{8\delta}, \qquad \lambda_B = \frac{\delta s_2}{8\gamma}, \qquad \kappa_v = \frac{\bar{L}_{2,v} - \bar{L}_{2,h}}{2 s_1} + \frac{1}{4\delta s_4} - \frac{1}{8\delta s_5},
$$
$$
C_0 = \frac{\bar{L}_{2,h} e}{2 s_1} + \frac{s_1}{2} + \frac{\delta \bar{V}}{8\gamma s_2} + \frac{s_4}{4\delta}\left(4 + \frac{\bar{\tau}}{2 s_3} + s_3\right) + \frac{e}{8\delta s_5} + \frac{s_5 \bar{Y}}{8\delta}.
$$
Both verifiers certify $\kappa_v \ge 0$ (so $\kappa_v e_v \le \kappa_v e$) and $\lambda_\rho \le 2\lambda_B$ (so since $\rho \ge 0$, $\lambda_\rho \rho + \lambda_B N_B = 5\lambda_B + \lambda_B\bigl((\lambda_\rho/\lambda_B - 1)\rho + \sigma - 5\mu\bigr) \le 5\lambda_B + \lambda_B(\rho + \sigma - 5\mu) \le (5 + M_*)\lambda_B$ by Lemma 1). Therefore
$$
T_{35} \le \overline{T}_{35} := C_0 + \kappa_v e + (5 + M_*)\lambda_B.
$$

Evaluating all certified rational bounds in `certificates/cert_c114a_record.json` gives:
- $m(1) \approx 0.40339933$ (exact $> 0.40339932$),
- $\bar{P}_1 e + \bar{q}_1 = 0.01175650$, $\bar{L}_1 e = 0.01329600$, $\bar{E}_1 + \overline{\mathrm{drop}} = 0.00338000$, $\overline{T}_{35} \approx 0.37395405$ (exact $< 0.37395405$),
- Total RHS $\approx 0.40238655 < m(1)$, with strict positive contradiction margin $m(1) - \mathrm{RHS} > 1.012 \times 10^{-3}$.

This contradiction proves $\varepsilon > 1/200$, i.e. $\nu(u) < \frac{199}{200}\frac{\pi q}{j^2}$ for every nonzero real Dirichlet eigenfunction on $Q$ at eigenvalue $\pi^2 q$. Since every eigenvalue index $k$ in the energy-$q$ eigenspace satisfies $k = \frac{\pi q}{4} + O(\sqrt{q} + 1)$ by Gauss circle lattice counting, we conclude
$$
\mathrm{Pl}(Q) \le \frac{199}{200}\frac{4}{j^2} < \frac{199}{200}\frac{4}{j_-^2} < \frac{34410099}{50000000} = 0.68820198. \qquad \square
$$

---

## References

- `[Ple1956]` Å. Pleijel, *Remarks on Courant's nodal line theorem*, Comm. Pure Appl. Math. **9** (1956), 543–550.
- `[Bou2015]` J. Bourgain, *On Pleijel's nodal domain theorem*, Int. Math. Res. Not. IMRN **2015**, no. 6, 1601–1612.
- `[Sch2026-114a]` A. A. Schoen, *Angular fourth moments and the Pleijel constant of the square*, 31 December 2026, commit `f0a35489d04214ff665ed5fd83deb62a90afa6ad` (`114a/level-curves/Angular.md`).
