# Proof of $C_{1c} \le 20537/50000 = 0.410740$

## 1. Main Theorem

**Theorem.** Let $f \in L^1(\mathbb{R})$ be non-negative with $\int_{\mathbb{R}} f(x)\,dx = 1$, and let
$$g_f(t) = \int_{\mathbb{R}} f(x) f(x+t)\,dx.$$
Then
$$\operatorname*{ess\,inf}_{|t| \le 1} g_f(t) < m := \frac{20537}{50000} = 0.410740.$$
Consequently, the Barnard–Steinerberger autocorrelation constant satisfies
$$C_{1c} \le \frac{20537}{50000} = 0.410740,$$
strictly improving the prior best upper bound $205371/500000 = 0.410742^*$ of `[Xu2026-1c]` by $1/500000 = 2.0 \times 10^{-6}$.

---

## 2. Periodized Setup and Spectral Reduction

Suppose for contradiction that $g_f(t) \ge m$ for almost every $t \in [-1, 1]$. Fix the rational frequency
$$\omega = \frac{4493409458}{10^9} \approx 4.493409458$$
approximating the unique root $\omega^* \in (\pi, 3\pi/2)$ of $\tan \omega = \omega$, and set $L = 2\pi/\omega \in (1.39831, 1.39832)$.

Fold $f$ onto the circle $\mathbb{T}_L = \mathbb{R}/L\mathbb{Z}$ and the doubled circle $\mathbb{T}_{2L} = \mathbb{R}/(2L\mathbb{Z})$, obtaining probability measures $\nu$ on $\mathbb{T}_L$ and $\mu$ on $\mathbb{T}_{2L}$ with difference laws $G_\nu, G_\mu$. On $\mathbb{T}_{2L}$, the base density $m \mathbf{1}_{[-1,1]}$ never overlaps itself (since $2L > 2$), leaving a non-negative excess measure $H$ supported on $1 < |z|_{2L} \le L$ with total mass $1 - 2m$.

For $\varphi(z) = 1 - \cos(\omega z)$, exact integration yields for every integer $j \ge 1$:
$$s_j := |\widehat{\nu}(j)|^2 = \int \cos(j\omega z)\,dG_\nu(z) \le 1 - 2m + 2m\frac{\sin(j\omega)}{j\omega} =: M_j.$$
In particular, with $c = |\widehat{\nu}(1)|$,
$$\int_{\mathbb{T}_{2L}} \varphi(z)\,dH(z) = \int \varphi\,dG_\nu - 2m\left(1 - \frac{\sin\omega}{\omega}\right) = (1 - c^2) - 2m\left(1 - \frac{\sin\omega}{\omega}\right) \le \delta - c^2,$$
where $\delta > M_1$ is certified strictly in exact rational arithmetic, forcing $c \le C$ with $\delta < C^2$.

---

## 3. Five Analytic Tightenings Over `[Xu2026-1c]`

Building on the doubled-circle parabolic-window and signed trigonometric minorant framework of `[Seelman]`, `[Col2026-1c]`, and `[Xu2026-1c]`, we introduce five exact rational sharpenings:

### 3.1 LP-Optimized Degree-24 Positive-Fourier Cosine Kernel $P$
Instead of the degree-5 squared Fejér kernel ($B = 36$, $u = 0.40324$, $P(0.11) \ge 0.60$, $P(0.195) \ge 0.205$), we construct an exact rational degree-24 cosine polynomial
$$P(z) = \sum_{j=0}^{24} p_j \cos(j\omega z), \qquad p_j \in \frac{\mathbb{Z}_{\ge 0}}{10^7}, \qquad \sum_{j=0}^{24} p_j = 1, \qquad \sum_{j=1}^{24} p_j \frac{(j\omega)^2}{2} \le B = 36.$$
Exact polynomial positivity on $x = \tan(\theta/2) \in [0, \infty)$ certifies:
1. $P(\theta) \ge 0$ for all $\theta \in [0, \pi]$ (hence $0 \le P(z) \le 1$ and $P(z) \ge 1 - B|z|_L^2$ everywhere);
2. $P(z) \ge p_{\mathrm{near}} = 65/100$ on $[0, 11/100]$ and $P(z) \ge p_{\mathrm{mid}} = 205/1000$ on $[0, 215/1000]$ (extending the mid-range window from $0.195$ to $0.215$);
3. $u_{\mathrm{calc}} = p_0 + \sum_{j=2}^{24} p_j \sqrt{M_j} \le u = 403078/10^6$ (slashing $u$ by $1.62 \times 10^{-4}$ at the same curvature budget $B = 36$), so $\int P(z-y)\,d\nu(z) \le \mathcal{L} := u + p_1 c < U = 4063/10^4$.

### 3.2 Continuous-$\gamma$ Local Envelope Lemma with $\theta$-Strengthened Bounds
For any radius $r \in [0.0125, 0.030]$, let $\tau_r(z) = (1 - |z|_L^2/r^2)_+$, $A(z) = \int \tau_r(z-y)\,d\nu(y)$, $a = \max A = A(0)$, and $g = \mathcal{L} - a \ge 0$. Set $\theta = \mathcal{L} - (1-\lambda)g = a + \lambda g$ with $\lambda \in (0, 1]$ and $\beta = B/\lambda \le 1/(4r^2)$.

For any $h \in [r, s]$:
- **Near range ($|z|_L \le h$):** If $2(1 - \beta h^2)(1 - B(r + h/2)^2) \ge 1$, then $\tau_r(y) + \tau_r(y-z) \le 2(1 - \beta z^2)P(y - z/2)$, whence $A(z) \le \theta P(z)$.
- **Intermediate range ($h < |z|_L \le 2r$, when $h < 2r$):** Putting $c_{\mathrm{mid}} = 2 - h^2/(2r^2) \in (0, 2)$, when both tents are positive their sum is $2 - 2u^2/r^2 - z^2/(2r^2) \le c_{\mathrm{mid}} - 2u^2/r^2 \le c_{\mathrm{mid}}(1 - Bu^2) \le c_{\mathrm{mid}} P(u)$ (since $c_{\mathrm{mid}} B < 2/r^2$). If $c_{\mathrm{mid}}(1 - 4Br^2) \ge 1$ and $(c_{\mathrm{mid}}/2)U \le (a_0 + \lambda g_{\mathrm{lo}})(1 - 4Br^2)$, then $A(z) \le (a + \lambda g)(1 - Bz^2) \le \theta P(z)$.
- **Disjoint range ($\max(h, 2r) < |z|_L \le s$, when $h < s$):** Since $\tau_r(y) + \tau_r(y-z) \le 1$ is supported on $|y - z/2| \le r + s/2$, we have $a + A(z) \le U / (1 - B(r + s/2)^2)$. Requiring $U / (1 - B(r+s/2)^2) \le a_0(2 - Bs^2) + \lambda g_{\mathrm{lo}}(1 - Bs^2)$ gives $A(z) \le \theta(1 - Bs^2) \le \theta P(z)$.

This continuous-$h$ and $\theta$-strengthened formulation eliminates the abrupt jump from $\lambda = 4Br^2$ to $\lambda = 0.062$ on $g \in [0.082, 0.155]$.

### 3.3 Radius-Dependent Opposite-Arc Cut $d(r)$
For each doubled-circle radius $r = r_{2k}/2000$, we set $d(r) = (604 + r_{2k})/2000 = 0.302 + r$ and $z_{\mathrm{cut}}(r) = d(r) + r$. Every row verifies in exact rational arithmetic:
1. $L/2 + r - d(r) < L - 1$ (so all opposite-lift rectangle pairs in $S_\pm \times (L + T_\pm)$ have $2L$-distance $> 1$ and contribute purely to $H$);
2. $d(r) > 3r$ (so unwrapped phase differences stay strictly below $L/2$);
3. $z_{\mathrm{cut}}(r) + R_{\mathrm{short}} < L - 1$ (so the short-circle transferred window for $|z|_L \le z_{\mathrm{cut}}(r)$ meets base density at most $m$).

Shrinking $d(r)$ from fixed $0.332$ down to $0.3145$–$0.320$ at smaller radii strictly increases $\cos(\omega d(r))$, strengthening both the first-harmonic bound $S_{\mathrm{big}}$ and the signed arc minorants.

### 3.4 Exact Transfer & Central-Arc Dispersion Factors
1. **Exact excess transfer factor:** In the variance transfer inequality $q_*(r/R)^2 \int \tau_r^d(z-y)\,d\eta(y) \le k E (R/r) + d_0$ with $q_* = Q + t$ and $\rho = Q/q_* \in (0, 1]$, the base-density prefactor is $\frac{1}{Q}\rho(2-\rho)^{3/2} \le \frac{1}{Q}\min(1.05163, 1 + V/(2Q))$ (since $\max_{\rho\in[0,1]}\rho(2-\rho)^{3/2} = \frac{4}{5}(6/5)^{3/2} < 1.05163$), while the excess-mass prefactor is $\frac{1}{Q}\rho(2-\rho) = \frac{1}{Q}(1 - (1-\rho)^2) \le \frac{1}{Q}$ (strictly avoiding the $1.052$ factor on all $\delta/\varphi$ terms).
2. **Exact central-arc dispersion:** Since $q_0 = Q + t$ and $0 \le t \le V$, monotonicity of $t \mapsto t/(Q+t)$ gives $s_C \le \kappa t/q_0 \le \kappa V/(Q + V)$ (instead of $\kappa V/Q$).
3. **Exact $\mathcal{L} = u + p_1 c$ retention:** Both the $(1-\lambda)(u + p_1 c)g$ term in $\mathcal{B}$ and the $(1 - u - p_1 c)$ factor multiplying $D_0, D_1$ are retained exactly rather than relaxed to $u$, and the phase-dispersion curvature $\alpha(r) = 0.99 \cos(\omega r)\omega^2/(6(2m)^2)$ uses the exact row-level $\cos(\omega r)$.

### 3.5 Half-Thousandth Monotone Radius Ladder
We cover $g \in [0, 0.265]$ (strictly exceeding $U - J(r_{\mathrm{last}}) \approx 0.2634$) across 16 contiguous bands with non-increasing radii $r \in \{30, 27, 24, 22, 20, 19, 18, 17, 16, 15, 14, 13, 12.5\}$ in thousandths. Since $r_1 \ge r_2 \ge \dots \ge r_{16}$ implies $g(r_1) \le g(r_2) \le \dots \le g(r_{16}) \le U - J(r_{16}) < 0.265$, every hypothetical extremal measure $\nu$ must fall into at least one band, where a strict contradiction margin $> 10^{-6}$ is certified.

---

## 4. Independent Dual Zero-Float Verification

The exact rational certificate `certificates/c1c_record.json` is independently checked by two zero-shared-code pure Python 3 stdlib verifiers executed under `python -B -O -I -S`:
- **`verify_c1c_v1.py`**: `fractions.Fraction` exact arithmetic, Machin $\pi$, degree-48 Maclaurin trig intervals, exact integer Bernstein subdivision, and binary $(g, c, \ell)$ branch-and-bound.
- **`verify_c1c_v2.py`**: Strictly bans `fractions` and `math`; raw integer-pair `(num, den)` arithmetic, Størmer–Gauss 4-term arctan $\pi$, angle-halving ($x/256$) with 8 complex squarings for trig intervals, Möbius–Descartes monomial sign-variation positivity, and alternate-order box / ternary $\ell$ subdivision.

Both verifiers pass `audit_verifiers_ast.py` (0 violations, 0 shared non-`main` definitions) and reject all 12/12 planted-error negative controls in `tests/test_verify_c1c.py`.
