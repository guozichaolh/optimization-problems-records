# Mathematical Proof Specification for Constant 10b: Complex Grothendieck Constant $K_G^{\mathbb{C}}$

## 1. Theorem Statement and Prior Art

Let $K_G^{\mathbb{C}}$ (Constant $C_{10b}$) denote the complex Grothendieck constant, defined as the smallest constant $K > 0$ such that for every $m, n \ge 1$, every complex matrix $B = (b_{ij}) \in \mathbb{C}^{m \times n}$, and all unit vectors $u_1, \dots, u_m, v_1, \dots, v_n$ in a complex Hilbert space,

$$\left|\sum_{i=1}^m \sum_{j=1}^n b_{ij} \langle u_i, v_j \rangle\right| \;\le\; K \max_{|\varepsilon_i| = |\delta_j| = 1} \left|\sum_{i=1}^m \sum_{j=1}^n b_{ij} \varepsilon_i \delta_j\right|.$$

Recent prior upper bounds on $C_{10b} = K_G^{\mathbb{C}}$:
- Haagerup (1987, `[H1987]`): $K_G^{\mathbb{C}} \le 1.4049091327\dots$ (complex Gaussian phase rounding).
- `[Du2026-10b-v2]` (Palomar-registered Lean 4.36.0 + Mathlib): $K_G^{\mathbb{C}} \le 7024483/5000000 = 1.4048966$.
- `[Col2026-10b]` (Dec 2026): $K_G^{\mathbb{C}} \le 140489643/100000000 = 1.40489643$.
- `[Tir2026-10b-v4]` (Dec 2026): $K_G^{\mathbb{C}} \le 28097927/20000000 = 1.40489635$.
- `[Col2026-10b-v2]` (Dec 2026): $K_G^{\mathbb{C}} \le 35122407/25000000 = 1.40489628$ (exact certified $1.404896276356535$).

**Theorem 1.1 (Main Result).** *Using an exact rational convex mixture of 86 admissible complex rounding branches (77 sparse `RealRho` polynomial-correlation branches, 2 signed `DMono` monomial branches, and 7 SVD-orthonormalized 24-scale conjugate-symmetrized `SmoothZeroQuad` Laguerre-Gaussian kernels over weight denominator $10^{15}$) at truncation cutoff $R = 640$, two algorithmically orthogonal pure-Python-3-stdlib zero-float verifiers (`verify_c10b.py` and `verify_c10b_v2.py`) independently certify from first principles on `certificates/c10b_record.json` that*

$$(K_G^{\mathbb{C}})^{-1} \;\ge\; M_{\mathrm{lo}} \;=\; 0.711796597913716\dots, \qquad K_G^{\mathbb{C}} \;\le\; \frac{1}{M_{\mathrm{lo}}} \;=\; 1.404895728542410\dots \;<\; \frac{140489573}{100000000} \;=\; 1.40489573,$$

*establishing the first certified sub-$1.404896$ upper bound on $K_G^{\mathbb{C}}$ and strictly improving on `[Col2026-10b-v2]` ($1.40489628^*$) by $-5.50 \times 10^{-7}$ ($-5.478 \times 10^{-7}$ at $1/M_{\mathrm{lo}}$) and on Palomar-registered `[Du2026-10b-v2]` ($1.4048966$) by $-8.70 \times 10^{-7}$.*

## 2. Variational Inequality for Complex Rounding Functions

Let $\langle u, v \rangle$ be Hermitian, linear in the first argument and conjugate-linear in the second. Suppose $H(z) = \sum_{n=0}^\infty q_n |z|^{2n} z$ is a rotationally equivariant rounding function with $\sum_{n=0}^\infty |q_n| < \infty$ realized as $H(\langle u_i, v_j \rangle) = \mathbb{E}[\varepsilon_i \overline{\delta_j}]$ for random variables $|\varepsilon_i| \le 1$ (measurable in $u_i$ and shared randomness) and $|\delta_j| \le 1$ (measurable in $v_j$ and shared randomness) on a common probability space (`[H1987]`). Let $\|B\|_{\infty \to 1} := \max_{|\varepsilon_i| = |\delta_j| = 1} |\sum_{i,j} b_{ij} \varepsilon_i \delta_j|$. For $z_{ij} = \langle u_i, v_j \rangle$:

1. $|\sum_{i,j} b_{ij} H(z_{ij})| = |\mathbb{E}[\sum_{i,j} b_{ij} \varepsilon_i \overline{\delta_j}]| \le \|B\|_{\infty \to 1}$ by multilinearity over the closed unit polydisc.
2. For each $n \ge 1$, $|z_{ij}|^{2n} z_{ij} = \langle u_i^{\otimes(n+1)} \otimes \bar{u}_i^{\otimes n},\, v_j^{\otimes(n+1)} \otimes \bar{v}_j^{\otimes n} \rangle$ is an inner product of unit vectors in the tensor-power Hilbert space, so $|\sum_{i,j} b_{ij} |z_{ij}|^{2n} z_{ij}| \le K_G^{\mathbb{C}} \|B\|_{\infty \to 1}$.

Writing $q_0 \sum_{i,j} b_{ij} z_{ij} = \sum_{i,j} b_{ij} H(z_{ij}) - \sum_{n=1}^\infty q_n \sum_{i,j} b_{ij} |z_{ij}|^{2n} z_{ij}$ and taking the supremum over unit vectors yields $|q_0| K_G^{\mathbb{C}} \le 1 + (\sum_{n=1}^\infty |q_n|) K_G^{\mathbb{C}}$. Whenever $M(H) := \operatorname{Re}(q_0) - \sum_{n=1}^\infty |q_n| > 0$,

$$(K_G^{\mathbb{C}})^{-1} \;\ge\; M(H).$$

For a convex combination $H = \sum_{i=1}^L w_i H_i$ ($w_i > 0$, $\sum_{i=1}^L w_i = 1$, realized by drawing branch $i$ with probability $w_i$ via shared randomness, with real $q_{i,n}$ for every branch below), cancellation occurs inside each mode $n = 1, \dots, R-1$ before taking absolute values:

$$M(H) \;\ge\; \sum_{i=1}^L w_i q_{i, 0} - \sum_{n=1}^{R-1} \left|\sum_{i=1}^L w_i q_{i, n}\right| - \sum_{i=1}^L w_i T_i, \qquad T_i \ge \sum_{n=R}^\infty |q_{i, n}|.$$

## 3. Admissible Branch Families and Rigorous Infinite Tail Bounds

### 3.1 `RealRho` Branch ($P(s) = \sum_{k=0}^D c_k s^k$, real rational $c_k$, $\sum_{k=0}^D |c_k| \le 1$)

- **Realizability:** Setting $\tilde{u} = \bigoplus_{k=0}^D \sqrt{|c_k|}\, u^{\otimes (k+1)} \otimes \bar{u}^{\otimes k}$ and $\tilde{v} = \bigoplus_{k=0}^D \operatorname{sgn}(c_k)\sqrt{|c_k|}\, v^{\otimes (k+1)} \otimes \bar{v}^{\otimes k}$ (padded orthogonally to unit norm if $\sum |c_k| < 1$) yields unit vectors with inner product $\langle \tilde{u}, \tilde{v} \rangle = z P(|z|^2)$ where $z = \langle u, v \rangle$ and $s = |z|^2$. Complex Gaussian phase rounding (`[H1987]`) gives
  $$H_P(z) \;=\; z\,P(s) \sum_{m=0}^\infty \alpha_m \big(s P(s)^2\big)^m \;=\; z \sum_{n=0}^\infty q_n(P) s^n,$$
  with $\alpha_0 = \frac{\pi}{4}$ and $\alpha_m = \alpha_{m-1} \frac{(2m - 1)^2}{4m(m+1)}$.
- **Exact Cauchy Tail Bound:** Write $g(s) = P(s) \cdot \frac{\pi}{4} {}_2F_1(1/2, 1/2; 2; s P(s)^2)$. By Euler's integral representation
  $${}_2F_1(1/2, 1/2; 2; u) \;=\; \frac{2}{\pi} \int_0^1 t^{-1/2}(1 - t)^{1/2}(1 - u t)^{-1/2}\,dt,$$
  every $u \notin [1, \infty)$ satisfies $|1 - ut| \ge \operatorname{dist}(1, [0, u])$ for all $t \in [0, 1]$, so $|\sum_{m=0}^\infty \alpha_m u^m| \le \frac{\pi}{4} / \sqrt{\operatorname{dist}(1, [0, u])}$. For $R_b \in [60, R]$ and $R_{\mathrm{rad}} > 1$, both verifiers certify uniformly on $|s| = R_{\mathrm{rad}}$ ($\theta \in [0, \pi]$ by Schwarz reflection symmetry of real $P$) via adaptive Lipschitz-padded bisection that $\operatorname{dist}(1, [0, s P(s)^2]) \ge d_{\mathrm{seg}} > 0$ and $|P(s)| \le M_P := \sum_k |c_k| R_{\mathrm{rad}}^k$. By the argument principle, $f(s) = s P(s)^2$ avoids $[1, \infty)$ on $\{|s| \le R_{\mathrm{rad}}\}$, so Cauchy's estimate yields
  $$\sum_{n=R_b}^\infty |q_n(P)| \;\le\; \frac{\pi M_P}{4 \sqrt{d_{\mathrm{seg}}}\, R_{\mathrm{rad}}^{R_b - 1}(R_{\mathrm{rad}} - 1)}.$$

### 3.2 Signed `DMono` Branch ($P(s) = \sigma a s^k$, $\sigma \in \{-1, +1\}$, $a \in (0, 1)$, $k \ge 1$)

A single-monomial `RealRho` branch with exact sparse series $q_{k + (2k+1)m} = \sigma \alpha_m a^{2m+1}$ (all other $q_n = 0$). Since $\alpha_m$ is strictly decreasing in $m$, letting $m_0$ be the smallest index with $k + (2k+1)m_0 \ge R$ yields the exact geometric tail bound
$$\sum_{n=R}^\infty |q_n| \;=\; \sum_{m=m_0}^\infty \alpha_m a^{2m+1} \;\le\; \frac{\alpha_{m_0} a^{2m_0 + 1}}{1 - a^2}.$$

### 3.3 Conjugate-Symmetrized Multi-Scale `SmoothZeroQuad` Branch (`SZQ`)

- **Realizability:** For circularly symmetric complex Gaussians $(W_1, W_2)$ with $\mathbb{E}[|W_j|^2] = 1$ and $\mathbb{E}[W_1 \overline{W_2}] = z$, setting $\varepsilon = F(|W_1|) W_1/|W_1|$ and $\delta = G(|W_2|) W_2/|W_2|$ for measurable $F, G : [0, \infty) \to \overline{\mathbb{D}}$ realizes $\mathbb{E}[\varepsilon \overline{\delta}] = z \sum_{n=0}^\infty (n+1) \psi_n(F)\overline{\psi_n(G)} |z|^{2n}$, where (`[H1987]`, Section 3)
  $$\psi_n(F) \;:=\; \frac{1}{n+1} \int_0^\infty F(\sqrt{t})\,\sqrt{t}\,L_n^{(1)}(t)\,e^{-t}\,dt.$$
  Mixing $(F, G)$ and $(\overline{F}, \overline{G})$ with equal weight $1/2$ yields the real-coefficient rounding function $q_n = (n+1) \operatorname{Re}(\psi_n(F)\overline{\psi_n(G)})$.
- **Multi-Scale Basis & Exact Orthogonality at Infinity:** Each `SmoothZeroQuad` branch uses exact positive rational exponents $\Lambda$ and $p \in \{0, 1, 2, 3\}$ with
  $$F(u) = c_{F,0} + \sum_{\lambda \in \Lambda} \sum_{p=0}^3 c_{F,\lambda,p} u^{2p+1} e^{-\lambda u^2}$$
  (and similarly $G(u)$), enforcing exact orthogonality at infinity $\operatorname{Re}(c_{F,0}\overline{c_{G,0}}) = 0$ identically in exact rational arithmetic, which eliminates the slow $O(1/n^2)$ constant-limit tail.
- **Unconditional Disk Proof ($|F(u)| \le 1, |G(u)| \le 1$ on $[0, \infty)$):**
  1. For $t = u^2 \ge T_{\mathrm{cut}} > (\max(p) + 1/2) / \min(\lambda)$, every basis term $t^{p+1/2} e^{-\lambda t}$ is strictly decreasing in $t$; both verifiers certify $|c_{F,0}| + \sum |c_{F,\lambda,p}| T_{\mathrm{cut}}^{p+1/2} e^{-\lambda T_{\mathrm{cut}}} \le 1$ (and identically for $G$).
  2. On the compact interval $u \in [0, U_{\mathrm{cut}}]$ ($U_{\mathrm{cut}} = \lceil \sqrt{T_{\mathrm{cut}}} \rceil$), V1 certifies $|F(u)|, |G(u)| \le 1$ via 2nd-order complex-convexity tangent-chord endpoint bisection $\max(|F(u_0) - h F'(u_0)|, |F(u_0) + h F'(u_0)|) + \frac{h^2}{2}\sup|F''| \le 1$, while V2 independently certifies $|F(u)|^2, |G(u)|^2 \le 1$ via 2nd-order scalar midpoint-Taylor bisection with Mean Value Theorem local derivative tightening.
- **Exact Laguerre-Mehler Series & Infinite Tail:** Writing $r_\lambda = \lambda / (1 + \lambda) \in (0, 1)$, differentiating $\psi_n^{(0)}(\lambda) = (1+\lambda)^{-2} r_\lambda^n$ via $(-d/d\lambda)^p$ yields exact rational polynomials $P_{\lambda, p}(n)$ with $\psi_n(\lambda, p) = P_{\lambda, p}(n) r_\lambda^n$. For $n \ge R$, V1 bounds $\sum_{n=R}^\infty |q_n|$ via the exact Eulerian recurrence for $\sum_{n=R}^\infty n^d r^n$, while V2 independently bounds $\sum_{n=R}^\infty |q_n|$ via the Vandermonde rising-binomial closed form
  $$\sum_{n=R}^\infty n^d r^n \le d!\, r^R \sum_{j=0}^d \binom{R+d-1-j}{d-j}(1-r)^{-(j+1)}, \qquad \sum_{n=R}^\infty (n+1) n^d r^n \le (d+1)!\, r^R \sum_{j=0}^{d+1} \binom{R+d-j}{d+1-j}(1-r)^{-(j+1)}.$$

## 4. Algorithmic Breakthrough: SVD-Orthonormalized Column Generation

A key numerical obstacle in Laguerre-Gaussian `SmoothZeroQuad` column generation is that the basis functions $u^{2p+1} e^{-\lambda u^2}$ span over six orders of magnitude in peak amplitude across $\lambda \in [1/32, 16]$ and exhibit severe near-collinearity (collocation condition number $> 10^{13}$). Direct L-BFGS-B optimization in monomial-exponential coordinates stalls prematurely. Factoring the column-scaled non-constant collocation matrix via thin SVD ($U_s[:, 1:] = Q_U \Sigma V^T$) and optimizing the exact quadratic pricing objective $a^T H c + b^T H d$ in orthonormalized coordinates ($\kappa = 1$) while preserving the exact $c_0$/non-constant split unlocks high-reduced-cost SZQ kernels ($rc \sim 10^{-4}$--$10^{-3}$, infinite tail $\sim 10^{-16}$) that cancel high-frequency residual modes of the `RealRho` mixture and drive $K_G^{\mathbb{C}}$ well below the `1.40489600` threshold.

## 5. Independent Dual Verification Summary

Both verifiers are AST-audited (`audit_verifiers_ast.py`: 0 float/complex literals or calls, 0 `ast.Div` `/`, 0 `assert`, 0 shared non-`main` top-level definitions, `fractions` banned in V2) and executed under hardened `python3 -B -O -I -S`:

| Check | V1 (`verify_c10b.py`, Binary $2^{112}$ + `Fraction`) | V2 (`verify_c10b_v2.py`, Decimal $10^{36}$, zero `fractions`) |
| ----- | ---------------------------------------------------- | ------------------------------------------------------------- |
| $\pi$ enclosure | Machin 2-term | Størmer–Gauss 3-term |
| $\exp(-y)$ | Alternating series | Reciprocal $1/\exp(+y)$ |
| Cauchy circle cover | Midpoint + Lipschitz pad (`5,555` boxes) | Octant-reduced $\sin/\cos$ + Lipschitz (`5,555` boxes) |
| SZQ disk cover | Complex tangent-chord $|H| \le 1$ (`155,659` boxes) | Scalar $|H|^2 \le 1$ MVT-Taylor (`156,591` boxes) |
| SZQ infinite tail | Exact Eulerian recurrence | Vandermonde rising-binomial closed form |
| Certified $Q_0^{\mathrm{lo}}$ | `0.711796658295822` | `0.711796658295822` |
| Finite rem $\sum_{n=1}^{639} |Q_n|$ | `0.000000060191263` | `0.000000060191263` |
| Infinite tail upper bound | `0.000000000190842` | `0.000000000190842` |
| Certified $M_{\mathrm{lo}}$ | `0.711796597913716` | `0.711796597913716` |
| Certified $K_G^{\mathbb{C}} \le 1/M_{\mathrm{lo}}$ | `1.404895728542410` | `1.404895728542410` |
| Claimed exact rational UB | `140489573/100000000` (`1.40489573`) | `140489573/100000000` (`1.40489573`) |

## 6. References

- `[H1987]` U. Haagerup, *A new upper bound for the complex Grothendieck constant*, Israel J. Math. **60** (1987), no. 2, 199-224.
- `[Du2026-10b-v2]` G. Du, *Lean 4.36.0 upper bound ($7024483/5000000 = 1.4048966$) for the complex Grothendieck constant*, December 2026.
- `[Col2026-10b]` T. Coleman, *Exact rational upper-bound certificate $C_{10b} \le 140489643/100000000 = 1.40489643$*, December 2026.
- `[Tir2026-10b-v4]` N. Tiruviluamala, *Upper bound $C_{10b} \le 28097927/20000000 = 1.40489635$ via 44-branch complex Gaussian rounding at $R = 640$*, December 2026.
- `[Col2026-10b-v2]` T. Coleman, *Exact rational upper-bound certificate $C_{10b} \le 35122407/25000000 = 1.40489628$*, December 2026.
