# Proof Specification: Upper Bound on the Real Grothendieck Constant $C_{10a} = K_G^{\mathbb{R}}$

## 1. Main Theorem

**Theorem.** The real Grothendieck constant $K_G^{\mathbb{R}}$ satisfies the certified exact rational upper bound

$$C_{10a} \;=\; K_G^{\mathbb{R}} \;\le\; \frac{1}{W_{\mathrm{lo}}} \;=\; 1.779596106813121\ldots \;<\; \frac{177959611}{100000000} \;=\; 1.77959611.$$

This improves upon the previous best upper bound `[Tir2026-10a-v3]` ($35591953/20000000 = 1.77959765^*$, exact $1/W_{\mathrm{lo}} = 1.779597642384569$) by **$-1.54 \times 10^{-6}$** ($-1.5356 \times 10^{-6}$ at $1/W_{\mathrm{lo}}$) and upon `[vN2026-10a-UB]` ($1.77959778489^*$) by **$-1.6749 \times 10^{-6}$**.

## 2. Variational Framework & 5-Coordinate Periodic Gaussian Rounding

By Krivine's tensor-power identity for real Hilbert space unit vectors $u_i, v_j \in S^\infty$, any odd analytic correlation function $F(z) = \sum_{m \ge 1, \text{ odd}} c_m z^m$ realized as the expected product $\mathbb{E}[f(X)f(Y)]$ of a $\{-1, 0, +1\}$-valued (or convex mixture of $\{-1, +1\}$-valued) Gaussian rounding scheme satisfies

$$(K_G^{\mathbb{R}})^{-1} \;\ge\; W(F) \;=\; c_1 - \sum_{\substack{m \ge 3 \\ m \text{ odd}}} |c_m|,$$

whenever $W(F) > 0$.

Our certificate `certificates/c10a_record.json` (`schema: c10a-periodic-5d-kronecker-v1`) constructs $F(z)$ as an exact rational convex combination (over denominator $10^{14}$):

$$F(z) \;=\; \lambda_{\mathrm{main}} H_{\mathrm{main}}(z) \;+\; \sum_{\nu=1}^{105} \lambda_\nu \cdot \frac{2}{\pi} \arcsin\!\big(Q_\nu(z)\big), \qquad \lambda_{\mathrm{main}} + \sum_{\nu=1}^{105} \lambda_\nu = 1, \quad \lambda_{\mathrm{main}}, \lambda_\nu > 0.$$

1. **Main 5D Periodic Gaussian Rounding Kernel $H_{\mathrm{main}}(z)$** (`weight_main / weight_den = 99957085278931 / 10^14`):
   - Built on the 5-coordinate periodic Gaussian rounding scheme of `[vN2026-10a-UB]` and `[Tir2026-10a-v3]`:
     $f(w, x) = \mathbf{1}_{[-A, A]^4}(x)\,\operatorname{sgn}\sin(\omega (w + S(x) + \Delta(S(x))))$
     with box half-width $A = 73/10$, period $L = 24$ ($\omega = \pi/24$), 40 odd Chebyshev radial coefficients `rho_num` ($S(x) = \sum_{i=1}^4 r(x_i)$), 27 phase harmonics `beta_num` at spacing $2\omega = \pi/12$, and cubic correlation preprocessing $P(z) = p_1 z - (1 - p_1) z^3$ with $p_1 = 90534776 / 10^8$.
   - The head coefficients up to odd degree $N = 361$ and the signed Laurent-filtered tail through $B_* = 721$ ($K_{\mathrm{laur}} = 68, k_{\mathrm{laur}} = 22$, contour radius $R = 57/50$, $\alpha = 9/10$, Fourier cutoffs $K_{\mathrm{cut}} = 190, J_{\mathrm{four}} = 100$) are certified from first principles using 2,952 Bernstein $E_3$ 36-point Gauss–Legendre nodes and exact signed Kronecker integer polynomial arithmetic.

2. **High-Degree Sparse Dantzig–Wolfe Arcsine Correction Mixture ($\nu = 1, \dots, 105$, $\deg Q_\nu \le 227$)**:
   - Whereas `[Tir2026-10a-v3]` restricted its 30 arcsine polynomials to $\deg Q_\nu \le 39$ (leaving substantial uncancelled odd modes at $m = 43, 45, 47, 49, 53, \dots, 227$), we apply multi-round Dantzig–Wolfe sparse column generation over odd polynomials $Q_\nu(z) = \sum_{k \text{ odd}} q_{\nu,k} z^k$ up to degree $227$ with exact Wiener norm $\|Q_\nu\|_A = \sum_k |q_{\nu,k}| \le 1$.
   - **Exact Strip & Cauchy Tail Validity**: For each $\nu$, we certify $|\operatorname{Re} Q_\nu(z)| < 1$ on $|z| \le R_* = 1003/1000$ via exact 120-bit fixed-point 2nd-order Taylor interval bisection on $\theta \in [0, \pi/2]$ (sufficient by odd symmetry $\cos(k(\pi - \theta)) = -\cos(k\theta)$ and the harmonic maximum principle). Whenever $|\operatorname{Re} Q_\nu(z)| < 1$ on $|z| \le R_*$, writing $\arcsin(w) = u + iv$ gives $|u| < \pi/2$ and $|v| \le |\sinh v| \le |w| \le R_*^{\deg Q_\nu}$, hence
     $$\left|\frac{2}{\pi} \arcsin Q_\nu(z)\right| \;\le\; 1 + \frac{2}{\pi} R_*^{\deg Q_\nu} \;<\; 3$$
     unconditionally whenever $R_*^{\max_\nu \deg Q_\nu} < 3$. For $\max_\nu \deg Q_\nu = 227$, $1.003^{227} \approx 1.974 < 3$ is verified directly in exact `Fraction` arithmetic, yielding a rigorous Cauchy tail bound beyond $M_{\mathrm{arc}} = 7301$:
     $$\text{arcsin\_tail} \;\le\; \left(\sum_{\nu=1}^{105} \lambda_\nu\right) \cdot \frac{3\, R_*^{-M_{\mathrm{arc}}}}{R_* - 1} \;\le\; 1.363 \times 10^{-10}.$$

## 3. Exact Certified Error Budget (`verify_c10a.py`)

Running `python3 -B -O -I -S verify_c10a.py --cert certificates/c10a_record.json` (0 floats, 0 `assert`, 0 external libraries; AST self-audit PASS with 0 violations; 16/16 adversarial negative controls rejected) certifies:

| Component | Certified Value (`verify_c10a.py`) |
| :--- | :--- |
| Parameters | $N = 361, B_* = 721, K = 68, k = 22, R = 57/50, K_{\mathrm{cut}} = 190, M_{\mathrm{arc}} = 7301$ |
| Strip verification boxes | `P_main = 36`, `arcsin (105 polys, deg <= 227) = 24,348` |
| Quadrature nodes | `2,952` (Bernstein $E_3$ GL-36, err $\le 10^{-16}$) |
| Kronecker pairs | `kept = 12,419`, `dropped = 4,893` (`drop_mass = 7.12e-10`) |
| $W_{\mathrm{head,hat}}$ ($m \le N$) | `0.561925297689718` |
| $-\lambda_{\mathrm{main}} E_{\mathrm{hat}}$ | `-0.000000015658297` |
| $-\lambda_{\mathrm{main}} \text{Lemma}_{\mathrm{compl}}$ | `-0.000000003730541` |
| $-L_{\mathrm{hat}}$ ($N < m \le M_{\mathrm{arc}}$) | `-0.000000018259392` |
| $-\text{arcsin\_tail}$ ($m > M_{\mathrm{arc}}$) | `-0.000000000136299` |
| $-\lambda_{\mathrm{main}} \text{err}_{C,\mathrm{unw}}$ | `-0.000000001085655` |
| $-\lambda_{\mathrm{main}} \text{err}_{\mathrm{tail},CM}$ | `-0.000000001638122` |
| **Certified $W_{\mathrm{lo}}$** | **`0.561925257181410`** |
| **Exact certified $1 / W_{\mathrm{lo}}$** | **`1.779596106813121`** |
| **Claimed rational upper bound** | **`177959611 / 100000000 = 1.77959611`** |
| **Improvement vs `[Tir2026-10a-v3]` (`1.77959765`)** | **`-1.54e-6`** |
