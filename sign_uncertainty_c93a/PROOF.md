# Unconditional Zero-Float Certified Upper Bound for the 1D Positive Sign Uncertainty Constant (Problem 93a)

## Theorem

Let the Fourier transform on $\mathbb{R}$ be normalized by $\widehat{f}(\xi) = \int_{\mathbb{R}} f(x) e^{-2\pi i x \xi}\,dx$.
For a real-valued even continuous integrable function $f \in L^1(\mathbb{R})$ with $\widehat{f} \in L^1(\mathbb{R})$, let $A(f) = \inf\{r > 0 : f(x) \ge 0 \text{ for all } |x| \ge r\}$.
Then the positive sign uncertainty constant $C_{93} = A_+(1)^2 = \inf \{ A(f) A(\widehat{f}) : f \ne 0,\, f(0) \le 0,\, \widehat{f}(0) \le 0 \}$ satisfies the unconditional strict upper bound

$$
C_{93} \le r^2 = \frac{\lambda}{2\pi} = \frac{1{,}905{,}187}{2{,}000{,}000\,\pi} < \frac{303{,}219{,}928{,}565}{10^{12}} = 0.303219928565 < 0.303220.
$$

This strictly improves the prior best recorded upper bound of `[Sch2026-93a]` ($< 0.303220276505573^*$) by $-3.479 \times 10^{-7}$ and `[Yam2026-93a]` ($< 0.303220406029248^*$) by $-4.775 \times 10^{-7}$, breaking the $0.303220$ barrier unconditionally without importing any external theorem or Lean artifact.

## Construction

Fix $L = 20$, $\lambda = 1905187/1000000$, and $r = \sqrt{\lambda / (2\pi)}$.
Partition $[0, 20]$ into $M = 80$ subintervals with repeating knot widths $(1/8, 3/8, 3/8, 1/8)$ across each unit interval $[m, m+1]$ ($m = 0, \dots, 19$).
Define $G_+ : [0, \infty) \to \mathbb{R}$ to be zero on $[20, \infty)$ and, on each piece $[x_k, x_{k+1}]$ ($0 \le k < 80$) with local coordinate $t = (v - x_k)/(x_{k+1} - x_k) \in [0, 1]$, the degree-7 Bernstein polynomial

$$
G_+(v) = \sum_{j=0}^{7} c_{7k+j} \binom{7}{j} t^j (1-t)^{7-j}, \qquad c_i = \frac{C_i}{2^{64}}, \quad C_{560} = 0,
$$

where $C_0, \dots, C_{559} \in \mathbb{Z}$ are the exact 64-bit dyadic integer control points stored in `c93a_certificate.json`.
Adjacent pieces share their boundary control point $c_{7k}$, so $G_+$ is continuous on $[0, \infty)$ with $G_+(20) = 0$.
In addition, at every non-integer interior knot $x_m$ ($m \not\equiv 0 \pmod 4$), the exact integer control points satisfy exact $C^1$ and $C^2$ continuity:
$$
\Delta G_+'(x_m) = 0, \qquad \Delta G_+''(x_m) = 0 \qquad (1 \le m < 80,\; 4 \nmid m).
$$

Extend $G_+$ evenly by $G(v) = G_+(|v|)$, set $g(x) = G(x/r)$, and define $f(x) = g(x) + \widehat{g}(x)$.

## Proof of Admissibility and Fourier Transform

1. **Integrability and self-Fourier property.** Since $g$ is continuous and compactly supported on $[-20r, 20r]$, $g \in L^1(\mathbb{R})$. Its Fourier transform is $\widehat{g}(\xi) = r H(2\pi r \xi)$, where
   $$
   H(w) = 2 \int_0^{20} G_+(v)\cos(w v)\,dv.
   $$
   Applying 8-fold integration by parts on each degree-7 polynomial piece and using continuity of $G_+$ at all interior knots together with $G_+(20) = 0$ and $\sin(0) = 0$ gives the exact closed-form identity for all $w > 0$:
   $$
   H(w) = \sum_{r=1}^{7} \frac{T_{r+1}(w)}{w^{r+1}}, \qquad
   T_{r+1}(w) = 2 s_r \sum_{m=0}^{80} J_r(m)\,\mathrm{trig}_r(w x_m),
   $$
   where $J_r(m) = G_+^{(r)}(x_m^-) - G_+^{(r)}(x_m^+)$ (with $G_+^{(r)}(0^-) = G_+^{(r)}(20^+) = 0$), $\mathrm{trig}_r = \cos$ with $s_r = (-1)^{(r-1)/2}$ for odd $r$, and $\mathrm{trig}_r = \sin$ with $s_r = (-1)^{r/2}$ for even $r$.
   In particular, $H(w) = O(w^{-2})$ as $w \to \infty$, so $\widehat{g} \in L^1(\mathbb{R})$. By Fourier inversion, $f = g + \widehat{g}$ is real, even, continuous, integrable, and self-Fourier ($\widehat{f} = f$).

2. **Reduction to five finite integer checks.** For $|x| \ge r$, write $u = |x|/r \ge 1$. Since $2\pi r^2 = \lambda$,
   $$
   f(x) = G_+(u) + r H(\lambda u).
   $$
   For $u \ge 20$, $G_+(u) = 0$, so $f(x) = r H(\lambda u)$ with $w = \lambda u \ge 20\lambda$. Thus $A(f) = A(\widehat{f}) \le r$ (and $f(0) = \widehat{f}(0) < 0$, so $f \not\equiv 0$) follows unconditionally from:
   - **Stage 1**: Exact integer $J_1(m) = J_2(m) = 0$ for all $m \not\equiv 0 \pmod 4$, and exact $\pi$ enclosure proving $\lambda/(2\pi) < 303219928565/10^{12}$.
   - **Stage 2**: $f(0) = G_+(0) + r H(0) < 0$, using $H(0) = \frac{1}{32}\sum_{k=0}^{79} g_k \sum_{j=0}^7 c_{7k+j}$.
   - **Stage 3**: $F(u) = G_+(u) + r H(\lambda u) > 0$ for all $u \in [1, 20]$, certified via outward-rounded quadratic Taylor enclosures with rigorous piece-wise second-derivative bound $|F''(u)| \le M_{G'',k} + r\lambda^2 M_{H''}$.
   - **Stage 4**: $W(w) = w^2 H(w) > 0$ for all $w \in [20\lambda, W_{\mathrm{tail}}]$ ($W_{\mathrm{tail}} = 2000$), certified via outward-rounded quadratic Taylor enclosures.
   - **Stage 5 (Infinite tail $w \ge W_{\mathrm{tail}}$)**: Since $J_1, J_2$ are supported on integer knots $x_m \in \mathbb{Z}$ and $J_3$ on $x_m \in \frac{1}{8}\mathbb{Z}$, $T_2, T_3$ are $2\pi$-periodic and $T_4$ is $16\pi$-periodic. For every $w \ge W_{\mathrm{tail}}$, writing $\theta = w \bmod 16\pi \in [0, 16\pi]$,
     $$
     w^2 H(w) \ge T_2(\theta) - \frac{|T_3(\theta)|}{W_{\mathrm{tail}}} - \frac{|T_4(\theta)|}{W_{\mathrm{tail}}^2} - \sum_{r=4}^{7} \frac{2\|J_r\|_1}{W_{\mathrm{tail}}^{r-1}}.
     $$
     Certifying $T_2(\theta) \pm T_3(\theta)/W_{\mathrm{tail}} \pm T_4(\theta)/W_{\mathrm{tail}}^2 > \sum_{r=4}^7 2\|J_r\|_1 / W_{\mathrm{tail}}^{r-1}$ across all four sign combinations on $\theta \in [0, 16\pi]$ proves $H(w) > 0$ for all $w \ge W_{\mathrm{tail}}$.

## Dual Orthogonal Zero-Float Verification

The certificate `c93a_certificate.json` is verified independently by two zero-shared-code, zero-float, zero-`ast.Div`, zero-`assert` pure Python 3 standard-library verifiers executed under `python3 -B -O -I -S -W error`:
- `verify_c93a_v1.py`: binary fixed-point $Q = 2^{128}$, Machin $\pi$, direct binomial Bernstein evaluation, per-knot quadrant trig reduction, adaptive dyadic bisection.
- `verify_c93a_v2.py` (`fractions`, `math`, `decimal`, `ast`, `re` banned): decimal fixed-point $D = 10^{40}$, Stormer-Gauss $\pi$, pure-integer Newton `isqrt` and Pascal table, de Casteljau Bernstein evaluation, octant trig + Chebyshev rotation stepping, adaptive 3-way trisection.

## AI Assistance Disclosure

Gemini (Google) assisted with the $L = 20$ Fejer-tail cutting-plane LP formulation, exact integer $C^1/C^2$ quantization, dual zero-float verifier implementation, and documentation under the author's direction.
