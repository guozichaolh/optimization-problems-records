# Proof of $C_{1c} \le 821477/2000000 = 0.4107385$

## 1. Main Theorem

**Theorem.** Let $f \in L^1(\mathbb{R})$ be non-negative with $\int_{\mathbb{R}} f(x)\,dx = 1$, and let
$$g_f(t) = \int_{\mathbb{R}} f(x) f(x+t)\,dx.$$
Then
$$\operatorname*{ess\,inf}_{|t| \le 1} g_f(t) < m := \frac{821477}{2000000} = 0.4107385.$$
Consequently, the Barnard–Steinerberger autocorrelation constant satisfies
$$C_{1c} \le \frac{821477}{2000000} = 0.4107385,$$
strictly improving the prior best upper bound $410739/1000000 = 0.410739^*$ of `[Kin2027-1c]` by $1/2000000 = 5.0 \times 10^{-7}$ and `[Guo2027-1c]` ($20537/50000 = 0.410740^*$) by $1.5 \times 10^{-6}$.

## 2. Periodized Setup and Spectral Reduction

Suppose for contradiction that $g_f(t) \ge m$ for almost every $t \in [-1, 1]$. Fix the rational frequency
$$\omega = \frac{4493409458}{10^9} \approx 4.493409458$$
approximating the unique root $\omega^* \in (\pi, 3\pi/2)$ of $\tan \omega = \omega$, and set $L = 2\pi/\omega \in (1.39831, 1.39832)$.

Fold $f$ onto the circle $\mathbb{T}_L = \mathbb{R}/L\mathbb{Z}$ and the doubled circle $\mathbb{T}_{2L} = \mathbb{R}/(2L\mathbb{Z})$, obtaining probability measures $\nu$ on $\mathbb{T}_L$ and $\mu$ on $\mathbb{T}_{2L}$ with difference laws $G_\nu, G_\mu$. On $\mathbb{T}_{2L}$, the base density $m \mathbf{1}_{[-1,1]}$ never overlaps itself (since $2L > 2$), leaving a non-negative excess measure $H$ supported on $1 < |z|_{2L} \le L$ with total mass $1 - 2m$.

For $\varphi(z) = 1 - \cos(\omega z)$, exact integration yields for every integer $j \ge 1$:
$$s_j := |\widehat{\nu}(j)|^2 = \int \cos(j\omega z)\,dG_\nu(z) \le 1 - 2m + 2m\frac{\sin(j\omega)}{j\omega} =: M_j.$$
In particular, with $c = |\widehat{\nu}(1)|$,
$$\int_{\mathbb{T}_{2L}} \varphi(z)\,dH(z) = (1 - c^2) - 2m\left(1 - \frac{\sin\omega}{\omega}\right) \le \delta - c^2,$$
where $\delta = 7060/10^8 > M_1$ is certified strictly in exact rational arithmetic, forcing $c \le C = 842/10^5$ with $\delta < C^2$.

## 3. Analytic & Computational Tightenings Over `[Guo2027-1c]` and `[Kin2027-1c]`

Building on the doubled-circle parabolic-window and signed trigonometric minorant framework of `[Seelman]`, `[Col2026-1c]`, `[Xu2026-1c]`, `[Guo2027-1c]`, and `[Kin2027-1c]`, we combine four exact rational sharpenings:

### 3.1 Lower-Curvature Degree-28 LP Positive-Fourier Cosine Kernel $P$
We construct an exact rational degree-28 cosine polynomial
$$P(z) = \sum_{j=0}^{28} p_j \cos(j\omega z), \qquad p_j \in \frac{\mathbb{Z}_{\ge 0}}{10^7}, \qquad \sum_{j=0}^{28} p_j = 1, \qquad \sum_{j=1}^{28} p_j \frac{(j\omega)^2}{2} \le B = 30.$$
Reducing the curvature budget from $B = 36$ to $B = 30$ lowers the tail local-envelope penalty $\lambda$ by $\sim 18\%$ while keeping $u \le 403312/10^6$ and extending the mid-range kernel window from $0.215$ to $z_{\mathrm{mid}} = 245/1000$ ($p_{\mathrm{mid}} = 125/1000$, $z_{\mathrm{near}} = 11/100$, $p_{\mathrm{near}} = 55/100$). All three polynomial inequalities are certified globally on $x = \tan(\theta/2) \in [0, \infty)$ via exact Bernstein subdivision (V1) and Möbius–Descartes sign variation (V2).

### 3.2 Exact Far-Doubling Dispersion Denominator & Sharpened Annulus Cutoff
On the far-doubling region $|z|_L > L - 1 - 2R_{\mathrm{short}}$, since $0 < d_{\mathrm{far}} := L_{\mathrm{lo}} - 1 - 2R_{\mathrm{short}} \le L_{\mathrm{lo}}/2$, the excess phase weight satisfies $\varphi(z) \ge \varphi_{\mathrm{far,dbl}} := 1 - \cos(\omega d_{\mathrm{far}}) > 1/2$ (in fact $\approx 1.05$ at small radii). Replacing the crude factor $2$ ($= 1/(1/2)$) on $\delta/a$ by the certified rational ceiling $\lceil 1/\varphi_{\mathrm{far,dbl}} \rceil_{10^{-18}}$ strictly tightens both the plain bound and the tail-excess check without altering the proof structure. Likewise, the annulus minorant outer cutoff is tightened from $0.398 - r$ to $3983/10000 - r$ using the certified inequality $L_{\mathrm{lo}} - 3983/10000 > 1$.

### 3.3 Continuous-$\gamma$ Local Envelope & Quarter-Thousandth Monotone Radius Ladder
We deploy a 26-band monotone radius ladder on the quarter-thousandth grid $r = r_{4k}/4000 \in [0.01200, 0.03200]$, with radius-dependent opposite-arc cut $d(r) = 0.302 + r$, continuous-$h$ local envelope, and doubled-circle coverage extended from $g = 0.132$ up to $g = 0.150$ (with tail bands covering $g \in [0.150, 0.271] > U - J(r_{\mathrm{last}})$). Because $r_1 \ge r_2 \ge \dots \ge r_{26}$ implies $g(r_1) \le g(r_2) \le \dots \le g(r_{26}) \le U - J(r_{26}) < 0.271$, every hypothetical extremal measure $\nu$ falls into at least one band, where a strict contradiction margin $> 10^{-6}$ is certified.

### 3.4 Compact High-Degree Signed Trigonometric Minorants
Only 84 exact signed trigonometric minorants (degree 28–36 for `arc`, degree 46–54 for `ann`, integer-scaled at $10^{10}$, total certificate size $\approx 66\,\text{KB}$) are needed, compared to 854 polynomials in `[Kin2027-1c]`.

## 4. Independent Dual Zero-Float Verification

The exact rational certificate `certificates/c1c_record_v2.json` is independently verified by two zero-shared-code pure Python 3 stdlib verifiers under `python -B -O -I -S -W error`:
- **`verify_c1c_v1.py`**: `fractions.Fraction`, Machin $\pi$, degree-48 Maclaurin trig intervals, exact integer Bernstein subdivision, binary $(g, c, \ell)$ branch-and-bound.
- **`verify_c1c_v2.py`**: Strictly bans `fractions` and `math`; raw integer pairs `(num, den)`, Størmer–Gauss 4-term arctan $\pi$, angle-halving ($x/256$) + 8 complex squarings, Möbius–Descartes sign variation, alternate-order box & ternary $\ell$ subdivision.

Both verifiers pass `audit_verifiers_ast.py` (0 violations, 0 shared non-`main` definitions) and reject all 16/16 planted-error negative controls in `tests/test_verify_c1c.py`.
