# An Improved Upper Bound $C_{117} \le 179/125 = 1.432$ for the Reverse Sidorenko Constant via a Unified Monotone Territory Rule and Exact Fubini Multilinear Certification

## 1. Main Result

Let $P$ be a finite poset of dimension at most two on $k \ge 1$ elements and let $\overline{P}$ be a conjugate of $P$ (so every pair of distinct elements is comparable in exactly one of $P$ and $\overline{P}$). Denote by $e(P)$ the number of linear extensions of $P$, and define
$$
F(P) := \frac{e(P)\,e(\overline{P})}{k!}, \qquad
C_{117} := \sup_{P} F(P)^{1/k} = \lim_{k\to\infty} \left(\max_{|P|=k} F(P)\right)^{1/k},
$$
where the supremum and maximum run over all posets $P$ of dimension at most two.

**Theorem 1.** *For every poset $P$ of dimension at most two on $k \ge 1$ elements and every conjugate $\overline{P}$ of $P$,*
$$
e(P)\,e(\overline{P}) \;\le\; \left(\frac{179}{125}\right)^{k-1} k!.
$$
*Consequently,*
$$
C_{117} \;\le\; \frac{179}{125} = 1.432,
$$
*strictly improving the previous best upper bound $73/50 = 1.46^*$ of [Gup2027-117a] by $-7/250 = -0.028$ (and strictly below the $\approx 1.4449$ floating-point limit of the territory rule in [Gup2027-117a]).*

---

## 2. Reduction to the Three-Row Territory Inequality $T_c(c)$

We follow the maximal-element deletion, order-polytope, and continuous-system framework introduced in [Gup2027-117a, §§2–5]:

1. **One-element deletion ([Gup2027-117a, Lemmas 2–3]).** For $k \ge 2$, let $W$ be the set of maximal elements of $P$, and set $p_x = e(P-x)/e(P)$, $q_x = e(\overline{P}-x)/e(\overline{P})$. Then $\sum_{x \in W} p_x = 1$ and $F(P - x) = F(P) \cdot k p_x q_x$. Hence if every $P$ with $k \ge 2$ has some $x \in W$ with $k p_x q_x \ge 1/c$, induction on $k$ yields $F(P) \le c^{k-1}$.
2. **Continuous systems ([Gup2027-117a, Lemma 4 & Corollary 5]).** Because $W$ is an antichain in $P$, it is a chain $x_1 < \dots < x_m$ in $\overline{P}$. Conditioning on the order-polytope coordinates of $\overline{P} \setminus W$ reduces the existence of $x \in W$ with $k p_x q_x \ge 1/c$ to the continuous-system inequality $D_c(c)$: for every proper continuous system $a_1 \le \dots \le a_m$, $b_1 \le \dots \le b_m$ with $a_i \le b_i$ and configuration volume $Z = \mathrm{vol}\{t : a_i \le t_i \le b_i,\; t_1 \le \dots \le t_m\} > 0$ (and $Z_i$ the volume without row $i$),
   $$
   \sum_{i=1}^{m} \frac{Z}{Z_i} \;\le\; c\,(b_m - a_1).
   $$
3. **Territory dividers ([Gup2027-117a, Lemma 6]).** Given any measurable function $M(x, y; w_l, w_r)$ satisfying the interval enclosure
   $$
   x \;\le\; M(x, y; w_l, w_r) \;\le\; y \qquad \text{whenever } x \le y,\; w_l \le y,\; w_r \ge x, \tag{M1}
   $$
   set $M_0 = a_1$, $M_m = b_m$, $M_i = M(t_i, t_{i+1}; a_{i+1}, b_i)$ for $1 \le i \le m-1$, and $\mu_i = M_i - M_{i-1}$. For every valid configuration $a_i \le t_i \le b_i$ with $t_1 \le \dots \le t_m$, we have $a_{i+1} \le t_{i+1}$ and $b_i \ge t_i$, so (M1) implies $M_{i-1} \le t_i \le M_i$, hence $\mu_i \ge 0$ and $\sum_{i=1}^m \mu_i = b_m - a_1$. By the same monotone-density mixture and Cauchy–Schwarz argument as [Gup2027-117a, Lemma 6], $D_c(c)$ follows from the three-row inequality $T_c(c)$: for all reals $a_2 \le b_2$, $b_1 \le b_2$, $a_3 \ge a_2$, $\tau \le b_1$, $t' \ge a_3$, with independent $s \sim \mathrm{Unif}[\tau, b_1]$ and $u \sim \mathrm{Unif}[a_3, t']$,
   $$
   \big(\mathbb{E}[l(s, u);\, s \le u]\big)^2 \;\le\; c \cdot \mathbb{P}(s \le u) \cdot \mathbb{E}[r(s, u);\, s \le u], \tag{$T_c(c)$}
   $$
   where $\mathrm{lo} = \max(a_2, s)$, $\mathrm{hi} = \min(b_2, u)$, $l(s, u) = \mathrm{hi} - \mathrm{lo}$, and
   $$
   r(s, u) = \int_{\mathrm{lo}}^{\mathrm{hi}} \Big[ M(g, u; a_3, b_2) - M(s, g; a_2, b_1) \Big]\,dg.
   $$

---

## 3. The Unified Monotone Territory Rule $M$

For any reals $x \le y$ and $w_l, w_r$, define $c := \max(w_l, x)$, $e := \min(w_r, y)$, and
$$
M(x, y; w_l, w_r) \;:=\; \frac{15}{64}(c + e) \;+\; \frac{17}{64}\left(\max\!\left(c,\; \frac{3x + y}{4}\right) + \min\!\left(e,\; \frac{x + 3y}{4}\right)\right).
$$

Unlike the clamped branch rule of [Gup2027-117a] (which has a separate branch for $c \ge e$ and saturates inside $[c, e]$), our rule $M$ is a single closed-form piecewise-linear expression everywhere, and satisfies all four structural properties needed for normal-form reduction and finite certification:

- **(M1) Enclosure.** Whenever $x \le y$, $w_l \le y$, and $w_r \ge x$, all four quantities $c, e, \frac{3x+y}{4}, \frac{x+3y}{4}$ lie in $[x, y]$, so $\max(c, \frac{3x+y}{4})$ and $\min(e, \frac{x+3y}{4})$ also lie in $[x, y]$. Since $\frac{15}{64} + \frac{15}{64} + \frac{17}{64} + \frac{17}{64} = 1$, $M(x, y; w_l, w_r) \in [x, y]$. Moreover, in $r(s, u)$ for $g \in [\mathrm{lo}, \mathrm{hi}]$:
  - In $M(g, u; a_3, b_2)$, all four inputs $g, u, \max(a_3, g), \min(b_2, u)$ are $\ge g$, so $M(g, u; a_3, b_2) \ge g$.
  - In $M(s, g; a_2, b_1)$, all four inputs $s, g, \max(a_2, s), \min(b_1, g)$ are $\le g$, so $M(s, g; a_2, b_1) \le g$.
  Hence $M(g, u; a_3, b_2) - M(s, g; a_2, b_1) \ge 0$ pointwise, and $\rho(s, u) \ge 0$.
- **(M2) Continuity and coordinatewise monotonicity.** $c = \max(w_l, x)$, $e = \min(w_r, y)$, $\frac{3x+y}{4}$, and $\frac{x+3y}{4}$ are continuous and nondecreasing in each of $(x, y, w_l, w_r)$. Taking $\max$, $\min$, and positive linear combinations preserves continuity and monotonicity in all four arguments.
- **(M3) Affine equivariance and exact reversal symmetry.** For any $\lambda > 0$ and $t \in \mathbb{R}$, $M(\lambda x + t, \lambda y + t; \lambda w_l + t, \lambda w_r + t) = \lambda M(x, y; w_l, w_r) + t$. Under $t \mapsto 1 - t$, $\max(1 - w_r, 1 - y) = 1 - \min(w_r, y)$ and $\min(1 - w_l, 1 - x) = 1 - \max(w_l, x)$, giving
  $$
  M(1 - y, 1 - x;\, 1 - w_r, 1 - w_l) \;=\; 1 - M(x, y;\, w_l, w_r). \tag{M-sym}
  $$
- **(M4) Monotone tail dominance (no saturation required).** In normal form ($a_2 = 0, b_2 = 1, 0 \le b_1, a_3 \le 1$), for every $s \le -1$ and $u \ge 0$, $l_+(s, u) = l_+(-1, u)$ and by (M2) $M(s, g; 0, b_1) \le M(-1, g; 0, b_1)$, whence $\rho(s, u) \ge \rho(-1, u)$. Symmetrically, for every $u \ge 2$ and $s \le 1$, $l_+(s, u) = l_+(s, 2)$ and $\rho(s, u) \ge \rho(s, 2)$.

---

## 4. Normal Form, Four-Piece Cutoff, and Symmetry Reduction

Let $l_+(s, u) = \max(0, \min(b_2, u) - \max(a_2, s)) \cdot \mathbf{1}_{s \le u}$ and $\rho(s, u) = r(s, u) \cdot \mathbf{1}_{s \le u,\; \mathrm{lo} < \mathrm{hi}}$. For a measurable set $E \subset \mathbb{R}^2$, set $N(E) = \iint_E l_+$, $D(E) = \mathrm{area}(E \cap \{s \le u\})$, and $R(E) = \iint_E \rho$, and call $E$ *good* if $N(E)^2 \le c\,D(E)\,R(E)$.

**Lemma 2 (Normal form).** *If $\Omega = [\tau, b_1] \times [a_3, t']$ is good for all parameters in Normal Form*
$$
a_2 = 0,\quad b_2 = 1,\quad 0 \le b_1 \le 1,\quad 0 \le a_3 \le 1,\quad \tau \le 0,\quad t' \ge 1,\quad \tau < b_1,\quad t' > a_3, \tag{NF}
$$
*then $T_c(c)$ holds for all admissible parameters.*

*Proof.* By [Gup2027-117a, Lemma 7], it suffices to prove $\Omega$ is good when $\tau < b_1$ and $t' > a_3$.
- *Step A ($b_1 < a_2$ or $a_3 > b_2$):* If $b_1 < a_2$, shift $(\tau, b_1) \mapsto (\tau + a_2 - b_1, a_2)$. Every $s' = s + (a_2 - b_1)$ satisfies $s < s' \le a_2 \le a_3 \le u$, so $N$ and $D$ are unchanged, while $s' \le a_2 \le g$ and (M2) give $M(s, g; a_2, b_1) \le M(s', g; a_2, a_2)$, so $R$ does not increase. Symmetrically if $a_3 > b_2$.
- *Step B ($\tau > a_2$ or $t' < b_2$):* Because $M$ depends on $w_l$ only through $c = \max(w_l, x)$ and on $w_r$ only through $e = \min(w_r, y)$, replacing $a_2 \mapsto \tau$, $a_3 \mapsto \max(a_3, \tau)$ (when $\tau > a_2$) and $b_2 \mapsto t'$, $b_1 \mapsto \min(b_1, t')$ (when $t' < b_2$) leaves $N, D, R$ unchanged identically as in [Gup2027-117a, Lemma 9].
- *Step C:* Rescale $t \mapsto (t - a_2)/(b_2 - a_2)$ using (M3). $\square$

**Lemma 3 (Monotone four-piece cutoff & symmetry).** *Let $c > 0$. Suppose:*
- *(P3)* $1 \le c \cdot \rho(-1, 2;\, 1, 0)$;
- *(P1)* *for all $(a_3, t') \in [0, 1] \times [1, 2]$ with $t' > a_3$,*
  $$
  \left(\int_{a_3}^{t'} l_+(-1, u)\,du\right)^2 \;\le\; c\,(t' - a_3)\int_{a_3}^{t'} \rho(-1, u;\, 1, a_3)\,du;
  $$
- *(P0)* *for all $(\tau, b_1, a_3, t') \in [-1, 0] \times [0, 1] \times [0, 1] \times [1, 2]$ with $\tau < b_1$, $t' > a_3$, and $b_1 + a_3 \le 1$, the rectangle $[\tau, b_1] \times [a_3, t']$ is good.*

*Then $T_c(c)$ holds.*

*Proof.* By (M2), $\rho(s, u; b_1, a_3)$ is nonincreasing in $s$ and $b_1$, and nondecreasing in $u$ and $a_3$.
1. By (M-sym), the map $(s, u) \mapsto (1 - u, 1 - s)$ maps $(\tau, b_1, a_3, t') \mapsto (1 - t', 1 - a_3, 1 - b_1, 1 - \tau)$ while preserving $N, D, R$. Thus (P0) on $b_1 + a_3 \le 1$ implies (P0) on all of $[-1, 0] \times [0, 1]^2 \times [1, 2]$, and (P1) implies its symmetric horizontal-slice counterpart (P2) at $u = 2, a_3 = 0$.
2. For any $(\tau, b_1, a_3, t')$ in (NF), set $\tau' = \max(\tau, -1)$ and $t'' = \min(t', 2)$, and partition $\Omega = [\tau, b_1] \times [a_3, t']$ along $s = -1$ and $u = 2$ into at most four rectangles:
   - $[\tau', b_1] \times [a_3, t'']$ is good by (P0).
   - On $[\tau, -1] \times [a_3, t'']$, for every fixed $s \le -1$, (M4) and $b_1 \le 1$ give $l_+(s, u) = l_+(-1, u)$ and $\rho(s, u; b_1, a_3) \ge \rho(-1, u; 1, a_3)$, so (P1) and [Gup2027-117a, Lemma 8(b)] show the strip is good.
   - Symmetrically $[\tau', b_1] \times [2, t']$ is good by (P2) and Lemma 8(b).
   - On $[\tau, -1] \times [2, t']$, every point has $l_+(s, u) = 1$ and $\rho(s, u; b_1, a_3) \ge \rho(-1, 2; 1, 0)$, so (P3) and Lemma 8(c) show the corner is good.
3. Combining the four good pieces by Lemma 8(a) proves $\Omega$ is good, and Lemma 2 gives $T_c(c)$. $\square$

---

## 5. Exact Fubini Factorization and the 16-Corner Multilinear Theorem

For fixed domain limits $(\tau, b_{1,\mathrm{d}}, a_{3,\mathrm{d}}, t')$ in (NF) and fixed wall parameters $(b_{1,\mathrm{w}}, a_{3,\mathrm{w}}) \in [0, 1]^2$, consider
$$
R(\tau, b_{1,\mathrm{d}}, a_{3,\mathrm{d}}, t';\, b_{1,\mathrm{w}}, a_{3,\mathrm{w}})
:= \int_{\tau}^{b_{1,\mathrm{d}}} \int_{a_{3,\mathrm{d}}}^{t'} \rho(s, u;\, b_{1,\mathrm{w}}, a_{3,\mathrm{w}})\,du\,ds.
$$
Since $\max(0, s) \le g \le \min(1, u)$ implies $s \le g \le u$, Fubini's theorem exchanges $(s, u)$ and $g$ into an exact 1D integral:
$$
R(\tau, b_{1,\mathrm{d}}, a_{3,\mathrm{d}}, t';\, b_{1,\mathrm{w}}, a_{3,\mathrm{w}})
= \int_{0}^{1} \!\left[
  (\min(b_{1,\mathrm{d}}, g) - \tau) \int_{\max(a_{3,\mathrm{d}}, g)}^{t'} M(g, u; a_{3,\mathrm{w}}, 1)\,du
  - (t' - \max(a_{3,\mathrm{d}}, g)) \int_{\tau}^{\min(b_{1,\mathrm{d}}, g)} M(s, g; 0, b_{1,\mathrm{w}})\,ds
\right] dg.
$$
For fixed $g \in [0, 1]$, both inner integrals are piecewise-quadratic in $g$, so the entire outer integrand $F(g)$ is **piecewise-cubic** on $[0, 1]$ with all possible slope kinks contained in the finite set
$$
\left\{0, 1, b_{1,\mathrm{d}}, a_{3,\mathrm{d}}, b_{1,\mathrm{w}}, a_{3,\mathrm{w}}, \frac{4a_{3,\mathrm{w}} - a_{3,\mathrm{d}}}{3}, \frac{4a_{3,\mathrm{w}} - t'}{3}, 4 - 3t', \frac{4b_{1,\mathrm{w}} - b_{1,\mathrm{d}}}{3}, \frac{4b_{1,\mathrm{w}} - \tau}{3}, -3\tau\right\} \cap [0, 1].
$$
Hence on any dyadic rational box of resolution $2^{-E}$, scaling all lengths by $G = 6 \cdot 2^E$ makes every endpoint, kink, and subinterval midpoint an **exact integer**, and both Simpson's rule (which is algebraically exact for cubics) and direct symbolic polynomial antiderivative integration evaluate $R$ with **zero quadrature error** in pure integer arithmetic.

**Lemma 4 (16-corner multilinear certificate on a 4D box).** *Fix a 4D box $B = [\tau_0, \tau_1] \times [b_{1,\mathrm{lo}}, b_{1,\mathrm{hi}}] \times [a_{3,\mathrm{lo}}, a_{3,\mathrm{hi}}] \times [t'_0, t'_1] \subseteq [-1, 0] \times [0, 1]^2 \times [1, 2]$. Parameterize $(\tau, b_1, a_3, t') \in B$ by $(\alpha, \beta, \gamma, \delta) \in [0, 1]^4$ via*
$$
\tau = \tau_1 - \alpha(\tau_1 - \tau_0),\quad
b_1 = b_{1,\mathrm{lo}} + \gamma(b_{1,\mathrm{hi}} - b_{1,\mathrm{lo}}),\quad
a_3 = a_{3,\mathrm{hi}} - \delta(a_{3,\mathrm{hi}} - a_{3,\mathrm{lo}}),\quad
t' = t'_0 + \beta(t'_1 - t'_0).
$$
*Partition $[\tau, b_1] \times [a_3, t']$ into the $3 \times 3 = 9$ disjoint rectangles formed by $[\tau, \tau_1], [\tau_1, b_{1,\mathrm{lo}}], [b_{1,\mathrm{lo}}, b_1]$ and $[a_3, a_{3,\mathrm{hi}}], [a_{3,\mathrm{hi}}, t'_0], [t'_0, t']$, and fix the worst-case walls $(b_{1,\mathrm{hi}}, a_{3,\mathrm{lo}})$ inside $\rho$. Because $l_+(s, u)$, $\mathbf{1}_{s \le u}$, and $\rho(s, u; b_{1,\mathrm{hi}}, a_{3,\mathrm{lo}})$ are nonnegative, nonincreasing in $s$, and nondecreasing in $u$:*
- *integrals over $[\tau, \tau_1]$ (resp. $[t'_0, t']$) are convex in $\alpha$ (resp. $\beta$), hence upper-bounded by their secant at $1$ and lower-bounded by their tangent at $0$;*
- *integrals over $[b_{1,\mathrm{lo}}, b_1]$ (resp. $[a_3, a_{3,\mathrm{hi}}]$) are concave in $\gamma$ (resp. $\delta$), hence upper-bounded by their tangent at $0$ and lower-bounded by their secant at $1$.*

*This yields multilinear functions $\widehat{N}(\alpha,\beta,\gamma,\delta) \ge N$, $\widecheck{D}(\alpha,\beta,\gamma,\delta) \le D$, and $\widecheck{R}(\alpha,\beta,\gamma,\delta) \le R$ with all nonnegative coefficients. Applying [Gup2027-117a, Lemma 14] inductively across the four coordinates $\alpha, \beta, \gamma, \delta$, if $\widehat{N}^2 \le c\,\widecheck{D}\,\widecheck{R}$ holds at all $16$ corners $\{0, 1\}^4$, then every $(\tau, b_1, a_3, t') \in B$ is good.*

Similarly, a box $B$ also passes if its worst-case horizontal slice $s \in [\tau_0, b_{1,\mathrm{hi}}]$ satisfies $n_{\mathrm{hi}}^2 \le c\,d_{\mathrm{lo}}\,r_{\mathrm{lo}}$ (mode `B`, via Lemma 8(b)), or symmetrically for vertical slices $u \in [a_{3,\mathrm{lo}}, t'_1]$ (mode `C`), or if $b_{1,\mathrm{lo}} + a_{3,\mathrm{lo}} \ge 1$ (mode `S`, covered by exact symmetry from Lemma 3). The exact same 4-corner bilinear reduction certifies each 2D box $[a_{3,\mathrm{lo}}, a_{3,\mathrm{hi}}] \times [t'_0, t'_1]$ for (P1).

---

## 6. Exact Verification Summary

The certificate `c117a_cert.json` (696,332 bytes) encodes the complete dyadic partition trees for (P1) and (P0) as preorder strings (`0..3` for binary coordinate splits, `A/B/C/S` for leaf modes) at target $c = 179/125 = 1.432$:

- **(P3):** Exact evaluation gives $\rho(-1, 2; 1, 0) = 179/256$, and $1 \le \frac{179}{125} \cdot \frac{179}{256} \iff 32000 \le 32041$ (strictly satisfied).
- **(P1) (and by symmetry (P2)):** `182` passing 2D dyadic leaves covering $[0, 1] \times [1, 2]$ with exact total area $1$.
- **(P0):** `344,442` passing 4D dyadic leaves plus `3,408` symmetry-pruned leaves covering $[-1, 0] \times [0, 1]^2 \times [1, 2]$ with exact total 4D volume $1$.

Two algorithmically orthogonal, pure-stdlib, zero-float, zero-`/` (`ast.Div`), zero-`assert` Python 3 verifiers independently certify `c117a_cert.json` under `python -B -O -I -S -W error`:
- **`verify_c117a_v1.py`**: exact scaled-integer piecewise-cubic Simpson quadrature (`9216 * R`).
- **`verify_c117a_v2.py`**: forbids `fractions` and `math`; exact scaled-integer direct symbolic polynomial antiderivative integration (`18432 * R`) plus exact dyadic measure conservation (`vol == 1`).

## References

- [BBS1999] B. Bollobás, G. Brightwell, A. Sidorenko, *Geometrical techniques for estimating numbers of linear extensions*, European J. Combin. 20 (1999), 329–335.
- [CP2025] S. H. Chan, I. Pak, *Linear extensions of finite posets*, EMS Surv. Math. Sci. (2025); arXiv:2311.02743.
- [Gup2027-117a] M. Gupta, *An upper bound below $\pi/2$ for the linear extensions of a two-dimensional poset and its conjugate*, 1 January 2027, commit `7272d690edb7d83a9a0f961e2338bec18e100423`.
- [Sid1991] A. Sidorenko, *Inequalities for the number of linear extensions*, Order 8 (1991), 331–340.
