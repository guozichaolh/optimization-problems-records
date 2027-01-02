# Proof that the Černý Cubic Constant Satisfies $C_{106} < 219/2000 = 0.1095$

## Theorem

Let $R_n$ denote the maximum length of a shortest synchronizing (reset) word over all synchronizing complete deterministic finite automata with $n$ states (over arbitrary finite alphabets). Then
$$
C_{106} = \limsup_{n \to \infty} \frac{R_n}{n^3} < \frac{219}{2000} = 0.1095.
$$

This strictly improves the previous best bound $C_{106} < 439/4000 = 0.10975$ of [Sch2026-106a] by $-1/4000 = -0.00025$.

## 1. Framework, Notation, and Preliminary Reductions

We work directly in the limiting strongly connected extremal sequence framework of Wang–Dong [WD2026-106a] (`arXiv:2612.32328v2`) and Schoen [Sch2026-106a] (`106a/rank-bands`, commit `f0a35489d04214ff665ed5fd83deb62a90afa6ad`). Suppose for contradiction that
$$
\beta = C_{106} \ge \frac{219}{2000}, \qquad \delta = \frac{1}{9} - \frac{219}{2000} = \frac{29}{18000}.
$$
Let $m = 1 - c \in (0, 1]$ be the stable image density achieved at subquadratic cost, $\alpha$ the minimum limiting rank density achieved at subcubic cost, $a = \alpha / m$, $r = (3a - 1)_+$, $k = c^2 / 2$, $L = \kappa_3$, and
$$
D(s) = \frac{1}{2} - s - c(s - c/2)_+, \qquad A(c) = \frac{c(8 - 16c + 25c^2)}{72}, \qquad E = \frac{m r L}{3}.
$$
We also write
$$
b(c) = \frac{1 - c^2}{3}, \qquad h(c) = \frac{1 + 11c^2}{6}, \qquad p_*(c) = \frac{1 - c^2}{12},
$$
and for any reserve $Q \ge 0$,
$$
J(c, Q) = \frac{3(A(c) - \delta + Q)}{1 - c}.
$$

### Proposition 1 (Preliminary Reductions)
Under $\beta \ge 219/2000$, every extremal sequence satisfies:
1. **Intermediate regular time exists**: the no-intermediate-degree bound gives $\beta \le 2/27 < 219/2000$.
2. **$\alpha \le m/2$**: taking the cutoff $c_0 = 11/200 = 0.055$ in the $\alpha > m/2$ reduction yields the three upper bounds
   $$
   \frac{3}{32} + \frac{3}{2} c_0^2 = \frac{31452}{320000} = 0.0982875 < \frac{219}{2000}, \qquad \frac{1}{10} < \frac{219}{2000}, \qquad \frac{1}{9} - \frac{2 c_0}{63} = \frac{689}{6300} < \frac{219}{2000}.
   $$
3. **$\alpha > 323/1000$**: from $\beta \le \alpha(1-\alpha)/2$ and $\alpha \le 1/2$,
   $$
   \frac{323}{1000}\cdot\frac{677}{1000}\cdot\frac{1}{2} = \frac{218671}{2000000} = 0.1093355 < \frac{219}{2000}.
   $$
4. **$c < 1/4$**: from $\beta \le \bigl(1 - c^2 - c(1 - 2c)_+^2\bigr)/8$ (decreasing on $[0, 1/2]$),
   $$
   \frac{1 - (1/4)^2 - (1/4)(1/2)^2}{8} = \frac{7}{64} = 0.109375 < \frac{219}{2000}.
   $$

Consequently, $\alpha > c/2$ and $L \le 2k + D(\alpha) < 1/4$, so all structural rank-loss recurrences (`Rank.md`, `Half.md`, `Singleton.md`, `Clique.md`, `Mixed.md`, `Tail2.md`, `Quantiles.md` of [Sch2026-106a]) apply verbatim.

## 2. Exact Cubic Reserve Primitive ($c \le 1/50$)

For $c \le 1/50 = 0.020$ and any finite union $I \subset [0, \min(\alpha, m/3)]$ of disjoint intervals, equation (30) of [Sch2026-106a] (`Quantiles.md`/`Quarter.md`) gives an additional gap-integral saving
$$
Q(I) = \frac{23(1 + c)}{500(1 - c)} \int_I s (s - 6c)_+ \, ds.
$$
Evaluating the antiderivative of $s(s - 6c) = s^2 - 6 c s$ exactly:
- On $[0, v]$ with $v > 6c$:
  $$
  \int_{6c}^{v} (s^2 - 6 c s)\,ds = \frac{v^3}{3} - 3 c v^2 + 36 c^3.
  $$
  The derivative with respect to $c$ is $-3v^2 + 108 c^2 = -3(v - 6c)(v + 6c) < 0$, so on $c \in [d, e]$ with $v > 6e$ this integral is bounded below by $v^3/3 - 3 e v^2 + 36 e^3$.
- On $[u, w]$ with $w > u \ge 6e \ge 6c$:
  $$
  \int_u^w (s^2 - 6 c s)\,ds = \frac{w^3 - u^3}{3} - 3 c (w^2 - u^2) \ge \frac{w^3 - u^3}{3} - 3 e (w^2 - u^2).
  $$
Since $(1 + c)/(1 - c)$ is increasing in $c$, on any interval $c \in [d, e] \subset [0, 1/50]$ with $I = [0, v] \cup [u, w]$ (disjoint, inside $[0, \min(\alpha, m/3)]$),
$$
Q(I) \ge Q_{\mathrm{lo}}(d, e; v, u, w) := \frac{23(1+d)}{500(1-d)}\left(\mathbf{1}_{v > 6e}\!\left(\frac{v^3}{3} - 3 e v^2 + 36 e^3\right) + \mathbf{1}_{w > u \ge 6e}\!\left(\frac{w^3 - u^3}{3} - 3 e (w^2 - u^2)\right)\right).
$$
This exact cubic integration eliminates the rectangle relaxation loss of [Sch2026-106a] and provides the key reserve gain on $c \in [0, 1/50]$.

## 3. Exact Monotonicity & Structural Inequalities on $[d, e]$

For every subinterval $[d, e] \subset [0, 1/4]$:
- $A'(c) = (8 - 32c + 75c^2)/72 > 0$ everywhere (discriminant $32^2 - 4\cdot 75\cdot 8 = -1376 < 0$), so $A(c) \ge A(d)$.
- Hence for any valid reserve lower bound $Q_{\mathrm{lo}} \le Q(I)$,
  $$
  J(c, Q) \ge J_{\mathrm{lo}}(d, e, Q_{\mathrm{lo}}) := \begin{cases} \dfrac{3(A(d) - \delta + Q_{\mathrm{lo}})}{1 - d} & \text{if } A(d) - \delta + Q_{\mathrm{lo}} \ge 0, \\[8pt] \dfrac{3(A(d) - \delta + Q_{\mathrm{lo}})}{1 - e} & \text{if } A(d) - \delta + Q_{\mathrm{lo}} < 0. \end{cases}
  $$
- $b(c) = (1 - c^2)/3$ and $p_*(c) = (1 - c^2)/12$ are strictly decreasing; $h(c) = (1 + 11c^2)/6$ is strictly increasing.
- The single-interval cap inequality ((32) of [Sch2026-106a]) states that for any $x \in [0, 1/12]$ and any valid wait-time bound $w$,
  $$
  J(c, Q) \le r\bigl(L - (1 - c^2)x\bigr) + 3x\bigl(L + w - p_*(c) + (1 - c^2)x/2\bigr),
  $$
  where $I$ avoids $[m/4, m(1/4 + x)]$. Whenever an $i$-step rank recurrence produces an image density bound $y_i \le B_i < 2a$, `Half.md` yields
  $$
  w = i k - \frac{(1 - c^2)(1/2 - B_i)_+}{2} \le \frac{i e^2}{2} - \frac{(1 - e^2)(1/2 - B_i)_+}{2},
  $$
  which is monotone increasing in $c \in [d, e]$.
- **Exact rational rank recurrences**: At step $j \in \{1, \dots, i\}$, given $L > P$, the degree argument satisfies $F_j \ge 2P - (j+2)e^2$. Rounding each iterate $y_j$ **up** to the next multiple of $10^{-6}$ preserves $y_j^{\mathrm{actual}} \le y_j^{\mathrm{cert}}$ inductively while keeping rational bit-lengths bounded.

## 4. Exhaustive Case Partition of $c \in [0, 1/4]$

The interval $[0, 1/4]$ is partitioned into four disjoint regimes, all certified with exact integer-pair rational inequalities in `certificates/cert_c106a_record.json`:

### 4.1 Low Defect, Zero Excess ($r = 0$, $c \in [0, 0.014]$, 20 subintervals)
- On $[0.012, 0.014]$: $A(d) + Q_{\mathrm{lo}}(d, e; \min(\alpha_{\min}, (1-e)/3), 0, 0) > \delta$, giving a direct contradiction (`direct_reserve`).
- On each of the 19 subintervals partitioning $[0, 0.012]$:
  1. The omitted-tail bound gives $a \ge a_{\mathrm{lo}} \le 1/3 - 6(\delta - Q_{\mathrm{full}} - A(d))/(1 - e)$ and $\alpha \ge \alpha_{\mathrm{lo}} = (1 - e) a_{\mathrm{lo}}$.
  2. Two cap steps ($w = L$ to obtain $L > L_{\mathrm{early}}$, then $w = i_w e^2 / 2$ from $B_{i_w} < 2 a_{\mathrm{lo}}$ to obtain $L > L_{\mathrm{cur}}$) use the disjoint reserve $I = [0, (1-e)/4] \cup [(1-d)(1/4+x), \alpha_{\mathrm{lo}}]$.
  3. An $i_{\mathrm{area}}$-step recurrence gives $B < 1/2$, $\ell = i_{\mathrm{area}} e^2 / 2$, and an $N$-step additive recurrence at $F(t_0) = \min(1, 2(t_0 - e^2)/(1 - e^2))$ gives $\eta > 0$ with $y_N < a_{\mathrm{lo}}$.
  4. An explicit rational partition $0 = x_0 < x_1 < \dots < x_m = S_{\mathrm{top}} = (1/2 - t_0)/(1 - e) \le 3/10$ upper-bounds the `Mixed.md` integral by a Riemann sum $K \ge \sum (x_{k+1} - x_k)/\max(\eta, (x_k - d_{\mathrm{mix}})_+^2 / (4 x_k))$.
  5. Checking $R_0 + e B/2 \ge 2(N-1)\ell$ ensures the subtracted term in the greedy area lower bound is maximized at $\ell = i_{\mathrm{area}} e^2 / 2$, giving
     $$
     A(d) + \frac{1-e}{2}(R_0 - N\ell)^2 - \frac{K \ell}{2}\bigl(R_0 + eB/2 - (N-1)\ell\bigr) + Q_{\mathrm{lo}}\bigl(d, e; (1-e)B/2, \max(1/2 - T, (1-e)B/2), \alpha_{\mathrm{lo}}\bigr) > \delta,
     $$
     contradicting the greedy area inequality.

### 4.2 Low Defect, Positive Excess ($r > 0$, $c \in (0, 0.014]$, 3 subintervals)
Note that $c = 0$ is excluded directly (as $k = 0$ and $L > 0$ drive the rank below $\alpha$ in finitely many subquadratic steps). On each of $(0, 0.005]$, $[0.005, 0.010]$, $[0.010, 0.014]$ ($a \ge 1/3$):
1. Multi-pass `Half.md` cap bootstrap (with $L \le (1-e^2)x$ so the $r$-coefficient is nonpositive) establishes $L > L_{\mathrm{cur}}$.
2. An $i_{\mathrm{area}}$-step recurrence (with `Half.md` enabled) yields $B \le 1/2$. From `Singleton.md`, $q_i(B - a) \ge 8 r z^3 / (3 c^2)$ with $q_i = 1 - 4a + 2B \le 2B - 1/3$ and $B - a \le B - 1/3$, and since $L / (L - t c^2)^3$ is decreasing in $L \ge L_{\mathrm{cur}} > t c^2$,
   $$
   E = \frac{m r L}{3} \le \frac{(1-d)(2B - 1/3)(B - 1/3) L_{\mathrm{cur}} e^2}{8 (L_{\mathrm{cur}} - (i_{\mathrm{area}}+3)e^2/2)^3} \le E_{\mathrm{ub}}.
   $$
3. An $N$-step additive recurrence (`Half.md` enabled) gives $\eta > 0$ and `Clique.md` bound $K \ge (1/2 - t_0)/(\eta(1-e))$, yielding $A(d) - E_{\mathrm{ub}} + \mathrm{area}_{\mathrm{lb}} + Q_{\mathrm{area}} > \delta$, a contradiction.

### 4.3 Middle & High Defect ($c \in [0.014, 0.108]$, 23 subintervals)
On every subinterval $[d, e]$:
- Using $Q_{\mathrm{lo}}(d, e; (1-e)/4, 0, 0)$ when $e \le 1/50$ (and $0$ otherwise), $J_d = J_{\mathrm{lo}}(d, e, Q) > 0$, forcing $r > 0$, $J \le r L$, and $L \le h(c) - b(c) r$.
- Choosing $r_0 \ge 0$ with $2 b(e) r_0 < h(e)$ and $r_0(h(e) - b(e) r_0) < J_d$ implies $r > r_0$ and $a > a_0 = (1 + r_0)/3$.
- Multi-pass `Half.md` cap bootstrap raises $L > L_{\mathrm{cur}}$. When $L_{\mathrm{out}} > (1-e^2)/12$, we apply $x = 1/12$ with a certified threshold $r_{\mathrm{cap}} \ge \max\bigl((h(e) - L_{\mathrm{out}})/b(e), (h(e) - b(e)/4)/(2b(e))\bigr)$: for $r \le r_{\mathrm{cap}}$, $r(L - b/4) \le r_{\mathrm{cap}}(L_{\mathrm{out}} - b(e)/4)$; for $r \ge r_{\mathrm{cap}}$, the quadratic $r(h - br - b/4)$ is decreasing since its vertex $(h - b/4)/(2b)$ is increasing in $c$ and bounded above by $r_{\mathrm{cap}}$, and $h - b r_{\mathrm{cap}} \le L_{\mathrm{out}}$.
- Each subinterval terminates in one of three exact contradictions:
  - **`rank_cap`** (9 intervals): Substituting $L \le h - br$ into the cap and maximizing over $r$ gives $(h(e) - 6b(e)x)^2 / (4 b(e)) + 3x(h(e) + w - p_*(e) + (1-d^2)x/2) < J_d$ (valid since $h(d) - 6b(d)x \ge 0$).
  - **`uv`** (7 intervals): From `High11.md` eq. (8), $8 L_{\mathrm{cur}}^2 (1 - t e^2 / L_{\mathrm{cur}})^3 J_d / e^2 > \frac{4}{3} U V$ with $U = 3B - 1$, $V = 3B/2 - 1/4$, $t = (i+3)/2$.
  - **`tail2`** (7 intervals): From `Tail2.md` eq. (24), whenever $L_{\mathrm{cur}} \ge (t + 15/4)e^2$,
    $$
    \frac{4}{3} r (U - r)(V - r) \ge Z + C_2 Z^2, \qquad Z = \left(\frac{J_d}{e}\right)^2 \left(1 - \frac{t e^2}{L_{\mathrm{cur}}}\right)^2 \bigl(8 L_{\mathrm{cur}} - (8t - 6) e^2\bigr),
    $$
    where $C_2 = \bigl(8 \max_{r \in [r_0, U]} r(V - r)^2\bigr)^{-1}$ (exact peak at $r_0$ if $r_0 \ge V/3$, else $4 V^3 / 27$). Rather than applying the loose AM–GM bound $16 W^3 / 81$, we bracket the unique peak $r_* \in (0, U)$ of $r(U-r)(V-r)$ in an exact rational interval $[r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ where $g'(r) = 3r^2 - 2(U+V)r + UV$ satisfies $g'(r_{\mathrm{lo}}) \ge 0 \ge g'(r_{\mathrm{hi}})$ (or $r_{\mathrm{lo}} = r_{\mathrm{hi}} = r_0$ if $g'(r_0) \le 0$), yielding the rigorous upper bound $\frac{4}{3} r_{\mathrm{hi}}(U - r_{\mathrm{lo}})(V - r_{\mathrm{lo}}) < Z + C_2 Z^2$.

### 4.4 Large Defect ($c \in [0.108, 1/4]$)
Since $A(c)/(1 - c) - c/10 = c(8 - 88c + 250c^2)/(720(1-c)) > 0$ for all $c > 0$ (discriminant $88^2 - 4\cdot 250\cdot 8 = -256 < 0$),
$$
J(c, 0) > \frac{3}{10} c - \frac{3\delta}{1 - c},
$$
which is strictly concave on $[0, 1)$. Meanwhile, $h(c)^2 / (4 b(c)) = (1 + 11c^2)^2 / (48(1 - c^2))$ is strictly convex on $[0, 1)$ (product of two positive, increasing, convex functions). Checking the strict inequality $h(c)^2/(4b(c)) < 3c/10 - 3\delta/(1-c)$ at both endpoints $c = 108/1000$ and $c = 1/4$ contradicts $J \le r(h - br) \le h^2/(4b)$ on the entire interval $[0.108, 1/4]$.

This exhausts all $c \in [0, 1/4]$ and completes the proof that $C_{106} < 219/2000 = 0.1095$. $\blacksquare$
