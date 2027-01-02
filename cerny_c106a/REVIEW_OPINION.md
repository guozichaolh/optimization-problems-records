# Independent Adversarial Review Opinion — `cerny_c106a` ($C_{106} < 219/2000 = 0.1095$)

## 1. Scope & Summary of Claim
The package claims an unconditional upper bound on the Černý reset threshold cubic constant:
$$
C_{106} = \limsup_{n \to \infty} \frac{R_n}{n^3} < \frac{219}{2000} = 0.1095,
$$
strictly improving [Sch2026-106a] ($< 439/4000 = 0.10975$) by $-1/4000 = -0.00025$.

## 2. Adversarial Mathematical Audit

### 2.1 Preliminary Reductions
- **No-intermediate-regular-time bound**: $2/27 = 0.07407\ldots < 219/2000$. Valid.
- **$\alpha \le m/2$ reduction ($c_0 = 11/200$)**:
  - $3/32 + 3(11/200)^2/2 = 0.0982875 < 0.1095$,
  - $1/10 = 0.100 < 0.1095$,
  - $1/9 - 2(11/200)/63 = 689/6300 = 0.109365\ldots < 0.1095$.
  All three branches strictly hold.
- **Global $\alpha$ and $c$ bounds**: $\alpha_{\min} = 323/1000$ gives $\alpha_{\min}(1-\alpha_{\min})/2 = 0.1093355 < 0.1095$; $c_{\max} = 1/4$ gives $(1 - (1/4)^2 - (1/4)(1/2)^2)/8 = 7/64 = 0.109375 < 0.1095$. Both strictly hold, and $\alpha > 0.323 > 1/8 = c_{\max}/2$ guarantees $\alpha > c/2$ everywhere.

### 2.2 Exact Cubic Reserve Primitive ($c \le 1/50$)
- Domain check: $Q_{\mathrm{lo}}$ is invoked strictly on subintervals with $e \le 1/50 = 0.020$, matching the verified domain of [Sch2026-106a] eq. (30).
- Antiderivative and monotonicity: $\int_{6c}^v s(s-6c)\,ds = v^3/3 - 3cv^2 + 36c^3$ has $c$-derivative $-3(v^2 - 36c^2) < 0$ for $v > 6c$, so replacing $c$ by $e$ is a valid lower bound. Similarly on $[u, w]$ with $u \ge 6e \ge 6c$, replacing $c$ by $e$ decreases the integral, and $(1+c)/(1-c)$ is increasing so replacing $c$ by $d$ is a valid lower bound.
- Disjointness from forbidden sets:
  - In cap (32) with width $x$: $[0, (1-e)/4] \subset [0, m/4]$ and $[(1-d)(1/4+x), \alpha_{\mathrm{lo}}] \subset [m(1/4+x), \min(\alpha, m/3)]$. Both are disjoint from $[m/4, m(1/4+x)]$.
  - In greedy area (6) with ceiling $T$: $[0, (1-e)B/2] \subset [0, mB/2]$ and $[\max(1/2 - T, (1-e)B/2), \alpha_{\mathrm{lo}}]$ satisfies $D(s) \le 1/2 - s \le T$ and is disjoint from $[0, (1-e)B/2]$. No double-counting occurs between cap reserves and area reserves.

### 2.3 Monotonicity Audit of Interval Bounds
- **$J_{\mathrm{lo}}(d, e, Q)$ sign handling**: Checked explicitly — when $A(d) - \delta + Q < 0$, dividing by $(1 - e)$ instead of $(1 - d)$ yields a strictly smaller (more negative) lower bound valid across $[d, e]$.
- **Greedy area $\ell$-monotonicity**: Both verifiers explicitly enforce $R_0 + eB/2 \ge 2(N-1)\ell$, guaranteeing the subtracted quadratic $\ell(R_0 + eB/2 - (N-1)\ell)$ is increasing on $[0, i_{\mathrm{area}} e^2 / 2]$.
- **`Half.md` wait-time bound**: $i c^2/2 - (1-c^2)(1/2 - B)_+/2$ is strictly increasing in $c$, so evaluating at $c = e$ is a valid upper bound on $[d, e]$.
- **Rank-cap $r_{\mathrm{cap}}$ threshold**: Both verifiers enforce $r_{\mathrm{cap}} \ge (h(e) - L_{\mathrm{out}})/b(e)$ and $r_{\mathrm{cap}} \ge (h(e) - b(e)/4)/(2b(e))$. Since $(h(c) - b(c)/4)/(2b(c))$ is increasing in $c$, the quadratic $r(h(c) - b(c)r - b(c)/4)$ is guaranteed decreasing for $r \ge r_{\mathrm{cap}}$ across all $c \in [d, e]$.
- **Exact `Tail2` cubic peak bracket & $C_2$**: On $[r_0, U]$, $g(r) = r(U-r)(V-r)$ has derivative $3r^2 - 2(U+V)r + UV$ which is convex and crosses zero once on $(0, U)$ from positive to negative. Bounding $\max_{r \in [r_0, U]} g(r) \le r_{\mathrm{hi}}(U - r_{\mathrm{lo}})(V - r_{\mathrm{lo}})$ with verified $g'(r_{\mathrm{lo}}) \ge 0 \ge g'(r_{\mathrm{hi}})$ (or $g'(r_0) \le 0$ for boundary peak $r_0$) is 100% rigorous. Likewise $\max_{r \in [r_0, U]} r(V-r)^2$ equals $r_0(V-r_0)^2$ if $r_0 \ge V/3$ and at most $4V^3/27$ otherwise, making $C_2 = (8\max r(V-r)^2)^{-1}$ exact.
- **Large-$c$ convexity on $[0.108, 1/4]$**: $h(c)^2/(4b(c))$ is strictly convex and $3c/10 - 3\delta/(1-c)$ is strictly concave and strictly below $J(c, 0)$ (since $8 - 88c + 250c^2 > 0$ globally). Endpoint checks suffice.
- **Exhaustive coverage**: `[0, 0.014]` (`low_r0`, 20 intervals), `(0, 0.014]` (`low_rpos`, 3 intervals; $c = 0$ excluded directly), `[0.014, 0.108]` (`mid_high`, 23 intervals), and `[0.108, 0.250]` (`large_c`) cover $[0, 1/4]$ with zero gaps.

## 3. Software & Artifact Audit
- Pure integer-pair JSON (`certificates/cert_c106a_record.json`) contains zero floating-point literals; both verifiers reject floats via `parse_float`.
- V1 (`fractions.Fraction`) and V2 (integer-pair tuples, `fractions` banned) share 0 non-`main` function names, use 0 `assert` statements, 0 true-division (`/`) operators, and 0 floating-point operations, verified by `audit_verifiers_ast.py`.
- All 21 targeted negative controls in `test_c106a_suite.py` are dual-rejected by both V1 and V2 under `python3 -B -O -I -S -W error`.

## Final Verdict
**ACCEPT**
