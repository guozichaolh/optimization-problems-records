# Independent Adversarial Review Opinion — `kls_c20c_v1` (`[Guo2027-20c]`)

**Verdict: `ACCEPT`**

## 1. Scope of Audit
This independent audit inspected the complete submission bundle `kls_c20c_v1` claiming the unconditional KLS upper bound $C_{20c} < 588599/100000 = 5.88599^*$ (certified $\le 5.885982880803$) and universal isotropic log-concave Poincaré bound $C_P^{\mathrm{iso}} \le 13.753947679329$, against the live `teorth/optimizationproblems` record (`constants/20c.md`, `[Col2026-20c]`, `< 588867/100000 = 5.88867*`).

## 2. Mathematical Soundness Checks
1. **Pillar 1 (Concave Quartic Barrier, $J = 92{,}150$)**:
   - Checked that $H_{\mathrm{raw}} = 802604693/2000000$ matches `KLS15` (`OriginalCubic4013023465`) verbatim.
   - Checked that every polynomial term has $k \ge 1, p_k > 0$ and every pole term has $m \ge 2, 0 < b < 1, q > 0$, guaranteeing $\phi(0)=1$, $\phi'(u) < 0$, $\phi''(u) < 0$ globally on $[0,1]$.
   - Checked that the 1,827 dyadic intervals form a contiguous, gap-free partition of $[0,1]$ ($u_L^{(0)}=0$, $u_R^{(i)}=u_L^{(i+1)}$, $u_R^{(\text{last})}=1$) and that monotonicity enclosures (`phi(uR) <= phi(u) <= phi(uL)`, `nd(uL) <= -phi'(u)`) are conservatively rounded outward in both V1 ($10^{24}$) and V2 ($2^{80}$).
   - Checked that $(A_{\sup}, B_{\sup})$ match the exact rational tangent of $\phi$ at $u_0 = 1169/1250$ and satisfy `KLS15` (`RawCubicQuarticTransfer`).
2. **Pillar 2 (Weighted Appell–Hermite + Bellman SOS, $M = 360, N = 375$)**:
   - Checked all `KLS15` formulas (`ecap` recursion, `r3(b)` cubic coupling cap, `gam(d)`, `kap(d)`, `dloss(d)`, `costs(d)`, finite degree gaps $5 \le d \le 719$, infinite-tail quadratic lower bound $Q_2 > 0, \text{tail\_lb} > 0$, and head budget margin `hm > 0` using Pillar 1's exact $(H, A_{\sup}, B_{\sup})$).
   - Checked all 375 Bellman SOS stages from terminal $(t_M, -t_M)$ down to stage 0 and initial contradiction $q \ge 1, a_0 q + b_0 > 0, q(a_0 q + b_0) > C$.
   - Checked that V2's outward-rounded $2^{80}$ upper bounds on `rfc` and `F0` are strictly conservative (larger `costs[d]` and larger `F0` strictly tighten `gap` and `tail_lb`).
3. **Pillar 3 (Spectral Buser–Ledoux Certificate, $K = 37$)**:
   - Checked `[Iqb2026r]` Prop. 4.1 / Lemma 4.2 transfer: $\Phi_w(u) > 1$ on $[1, \infty)$ implies $C_{\mathrm{buser}} \le I(w)^2/\pi$.
   - Checked the calculus bound on $g_k''(u) = c_k s_k (s_k u - 2) e^{-s_k u}$: since $f(z)=(z-2)e^{-z}$ increases on $[2,3]$ and decreases on $[3,\infty)$ with maximum $e^{-3}$, the interval curvature upper bound $\max_{[z_L, z_R]} f(z)$ is exact and conservative.
   - Checked the `exp(-x)` cutoff $x \ge 60 \implies e^{-x} \le e^{-60} < 8.76 \times 10^{-27} < \min(10^{-24}, 2^{-80})$ and the alternating-series stopping criterion ($k \equiv 1 \pmod 2$ and $t_{\mathrm{lo}} = 0$, guaranteeing $S_{\mathrm{odd}} \le S \le S_{\mathrm{even}}$ without truncation error).

## 3. Orthogonality, Engineering Hygiene & Adversarial Testing
- **AST Audit**: `audit_verifiers_ast.py` passed with **0 violations** (zero `float`, zero `ast.Div` `/`, zero `assert`, zero non-stdlib imports) and **0 shared non-`main` top-level defs** between `verify_c20c_v1.py` (24 defs) and `verify_c20c_v2.py` (36 defs).
- **Dual Agreement**: Both V1 and V2 accepted `certificates/c20c_record.json` under `python3 -B -O -I -S -W error`, agreeing to all 12 printed decimal places on $C_P^{\mathrm{iso}} \le 13.753947679329$, $C_{\mathrm{buser}} \le 2.518898230590$, and $C_{20c} \le 5.885982880803 < 588599/100000$.
- **Adversarial Suite**: `test_c20c_suite.py` verified 1/1 positive control accepted and 18/18 negative controls dual-rejected across all three pillars, JSON hardening, and target/SOTA checks.
- **No Leaks / Pure LF**: Package contains only relative paths, zero local drive paths or usernames, pure LF line endings, and exact `SHA256SUMS.txt`.

## 4. Recommendation
**`ACCEPT`** for archival to `guozichaolh/optimization-problems-records` (`kls_c20c_v1/`) and single-constant PR submission to `teorth/optimizationproblems` (`constants/20c.md`).
