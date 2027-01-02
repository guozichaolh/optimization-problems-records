# Adversarial Peer Review — `ramsey_k8k9_lb_c89eg` ($C_{89e} \ge 30539 / 10^{16}$, $C_{89g} \ge 3383 / (4 \times 10^{19})$)

## Scope of Audit
Independent adversarial review of `PROOF.md`, `c89eg_cert.json`, `verify_c89eg_v1.py`, `verify_c89eg_v2.py`, `audit_verifiers_ast.py`, and `test_c89eg_suite.py` for the lower bounds
- $C_{89e} = c_8 \ge 30539 / 10^{16} = 3.0539 \times 10^{-12}$ ($+0.457\%$ over `[Sha2026-89eL]` `304/10^14 = 3.04e-12*`), and
- $C_{89g} = c_9 \ge 3383 / (4 \times 10^{19}) = 8.4575 \times 10^{-17}$ ($+9.129\%$ over `[Sha2026-89gL]` `7.75e-17*`).

## 1. Mathematical Soundness Audit
- **Base dependency hygiene**: Both verifiers enforce `base_c6.bound <= 8280981029/250000000000000` (the certified, un-asterisked `[Pin2026r3]` $C_{89c}$ bound) and `3,3,1 -> 1/4` (Goodman's theorem). No $N=8$ flag algebra certificates and no unrefereed external bounds are used anywhere in the proof.
- **$N = 7$ Flag Algebra SOS soundness**: Both verifiers independently enumerate all $1{,}044$ unlabeled 7-vertex graphs from scratch and verify orbit-stabilizer completeness $\sum_{G \in \mathcal{G}_7} 7! / |\operatorname{Aut}(G)| = 2^{21}$ (V2 additionally checks complement-closure). All $39$ rooted types ($k \in \{1,3,5\}$, $m \in \{3,2,1\}$) are generated from scratch. Each certificate provides integer factor rows $L_\sigma$ forming $Q_\sigma = L_\sigma^T L_\sigma \succeq 0$ identically by construction. Unordered split counts with exact multipliers $(36, 4, 1)$ over denominator $2520$ match the exact average over ordered splits with no factor-of-2 discrepancy on diagonal vs. off-diagonal entries (`Q[f1][f2] = sum_r r[f1]*r[f2]` for all $f_1 \le f_2$).
- **Moon–Moser strict convexity**: On $[0, \frac{1}{l-1}]$, $f_{l,\gamma}(p) = p + \gamma \prod_{j=1}^{l-1}(1-jp)$ is strictly convex for all $l \ge 3, \gamma > 0$; on $[\frac{1}{l-1}, 1]$, $p + \gamma B_l \ge \frac{1}{l-1}$. Boundary and interior bracket checks are exact in both verifiers.
- **Tapered Codegree-Reweighted Exchange (`INNER_EX7`, `ASYM_EX`, `SYM_EX`)**:
  - **KKT Stationarity & $m_{\mathrm{lb}}$ floor (`ASYM_EX`)**: For $p \le q$ and $u_r = p/q \le 1$, at a simplex minimizer $u_r H_R + g H_B = M - (1-u_r) R_p$; whenever $H(x) \ge m_{\mathrm{lb}} \ge 0$ everywhere, $\mathbb{E}[H] \ge m_{\mathrm{lb}}$ validly yields $M \mathbb{E}[H] \ge \mathbb{E}[(u_r H + (1-u_r)m_{\mathrm{lb}}) H_R + g H H_B]$, absorbed into $d'_R = d_R + (1-u_r)m_{\mathrm{lb}}$.
  - **Global tangent scaling**: Both verifiers certify $c_1 u^{p-1} + c_2 u^{q-1} \ge A_0 u - B_0$ on the entire half-line $u \ge 0$ (not just $[0, 1]$), which ensures that for $p \le q$ and any $\beta \in [0, 1]$, substituting $t = \beta u$ gives $c_1 t^{p-1} + c_2 t^{q-1} \ge (\beta^{q-2} A_0) t - \beta^{q-1} B_0$ for all $t \ge 0$.
  - **Monotone taper rearrangement**: Both verifiers strictly enforce monotonicity of $\beta_B(x)$ (nondecreasing in $x$), $\beta_R(y)$ (nondecreasing in $y$), and $\beta_{\min}(x)$ (nonincreasing in $x$, hence nondecreasing in $y \in [0, 1/2]$ and bounded by $1$ matching the constant majority slope $a_0$ on $[1/2, 1]$), preserving the Edge-Exchange rearrangement inequality globally.
  - **Inner-clique degree bound (`INNER_EX7`)**: For all $x > 0$, $B_8(N_R(a)) \le \frac{1}{k x} B_7(N_R(a))$ yields $\rho_R \le \frac{6 k x}{6 k x + 1}$ (checked against the left endpoint $x_l$ on every segment, and symmetrically $\rho_B$ against $y_l$).
  - **Kink & crossing isolation**: Every piecewise-linear kink of $L_R, L_B$, floor kink, and $H_1 = H_2$ crossing is strictly forbidden from lying in the interior of any segment; full contiguous partition of $[0, 1]$ (or $[1/2, 1]$ for `SYM_EX`) is enforced.
  - **Orthogonality of V1 vs. V2 inner lower bounds**: V1 uses exact integer Bernstein convex-hull coefficients (`inner_z_bernstein_v1`, `inner_t_k7_bernstein_v1`, `bernstein_subdivide_v1`), whereas V2 uses midpoint tangents on convex regions paired with secant chords on the concave region $s \in [2/3, 1]$ of $s^5(1-s)$ (enforcing $3 \mid N_z$ so $t = 1/3$ is an exact grid node) and pure integer `(num, den)` arithmetic banning `fractions`, `math`, and `/`.
  - **Topological induction**: All $110$ cascade rows are verified in strict sequential order; each row may only reference claims proved earlier in the chain.

## 2. Implementation, Hygiene & Adversarial Testing Audit
- **AST audit**: `audit_verifiers_ast.py` passes with `0` violations on V1 (`37` defs) and V2 (`44` defs, banning `fractions`, `math`, `float`, `assert`, and `/`), and `0` shared non-`main` function names.
- **Privacy & path scan**: Full directory scan confirms zero local drive paths (`E:\`, `C:\`), zero usernames, and zero confidential metadata.
- **Dual zero-float execution & negative controls**: Both `verify_c89eg_v1.py` and `verify_c89eg_v2.py` pass under `python3 -B -O -I -S -W error`, and `test_c89eg_suite.py` confirms `20/20` targeted adversarial corruptions across all four cascade engines, $N=7$ SOS certificates, Moon–Moser brackets, base $c_6$ cap, and targets are rejected by both V1 and V2.

## Final Verdict: ACCEPT
All mathematical derivations, exact rational/integer certificates, dual orthogonal zero-float verifiers, and adversarial negative controls are verified sound and ready for public archival and upstream PR submission.
