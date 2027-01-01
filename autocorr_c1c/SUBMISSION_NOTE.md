# Submission Note: Constant 1c ($C_{1c} \le 20537/50000 = 0.410740$)

## Summary
This self-contained dual-verified package establishes the unconditional upper bound

$$C_{1c} \;\le\; \frac{20537}{50000} \;=\; 0.410740,$$

strictly improving upon `[Xu2026-1c]` ($205371/500000 = 0.410742^*$) by **$-1/500000 = -2.0 \times 10^{-6}$**.

Building on the doubled-circle parabolic-window and signed trigonometric minorant framework of `[Seelman]`, `[Col2026-1c]`, and `[Xu2026-1c]`, this bound introduces five exact rational tightenings:
1. **LP-optimized degree-24 positive-Fourier cosine kernel $P$** ($B \le 36$, $u \le 403078/10^6$, slashing $u$ by $1.62 \times 10^{-4}$ while lifting $P \ge 0.65$ on $[0, 0.11]$ and $P \ge 0.205$ on $[0, 0.215]$);
2. **Continuous-$\gamma$ local envelope lemma ($h = \gamma r$) with $\theta$-strengthened intermediate and disjoint bounds**, replacing the abrupt $\lambda$ jump on $g \in [0.082, 0.184]$;
3. **Radius-dependent opposite-arc cut $d(r) = 0.302 + r$** (checked per row for $L/2 + r - d(r) < L - 1$ and $z_{\mathrm{cut}}(r) + R_{\mathrm{short}} < L - 1$), strengthening both $S_{\mathrm{big}}$ and the signed arc minorants;
4. **Exact transfer & central-arc dispersion tightenings**: $t/q_0 \le V/(Q+V)$, excess transfer factor $\rho(2-\rho) \le 1$, $\rho(2-\rho)^{3/2} \le 1.05163$, row-level $\cos(\omega r)$ phase-dispersion curvature $\alpha(r)$, and exact retention of $\mathcal{L} = u + p_1 c$;
5. **Half-thousandth monotone radius ladder** ($r \in \{30, 27, 24, 22, 20, 19, 18, 17, 16, 15, 14, 13, 12.5\}$ in thousandths across 17 contiguous bands covering $0 \le g \le 0.265 > U - J(r_{\mathrm{last}})$) with 56 exact integer-scaled ($10^{10}$) signed trigonometric minorants and exact eigen-root frequency $\omega = 4493409458/10^9$.

## Verification Summary
- **AST Cross-Audit (`audit_verifiers_ast.py`)**: 0 violations in V1 and V2, `fractions` banned in V2, 0 shared non-`main` definitions.
- **Verifier V1 (`verify_c1c_v1.py`, `python3 -B -O -I -S`)**: PASS — `fractions.Fraction`, Machin $\pi$, degree-48 Maclaurin trig intervals, Bernstein subdivision (`6` kernel leaves + `2,692` minorant pieces), `3,378` subboxes, global min margin $\ge +1.117 \times 10^{-6}$.
- **Verifier V2 (`verify_c1c_v2.py`, `python3 -B -O -I -S`)**: PASS — zero `fractions`/zero `math`, raw `(num, den)` pairs, Størmer–Gauss $\pi$, complex-squaring trig intervals, Möbius–Descartes positivity (`6` kernel nodes + `2,813` minorant nodes), `3,904` subboxes, global min margin $\ge +1.203 \times 10^{-6}$.
- **Test Suite (`tests/test_verify_c1c.py`)**: `13/13` PASS (1 positive control + `12/12` planted-error negative controls dual-rejected by both V1 and V2).

## AI-Assistance Disclosure
The analytic tightenings (LP-optimized degree-24 kernel, continuous-$\gamma$ / $\theta$-strengthened local envelope, $r$-dependent opposite-arc cut, exact transfer/dispersion bounds, half-thousandth monotone ladder), certificate synthesis (`solve_c1c_record.py`), dual algorithmically orthogonal zero-float Python 3 stdlib verifiers (`verify_c1c_v1.py`, `verify_c1c_v2.py`), AST cross-audit, negative-control suite, and documentation were prepared with AI assistance, building on `[Seelman]`, `[Col2026-1c]`, and `[Xu2026-1c]`. All verification replays, AST cross-audits, and negative controls were executed locally and pass with exit code 0. Marked `*` pending independent third-party replay.
