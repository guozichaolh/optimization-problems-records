# Independent Adversarial Technical Audit (`autocorr_c1c`)

**Verdict:** `APPROVED`
**Target Claim:** $C_{1c} \le 20537/50000 = 0.410740$ (improving `[Xu2026-1c]` $205371/500000 = 0.410742^*$ by $-2.0 \times 10^{-6}$).

---

## 1. Mathematical Soundness Audit
1. **Kernel $P(z)$ (`deg = 24`, $B \le 36$):**
   - Verified $p_j \ge 0$ for all $0 \le j \le 24$, $\sum p_j = 1$, and $\sum_{j=1}^{24} p_j (j\omega)^2/2 \le 36$.
   - Global nonnegativity $P(\theta) \ge 0$ on $[0, \pi]$ is certified over the continuum via exact polynomial positivity on $x = \tan(\theta/2) \in [0, \infty)$ (Bernstein in V1, Möbius–Descartes in V2), ruling out any negative lobe between grid points.
   - Window lower bounds $P(z) \ge 65/100$ on $[0, 11/100]$ and $P(z) \ge 205/1000$ on $[0, 215/1000]$ are certified on $[0, \tan_{\mathrm{hi}}(\omega z/2)]$, strictly outward-rounded on the endpoint.
2. **Continuous-$\gamma$ Local Envelope & $\theta$-Strengthened Bounds:**
   - For $|z| \le h$: $2(1-\beta h^2)(1-B(r+h/2)^2) \ge 1$ and $\beta = B/\lambda \le 1/(4r^2)$ directly imply $\tau_r(y) + \tau_r(y-z) \le 2(1-\beta z^2)P(y-z/2)$, hence $A(z) \le \theta P(z)$.
   - For $h < |z| \le 2r$: $c_{\mathrm{mid}} = 2 - h^2/(2r^2) < 2$ and $B \le 1/r^2$ ensure $c_{\mathrm{mid}} B < 2/r^2$ for the two-term case, while $c_{\mathrm{mid}}(1-4Br^2) \ge 1$ handles the single-term case; $(c_{\mathrm{mid}}/2)U \le (a_0 + \lambda g_{\mathrm{lo}})(1-4Br^2)$ gives $A(z) \le \theta(1-Bz^2) \le \theta P(z)$.
   - For $\max(h, 2r) < |z| \le s$: disjointness of supports gives $a + A(z) \le U / (1 - B(r+s/2)^2)$, and $U \le (a_0(2-Bs^2) + \lambda g_{\mathrm{lo}}(1-Bs^2))(1-B(r+s/2)^2)$ gives $A(z) \le (a_0 + \lambda g_{\mathrm{lo}})(1-Bs^2) \le \theta P(z)$.
   - **Check:** All inequalities use conservative lower bounds $a \ge a_0 = u - g_{\mathrm{hi}}$ and $g \ge g_{\mathrm{lo}}$ on each band. Zero gaps.
3. **Radius-Dependent Opposite-Arc Cut $d(r)$:**
   - Every doubled-circle row explicitly verifies $L_{\mathrm{hi}}/2 + r - d(r) < L_{\mathrm{lo}} - 1$ (guaranteeing $2L$-distance $> 1$, pure $H$), $d(r) > 3r$ (guaranteeing unwrapped phase difference $< L/2$), and $z_{\mathrm{cut}}(r) + R_{\mathrm{short}} < L_{\mathrm{lo}} - 1$ (guaranteeing base density $\le m$ on $|z|_L \le z_{\mathrm{cut}}(r)$).
4. **Transfer & Dispersion Tightenings:**
   - Excess transfer factor: $\rho(2-\rho) = 1 - (1-\rho)^2 \le 1$ is elementary and exact for all $\rho \in (0, 1]$.
   - Base transfer cap: $\max_{\rho \in [0,1]} \rho(2-\rho)^{3/2} = \frac{4}{5}(6/5)^{3/2}$, verified in exact integers via $(4/5)^2(6/5)^3 < (105163/100000)^2$.
   - Central-arc dispersion: $q_0 = Q + t$ with $Q > 0, 0 \le t \le V \implies t/q_0 = t/(Q+t) \le V/(Q+V)$. Exact.
   - Coverage monotonicity: $r_1 \ge r_2 \ge \dots \ge r_{17}$ is strictly enforced, bands partition $[0, 0.265]$ contiguously without gaps, and $U - J(r_{17}) < 0.265$ is verified explicitly.

## 2. Verifier Orthogonality & Anti-Cheat Audit
- **AST Audit (`audit_verifiers_ast.py`):** 0 float literals, 0 `/`, 0 `assert`, 0 forbidden calls/imports in V1 and V2; `fractions` additionally banned in V2; 0 shared non-`main` top-level definitions.
- **Algorithmic Independence:**
  - V1: `fractions.Fraction` + Machin $\pi$ + degree-48 Maclaurin trig + de Casteljau Bernstein + binary $(g, c, \ell)$ split.
  - V2: raw `(num, den)` pairs + Størmer–Gauss $\pi$ + angle-halving ($x/256$) with 8 complex squarings (error recurrence $e \mapsto 3e + 4$ strictly dominates $2\sqrt{2}e + 2e^2 + 1$) + Möbius–Descartes sign-variation positivity + alternate-order box & ternary $\ell$ split.
- **Negative Controls:** 12/12 planted-error negative controls dual-rejected by both V1 and V2 (`tests/test_verify_c1c.py`).

## 3. Compliance & Hygiene Audit
- Zero local absolute paths (`E:\`, `C:\`), zero secrets/PII, LF line endings across all files, reproducible `solve_c1c_record.py` included, transparent AI-assistance disclosure in `SUBMISSION_NOTE.md`.
- **Conclusion:** All six CHARTER release gates satisfied. `APPROVED` for public timestamp archival and upstream PR submission.
