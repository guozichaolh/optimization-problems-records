# Adversarial Review & Verification Audit (`qmc_c50a`)

## 1. Scope

Audits the certified lower bound $C_{50a} \ge 625827/1000000 = 0.625827^*$ for Quantum Max Cut (`teorth/optimizationproblems` Problem `50a`).

## 2. Soundness Checklist

1. **Zero-Edmonds Poly-Time Exactness**: Every component is either `exp_unif` (`[Iqb2026u]`) or `hyb_ps_unif` ($\tau \sim \mathrm{Unif}[\tau_a, \tau_b] \subseteq [1/2, 1)$). Since $M_\tau = \{e : z_e > \tau\}$ changes at most $|E|$ times on $[\tau_a, \tau_b]$, the continuous expectation is realized in exact polynomial time without Edmonds matching polytopes or odd-set inequalities.
2. **Vertex-Disjointness & Disjoint-Event Identity**: Because $\tau_a \ge 1/2$ is enforced on every `hyb_ps_unif` component (and verified by negative control `NC05`), star monogamy $\sum_{e \ni v} z_e \le 1$ guarantees $M_\tau$ is a vertex-disjoint matching, and $\{\tau < z_e\} \cap \{\tau < 1 - z_e\} = \emptyset$, so $p_1(z) + p_2(z) + p_3(z) = 1$ with all probabilities nonnegative.
3. **Interval Monotonicity & Directed Rounding**: On every subinterval $[s_{\mathrm{lo}}, s_{\mathrm{hi}}] \subseteq [-1, -1/3]$, rewriting $p_1 E_{\mathrm{in}} + (1 - p_1 - p_3) E_{\mathrm{comm}} + p_3 E_{\mathrm{out}} = E_{\mathrm{comm}} + p_1(E_{\mathrm{in}} - E_{\mathrm{comm}}) - p_3(E_{\mathrm{comm}} - E_{\mathrm{out}})$ and bounding each term conservatively (`p1_lo` when `E_in >= E_comm`, `p1_hi` otherwise; `p3_hi` always since `E_comm >= E_out`) is unconditionally sound.
4. **Exact Algebraic Identities**: Both V1 (Kronecker) and V2 (bit-operator) independently verify $D = D^*$ and $D^2 = 6D$ in $8\times 8$ $\mathbb{Z}[i]$ (`NC09`) and the $4\times 4$ $\mathbb{Z}[i]$ Bell-basis rank-1 partial-singlet identities (`NC10`), plus exact Pythagorean tangent frames (`NC03`) and Bloch triples (`NC04`).
5. **Dual Orthogonality & Anti-Cheat**:
   - `audit_verifiers_ast.py`: `0` violations in V1, `0` violations in V2 (`fractions` banned), `0` shared non-`main` top-level defs.
   - `verify_c50a_v1.py` (binary $2^{96}$, Störmer–Gauss $\pi$, L-to-R) and `verify_c50a_v2.py` (decimal $10^{28}$, Machin $\pi$, 4-step squaring $\exp$, reverse Horner, R-to-L) agree identically: `15,140` gap-free leaves (`R1=12,842, R2=2,297, R3=1`, max depth `15`, min certified margin `>= 99e-12`).
   - `tests/test_verify_c50a.py`: `14/14` PASS (`13/13` planted-error negative controls dual-rejected by both V1 and V2).

## 3. Verdict

**APPROVED.** All release gates pass with zero waivers. Ready for public archival and upstream PR submission to `teorth/optimizationproblems`.
