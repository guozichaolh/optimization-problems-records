# Independent Adversarial Review Opinion -- `pleijel_c114a`

## Summary of Audit

This package certifies the strict upper bound

$$
\nu(u) < \frac{199}{200}\frac{\pi q}{j^2}, \qquad
C_{114} = \mathrm{Pl}(Q) \le \frac{199}{200}\frac{4}{j^2} < \frac{34410099}{50000000} = 0.68820198
$$

for Problem `114a` (Pleijel constant of the unit square $Q = (0,1)^2$, where $j = j_{0,1} \approx 2.4048255577$ is the first positive zero of $J_0$), improving the Pleijel deficit from $1/250 = 0.0040$ (`[Sch2026-114a]`, `< 0.688894`) to $1/200 = 0.0050$ ($+25.0\%$ deficit increase, $-6.92 \times 10^{-4}$ upper-bound reduction).

An independent adversarial review was conducted across `PROOF.md`, `certificates/cert_c114a_record.json`, `verify_c114a_v1.py`, `verify_c114a_v2.py`, `audit_verifiers_ast.py`, `generate_certificate.py`, `test_c114a_suite.py`, and `README.md`.

---

## Round 1 Adversarial Audit Findings & Resolutions

### Independent Mathematical & Numerical Sanity Checks
- **Core mathematics verified sound**: Every analytical inequality in `PROOF.md` — Bessel zero bracketing, Hausdorff degree-3 angular fourth-moment bound ($\rho + \sigma - 5\mu \le 1$), decoupled smoothstep cutoff $h(r) = r^2(3-2r)$ and weight $f(r) = r^7(\tfrac{7}{2} - \tfrac{3}{2}r - r^2)$, unconditional level-set $\arcsin$/series/Padé decay bounds, per-$r$ variance linearization, and 5 exact rational AM-GM tangent linearizations — was independently checked both symbolically and numerically against random 6-mode multiple-eigenspace Dirichlet eigenfunctions on $(0,1)^2$ and the exact Bessel disk $J_0(jr)$.
- **Initial verdict**: `MINOR REVISIONS` (2 critical soundness edge cases in verifier guards/rounding, 3 moderate items, 2 minor items — all resolved below).

### Item-by-Item Resolution Log

1. **CRITICAL-1 (Reciprocal midpoint convexity in $2/j$ bracket) — RESOLVED**:
   - *Finding*: Using the arithmetic midpoint $2/j_{\mathrm{mid}}$ with $j_{\mathrm{mid}} = (j_- + j_+)/2$ violated $|2/j - 2/j_{\mathrm{mid}}| \le 1/j_- - 1/j_+$ at $j = j_-$ by $\approx 3.6 \times 10^{-18}$ due to strict convexity of $t \mapsto 2/t$.
   - *Fix*: Replaced $2/j_{\mathrm{mid}}$ with the exact reciprocal midpoint $j_-^{-1} + j_+^{-1}$ and half-width $\delta_\mu = j_-^{-1} - j_+^{-1}$ in `PROOF.md`, `generate_certificate.py`, `verify_c114a_v1.py`, and `verify_c114a_v2.py`, and regenerated `certificates/cert_c114a_record.json`. Since $2/j_+ \le 2/j \le 2/j_-$, $|2/j - (j_-^{-1} + j_+^{-1})| \le j_-^{-1} - j_+^{-1}$ holds identically for all $j \in [j_-, j_+]$.

2. **CRITICAL-2 (Missing non-negativity guard on $\bar{V}_s$ and auxiliary caps) — RESOLVED**:
   - *Finding*: Both verifiers multiplied `Vs_cap * e_def` without explicitly enforcing `Vs_cap >= 0`.
   - *Fix*: Added explicit non-negativity checks rejecting `Vs_cap < 0`, `L1_cap < 0`, `L2h_cap < 0`, `E1_cap < 0`, and `drop_cap < 0` in both V1 and V2, and documented $\bar{V}_s \ge 0$ in `PROOF.md`.

3. **MODERATE-1 ($\mu_*$ documentation drift) — RESOLVED**:
   - *Fix*: Updated `PROOF.md` to state $\mu_* = 5951/10000$, matching `certificates/cert_c114a_record.json`.

4. **MODERATE-2 (Section 3.1 cutoff bound monotonicity step) — RESOLVED**:
   - *Fix*: Made the Section 3.1 cutoff bound unconditional by applying $a(s) \le A_i e^{-b(s)} \le A_i e^{-b_-(r, s/T_i)} \le A_i(1 - b_- + \tfrac{1}{2}b_-^2)$ directly inside the integral (where $1 - w + w^2/2 \ge 1/2 > 0$ and $1 - w/2 + w^2/6 \ge 5/8 > 0$ unconditionally for all $\delta > 0$).

5. **MODERATE-3 (Tamper suite specificity & coverage) — RESOLVED**:
   - *Fix*: Upgraded `test_c114a_suite.py` to 20 surgical dual-rejected tamper tests with exact diagnostic substring assertions for both V1 and V2, adding dedicated tests for the final contradiction check (test 19) and `Vs_cap < 0` (test 20), and tightening tests 01, 02, 04, 05, 06 so every tamper hits its exact intended check.

6. **MINOR-1 (Zero-float runtime & hardened AST audit) — RESOLVED**:
   - *Fix*: Replaced `time.monotonic()` with `time.monotonic_ns() // 1_000_000`, added `parse_float` rejection to `json.load()` in both V1 and V2 (rejecting any floating-point token anywhere in the JSON file), and hardened `audit_verifiers_ast.py` to ban `ast.Pow` (`**`), `ast.AugAssign` with `Div`/`Pow`, and `complex` literals.

7. **MINOR-2 (Proof completeness & polish) — RESOLVED**:
   - *Fix*: Removed scratch comment from V1; updated summary decimal bounds in `PROOF.md` (`m(1) > 0.40339932`, `T35 < 0.37395405`, margin `> 1.012e-3`); added References section, explicit Clauses A & B for `tau_cap`, $H_i \ge 1$ justification, and the superharmonicity/strong minimum principle explanation for the hole loss term.

---

## Round 2 Post-Fix Re-Audit & Mechanical Verification

All 7 fixes were independently re-audited in the updated package and re-executed under `python3 -B -O -I -S -W error`:

- `audit_verifiers_ast.py`: **PASS** (`verify_c114a_v1.py`: 0 violations, 40 top-level defs; `verify_c114a_v2.py` with `fractions` banned: 0 violations, 46 top-level defs; 0 shared non-`main` top-level defs).
- `verify_c114a_v1.py certificates/cert_c114a_record.json`: **PASS** (`certified_deficit = 1/200`, `certified_pl_upper < 34410099/50000000`, `margin_exact_gt_0 = 1012e-6`, `179` Bernstein leaves across `40` polynomial checks, ~`63 ms`).
- `verify_c114a_v2.py certificates/cert_c114a_record.json`: **PASS** (`certified_deficit = 1/200`, `certified_pl_upper < 34410099/50000000`, `margin_exact_gt_0 = 1012e-6`, `654` Taylor boxes across `40` polynomial checks, ~`516 ms`).
- `test_c114a_suite.py`: **PASS** (`1` AST audit + `1` positive control + `20/20` surgical dual-rejected negative controls, plus an extra in-memory JSON float-injection test rejected by both V1 and V2).
- Hygiene & privacy audit: 0 local paths, 0 personal identifiers, 0 secrets, 0 CRLF bytes across all package files.

## Final Verdict

**ACCEPT** — Mathematically sound, algorithmically orthogonal, zero-float certified, and ready for public timestamping and upstream submission (marked `*` pending independent third-party human review).
