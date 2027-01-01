# Independent Mathematical & Software Referee Opinion (Final Sign-Off)

**Overall Verdict:** `APPROVED`  
**Audit Scope:** Round 2 final sign-off re-audit of the 81-block expanded $\mathcal{F}_6$ flag-algebra proof, standalone zero-float exact rational verifier, unit/negative-control test suite, and champion certificate for the Caccetta–Häggkvist directed-triangle constant $C_{96}$.

**Audited Artifacts (relative repository paths):**
- `MATH_PROOF_81BLK.md`
- `verify_c96a.py`
- `tests/test_verify_c96a.py`
- `data/f6_basis_graphs.json.gz`
- `certificates/c96a_81blk_record.json.gz`

---

## 1. Executive Summary

Following a two-round adversarial audit (Round 1 full first-principles audit identifying 4 major verifier/test-hygiene defects and minor hardening items; Round 2 line-by-line verification of all remediations plus an isolated pure-stdlib exact rational replay of the champion certificate), **all Round 1 findings have been completely resolved with zero remaining mathematical, combinatorial, or software soundness defects**.

The exact rational certificate `certificates/c96a_81blk_record.json.gz` rigorously proves, with zero floating-point arithmetic and zero numerical tolerance:
$$C_{96} \le \frac{6580147289457797623425983}{19454758913454740369275625} \approx 0.338228158916 < \frac{1691141}{5000000} = 0.33822820.$$
Consequently, every finite simple oriented graph $D$ on $n \ge 1$ vertices with minimum out-degree $\delta^+(D) \ge \frac{1691141}{5000000}\,n$ contains a directed triangle $C_3$. This strictly improves the prior benchmark $0.338229 = \frac{338229}{1000000}$.

---

## 2. Verification of Round 1 Remediation Items

| Item | Round 1 Finding | Round 2 Verification | Status |
|---|---|---|---|
| **MAJOR-1** | `NC2` subtracted $10^{-6}$ from `c*` instead of `max_root`, risking false crashes on valid certificates with safety margin $> 10^{-6}$. | `verify_c96a.py` stores `cert["max_root"] = max_root` and sets `nc2_frac = c0["max_root"] - Fraction(1, 1000000)` before calling `verify_final_inequalities`. | **CLOSED (PASS)** |
| **MAJOR-2** | Missing structural assertions on `t3`/`t4` `sigma` ordering, `t4_sink_idx` computed from `F4_reps` rather than `t4_bases`, unchecked `WSOS_SPECS` edge/sink preconditions, and unchecked basis-size offsets. | `verify_c96a.py` explicitly verifies all rooted basis sizes (`3, 14, 105, 1429, 8, 89, 1621, 109`), `len(t3_bases) == 6`, `len(t4_bases) == 32`, `len(t3_2_F4) == 22`, `len(t3_5_F4) == 20`, `t3_2`/`t3_5` sink vertex `2` and `F5` presence, `t4_bases[t][0] == F4_reps[t]` for all 32 types, `t4_sink_idx` computed directly from `t4_bases[t][0]` with `len == 6`, and loops over all 44 `WSOS_SPECS` asserting sink existence (`wkind=0`), exact directed edge `(sig3[wa] >> wb) & 1 == 1` (`wkind=2`), and valid parameter ranges (`wkind=1,3,4`). | **CLOSED (PASS)** |
| **MAJOR-3** | Stale `G8^iter` comment and inaccurate claim that `iter-G5` satisfies Property (2) for all subsets $X$. | Stale comments removed; `verify_c96a.py` accurately distinguishes `iter-C4` ($c=1/3$) and `G8^wt` ($c=1/4$) (satisfying Property (2) for all $X$) from `iter-G5` ($c=1/4$, violating Property (2) for $X = V \setminus \{4\}$ while satisfying out-regularity, CKLS, and all $\le 3$-root induction sets $U$ in the 81-block system). | **CLOSED (PASS)** |
| **MAJOR-4** | `NC4`, `NC5`, and `NC6` were tautological inline assertions rather than calls to verifier functions. | `validate_linear_and_cones`, `validate_cert_payload`, and `verify_final_inequalities` factored out and genuinely exercised in all 6 negative controls (`NC1`–`NC6`) on mutated payloads/arrays, asserting `AssertionError` on every fault class. | **CLOSED (PASS)** |
| **Minor Hardening** | Import denylist in AST audit; `/=` and `**`/`pow` unchecked; JSON float/NaN parse hooks missing; `D_L > 0` / positive denominators / `list`/`dict` guards; bare `else` on `wkind=4`; dead code & stale comments. | Strict stdlib allowlist (`ast, gzip, inspect, itertools, json, os, sys, fractions`), `ast.Div` & `ast.Pow` banned on both `BinOp` and `AugAssign`, `pow()` banned (exact `int_pow` binary exponentiation), `_reject_json_float` wired to `parse_float` & `parse_constant` on both `json.load` calls, `D_L > 0`, `c[1] > 0`, `beta[1] > 0`, `isinstance(..., list/dict)` guards, explicit `elif wkind == 4: ... else: raise AssertionError`, `_check(len(all_roots) > 0)`, and stale comments/dead code cleaned. | **CLOSED (PASS)** |
| **Proof Polish** | Self-containedness notes in `MATH_PROOF_81BLK.md`. | Added $|V(D)| \ge 1$, $C_{96} \ge 1/3 > 0$, uniform $-\varepsilon_k |V(D_k)|$ error and $|R_\sigma| \le 5 = O(1)$ root-exclusion justification in the Universal Partition Lemma, plus standalone Section 2.5 deriving `ind4_q`/`t4_sink`/`p5`, `cond3`, and `[CKLS2015]` AM-GM cones (including the $U = \emptyset$ sink fallback). | **CLOSED (PASS)** |

---

## 3. Section-by-Section Final Audit Verdict

1. **Mathematical Proof (`MATH_PROOF_81BLK.md`) — `PASS`**
   - Extremal reduction, uniform out-regularity ($\max_v |d^+(v)/|V| - c| \le \varepsilon_k \to 0$), universal induced-subgraph bound $\delta^+(D_k[U]) \le c|U|$, and `[CKLS2015]` ($\beta = 1077/1250 = 0.8616$, $\delta^+(H)^2 \le \beta \cdot 2\bar{m}(H)$) are rigorous.
   - Universal Partition Lemma and all 5 WSOS weight families (`flam` + `lam_33_flam`, `fbeta`, `fsig`, `fcup2`, `fcup3`) are airtight, including unconditional nonemptiness of $U$ for `flam`/`fcup2`/`fcup3`, disjointness $U \cap N = \emptyset$, absence of $U \to N$ arcs, and the $U = \emptyset$ sink fallback for `fbeta`/`fsig`.
   - Section 2.5 completely and accurately covers order-4/order-5 sink linear inductions (`ind4_q`, `t4_sink`, `p5`), conditional induction (`cond3`), and the 242 `[CKLS2015]` AM-GM cones ($p\beta + wX - \mu Y \ge -\mu\varepsilon_k$ when $4pw \ge \mu^2$ and $\beta X \ge \max(0, Y - \varepsilon_k)^2$, including the $U = \emptyset$ sink fallback).
   - Global affine monotonicity ($F''(c, H_h) \equiv 0$, $F(c^*, H_h) < 0$, $F'(c^*, H_h) \le 0$ for all 6,583 $H_h \in \mathcal{F}_6$) rigorously proves $C_{96} < c^*$ and the finite-$n$ theorem for every $n \ge 1$.

2. **Standalone Exact Verifier (`verify_c96a.py`) — `PASS`**
   - Zero-float AST self-audit enforces pure-integer/`Fraction` execution with strict stdlib allowlist and zero `/`, `/=`, `**`, `**=`, `pow()`, `float`, `complex`, or JSON floats/`NaN`/`Infinity`.
   - Basis re-enumeration (`canon_flag`, `enumerate_flags_inductive`, `verify_basis_bijection`), `M_5to6` chain-rule lift ($120 \times 6 = 720$), all $\mathcal{F}_5$ and $\mathcal{F}_6$ combinatorial multiplicities over $720 = 6!$, common denominator `720 * D * b_den`, and exact rational $LDL^T$ + Sylvester positive-definiteness (`verify_cholesky_ldlt_sylvester`) are exact.

3. **Test Suite (`tests/test_verify_c96a.py`) — `PASS`**
   - All 7 tests audited line by line; all pure in-memory unit/hostile-input tests and isolated subprocess replay tests pass, covering AST zero-float audit, champion threshold beating $338229/1000000$, tampered Cholesky factors, JSON float/`NaN`/`Infinity` rejection, and 9 payload-tampering classes.

4. **Champion Certificate Inspection & Independent Replay (`certificates/c96a_81blk_record.json.gz`) — `PASS`**
   - **JSON integrity:** Uncompressed size `848,769` bytes (`392,234` bytes gzipped); `0` floats/`NaN`/`Infinity` anywhere in JSON (confirmed both by regex scan and `parse_float`/`parse_constant` rejection during replay).
   - **Header & structure:** `format = "f6_monotone_ckls_exact_rational_v1"`, `c = [1691141, 5000000]` ($0.33822820$), `beta = [1077, 1250]` ($0.8616$), `D_L = 10^10`, `D = 10^20`, `monotone_affine_all_c_ge_cstar = true`.
   - **Active dual components:**
     - **78 active PSD blocks** (all strictly PD via exact rational $LDL^T$ + Sylvester): `35` `L_f6_sos` + `1` `L_f5_lam` ($14 \times 14$) + `42` active `L_f6_wsos` spanning all 5 WSOS families: `fsig` (2/2), `fbeta` (8/8), `flam` (14/14), `lam_33_flam` (1/1), `fcup2` (12/14), `fcup3` (5/6).
     - `1,429` out-regularity equations (`out_reg_b`), `4,207` active `lin_f6_nz`, `617` active `lin_f5_nz`, and `242` active CKLS AM-GM cones (`236` `ckls_g2` + `6` `ckls_g3`).
   - **Independent Isolated Replay (`python -B -O -I -S verify_c96a.py certificates/c96a_81blk_record.json.gz`):** Exit code `0`:
     - `[0/6]` AST zero-float self-audit: **PASS (0 violations)**
     - `[1/6]` All basis bijections (`|F6|=6583`, `|F5|=317`, 32 `t4`, 6 `t3`, `lam`, `beta`, `ne`): **PASS**
     - `[5/6]` All **78 PSD blocks** passed exact $LDL^T$ + Sylvester PD; all **242 CKLS cones** passed exact integer $4pw \ge \mu^2$
     - `[6/6]` Adversarial out-regularity (`1,429` eqs == `0` exact): `iter-C4` **PASS**, `G8^wt` **PASS**, `iter-G5` **PASS**
     - `[6/6]` Adversarial certificate evaluations:
       - `iter-C4` ($c=1/3$): $F(1/3, r) = 0.0007 \ge 0$, $F(c^*, r) < 0$
       - `G8^wt` ($c=1/4$): $F(1/4, r) = 0.0551 \ge 0$, $F(c^*, r) < 0$
       - `iter-G5` ($c=1/4$): $F(1/4, r) = 0.0377 \ge 0$, $F(c^*, r) < 0$
     - `[6/6]` Exact max root across all 6,583 graphs: `6580147289457797623425983/19454758913454740369275625` ($\approx 0.338228158916$) at `H_5502` $< 1691141/5000000$
     - `[6/6]` All 6,583 graphs satisfy $F(c^*, H_h) < 0$ (`0` violations; min `-0.7374`, max at `H_4963`), $F'(c^*, H_h) \le 0$ (`0` violations; max `-0.00561015` at `H_4963`), and $F''(c, H_h) \equiv 0$
     - Planted-error negative controls `NC1`–`NC6`: **6/6 rejected**

---

## 4. Final Sign-Off

**Status:** `APPROVED` for sealing and publication. No blocking or non-blocking defects remain.
