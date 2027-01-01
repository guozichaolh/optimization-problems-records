# Submission Note — Problem 96 ($C_{96}$: Caccetta–Häggkvist Directed Triangle Constant)

## Claimed New Upper Bound

$$C_{96} < \frac{1691141}{5000000} = 0.3382282$$

with exact certified maximum root over all $6{,}583$ unlabelled $6$-vertex $C_3$-free oriented graphs:

$$c_{\max} = \frac{6580147289457797623425983}{19454758913454740369275625} \approx 0.338228158916 \quad (\text{attained at } H_{5502}).$$

Because the flag-algebra proof is **globally affine-monotone** ($F''(c, H_h) \equiv 0$, $F(c^*, H_h) < 0$, and $F'(c^*, H_h) \le 0$ for all $6{,}583$ graphs $H_h \in \mathcal{F}_6$, with $\max_h F'(c^*, H_h) \approx -0.00561015$ at $H_{4963}$), no interval bootstrapping is needed: $F(c, H_h) < 0$ holds for **all** $c \ge 1691141/5000000$, hence every finite simple oriented graph $D$ on $n \ge 1$ vertices with $\delta^+(D) \ge \frac{1691141}{5000000} n$ contains a directed triangle $C_3$.

## Comparison to Current Literature (`teorth/optimizationproblems`, verified 2027-01-01)

| Bound | Reference | Feedback Arc Set Hypothesis | Architecture & Exact Max Root |
| :--- | :--- | :--- | :--- |
| `0.3465` | `[HKN2017]` (published) | `[CSS2008]` ($\beta = 1$) | Order-4 ($\mathcal{F}_4$, 32 graphs) |
| `0.3385*` | `[Xia2026b]` | `[CKLS2015]` ($\beta = 1077/1250 = 0.8616$) | Order-6 ($\mathcal{F}_6$, 43 PSD blocks: 35 SOS + 1 $\mathcal{F}_5^\lambda$ + 7 WSOS) |
| `0.338229*` | `[Kamieth2026-96a]` | `[CKLS2015]` ($\beta = 1077/1250 = 0.8616$) | Order-6 ($\mathcal{F}_6$, 43 PSD blocks), max root `0.3382289310` at $H_{5858}$ |
| **`< 1691141/5000000 = 0.3382282*`** | **This package** | **`[CKLS2015]` ($\beta = 1077/1250 = 0.8616$)** | **Order-6 ($\mathcal{F}_6$, 81-block expanded WSOS architecture, 78 active PSD blocks), max root `0.338228158916` at $H_{5502}$** |

This bound strictly improves on `[Kamieth2026-96a]` (`338229/1000000`) by $-8.0 \times 10^{-7}$ in the headline rational bound (and $-7.721 \times 10^{-7}$ in the exact maximum root) while using **only** the peer-reviewed published feedback arc set bound $\beta = 1077/1250 = 0.8616$ of `[CKLS2015]` (relying on zero unrefereed preprints) and maintaining a $71\times$ stronger global monotone slope margin ($\max_h B(H_h) \approx -0.005610$).

## Mathematical & Algorithmic Summary
1. **81-Block Expanded Order-6 Volec WSOS Architecture** (preserving the exact `data/f6_basis_graphs.json.gz` basis ordering and exact global affine linearity $F''(c) \equiv 0$; full proof in `MATH_PROOF_81BLK.md`):
   - Retains all $35$ $\mathcal{F}_6$ SOS blocks, $1$ $\mathcal{F}_5^\lambda$ SOS block, $7$ original `[Xia2026b]` WSOS blocks (`2 fsig` + `5 fbeta`), $1{,}429$ out-regularity equations, $4{,}549$ $\mathcal{F}_6$ + $986$ $\mathcal{F}_5$ linear induction inequalities, and $242$ `[CKLS2015]` AM–GM second-order cones.
   - Introduces **38 genuinely independent, full-dimension, symmetry-distinct order-6 Volec WSOS blocks** across four new families:
     - **3 omitted directed-edge intersection blocks** (`fbeta`: `t3_1_fbeta_1to2`, `t3_5_fbeta_0to1`, `t3_5_fbeta_1to2`) completing all 8 symmetry-distinct directed edges across `t3_0..5` (all 3/3 active);
     - **14 single-root pointwise induction blocks** (`flam`: $U = N^+(u) \neq \emptyset$ unconditionally, $N = N^-(u)$) across `t3_0..5` (all 14/14 active);
     - **1 order-6 1-root $\lambda$ WSOS block** (`lam_33_flam`, $14 \times 14$: $\llbracket (v^T \mathcal{F}_3^\lambda)^2 \cdot f(\lambda_{r_0}) \rrbracket_\lambda \ge 0$, active);
     - **20 union-of-out-neighborhoods induction blocks** (`14 fcup2` pair + `6 fcup3` triple blocks across `t3_0..5`, using $U = \bigcup_{r \in S} N^+(r) \neq \emptyset$ unconditionally and $N = \bigcap_{r \in S} N^-(r)$, with 17/20 active in the champion certificate).
2. **Exact Zero-Float Verification (`verify_c96a.py`)**:
   - 100% pure Python 3 standard library (`python3 -B -O -I -S verify_c96a.py certificates/c96a_81blk_record.json.gz`), completing in ~33 seconds.
   - Built-in AST zero-float self-audit enforces a strict stdlib import allowlist (`ast, gzip, inspect, itertools, json, os, sys, fractions`) and bans all `float`/`complex` literals or calls, `/`, `/=`, `**`, `**=`, `pow()`, and JSON floats/`NaN`/`Infinity` (`parse_float`/`parse_constant` rejection).
   - Re-enumerates all $6{,}583$ graphs in $\mathcal{F}_6$ and every rooted flag basis from scratch, verifies all $78$ active PSD blocks ($35$ SOS + $1$ $\mathcal{F}_5^\lambda$ + $42$ WSOS) via exact rational $LDL^T$ factorization and Sylvester leading principal minors ($D_L = 10^{10}$, $D = 10^{20}$), verifies all $242$ active `[CKLS2015]` AM–GM cones ($4pw \ge \mu^2$), passes exact evaluation on three adversarial triangle-free out-regular graphons (`iter-C4`, `G8^wt`, `iter-G5`), and rejects all $6/6$ planted-error negative controls via real validator calls.

## Package Contents & SHA-256 Checksums (LF-normalized bytes)
- `verify_c96a.py` — `813202af884df8ed16d120f3a96ce41d2effef6bbe8814291b3e0b8bf6e123d6`
- `data/f6_basis_graphs.json.gz` — `6ae33dffdedb2f21d28abc1be6a9cbde1daa0b4c0025854c44a5de848a796967`
- `certificates/c96a_81blk_record.json.gz` — `b4b4cb79db972dd8d0a62d429aa64ebfb748fe295d2e04106f04fd98a433f9e6` (`383.0 KB` gzipped JSON)
- `tests/test_verify_c96a.py` — `935ed74e3744cc4cd928030c1e59b0fd8bd3a44f119a1ff4126163d71294dd2d`
- `MATH_PROOF_81BLK.md` — `eae4b1e8e44a980d6e12c5ac1538ff0adb3d27ac163309838e3c001cee99e0ac`
- `REVIEW_OPINION.md` — `5367f219f5400ab0d5378a15b1b5251b4bd17671ca4d13b437af998eb64beb70`
- `VERIFICATION_LOG.txt` — `113d7cde171a4b2b0bfb70dd810735a8a1b46c55b843b7c16ddcb13863947c84`

## AI Assistance Disclosure
Prepared with AI assistance (mathematical derivation of the expanded 81-block Volec WSOS families, spectral column-generation SDP optimization and exact rational quantization, zero-float pure-stdlib verifier hardening, adversarial unit testing, and multi-round automated audit). A human mathematician has not independently audited every line of the proof or verifier; marked `*` pending independent human review and third-party replay.
