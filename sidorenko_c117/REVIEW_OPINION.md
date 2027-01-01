# Independent Adversarial Review Opinion — $C_{117}$ (`sidorenko_c117`)

- **Reviewer Role**: Independent new-session adversarial technical audit (per project charter external-submission gate).
- **Target Bundle**: `READY_TO_SUBMIT/sidorenko_c117/` (Reverse Sidorenko constant $\kappa$ for linear extensions of 2D posets, `teorth/optimizationproblems` problem `C_{117}`).
- **Live SOTA Check (2026-12-31)**: Verified against `teorth/optimizationproblems` (`1.123 (1.1426*)`) and Benoit Vignali's Dec 17, 2026 preprint (`hexagonmath.org/2612.03433v1`, $\kappa > 1.1426$ via $n=293, W=19$ lattice disc + $N^3$). Our bundle strictly surpasses `1.1426*` across all certified tiers, including on the identical $N^3$ outer boost (`1.143819466291630`) with smaller base size ($n=280, W=18$) and up to `1.145886856897885` under `4x4[-60,+220] -> 3x3[-220,+750] -> N4`.

---

## 1. Line-by-Line Mathematical & Implementation Audit

### A. 2D Poset Realization, Self-Conjugacy & Dual Symmetry (`Poset2D.cs`, `verify_sidorenko.py`)
- **Verified**: $L_1 = (u\text{ ASC}, v\text{ ASC})$ and $L_2 = (v\text{ ASC}, u\text{ DESC})$ are strict linear orders on distinct integer pairs $(u, v) \in \mathbb{Z}^2$; their intersection $P = L_1 \cap L_2$ has $(u_1, v_1) <_P (u_2, v_2) \iff (u_1 \le u_2 \land v_1 < v_2)$ and conjugate $\overline{P} = L_1 \cap L_2^{\text{rev}}$ has $(u_1 < u_2 \land v_1 \ge v_2)$.
- **Verified**: Both C# (`Poset2D` constructor) and Python (`verify_2d_poset_and_self_conjugacy`) explicitly verify bijection and all $O(n^2)$ order pairs for $\phi(u, v) = (-v, u): \overline{P} \xrightarrow{\sim} P$, ensuring $e(P) = e(\overline{P})$ unconditionally without relying on generator assumptions.
- **Verified**: 180° dual involution $\tau(u, v) = (2c_u - u, 2c_v - v)$ is exhaustively checked on all $n^2$ ordered pairs before enabling MITM contraction. `ComputeDualIdealKey96` binary-searches the exact prefix height of $J = \tau(P \setminus I)$ on each Dilworth chain; bit 31 of `Hi` is reserved (`chainsInHi = 31 / bpc`) so keys can never collide with the `uint.MaxValue` empty-slot sentinel.

### B. Pure-Integer Round-Down Arithmetic (`CertLow`, `CertLow32`, `CertWide`)
- **Verified**: Zero floating-point instructions appear in any DP accumulation or MITM contraction.
- **Verified**: Shift-count guards (`diff >= 53` for 52-bit `CertLow`, `diff >= 49` for 48-bit `CertWide`, `diff >= 22` for 21-bit `CertLow32`) prevent C# `ulong >> int` modulo-64 shift wrap-around. All renormalization shifts are unsigned right shifts (`>>`), strictly implementing floor division and preserving $\text{Val}(\text{Add}(a,b)) \le \text{Val}(a) + \text{Val}(b)$ and $\text{Val}(\text{Mul}(a,b)) \le \text{Val}(a)\cdot\text{Val}(b)$. Exponent overflows throw `OverflowException`.
- **Verified**: Note on `CertWide` 16-bit exponent ceiling (`65535`): At $n = 4480$, $W(3\times 3, 4480)$ reaches exponent `63838 < 65535`, safely below overflow (and overflow is guarded by an explicit `throw`).

### C. Wreath-Product Outer Substitutions (`OuterBoost.cs`, `verify_sidorenko.py`)
- **Verified**: For any $r \times r$ balanced grid $G_r = \{0, \dots, r-1\}^2$, $G_r$ is 90° self-conjugate ($W(G_r, n) = W(\overline{G_r}, n)$) and the staircase constraint $a_j \ge \lfloor(a_k - 1)/n\rfloor n$ for $j < k, a_k > 0$ is exact. Restricting relative chain gaps to $-\text{lo} \le a_k - a_{k+1} \le \text{hi}$ counts a strict subset of valid linear extensions, guaranteeing $\underline{W}_{\text{band}}(G_r, n) \le W(G_r, n)$.
- **Verified**: Cross-checked against direct brute-force / exact wreath products $N[A_2]$, $(2\times 3)[A_2]$, $(3\times 3)[C_1]$, $(3\times 3)[A_2]$, $(4\times 4)[C_1]$, and $(5\times 5)[C_1]$, plus bit-for-bit agreement between sequential `d`-loop and 32-thread `t`-layer parallel `4x4` DP and exact agreement between C# `CertWide` and Python NumPy `uint64` DP.

### D. Interval Arithmetic & Exact Integer Power Certification (`verify_sidorenko.py`)
- **Verified**: `int_ln_bounds` computes `Decimal.ln()` at 95-digit precision and pads outward by `1e-70` (23 orders of magnitude above rounding error). Base $\kappa_0$ is additionally verified by a direct exact integer power inequality $e(P)\,e(\overline{P})\cdot 10^{12n} > n!\cdot P_0^n$, and every outer boost step asserts the exact integer inequality $W^2 (n!)^m > (mn)!$.

---

## 2. Issues Identified & Resolved During Adversarial Review

1. **Cosmetic Self-Test Label Bug (Fixed)**: In `solver/Program.cs` line 98, the test case `MakeHalfDisc(18)` was labeled `HalfDisc 4R2=18 (n=12)` even though $4R^2 = 18$ contains $n = 16$ half-integer lattice points. Corrected to `(n=16)`. No mathematical result was affected.
2. **Strengthened Outer-Boost Verification & Convergence Check (Upgraded)**:
   - Added 32-thread lock-free `t`-layer parallel `3x3`, `4x4`, and `5x5` band DP in `OuterBoost.cs` plus `--chain` and vectorized NumPy `uint64` `3x3` band DP in `verify_sidorenko.py`.
   - Verified `4x4` band convergence at $n=280$: `[-22,+68]` $\to 1.145160435$, `[-38,+124]` $\to 1.145493907$, `[-60,+220]` $\to 1.145500087$ (within $6\times 10^{-6}$ of saturation).
   - Tested `5x5[-16,+56]` at $n=280$ (`1.144998723`, 152.6s), confirming narrow-band `5x5` trails wide-band `4x4`.
   - Replaced post-`4x4` $N^2$ with `3x3(band) -> N4`, lifting the certified bound from `1.145749880773` to **`1.145886856897885`** (`4x4[-60,+220] -> 3x3[-220,+750] -> N4`, final $N=161{,}280$), and independently cross-verifying the chained `4x4 -> 3x3 -> N4` pipeline in pure-integer Python.
3. **Explicit Trust-Boundary Transparency (Checked)**: For the largest base poset ($n=280$, `366.4M` peak DP states, ~23 min in C#), `verify_sidorenko.py` independently certifies the 2D poset, 90° self-conjugacy, outer boosts, and final integer inequalities from the JSON certificate without re-running the 23-minute base DP, while smaller certificates ($n \le 45$) are directly re-checked via `--recheck-dp` and the full C# solver source is included for end-to-end reproduction. This trust boundary is standard and accurately stated in `SUBMISSION_NOTE.md`.
4. **Privacy & Hygiene Check (Passed)**: Confirmed zero local private paths, credentials, or personal metadata in `SUBMISSION_NOTE.md`, `solver/`, `tests/`, or `certificates/`. AI-assistance disclosure is explicit and accurate.

---

## 3. Verdict

**PASS — APPROVED FOR `READY_TO_SUBMIT`.** All 12 C# self-tests, 5 independent Python verifier unit tests, and multi-tier zero-float certificate verifications pass with exit code `0`. No fatal logical, arithmetic, or engineering defects remain.
