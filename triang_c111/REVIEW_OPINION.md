# Adversarial Technical Review Opinion — `triang_c111` ($C_{111} > 9.083096588634722$)

## Scope of Audit
Line-by-line mathematical and software audit of `cs/C111Certifier/Program.cs`, `verify_c111.py`, `certificates/c111_k64_world_record.json`, and `tests/test_verify_c111.py`.

## Audit Checklist
1. **Zero-Float Discipline**:
   - `verify_c111.py` enforces a Python AST self-audit rejecting any `float` literal, `float()` call, or `/` true-division operator. PASS.
   - `cs/C111Certifier/Program.cs` passes static regex audit (after comment stripping) for zero `float`, `double`, `decimal`, `Math.Exp`, `Math.Log`, and `Math.Sqrt` tokens. PASS.
2. **Exactness of 1D Tilted Star Identity**:
   - Verified symbolically and empirically bit-for-bit against exact `BigInteger` 2D Pascal DP (`PolyStarBig` / `poly_star_int`) across all coefficients of $K_1\dots K_8$. PASS.
3. **Direction of Every Rounding / Bounding Step**:
   - `StepMul`: floor right-shift (`shPre`, `RescaleFloor128`) and exact endpoint minimum over block $I_K$ (`min(h*cPrev, (h-1)*cCur + cPrev)`). Strictly monotone lower bound. PASS.
   - `StepStar` (`h == 1`): `cbLo[r]` rounds DOWN and `cbUp[r]` rounds UP from exact `1/2` at $r=0$; left step uses `cbUp` + ceiling recurrence; right step subtracts `cbLo` + floor recurrence, capped by rational Hoeffding upper bound `ExpNegUpperScaled`. Resulting `tUnit[R]` is a strict upper bound on $T_g[R]$. PASS.
   - `StepStar` (`h >= 2`): left-band central-binomial bound $\frac{1}{2} + \frac{r^*-j+1}{\sqrt{2\pi(r^*+j)}}$ checked algebraically for both even ($d=2m$) and odd ($d=2m+1$, since $8m(m+1)^2 - (2m+1)^3 = 4m^2 + 2m - 1 > 0$ for all $m \ge 1$); right-neighbor $J=R+1$ uses exact Wallis negative-binomial tail $\sum_{j \ge r^*+2} F(r^*, j) = \frac{r^*+1}{2} 2^{-2r^*} \binom{2r^*}{r^*} < \frac{r^*+1}{2\sqrt{\pi r^*}}$; far-right $J \ge R+2$ uses 4-term Taylor rational Hoeffding with floor squarings and ceiling reciprocal. PASS.
   - `RescaleCeil128(tUnit, 52)` rounds UP before exact 3-prime 60-bit NTT cross-correlation (`P1*P2*P3 > 2^179`, runtime `UInt128` overflow assertions). Subtracting upper-bounded `t3` from lower-bounded `t1 + t2/2` preserves strict monotonicity. PASS.
   - `TrimTail`, `CoarsenBy2`: strictly monotone lower bounds. PASS.
   - `VerifyPowerLowerBound`: 256-bit repeated squaring rounds `R` UP at every squaring so $R \cdot 2^F \ge (B_{\text{num}}/B_{\text{den}})^{2^s}$; strict inequality $P \cdot 2^E > R \cdot 2^F$ certifies $V > (B_{\text{num}}/B_{\text{den}})^{2^s}$. PASS.
4. **Independent Cross-Verification & Negative Controls**:
   - C# `C111Certifier` and pure-Python `verify_c111.py` agree to all 12 decimal places on $K_{15}$ (`9.083034913221`).
   - Exact positive controls reproduced: $K_2$, $K_3$ (explicit integer coordinates), $K_{10}$ (exact BigInt + NTT), $K_{21}$ (`9.083095624857036`), $K_{22}$ (`9.083096046340831`).
   - All 20/20 unit tests (including 9 hostile negative controls) pass with exit code 0.

## Verdict
**APPROVED FOR `READY_TO_SUBMIT` ARCHIVAL.** No mathematical gaps, no floating-point dependencies, and no local path or privacy leaks detected.
