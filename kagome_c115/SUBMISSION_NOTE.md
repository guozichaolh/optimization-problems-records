# Submission Note — Problem 115 ($C_{115} = p_c(\text{Kagome})$: Bond Percolation Critical Probability)

## Certified Dual-Sided Bounds

$$0.5243738 \le C_{115} = p_c(K) \le 0.5244703 \qquad (\text{interval width } 0.0000965 < 10^{-4})$$

## Comparison to Literature (`teorth/optimizationproblems`, checked 2027-01-01)

| Lower Bound | Upper Bound | Width | Reference | Patch / Method |
| ---: | ---: | ---: | :--- | :--- |
| `0.522372` | `0.526305` | `0.003933` | [Wierman2003] / [ScullardZiff] | Classical star-triangle |
| `0.524352` | `0.524485` | `0.000133` | [Pan2026-115a] | Martini star-triangle |
| **`0.5243738`** | **`0.5244703`** | **`0.0000965`** | **This package (archived timestamp)** | **22-cell `6hex_tri` + `M14` hub + full-degree weights** |

Relative to `[Pan2026-115a]` (`[0.524352, 0.524485]`), this package raises the lower bound by $+2.18 \times 10^{-5}$, lowers the upper bound by $-1.47 \times 10^{-5}$, and narrows the total interval width by $27.4\%$, breaking the $10^{-4}$ barrier.

> **Upstream Status Note (2027-01-01)**: Prior to opening an upstream PR, live inspection of `teorth/optimizationproblems` open PRs showed that PR #1749 (`(0.52438225, 0.52442750)*`) and PR #1767 (`(0.524383*, 0.524426*)`) already surpass this interval. Accordingly, no upstream PR is opened for this version; this package is published strictly as an independent, self-contained, zero-float certified public timestamp archive (`PUBLISHED_ONLY`).

## Method Summary
1. **22-Cell `6hex_tri` Patch & `M14` Universal Hub**: Uses the 22-cell `6hex_tri` honeycomb patch (10 A-cells, 12 B-cells, 12 boundary ports, $D_3$ symmetry of order 6 yielding 648,906 boundary-word orbits) with all subpatch-isometry overlap classes (`M14`, `M8`, `M7`, `M3`) factored through the 14-cell `M14` hub.
2. **Full Degree-Matched Homogeneous Weights**: Allows each subpatch $T \subseteq M_{14}$ to carry homogeneous $(X, Y)$ polynomial weights up to degree $\text{weight\_deg} + n_A(T) - 1$ without increasing the final degree-19 Bernstein basis size, while preserving exact algebraic invariance under $(X+Y)$ elevation.
3. **Zero-Float Certification (`verify_c115.py` & `C115Verifier`)**:
   - `verify_c115.py` (pure Python 3 stdlib, AST-audited zero-float) and `Verifier.cs` (exact `BigInteger`) cross-verify both `3hex` baseline certificates bit-for-bit across 364+ digits.
   - `IntervalVerifier.cs` (zero-float directed-rounding `Int128` at $2^{96}$ scale with `checked` overflow guards) certifies all 648,906 $D_3$ orbits $\times$ 20 Bernstein degrees strictly positive for both `c115_6hex_L_5243738.json` (`47,368` entries, `min_lo = 396154820740647033762 > 0`) and `c115_6hex_U_5244703.json` (`51,968` entries, `min_lo = 1343286965275743481290 > 0`).

## Reproducibility Commands
```bash
# Build zero-float C# verifier (.NET 10)
dotnet build cs/C115Verifier/C115Verifier.csproj -c Release

# Replay both 6hex_tri champion certificates (~10s each)
cs/C115Verifier/bin/Release/net10.0/C115Verifier --mode verify-interval --cert certificates/c115_6hex_L_5243738.json
cs/C115Verifier/bin/Release/net10.0/C115Verifier --mode verify-interval --cert certificates/c115_6hex_U_5244703.json

# Replay pure-Python exact integer 3hex baselines
python3 verify_c115.py certificates/c115_3hex_L_524342.json
python3 verify_c115.py certificates/c115_3hex_U_524531.json

# Run full 20-test self-contained verification & hostile negative-control suite
python3 -m unittest -v tests/test_verify_c115.py
```

## AI Assistance Disclosure
Prepared with AI assistance (mathematical derivation, solver and zero-float C#/Python verifier implementation, static zero-float auditing, independent adversarial review, and hostile negative-control unit testing). Independent human review and third-party replay are welcome; no claims of formal refereeing are made.
