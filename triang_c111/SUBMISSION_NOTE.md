# Submission Note — Problem 111 ($C_{111}$: Maximum Number of Triangulations of a Planar Point Set)

## Claimed New Lower Bound

$$C_{111} > \frac{9083096588634722}{1000000000000000} = 9.083096588634722$$

## Comparison to Current Literature (`teorth/optimizationproblems`, verified 2026-12-31)

| Bound | Reference | Construction | Gap to $K_\infty \approx 9.0830965891770$ |
| :--- | :--- | :--- | ---: |
| `9.083095` | [RW2023] (published, JACM 2023) | Twin-$K_{21}$ | $1.589 \times 10^{-6}$ |
| `> 9.0830965` (`9.083096506`) | [Tir2026-111a] (unrefereed) | Twin-$K_{32}$ | $8.32 \times 10^{-8}$ |
| `> 9.08309654548` | [Ye2026-111a] (unrefereed) | Twin-$K_{35}$ | $4.37 \times 10^{-8}$ |
| `> 9.083096580428` (`9.0830965804286`) | [Sch2026-111a] (unrefereed) | Twin-$K_{58}$ | $8.75 \times 10^{-9}$ |
| **`> 9.083096588634722`** | **This package** | **Twin-$K_{64}$** | **$5.42 \times 10^{-10}$** |

This bound improves on [RW2023] by $+1.588635 \times 10^{-6}$ and improves on the prior unrefereed record [Sch2026-111a] by $+8.206 \times 10^{-9}$, closing **93.8%** of the remaining gap to the infinite binary Koch chain limit $K_\infty$.

## Method Summary
1. Uses Rutschmann & Wettstein (JACM 2023, Theorem `theo:polytwinasym`) on the twin binary Koch chain $T_N(K_{64})$ with $m = 2^{64}$ chain edges per copy.
2. Reformulates the convex-sum star product in tilted coordinates $\tilde{u}_{s,k} = u_{s,k} 2^k$, $\tilde{\ell}_{s,k} = \ell_{s,k} 2^k$ as an exact 1D convolution plus suffix sum minus a 1D cross-correlation against the negative-binomial survival kernel $F(r, j) = \Pr(\mathrm{Bin}(r+j, 1/2) \le r)$.
3. Keeps unit resolution ($h = 1$) through $K_{23}$ using an exact 80-bit central-binomial floor/ceil recurrence (zero Wallis/Hoeffding slack, reproducing $K_{21}$ and $K_{22}$ to all 15 decimal places), then transitions at $K_{24}$ to adaptive monotone piecewise-constant coarse-block renormalization ($B_{\max} = 262{,}144$ for $s \le 25$, $B_{\max,\text{late}} = 32{,}768$ for $s = 26\dots 64$) using exact 3-prime 60-bit NTT (`P1*P2*P3 > 2^179`) in C# `UInt128` Garner CRT.
4. Verifies the final inequality $V > (B_{\text{num}}/B_{\text{den}})^{2^{64}}$ via 256-bit conservative repeated squaring with zero floating-point arithmetic anywhere in either the C# certifier or the standalone pure-Python 3 stdlib verifier (`verify_c111.py`).

## Package Contents & SHA-256 Checksums
- `cs/C111Certifier/Program.cs` — `94a3158b13c81812000e22df2395aff6c9864db6e95a4b202000fc59dcb241e4`
- `cs/C111Certifier/C111Certifier.csproj` — `42b09586dec30e280a1ab1506d5ec0a40013d8388810afee024059a9d2bb3131`
- `verify_c111.py` — `7757e32c2573aaf603aec1879cfeac7d0fa99ea214a007efc772c0571ee4ffdb`
- `solver/c111_solver.py` — `685823d6d6015c622b499219c2fbdc1d3d473368ed2214ff99bbd15a0ac79efb`
- `certificates/c111_k64_world_record.json` — `eaa0c4597efb1beb68968f117b598e37ef5025e4cdaec40157df2538e017eaca`
- `certificates/c111_k10_exact.json` — `efc08e9c4303637c4fb83144332f49eeb6788733e77ef51fa311c96e1abc184a`
- `certificates/c111_k2_geom.json` — `12fa590f8068a1a691309debc90afb254ebf49e39ac0880356d0a61b49f24aa6`
- `certificates/c111_k3_geom.json` — `56b315ea70b69397da6862080e4ee9ed06005fb0386e824437937d1905d13a2b`
- `tests/test_verify_c111.py` — `285319be66a4a95f66debb871d9ac6a4e53d751241b38faef2915875c15ac9e0`

## AI Assistance Disclosure
Prepared with AI assistance (mathematical derivation, zero-float C# and Python verifier implementation, static zero-float auditing, and adversarial unit testing). Pending independent human review and third-party replay prior to any public submission.
