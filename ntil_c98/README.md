# No-Three-In-Line ($C_{98}$) — Three New World Record Configurations (`n = 276, 314, 380`)

Three new verified lower-bound configurations for the No-Three-In-Line Problem on square $n \times n$ integer grids, strictly improving the live public catalogue at `https://thomasprellberg.github.io/ntil/` (checked 2026-12-31, catalogue updated 2026-12-30).

## Summary of New World Records

| Grid $n$ | Previous Record (Catalogue) | **New Record** | Improvement | Density ($k/n$) | Defect ($2n - k$) | Symmetry | Files |
|---:|---:|---:|---:|---:|---:|---|---|
| **276** | 479 (Aleksandr Zakharov, 1.7355) | **480** | **+1** (also improves padded `n=277, 278`) | **1.739130** | **72** | `rot4` (90°) | `ntil_276_480_rot4.rle`, `ntil_276_480_rot4.json` |
| **314** | 544 (Aleksandr Zakharov, 1.7325) | **548** | **+4** (also improves padded `n=315..317`) | **1.745223** | **80** | `rot4` (90°) | `ntil_314_548_rot4.rle`, `ntil_314_548_rot4.json` |
| **380** | 656 (Aleksandr Zakharov, 1.7263) | **660** | **+4** (also improves padded `n=381..383`) | **1.736842** | **100** | `rot4` (90°) | `ntil_380_660_rot4.rle`, `ntil_380_660_rot4.json` |

## Method
Discovered using a 32-thread `.NET 10` C# exact-conflict-free Large Neighborhood Search engine (`solver/Program.cs`) combining:
- Order-independent incremental `BlockCount` line-marking with $O(1)$ incremental freed-orbit tracking,
- Exact fold-row Minimum Remaining Values (MRV) packing for 90°-rotational (`rot4`) orbits,
- Conflict-directed Ejection Chains + bounded Branch-and-Bound local repair with fold-row capacity upper-bound pruning.

## Independent Zero-Float Verification
All three JSON certificates and exported RLE files pass standalone zero-float exact integer verification (`verify_ntil.py`, AST-audited for zero float literals, zero `float()` calls, and zero `/` true-division operators) via exact GCD-reduced direction vectors and cross-product assertions:

```bash
python -m unittest discover -s tests -v
python verify_ntil.py ntil_276_480_rot4.json
python verify_ntil.py ntil_314_548_rot4.json
python verify_ntil.py ntil_380_660_rot4.json
```

All `.rle` files are formatted directly for submission to `https://thomasprellberg.github.io/ntil/` ("Submit RLE") and have been round-trip decoded via `export_rle.py` and re-verified against the JSON certificates.

## AI Assistance Disclosure
This research, algorithmic solver design (`solver/Program.cs`), RLE export tooling, and independent zero-float verification suite were developed with substantial assistance from AI coding and mathematical research agents. All three configurations have been deterministically and independently verified by exact integer arithmetic (`verify_ntil.py` and unit tests) with zero floating-point operations.
