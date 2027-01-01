# Independent Technical Audit — `ntil_c98` (No-Three-In-Line $C_{98}$: `n = 276, 314, 380`)

## Scope of Audit
Independent verification of `verify_ntil.py`, `export_rle.py`, `tests/test_verify_ntil.py`, `solver/Program.cs`, and all three JSON/RLE certificate pairs (`n=276: 480`, `n=314: 548`, `n=380: 660`).

## Audit Checklist
1. **Exactness & Zero-Float Discipline**:
   - `verify_ntil.py` performs an AST self-audit rejecting any `float` literal, `float()` call, or `/` true-division operator.
   - Coordinates are type-checked (`int` and not `bool`), bounds-checked in `[0, n-1]^2`, deduplicated, and checked for zero collinear triples across all $\binom{k}{2}$ pairs using canonicalized GCD-reduced direction vectors `(dx // g, dy // g)` plus explicit cross-product assertion. PASS.
2. **Independent Replay & RLE Round-Trip**:
   - All 4 unit tests (including 7 hostile negative controls covering out-of-bounds, duplicates, horizontal/oblique collinear triples, float/bool injection) pass.
   - All 3 JSON certificates pass `verify_ntil.py` independently with `rot4` symmetry and `max_row = max_col = 2`.
   - All 3 `.rle` files decode cleanly via `export_rle.decode_rle` and independently pass `verify_ntil.verify_configuration` with identical point counts and symmetries. PASS.
3. **Self-Containment, Privacy & Disclosure Hygiene**:
   - Included full C# solver source (`solver/Program.cs`, `solver/NtilSolver.csproj`), `export_rle.py`, and `tests/test_verify_ntil.py` for full reproducibility.
   - Scrubbed local absolute filesystem path from `README.md`, removed build/bytecode caches, and added explicit AI-assistance disclosure. PASS.

## Verdict
**APPROVED FOR PUBLIC ARCHIVAL / SUBMISSION.** Zero mathematical or verification gaps; all three configurations are independently machine-verified by pure integer arithmetic.
