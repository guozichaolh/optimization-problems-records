# Independent Adversarial Audit Opinion (`lieb_oxford_c116a`)

## Verdict: ACCEPT

- **Unmodified Upstream Dual Verifiers**: Passes both unmodified MIT-licensed `[Col2026-116a]` verifiers (`verify_c116a_v1.py` binary $2^{64}$ + `Fraction` Bernstein; `verify_c116a_v2.py` decimal $10^{20}$ + pure-integer de Casteljau, `fractions` banned) across all 7 stages (`137` rows, `1,982` spike boxes).
- **Zero-Float AST Audit**: `audit_verifiers_ast.py` passes with `0` violations and `0` shared non-`main` definitions.
- **Exact Coverage & Outward Rounding**: All `137` intervals partition $\beta \in [0, \infty)$ contiguously without gaps or overlaps; $\kappa < 779635571/10^9$ and $(9/10 - 3250/10^9)^3 (4\pi/3) < (1450787519641/10^{12})^3$ are proved in exact integer arithmetic.
- **Negative Controls**: All adversarial mutations in `test_negative_controls.py` are dual-rejected under `python3 -B -O -I -S -W error`.
