# Problem `116a` (Lieb-Oxford Constant $C_{\mathrm{LO}}$) -- World Record Upper Bound

**Certified Bound:**
$$
C_{\mathrm{LO}} \le \left(\frac{9}{10} - \frac{3250}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < \frac{1450787519641}{10^{12}} = 1.450787519641^*
$$
- **Prior SOTA (`[Col2026-116a]`):** $\left(\frac{9}{10} - \frac{3210}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < 1.450787584121^*$
- **Improvement:** $\Delta\delta = +4.0 \times 10^{-8}$ (`-6.448e-8` on $C_{\mathrm{LO}}$)
- **Certificate:** `c116a_certificate.json` (`N = 64` variance bins, $\tau = 151/250 = 0.6040$, $\kappa = 779635571/10^9$, `137` distance rows, `1,982` spike witnesses)

## Verification (Pure Python 3 stdlib, Zero Floats)

Uses the unmodified MIT-licensed dual orthogonal verifiers from `[Col2026-116a]` (`verify_c116a_v1.py`, `verify_c116a_v2.py`, `audit_verifiers_ast.py`, `test_negative_controls.py`):

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c116a_v1.py c116a_certificate.json
python3 -B -O -I -S -W error verify_c116a_v2.py c116a_certificate.json
python3 -B -O -I -S -W error test_negative_controls.py
```
