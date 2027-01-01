# Exact Proof of the Lieb-Oxford Constant Upper Bound $C_{\mathrm{LO}} \le \left(\frac{9}{10} - \frac{3250}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < 1.450787519641^*$

## 1. Theorem Statement

Let $C_{\mathrm{LO}} = C_{116}$ denote the Lieb-Oxford constant (`teorth/optimizationproblems` Problem `116a`, Open Quantum Problem M19). Under the established Lieb-Oxford / Lewin-Lieb-Seiringer / Pálsson radial-density reduction `(P1)-(P4)` and the exact zero-float verification framework of `[Col2026-116a]` (descending from `[YongLi2026]`, `[Kol2026]`, `[Det2026]`, `[Gre2026]`, `[But2026]`), we certify:
$$
C_{\mathrm{LO}} \le \left(\frac{9}{10} - \delta\right)\left(\frac{4\pi}{3}\right)^{1/3} < \frac{1450787519641}{10^{12}} = 1.450787519641^*, \qquad \delta = \frac{3250}{10^9} = \frac{13}{4{,}000{,}000} = 3.250 \times 10^{-6}.
$$
This strictly improves the previous best upper bound `[Col2026-116a]` ($\delta = 3.210 \times 10^{-6}$, $C_{\mathrm{LO}} < 1.450787584121^*$) by $\Delta\delta = +4.0 \times 10^{-8}$ ($-6.448 \times 10^{-8}$ on $C_{\mathrm{LO}}$).

## 2. Three Exact Improvements

1. **Higher Two-Scale Variance Cutoff (`N = 64`, $\tau = 151/250 = 0.6040$)**:
   Solving the scaled $N = 64$-bin two-scale variance LP over the convex Pareto envelope $l \ge l_{\min}(e)$ of the pointwise kernel domination inequality (Lemma 1) yields an exact rational upper-triangular table (`scale = 1,000,000`, `174` unique $(e, l)$ pairs) certifying $\tau = 151/250 = 0.6040$ (up from `[Col2026-116a]`'s $N = 32, \tau = 1507/2500 = 0.6028$), increasing the total pair-weight budget $B_*(\tau)$ by $+0.556\%$. Both exact `Fraction` binomial Bernstein subdivision (V1) and pure-integer de Casteljau subdivision (V2) verify all `174` pointwise pairs and all `65` bin pieces in `< 1 s`.
2. **Sharpened Exact Rogers Simplex Enclosure ($\kappa < 779635571/10^9$)**:
   Tightens the certified rational upper bound on Rogers' constant $\varkappa = 6\sqrt{2}\big(\frac{\pi}{12} - \arctan(3 - 2\sqrt{2})\big) = 0.779635570044\ldots$ from `7796356/10^7` to `779635571/10^9`, verified from first principles in both V1 (128-bit Machin $\pi$) and V2 ($10^{38}$ Stormer-Gauss $\pi$).
3. **Adaptive Bisection of Binding Distance Shells (`137` Rows, `1,982` Spike Witnesses)**:
   Bisecting the `38` binding nearest-neighbor intervals in $\beta \in [0.911, 0.940]$ cuts the worst-case interval-width penalty across the critical shell band and repairs the single affected spike box on row 87, raising $\min_{\text{row}} \Phi_{\mathrm{lo}}$ above $\delta = 3250/10^9$ across all `137` contiguous intervals covering $[0, \infty)$ without gaps or overlaps.

## 3. Dual Orthogonal Zero-Float Verification

The certificate `c116a_certificate.json` passes **both unmodified upstream orthogonal verifiers** from `[Col2026-116a]` under `python3 -B -O -I -S -W error`:
- `audit_verifiers_ast.py`: `0` violations, `0` shared non-`main` definitions (`verify_c116a_v2.py` bans `fractions`).
- `verify_c116a_v1.py`: 64-bit binary fixed-point outward rounding, Machin $\pi$, `Fraction` Bernstein -- ALL 7 STAGES PASS (`137` rows, `1,982` spike boxes).
- `verify_c116a_v2.py`: $10^{20}$ decimal fixed-point outward rounding, Stormer-Gauss $\pi$, pure-integer de Casteljau -- ALL 7 STAGES PASS (`137` rows, `1,982` spike boxes).
- `test_negative_controls.py`: all planted-error negative controls dual-rejected by V1 and V2.
