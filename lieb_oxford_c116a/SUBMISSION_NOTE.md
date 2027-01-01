# Submission Note -- `teorth/optimizationproblems` Problem `116a`

- **Constant**: Problem `116a` (Lieb-Oxford constant $C_{\mathrm{LO}}$)
- **New Upper Bound**: $\left(\frac{9}{10} - \frac{3250}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < 1.450787519641^*$
- **Prior Best (`[Col2026-116a]`)**: $\left(\frac{9}{10} - \frac{3210}{10^9}\right)\left(\frac{4\pi}{3}\right)^{1/3} < 1.450787584121^*$
- **Improvement**: $\Delta\delta = +4.0 \times 10^{-8}$ (`-6.448e-8` on $C_{\mathrm{LO}}$)
- **Method**: Scaled $N = 64$-bin Lemma 1 two-scale variance LP raising $\tau$ from `1507/2500` (`0.6028`) to `151/250` (`0.6040`), sharpened Rogers constant enclosure $\kappa < 779635571/10^9$, adaptive bisection of the 38 binding nearest-neighbor shells (`137` rows), and spike witness repair (`1,982` boxes).
- **Verification**: Passes both unmodified `[Col2026-116a]` zero-float pure-stdlib verifiers (`verify_c116a_v1.py`, `verify_c116a_v2.py`), AST audit, and negative control suite.
- **AI Assistance Disclosure**: Developed with AI assistance (Gemini) for LP optimization, adaptive shell refinement, and verification under human direction and review. Marked `*` pending independent third-party replay.
