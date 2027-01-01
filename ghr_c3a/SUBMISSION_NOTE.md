# Submission Note — `teorth/optimizationproblems` Problem `3a`

- **Constant**: Problem `3a` (Gyarmati–Hennecart–Ruzsa sum–difference constant $C_{3a}$, all finite abelian groups)
- **New Upper Bound**: $C_{3a} \le \frac{186742211462140}{143371105730913} = 1.302509389950778\ldots^*$
- **Previous Best (`[Pan2026-3a]`)**: $C_{3a} \le \frac{37417236348254}{28708618174017} = 1.303345083398\ldots^*$
- **Net Improvement**: $-8.356934 \times 10^{-4}$ (first certified bound below $1.303$ across all finite abelian groups)
- **Method**: Restored $X \leftrightarrow Y$ mirror closure on the unsymmetrized 3-copy $\mathbb{Z}^6$ entropic cone (without assuming $H(X) = H(Y)$) coupled to the $30 \times 30$ 2D convolution grid, separated exact non-Shannon inequalities (`M5`, `M5Sw`, `C5`, `C5Sw`), and synthesized a minimal exact integer dual certificate (`max_witness_scale = 1`, 164 subspaces, 5 active 3-copy non-Shannon cuts, 4 shifted grid cuts, 47.7 KB).
- **Verification**: Passes unmodified upstream `verify_c3a_ub_v2.py` as well as two independent zero-float, zero-division, zero-`assert` pure-stdlib verifiers (`verify_c3a_v1.py`, `verify_c3a_v2.py`), AST audit (`0` violations, `0` shared non-`main` defs), and a 15-case positive/negative control suite (`15/15 PASS`) in `< 0.2 s`.
- **AI Assistance Disclosure**: Developed with AI assistance (Gemini / automated LP separation and certificate synthesis). All mathematical claims are certified by exact integer arithmetic independently verified by zero-float pure-stdlib verifiers.
