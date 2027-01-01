# Upstream Submission Note — `teorth/optimizationproblems` Problem 50a

- **Constant**: $C_{50a}$ (Approximation ratio for Quantum Max Cut on general edge-weighted graphs)
- **Claimed Lower Bound**: $313021/500000 = 0.626042^*$
- **Prior SOTA**: `[Col2026-50a-v2]` ($156507/250000 = 0.626028^*$; 100k-point infimum $0.626029278$)
- **Improvement**: $+7/500000 = +1.40 \times 10^{-5}$ above prior certified bound ($+1.27 \times 10^{-5}$ above prior true curve infimum; our 80k-grid curve infimum is $0.6260433390$ at $s = -0.3336000$)
- **Core Innovation**: Conical-Collar 20-shell axisymmetric 3D Gaussian maps ($A_m = a_m\cos\theta$, $B_m = \beta_m + \sin\theta$, capturing the polar $\sin\theta = \sqrt{1 - \cos^2\theta}$ Euler-Lagrange boundary layer with only 2 parameters per shell and quadratic $D_m(s)$) in a 12-component rational mixture (`9 exp_unif + 3 hyb_cont`, `weight_den = 10^10`, `k_max = 40`).
- **AI-Assistance Disclosure**: Prepared with AI assistance under Zichao Guo's direction, review, and local replay. Marked `*` pending independent third-party replay.
