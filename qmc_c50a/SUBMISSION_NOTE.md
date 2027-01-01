# Submission Note — Problem `50a` (`C_50a >= 625827/1000000 = 0.625827*`)

- **Problem**: `50a` — Approximation ratio for Quantum Max Cut ($C_{50}$).
- **Previous SOTA**: `0.625816*` (`78227/125000`, `[Col2026-50a]`, 80-digit curve infimum `0.6258165248`).
- **New Certified Bound**: **`0.625827*`** (`625827/1000000`, `+1.10e-5` certified gain; curve infimum `0.62582825`, margin `+1.25e-6`).
- **Method**: Continuous-threshold high-$c$ hybrid partial-singlet mixtures (`hyb_ps_unif`, $\tau \sim \mathrm{Unif}[\tau_a, \tau_b] \subseteq [1/2, 1)$) using exact Pythagorean Bloch triples `(112, 15, 113)` and `(35, 12, 37)` alongside `exp_unif` in a 100% continuous 13-component rational certificate (`5,049` bytes, `47` breakpoints, `15,140` gap-free leaves).
- **Verification**: Dual algorithmically orthogonal AST-audited pure-Python 3 stdlib zero-float verifiers under `python3 -B -O -I -S` (`verify_c50a_v1.py` binary $2^{96}$, `71.8 s`; `verify_c50a_v2.py` decimal $10^{28}$ with `fractions` banned, `26.3 s`; `0` AST violations, `0` shared non-`main` defs, `13/13` dual-rejected negative controls).
- **AI-Assistance Disclosure**: Prepared with AI assistance under Zichao Guo's direction, review, and local replay; marked `*` pending independent third-party replay.
