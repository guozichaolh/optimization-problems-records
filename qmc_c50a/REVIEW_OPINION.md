# Independent Adversarial Review Opinion — Problem 50a (`qmc_c50a` v2)

## Verdict: ACCEPT FOR UPSTREAM SUBMISSION (`C_50a >= 313021/500000 = 0.626042*`)

### 1. Mathematical Soundness Audit
- **SDP Inputs**: Strictly confined to the polynomial-time Level-2 Quantum Lasserre SDP relaxation (star monogamy `[PT21]` and all-triples 3-qubit triangle positivity $D^2 = 6D$). Zero Edmonds matching polytopes, zero higher Kikuchi levels, zero unrefereed external dependencies.
- **Conical-Collar Axisymmetric 3D Gaussian Map**: For $a_m > 0, \beta_m > 0$, $D_m(s) = a_m^2(1 - s^2) + (\beta_m + s)^2 > 0$ unconditionally on $s = \sin\theta \in [0, 1]$. Parity under $g \mapsto -g$ ($\cos\theta \mapsto -\cos\theta$, $\sin\theta \mapsto +\sin\theta$) preserves oddness of $v, e_\phi$ and evenness of $e_\Theta$, guaranteeing exact vanishing of all cross-correlations.
- **Chebyshev & Parseval Enclosures**: Every shell's $Q_m(2s-1)$ (degree $\le 15$) satisfies exact $\ell_1$ residual $\le 3.3 \times 10^{-13} < \delta_m \le 10^{-12} \le 1/4$ with independent endpoint sign checks (`Q(-1) > 0` in V1, `Q(+1) > 0` in V2). All-positive Kummer radial moments with exact geometric tail closure and Parseval remainders are sound.
- **SDP Solver Tolerance**: The certified $336 \times 10^{-12}$ energy margin per edge strictly absorbs $\varepsilon$-feasibility up to $\varepsilon = 10^{-10}$ via maximally-mixed convex blending.

### 2. Dual-Verifier Orthogonality & Adversarial Tests
- **AST Audit**: `0` violations in V1 (`48` defs), `0` violations in V2 (`58` defs, `fractions` banned), `0` shared non-`main` definitions.
- **Exact Parity**: Both verifiers independently certify `313021/500000 = 0.626042` across an identical `20,748`-leaf gap-free partition (`R1a=6,381, R1b=12,390, R2=1,976, R3=1`, max depth `16`, min margin `>= 336e-12`).
- **Negative Controls**: `16/16` planted-error mutations dual-rejected by both V1 and V2 (`17/17` suite PASS).
