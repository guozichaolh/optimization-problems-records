# Mathematical Proof Specification for Problem 50a: $C_{50a} \ge 313021/500000 = 0.626042$

## 1. Theorem Statement and Structural Advance

Let $C_{50a}$ denote the optimal polynomial-time approximation ratio for Quantum Max Cut (QMC) on general edge-weighted graphs $G = (V, E, w)$ ($w_e \ge 0$), with edge Hamiltonian $H_e = \frac{1}{2}(I - X_u X_v - Y_u Y_v - Z_u Z_v)$ and Level-2 Quantum Lasserre SDP edge value $\mathrm{SDP}(e) = (1 - 3 s_e)/2$, $s_e \in [-1, 1/3]$.

**Theorem 1.1.** *Using only the standard polynomial-time Level-2 Quantum Lasserre SDP relaxation (star monogamy $\sum_{e \ni u} z_e \le 1$ with $z_e = \max(0, (-1 - 3s_e)/2)$ and all-triples 3-qubit triangle positivity $s_{uv} + s_{uw} + s_{vw} \ge -1$; zero Edmonds matching polytopes and zero higher Kikuchi levels), there exists a polynomial-time randomized quantum rounding algorithm (a 12-component rational convex mixture of 9 `exp_unif` and 3 `hyb_cont` components over two 20-shell Conical-Collar axisymmetric 3D Gaussian maps `cc20_main` and `cc20_hi`, with five exact Pythagorean tangent frames and series order $K_{\max} = 40$) achieving*
$$C_{50a} \ge \frac{313021}{500000} = 0.626042,$$
*strictly improving on `[Col2026-50a-v2]` ($156507/250000 = 0.626028$; 100k-point infimum $0.626029278$) by $+7/500000 = +1.40 \times 10^{-5}$ (80k-grid curve infimum $0.6260433390$ at $s = -0.3336000$, margin $+1.34 \times 10^{-6}$). Both independent zero-float verifiers certify*
$$\min_{I \in \mathcal{L}} \Big(E_{\mathrm{lb}}(I) - \frac{313021}{500000}\,\mathrm{SDP}_{\mathrm{hi}}(I)\Big) \ge 336 \times 10^{-12} > 0$$
*across an identical contiguous gap-free partition $\mathcal{L}$ of $[-1, 1/3]$ into $20{,}748$ rational subintervals (`R1a = 6,381`, `R1b = 12,390`, `R2 = 1,976`, `R3 = 1`, max depth $16$).*

**Remark on SDP solver precision.** Mixing an $\varepsilon$-feasible Level-2 moment matrix $M$ ($\varepsilon \le 10^{-10}$) with the maximally mixed moment matrix $M_0$ via $M' = (1 - \eta) M + \eta M_0$ ($\eta = \varepsilon$) restores exact PSDness, star monogamy, and triangle positivity while shifting $\mathrm{SDP}(e)$ by at most $\frac{3}{2}\eta(1+\varepsilon) < 151 \times 10^{-12} < 336 \times 10^{-12}$, strictly absorbed by the certified $336 \times 10^{-12}$ per-edge energy margin.

## 2. Conical-Collar Axisymmetric 3D Gaussian Maps

Variational Euler-Lagrange analysis of axisymmetric 3D Gaussian rounding maps $g = (r\sin\theta\cos\phi, r\sin\theta\sin\phi, r\cos\theta) \mapsto v(g) = (\sin\Theta\cos\phi, \sin\Theta\sin\phi, \cos\Theta)$ reveals a square-root polar boundary layer at $\theta \to 0$ ($\sin\theta \to 0$): the optimal equatorial component carries a positive radial shift $\rho \mapsto \rho + \gamma$ ($\gamma \approx 0.185$), mapping the polar axis to a conical collar $\Theta_0(r) = \arctan(\beta(r)/a(r)) > 0$ so that $e_{\Theta,z} = -\sin\Theta$ remains bounded away from zero near the poles. Polynomials in $\cos^2\theta$ cannot resolve this $\sin\theta = \sqrt{1 - \cos^2\theta}$ cusp without high degree.

On each radial shell $m \in \{0, \dots, 19\}$ bounded by 19 strictly increasing rational radii $0 = R_0 < R_1 < \dots < R_{19} < R_{20} = \infty$, we specify only **two** strictly positive rationals $(a_m, \beta_m) \in \mathbb{Q}_{>0}^2$ and define
$$A_m(\theta) = a_m \cos\theta, \qquad B_m(\theta) = \beta_m + \sin\theta, \qquad D_m(s) = a_m^2(1 - s^2) + (\beta_m + s)^2, \quad s = \sin\theta \in [0, 1],$$
$$\cos\Theta = \frac{a_m \cos\theta}{\sqrt{D_m(\sin\theta)}}, \qquad \sin\Theta = \frac{\beta_m + \sin\theta}{\sqrt{D_m(\sin\theta)}},$$
$$v(g) = (\sin\Theta\cos\phi, \sin\Theta\sin\phi, \cos\Theta), \quad e_\Theta(g) = (\cos\Theta\cos\phi, \cos\Theta\sin\phi, -\sin\Theta), \quad e_\phi(g) = (-\sin\phi, \cos\phi, 0).$$

**Properties:**
1. **Unconditional Positivity:** $D_m(s) = (a_m^2 + \beta_m^2) + 2\beta_m s + (1 - a_m^2) s^2$ is quadratic in $s \in [0, 1]$ and strictly positive everywhere whenever $a_m > 0, \beta_m > 0$ (no auxiliary polynomial positivity certificate is required).
2. **Exact Parity & Zero Cross-Correlations:** Under $g \mapsto -g$ ($\theta \mapsto \pi - \theta, \phi \mapsto \phi + \pi$), $\cos\theta \mapsto -\cos\theta$ and $\sin\theta \mapsto +\sin\theta$, so $A_m$ is odd, $B_m$ and $D_m$ are even, $\cos\Theta$ is odd, and $\sin\Theta$ is even. Thus $v$ and $e_\phi$ are odd, $e_\Theta$ is even, and azimuthal reflection flips only $e_\phi$, so all cross-correlations among $(v, e_\Theta, e_\phi)$ vanish identically.
3. **Rapid Chebyshev Enclosure:** Because $D_m(s)$ is quadratic in $s = (y + 1)/2$ ($y \in [-1, 1]$), degree $\le 15$ Chebyshev polynomials $Q_m(y)$ already achieve exact $\ell_1$ residuals $\sum_k |r_{m,k}| \le 3.3 \times 10^{-13}$ (certified with $\delta_m \le 10^{-12} \le 1/4$). Checking $Q_m(-1) > 0$ (`V1`) or $Q_m(+1) > 0$ (`V2`) certifies $(1 - \delta_m) Q_m(2\sin\theta - 1) \le D_m(\sin\theta)^{-1/2} \le (1 + \delta_m) Q_m(2\sin\theta - 1)$ on $[0, \pi/2]$.
4. **Exact Angular Integrals:** Defining $J_{\mathrm{raw}}(a, b, k) = \int_0^{\pi/2} \sin^a\theta \cos^b\theta\, T_k(2\sin\theta - 1)\,d\theta$, `V1` evaluates $J_{\mathrm{raw}}$ via $b$-first Wallis recurrences plus the 3-term Chebyshev $k$-recurrence, while `V2` evaluates $J_{\mathrm{raw}}$ via $a$-first Wallis recurrences plus direct integer monomial expansion of $T_k(2s - 1)$. Radial shell moments $\mu_d(R_m) - \mu_d(R_{m-1})$ use all-positive Kummer series with exact geometric tail closure.

## 3. Commuting Circuits (`exp_unif`) and Continuous-Threshold Hybrid Partial Singlets (`hyb_cont`)

The 12-component convex mixture combines 9 `exp_unif` components (across five exact Pythagorean tangent frames `(4059,4060,5741)`, `(696,697,985)`, `(20,21,29)`, `(65,72,97)`, `(48,55,73)`) and 3 `hyb_cont` components ($\tau \sim \mathrm{Unif}[\tau_a, \tau_b] \subseteq [1/2, 1)$ with rank-1 equal-norm marginal-preserving partial singlets at exact Pythagorean Bloch triple `(35, 12, 37)` on $M_\tau = \{e : z_e > \tau\}$ paired with the depth-1 commuting Pauli circuit on $V \setminus V(M_\tau)$). Both verifiers independently check:
- The $8 \times 8$ $\mathbb{Z}[i]$ triangle positivity operator $D^2 = 6D$, $D^\dagger = D$, $\operatorname{tr}(D) = 24$;
- The $4 \times 4$ $\mathbb{Z}[i]$ Bell-basis rank-1 partial-singlet identities (`V1` at `(35,12,37)`, `V2` at `(112,15,113)`);
- The $8 \times 8$ $\mathbb{Z}[i]$ 3-qubit commuting circuit correlators $G_{12}(a) G_{23}(b)|000\rangle$ (`V1` at `(4,3,5)` and `(12,5,13)`; `V2` at `(8,15,17)` and `(20,21,29)`).

## 4. Verification Receipts

Executed under `python3 -B -O -I -S -W error`:
- **AST Audit (`audit_verifiers_ast.py`)**: `V1` (`48` defs, `0` violations), `V2` (`58` defs, `fractions` banned, `0` violations), `0` shared non-`main` definitions.
- **Verifier V1 (`verify_c50a_v1.py`, binary $2^{96}$, Störmer–Gauss $\pi$, base-2 $\exp$, forward Horner, L-to-R DFS)**: `PASS` (`20,748` leaves: `R1a=6,381, R1b=12,390, R2=1,976, R3=1`, max depth `16`, min margin $\ge 336 \times 10^{-12}$, `55.76 s`).
- **Verifier V2 (`verify_c50a_v2.py`, decimal $10^{28}$, Machin $\pi$, base-3 $\exp$, no `fractions`, reverse Horner, R-to-L stack)**: `PASS` (exact 1:1 agreement on all `20,748` leaves and `336 \times 10^{-12}` margin, `67.83 s`).
- **Adversarial Negative Controls (`tests/test_verify_c50a.py`)**: `17/17` PASS (`1` positive control + `16/16` planted-error mutations dual-rejected by both V1 and V2).
