# Independent Adversarial Referee Opinion — `ramsey3_lb_c17c`

## 1. Scope of Audit
Audited artifacts in `ramsey3_lb_c17c/`:
- `PROOF.md` (complete self-contained proof of Lemmas 1–5, Proposition 1, and Theorem 1)
- `c17c_cert.json` (14,798 bytes, 160-interval exact rational Bartlett-QR Gaussian certificate)
- `verify_c17c_v1.py` (exact `fractions.Fraction` 160-bit outward-rounded interval verifier)
- `verify_c17c_v2.py` (pure integer $2^{160}$ fixed-point interval verifier; bans `fractions`, `math`, `decimal`, `ast`, `re`)
- `audit_verifiers_ast.py` (static AST verifier enforcing zero float, zero `/`, zero `assert`, zero shared non-`main` helpers)
- `test_c17c_suite.py` (full positive + 18-control adversarial regression suite)

## 2. Mathematical Verification Checklist
1. **Bartlett QR Decomposition (Lemma 1):** Verified. Gram–Schmidt on $x_1, \dots, x_r \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, I_d)$ ($r \le d$) yields mutually independent $R_{ij} \sim \mathcal{N}(0, 1)$ ($i < j$) and $R_{jj}^2 \sim \chi^2_{d-j+1}$, with $\langle x_i, x_j \rangle = R_{ii} R_{ij} + \sum_{k=1}^{i-1} R_{ki} R_{kj}$.
2. **Global Concavity & Quadratic Envelope of $\log \Phi$ (Lemma 2):** Verified. Both $g''(w) = -g'(w)(w + g'(w)) < 0$ and $\log\Phi(w) - g'(w) w \le \frac{1}{2} g'(w)^2$ hold globally on $\mathbb{R}$ without exception.
3. **Clique Backward Induction (Lemma 3):** Verified. At each row $m$, choosing $w_m(R_{mm})$ via $g'(w_m) = c_c R_{mm}/\sqrt{1-c_c}$ keeps the cross-row quadratic coupling constant at $-c_c = -\lambda_c/\sqrt{d}$ across all earlier rows, reducing the row-$m$ coupling to a rank-1 negative square $-\frac{c_c}{2} S^2 + \frac{c_c}{2}\sum R_{mj}^2$. The global inequality $(S - \mu)^2 \ge 0$ factorizes the 1D Gaussian integrals exactly, and minimizing over $\mu$ produces the exact saving $-\frac{L^2 \lambda_m^2 c_c}{2(1 + (L-1) c_c)}$. Cross-checked empirically against Monte Carlo simulation of $G_{\mathrm{Gauss}}(r, d, \tau)$ at $r \in \{4, 5, 6\}$ with $d = \lfloor D^2 r^2 \rfloor$, confirming $P_{\mathrm{clique}}^{\mathrm{MC}} \le \text{UB} < p^{\binom{r}{2}}$.
4. **Independent-Set Backward Induction (Lemma 4):** Verified. Hubbard–Stratonovich $\exp(+\frac{c_I}{2} S^2) = \mathbb{E}_G[\exp(\sqrt{c_I}\, G S)]$ + Tonelli's theorem + exact 1D Gaussian integration closes the induction with constant $+c_I = \lambda_I/\sqrt{d}$. The outer Gaussian integral over $G$ converges strictly because $\theta_j \lambda_{I, j} / D < 1$ is certified with outward-rounded upper bounds on every interval.
5. **Diagonal Chi-Squared Control:** Verified. Independence of $R_{11}, \dots, R_{rr}$ allows taking $\mathbb{E}_{R_{mm}}[F_m(R_{mm})]$ per row. By Lemma 2(2), each row factor satisfies $F_m(y\sqrt{d}) \le \exp(C_1 t + C_2 t y^2)$ globally for all $y > 0$, while $\Pr[|y - 1| > t^{-1/4}] \le 2\exp(-\Omega(D^2 t^{3/2}))$ overwhelms $\exp(O(t))$ uniformly.
6. **Secant-Chord Convex Quadratic Lower Bound (Lemma 5):** Verified. $h_j''(\theta) = -\frac{\lambda_{I,j}^3}{2D}\frac{\theta(2 - r\theta)}{(1 - r\theta)^2} < 0$ on $(0, 1/r)$, so $h_j$ lies strictly above its secant chord on $[\theta_{j-1}, \theta_j]$. Replacing $m_c$ by $m_{c,\mathrm{lo}}$, $-T_{I,j}$ by $(-T_{I,j})_{\mathrm{lo}} > 0$, and $h_j(\theta_0), h_j(\theta_1)$ by their lower bounds yields an unconditionally valid convex quadratic lower bound on every subinterval.
7. **Reduction to $C_{17c}$ and $C_{89f}$ (Proposition 1):** Verified. Standard Wigderson–Sawin random homomorphism colouring yields $R_3(t) \ge c_{t,t}^{-1/t} 2^{(t-1)/2}$ and $c_t^{(3)} \le 2^{1 - \binom{t}{2}} c_{t,t}$, giving $C_{17c} \ge \sqrt{2} e^{\alpha_{\mathrm{lo}}} > 186169/100000 = 1.86169$ and $C_{89f} \ge \frac{1}{2}\log 2 + \alpha_{\mathrm{lo}} > 62148/100000 = 0.62148$.

## 3. Mechanical & Orthogonality Verification
Executed under isolated `python -B -O -I -S -W error`:
- `audit_verifiers_ast.py`: **PASS** (V1: 28 top-level defs, 0 violations; V2: 31 top-level defs, 0 violations; 0 shared non-`main` defs; 0 floats; 0 `/`; 0 `assert`).
- `verify_c17c_v1.py c17c_cert.json`: **PASS** (`2.95s`), `m_c_lo = 0.415630281879`, `alpha_lo = 0.274913296052`, `C_17c_lo = 1.861694112450`, `C_89f_lo = 0.621486886332`.
- `verify_c17c_v2.py c17c_cert.json`: **PASS** (`0.33s`), bit-identical 12-digit lower bounds to V1.
- `test_c17c_suite.py`: **PASS** (AST + V1==V2 positive control + `18/18` targeted adversarial negative controls rejected by both V1 and V2).

## 4. Final Verdict
**Final Verdict: ACCEPT**
