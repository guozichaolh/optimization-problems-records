# Certified Lower Bound $C_{50a} \ge 625827/1000000 = 0.625827$ for Quantum Max Cut

## 1. Main Theorem

**Theorem.** *There exists a polynomial-time randomized quantum rounding algorithm using only the standard Level-2 Quantum Lasserre SDP relaxation (star monogamy [PT21] and degree-2 triangle positivity [NW2026-50a], with zero Edmonds matching polytopes, zero odd-set inequalities, and zero Kikuchi hierarchy) achieving approximation ratio*
$$C_{50a} \;\ge\; \frac{625827}{1000000} \;=\; 0.625827$$
*on all general graphs $G = (V, E)$.*

This strictly improves the prior record `78227/125000 = 0.625816*` (`[Col2026-50a]`, 80-digit curve infimum `0.6258165248`) by **`+1.10 × 10^-5`** (true curve infimum `0.62582825`, margin `+1.25 × 10^-6` above `625827/1000000`), while reducing the certificate from 36 components (`137` breakpoints, `22,918` leaves) to a **100% continuous 13-component mixture** (`5,049` bytes, `47` breakpoints, `15,140` leaves) with zero discontinuous threshold jumps.

---

## 2. Structural Mechanism: Continuous-Threshold High-$c$ Hybrid Partial-Singlet Mixtures (`hyb_ps_unif`)

Let $\{s_e \in [-1, 1/3]\}_{e \in E}$ denote the Level-2 Quantum Lasserre SDP edge correlations, with edge SDP value $\mathrm{SDP}(s_e) = \frac{1 - 3 s_e}{2}$ and star-monogamy weight $z_e = \max\!\big(0, \frac{-1 - 3 s_e}{2}\big) \in [0, 1]$ satisfying $\sum_{e \ni v} z_e \le 1$ (`[PT21]`) and $s_{ij} + s_{ik} + s_{jk} \ge -1$ (`[NW2026-50a]`, proved by $D = 3I + T_{12} + T_{13} + T_{23} = D^*$, $D^2 = 6D$).

Prior work (`[Col2026-50a]`) used a point-threshold hybrid partial singlet (`hyb_ps`) at a single Bloch triple $(35, 12, 37)$ paired with a triangle-free $\Delta \le 2$ singlet mechanism (`d2_unif`), introducing discontinuous cliffs at $z = \tau$ and suffering $1/2$ energy losses in Region II on `d2_unif`. We completely eliminate both `d2_unif` and point-threshold jumps via two structural insights:

1. **Asymptotic $O(\sqrt{\varepsilon})$-vs-$O(\varepsilon)$ Gain-to-Loss Scaling in High-$c$ Pythagorean Bloch Triples**:
   For an equal-norm rank-1 partial singlet $|\Phi_{ij}(c)\rangle$ parametrized by an exact Pythagorean triple $(c_n, s_n, c_d)$ ($c_n^2 + s_n^2 = c_d^2$, $c = c_n/c_d = 1 - \varepsilon$, $s_c = s_n/c_d = \sqrt{1 - c^2} \approx \sqrt{2\varepsilon}$):
   - Matched edges $(i, j) \in M_\tau$ gain $+s_c = O(\sqrt{\varepsilon})$ in energy: $E_{\mathrm{in}}(s) = \frac{1 + f_0(|s|)}{2}(1 + s_c)$.
   - Unmatched cut edges in Case 3 suffer only $1 - c^2 = O(\varepsilon)$ Bloch contraction: $E_{3c}(s) = \frac{1 + c^2 f_0(|s|)}{2}$.
   Using high-$c$ Pythagorean triples such as `(112, 15, 113)` ($c = 112/113 \approx 0.9912$, $s_c = 15/113 \approx 0.1327$, gain-to-loss ratio $1/s_c = 7.53\times$) alongside `(35, 12, 37)` allows `hyb_ps_unif` to carry **31.5% of total mixture weight** with negligible Region II penalty.

2. **Continuous-Threshold Integration $\tau \sim \mathrm{Unif}[\tau_a, \tau_b] \subseteq [1/2, 1)$ (`hyb_ps_unif`)**:
   Sampling $\tau \sim \mathrm{Unif}[\tau_a, \tau_b]$ (exact polynomial time via the $\le |E| + 1$ subintervals on which $M_\tau = \{e : z_e > \tau\}$ is constant) guarantees that $M_\tau$ is deterministically a vertex-disjoint matching (since $\tau \ge \tau_a \ge 1/2$ and $\sum_{e \ni v} z_e \le 1$).
   - **Region I ($s_e \in [-1, -1/3]$, $z_e \in [0, 1]$)**: Since $\tau_a \ge 1/2$, the events $\{\tau < z_e\}$ and $\{\tau < 1 - z_e\}$ are **mutually disjoint**, yielding exact probabilities
     $$p_1(z) = F_{\tau_a,\tau_b}(z), \qquad p_3(z) = F_{\tau_a,\tau_b}(1 - z), \qquad p_2(z) = 1 - p_1(z) - p_3(z) \ge 0,$$
     and the exact continuous expectation lower bound
     $$E_{\text{hyb\_ps\_unif}}(s) \;\ge\; p_1(z)\,E_{\mathrm{in}}(s) + p_2(z)\,E_{\mathrm{comm}}(s) + p_3(z)\,E_{\mathrm{out}}(s),$$
     where $E_{\mathrm{out}}(s) = \min(E_{\mathrm{comm}}(s), E_{3b}(s), E_{3c}(s))$. On any subinterval $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$ with $z \in [z_{\mathrm{lo}}, z_{\mathrm{hi}}]$, rewriting this as $E_{\mathrm{comm}} + p_1(z)(E_{\mathrm{in}} - E_{\mathrm{comm}}) - p_3(z)(E_{\mathrm{comm}} - E_{\mathrm{out}})$ and bounding each term conservatively in directed-rounding integer arithmetic yields an unconditionally sound interval lower bound.
   - **Regions II & III ($s_e \in [-1/3, 1/3]$, $z_e = 0$)**: $p_1(0) = 0$ and $p_3(0) = F_{\tau_a,\tau_b}(1) = 1$, giving $E_{\text{hyb\_ps\_unif}}(s) \ge E_{\mathrm{out}}(s)$.

---

## 3. Dual Algorithmically Orthogonal Zero-Float Verification

The 13-component exact rational certificate (`certificates/cert_c50a_record.json`, `weight_den = 10^8`, $K_{\max} = 36$, $R_{\mathrm{wallis}} = 72$) is verified from first principles by two completely independent, AST-audited pure-Python 3 stdlib verifiers under `python3 -B -O -I -S`:
- **`verify_c50a_v1.py`**: Binary fixed-point $2^{96}$, Störmer–Gauss 3-term $\pi$, Newton `isqrt`, forward Mehler–Hermite series, left-to-right gap-free adaptive rational DFS over $[-1, 1/3]$.
- **`verify_c50a_v2.py`** (`fractions` banned, `0` shared non-`main` definitions with V1): Raw reduced `(num, den)` integer pairs, decimal fixed-point $10^{28}$, Machin 2-term $\pi$, 4-step squaring $\exp(-x) = (\exp(-x/16))^{16}$, binary-search `isqrt`, bit-operator $8\times 8$ Pauli and $4\times 4$ Bell checks, reverse Horner series evaluation, right-to-left gap-free adaptive rational coverage from $+1/3$ down to $-1$.
