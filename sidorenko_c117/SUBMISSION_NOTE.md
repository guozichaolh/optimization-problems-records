# Improved Lower Bound for the Reverse Sidorenko Constant ($C_{117}$): $\kappa > 1.14588$ (and $\kappa > 1.14541$ independently cross-verified in Python)

## Summary

We present an improved certified lower bound for the reverse Sidorenko constant for linear extensions of 2-dimensional posets (`teorth/optimizationproblems`, problem `C_{117}`):
$$\kappa := \sup_{n \ge 1} \max_{P \text{ 2D poset on } n \text{ elements}} \left(\frac{e(P)\, e(\overline{P})}{n!}\right)^{1/n}.$$

Starting from a 280-point self-conjugate UV-aligned squircle poset of Dilworth width $W = 18$ tilted by the golden-convergent vector $(5, 3)$, pure-integer round-down dynamic programming with 180°-symmetry meet-in-the-middle certifies:
- **Base poset ($n = 280, W = 18$)**: $\kappa_0 \ge 1.141226679102676$ (pure-integer power check verified).
- **Under 3 applications of the $N$-poset 4-copy construction ($N^3$, final $N = 17{,}920$)**:
  $$\kappa \ge 1.143819466291630 \qquad (+0.00122 \text{ above } 1.1426^* \text{ using the same } N^3 \text{ boost}).$$
- **Under our self-conjugate $3\times 3$ balanced-grid 9-copy substitution followed by $N^3$ (final $N = 161{,}280$, verified in zero-dependency pure Python exact integer arithmetic)**:
  $$\kappa \ge 1.144983104627169 \qquad (+0.00238 \text{ above } 1.1426^*).$$
- **Under our self-conjugate $4\times 4$ balanced-grid 16-copy substitution (band $[-22, +68]$) followed by $N^2$ (final $N = 71{,}680$, independently cross-checked in pure-integer `uint64` C# and vectorized `uint64` NumPy with zero floating-point operations)**:
  $$\kappa \ge 1.145416334685820 \qquad (+0.00282 \text{ above } 1.1426^*).$$
- **Under wider band $4\times 4[-38, +124] + N^2$ (pure-integer C# `CertWide`, 8.1s parallel)**:
  $$\kappa \ge 1.145749880773 \qquad (+0.00315 \text{ above } 1.1426^*).$$
- **Under converged $4\times 4[-60, +220]$ followed by $3\times 3[-220, +750]$ and $N$ (final $N = 161{,}280$, pure-integer C# `CertWide` parallel DP + exact Python `N4` & 80-digit outward-rounded `Decimal` certification)**:
  $$\kappa \ge 1.145886856897885 \qquad (+0.00329 \text{ above } 1.1426^*).$$

We also provide two smaller independently verified certificates that already beat `1.1426*`:
- `certificates/sq_p26_w17_t5_3.json` ($n = 237, W = 17$, full 64-bit `CertLow64`, 92.2M states, 4.7 min): $\kappa \ge 1.143100053289700$ ($3\times 3 + N^2$, zero-dependency Python verified in 7.2s).
- `certificates/uvsquircle_p260_w18_h_t5_3.json` ($n = 260, W = 18$, 246.9M states, 12.8 min): $\kappa \ge 1.143396006526635$ ($N^3$, 0.19s) and $\kappa \ge 1.144626586965681$ ($3\times 3 + N^3$).

---

## Mathematical Proofs

### 1. 2D Poset Realization, 90° Self-Conjugacy, and 180° Dual Symmetry
Let $S \subset (2\mathbb{Z}+1)^2$ be the 280-point set
$$S = \left\{(x, y) \in (2\mathbb{Z}+1)^2 : |x| \le 17,\; |y| \le 17,\; |5x + 3y|^{2.6} + |-3x + 5y|^{2.6} \le 109^{2.6}\right\}.$$
Map each $(x, y) \in S$ to integer coordinates $(u, v) = (5x + 3y,\; -3x + 5y)$, which are pairwise distinct since $\det\!\begin{pmatrix}5 & 3\\ -3 & 5\end{pmatrix} = 34 \neq 0$. Define strict linear orders
$$L_1 : (u_1, v_1) <_{L_1} (u_2, v_2) \iff (u_1 < u_2) \lor (u_1 = u_2 \land v_1 < v_2),$$
$$L_2 : (u_1, v_1) <_{L_2} (u_2, v_2) \iff (v_1 < v_2) \lor (v_1 = v_2 \land u_1 > u_2).$$
Then $P = L_1 \cap L_2$ has $(u_1, v_1) <_P (u_2, v_2) \iff (u_1 \le u_2 \land v_1 < v_2)$ and $\overline{P} = L_1 \cap L_2^{\text{rev}}$ has $(u_1, v_1) <_{\overline{P}} (u_2, v_2) \iff (u_1 < u_2 \land v_1 \ge v_2)$.

Because $S$ is invariant under 90° rotation $(x, y) \mapsto (-y, x)$, the coordinate map $\phi(u, v) = (-v, u)$ bijects the image of $S$ onto itself and satisfies
$$\phi(u_1, v_1) <_P \phi(u_2, v_2) \iff (-v_1 \le -v_2 \land u_1 < u_2) \iff (u_1, v_1) <_{\overline{P}} (u_2, v_2),$$
proving $\overline{P} \cong P$ and hence $e(\overline{P}) = e(P)$. Likewise $\tau(u, v) = (-u, -v)$ is an order-reversing involution $P \xrightarrow{\sim} P^{\text{op}}$, which yields the meet-in-the-middle identity for even $n = 2h$:
$$e(P) = \sum_{\substack{I \in J(P) \\ |I| = h}} e(I) \cdot e\big(\tau(P \setminus I)\big).$$
(For odd $n = 2h + 1$, every linear extension uniquely splits as a size-$h$ downset $I$, a minimal element $x \in \min(P \setminus I)$, and the complement downset $\tau(P \setminus (I \cup \{x\}))$ of size $h$, giving $e(P) = \sum_{|I|=h} \sum_{x \in \min(P\setminus I)} e(I)\cdot e(\tau(P \setminus (I \cup \{x\})))$.)

### 2. Wreath-Product Outer Substitution Theorem ($Q[P]$)
Let $Q$ be any $m$-element 2D poset realized by $(q_u, q_v)$ and $P$ be any $n$-element 2D poset realized by $(p_u, p_v)$. Scaling the outer coordinates by a large integer $M > \max(|p_u|, |p_v|)$ and forming $(M q_u + p_u, M q_v + p_v)$ (with strict tie-breaking matching $L_1, L_2$) yields a 2D poset $Q[P]$ on $mn$ elements whose conjugate is $\overline{Q}[\overline{P}]$.

Any linear extension of $Q[P]$ is uniquely specified by (i) choosing the $mn$-element interleaving pattern of the $m$ copies of $P$ respecting $Q$ (which coincides with a linear extension of $Q[C_n]$, counted by $W(Q, n) := e(Q[C_n])$), and (ii) independently choosing a linear extension of $P$ inside each of the $m$ blocks ($e(P)^m$ choices). Hence
$$e(Q[P]) = W(Q, n)\, e(P)^m, \qquad e(\overline{Q[P]}) = W(\overline{Q}, n)\, e(\overline{P})^m,$$
and therefore
$$\kappa(Q[P]) = \kappa(P) \cdot \left(\frac{W(Q, n)\, W(\overline{Q}, n)\, (n!)^m}{(mn)!}\right)^{1/(mn)} = \kappa(P)\cdot \kappa(Q[C_n]).$$

Taking $Q = G_r = \{0, \dots, r-1\}^2$ with the balanced order $(u_1 \le u_2 \land v_1 < v_2)$ gives a self-conjugate $r^2$-element 2D poset ($W(G_r, n) = W(\overline{G_r}, n)$) whose chain-blowup $G_r[C_n]$ consists of $r$ chains $A_0, \dots, A_{r-1}$ of length $rn$ subject to: whenever chain $k$ places element $> vn$, every chain $j < k$ must already have placed at least $vn$ elements (i.e., $a_j \ge \lfloor(a_k - 1)/n\rfloor n$). Counting paths in any subset of valid states (such as the band $-\text{lo} \le a_k - a_{k+1} \le \text{hi}$) counts a subset of valid linear extensions of $G_r[C_n]$ and therefore produces a rigorous integer lower bound $\underline{W}_{\text{band}}(G_r, n) \le W(G_r, n)$.

### 3. Pure-Integer Round-Down Arithmetic Soundness
All DP counts use packed unsigned integer pairs $(M, E)$ representing $M \cdot 2^E$ with zero floating-point instructions:
- `CertLow` (52-bit $M$, 12-bit $E$), `CertLow32` (21-bit $M$, 11-bit $E$), `CertWide` (48-bit $M$, 16-bit $E$).
- In `Add`, aligning the smaller exponent by integer shift `mb >> (ea - eb)` computes $\lfloor m_b / 2^{e_a - e_b}\rfloor$, and overflow renormalization `sum >> 1` computes $\lfloor \text{sum}/2 \rfloor$, guaranteeing $\text{Val}(\text{Add}(a, b)) \le \text{Val}(a) + \text{Val}(b)$.
- In `Mul`, exact 128-bit integer product `(UInt128)ma * mb` is right-shifted by `bitLen - 52`, guaranteeing $\text{Val}(\text{Mul}(a, b)) \le \text{Val}(a)\cdot \text{Val}(b)$.
- Thus the final reported integer $M \cdot 2^E$ is an unconditional lower bound on $e(P)$.

---

## Reproduction & Verification Commands

All commands below use paths relative to this directory:

```bash
# 1. Build C# solver (.NET 10, zero external NuGet dependencies) and run 12 self-tests
dotnet build solver/SidorenkoSolver.csproj -c Release
./solver/bin/Release/net10.0/SidorenkoSolver --selftest

# 2. Run independent Python verifier unit tests (brute 2^n, N/2x3/3x3 wreath exactness, tamper rejection)
python tests/test_verify_sidorenko.py

# 3. Verify the N=280 champion certificate (zero floating-point error)
# Tier 1: Vignali-compatible N^3 (~0.25s, zero external Python deps) -> kappa >= 1.143819466291630
python verify_sidorenko.py --boost33 0 --nsteps 3 certificates/boxsquircle_p260_w18_n280_t5_3.json
# Tier 2: Exact Python int 3x3 + N^3 (~65s, zero external Python deps) -> kappa >= 1.144983104627169
python verify_sidorenko.py --boost33 1 --nsteps 3 certificates/boxsquircle_p260_w18_n280_t5_3.json
# Tier 3: Pure-integer uint64 4x4[-22,+68] + N^2 (~109s with NumPy) -> kappa >= 1.145416334685820
python verify_sidorenko.py --boost44 1 --band44 22 68 --nsteps 2 certificates/boxsquircle_p260_w18_n280_t5_3.json

# 4. (Optional) Recompute the N=280 certificate from scratch (~23 min on 32 threads, ~14.5 GB RAM)
./solver/bin/Release/net10.0/SidorenkoSolver --eval boxsquircle 2.6 17 109.0 5 3 1 --tilt 5 3 --threads 32 --val32 --boost33 --nsteps 2 --out reproduced_n280.json
```

---

## AI-Assistance Disclosure

This research, algorithmic design, solver implementation, and independent verification suite were developed with substantial assistance from an AI coding and mathematical research assistant. All mathematical claims, combinatorial identities, self-conjugacy checks, outer-boost wreath-product counts, and final lower bounds have been mechanically verified by deterministic pure-integer unit tests and independent zero-float verification scripts included in this bundle.
