# Independent Adversarial Review Opinion — `autocorr_c1c_v2` (`[Guo2027-1c-v2]`)

**Verdict:** **ACCEPT**

## 1. Claim & SOTA Comparison
- **Target constant:** $C_{1c}$ (Barnard–Steinerberger autocorrelation constant, `constants/1c.md`).
- **Claimed upper bound:** $C_{1c} \le 821477/2000000 = 0.4107385$.
- **Live upstream SOTA:** `[Kin2027-1c]` ($410739/1000000 = 0.410739^*$), strictly beaten by $1/2000000 = 5.0 \times 10^{-7}$ (and `[Guo2027-1c]` $20537/50000 = 0.410740^*$ beaten by $1.5 \times 10^{-6}$).

## 2. Analytic & Mathematical Audit
1. **Periodized reduction & moment bounds:** $\omega = 4493409458/10^9$, $L = 2\pi/\omega \in (1.39831, 1.39832)$ certified independently via Machin $\pi$ (V1) and Størmer–Gauss 4-term arctan $\pi$ (V2). All $M_j$ upper bounds use conservative outward-rounded trig intervals (`trig_maclaurin_v1` vs `trig_squaring_v2`).
2. **Degree-28 LP positive-Fourier kernel ($B \le 30$):** Verified $p_j \ge 0$, $\sum p_j = 1$, $\sum p_j (j\omega)^2/2 \le 30$, $P(\theta) \ge 0$ globally, $P \ge 55/100$ on $[0, 11/100]$, $P \ge 125/1000$ on $[0, 245/1000]$, and $u_{\mathrm{calc}} \le u = 403312/10^6$ via exact Bernstein (7 leaves) and Möbius–Descartes (7 nodes).
3. **Exact far-doubling dispersion denominator $\varphi_{\mathrm{far,dbl}}$:** Both verifiers explicitly verify $0 < d_{\mathrm{far}} := L_{\mathrm{lo}} - 1 - 2R_{\mathrm{short}} \le L_{\mathrm{lo}}/2$ and $\varphi_{\mathrm{far,dbl}} := 1 - \cos(\omega d_{\mathrm{far}}) \ge 1/2$, then take the outward-rounded rational ceiling $\lceil 1/\varphi_{\mathrm{far,dbl}} \rceil_{10^{-18}}$ for the excess term $\delta/a$. Because $\varphi(z + L) = \varphi(z)$ on $\mathbb{T}_{2L}$, the folded excess mass on $|z|_L > L - 1 - 2R_{\mathrm{short}}$ is strictly bounded by $\delta / \varphi_{\mathrm{far,dbl}}$ with zero hidden factor loss.
4. **Annulus cutoff & quarter-thousandth monotone ladder:** $L_{\mathrm{lo}} - 3983/10000 > 1$ is verified explicitly; all 26 bands have non-increasing $r_{4k}/4000 \in [0.01200, 0.03200]$, contiguous $g \in [0, 271/1000]$, and final coverage $U - J(r_{\mathrm{last}}) < 271/1000$.
5. **Minorants:** All 84 signed trigonometric minorants (scale $10^{10}$, `arc` deg 28–36, `ann` deg 46–54) pass exact pointwise positivity across 3,973 Bernstein leaves (V1) and 4,188 Möbius–Descartes nodes (V2).

## 3. Verification & Adversarial Controls
- `audit_verifiers_ast.py`: 0 violations in V1 and V2 (`fractions`/`math` banned in V2), 0 shared non-`main` top-level definitions.
- `verify_c1c_v1.py`: PASSED (`4,266` subboxes, min margin $\ge +1.428 \times 10^{-6}$).
- `verify_c1c_v2.py`: PASSED (`4,868` subboxes, min margin $\ge +1.871 \times 10^{-6}$).
- `tests/test_verify_c1c.py`: 1 positive control + 16/16 planted-error negative controls dual-rejected under `py -B -O -I -S -W error`.
- Leak scan & line endings: 0 local-path/username leaks, pure LF across all files, `SHA256SUMS.txt` verified.
