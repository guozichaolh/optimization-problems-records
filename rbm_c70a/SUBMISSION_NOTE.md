# Submission Note: Constant 70a ($C_{70} < 216899/125000 = 1.735192$, $L_{\mathrm{sym}} < 29689/100000 = 0.296890$)

## Summary
This self-contained dual-verified package establishes the first unconditional sub-$1.7352$ upper bound on Milman's reverse Brunn–Minkowski constant and the first unconditional sub-$0.2969$ upper bound on the symmetric slicing constant:

$$C_{70} \;\le\; \sqrt{\frac{19}{9}} \exp\!\left(\frac{1019131}{5000000} - \frac{1}{38}\right) \;=\; 1.7351912041\ldots \;<\; \frac{216899}{125000} \;=\; 1.735192,$$

$$L_{\mathrm{sym}} \;\le\; \sqrt{\frac{19}{36\pi e}} \exp\!\left(\frac{1019131}{5000000} - \frac{1}{38}\right) \;=\; 0.2968897230\ldots \;<\; \frac{29689}{100000} \;=\; 0.296890.$$

This improves upon `[Anon2026-70a]` ($1735731/1000000 = 1.735731^*$) by **$-5.39 \times 10^{-4}$** (and `[Col2026-70a]` $6943/4000 = 1.73575^*$ by **$-5.58 \times 10^{-4}$**) by introducing the cubic-denominator 1D-collapsible rational basis family `cub2(k, d)` $= r^{3k+2}/(r^3 + d)^k$ ($k \in \{6, 7\}$, symbolically proven 1D-collapsible via exact single-discriminant integer identities $4AC - B^2 > 0$ in symmetric variables $(u, y)$) paired with order-$M = 5$ `atanh` rational surrogates in a compact 10-term exact rational certificate (2,129 bytes).

## Contents
- `certificates/c70a_record.json` — Exact rational 10-term certificate (`schema: c70a_cub2_v1`, zero float literals).
- `verify_c70a_v1.py` — Standalone pure-Python-3-stdlib zero-float verifier V1 (`fractions.Fraction`, symmetric `(u, y)` 1D-collapse proof, exact integer Bernstein subdivision, Machin $\pi$, `Fraction` Taylor $\exp$).
- `verify_c70a_v2.py` — Independent, algorithmically orthogonal pure-Python-3-stdlib zero-float, zero-`fractions` verifier V2 (raw `(num, den)` pairs + $10^{40}$ decimal, `(u, w)` + SOS 1D-collapse proof, Möbius–Descartes positivity, Størmer–Gauss $\pi$, binary-squaring $\exp$).
- `audit_verifiers_ast.py` — Cross-verifier AST audit confirming 0 violations in V1/V2, `fractions` banned in V2, and 0 shared non-`main` definitions.
- `tests/test_verify_c70a.py` — Dual-verifier unit test suite (`12/12` passing, including `10/10` planted-error negative controls rejected by both V1 and V2).
- `PROOF.md` — Complete mathematical proof specification.
- `REVIEW_OPINION.md` — Independent adversarial technical audit (`APPROVED`).
- `VERIFICATION_LOG.txt` — Full local replay output under hardened `python3 -B -O -I -S`.
- `SHA256SUMS.txt` — LF-normalized SHA-256 checksums for all files in the bundle.

## Reproducibility Commands
```bash
python3 -B -O -I -S audit_verifiers_ast.py
python3 -B -O -I -S verify_c70a_v1.py certificates/c70a_record.json
python3 -B -O -I -S verify_c70a_v2.py certificates/c70a_record.json
python3 -B -m unittest -v tests/test_verify_c70a.py
```

## AI-Assistance Disclosure
The discovery of the cubic-denominator 1D-collapsible rational family `cub2`, compact LP certificate synthesis, order-$M = 5$ `atanh` surrogate derivation, dual algorithmically orthogonal zero-float Python 3 stdlib verifiers (`verify_c70a_v1.py`, `verify_c70a_v2.py`), AST cross-audit, and documentation were prepared with AI assistance, building on the Kipp–Milman Gaussian transport framework (`arXiv:2611.41211`), weighted convex lift transfer (`[NW2026-70a]`, `[Tir2026-70a-v2]`), and general 1D collapse / self-referential entropy-feedback framework of `[Col2026-70a]`. All verification replays, AST cross-audits, and negative controls were executed locally and pass with exit code 0. Marked `*` pending independent third-party replay.
