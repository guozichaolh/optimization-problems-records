# Problem `3a` (Gyarmati–Hennecart–Ruzsa Sum–Difference Constant $C_{3a}$) — World Record Upper Bound (v2)

**Certified Bound (All Finite Abelian Groups, `max_witness_scale = 1`):**
$$
C_{3a} \le \frac{62009489693443}{47671411513064} = 1.300768903736986\ldots^*
$$
- **Prior SOTA (`[Pan2026-3a]`):** $\frac{37417236348254}{28708618174017} = 1.303345083398\ldots^*$
- **Improvement:** `$-2.576180e-03` across all finite abelian groups (`max_witness_scale = 1`)
- **Certificate:** `certificates/cert_c3a_record.json` (93,370 bytes, pure integer JSON, `367` active subspaces, `5` active 3-copy non-Shannon cuts, `31` shifted grid cuts)

## Quick Verification (< 0.5 seconds, pure Python 3 stdlib)

```bash
python3 -B -O -I -S -W error audit_verifiers_ast.py
python3 -B -O -I -S -W error verify_c3a_v1.py certificates/cert_c3a_record.json
python3 -B -O -I -S -W error verify_c3a_v2.py certificates/cert_c3a_record.json
python3 -B -O -I -S -W error tests/test_verify_c3a.py
```
