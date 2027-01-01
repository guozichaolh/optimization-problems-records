#!/usr/bin/env python3
"""
Positive + 12 planted-error negative control tests for both verify_c42a_v1.py
and verify_c42a_v2.py (every negative control MUST be dual-rejected by V1 and V2).
"""
import gzip
import lzma
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import verify_c42a_v1 as v1
import verify_c42a_v2 as v2

SLAB_DIR = os.path.join(ROOT, "certificates", "slabs")


def load_slab_xz(idx: int):
    path = os.path.join(SLAB_DIR, f"slab_{idx:02d}.txt.xz")
    with lzma.open(path, "rt", encoding="ascii") as f:
        hdr = f.readline().strip()
        lines = [ln.strip() for ln in f if ln.strip()]
    return hdr, lines


def expect_dual_reject(name: str, fn_v1, fn_v2) -> None:
    v1_rej = False
    v2_rej = False
    try:
        fn_v1()
    except Exception:
        v1_rej = True
    try:
        fn_v2()
    except Exception:
        v2_rej = True
    if not (v1_rej and v2_rej):
        raise RuntimeError(f"Negative control {name} FAILED: v1_rej={v1_rej}, v2_rej={v2_rej}")
    print(f"  [PASS] {name}: dual-rejected by V1 and V2")


def main() -> None:
    print("Loading slab 0..2 .xz files for fast positive + negative control suite...")
    slabs = [load_slab_xz(i) for i in range(3)]
    s0_hdr, s0_lines = slabs[0]

    # Positive control on global theorems + slab 0
    v1.verify_global_identities()
    v2.audit_global_theorems()
    r1 = v1.verify_slab_lines((0, s0_hdr, s0_lines))
    r2 = v2.run_slab_worker((0, s0_hdr, s0_lines))
    if r1[3] != r2[3] or r1[3] <= 0:
        raise RuntimeError(f"Positive control mismatch: V1={r1[3]}, V2={r2[3]}")
    print(f"  [PASS] positive_control_slab0: dual-accepted ({r1[3]} leaves)")

    # Helper to write a tiny temp cert file for top-level structural checks
    def test_file_mutation(name: str, text: str):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="ascii") as tf:
            tf.write(text)
            tmp_path = tf.name
        try:
            expect_dual_reject(
                name,
                lambda: v1.verify_certificate(tmp_path, workers=1),
                lambda: v2.check_certificate_dec(tmp_path, procs=1),
            )
        finally:
            os.unlink(tmp_path)

    s0_block = s0_hdr + "\n" + "\n".join(s0_lines) + "\n"

    # 1. Wrong q in header
    test_file_mutation("neg_01_wrong_q", "C42A_LB_CERT 5045 10000 1\n" + s0_block)

    # 2. Short t coverage (only slab 0, ends at 600 < 6223)
    test_file_mutation("neg_02_short_coverage", "C42A_LB_CERT 5044 10000 1\n" + s0_block)

    # 3. Gap in t coverage (start at 1 instead of 0)
    p = s0_hdr.split()
    gap_hdr = f"SLAB 1 {p[2]} {p[3]} {p[4]} {p[5]}"
    test_file_mutation("neg_03_slab_gap", "C42A_LB_CERT 5044 10000 1\n" + gap_hdr + "\n" + "\n".join(s0_lines) + "\n")

    # 4. Bad iHi (reduced to 1 on slab 1 where tHi=1200)
    s1_hdr, s1_lines = slabs[1]
    p1 = s1_hdr.split()
    bad_ihi_hdr = f"SLAB {p1[1]} {p1[2]} 1 {p1[4]} {p1[5]}"
    expect_dual_reject(
        "neg_04_bad_iHi",
        lambda: v1.verify_slab_lines((1, bad_ihi_hdr, s1_lines)),
        lambda: v2.run_slab_worker((1, bad_ihi_hdr, s1_lines)),
    )

    # 5. Bad vHi (tightened below fixed point)
    bad_vhi_hdr = f"SLAB {p1[1]} {p1[2]} {p1[3]} {p1[4]} {int(p1[5]) - 10000000}"
    expect_dual_reject(
        "neg_05_bad_vHi",
        lambda: v1.verify_slab_lines((1, bad_vhi_hdr, s1_lines)),
        lambda: v2.run_slab_worker((1, bad_vhi_hdr, s1_lines)),
    )

    # 6. Bad vLo (inflated above vLo_calc)
    bad_vlo_hdr = f"SLAB {p1[1]} {p1[2]} {p1[3]} {int(p1[4]) + 10000000} {p1[5]}"
    expect_dual_reject(
        "neg_06_bad_vLo",
        lambda: v1.verify_slab_lines((1, bad_vlo_hdr, s1_lines)),
        lambda: v2.run_slab_worker((1, bad_vlo_hdr, s1_lines)),
    )

    # 7. Truncated tree (drop last token)
    expect_dual_reject(
        "neg_07_truncated_tree",
        lambda: v1.verify_slab_lines((0, s0_hdr, s0_lines[:-1])),
        lambda: v2.run_slab_worker((0, s0_hdr, s0_lines[:-1])),
    )

    # 8. Trailing token after complete tree
    expect_dual_reject(
        "neg_08_trailing_token",
        lambda: v1.verify_slab_lines((0, s0_hdr, s0_lines + ["L 0 -1"])),
        lambda: v2.run_slab_worker((0, s0_hdr, s0_lines + ["L 0 -1"])),
    )

    # 9. Invalid split dimension S 8
    bad_dim_lines = list(s0_lines)
    for i, ln in enumerate(bad_dim_lines):
        if ln.startswith("S "):
            bad_dim_lines[i] = "S 8"
            break
    expect_dual_reject(
        "neg_09_bad_split_dim",
        lambda: v1.verify_slab_lines((0, s0_hdr, bad_dim_lines)),
        lambda: v2.run_slab_worker((0, s0_hdr, bad_dim_lines)),
    )

    # 10. Forged leaf rule 0 on a non-rule-0 box
    forged_r0 = list(s0_lines)
    for i, ln in enumerate(forged_r0):
        if ln.startswith("L 2 ") or ln.startswith("L 3 ") or ln.startswith("L 1 "):
            forged_r0[i] = "L 0 -1"
            break
    expect_dual_reject(
        "neg_10_forged_rule0_leaf",
        lambda: v1.verify_slab_lines((0, s0_hdr, forged_r0)),
        lambda: v2.run_slab_worker((0, s0_hdr, forged_r0)),
    )

    # 11. Forged separating hyperplane (flip sign of ex, ey on an L 3 leaf)
    forged_r3 = None
    target_hdr = s0_hdr
    for shdr, slines in slabs[:5]:
        for i, ln in enumerate(slines):
            if ln.startswith("L 3 "):
                toks = ln.split()
                toks[4] = str(-int(toks[4]))
                toks[5] = str(-int(toks[5]))
                forged_r3 = list(slines)
                forged_r3[i] = " ".join(toks)
                target_hdr = shdr
                break
        if forged_r3 is not None:
            break
    if forged_r3 is None:
        raise RuntimeError("No L 3 leaf found in slabs 0..4 for neg_11")
    expect_dual_reject(
        "neg_11_flipped_hyperplane_L3",
        lambda: v1.verify_slab_lines((0, target_hdr, forged_r3)),
        lambda: v2.run_slab_worker((0, target_hdr, forged_r3)),
    )

    # 12. Out-of-range m2Mode (14) on an L 2 leaf
    bad_m2 = list(s0_lines)
    for i, ln in enumerate(bad_m2):
        if ln.startswith("L 2 "):
            toks = ln.split()
            toks[3] = "14"
            bad_m2[i] = " ".join(toks)
            break
    expect_dual_reject(
        "neg_12_invalid_m2_mode",
        lambda: v1.verify_slab_lines((0, s0_hdr, bad_m2)),
        lambda: v2.run_slab_worker((0, s0_hdr, bad_m2)),
    )

    print("ALL 13 TESTS PASSED (1 positive control + 12/12 dual-rejected negative controls).")


if __name__ == "__main__":
    main()
