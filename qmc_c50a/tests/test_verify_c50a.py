#!/usr/bin/env python3
"""
Positive control + 13 planted-error negative controls for C_50a dual zero-float
verifiers (verify_c50a_v1.py and verify_c50a_v2.py).
Every negative control MUST be rejected by BOTH V1 and V2.
"""
import copy
import json
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import verify_c50a_v1 as v1
import verify_c50a_v2 as v2

CERT_PATH = os.path.join(ROOT, "certificates", "cert_c50a_record.json")


def expect_dual_reject(name: str, fn1, fn2) -> None:
    r1 = False
    r2 = False
    try:
        fn1()
    except Exception:
        r1 = True
    try:
        fn2()
    except Exception:
        r2 = True
    if not (r1 and r2):
        raise RuntimeError(f"Negative control {name} FAILED: v1_rej={r1}, v2_rej={r2}")
    print(f"  [PASS] {name}: dual-rejected by V1 and V2")


def main() -> None:
    cert, _ = v1.load_exact_json(CERT_PATH)
    # 1. Positive control (check exact Pauli 8x8 + Bell 4x4 + schema on V1 and V2)
    v1.check_pauli_8x8(False)
    v1.check_bell_4x4(False)
    v2.verify_pauli_bitops(False)
    v2.verify_bell_bitops(False)
    print("  [PASS] positive_control_pauli_bell: dual-accepted by V1 and V2")

    # NC01: weight_sum mismatch
    c1 = copy.deepcopy(cert)
    c1["components"][0]["weight_num"] += 1
    expect_dual_reject("NC01_weight_sum_mismatch", lambda: v1.verify_c50a_cert(c1), lambda: v2.run_v2_verification(c1))

    # NC02: negative weight
    c2 = copy.deepcopy(cert)
    c2["components"][0]["weight_num"] = -1
    expect_dual_reject("NC02_negative_weight", lambda: v1.verify_c50a_cert(c2), lambda: v2.run_v2_verification(c2))

    # NC03: broken tangent Pythagorean frame
    c3 = copy.deepcopy(cert)
    c3["components"][0]["frame"] = [4059, 4061, 5741]
    expect_dual_reject("NC03_broken_tangent_frame", lambda: v1.verify_c50a_cert(c3), lambda: v2.run_v2_verification(c3))

    # NC04: broken Bloch Pythagorean triple
    c4 = copy.deepcopy(cert)
    for comp in c4["components"]:
        if comp["kind"] == "hyb_ps_unif":
            comp["bloch_triple"] = [112, 16, 113]
            break
    expect_dual_reject("NC04_broken_bloch_triple", lambda: v1.verify_c50a_cert(c4), lambda: v2.run_v2_verification(c4))

    # NC05: hyb_ps_unif tau_a < 1/2 (violates vertex-disjoint matching!)
    c5 = copy.deepcopy(cert)
    for comp in c5["components"]:
        if comp["kind"] == "hyb_ps_unif":
            comp["tau_a"] = [49, 100]
            break
    expect_dual_reject("NC05_hyb_ps_unif_tau_lt_half", lambda: v1.verify_c50a_cert(c5), lambda: v2.run_v2_verification(c5))

    # NC06: hyb_ps_unif degenerate tau_a >= tau_b
    c6 = copy.deepcopy(cert)
    for comp in c6["components"]:
        if comp["kind"] == "hyb_ps_unif":
            comp["tau_b"] = comp["tau_a"]
            break
    expect_dual_reject("NC06_hyb_ps_unif_degenerate_tau", lambda: v1.verify_c50a_cert(c6), lambda: v2.run_v2_verification(c6))

    # NC07: degenerate threshold bin a >= b
    c7 = copy.deepcopy(cert)
    c7["components"][0]["b"] = c7["components"][0]["a"]
    expect_dual_reject("NC07_degenerate_ab_bin", lambda: v1.verify_c50a_cert(c7), lambda: v2.run_v2_verification(c7))

    # NC08: threshold bin b > 1/2
    c8 = copy.deepcopy(cert)
    c8["components"][0]["b"] = [51, 100]
    expect_dual_reject("NC08_bin_b_gt_half", lambda: v1.verify_c50a_cert(c8), lambda: v2.run_v2_verification(c8))

    # NC09: corrupted 8x8 Pauli triangle identity
    expect_dual_reject("NC09_corrupted_pauli_8x8", lambda: v1.verify_c50a_cert(cert, corrupt_pauli=True), lambda: v2.run_v2_verification(cert, corrupt_pauli=True))

    # NC10: corrupted 4x4 Bell rank-1 identity
    expect_dual_reject("NC10_corrupted_bell_4x4", lambda: v1.verify_c50a_cert(cert, corrupt_bell=True), lambda: v2.run_v2_verification(cert, corrupt_bell=True))

    # NC11: overtight claimed_lb = 626/1000 = 0.626 (strictly above curve infimum!)
    c11 = copy.deepcopy(cert)
    c11["claimed_lb"] = [626, 1000]
    expect_dual_reject("NC11_overtight_claimed_lb", lambda: v1.verify_c50a_cert(c11), lambda: v2.run_v2_verification(c11))

    # NC12: JSON float literal injection
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        tf.write('{"claimed_lb": [0.625, 1]}\n')
        p_fl = tf.name
    try:
        expect_dual_reject("NC12_json_float_injection", lambda: v1.load_exact_json(p_fl), lambda: v2.read_strict_json(p_fl))
    finally:
        os.unlink(p_fl)

    # NC13: JSON NaN constant injection
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        tf.write('{"claimed_lb": [NaN, 1]}\n')
        p_nan = tf.name
    try:
        expect_dual_reject("NC13_json_nan_injection", lambda: v1.load_exact_json(p_nan), lambda: v2.read_strict_json(p_nan))
    finally:
        os.unlink(p_nan)

    print("ALL 14 TESTS PASSED (1 positive control + 13/13 dual-rejected negative controls).")


if __name__ == "__main__":
    main()
