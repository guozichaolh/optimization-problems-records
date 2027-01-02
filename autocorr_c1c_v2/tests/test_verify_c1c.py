#!/usr/bin/env python3
"""
Dual-Verifier Positive + 16 Planted-Error Negative-Control Test Suite for Constant 1c (v2).
Runs both `verify_c1c_v1.py` and `verify_c1c_v2.py` independently on every test case.
"""
import copy
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from verify_c1c_v1 import VerifyC1cV1Error, verify_certificate_v1
from verify_c1c_v2 import AuditV2Failure, run_audit_v2


def run_both_expect_fail(payload_bytes, label):
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "bad_cert.json"
        p.write_bytes(payload_bytes)
        v1_rej = False
        try:
            verify_certificate_v1(p, quiet=True)
        except VerifyC1cV1Error:
            v1_rej = True
        v2_rej = False
        try:
            run_audit_v2(p, quiet=True)
        except AuditV2Failure:
            v2_rej = True
        if not (v1_rej and v2_rej):
            raise RuntimeError(f"Negative control '{label}' FAILED: v1_rej={v1_rej}, v2_rej={v2_rej}")
        print(f"  [PASS] Negative control rejected by both V1 & V2: {label}")


def main():
    cert_path = ROOT / "certificates" / "c1c_record_v2.json"
    print("1. Positive control (main certificate):")
    r1 = verify_certificate_v1(cert_path, quiet=True)
    r2 = run_audit_v2(cert_path, quiet=True)
    if r1["sha256"] != r2["sha256"]:
        raise RuntimeError("SHA-256 mismatch between V1 and V2")
    if (r1["m"].numerator, r1["m"].denominator) != r2["m"]:
        raise RuntimeError(f"Bound mismatch: V1={r1['m']} vs V2={r2['m']}")
    print(f"  [PASS] Positive control: V1 & V2 both CERTIFIED m={r1['m']} (sha256={r1['sha256'][:16]}...)")

    base = json.loads(cert_path.read_text(encoding="utf-8"))

    print("2. Planted-error negative controls (16 cases):")

    # 1. Bound ties live SOTA [Kin2027-1c]
    c1 = copy.deepcopy(base)
    c1["m"] = [410739, 1000000]
    run_both_expect_fail(json.dumps(c1).encode("utf-8"), "01_sota_tie_rejected")

    # 2. Float literal injected in JSON
    raw_fl = cert_path.read_text(encoding="utf-8").replace('"B": 30', '"B": 30.0', 1)
    run_both_expect_fail(raw_fl.encode("utf-8"), "02_float_literal_rejected")

    # 3. Duplicate JSON key
    raw_dup = cert_path.read_text(encoding="utf-8").replace('"B": 30,', '"B": 30, "B": 30,', 1)
    run_both_expect_fail(raw_dup.encode("utf-8"), "03_duplicate_key_rejected")

    # 4. Negative kernel coefficient
    c4 = copy.deepcopy(base)
    c4["kernel_num"][6] = -1
    c4["kernel_num"][0] += 1
    run_both_expect_fail(json.dumps(c4).encode("utf-8"), "04_negative_kernel_coeff")

    # 5. Kernel coefficients do not sum to kernel_den
    c5 = copy.deepcopy(base)
    c5["kernel_num"][0] += 1
    run_both_expect_fail(json.dumps(c5).encode("utf-8"), "05_kernel_sum_mismatch")

    # 6. Kernel B exceeds claimed B=30
    c6 = copy.deepcopy(base)
    c6["B"] = 29
    run_both_expect_fail(json.dumps(c6).encode("utf-8"), "06_kernel_B_exceeded")

    # 7. Corrupted kernel violating P(theta) >= 0
    c7 = copy.deepcopy(base)
    c7["kernel_num"][0] -= 500000
    c7["kernel_num"][1] += 500000
    run_both_expect_fail(json.dumps(c7).encode("utf-8"), "07_kernel_positivity_violated")

    # 8. Corrupted minorant cos[0] violating pointwise lower-bound inequality
    c8 = copy.deepcopy(base)
    c8["minorants"][0]["cos"][0] += 10 ** 8
    run_both_expect_fail(json.dumps(c8).encode("utf-8"), "08_minorant_pointwise_violated")

    # 9. Corrupted arc knot (too small)
    c9 = copy.deepcopy(base)
    c9["minorants"][0]["knots"][1] -= 10 ** 10
    run_both_expect_fail(json.dumps(c9).encode("utf-8"), "09_arc_knot_invalid")

    # 10. Non-monotone radius in PLAN
    c10 = copy.deepcopy(base)
    c10["plan"][1][0] = c10["plan"][0][0] + 2
    run_both_expect_fail(json.dumps(c10).encode("utf-8"), "10_non_monotone_radius")

    # 11. Gap in PLAN g-coverage
    c11 = copy.deepcopy(base)
    c11["plan"][2][1] += 1
    run_both_expect_fail(json.dumps(c11).encode("utf-8"), "11_plan_coverage_gap")

    # 12. Truncated final PLAN g_hi failing U - J(r_last) coverage
    c12 = copy.deepcopy(base)
    c12["plan"][-1][2] = 250
    run_both_expect_fail(json.dumps(c12).encode("utf-8"), "12_final_g_hi_incomplete")

    # 13. Non-empty sin array on ann minorant
    c13 = copy.deepcopy(base)
    for row in c13["minorants"]:
        if row["kind"] == "ann":
            row["sin"] = [0] * (len(row["cos"]) - 1)
            break
    run_both_expect_fail(json.dumps(c13).encode("utf-8"), "13_ann_nonempty_sin")

    # 14. Inflated p_mid violating kernel window bound on [0, z_mid]
    c14 = copy.deepcopy(base)
    c14["p_mid"] = [400, 1000]
    run_both_expect_fail(json.dumps(c14).encode("utf-8"), "14_kernel_p_mid_violated")

    # 15. Corrupted delta below moment(1)
    c15 = copy.deepcopy(base)
    c15["delta"] = [1, 10 ** 8]
    run_both_expect_fail(json.dumps(c15).encode("utf-8"), "15_delta_below_moment1")

    # 16. Schema tag tampering
    c16 = copy.deepcopy(base)
    c16["schema"] = "c1c_fake_schema"
    run_both_expect_fail(json.dumps(c16).encode("utf-8"), "16_schema_mismatch")

    print("=== ALL 17 TESTS PASSED (1 POSITIVE + 16/16 DUAL-REJECTED NEGATIVE CONTROLS) ===")


if __name__ == "__main__":
    main()
