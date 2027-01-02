#!/usr/bin/env python3
"""
Adversarial Negative-Control & Dual-Agreement Test Suite for C_70a v2.
Tests 18 planted adversarial mutations; BOTH V1 and V2 must reject EVERY mutation,
and BOTH V1 and V2 must accept the genuine certificate.
"""
import copy
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_c70a_v2_v1 as v1
import verify_c70a_v2_v2 as v2

CERT_PATH = os.path.join(HERE, "certificates", "c70a_v2_record.json")


def load_base():
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        return json.load(fh)


def run_both_expect_reject(name, payload, raw_text=None):
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as tf:
        if raw_text is not None:
            tf.write(raw_text)
        else:
            json.dump(payload, tf)
        tmp_path = tf.name
    try:
        r1 = False
        try:
            v1.verify_certificate(tmp_path, quiet=True)
        except Exception:
            r1 = True
        r2 = False
        try:
            v2.run_v2_audit(tmp_path, quiet=True)
        except Exception:
            r2 = True
        status = "PASS" if (r1 and r2) else "FAIL"
        print(f"  [{status}] {name:42s} (V1_rej={r1}, V2_rej={r2})")
        return r1 and r2
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)


def main():
    print("=== Running C_70a v2 Positive Control (Dual Engines) ===")
    res1 = v1.verify_certificate(CERT_PATH, quiet=True)
    res2 = v2.run_v2_audit(CERT_PATH, quiet=True)
    if res1["sha256"] != res2["sha256"]:
        raise RuntimeError("SHA-256 mismatch between V1 and V2")
    print(f"  [PASS] Genuine certificate accepted by both V1 and V2 (sha256={res1['sha256'][:16]}...)")

    print("\n=== Running 18 Adversarial Negative Controls ===")
    base = load_base()
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        raw_src = fh.read()
    controls = []

    # 1. Float literal in JSON
    controls.append(("01_float_literal_in_json", None, raw_src.replace('"surrogate_order_M": 8', '"surrogate_order_M": 8.0')))
    # 2. Duplicate JSON key
    controls.append(("02_duplicate_json_key", None, raw_src.replace('"surrogate_order_M": 8,', '"surrogate_order_M": 8, "surrogate_order_M": 8,')))
    # 3. Wrong schema
    m = copy.deepcopy(base); m["schema"] = "c70a_cub2_v1"
    controls.append(("03_wrong_schema", m, None))
    # 4. C_70_upper equal to SOTA
    m = copy.deepcopy(base); m["target_bounds"]["C_70_upper"] = [216899, 125000]
    controls.append(("04_target_equals_sota", m, None))
    # 5. Over-claimed C_70_upper (below true 1.7349926...)
    m = copy.deepcopy(base); m["target_bounds"]["C_70_upper"] = [173499, 100000]
    controls.append(("05_overclaimed_C70_upper", m, None))
    # 6. Over-claimed L_sym_upper (below true 0.2968557...)
    m = copy.deepcopy(base); m["target_bounds"]["L_sym_upper"] = [296855, 1000000]
    controls.append(("06_overclaimed_Lsym_upper", m, None))
    # 7. Non-1D-collapsible h7_2(k=24) (exact threshold is k <= 23!)
    m = copy.deepcopy(base); m["basis_terms"][1]["k"] = 24
    controls.append(("07_non_1d_collapsible_h7_2_k24", m, None))
    # 8. Non-1D-collapsible h5_15(k=11) (exact threshold is k <= 10!)
    m = copy.deepcopy(base)
    for t in m["basis_terms"]:
        if t["kind"] == "h5_15":
            t["k"] = 11
            break
    controls.append(("08_non_1d_collapsible_h5_15_k11", m, None))
    # 9. Unknown basis family kind
    m = copy.deepcopy(base); m["basis_terms"][1]["kind"] = "quart2_invalid"
    controls.append(("09_unknown_basis_kind", m, None))
    # 10. Negative weight
    m = copy.deepcopy(base); m["basis_terms"][1]["weight"] = [-1, 100]
    controls.append(("10_negative_basis_weight", m, None))
    # 11. Zero pole on non-const term
    m = copy.deepcopy(base); m["basis_terms"][1]["pole"] = [0, 1]
    controls.append(("11_zero_pole_non_const", m, None))
    # 12. Lower const weight below 1 (violates op_L at t=0)
    m = copy.deepcopy(base); m["basis_terms"][0]["weight"] = [999999, 1000000]
    controls.append(("12_const_weight_below_1_opL_t0", m, None))
    # 13. Bump h_param_c by +1/100 (violates op_L/op_R)
    m = copy.deepcopy(base); m["h_param_c"] = [3069, 2000]
    controls.append(("13_bumped_h_param_c_op_fail", m, None))
    # 14. Shave C0 down by -1/1000 (violates env_L)
    m = copy.deepcopy(base)
    m["upper_envelope"]["C0"] = [m["upper_envelope"]["C0"][0] - m["upper_envelope"]["C0"][1] // 1000, m["upper_envelope"]["C0"][1]]
    controls.append(("14_shaved_C0_envL_fail", m, None))
    # 15. Shave C2 down by -1/1000 (violates env_R at v=0)
    m = copy.deepcopy(base)
    m["upper_envelope"]["C2"] = [m["upper_envelope"]["C2"][0] - m["upper_envelope"]["C2"][1] // 1000, m["upper_envelope"]["C2"][1]]
    controls.append(("15_shaved_C2_envR_v0_fail", m, None))
    # 16. Shave j0 down by -1/10000 (violates disc_j < 0)
    m = copy.deepcopy(base)
    m["entropy_quadratic_envelope"]["j0"] = [m["entropy_quadratic_envelope"]["j0"][0] - m["entropy_quadratic_envelope"]["j0"][1] // 10000, m["entropy_quadratic_envelope"]["j0"][1]]
    controls.append(("16_shaved_j0_disc_fail", m, None))
    # 17. Non-positive v0
    m = copy.deepcopy(base); m["entropy_quadratic_envelope"]["v0"] = [0, 1]
    controls.append(("17_zero_v0_fail", m, None))
    # 18. Invalid surrogate order M = 0
    m = copy.deepcopy(base); m["surrogate_order_M"] = 0
    controls.append(("18_invalid_surrogate_M0", m, None))

    passed = sum(1 for name, payload, raw_text in controls if run_both_expect_reject(name, payload, raw_text))
    print(f"\nNegative controls dual-rejected: {passed}/{len(controls)}")
    if passed != len(controls):
        sys.exit(1)
    print("=== ALL 18/18 ADVERSARIAL NEGATIVE CONTROLS DUAL-REJECTED ===")


if __name__ == "__main__":
    main()
