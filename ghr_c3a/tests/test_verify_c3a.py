"""
Independent positive + 14 planted-error negative control test suite
for verify_c3a_v1.py and verify_c3a_v2.py under strict -B -O -I -S -W error.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT_PATH = os.path.join(BASE_DIR, "certificates", "cert_c3a_record.json")
V1_PATH = os.path.join(BASE_DIR, "verify_c3a_v1.py")
V2_PATH = os.path.join(BASE_DIR, "verify_c3a_v2.py")


def run_verifier(script_path, cert_file):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", script_path, cert_file]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    return proc.returncode, proc.stdout.strip(), proc.stderr.strip()


def mut_neg_grid_weight(c):
    c["grid_ub_rows"][0][1] = -c["grid_ub_rows"][0][1]


def mut_neg_cone_weight(c):
    c["cone_ub_rows"][0][1] = -c["cone_ub_rows"][0][1]


def mut_tamper_P_int(c):
    c["P_int"] = c["P_int"] + 1


def mut_tamper_Q_int(c):
    c["Q_int"] = c["Q_int"] - 1


def mut_scale_2(c):
    c["max_witness_scale"] = 2


def mut_corrupt_anchor_wit(c):
    c["anchor_wits"][0][0]["exprs"][0][1][0] += 1


def mut_corrupt_ns5_mask_coeff(c):
    for row in c["cone_ub_rows"]:
        if row[0] == "ns5":
            row[5][0][1] += 1
            return
    raise RuntimeError("no ns5 row found")


def mut_corrupt_ns5_witness(c):
    for row in c["cone_ub_rows"]:
        if row[0] == "ns5":
            for ent in row[5]:
                if ent[3]["exprs"]:
                    ent[3]["exprs"][0][1][0] += 1
                    return
    raise RuntimeError("no ns5 witness found")


def mut_corrupt_submod_witness(c):
    for row in c["cone_ub_rows"]:
        if row[0] == "submod":
            row[6]["exprs"][0][1][0] += 1
            return
    raise RuntimeError("no submod row found")


def mut_corrupt_s3_perm(c):
    for row in c["cone_eq_rows"]:
        if row[0] == "perm":
            row[4] = [1, 0, 2, 3, 4, 5]
            return
    raise RuntimeError("no perm row found")


def mut_corrupt_m5_new_k(c):
    for row in c["grid_ub_rows"]:
        if row[0] in ("m5_new", "m5_new_sw"):
            row[2] = row[2] + 1
            return
    raise RuntimeError("no m5_new row found")


def mut_drop_grid_row(c):
    c["grid_ub_rows"].pop(0)


def mut_bool_injection(c):
    c["max_witness_scale"] = True


def mut_float_injection_raw(raw_text):
    if '"grid_N":30' in raw_text:
        return raw_text.replace('"grid_N":30', '"grid_N":30.0', 1)
    if '"grid_N": 30' in raw_text:
        return raw_text.replace('"grid_N": 30', '"grid_N": 30.0', 1)
    raise RuntimeError("grid_N token not found in raw JSON")


def main():
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        base_raw = fh.read()
    base_cert = json.loads(base_raw)

    passed = 0
    total = 0

    # 1. Positive control
    total += 1
    rc1, out1, err1 = run_verifier(V1_PATH, CERT_PATH)
    rc2, out2, err2 = run_verifier(V2_PATH, CERT_PATH)
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"Positive control failed: V1={rc1} ({err1}), V2={rc2} ({err2})")
    if "186742211462140/143371105730913" not in out1 or "186742211462140/143371105730913" not in out2:
        raise RuntimeError(f"Bound mismatch: {out1} vs {out2}")
    print("[PASS] 01_positive_control (V1 & V2 agree on exact bound 186742211462140/143371105730913)")
    passed += 1

    neg_muts = [
        ("02_neg_grid_weight", mut_neg_grid_weight),
        ("03_neg_cone_weight", mut_neg_cone_weight),
        ("04_tamper_P_int", mut_tamper_P_int),
        ("05_tamper_Q_int", mut_tamper_Q_int),
        ("06_scale_2_rejected", mut_scale_2),
        ("07_corrupt_anchor_wit", mut_corrupt_anchor_wit),
        ("08_corrupt_ns5_mask_coeff", mut_corrupt_ns5_mask_coeff),
        ("09_corrupt_ns5_witness", mut_corrupt_ns5_witness),
        ("10_corrupt_submod_witness", mut_corrupt_submod_witness),
        ("11_corrupt_s3_perm", mut_corrupt_s3_perm),
        ("12_corrupt_m5_new_k", mut_corrupt_m5_new_k),
        ("13_drop_grid_row", mut_drop_grid_row),
        ("14_bool_injection", mut_bool_injection),
    ]

    with tempfile.TemporaryDirectory() as td:
        for name, fn in neg_muts:
            total += 1
            mutated = copy.deepcopy(base_cert)
            fn(mutated)
            tmp_path = os.path.join(td, name + ".json")
            with open(tmp_path, "w", encoding="utf-8", newline="\n") as fh:
                json.dump(mutated, fh)
            rc1, _, _ = run_verifier(V1_PATH, tmp_path)
            rc2, _, _ = run_verifier(V2_PATH, tmp_path)
            if rc1 == 0 or rc2 == 0:
                raise RuntimeError(f"Negative control {name} NOT dual-rejected: V1={rc1}, V2={rc2}")
            print(f"[PASS] {name} (dual-rejected: V1 rc={rc1}, V2 rc={rc2})")
            passed += 1

        # 15. Raw float injection in JSON
        total += 1
        tmp_path = os.path.join(td, "15_float_injection.json")
        with open(tmp_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(mut_float_injection_raw(base_raw))
        rc1, _, _ = run_verifier(V1_PATH, tmp_path)
        rc2, _, _ = run_verifier(V2_PATH, tmp_path)
        if rc1 == 0 or rc2 == 0:
            raise RuntimeError(f"Negative control 15_float_injection NOT dual-rejected: V1={rc1}, V2={rc2}")
        print(f"[PASS] 15_float_injection (dual-rejected: V1 rc={rc1}, V2 rc={rc2})")
        passed += 1

    print(f"TEST_SUITE_PASS: {passed}/{total} checks passed (1 positive + {total - 1} dual-rejected negative controls).")


if __name__ == "__main__":
    main()
