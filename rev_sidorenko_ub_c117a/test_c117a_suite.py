"""Adversarial regression test suite for C_117a dual zero-float verifiers.

Checks:
1. Strict AST audit (0 violations, 0 shared non-main defs, V2 forbids fractions).
2. Positive control: 3/2 control certificate passes BOTH V1 and V2.
3. 20 targeted planted-error negative controls: ALL rejected by BOTH V1 and V2.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile

BASE = os.path.dirname(os.path.abspath(__file__))
V1 = os.path.join(BASE, "verify_c117a_v1.py")
V2 = os.path.join(BASE, "verify_c117a_v2.py")
AST_AUDIT = os.path.join(BASE, "audit_verifiers_ast.py")
CTRL_CERT = os.path.join(BASE, "cert_3_2_control.json")


def run_py(script, *args):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", script, *args]
    return subprocess.run(cmd, capture_output=True, text=True)


def run_both_expect(cert_obj, expect_pass, label, tmp_dir):
    path = os.path.join(tmp_dir, label + ".json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cert_obj, fh)
    r1 = run_py(V1, path)
    r2 = run_py(V2, path)
    ok1 = (r1.returncode == 0)
    ok2 = (r2.returncode == 0)
    if expect_pass:
        if not (ok1 and ok2):
            raise RuntimeError(f"POS CTRL FAILED [{label}]: V1={r1.returncode} ({r1.stderr}), V2={r2.returncode} ({r2.stderr})")
    else:
        if ok1 or ok2:
            raise RuntimeError(f"NEG CTRL ACCEPTED [{label}]: V1={r1.returncode}, V2={r2.returncode}")


def main():
    # 1. AST audit
    ra = run_py(AST_AUDIT)
    if ra.returncode != 0:
        raise RuntimeError("AST audit failed:\n" + ra.stdout + ra.stderr)
    sys.stdout.write(ra.stdout)

    with open(CTRL_CERT, "r", encoding="utf-8") as fh:
        base_cert = json.load(fh)

    with tempfile.TemporaryDirectory() as tmp_dir:
        # 2. Positive control (3/2)
        run_both_expect(base_cert, True, "pos_3_2", tmp_dir)
        sys.stdout.write("POS CTRL PASS: cert_3_2_control.json accepted by V1 & V2\n")

        # 3. 20 targeted planted-error negative controls
        neg_cases = []

        c = copy.deepcopy(base_cert); c["problem"] = "116a"
        neg_cases.append(("neg_01_bad_problem", c))

        c = copy.deepcopy(base_cert); c["rule_M"]["w_ce_num"] = 16
        neg_cases.append(("neg_02_bad_w_ce", c))

        c = copy.deepcopy(base_cert); c["rule_M"]["w_b7_num"] = 16
        neg_cases.append(("neg_03_bad_w_b7", c))

        c = copy.deepcopy(base_cert); c["rule_M"]["w_den"] = 32
        neg_cases.append(("neg_04_bad_w_den", c))

        c = copy.deepcopy(base_cert); c["rule_M"]["lam_num"] = 3
        neg_cases.append(("neg_05_bad_lam_num", c))

        c = copy.deepcopy(base_cert); c["rule_M"]["lam_den"] = 8
        neg_cases.append(("neg_06_bad_lam_den", c))

        c = copy.deepcopy(base_cert); c["cutoff_S"] = 2
        neg_cases.append(("neg_07_bad_cutoff_S", c))

        c = copy.deepcopy(base_cert); c["bound_num"] = 0
        neg_cases.append(("neg_08_zero_bound", c))

        c = copy.deepcopy(base_cert); c["bound_den"] = -2
        neg_cases.append(("neg_09_neg_den", c))

        c = copy.deepcopy(base_cert); c["bound_num"] = 143; c["bound_den"] = 100
        neg_cases.append(("neg_10_impossible_p3_143_100", c))

        c = copy.deepcopy(base_cert); c["bound_num"] = 72; c["bound_den"] = 50
        neg_cases.append(("neg_11_tightened_fail_p0_144", c))

        c = copy.deepcopy(base_cert); c["p1_tree"] = c["p1_tree"][:-1]
        neg_cases.append(("neg_12_truncated_p1_tree", c))

        c = copy.deepcopy(base_cert); c["p1_tree"] = c["p1_tree"] + "A"
        neg_cases.append(("neg_13_trailing_p1_tree", c))

        c = copy.deepcopy(base_cert); c["p1_tree"] = c["p1_tree"].replace("A", "X", 1)
        neg_cases.append(("neg_14_illegal_char_p1", c))

        c = copy.deepcopy(base_cert); c["p1_leaves"] = c["p1_leaves"] + 1
        neg_cases.append(("neg_15_wrong_p1_leaves", c))

        c = copy.deepcopy(base_cert); c["p0_tree"] = c["p0_tree"][:-1]
        neg_cases.append(("neg_16_truncated_p0_tree", c))

        c = copy.deepcopy(base_cert); c["p0_tree"] = c["p0_tree"] + "A"
        neg_cases.append(("neg_17_trailing_p0_tree", c))

        c = copy.deepcopy(base_cert); c["p0_tree"] = c["p0_tree"].replace("A", "Z", 1)
        neg_cases.append(("neg_18_illegal_char_p0", c))

        c = copy.deepcopy(base_cert); c["p0_leaves"] = c["p0_leaves"] - 1
        neg_cases.append(("neg_19_wrong_p0_leaves", c))

        # Replace the very first 'A' leaf (which lies in b0+a0 < 1) with 'S' (illegal symmetry prune!)
        c = copy.deepcopy(base_cert)
        c["p0_tree"] = c["p0_tree"].replace("A", "S", 1)
        c["p0_leaves"] = c["p0_leaves"] - 1
        c["p0_sym_pruned"] = c["p0_sym_pruned"] + 1
        neg_cases.append(("neg_20_illegal_sym_prune", c))

        # Replace entire p0_tree with single 'A' (root box fails)
        c = copy.deepcopy(base_cert)
        c["p0_tree"] = "A"; c["p0_leaves"] = 1; c["p0_sym_pruned"] = 0
        neg_cases.append(("neg_21_root_A_fails", c))

        # Replace entire p0_tree with single 'B' (root box h-slice fails)
        c = copy.deepcopy(base_cert)
        c["p0_tree"] = "B"; c["p0_leaves"] = 1; c["p0_sym_pruned"] = 0
        neg_cases.append(("neg_22_root_B_fails", c))

        for label, obj in neg_cases:
            run_both_expect(obj, False, label, tmp_dir)

        sys.stdout.write(f"NEG CTRLS PASS: {len(neg_cases)}/{len(neg_cases)} planted errors rejected by BOTH V1 and V2\n")
        sys.stdout.write("SUITE PASS\n")


if __name__ == "__main__":
    main()
