#!/usr/bin/env python3
"""
Full mechanical regression & adversarial negative-control test suite for C_17c / C_89f.
Runs AST audit, positive controls on V1 and V2, and 18 targeted adversarial negative
controls, all executed under isolated `python -B -O -I -S -W error`.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile


def run_iso(script_path, arg_path=None):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", script_path]
    if arg_path is not None:
        cmd.append(arg_path)
    return subprocess.run(cmd, capture_output=True, text=True)


def extract_metrics(stdout):
    out = {}
    for line in stdout.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ast_script = os.path.join(base, "audit_verifiers_ast.py")
    v1_script = os.path.join(base, "verify_c17c_v1.py")
    v2_script = os.path.join(base, "verify_c17c_v2.py")
    cert_path = os.path.join(base, "c17c_cert.json")

    r_ast = run_iso(ast_script)
    if r_ast.returncode != 0:
        sys.stderr.write("AST audit failed:\n" + r_ast.stderr + "\n")
        sys.exit(1)
    print("[PASS] AST audit")

    r1 = run_iso(v1_script, cert_path)
    r2 = run_iso(v2_script, cert_path)
    if r1.returncode != 0 or r2.returncode != 0:
        sys.stderr.write("Positive control failed!\nV1:\n" + r1.stderr + "\nV2:\n" + r2.stderr + "\n")
        sys.exit(1)
    m1 = extract_metrics(r1.stdout)
    m2 = extract_metrics(r2.stdout)
    if m1 != m2:
        sys.stderr.write(f"V1/V2 metric mismatch:\nV1={m1}\nV2={m2}\n")
        sys.exit(1)
    print(f"[PASS] Positive control V1 == V2: {m1}")

    with open(cert_path, "r", encoding="utf-8") as fh:
        base_cert = json.load(fh)

    def make_mut(fn):
        c = copy.deepcopy(base_cert)
        fn(c)
        return json.dumps(c)

    with open(cert_path, "r", encoding="utf-8") as fh:
        raw_text = fh.read()

    neg_cases = [
        ("01_float_literal", raw_text.replace('"631/500"', "1.262")),
        ("02_duplicate_key", raw_text.replace('"D": "631/500",', '"D": "631/500", "D": "631/500",')),
        ("03_bad_schema", make_mut(lambda c: c.__setitem__("schema_version", "wrong_v0"))),
        ("04_missing_key", make_mut(lambda c: c.pop("w_c"))),
        ("05_extra_key", make_mut(lambda c: c.__setitem__("rogue", "1/1"))),
        ("06_zero_denom", make_mut(lambda c: c.__setitem__("D", "631/0"))),
        ("07_negative_D", make_mut(lambda c: c.__setitem__("D", "-631/500"))),
        ("08_inflated_target_alpha", make_mut(lambda c: c.__setitem__("target_alpha", "27492/100000"))),
        ("09_inflated_target_c17c", make_mut(lambda c: c.__setitem__("target_c17c", "186170/100000"))),
        ("10_inflated_target_c89f", make_mut(lambda c: c.__setitem__("target_c89f", "62149/100000"))),
        ("11_partition_gap", make_mut(lambda c: c["intervals"][50].__setitem__("theta_lo", "101/320"))),
        ("12_partition_overlap", make_mut(lambda c: c["intervals"][50].__setitem__("theta_lo", "99/320"))),
        ("13_bad_start", make_mut(lambda c: c["intervals"][0].__setitem__("theta_lo", "1/1000"))),
        ("14_short_end", make_mut(lambda c: c["intervals"][-1].__setitem__("theta_hi", "159/160"))),
        ("15_hs_singularity", make_mut(lambda c: c["intervals"][-1].__setitem__("w_I", "-3/1"))),
        ("16_bad_wI_interval", make_mut(lambda c: c["intervals"][116].__setitem__("w_I", "3/1"))),
        ("17_bad_wc_clique", make_mut(lambda c: c.__setitem__("w_c", "3/1"))),
        ("18_bad_tau", make_mut(lambda c: c.__setitem__("tau", "1/1"))),
    ]

    with tempfile.TemporaryDirectory() as td:
        for name, payload in neg_cases:
            p = os.path.join(td, name + ".json")
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(payload)
            rv1 = run_iso(v1_script, p)
            rv2 = run_iso(v2_script, p)
            if rv1.returncode == 0 or rv2.returncode == 0:
                sys.stderr.write(
                    f"[FAIL] Negative control {name} was NOT rejected by both verifiers! "
                    f"(V1 rc={rv1.returncode}, V2 rc={rv2.returncode})\n"
                )
                sys.exit(1)
            print(f"[PASS] Neg {name}: V1 rejected (rc={rv1.returncode}), V2 rejected (rc={rv2.returncode})")

    print(f"SUITE PASS: AST + Positive (V1==V2) + {len(neg_cases)}/{len(neg_cases)} negative controls rejected by both V1 and V2.")


if __name__ == "__main__":
    main()
