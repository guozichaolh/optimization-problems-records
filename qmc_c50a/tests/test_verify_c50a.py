"""
Adversarial negative-control and positive-control test suite for Problem 50a v2 dual verifiers.
Runs both verify_c50a_v1.py and verify_c50a_v2.py under isolated flags (-B -O -I -S -W error)
on 16 planted-error certificate mutations + 1 positive control.
"""

import copy
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT_PATH = os.path.join(HERE, "certificates", "cert_c50a_v2.json")
V1_PATH = os.path.join(HERE, "verify_c50a_v1.py")
V2_PATH = os.path.join(HERE, "verify_c50a_v2.py")


def run_verifier(script, cert_file):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", script, cert_file]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    return res.returncode, res.stdout + res.stderr


def load_base():
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        return json.load(fh)


def test_negative_controls():
    base = load_base()
    cases = []

    # 1. Inflated claimed_lb (unachievable 0.626050)
    d = copy.deepcopy(base)
    d["claimed_lb"] = [626050, 1000000]
    cases.append(("inflated_claimed_lb", json.dumps(d)))

    # 2. Weight sum mismatch (+1)
    d = copy.deepcopy(base)
    d["components"][0]["weight_num"] += 1
    cases.append(("weight_sum_mismatch", json.dumps(d)))

    # 3. Non-Pythagorean tangent frame
    d = copy.deepcopy(base)
    d["components"][0]["frame"][0] += 1
    cases.append(("bad_pythagorean_frame", json.dumps(d)))

    # 4. Non-Pythagorean Bloch triple
    d = copy.deepcopy(base)
    for c in d["components"]:
        if c["kind"] == "hyb_cont":
            c["bloch"][0] += 1
            break
    cases.append(("bad_pythagorean_bloch", json.dumps(d)))

    # 5. Non-increasing shell radii
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["radii"][1] = d["maps"]["cc20_main"]["radii"][0]
    cases.append(("non_increasing_radii", json.dumps(d)))

    # 6. Negative collar parameter a
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["a"] = [-1, 2]
    cases.append(("negative_collar_a", json.dumps(d)))

    # 7. Zero collar parameter beta
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["beta"] = [0, 1]
    cases.append(("zero_collar_beta", json.dumps(d)))

    # 8. Negated Chebyshev Q_cheb (fails Q(-1)>0 in V1 and Q(+1)>0 in V2)
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["Q_cheb"] = [[-n, dn] for n, dn in d["maps"]["cc20_main"]["shells"][0]["Q_cheb"]]
    cases.append(("negated_Q_cheb", json.dumps(d)))

    # 9. Chebyshev delta too tight (residual exceeds delta)
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["delta"] = [1, 10**18]
    cases.append(("cheb_delta_too_tight", json.dumps(d)))

    # 10. Chebyshev delta > 1/4
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["delta"] = [1, 3]
    cases.append(("cheb_delta_gt_quarter", json.dumps(d)))

    # 11. Corrupted Q_cheb coefficient
    d = copy.deepcopy(base)
    d["maps"]["cc20_main"]["shells"][0]["Q_cheb"][0][0] += 10**11
    cases.append(("corrupted_Q_cheb", json.dumps(d)))

    # 12. Invalid tau_a < 1/2
    d = copy.deepcopy(base)
    for c in d["components"]:
        if c["kind"] == "hyb_cont":
            c["tau_a"] = [49, 100]
            break
    cases.append(("tau_a_below_half", json.dumps(d)))

    # 13. Invalid b > 1/2
    d = copy.deepcopy(base)
    d["components"][0]["b"] = [51, 100]
    cases.append(("b_above_half", json.dumps(d)))

    # 14. Odd k_max
    d = copy.deepcopy(base)
    d["k_max"] = 39
    cases.append(("odd_k_max", json.dumps(d)))

    # 15. Float literal injected in JSON
    raw_float = json.dumps(base).replace('"k_max": 40', '"k_max": 40.0', 1)
    cases.append(("float_literal_json", raw_float))

    # 16. Duplicate JSON key
    raw_dup = json.dumps(base).replace('"k_max": 40', '"k_max": 40, "k_max": 40', 1)
    cases.append(("duplicate_json_key", raw_dup))

    passed = 0
    with tempfile.TemporaryDirectory() as td:
        for name, payload in cases:
            p = os.path.join(td, name + ".json")
            with open(p, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(payload)
            rc1, out1 = run_verifier(V1_PATH, p)
            rc2, out2 = run_verifier(V2_PATH, p)
            if rc1 == 0 or rc2 == 0:
                raise AssertionError(f"Negative control {name} NOT dual-rejected! rc1={rc1} rc2={rc2}")
            passed += 1
            print(f"  [PASS] {name}: dual-rejected (rc1={rc1}, rc2={rc2})")

    # Positive control: primary certificate passes both V1 and V2
    rc1, out1 = run_verifier(V1_PATH, CERT_PATH)
    rc2, out2 = run_verifier(V2_PATH, CERT_PATH)
    if rc1 != 0 or rc2 != 0:
        raise AssertionError(f"Positive control FAILED! rc1={rc1}\n{out1}\nrc2={rc2}\n{out2}")
    print(f"  [PASS] positive_control: V1 and V2 both PASS")
    print(f"ALL TESTS PASS: {passed + 1}/{passed + 1} (1 positive + {passed}/{passed} dual-rejected negative controls)")


if __name__ == "__main__":
    test_negative_controls()
