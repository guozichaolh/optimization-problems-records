#!/usr/bin/env python3
"""Hostile 12-case negative-control mutation suite for verify_c93a_v1.py and verify_c93a_v2.py."""

import copy
import json
import os
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(ROOT, "c93a_certificate.json")
V1 = os.path.join(ROOT, "verify_c93a_v1.py")
V2 = os.path.join(ROOT, "verify_c93a_v2.py")


def run_v(vpath, cpath):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", vpath, cpath]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    msg = (r.stderr.strip() or r.stdout.strip()).splitlines()[-1] if (r.stderr or r.stdout) else ""
    return r.returncode, msg


def main():
    t0 = time.time()
    base = json.loads(open(CERT, encoding="utf-8").read())
    raw_txt = open(CERT, encoding="utf-8").read()
    cases = [
        ("01_json_float", lambda d: None),
        ("02_json_nan", lambda d: None),
        ("03_bad_schema", lambda d: d.__setitem__("schema", "bad_v0")),
        ("04_bad_degree", lambda d: d.__setitem__("degree", 6)),
        ("05_bad_gaps", lambda d: d["gaps_num"].__setitem__(0, 2)),
        ("06_nonint_c1_break", lambda d: d["coef"].__setitem__(8, d["coef"][8] + 1)),
        ("07_ub_too_tight", lambda d: d.__setitem__("ub_num", d["ub_num"] - 1)),
        ("08_lam_too_large_for_ub", lambda d: d.__setitem__("lam_num", d["lam_num"] + 1)),
        ("09_origin_positive", lambda d: d["coef"].__setitem__(0, 0)),
        ("10_u_piece_dip", lambda d: d["coef"].__setitem__(7 * 4 + 3, d["coef"][7 * 4 + 3] - (1 << 60))),
        ("11_w_tail_too_small", lambda d: d.__setitem__("W_tail", 50)),
        ("12_coef_truncated", lambda d: d["coef"].pop()),
    ]
    passed = 0
    with tempfile.TemporaryDirectory() as td:
        for name, fn in cases:
            cp = os.path.join(td, name + ".json")
            if name == "01_json_float":
                open(cp, "w", encoding="utf-8", newline="\n").write(raw_txt.replace('"degree":7', '"degree":7.0', 1))
            elif name == "02_json_nan":
                open(cp, "w", encoding="utf-8", newline="\n").write(raw_txt.replace('"degree":7', '"degree":NaN', 1))
            else:
                mut = copy.deepcopy(base)
                fn(mut)
                open(cp, "w", encoding="utf-8", newline="\n").write(json.dumps(mut, separators=(",", ":")))
            rc1, m1 = run_v(V1, cp)
            rc2, m2 = run_v(V2, cp)
            if rc1 == 0 or rc2 == 0:
                sys.stderr.write(f"FAIL {name}: V1(rc={rc1}, {m1}) V2(rc={rc2}, {m2})\n")
                sys.exit(1)
            passed += 1
            print(f"[PASS {passed:02d}/{len(cases)}] {name:26s} V1(rc={rc1}) V2(rc={rc2})", flush=True)
    print(f"ALL {passed}/{len(cases)} NEGATIVE CONTROLS DUAL-REJECTED ({time.time()-t0:.1f}s)!")


if __name__ == "__main__":
    main()
