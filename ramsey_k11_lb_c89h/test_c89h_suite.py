"""Positive + 20 targeted adversarial negative control test suite for C_89h verifiers."""
import concurrent.futures
import copy
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_PATH = os.path.join(HERE, "c89h_cert.json")
V1_PATH = os.path.join(HERE, "verify_c89h_v1.py")
V2_PATH = os.path.join(HERE, "verify_c89h_v2.py")
AST_PATH = os.path.join(HERE, "audit_verifiers_ast.py")
PY_FLAGS = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error"]


def run_verifier(vpath, cpath):
    res = subprocess.run(PY_FLAGS + [vpath, cpath], capture_output=True, text=True)
    return res.returncode, res.stdout.strip(), res.stderr.strip()


def make_mutations(base):
    muts = []

    def add(name, fn):
        c = copy.deepcopy(base)
        fn(c)
        muts.append((name, c))

    # 1. Inflate target_bound by 1 unit in numerator
    add("01_inflate_target", lambda c: c.__setitem__("target_bound", "392105108/10000000000000000000000000000000000000000"))
    # 2. Wrong problem ID
    add("02_wrong_problem", lambda c: c.__setitem__("problem", "89g"))
    # 3. Wrong n_flag
    add("03_wrong_nflag", lambda c: c.__setitem__("n_flag", 7))
    # 4. Inflate first flag cert lb by 10%
    def m4(c):
        num, den = c["flag_certs"][0]["lb"].split("/")
        c["flag_certs"][0]["lb"] = f"{int(num) * 11}/{int(den) * 10}"
    add("04_inflate_flag_lb", m4)
    # 5. Negative SOS weight w
    def m5(c):
        c["flag_certs"][0]["terms"][0]["w"] = -abs(int(c["flag_certs"][0]["terms"][0]["w"]))
    add("05_negative_sos_weight", m5)
    # 6. Zero SOS weight w
    def m6(c):
        c["flag_certs"][0]["terms"][0]["w"] = 0
    add("06_zero_sos_weight", m6)
    # 7. Truncate SOS vector length
    def m7(c):
        c["flag_certs"][0]["terms"][0]["v"] = c["flag_certs"][0]["terms"][0]["v"][:-1]
    add("07_bad_sos_vec_len", m7)
    # 8. Unknown flag type name
    def m8(c):
        c["flag_certs"][0]["terms"][0]["type"] = "s99_fake"
    add("08_unknown_flag_type", m8)
    # 9. Non-positive w_denom
    def m9(c):
        c["flag_certs"][0]["w_denom"] = 0
    add("09_zero_w_denom", m9)
    # 10. Inflate Moon-Moser lb
    def m10(c):
        num, den = c["moon_moser_certs"][5]["lb"].split("/")
        c["moon_moser_certs"][5]["lb"] = f"{int(num) * 2}/{den}"
    add("10_inflate_mm_lb", m10)
    # 11. Swap Moon-Moser p_L > p_R
    def m11(c):
        for mc in c["moon_moser_certs"]:
            if mc["p_L"] != mc["p_R"]:
                mc["p_L"], mc["p_R"] = mc["p_R"], mc["p_L"]
                break
    add("11_swap_mm_bracket", m11)
    # 12. Push Moon-Moser p_R past 1/(l-1)
    def m12(c):
        c["moon_moser_certs"][0]["p_R"] = "1/2"
    add("12_mm_pR_exceeds_endpoint", m12)
    # 13. Gap in cascade [0, 1] partition
    def m13(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces" and len(cc["pieces"]) >= 2:
                cc["pieces"].pop(1)
                break
    add("13_cascade_partition_gap", m13)
    # 14. Cascade pieces do not end at 1
    def m14(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces":
                cc["pieces"][-1]["tb"] = "999/1000"
                break
    add("14_cascade_incomplete_cover", m14)
    # 15. Inflate diag_sym lb on final (11, 11)
    def m15(c):
        c["cascade_certs"][-1]["lb"] = "392105108/10000000000000000000000000000000000000000"
    add("15_inflate_diag_sym_lb", m15)
    # 16. Inflate interior piece cascade lb
    def m16(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces":
                num, den = cc["lb"].split("/")
                cc["lb"] = f"{int(num) * 2}/{den}"
                break
    add("16_inflate_piece_lb", m16)
    # 17. Put tm outside [ta, tb]
    def m17(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces":
                for pc in cc["pieces"]:
                    if pc.get("tm") is not None:
                        pc["tm"] = "999999/1000000" if pc["tb"] != "1/1" else "0/1"
                        return
    add("17_tm_outside_piece", m17)
    # 18. Remove tm on interior minimum piece
    def m18(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces":
                for pc in cc["pieces"]:
                    if pc.get("tm") is not None:
                        pc["tm"] = None
                        return
    add("18_missing_tm_interior_min", m18)
    # 19. Corrupt affine mode to unknown
    def m19(c):
        for cc in c["cascade_certs"]:
            if cc["mode"] == "pieces":
                cc["pieces"][0]["r1"]["mode"] = "cubic_fake"
                return
    add("19_unknown_affine_mode", m19)
    # 20. Drop final (11, 11) cert
    def m20(c):
        c["cascade_certs"].pop()
    add("20_drop_final_k11", m20)

    return muts


def main():
    # 1. AST audit
    res = subprocess.run(PY_FLAGS + [AST_PATH], capture_output=True, text=True)
    if res.returncode != 0:
        print("AST AUDIT FAILED:", res.stdout, res.stderr)
        sys.exit(1)
    print(res.stdout.strip(), flush=True)

    # 2. Positive controls
    rc1, out1, err1 = run_verifier(V1_PATH, CERT_PATH)
    rc2, out2, err2 = run_verifier(V2_PATH, CERT_PATH)
    if rc1 != 0 or rc2 != 0:
        print("POSITIVE CONTROL FAILED:", rc1, out1, err1, rc2, out2, err2)
        sys.exit(1)
    print("POS V1:", out1, flush=True)
    print("POS V2:", out2, flush=True)

    # 3. Negative controls (parallelized across 8 workers)
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        base = json.load(fh)
    muts = make_mutations(base)

    def check_one(item, tmpd):
        name, mcert = item
        mp = os.path.join(tmpd, f"{name}.json")
        with open(mp, "w", encoding="utf-8") as fh:
            json.dump(mcert, fh, separators=(",", ":"))
        r1, _, _ = run_verifier(V1_PATH, mp)
        r2, _, _ = run_verifier(V2_PATH, mp)
        return name, r1, r2

    passed = 0
    with tempfile.TemporaryDirectory() as tmpd:
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(check_one, item, tmpd) for item in muts]
            for fut in concurrent.futures.as_completed(futs):
                name, r1, r2 = fut.result()
                if r1 == 0 or r2 == 0:
                    print(f"NEGATIVE CONTROL FAILED TO REJECT: {name} (r1={r1}, r2={r2})")
                    sys.exit(1)
                passed += 1
    print(f"NEGATIVE CONTROLS PASS: {passed}/{len(muts)} rejected by BOTH V1 and V2.")


if __name__ == "__main__":
    main()
