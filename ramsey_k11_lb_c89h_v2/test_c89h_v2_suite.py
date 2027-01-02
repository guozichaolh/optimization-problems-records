"""Positive + 20 targeted adversarial negative control test suite for C_89h v2 (K_11) verifiers."""
import concurrent.futures
import copy
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CERT_PATH = os.path.join(HERE, "c89h_v2_cert.json")
V1_PATH = os.path.join(HERE, "verify_c89h_v2_v1.py")
V2_PATH = os.path.join(HERE, "verify_c89h_v2_v2.py")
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

    # 1. Wrong schema
    add("01_wrong_schema", lambda c: c.__setitem__("schema", "c89h_fake_v99"))
    # 2. Wrong problem ID
    add("02_wrong_problem", lambda c: c.__setitem__("problem", "89g"))
    # 3. Wrong n_flag
    add("03_wrong_nflag", lambda c: c.__setitem__("n_flag", 8))
    # 4. Inflate base_c6 beyond [Pin2026r3]
    add("04_inflate_base_c6", lambda c: c["base_c6"].__setitem__("bound", "8280981030/250000000000000"))
    # 5. Inflate target_89h by 1 unit in numerator
    add("05_inflate_target_89h", lambda c: c.__setitem__("target_89h", "7134/20000000000000000000000000000000"))
    # 6. Inflate first N=7 flag cert lb by 10%
    def m6(c):
        num, den = c["flag_n7_certs"][0]["lb"].split("/")
        c["flag_n7_certs"][0]["lb"] = f"{int(num) * 11}/{int(den) * 10}"
    add("06_inflate_n7_lb", m6)
    # 7. Corrupt N=7 block count
    add("07_bad_n7_block_count", lambda c: c["flag_n7_certs"][0]["blocks"].pop())
    # 8. Truncate an N=7 factor row
    def m8(c):
        for blk in c["flag_n7_certs"][0]["blocks"]:
            if blk:
                blk[0] = blk[0][:-1]
                return
    add("08_bad_n7_row_len", m8)
    # 9. Non-positive S_int in N=7 cert
    add("09_zero_n7_sint", lambda c: c["flag_n7_certs"][0].__setitem__("S_int", 0))
    # 10. Inflate Moon-Moser lb (l=11)
    def m10(c):
        num, den = c["moon_moser_certs"][-1]["lb"].split("/")
        c["moon_moser_certs"][-1]["lb"] = f"{int(num) * 2}/{den}"
    add("10_inflate_mm_lb", m10)
    # 11. Swap Moon-Moser p_L > p_R
    def m11(c):
        for mc in c["moon_moser_certs"]:
            if mc["p_L"] != mc["p_R"]:
                mc["p_L"], mc["p_R"] = mc["p_R"], mc["p_L"]
                return
    add("11_swap_mm_bracket", m11)
    # 12. Push Moon-Moser p_R past 1/(l-1)
    add("12_mm_pR_exceeds_endpoint", lambda c: c["moon_moser_certs"][-1].__setitem__("p_R", "1/1"))
    # 13. Inflate ORD row T
    def m13(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "ORD":
                num, den = r["T"].split("/")
                r["T"] = f"{int(num) * 2}/{den}"
                return
    add("13_inflate_ord_T", m13)
    # 14. Violate ORD degree bound
    def m14(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "ORD":
                r["h"] = 1000000
                return
    add("14_ord_degree_violation", m14)
    # 15. Violate INNER_EX7 taper monotonicity
    def m15(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "INNER_EX7" and len(r["segments"]) >= 3:
                r["segments"][2][2] = "0/1"
                r["segments"][1][2] = "1/2"
                return
    add("15_inner_ex7_taper_violation", m15)
    # 16. Violate INNER_EX7 rho_R bound
    def m16(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "INNER_EX7":
                r["segments"][0][7] = "1/1"
                return
    add("16_inner_ex7_rho_violation", m16)
    # 17. Drop a segment in ASYM_EX (partition gap)
    def m17(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "ASYM_EX" and r["q"] == 11 and len(r["segments"]) >= 3:
                r["segments"].pop(1)
                return
    add("17_asym_ex_l11_partition_gap", m17)
    # 18. Inflate ASYM_EX T on Level 11 by 20%
    def m18(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "ASYM_EX" and r["q"] == 11:
                num, den = r["T"].split("/")
                r["T"] = f"{int(num) * 6}/{int(den) * 5}"
                return
    add("18_inflate_asym_ex_l11_T", m18)
    # 19. Violate SYM_EX beta_min monotonicity on K_11
    def m19(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "SYM_EX" and r["n"] == 11:
                r["segments"][-1][3] = "1/1"
                r["segments"][-2][3] = "1/2"
                return
    add("19_sym_ex_k11_beta_monotonicity", m19)
    # 20. Inflate SYM_EX T on K_11 by 1%
    def m20(c):
        for r in c["cascade_rows"]:
            if r["kind"] == "SYM_EX" and r["n"] == 11:
                r["T"] = "7205/20000000000000000000000000000000"
                return
    add("20_inflate_sym_ex_k11_T", m20)

    return muts


def check_one_mutation(args):
    name, mut_obj, tmpdir = args
    mpath = os.path.join(tmpdir, f"{name}.json")
    with open(mpath, "w", encoding="utf-8") as fh:
        json.dump(mut_obj, fh, separators=(",", ":"))
    rc1, _, _ = run_verifier(V1_PATH, mpath)
    rc2, _, _ = run_verifier(V2_PATH, mpath)
    try:
        os.remove(mpath)
    except OSError:
        pass
    return name, rc1, rc2


def main():
    print("=== 1. AST Audit ===", flush=True)
    res_ast = subprocess.run(PY_FLAGS + [AST_PATH], capture_output=True, text=True)
    print(res_ast.stdout.strip(), flush=True)
    if res_ast.returncode != 0:
        print(res_ast.stderr.strip(), flush=True)
        sys.exit(1)

    print("=== 2. Positive Controls (V1 & V2) ===", flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        f1 = ex.submit(run_verifier, V1_PATH, CERT_PATH)
        f2 = ex.submit(run_verifier, V2_PATH, CERT_PATH)
        rc1, out1, err1 = f1.result()
        rc2, out2, err2 = f2.result()
    print(f"V1 rc={rc1}: {out1}", flush=True)
    if rc1 != 0:
        print("V1 ERR:", err1, flush=True)
        sys.exit(1)
    print(f"V2 rc={rc2}: {out2}", flush=True)
    if rc2 != 0:
        print("V2 ERR:", err2, flush=True)
        sys.exit(1)

    print("=== 3. 20 Targeted Adversarial Negative Controls ===", flush=True)
    with open(CERT_PATH, "r", encoding="utf-8") as fh:
        base = json.load(fh)
    muts = make_mutations(base)
    if len(muts) != 20:
        raise RuntimeError(f"Expected 20 mutations, got {len(muts)}")

    failures = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tasks = [(name, obj, tmpdir) for name, obj in muts]
        with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
            for name, mrc1, mrc2 in ex.map(check_one_mutation, tasks):
                ok = (mrc1 != 0 and mrc2 != 0)
                status = "REJECTED_BOTH" if ok else f"FAIL(v1={mrc1},v2={mrc2})"
                print(f"  {name}: {status}", flush=True)
                if not ok:
                    failures.append((name, mrc1, mrc2))

    if failures:
        print("NEGATIVE CONTROL FAILURES:", failures, flush=True)
        sys.exit(1)
    print("ALL TESTS PASS: AST clean + V1/V2 positive PASS + 20/20 negative controls dual-rejected.", flush=True)


if __name__ == "__main__":
    main()
