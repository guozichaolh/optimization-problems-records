"""Comprehensive positive, AST, and dual-rejection negative test suite for C_106 < 219/2000."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

BASE = Path(__file__).resolve().parent
CERT_PATH = BASE / "certificates" / "cert_c106a_record.json"
V1_PATH = BASE / "verify_c106a_v1.py"
V2_PATH = BASE / "verify_c106a_v2.py"
AST_PATH = BASE / "audit_verifiers_ast.py"


def run_strict(script, args=()):
    cmd = [sys.executable, "-B", "-O", "-I", "-S", "-W", "error", str(script)] + [str(a) for a in args]
    return subprocess.run(cmd, capture_output=True, text=True)


def check_dual_reject(name, mutator, base_cert):
    tampered = copy.deepcopy(base_cert)
    mutator(tampered)
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8", newline="\n") as tf:
        json.dump(tampered, tf)
        tpath = Path(tf.name)
    try:
        r1 = run_strict(V1_PATH, [tpath])
        r2 = run_strict(V2_PATH, [tpath])
        if r1.returncode == 0 or r2.returncode == 0:
            raise RuntimeError(
                "Negative control '" + name + "' not dual-rejected! "
                + "V1_rc=" + str(r1.returncode) + ", V2_rc=" + str(r2.returncode)
            )
    finally:
        tpath.unlink(missing_ok=True)
    print("  [PASS NEG] " + name + " -> dual-rejected (V1=" + str(r1.returncode) + ", V2=" + str(r2.returncode) + ")")


def main():
    # 1. AST Audit
    r_ast = run_strict(AST_PATH)
    if r_ast.returncode != 0:
        raise RuntimeError("AST audit failed:\n" + r_ast.stdout + "\n" + r_ast.stderr)
    print("[PASS AST] " + r_ast.stdout.strip())

    # 2. Positive Controls
    r_v1 = run_strict(V1_PATH, [CERT_PATH])
    if r_v1.returncode != 0:
        raise RuntimeError("V1 positive failed:\n" + r_v1.stdout + "\n" + r_v1.stderr)
    print("[PASS POS] " + r_v1.stdout.strip())

    r_v2 = run_strict(V2_PATH, [CERT_PATH])
    if r_v2.returncode != 0:
        raise RuntimeError("V2 positive failed:\n" + r_v2.stdout + "\n" + r_v2.stderr)
    print("[PASS POS] " + r_v2.stdout.strip())

    base_cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))

    # Locate one rank_cap, one tail2, one uv row in mid_high
    idx_rank_cap = next(i for i, r in enumerate(base_cert["mid_high"]) if r["mode"] == "rank_cap")
    idx_tail2 = next(i for i, r in enumerate(base_cert["mid_high"]) if r["mode"] == "tail2")
    idx_uv = next(i for i, r in enumerate(base_cert["mid_high"]) if r["mode"] == "uv")
    idx_rcap_pass = next(
        (i, j)
        for i, r in enumerate(base_cert["mid_high"])
        for j, p in enumerate(r["passes"])
        if p.get("r_cap") is not None
    )

    negatives = [
        ("tamper_beta_wrong", lambda c: c.__setitem__("beta", [218, 2000])),
        ("tamper_delta_mismatch", lambda c: c.__setitem__("delta", [1, 1000])),
        ("tamper_float_injected", lambda c: c.__setitem__("extra_float", 0.1095)),
        ("tamper_alpha_min_too_large", lambda c: c.__setitem__("alpha_min_global", [330, 1000])),
        ("tamper_c_max_too_small", lambda c: c.__setitem__("c_max", [20, 100])),
        ("tamper_low_r0_gap", lambda c: c["low_r0"][0].__setitem__("e", [9, 10000])),
        ("tamper_low_r0_a_lo_inflated", lambda c: c["low_r0"][0].__setitem__("a_lo", [1, 3])),
        ("tamper_low_r0_B_too_small", lambda c: c["low_r0"][0].__setitem__("B", [1, 10])),
        ("tamper_low_r0_K_too_small", lambda c: c["low_r0"][0].__setitem__("K", [1, 1])),
        ("tamper_low_r0_K_pts_truncated", lambda c: c["low_r0"][0]["K_pts"].pop()),
        ("tamper_low_r0_direct_reserve_v_too_big", lambda c: c["low_r0"][-1].__setitem__("v", [4, 10])),
        ("tamper_low_rpos_gap", lambda c: c["low_rpos"][0].__setitem__("e", [4, 1000])),
        ("tamper_low_rpos_E_ub_zero", lambda c: c["low_rpos"][0].__setitem__("E_ub", [0, 1])),
        ("tamper_low_rpos_L_cur_inflated", lambda c: c["low_rpos"][0].__setitem__("L_cur", [1, 2])),
        ("tamper_mid_high_gap", lambda c: c["mid_high"][0].__setitem__("d", [15, 1000])),
        ("tamper_mid_high_r0_too_large", lambda c: c["mid_high"][0].__setitem__("r0", [1, 2])),
        ("tamper_mid_high_rcap_too_small", lambda c: c["mid_high"][idx_rcap_pass[0]]["passes"][idx_rcap_pass[1]].__setitem__("r_cap", [1, 100])),
        ("tamper_mid_high_rank_cap_x_zero", lambda c: c["mid_high"][idx_rank_cap]["cap"].__setitem__("x", [0, 1])),
        ("tamper_mid_high_tail2_bad_bracket", lambda c: c["mid_high"][idx_tail2].__setitem__("r_lo_pk", [0, 1])),
        ("tamper_mid_high_uv_B_inflated", lambda c: c["mid_high"][idx_uv].__setitem__("B_tail", [1, 2])),
        ("tamper_large_c_too_small", lambda c: c.__setitem__("c_large", [50, 1000])),
    ]

    for name, mut in negatives:
        check_dual_reject(name, mut, base_cert)

    print("ALL TESTS PASSED: 1 AST + 2 Positive + " + str(len(negatives)) + " Dual-Rejected Negative Controls.")


if __name__ == "__main__":
    main()
