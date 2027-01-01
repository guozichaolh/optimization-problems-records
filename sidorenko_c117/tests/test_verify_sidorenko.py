"""
Independent unit test suite for C_117 (verify_sidorenko.py + SidorenkoSolver.exe).
Cross-checks:
1. Brute-force 2^n bitmask DP vs Python column DP vs C# ExactBigInt vs C# CertLow on small posets.
2. Exact N-poset 4-copy and 2x3 6-copy formulas against direct brute-force wreath product Q[P]!
3. Self-conjugacy bijection verification & negative rejection test (tampered point / inflated count MUST fail!).
4. End-to-end C# JSON certificate generation -> independent Python zero-float verification!
"""
import json
import math
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import verify_sidorenko as vs

SOLVER_EXE = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "solver", "bin", "Release", "net10.0", "SidorenkoSolver.exe"
)


def brute_le_bitmask(uv_pts):
    pts = sorted(set(uv_pts), key=lambda p: (p[0], p[1]))
    n = len(pts)
    preds = [0] * n
    for i in range(n):
        ui, vi = pts[i]
        for j in range(i + 1, n):
            if vi < pts[j][1]:
                preds[j] |= (1 << i)
    dp = [0] * (1 << n)
    dp[0] = 1
    full = (1 << n) - 1
    for mask in range(full):
        v = dp[mask]
        if not v:
            continue
        for i in range(n):
            if not (mask & (1 << i)) and (mask & preds[i]) == preds[i]:
                dp[mask | (1 << i)] += v
    return dp[full]


def test_1_brute_vs_column_dp():
    cases = [
        ("N-poset", [(0, 0), (0, 1), (1, 0), (1, 1)], False),
        ("Disc R2=2 tilt(1,1)", [(x+y, y-x) for x in range(-2, 3) for y in range(-2, 3) if x*x+y*y <= 2], True),
        ("Disc R2=2 tilt(2,1)", [(2*x+y, -x+2*y) for x in range(-2, 3) for y in range(-2, 3) if x*x+y*y <= 2], True),
        ("Disc R2=4 tilt(2,1)", [(2*x+y, -x+2*y) for x in range(-2, 3) for y in range(-2, 3) if x*x+y*y <= 4], True),
        ("Asym triangle", [(0,0),(0,1),(0,2),(1,0),(1,1),(2,0)], False),
    ]
    for name, uv, sc in cases:
        pts = vs.verify_2d_poset_and_self_conjugacy(uv, sc)
        b = brute_le_bitmask(pts)
        c = vs.independent_exact_le_python(pts)
        assert b == c, f"{name}: brute {b} != col {c}"
        if sc:
            cb = brute_le_bitmask([(-v, u) for u, v in pts])
            assert cb == b, f"{name}: self-conjugacy failed {cb} != {b}"
    print("[PASS] test_1_brute_vs_column_dp")


def test_2_outer_boost_wreath_exact():
    # Direct wreath product Q[P] where P is the 2-element antichain {(0,1),(1,0)} (e(P)=2, e(P_bar)=1)
    # and Q is N-poset (m=4) or 2x3 (m=6)!
    # For N[P]: n=2, total 8 elements! e(N[P]) = S(2) * e(P)^4 = 53 * 16 = 848!
    # e(N_bar[P_bar]) = S(2) * e(P_bar)^4 = 53 * 1 = 53!
    pts_N = []
    for qu, qv in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        for pu, pv in [(0, 1), (1, 0)]:
            pts_N.append((qu * 1000 + qv * 100 + pu, qv * 1000 - qu * 100 + pv))
    eP = brute_le_bitmask(pts_N)
    ePb = brute_le_bitmask([(-v, u) for u, v in pts_N])
    S2 = vs.compute_N_poset_S(2)
    assert eP == S2 * (2 ** 4), f"N[A_2] P mismatch: {eP} != {S2 * 16}"
    assert ePb == S2 * (1 ** 4), f"N[A_2] Pbar mismatch: {ePb} != {S2}"

    # Direct wreath product (2x3)[P] where P = {(0,1),(1,0)} (n=2, total 12 elements)!
    pts_23 = []
    for qu in range(2):
        for qv in range(3):
            for pu, pv in [(0, 1), (1, 0)]:
                pts_23.append((qu * 1000 + qv * 100 + pu, qv * 1000 - qu * 100 + pv))
    eP23 = brute_le_bitmask(pts_23)
    ePb23 = brute_le_bitmask([(-v, u) for u, v in pts_23])
    wP = vs.compute_2x3_P(2)
    wPb = vs.compute_2x3_Pbar(2)
    assert eP23 == wP * (2 ** 6), f"2x3[A_2] P mismatch: {eP23} != {wP * 64}"
    assert ePb23 == wPb * (1 ** 6), f"2x3[A_2] Pbar mismatch: {ePb23} != {wPb}"

    # Direct wreath product (3x3)[C_1] (9 elements) and (3x3)[A_2] (18 elements via independent_exact_le_python)!
    pts_33_1 = [(qu * 1000 + qv * 100, qv * 1000 - qu * 100) for qu in range(3) for qv in range(3)]
    eP33_1 = brute_le_bitmask(pts_33_1)
    ePb33_1 = brute_le_bitmask([(-v, u) for u, v in pts_33_1])
    w33_1 = vs.compute_3x3_P(1)
    assert eP33_1 == w33_1 and ePb33_1 == w33_1, f"3x3[C_1] mismatch: {eP33_1}, {ePb33_1} != {w33_1}"

    pts_33_2 = []
    for qu in range(3):
        for qv in range(3):
            for pu, pv in [(0, 1), (1, 0)]:
                pts_33_2.append((qu * 1000 + qv * 100 + pu, qv * 1000 - qu * 100 + pv))
    eP33_2 = vs.independent_exact_le_python(sorted(pts_33_2))
    ePb33_2 = vs.independent_exact_le_python(sorted((-v, u) for u, v in pts_33_2))
    w33_2 = vs.compute_3x3_P(2)
    assert eP33_2 == w33_2 * (2 ** 9), f"3x3[A_2] P mismatch: {eP33_2} != {w33_2 * 512}"
    assert ePb33_2 == w33_2 * (1 ** 9), f"3x3[A_2] Pbar mismatch: {ePb33_2} != {w33_2}"
    print("[PASS] test_2_outer_boost_wreath_exact")


def test_3_end_to_end_solver_and_verifier():
    with tempfile.TemporaryDirectory() as td:
        cert_ex = os.path.join(td, "d13_exact.json")
        cert_cl = os.path.join(td, "d13_cert.json")
        subprocess.run([SOLVER_EXE, "--eval", "disc", "13", "--tilt", "2", "1", "--threads", "4", "--exact", "--boost33", "--nsteps", "2", "--out", cert_ex, "--quiet"], check=True)
        subprocess.run([SOLVER_EXE, "--eval", "disc", "13", "--tilt", "2", "1", "--threads", "4", "--boost33", "--nsteps", "2", "--out", cert_cl, "--quiet"], check=True)
        r_ex = vs.verify_certificate(cert_ex, recheck_dp=True)
        r_cl = vs.verify_certificate(cert_cl, recheck_dp=True)
        assert r_cl["kappa0_lo"] <= r_ex["kappa0_lo"] + vs.Decimal("1e-12")
        assert abs(r_cl["kappa0_lo"] - r_ex["kappa0_lo"]) < vs.Decimal("1e-10")
        assert r_cl["kappa_fin_lo"] > r_cl["kappa0_lo"]
    print("[PASS] test_3_end_to_end_solver_and_verifier")


def test_4_negative_tamper_rejection():
    with tempfile.TemporaryDirectory() as td:
        cert = os.path.join(td, "d4.json")
        subprocess.run([SOLVER_EXE, "--eval", "disc", "4", "--tilt", "2", "1", "--threads", "4", "--out", cert, "--quiet"], check=True)
        with open(cert, "r", encoding="utf-8") as f:
            data = json.load(f)

        # Tamper 1: inflate e_P_cert_mant by +1 -> MUST fail --recheck-dp!
        bad1 = os.path.join(td, "bad1.json")
        d1 = dict(data)
        d1["e_P_cert_mant"] = int(d1["e_P_cert_mant"]) + 1
        with open(bad1, "w", encoding="utf-8") as f:
            json.dump(d1, f)
        failed = False
        try:
            vs.verify_certificate(bad1, recheck_dp=True)
        except ValueError:
            failed = True
        assert failed, "Tampered inflated mantissa should have failed!"

        # Tamper 2: break 90-degree self-conjugacy -> MUST fail!
        bad2 = os.path.join(td, "bad2.json")
        d2 = dict(data)
        pts = [list(p) for p in d2["uv_points"]]
        pts[0][0] += 999
        d2["uv_points"] = pts
        with open(bad2, "w", encoding="utf-8") as f:
            json.dump(d2, f)
        failed2 = False
        try:
            vs.verify_certificate(bad2, recheck_dp=False)
        except ValueError:
            failed2 = True
        assert failed2, "Broken self-conjugacy should have failed!"
    print("[PASS] test_4_negative_tamper_rejection")


def test_5_numpy_band_and_chain():
    import numpy as np
    # Cross-check _compute_3x3_band_numpy_uint64 against exact compute_3x3_P at n=3 (exact < 2^48) and n=6 (CertWide <= exact)
    ex3 = vs.compute_3x3_P(3)
    full3 = vs._compute_3x3_band_numpy_uint64(np, 3, 9, 9)
    assert full3 == ex3, f"3x3 numpy exact mismatch at n=3: {full3} != {ex3}"
    ex6 = vs.compute_3x3_P(6)
    full6 = vs._compute_3x3_band_numpy_uint64(np, 6, 18, 18)
    tight6 = vs._compute_3x3_band_numpy_uint64(np, 6, 3, 8)
    assert 0 < full6 <= ex6 and (ex6 - full6) / ex6 < 1e-12, f"3x3 numpy full band mismatch at n=6: {full6} vs {ex6}"
    assert 0 < tight6 <= ex6, f"3x3 numpy tight band invalid at n=6: {tight6} vs {ex6}"
    # Cross-check 4x4 numpy uint64 against exact small n=2 (CertWide <= exact, relErr < 1e-12)
    full44_2 = vs._compute_4x4_band_numpy_uint64(np, 2, 8, 8)
    ex44_2 = vs.compute_4x4_band_cert_int(2, 8, 8)
    assert 0 < full44_2 <= ex44_2 and (ex44_2 - full44_2) / ex44_2 < 1e-12, f"4x4 numpy mismatch at n=2: {full44_2} vs {ex44_2}"
    # Cross-check --chain end-to-end on small disc_r2_4
    with tempfile.TemporaryDirectory() as td:
        cert = os.path.join(td, "d4.json")
        subprocess.run([SOLVER_EXE, "--eval", "disc", "4", "--tilt", "2", "1", "--threads", "4", "--out", cert, "--quiet"], check=True)
        r_chain = vs.verify_certificate(cert, chain_specs=["4x4:4:10", "3x3:30:95", "N4"])
        assert r_chain["final_n"] == 13 * 16 * 9 * 4
        assert r_chain["kappa_fin_lo"] > r_chain["kappa0_lo"]
    print("[PASS] test_5_numpy_band_and_chain")


if __name__ == "__main__":
    test_1_brute_vs_column_dp()
    test_2_outer_boost_wreath_exact()
    test_3_end_to_end_solver_and_verifier()
    test_4_negative_tamper_rejection()
    test_5_numpy_band_and_chain()
    print("ALL 5 C_117 VERIFIER UNIT TESTS PASSED!")
