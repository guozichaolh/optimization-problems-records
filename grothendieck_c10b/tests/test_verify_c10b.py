#!/usr/bin/env python3
"""
Dual-Verifier Unit Test Suite & Planted-Error Negative Controls
for verify_c10b.py (V1), verify_c10b_v2.py (V2), and audit_verifiers_ast.py.
"""
import copy
import json
import pathlib
import sys
import unittest
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify_c10b as V1
import verify_c10b_v2 as V2
import audit_verifiers_ast as AST_AUDIT

CERT_PATH = ROOT / "certificates" / "c10b_record.json"
PRIOR_SOTA_UB = Fraction(35122407, 25000000)  # [Col2026-10b-v2] = 1.40489628


def make_mini_cert():
    """Fast 3-branch valid certificate (RealRho + DMono + SZQ) for rapid negative-control tests."""
    cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    rr = copy.deepcopy(next(b for b in cert["branches"] if b["kind"] == "RealRho"))
    dm = copy.deepcopy(next(b for b in cert["branches"] if b["kind"] == "DMono"))
    szq = copy.deepcopy(next(b for b in cert["branches"] if b["kind"] == "SmoothZeroQuad"))
    rr["weight_num"] = 998
    dm["weight_num"] = 1
    szq["weight_num"] = 1
    return {
        "schema": "c10b_exact_rational_v1",
        "R": 128,
        "claimed_ub": "2/1",
        "weight_den": 1000,
        "branches": [rr, dm, szq],
    }


class TestDualVerifyC10b(unittest.TestCase):
    def test_01_ast_cross_audit_zero_float_and_independence(self):
        v1_err, v1_defs = AST_AUDIT.audit_one(ROOT / "verify_c10b.py", ban_fractions=False)
        v2_err, v2_defs = AST_AUDIT.audit_one(ROOT / "verify_c10b_v2.py", ban_fractions=True)
        self.assertEqual(v1_err, [], f"V1 AST violations: {v1_err}")
        self.assertEqual(v2_err, [], f"V2 AST violations: {v2_err}")
        self.assertEqual(v1_defs & v2_defs, set(), "V1 and V2 must share 0 non-main definitions")

    def test_02_champion_dual_certification_and_sota_improvement(self):
        cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
        s1 = V1.verify_certificate(cert, verbose=False)
        s2 = V2.run_verify_v2(cert, verbose=False)
        self.assertEqual(s1["status"], "CERTIFIED")
        self.assertEqual(s2["status"], "CERTIFIED_V2")
        self.assertEqual(s1["claimed_ub"], s2["claimed_ub"])
        self.assertEqual(s1["Q0_lo"][:14], s2["Q0_lo"][:14])
        self.assertEqual(s1["rem_hi"][:14], s2["rem_hi"][:14])
        self.assertEqual(s1["inv_M_hi"][:13], s2["inv_M_hi"][:13])
        ub = V1.parse_exact_fraction(s1["claimed_ub"])
        self.assertLess(ub, PRIOR_SOTA_UB, f"Claimed UB {ub} does not beat prior SOTA {PRIOR_SOTA_UB}")

    def test_03_reject_weight_sum_mismatch_both(self):
        c = make_mini_cert()
        c["branches"][0]["weight_num"] += 1
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_04_reject_realrho_l1_violation_both(self):
        c = make_mini_cert()
        c["branches"][0]["P"]["0"] = "2"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_05_reject_dmono_a_ge_1_both(self):
        c = make_mini_cert()
        c["branches"][1]["a"] = "1"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_06_reject_szq_orthogonality_violation_both(self):
        c = make_mini_cert()
        c["branches"][2]["cf_im"][0] = "1/1000"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_07_reject_szq_disk_violation_both(self):
        c = make_mini_cert()
        c["branches"][2]["cf_re"][0] = "2"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_08_reject_unachievable_claimed_ub_both(self):
        c = make_mini_cert()
        c["claimed_ub"] = "14/10"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)

    def test_09_reject_decimal_float_string_both(self):
        c = make_mini_cert()
        c["branches"][1]["a"] = "0.5"
        with self.assertRaises(ValueError):
            V1.verify_certificate(c, verbose=False)
        with self.assertRaises(ValueError):
            V2.run_verify_v2(c, verbose=False)


if __name__ == "__main__":
    unittest.main()
