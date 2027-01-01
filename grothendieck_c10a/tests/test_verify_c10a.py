#!/usr/bin/env python3
"""Unit tests for the standalone zero-float verifier verify_c10a.py."""
import json
import os
import pathlib
import sys
import tempfile
import unittest
from fractions import Fraction as F

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify_c10a as V


class TestVerifyC10a(unittest.TestCase):
    def test_ast_zero_float_audit(self):
        V.run_ast_audit(ROOT / "verify_c10a.py")

    def test_strict_json_rejects_float(self):
        fd, tmp = tempfile.mkstemp(suffix=".json")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write('{"x": 1.25}')
            with self.assertRaises(V.VerificationError):
                V.load_strict_json(tmp)
        finally:
            os.unlink(tmp)

    def test_strict_json_rejects_duplicate_keys(self):
        fd, tmp = tempfile.mkstemp(suffix=".json")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write('{"k": 1, "k": 2}')
            with self.assertRaises(V.VerificationError):
                V.load_strict_json(tmp)
        finally:
            os.unlink(tmp)

    def test_arcsin_rejects_even_degree(self):
        two_over_pi_eps = (2 * V.G_ONE * V.EPS_SCALE) // V.compute_pi_g()
        with self.assertRaises(V.VerificationError):
            V.compute_arcsin_coeffs({2: 100}, 1000, 15, two_over_pi_eps)

    def test_arcsin_rejects_l1_exceed(self):
        two_over_pi_eps = (2 * V.G_ONE * V.EPS_SCALE) // V.compute_pi_g()
        with self.assertRaises(V.VerificationError):
            V.compute_arcsin_coeffs({1: 600, 3: -401}, 1000, 15, two_over_pi_eps)

    def test_arcsin_high_odd_degree_valid(self):
        two_over_pi_eps = (2 * V.G_ONE * V.EPS_SCALE) // V.compute_pi_g()
        A_odd, deg = V.compute_arcsin_coeffs({1: 100, 199: 400}, 1000, 211, two_over_pi_eps)
        self.assertEqual(deg, 199)
        self.assertGreater(A_odd[0], 0)
        self.assertGreater(A_odd[99], 0)

    def test_strip_poly_accepts_safe_and_rejects_unsafe(self):
        boxes = V.verify_strip_poly({1: F(9, 10), 3: F(-1, 10)}, F(1003, 1000), F(1, 1), "safe")
        self.assertGreater(boxes, 0)
        with self.assertRaises(V.VerificationError):
            V.verify_strip_poly({1: F(1, 1)}, F(1003, 1000), F(1, 1), "unsafe")

    def test_record_certificate_schema_and_cauchy_bound(self):
        cert, _ = V.load_strict_json(ROOT / "certificates" / "c10a_record.json")
        self.assertEqual(cert["schema"], "c10a-periodic-5d-kronecker-v1")
        R_star = F(cert["R_star"][0], cert["R_star"][1])
        max_deg = max(max(int(k) for k in item["Q"]) for item in cert["arcsin_corrections"])
        self.assertLess(R_star ** max_deg, F(3, 1))
        w_sum = cert["weight_main"] + sum(item["weight_num"] for item in cert["arcsin_corrections"])
        self.assertEqual(w_sum, cert["weight_den"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
