#!/usr/bin/env python3
"""
Unit and hostile negative-control test suite for caccetta_c96a.
Verifies:
  1. Zero-float AST self-audit of verify_c96a.py (strict stdlib allowlist, zero /, /=, **, pow, float/complex)
  2. Full exact rational zero-tolerance verification of the champion F_6 certificate
     (all active PSD blocks LDL^T + Sylvester, all active CKLS AM-GM cones, 3 adversarial graphons,
      all 6,583 graphs F(c*, H_h) < 0 and F'(c*, H_h) <= 0, and strict improvement over [Kamieth2026-96a] 338229/1000000)
  3. Hostile negative controls (tampered Cholesky, JSON float/NaN injection, unknown WSOS block,
     wrong block dimension, understated beta, bool-as-int, duplicate/out-of-range indices,
     negative induction weight, violated CKLS AM-GM, tampered c = 1/3)
"""
import copy
import gzip
import json
import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import verify_c96a as v96  # noqa: E402

CHAMP_CERT = ROOT / "certificates" / "c96a_81blk_record.json.gz"
BASIS_FILE = ROOT / "data" / "f6_basis_graphs.json.gz"


def _minimal_valid_mock_cert():
    expected_sos_dims = {"e33": 1}
    expected_wsos_dims = {"lam_33_flam": 1}
    f5_lin_by_desc = {"ind4_q0": ([0], [0])}
    cert = {
        "c": [1, 2],
        "beta": [1077, 1250],
        "D_L": 10,
        "D": 100,
        "L_f6_sos": {"e33": [[1]]},
        "L_f5_lam": [[1]],
        "L_f6_wsos": {"lam_33_flam": [[1]]},
        "out_reg_b": [0, 0],
        "lin_f6_nz": [[0, 1]],
        "lin_f5_nz": [[0, "ind4_q0", 1]],
        "ckls_g2": [[0, 10, 10, 20]],
        "ckls_g3": [[0, 5, 5, 10]],
    }
    return cert, expected_sos_dims, expected_wsos_dims, f5_lin_by_desc


class TestVerifyC96a(unittest.TestCase):
    def test_ast_zero_float_audit(self) -> None:
        self.assertEqual(v96.ast_zero_float_self_audit(), 0)

    def test_champion_certificate_strictly_beats_prior_record(self) -> None:
        self.assertTrue(CHAMP_CERT.exists(), f"Missing champion certificate: {CHAMP_CERT}")
        with gzip.open(CHAMP_CERT, "rt", encoding="utf-8") as f:
            cert = json.load(f, parse_float=v96._reject_json_float, parse_constant=v96._reject_json_float)
        c_num, c_den = cert["c"]
        # Strictly better than prior SOTA [Kamieth2026-96a] = 338229 / 1000000
        self.assertLess(c_num * 1000000, 338229 * c_den, "Champion c* must strictly beat 0.338229")
        self.assertEqual(cert["beta"], [1077, 1250])
        self.assertTrue(cert["monotone_affine_all_c_ge_cstar"])

    def test_full_exact_rational_replay(self) -> None:
        self.assertTrue(CHAMP_CERT.exists())
        self.assertTrue(BASIS_FILE.exists())
        # Run verify_c96a.py in a clean subprocess with -B -O -I -S (pure stdlib, zero bytecode, isolated)
        res = subprocess.run(
            [sys.executable, "-B", "-O", "-I", "-S", str(ROOT / "verify_c96a.py"), str(CHAMP_CERT)],
            capture_output=True, text=True, timeout=180,
        )
        self.assertEqual(res.returncode, 0, f"verify_c96a.py failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
        self.assertIn("Q.E.D. 100% VERIFIED WITH ZERO TOLERANCE", res.stdout)
        self.assertIn("All 6/6 negative controls rejected.", res.stdout)

    def test_hostile_tampered_cholesky_rejected(self) -> None:
        with self.assertRaises(AssertionError):
            v96.verify_cholesky_ldlt_sylvester([[0]], 1000000, "tampered_zero_diag")
        with self.assertRaises(AssertionError):
            v96.verify_cholesky_ldlt_sylvester([[-5]], 1000000, "tampered_neg_diag")
        with self.assertRaises(AssertionError):
            v96.verify_cholesky_ldlt_sylvester([[True]], 1000000, "tampered_bool_entry")
        with self.assertRaises(AssertionError):
            v96.verify_cholesky_ldlt_sylvester([[1]], -10, "tampered_neg_DL")

    def test_hostile_json_float_and_nonfinite_rejected(self) -> None:
        with self.assertRaises(ValueError):
            json.loads('{"x": 0.338}', parse_float=v96._reject_json_float, parse_constant=v96._reject_json_float)
        with self.assertRaises(ValueError):
            json.loads('{"x": NaN}', parse_float=v96._reject_json_float, parse_constant=v96._reject_json_float)
        with self.assertRaises(ValueError):
            json.loads('{"x": Infinity}', parse_float=v96._reject_json_float, parse_constant=v96._reject_json_float)

    def test_hostile_payload_validations_rejected(self) -> None:
        base, sos_d, wsos_d, f5_d = _minimal_valid_mock_cert()
        # Sanity: unmodified mock passes
        v96.validate_cert_payload(base, sos_d, wsos_d, f5_d, 2, 1)

        # 1. Unknown WSOS block key
        bad = copy.deepcopy(base)
        bad["L_f6_wsos"]["fake_wsos_block"] = [[1]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 2. Wrong PSD block dimension
        bad = copy.deepcopy(base)
        bad["L_f6_sos"]["e33"] = [[1], [0, 1]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 3. Understated beta (< 1077/1250)
        bad = copy.deepcopy(base)
        bad["beta"] = [1, 2]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 4. Bool-as-int in D_L
        bad = copy.deepcopy(base)
        bad["D_L"] = True
        bad["D"] = 1
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 5. Duplicate index in lin_f6_nz
        bad = copy.deepcopy(base)
        bad["lin_f6_nz"] = [[0, 1], [0, 1]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 6. Negative induction weight
        bad = copy.deepcopy(base)
        bad["lin_f6_nz"] = [[0, -1]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 7. Violated CKLS AM-GM on g2 and g3
        bad = copy.deepcopy(base)
        bad["ckls_g2"] = [[0, 10, 10, 21]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        bad = copy.deepcopy(base)
        bad["ckls_g3"] = [[0, 5, 5, 11]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

        # 8. Out-of-range index on g2
        bad = copy.deepcopy(base)
        bad["ckls_g2"] = [[236, 1, 1, 1]]
        with self.assertRaises(AssertionError):
            v96.validate_cert_payload(bad, sos_d, wsos_d, f5_d, 2, 1)

    def test_hostile_tampered_overclaimed_c_rejected(self) -> None:
        with gzip.open(CHAMP_CERT, "rt", encoding="utf-8") as f:
            cert = json.load(f, parse_float=v96._reject_json_float, parse_constant=v96._reject_json_float)
        bad = copy.deepcopy(cert)
        bad["c"] = [1, 3]  # Overclaim C_96 < 1/3 -> must fail!
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "bad_c.json.gz"
            with gzip.open(p, "wt", encoding="utf-8") as f:
                json.dump(bad, f)
            res = subprocess.run(
                [sys.executable, "-B", "-O", "-I", "-S", str(ROOT / "verify_c96a.py"), str(p)],
                capture_output=True, text=True, timeout=180,
            )
            self.assertNotEqual(res.returncode, 0, "Tampered c=1/3 certificate must be rejected!")


if __name__ == "__main__":
    unittest.main()
