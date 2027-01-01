#!/usr/bin/env python3
"""Dual-verifier unit tests & 10-case planted-error adversarial negative controls for C_70a."""
import copy
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import audit_verifiers_ast as AUD
import verify_c70a_v1 as V1
import verify_c70a_v2 as V2


class TestVerifyC70aDual(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cert_path = ROOT / "certificates" / "c70a_record.json"
        cls.base_cert = json.loads(cls.cert_path.read_text(encoding="utf-8"))

    def _assert_both_reject(self, mutated_obj, raw_text=None):
        fd, tmp = tempfile.mkstemp(suffix=".json")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                if raw_text is not None:
                    fh.write(raw_text)
                else:
                    json.dump(mutated_obj, fh)
            with self.assertRaises(V1.CertError):
                V1.verify_certificate(tmp, quiet=True)
            with self.assertRaises(V2.V2Failure):
                V2.verify_v2(tmp, quiet=True)
        finally:
            os.unlink(tmp)

    def test_01_ast_cross_audit(self):
        v1_v, v1_d = AUD.audit_file(ROOT / "verify_c70a_v1.py")
        v2_v, v2_d = AUD.audit_file(ROOT / "verify_c70a_v2.py", extra_banned_mods=("fractions",))
        self.assertEqual(v1_v, [])
        self.assertEqual(v2_v, [])
        self.assertEqual(v1_d & v2_d, set())

    def test_02_dual_verification_passes(self):
        r1 = V1.verify_certificate(self.cert_path, quiet=True)
        r2 = V2.verify_v2(self.cert_path, quiet=True)
        self.assertEqual(r1["sha256"], r2["sha256"])
        self.assertEqual((r1["c70_ub"].numerator, r1["c70_ub"].denominator), r2["c70_r"])
        self.assertEqual((r1["lsym_ub"].numerator, r1["lsym_ub"].denominator), r2["lsym_r"])

    def test_03_nc_overclaimed_c70(self):
        d = copy.deepcopy(self.base_cert)
        d["target_bounds"]["C_70_upper"] = [1735190, 1000000]
        self._assert_both_reject(d)

    def test_04_nc_overclaimed_lsym(self):
        d = copy.deepcopy(self.base_cert)
        d["target_bounds"]["L_sym_upper"] = [296888, 1000000]
        self._assert_both_reject(d)

    def test_05_nc_not_beating_sota(self):
        d = copy.deepcopy(self.base_cert)
        d["target_bounds"]["C_70_upper"] = [1735731, 1000000]
        self._assert_both_reject(d)

    def test_06_nc_decreased_basis_weight(self):
        d = copy.deepcopy(self.base_cert)
        d["basis_terms"][1]["weight"][0] -= 1000
        self._assert_both_reject(d)

    def test_07_nc_decreased_C0(self):
        d = copy.deepcopy(self.base_cert)
        d["upper_envelope"]["C0"][0] -= 500
        self._assert_both_reject(d)

    def test_08_nc_decreased_C2(self):
        d = copy.deepcopy(self.base_cert)
        d["upper_envelope"]["C2"][0] -= 1000
        self._assert_both_reject(d)

    def test_09_nc_invalid_cub2_k8(self):
        d = copy.deepcopy(self.base_cert)
        d["basis_terms"][1]["k"] = 8
        self._assert_both_reject(d)

    def test_10_nc_decreased_j0(self):
        d = copy.deepcopy(self.base_cert)
        d["entropy_quadratic_envelope"]["j0"][0] -= 100
        self._assert_both_reject(d)

    def test_11_nc_float_literal_json(self):
        self._assert_both_reject(None, raw_text='{"schema": "c70a_cub2_v1", "x": 1.5}')

    def test_12_nc_duplicate_key_json(self):
        self._assert_both_reject(None, raw_text='{"a": 1, "a": 2}')


if __name__ == "__main__":
    unittest.main(verbosity=2)
