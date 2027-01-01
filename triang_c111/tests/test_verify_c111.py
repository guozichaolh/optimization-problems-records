#!/usr/bin/env python3
"""Unit tests, AST zero-float audit, positive controls, exact geometric/NTT cross-checks, and hostile negative controls for verify_c111.py."""

import copy
import json
import pathlib
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "solver"))

import verify_c111  # noqa: E402
import c111_solver  # noqa: E402

K2_GEOM_PATH = ROOT / "certificates" / "c111_k2_geom.json"
K3_GEOM_PATH = ROOT / "certificates" / "c111_k3_geom.json"
K10_EXACT_PATH = ROOT / "certificates" / "c111_k10_exact.json"


class TestVerifyC111(unittest.TestCase):
    def setUp(self) -> None:
        self.k2_geom = json.loads(K2_GEOM_PATH.read_text(encoding="utf-8-sig"))
        self.k3_geom = json.loads(K3_GEOM_PATH.read_text(encoding="utf-8-sig"))
        self.k10_exact = json.loads(K10_EXACT_PATH.read_text(encoding="utf-8-sig"))

    def test_ast_zero_float_audit(self) -> None:
        verify_c111.audit_zero_float(ROOT / "verify_c111.py")

    def test_positive_control_k2_geom(self) -> None:
        res = verify_c111.verify_certificate(self.k2_geom)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 4)
        self.assertEqual(res["num_points"], 5)
        self.assertTrue(res["decimal_floor_12"].startswith("8.656787855826"))

    def test_positive_control_k3_geom(self) -> None:
        res = verify_c111.verify_certificate(self.k3_geom)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 8)
        self.assertEqual(res["num_points"], 9)
        self.assertTrue(res["decimal_floor_12"].startswith("8.875335972601"))

    def test_positive_control_k10_exact_with_ntt(self) -> None:
        res = verify_c111.verify_certificate(self.k10_exact)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 1024)
        self.assertTrue(res["ntt_crosschecked"])
        self.assertTrue(res["decimal_floor_12"].startswith("9.080887842892"))

    def test_exact_geom_vs_algebraic_agreement_and_nonchain_diamond(self) -> None:
        # 1. Exact agreement between geometric coordinates and recursive chain algebra for K_1, K_2, K_3
        u, l = [0, 1], [0, 1]
        for s in (1, 2, 3):
            u, l = verify_c111.poly_star_int(l, l), verify_c111.poly_mul_int(u, u)
            pts = c111_solver.make_koch_coords_int(s, eps_denom=100)
            poly = verify_c111.exact_gadget_poly(pts)
            ug, lg = verify_c111.factorize_pure_chain_poly(poly, 1 << s)
            self.assertEqual((ug, lg), (u, l))
        # 2. Exact non-chain diamond: P(x, y) = (x^3 + x^2)(y^3 + y^2) + x^2 y^2 (V = 576)
        diamond_pts = [(0, 0), (1, 10), (2, -10), (3, 0)]
        poly_d = verify_c111.exact_gadget_poly(diamond_pts)
        self.assertEqual(poly_d, {(3, 3): 1, (3, 2): 1, (2, 3): 1, (2, 2): 2})
        with self.assertRaises(ValueError):
            verify_c111.factorize_pure_chain_poly(poly_d, 3)

    def test_base_geom_seeded_recursive_chain_roundtrip(self) -> None:
        # Seed recursive chain with explicit geometric K_2 coordinates and double once to K_3!
        pts_k2 = c111_solver.make_koch_coords_int(2, eps_denom=100)
        cert = {
            "mode": "recursive_chain",
            "verify_ntt_crosscheck": True,
            "steps": [
                {"op": "base_geom", "points": [[x, y] for x, y in pts_k2]},
                {"op": "koch_step", "src": 0},
            ],
            "claim": {"B_num": 8875335972, "B_den": 10**9, "expected_n": 8},
        }
        res = verify_c111.verify_certificate(cert)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 8)

    def test_fft_vs_exact_bigint_agreement(self) -> None:
        table = c111_solver.compute_koch_fft_table(10)
        s10, n10, beta10 = table[-1]
        self.assertEqual((s10, n10), (10, 1024))
        self.assertAlmostEqual(beta10, 9.0808878428923, places=11)

    def test_hostile_inflated_claim_geom(self) -> None:
        bad = copy.deepcopy(self.k2_geom)
        bad["claim"]["B_num"] += 1
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_inflated_claim_recursive(self) -> None:
        bad = copy.deepcopy(self.k10_exact)
        bad["claim"]["B_num"] += 1
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_collinear_points(self) -> None:
        bad = copy.deepcopy(self.k2_geom)
        bad["points"] = [[0, 0], [1, 1], [2, 2], [3, 10], [4, 0]]
        bad.pop("expected_poly", None)
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_non_increasing_x(self) -> None:
        bad = copy.deepcopy(self.k2_geom)
        bad["points"][2][0] = bad["points"][1][0]
        bad.pop("expected_poly", None)
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_float_injection(self) -> None:
        bad = copy.deepcopy(self.k10_exact)
        bad["claim"]["B_num"] = float(bad["claim"]["B_num"])
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_tampered_expected_poly(self) -> None:
        bad = copy.deepcopy(self.k2_geom)
        bad["expected_poly"]["2,2"] += 1
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_invalid_step_reference(self) -> None:
        bad = copy.deepcopy(self.k10_exact)
        bad["steps"][1]["src"] = 1  # self-reference cycle
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_hostile_nonchain_in_base_geom(self) -> None:
        bad = {
            "mode": "recursive_chain",
            "steps": [{"op": "base_geom", "points": [[0, 0], [1, 10], [2, -10], [3, 0]]}],
            "claim": {"B_num": 8, "B_den": 1},
        }
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)

    def test_cs_zero_float_static_audit(self) -> None:
        import re
        cs_path = ROOT / "cs" / "C111Certifier" / "Program.cs"
        self.assertTrue(cs_path.exists(), f"Missing {cs_path}")
        src = cs_path.read_text(encoding="utf-8")
        # Strip // line comments and /* */ block comments
        code = re.sub(r"//.*", "", src)
        code = re.sub(r"/\*.*?\*/", "", code, flags=re.DOTALL)
        for forbidden in (r"\bfloat\b", r"\bdouble\b", r"\bdecimal\b", r"Math\.Exp", r"Math\.Log", r"Math\.Sqrt"):
            self.assertIsNone(re.search(forbidden, code), f"Forbidden floating-point token {forbidden} found in Program.cs")

    def test_monotone_renorm_coefficient_lower_bound_k1_to_k8(self) -> None:
        u_ex, l_ex = [0, 1], [0, 1]
        au, al = [1 << 50], [1 << 50]
        eu, el = -49, -49
        for s in range(1, 9):
            u_ex, l_ex = verify_c111.poly_star_int(l_ex, l_ex), verify_c111.poly_mul_int(u_ex, u_ex)
            nu, shu = verify_c111.step_star_renorm_int(al, 1, 52)
            nl, shl = verify_c111.step_mul_renorm_int(au, 1, 52)
            eu, el = 2 * el + shu, 2 * eu + shl
            au, al = nu, nl
            for k in range(1, len(u_ex)):
                exact_u = u_ex[k] << k
                lb_u = (au[k - 1] << eu) if eu >= 0 else (au[k - 1] >> (-eu))
                self.assertLessEqual(lb_u, exact_u, f"U lower bound violated at s={s}, k={k}")
                exact_l = l_ex[k] << k
                lb_l = (al[k - 1] << el) if el >= 0 else (al[k - 1] >> (-el))
                self.assertLessEqual(lb_l, exact_l, f"L lower bound violated at s={s}, k={k}")

    def test_monotone_renorm_positive_control_k15(self) -> None:
        cert = {
            "mode": "monotone_renorm",
            "s_target": 15,
            "B_max": 8192,
            "drop_bits": 48,
            "target_bits": 52,
            "claim": {"B_num": 9083034913221, "B_den": 10**12},
        }
        res = verify_c111.verify_certificate(cert)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 32768)
        self.assertEqual(res["decimal_floor_12"], "9.083034913221")

    def test_monotone_renorm_coarsened_k24(self) -> None:
        cert = {
            "mode": "monotone_renorm",
            "s_target": 24,
            "B_max": 512,
            "drop_bits": 48,
            "target_bits": 52,
            "claim": {"B_num": 9080000000, "B_den": 10**9},
        }
        res = verify_c111.verify_certificate(cert)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["n"], 1 << 24)

    def test_hostile_monotone_renorm_inflated_claim(self) -> None:
        bad = {
            "mode": "monotone_renorm",
            "s_target": 12,
            "B_max": 2048,
            "drop_bits": 48,
            "target_bits": 52,
            "claim": {"B_num": 9083000000, "B_den": 10**9},  # K_12 is only ~9.08254
        }
        with self.assertRaises(ValueError):
            verify_c111.verify_certificate(bad)


if __name__ == "__main__":
    unittest.main()
