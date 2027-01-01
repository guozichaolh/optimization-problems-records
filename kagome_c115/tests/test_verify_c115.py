#!/usr/bin/env python3
"""
Self-contained zero-float verification test suite for the kagome_c115 submission package:
  - Python AST zero-float audit (verify_c115.py)
  - C# static zero-float audit across ALL C# source files (LatticeCore.cs, IntervalVerifier.cs, Verifier.cs, Program.cs)
  - Honeycomb geometry, D_3 symmetries, M14 universal hub coverage, and fused 2-cell exact integer agreement
  - Bit-for-bit 3-way cross-verification (Python exact == C# BigInteger exact, bracketed by C# Int128 interval)
    on both 3hex baseline certificates AND full-degree polynomial elevation equivalence
  - Zero-float overflow-checked Int128 verification of both 6hex_tri world-record certificates
    [0.5243738, 0.5244703] (width 0.0000965 < 10^-4, 648,906 D_3 orbits each)
  - 12 hostile negative controls (7 Python + 6 C# IntervalVerifier/ExactVerifier, including Int128 overflow & excess-degree)
"""

import copy
import json
import os
import pathlib
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import verify_c115 as vc  # noqa: E402

CERT_L_PATH = ROOT / "certificates" / "c115_3hex_L_524342.json"
CERT_U_PATH = ROOT / "certificates" / "c115_3hex_U_524531.json"
CERT_6L_PATH = ROOT / "certificates" / "c115_6hex_L_5243738.json"
CERT_6U_PATH = ROOT / "certificates" / "c115_6hex_U_5244703.json"


def _resolve_cs_verifier_exe() -> pathlib.Path:
    env_exe = os.environ.get("C115_VERIFIER_EXE")
    if env_exe:
        p = pathlib.Path(env_exe)
        if p.exists():
            return p
    base = ROOT / "cs" / "C115Verifier" / "bin" / "Release" / "net10.0"
    for name in ("C115Verifier.exe", "C115Verifier"):
        p = base / name
        if p.exists():
            return p
    raise FileNotFoundError(
        "C115Verifier binary not found. Build cs/C115Verifier (dotnet build -c Release) "
        "or set C115_VERIFIER_EXE to the compiled binary path."
    )


class TestVerifyC115Package(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cs_exe = _resolve_cs_verifier_exe()

    def test_ast_zero_float_audit(self) -> None:
        vc.audit_zero_float(ROOT / "verify_c115.py")

    def test_cs_verifiers_static_zero_float_audit(self) -> None:
        """Static zero-float audit across EVERY C# file in cs/C115Verifier."""
        cs_dir = ROOT / "cs" / "C115Verifier"
        cs_files = sorted(cs_dir.glob("*.cs"))
        self.assertEqual(
            [f.name for f in cs_files],
            ["IntervalVerifier.cs", "LatticeCore.cs", "Program.cs", "Verifier.cs"],
        )
        for fpath in cs_files:
            src = fpath.read_text(encoding="utf-8")
            src_clean = re.sub(r"//.*", "", src)
            src_clean = re.sub(r"/\*.*?\*/", "", src_clean, flags=re.S)
            src_clean = re.sub(r'"(?:\\.|[^"\\])*"', '""', src_clean)
            for forbidden in (
                r"\bdouble\b", r"\bfloat\b", r"\bdecimal\b", r"\bDecimal\b", r"\bHalf\b",
                r"\bSingle\b", r"\bDouble\b", r"\bMath\.", r"\bMathF\.",
                r"\bTotalSeconds\b", r"\bTotalMilliseconds\b", r"(?<![A-Za-z0-9_])\d+\.\d+",
            ):
                self.assertIsNone(
                    re.search(forbidden, src_clean),
                    f"Forbidden floating-point token {forbidden} found in {fpath.name}",
                )

    def test_patch_geometries_and_d3_symmetries(self) -> None:
        for name, exp_cells, exp_a, exp_b, exp_ports, exp_ext_a, exp_ext_b in (
            ("3hex", 13, 7, 6, 9, 3, 6),
            ("6hex_tri", 22, 10, 12, 12, 9, 3),
        ):
            cells, _ = vc.patch_cells(name)
            self.assertEqual(len(cells), exp_cells)
            self.assertEqual(sum(1 for z in cells if vc.cell_sign(z) == 1), exp_a)
            self.assertEqual(sum(1 for z in cells if vc.cell_sign(z) == -1), exp_b)
            ports = vc.boundary_walk(set(cells))
            self.assertEqual(len(ports), exp_ports)
            ext = [y for _, y in ports]
            self.assertEqual(len(set(ext)), exp_ports)
            self.assertEqual(sum(1 for y in ext if vc.cell_sign(y) == 1), exp_ext_a)
            self.assertEqual(sum(1 for y in ext if vc.cell_sign(y) == -1), exp_ext_b)
            isos = vc.find_colour_preserving_isometries(set(cells), set(cells))
            self.assertEqual(len(isos), 6)

    def test_m14_hub_geometry_and_champion_containment(self) -> None:
        s_list, g = vc.patch_cells("6hex_tri")
        s_cells = set(s_list)
        m14 = {u for u in s_cells if (u[0] - 3, u[1]) in s_cells}
        self.assertEqual(len(m14), 14)
        self.assertIn(g, m14)
        self.assertEqual(sum(1 for u in m14 if vc.cell_sign(u) == 1), 6)
        self.assertEqual(len(vc.boundary_walk(m14)), 10)
        for cert_path in (CERT_6L_PATH, CERT_6U_PATH):
            cert = json.loads(cert_path.read_text(encoding="utf-8-sig"))
            for tid, coords in cert["subpatches"].items():
                pts = {(c[0], c[1]) for c in coords}
                self.assertTrue(pts.issubset(m14), f"{cert_path.name}: {tid} not subset of M14")

    def test_fused_2cell_equals_sequential_1cell_exact_int(self) -> None:
        law0_A = [100, 20, 20, 20, 50]
        law1_A = [80, 25, 25, 25, 55]
        law1_B = [80, 25, 25, 25, 55]
        g = (4, 1)
        nb_b = (5, 2)
        z1 = [z for z in vc.neighbors(nb_b) if z != g][0]
        cur = {g}
        ws_3, _ = vc.get_words(3)
        vec0 = [[i + 1] for i in range(len(ws_3))]

        v_seq, s_seq = vc.lift_one_cell(vec0, cur, nb_b, law0_A, law1_A, law1_B)
        v_seq, s_seq = vc.lift_one_cell(v_seq, s_seq, z1, law0_A, law1_A, law1_B)
        v_fused, s_fused = vc.lift_two_cells(vec0, cur, nb_b, z1, law0_A, law1_A, law1_B)
        self.assertEqual(s_seq, s_fused)
        self.assertEqual(v_seq, v_fused)

    def test_positive_control_3hex_cross_verified_three_ways(self) -> None:
        for cert_path in (CERT_L_PATH, CERT_U_PATH):
            cert = json.loads(cert_path.read_text(encoding="utf-8-sig"))
            res_py = vc.verify_certificate(cert)
            self.assertEqual(res_py["status"], "PASS")
            self.assertEqual(res_py["num_orbits"], 8767)
            self.assertGreater(res_py["min_bernstein_coeff"], 0)

            p_ex = subprocess.run(
                [str(self.cs_exe), "--mode", "verify", "--cert", str(cert_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(p_ex.returncode, 0, f"C# exact verify failed: {p_ex.stderr}")
            m_ex = re.search(r"min_coeff=(\d+)", p_ex.stdout)
            self.assertIsNotNone(m_ex, p_ex.stdout)
            self.assertEqual(int(m_ex.group(1)), res_py["min_bernstein_coeff"])

            p_iv = subprocess.run(
                [str(self.cs_exe), "--mode", "verify-interval", "--cert", str(cert_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(p_iv.returncode, 0, f"C# interval verify failed: {p_iv.stderr}")
            m_iv = re.search(r"min_lo=(-?\d+), min_hi=(-?\d+)", p_iv.stdout)
            self.assertIsNotNone(m_iv, p_iv.stdout)
            min_lo, min_hi = int(m_iv.group(1)), int(m_iv.group(2))
            denom = cert["M"] * ((cert["Q"] ** 3) ** 13) * (cert["Q_del"] ** 9)
            exact_scaled = res_py["min_bernstein_coeff"] << 96
            self.assertGreater(min_lo, 0)
            self.assertLessEqual(min_lo * denom, exact_scaled)
            self.assertGreaterEqual(min_hi * denom, exact_scaled)

    def test_positive_full_deg_3hex_three_way_agreement(self) -> None:
        base_cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        base_py = vc.verify_certificate(base_cert)
        elev_cert = copy.deepcopy(base_cert)
        elevated = False
        for ent in elev_cert["entries"]:
            ta_pts = elev_cert["subpatches"][ent["tid_a"]]
            n_a = sum(1 for c in ta_pts if vc.cell_sign((c[0], c[1])) == 1)
            if n_a >= 2 and len(ent["coeffs"]) == 2:
                c0, c1 = ent["coeffs"]
                ent["coeffs"] = [c0, c0 + c1, c1]
                elevated = True
                break
        self.assertTrue(elevated)
        res_py = vc.verify_certificate(elev_cert)
        self.assertEqual(res_py["min_bernstein_coeff"], base_py["min_bernstein_coeff"])

        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "elev_3hex.json"
            p.write_text(json.dumps(elev_cert), encoding="utf-8")
            p_ex = subprocess.run([str(self.cs_exe), "--mode", "verify", "--cert", str(p)], capture_output=True, text=True)
            self.assertEqual(p_ex.returncode, 0, p_ex.stderr)
            m_ex = re.search(r"min_coeff=(\d+)", p_ex.stdout)
            self.assertIsNotNone(m_ex, p_ex.stdout)
            self.assertEqual(int(m_ex.group(1)), base_py["min_bernstein_coeff"])

            p_iv = subprocess.run([str(self.cs_exe), "--mode", "verify-interval", "--cert", str(p)], capture_output=True, text=True)
            self.assertEqual(p_iv.returncode, 0, p_iv.stderr)
            m_iv = re.search(r"min_lo=(-?\d+), min_hi=(-?\d+)", p_iv.stdout)
            self.assertIsNotNone(m_iv, p_iv.stdout)
            min_lo, min_hi = int(m_iv.group(1)), int(m_iv.group(2))
            denom = elev_cert["M"] * ((elev_cert["Q"] ** 3) ** 13) * (elev_cert["Q_del"] ** 9)
            exact_scaled = base_py["min_bernstein_coeff"] << 96
            self.assertGreater(min_lo, 0)
            self.assertLessEqual(min_lo * denom, exact_scaled)
            self.assertGreaterEqual(min_hi * denom, exact_scaled)

    def test_positive_control_6hex_world_records_zero_float(self) -> None:
        for cert_path, exp_tag in (
            (CERT_6L_PATH, "P=52437380/100000000"),
            (CERT_6U_PATH, "P=52447030/100000000"),
        ):
            proc = subprocess.run(
                [str(self.cs_exe), "--mode", "verify-interval", "--cert", str(cert_path)],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, f"C# verify-interval failed on {cert_path}: {proc.stderr}")
            self.assertIn("[C# ZERO-FLOAT INT128 VERIFIED]", proc.stdout)
            self.assertIn("orbits=648906", proc.stdout)
            self.assertIn(exp_tag, proc.stdout)

    def _run_cs_interval_expect_fail(self, raw_text: str) -> subprocess.CompletedProcess:
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "hostile.json"
            p.write_text(raw_text, encoding="utf-8")
            proc = subprocess.run(
                [str(self.cs_exe), "--mode", "verify-interval", "--cert", str(p)],
                capture_output=True, text=True,
            )
        self.assertNotEqual(proc.returncode, 0, f"Hostile cert unexpectedly PASSED: {proc.stdout}")
        return proc

    def test_hostile_martini_sign_flip(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["sigma"] = -1
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)

    def test_hostile_exterior_q_too_small(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["Q_A0"] = 5000
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)

    def test_hostile_float_injection(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["P"] = float(cert["P"])
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)

    def test_hostile_tampered_isometry_word(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        ws_5, _ = vc.get_words(5)
        orig_wb = cert["entries"][0]["wb"]
        cert["entries"][0]["wb"] = ws_5[0] if ws_5[0] != orig_wb else ws_5[1]
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)

    def test_hostile_inflated_p_claim(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["P"] = 52460000
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)

    def test_hostile_excess_degree_rejected_python_and_cs(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        ent0 = cert["entries"][0]
        n_a = sum(1 for c in cert["subpatches"][ent0["tid_a"]] if vc.cell_sign((c[0], c[1])) == 1)
        ent0["coeffs"] = [1] * (cert["weight_deg"] + n_a + 1)
        with self.assertRaises(ValueError):
            vc.verify_certificate(cert)
        self._run_cs_interval_expect_fail(json.dumps(cert))

    def test_cs_hostile_int128_overflow_rejected(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["entries"][0]["coeffs"] = [10**30, 10**30]
        proc = self._run_cs_interval_expect_fail(json.dumps(cert))
        self.assertIn("OverflowException", proc.stderr)

    def test_cs_hostile_martini_sign_flip_6hex(self) -> None:
        cert = json.loads(CERT_6L_PATH.read_text(encoding="utf-8-sig"))
        cert["sigma"] = -1
        proc = self._run_cs_interval_expect_fail(json.dumps(cert))
        self.assertIn("Martini sign check failed", proc.stderr)

    def test_cs_hostile_tampered_word_6hex(self) -> None:
        cert = json.loads(CERT_6L_PATH.read_text(encoding="utf-8-sig"))
        ent0 = cert["entries"][0]
        ta = {(c[0], c[1]) for c in cert["subpatches"][ent0["tid_a"]]}
        tb = {(c[0], c[1]) for c in cert["subpatches"][ent0["tid_b"]]}
        ws_t, _ = vc.get_words(len(vc.boundary_walk(ta)))
        valid_images = {
            vc.permute_word_packed(ent0["wa"], perm)
            for perm, _ in vc.find_colour_preserving_isometries(ta, tb)
        }
        ent0["wb"] = next(w for w in ws_t if w not in valid_images)
        proc = self._run_cs_interval_expect_fail(json.dumps(cert))
        self.assertIn("No isometry maps", proc.stderr)

    def test_hostile_subpatch_3tuple_and_exact_verifier_float(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        bad_coord = copy.deepcopy(cert)
        first_tid = next(iter(bad_coord["subpatches"]))
        bad_coord["subpatches"][first_tid][0].append(1.5)
        with self.assertRaises(ValueError):
            vc.verify_certificate(bad_coord)
        self._run_cs_interval_expect_fail(json.dumps(bad_coord))

        raw_wd = CERT_L_PATH.read_text(encoding="utf-8-sig").replace('"weight_deg": 1', '"weight_deg": 1.0', 1)
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td) / "bad_wd.json"
            p.write_text(raw_wd, encoding="utf-8")
            p_ex = subprocess.run([str(self.cs_exe), "--mode", "verify", "--cert", str(p)], capture_output=True, text=True)
            self.assertNotEqual(p_ex.returncode, 0)
            self.assertIn("Float literal rejected", p_ex.stderr)
            p_iv = subprocess.run([str(self.cs_exe), "--mode", "verify-interval", "--cert", str(p)], capture_output=True, text=True)
            self.assertNotEqual(p_iv.returncode, 0)
            self.assertIn("Float literal rejected", p_iv.stderr)

    def test_cs_hostile_float_literal_6hex(self) -> None:
        raw = CERT_6L_PATH.read_text(encoding="utf-8-sig").replace("52437380", "52437380.0", 1)
        proc = self._run_cs_interval_expect_fail(raw)
        self.assertIn("Float literal rejected", proc.stderr)

    def test_cs_hostile_b_only_subpatch_rejected(self) -> None:
        cert = json.loads(CERT_L_PATH.read_text(encoding="utf-8-sig"))
        cert["subpatches"]["B0"] = [[5, 2]]
        cert["subpatches"]["B1"] = [[2, 2]]
        ws_3, _ = vc.get_words(3)
        cert["entries"].append({
            "tid_a": "B0", "wa": ws_3[0], "tid_b": "B1", "wb": ws_3[0], "coeffs": [100, 100],
        })
        self._run_cs_interval_expect_fail(json.dumps(cert))


if __name__ == "__main__":
    unittest.main()
