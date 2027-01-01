#!/usr/bin/env python3
"""Unit tests and hostile negative controls for verify_ntil.py."""

import pathlib
import sys
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import verify_ntil  # noqa: E402


class TestVerifyNtil(unittest.TestCase):
    def test_zero_float_audit(self):
        verify_ntil.audit_zero_float(pathlib.Path(verify_ntil.__file__))

    def test_positive_rot4_n4(self):
        # 4x4 rot4 solution: 8 points
        pts = [[0, 1], [2, 0], [3, 2], [1, 3], [0, 2], [1, 0], [3, 1], [2, 3]]
        res = verify_ntil.verify_configuration(4, pts)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["count"], 8)
        self.assertEqual(res["defect"], 0)
        self.assertEqual(res["symmetry"], "rot4")

    def test_positive_rct4_n9(self):
        # 9x9 rct4 solution: 18 points (2 on main diag + 4 rot4 orbits)
        pts = [
            [0, 4], [0, 5], [1, 1], [1, 2], [2, 5], [2, 7],
            [3, 0], [3, 2], [4, 0], [4, 8], [5, 6], [5, 8],
            [6, 1], [6, 3], [7, 6], [7, 7], [8, 3], [8, 4],
        ]
        res = verify_ntil.verify_configuration(9, pts)
        self.assertEqual(res["status"], "PASS")
        self.assertEqual(res["count"], 18)
        self.assertEqual(res["defect"], 0)
        self.assertEqual(res["symmetry"], "rct4")

    def test_negative_controls(self):
        # 1. Out of bounds
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[0, 0], [5, 1]])
        # 2. Negative coordinate
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[-1, 0], [1, 1]])
        # 3. Duplicate point
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[1, 2], [1, 2]])
        # 4. Horizontal collinear triple
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[2, 0], [2, 1], [2, 4]])
        # 5. Oblique collinear triple (slope 2/3)
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(10, [[1, 1], [4, 3], [7, 5]])
        # 6. Float coordinate rejected
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[1.0, 2]])
        # 7. Bool coordinate rejected
        with self.assertRaises(ValueError):
            verify_ntil.verify_configuration(5, [[True, 2]])


if __name__ == "__main__":
    unittest.main()
