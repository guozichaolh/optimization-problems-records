#!/usr/bin/env python3
"""
Standalone zero-float exact integer verifier for the No-Three-In-Line Problem (C_98).
Checks that a given set of integer lattice points in {0, ..., n-1}^2 has:
  1. Exact integer coordinates within [0, n-1].
  2. All points pairwise distinct.
  3. Zero collinear triples (verified by exact GCD-reduced direction vectors).
Also audits itself for zero floating-point literals and zero ast.Div nodes.
"""

import ast
import json
import math
import pathlib
import sys


def audit_zero_float(filepath: pathlib.Path) -> None:
    source = filepath.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(filepath))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"Float literal found in {filepath}: {node.value!r}")
        if isinstance(node, ast.Div):
            raise AssertionError(f"True-division (/) operator found in {filepath}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise AssertionError(f"float() call found in {filepath}")


def detect_symmetry(n: int, pts_set: set[tuple[int, int]]) -> str:
    rot90_all = all(((n - 1 - y, x) in pts_set) for (x, y) in pts_set)
    if rot90_all:
        return "rot4"
    rot180_all = all(((n - 1 - x, n - 1 - y) in pts_set) for (x, y) in pts_set)
    off_diag_rot90 = all(
        ((n - 1 - y, x) in pts_set)
        for (x, y) in pts_set
        if x != y and (x + y) != (n - 1)
    )
    if rot180_all and off_diag_rot90:
        return "rct4"
    if rot180_all:
        return "rot2"
    return "none"


def verify_configuration(n: int, points: list) -> dict:
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise ValueError(f"Grid size n must be a positive integer, got {n!r}")
    if not isinstance(points, list):
        raise ValueError("points must be a list of [x, y] pairs")

    pts: list[tuple[int, int]] = []
    seen: set[tuple[int, int]] = set()
    row_counts = [0] * n
    col_counts = [0] * n
    main_diag = 0
    anti_diag = 0

    for idx, p in enumerate(points):
        if not isinstance(p, (list, tuple)) or len(p) != 2:
            raise ValueError(f"Point {idx} is not a 2-element coordinate: {p!r}")
        x, y = p[0], p[1]
        if (
            not isinstance(x, int)
            or isinstance(x, bool)
            or not isinstance(y, int)
            or isinstance(y, bool)
        ):
            raise ValueError(f"Point {idx} has non-integer coordinate: {p!r}")
        if x < 0 or x >= n or y < 0 or y >= n:
            raise ValueError(f"Point {idx} out of bounds [0, {n - 1}]: ({x}, {y})")
        pt = (x, y)
        if pt in seen:
            raise ValueError(f"Duplicate point detected: {pt}")
        seen.add(pt)
        pts.append(pt)
        row_counts[x] += 1
        col_counts[y] += 1
        if x == y:
            main_diag += 1
        if x + y == n - 1:
            anti_diag += 1

    k = len(pts)
    for i in range(k):
        xi, yi = pts[i]
        slopes: dict[tuple[int, int], int] = {}
        for j in range(i + 1, k):
            xj, yj = pts[j]
            dx = xj - xi
            dy = yj - yi
            if dx < 0 or (dx == 0 and dy < 0):
                dx = -dx
                dy = -dy
            g = math.gcd(dx, abs(dy))
            key = (dx // g, dy // g)
            prev = slopes.get(key)
            if prev is not None:
                xp, yp = pts[prev]
                cross = (xp - xi) * (yj - yi) - (yp - yi) * (xj - xi)
                assert cross == 0
                raise ValueError(
                    f"Collinear triple found: {pts[i]}, {pts[prev]}, {pts[j]} (cross={cross})"
                )
            slopes[key] = j

    max_row = max(row_counts) if row_counts else 0
    max_col = max(col_counts) if col_counts else 0
    if max_row > 2 or max_col > 2 or main_diag > 2 or anti_diag > 2:
        raise AssertionError("Row/column/diagonal count exceeded 2 despite slope check")

    sym = detect_symmetry(n, seen)
    return {
        "status": "PASS",
        "n": n,
        "count": k,
        "defect": 2 * n - k,
        "max_row": max_row,
        "max_col": max_col,
        "main_diag": main_diag,
        "anti_diag": anti_diag,
        "symmetry": sym,
    }


def main() -> int:
    audit_zero_float(pathlib.Path(__file__))
    if len(sys.argv) < 2:
        print("Usage: python verify_ntil.py <certificate.json>", file=sys.stderr)
        return 2
    cert_path = pathlib.Path(sys.argv[1])
    data = json.loads(cert_path.read_text(encoding="utf-8-sig"))
    if "n" not in data or "points" not in data:
        raise ValueError("Certificate JSON must contain 'n' and 'points'")
    res = verify_configuration(data["n"], data["points"])
    print(
        f"PASS n={res['n']} count={res['count']} defect={res['defect']} "
        f"symmetry={res['symmetry']} max_row={res['max_row']} max_col={res['max_col']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
