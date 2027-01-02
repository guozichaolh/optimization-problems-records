#!/usr/bin/env python3
"""
AST security and orthogonality auditor for C_20c dual zero-float verifiers.
Enforces:
  - 0 float or complex literals
  - 0 ast.Div (`/`) operators
  - 0 ast.Assert statements
  - 0 banned imports (math, decimal, cmath, numpy, scipy, mpmath, float; fractions also banned on V2)
  - Mandatory parse_float and parse_constant hooks in json.loads
  - 0 shared non-main top-level function names between V1 and V2
"""
import ast
import pathlib
import sys

BASE = pathlib.Path(__file__).resolve().parent

BANNED_COMMON = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy", "flint", "gmpy2"}
BANNED_V2 = BANNED_COMMON | {"fractions"}
BANNED_CALLS = {"float", "complex", "eval", "exec"}


def audit_file(path, banned_mods):
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    violations = []
    defs = set()
    has_pf = False
    has_pc = False

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"Line {node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append(f"Line {getattr(node, 'lineno', '?')}: ast.Div (/) forbidden")
        elif isinstance(node, ast.Assert):
            violations.append(f"Line {node.lineno}: ast.Assert forbidden")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in banned_mods:
                    violations.append(f"Line {node.lineno}: banned import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root in banned_mods:
                violations.append(f"Line {node.lineno}: banned from-import {node.module}")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALLS:
                violations.append(f"Line {node.lineno}: banned call {node.func.id}()")
            for kw in node.keywords:
                if kw.arg == "parse_float":
                    has_pf = True
                elif kw.arg == "parse_constant":
                    has_pc = True

    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            defs.add(node.name)

    if not has_pf:
        violations.append("Missing parse_float hook in json.loads")
    if not has_pc:
        violations.append("Missing parse_constant hook in json.loads")
    return violations, defs


def main():
    v1_path = BASE / "verify_c20c_v1.py"
    v2_path = BASE / "verify_c20c_v2.py"
    v1_viols, v1_defs = audit_file(v1_path, BANNED_COMMON)
    v2_viols, v2_defs = audit_file(v2_path, BANNED_V2)
    shared = sorted((v1_defs & v2_defs) - {"main"})

    sys.stdout.write(f"V1 (verify_c20c_v1.py): {len(v1_viols)} violations, {len(v1_defs)} top-level defs\n")
    sys.stdout.write(f"V2 (verify_c20c_v2.py): {len(v2_viols)} violations, {len(v2_defs)} top-level defs\n")
    sys.stdout.write(f"Shared non-main defs: {shared} ({len(shared)})\n")

    if v1_viols or v2_viols or shared:
        for v in v1_viols:
            sys.stderr.write("V1 VIOLATION: " + v + "\n")
        for v in v2_viols:
            sys.stderr.write("V2 VIOLATION: " + v + "\n")
        if shared:
            sys.stderr.write("SHARED DEFS: " + str(shared) + "\n")
        raise SystemExit(1)

    sys.stdout.write("=== AST AUDIT PASSED (0 violations, 0 shared non-main defs) ===\n")


if __name__ == "__main__":
    main()
