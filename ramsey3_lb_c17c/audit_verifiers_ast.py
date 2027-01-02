#!/usr/bin/env python3
"""
Static AST audit for verify_c17c_v1.py and verify_c17c_v2.py.
Enforces:
  - Zero float literals, zero float() calls, zero ast.Div ('/'), zero assert
  - Zero banned imports (V1: math/decimal/numpy/scipy; V2: + fractions/ast/re)
  - Zero shared top-level function names outside main()
"""

import ast
import os
import sys

BANNED_V1 = {"math", "decimal", "numpy", "scipy", "mpmath", "flint", "sympy"}
BANNED_V2 = BANNED_V1 | {"fractions", "ast", "re"}


def audit_file(path, banned_imports):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    violations = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            violations.append(f"line {node.lineno}: ast.Assert forbidden")
        elif isinstance(node, ast.Div):
            violations.append("ast.Div ('/') forbidden")
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            violations.append(f"line {node.lineno}: float literal {node.value!r} forbidden")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            violations.append(f"line {node.lineno}: float() call forbidden")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in banned_imports:
                    violations.append(f"line {node.lineno}: banned import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in banned_imports:
                    violations.append(f"line {node.lineno}: banned from-import {node.module}")
    return top_defs, violations


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    v1_path = os.path.join(base, "verify_c17c_v1.py")
    v2_path = os.path.join(base, "verify_c17c_v2.py")

    v1_defs, v1_viol = audit_file(v1_path, BANNED_V1)
    v2_defs, v2_viol = audit_file(v2_path, BANNED_V2)

    shared = (v1_defs & v2_defs) - {"main"}
    ok = True
    if v1_viol:
        ok = False
        for v in v1_viol:
            sys.stderr.write("V1 VIOLATION: " + v + "\n")
    if v2_viol:
        ok = False
        for v in v2_viol:
            sys.stderr.write("V2 VIOLATION: " + v + "\n")
    if shared:
        ok = False
        sys.stderr.write("SHARED NON-MAIN DEFS: " + str(sorted(shared)) + "\n")

    if not ok:
        sys.exit(1)

    print("AST AUDIT PASS")
    print(f"  V1 top-level defs: {len(v1_defs)} (0 violations)")
    print(f"  V2 top-level defs: {len(v2_defs)} (0 violations)")
    print("  Shared non-main defs: 0")


if __name__ == "__main__":
    main()
