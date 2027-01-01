#!/usr/bin/env python3
"""
AST security & zero-float / zero-div / zero-assert / orthogonality auditor for
verify_c42a_v1.py and verify_c42a_v2.py.
"""
import ast
import os
import sys

BANNED_MODULES = {
    "math", "cmath", "fractions", "decimal", "numpy", "scipy", "sympy",
    "mpmath", "ctypes", "subprocess", "statistics", "random",
}
BANNED_CALLS = {"float", "complex", "eval", "exec", "compile", "__import__", "round"}


def audit_file(path: str):
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=path)
    violations = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name != "main":
                top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"Line {node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Assert):
            violations.append(f"Line {node.lineno}: assert statement")
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            violations.append(f"Line {node.lineno}: true-division `/` operator")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            violations.append(f"Line {node.lineno}: true-division `/=` operator")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in BANNED_MODULES:
                    violations.append(f"Line {node.lineno}: banned import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root in BANNED_MODULES:
                violations.append(f"Line {node.lineno}: banned from-import {node.module}")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in BANNED_CALLS:
                violations.append(f"Line {node.lineno}: banned call {node.func.id}()")

    return violations, top_defs


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    v1_path = os.path.join(here, "verify_c42a_v1.py")
    v2_path = os.path.join(here, "verify_c42a_v2.py")

    v1_viol, v1_defs = audit_file(v1_path)
    print(f"V1 ({os.path.basename(v1_path)}): {len(v1_viol)} violations, {len(v1_defs)} top-level defs")
    for v in v1_viol:
        print(f"  [V1 VIOLATION] {v}")

    v2_viol = []
    v2_defs = set()
    if os.path.exists(v2_path):
        v2_viol, v2_defs = audit_file(v2_path)
        print(f"V2 ({os.path.basename(v2_path)}): {len(v2_viol)} violations, {len(v2_defs)} top-level defs")
        for v in v2_viol:
            print(f"  [V2 VIOLATION] {v}")
        shared = sorted(v1_defs & v2_defs)
        print(f"Shared non-main defs between V1 and V2: {len(shared)} {shared}")
        if shared:
            sys.exit(1)

    if v1_viol or v2_viol:
        sys.exit(1)
    print("AST AUDIT PASS: 0 violations, 0 shared non-main defs.")


if __name__ == "__main__":
    main()
