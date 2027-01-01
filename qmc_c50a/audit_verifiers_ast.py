#!/usr/bin/env python3
"""
AST security & zero-float / zero-div / zero-assert / orthogonality auditor for
verify_c50a_v1.py and verify_c50a_v2.py (banning `fractions` in V2!).
"""
import ast
import os
import sys

BANNED_COMMON = {
    "math", "cmath", "decimal", "numpy", "scipy", "sympy",
    "mpmath", "ctypes", "subprocess", "statistics", "random",
}
BANNED_CALLS = {"float", "complex", "eval", "exec", "compile", "__import__", "round"}


def audit_one(path: str, ban_fractions: bool = False):
    with open(path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=path)
    banned = set(BANNED_COMMON)
    if ban_fractions:
        banned.add("fractions")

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
            violations.append(f"Line {node.lineno}: true-division `/`")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.Div):
            violations.append(f"Line {node.lineno}: true-division `/=`")
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in banned:
                    violations.append(f"Line {node.lineno}: banned import {a.name}")
        elif isinstance(node, ast.ImportFrom):
            if (node.module or "").split(".")[0] in banned:
                violations.append(f"Line {node.lineno}: banned from-import {node.module}")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in BANNED_CALLS:
                violations.append(f"Line {node.lineno}: banned call {node.func.id}()")

    return violations, top_defs


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    v1_p = os.path.join(here, "verify_c50a_v1.py")
    v2_p = os.path.join(here, "verify_c50a_v2.py")

    v1_v, v1_d = audit_one(v1_p, ban_fractions=False)
    print(f"V1 (verify_c50a_v1.py): {len(v1_v)} violations, {len(v1_d)} top-level defs")
    for x in v1_v:
        print("  [V1]", x)

    v2_v, v2_d = [], set()
    if os.path.exists(v2_p):
        v2_v, v2_d = audit_one(v2_p, ban_fractions=True)
        print(f"V2 (verify_c50a_v2.py, fractions banned): {len(v2_v)} violations, {len(v2_d)} top-level defs")
        for x in v2_v:
            print("  [V2]", x)
        shared = sorted(v1_d & v2_d)
        print(f"Shared non-main defs: {len(shared)} {shared}")
        if shared:
            sys.exit(1)

    if v1_v or v2_v:
        sys.exit(1)
    print("AST AUDIT PASS: 0 violations, 0 shared non-main defs.")


if __name__ == "__main__":
    main()
