#!/usr/bin/env python3
"""
Cross-Verifier AST Zero-Float & Algorithmic-Independence Audit
for verify_c10b.py (V1) and verify_c10b_v2.py (V2).
"""
import ast
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent
V1_PATH = ROOT.joinpath("verify_c10b.py")
V2_PATH = ROOT.joinpath("verify_c10b_v2.py")

BASE_BANNED_IMPORTS = frozenset({
    "math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy", "statistics",
})
BANNED_CALLS = frozenset({"float", "round", "complex"})


def audit_one(path, ban_fractions=False):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    banned = BASE_BANNED_IMPORTS | ({"fractions"} if ban_fractions else set())
    violations = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name != "main":
                top_defs.add(node.name)
        elif isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name):
                    top_defs.add(t.id)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"{path.name}:{node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append(f"{path.name}:{getattr(node, 'lineno', '?')}: ast.Div (/) forbidden")
        elif isinstance(node, ast.Assert):
            violations.append(f"{path.name}:{node.lineno}: assert statement forbidden")
        elif isinstance(node, ast.Import):
            for al in node.names:
                if al.name.split(".")[0] in banned:
                    violations.append(f"{path.name}:{node.lineno}: banned import {al.name}")
        elif isinstance(node, ast.ImportFrom):
            if (node.module or "").split(".")[0] in banned:
                violations.append(f"{path.name}:{node.lineno}: banned import from {node.module}")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in BANNED_CALLS:
                violations.append(f"{path.name}:{node.lineno}: banned call {node.func.id}()")

    return violations, top_defs


def main():
    v1_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else V1_PATH
    v2_path = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else V2_PATH
    v1_err, v1_defs = audit_one(v1_path, ban_fractions=False)
    v2_err, v2_defs = audit_one(v2_path, ban_fractions=True)
    shared = sorted(v1_defs & v2_defs)

    all_err = list(v1_err) + list(v2_err)
    if shared:
        all_err.append(f"Shared non-main definitions between V1 and V2: {shared}")
    if all_err:
        print("AST CROSS-AUDIT FAILED:")
        for e in all_err:
            print("  -", e)
        sys.exit(1)

    print(f"V1 ({v1_path.name}): 0 violations ({len(v1_defs)} top-level defs)")
    print(f"V2 ({v2_path.name}): 0 violations ({len(v2_defs)} top-level defs, fractions banned)")
    print("Shared non-main definitions: 0")
    print("AST CROSS-AUDIT: PASS")


if __name__ == "__main__":
    main()
