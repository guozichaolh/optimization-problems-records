#!/usr/bin/env python3
"""
Strict AST Auditor for C_70a v2 Dual Zero-Float Verifiers (V1 and V2).
Checks:
  1. Zero float literals (ast.Constant with float/complex).
  2. Zero ast.Div (/) operators.
  3. Zero ast.Assert statements.
  4. Only stdlib allowlisted imports (V1: hashlib,json,os,sys,fractions; V2: hashlib,json,os,sys — fractions BANNED!).
  5. Zero calls to float() or complex().
  6. Zero shared non-main top-level function definitions between V1 and V2.
"""
import ast
import os
import sys

ALLOWED_V1 = {"hashlib", "json", "os", "sys", "fractions"}
ALLOWED_V2 = {"hashlib", "json", "os", "sys"}


def audit_file(path, allowed_imports):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    violations = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"L{node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append("ast.Div (/) operator forbidden")
        elif isinstance(node, ast.Assert):
            violations.append(f"L{node.lineno}: ast.Assert forbidden")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root not in allowed_imports:
                    violations.append(f"L{node.lineno}: forbidden import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root not in allowed_imports:
                violations.append(f"L{node.lineno}: forbidden from-import {node.module}")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in ("float", "complex", "eval", "exec"):
                violations.append(f"L{node.lineno}: forbidden call {node.func.id}()")

    return violations, top_defs


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    v1_path = os.path.join(here, "verify_c70a_v2_v1.py")
    v2_path = os.path.join(here, "verify_c70a_v2_v2.py")

    v1_err, v1_defs = audit_file(v1_path, ALLOWED_V1)
    v2_err, v2_defs = audit_file(v2_path, ALLOWED_V2)
    shared = (v1_defs & v2_defs) - {"main"}

    print(f"V1 ({os.path.basename(v1_path)}): {len(v1_err)} violations, {len(v1_defs)} top-level defs")
    for e in v1_err:
        print(f"  [V1 ERR] {e}")
    print(f"V2 ({os.path.basename(v2_path)}): {len(v2_err)} violations, {len(v2_defs)} top-level defs")
    for e in v2_err:
        print(f"  [V2 ERR] {e}")
    print(f"Shared non-main defs: {sorted(shared)} ({len(shared)})")

    if v1_err or v2_err or shared:
        sys.exit(1)
    print("=== AST AUDIT PASSED (0 violations, 0 shared non-main defs) ===")


if __name__ == "__main__":
    main()
