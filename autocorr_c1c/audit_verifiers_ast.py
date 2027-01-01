#!/usr/bin/env python3
"""
AST Static Auditor for Dual Orthogonal Zero-Float Verifiers (`verify_c1c_v1.py` & `verify_c1c_v2.py`).

Checks:
  1. Zero float literals, zero `/` (`ast.Div`), zero `assert` (`ast.Assert`).
  2. Zero calls to `float`, `complex`, `round`, `eval`, `exec`, `__import__`.
  3. Zero forbidden imports (`math`, `cmath`, `decimal`, `numpy`, `scipy`, `mpmath`, `sympy`),
     plus `fractions` strictly banned in `verify_c1c_v2.py`.
  4. Zero shared non-`main` top-level function or class names between V1 and V2.
"""
import ast
from pathlib import Path
import sys

BASE_FORBIDDEN_IMPORTS = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy"}
FORBIDDEN_CALLS = {"float", "complex", "round", "eval", "exec", "__import__"}


def audit_file(path, extra_forbidden_imports=()):
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    forbidden_imp = BASE_FORBIDDEN_IMPORTS | set(extra_forbidden_imports)
    violations = []
    top_defs = set()

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name != "main":
                top_defs.add(node.name)

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            violations.append(f"line {node.lineno}: float literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append(f"line {getattr(node, 'lineno', '?')}: true division '/' forbidden")
        elif isinstance(node, ast.Assert):
            violations.append(f"line {node.lineno}: assert statement forbidden")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in forbidden_imp:
                    violations.append(f"line {node.lineno}: forbidden import '{alias.name}'")
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                root = node.module.split(".")[0]
                if root in forbidden_imp:
                    violations.append(f"line {node.lineno}: forbidden import-from '{node.module}'")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                violations.append(f"line {node.lineno}: forbidden call '{node.func.id}()'")

    return violations, top_defs


def main():
    root = Path(__file__).resolve().parent
    v1_path = root / "verify_c1c_v1.py"
    v2_path = root / "verify_c1c_v2.py"

    v1_viol, v1_defs = audit_file(v1_path)
    v2_viol, v2_defs = audit_file(v2_path, extra_forbidden_imports=("fractions",))
    shared = sorted(v1_defs & v2_defs)

    print(f"V1 ({v1_path.name}): {len(v1_viol)} violations, {len(v1_defs)} top-level defs")
    for v in v1_viol:
        print(f"  [V1 VIOLATION] {v}")
    print(f"V2 ({v2_path.name}): {len(v2_viol)} violations, {len(v2_defs)} top-level defs (fractions banned)")
    for v in v2_viol:
        print(f"  [V2 VIOLATION] {v}")
    print(f"Shared non-main definitions between V1 and V2: {len(shared)}")
    for s in shared:
        print(f"  [SHARED DEF] {s}")

    if v1_viol or v2_viol or shared:
        sys.exit(1)
    print("=== AST CROSS-AUDIT PASSED (0 VIOLATIONS, 0 SHARED DEFS) ===")


if __name__ == "__main__":
    main()
