#!/usr/bin/env python3
"""Cross-verifier AST zero-float, zero-div, zero-assert, zero-shared-code audit for C_70a."""
import ast
from pathlib import Path
import sys


BANNED_BASE = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy", "statistics", "random", "importlib"}
BANNED_CALLS = {"float", "complex", "round", "eval", "exec", "compile", "__import__", "truediv"}


def audit_file(path, extra_banned_mods=()):
    src = Path(path).read_text(encoding="utf-8")
    tree = ast.parse(src)
    banned = set(BANNED_BASE) | set(extra_banned_mods)
    viols = []
    top_defs = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and node.name != "main":
            top_defs.add(node.name)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            viols.append(f"L{node.lineno}:float_or_complex_literal")
        elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
            viols.append(f"L{node.lineno}:ast_Div")
        elif isinstance(node, ast.Assert):
            viols.append(f"L{node.lineno}:ast_Assert")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in BANNED_CALLS:
                viols.append(f"L{node.lineno}:banned_call_{node.func.id}")
            elif isinstance(node.func, ast.Attribute) and node.func.attr in ("float", "complex", "round", "__float__", "evalf"):
                viols.append(f"L{node.lineno}:banned_attr_{node.func.attr}")
        elif isinstance(node, ast.Import):
            for al in node.names:
                if al.name.split(".")[0] in banned:
                    viols.append(f"L{node.lineno}:banned_import_{al.name}")
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in banned:
                viols.append(f"L{node.lineno}:banned_from_{node.module}")
    return viols, top_defs


def main():
    root = Path(__file__).resolve().parent
    v1_viols, v1_defs = audit_file(root / "verify_c70a_v1.py")
    v2_viols, v2_defs = audit_file(root / "verify_c70a_v2.py", extra_banned_mods=("fractions",))
    shared = sorted(v1_defs & v2_defs)
    if v1_viols or v2_viols or shared:
        print("AST CROSS-AUDIT FAILED!")
        print("  V1 violations:", v1_viols)
        print("  V2 violations:", v2_viols)
        print("  Shared non-main defs:", shared)
        sys.exit(1)
    print(f"AST CROSS-AUDIT PASSED: 0 violations in V1 ({len(v1_defs)} defs) and V2 ({len(v2_defs)} defs, fractions banned); 0 shared non-main definitions.")


if __name__ == "__main__":
    main()
