"""Strict AST auditor for verify_c117a_v1.py and verify_c117a_v2.py.

Checks:
- Zero float literals, zero float() calls, zero ast.Div ('/'), zero ast.Assert.
- V1 allowed imports: {fractions, json, sys}.
- V2 allowed imports: {json, sys} (fractions strictly forbidden).
- Zero shared non-main function definitions between V1 and V2.
"""

import ast
import os
import sys

FORBIDDEN_CALLS = {"float", "eval", "exec", "compile", "__import__"}


def audit_file(path, allowed_imports):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    violations = []
    defs = set()

    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            defs.add(node.name)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root not in allowed_imports:
                    violations.append(f"Forbidden import '{alias.name}' at line {node.lineno}")
        elif isinstance(node, ast.ImportFrom):
            mod = (node.module or "").split(".")[0]
            if mod not in allowed_imports:
                violations.append(f"Forbidden import-from '{node.module}' at line {node.lineno}")
        elif isinstance(node, ast.Constant):
            if isinstance(node.value, float) or isinstance(node.value, complex):
                violations.append(f"Float/complex literal {node.value!r} at line {node.lineno}")
        elif isinstance(node, ast.Div):
            violations.append(f"Forbidden true division '/' at line {getattr(node, 'lineno', '?')}")
        elif isinstance(node, ast.Assert):
            violations.append(f"Forbidden assert statement at line {node.lineno}")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                violations.append(f"Forbidden call '{node.func.id}' at line {node.lineno}")

    return defs, violations


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    v1_path = os.path.join(base, "verify_c117a_v1.py")
    v2_path = os.path.join(base, "verify_c117a_v2.py")

    v1_defs, v1_viol = audit_file(v1_path, {"fractions", "json", "sys"})
    v2_defs, v2_viol = audit_file(v2_path, {"json", "sys"})

    shared = sorted((v1_defs & v2_defs) - {"main"})

    ok = (len(v1_viol) == 0) and (len(v2_viol) == 0) and (len(shared) == 0)
    sys.stdout.write(
        f"AST AUDIT: V1 defs={len(v1_defs)} violations={len(v1_viol)} | "
        f"V2 defs={len(v2_defs)} violations={len(v2_viol)} | "
        f"shared_non_main={shared}\n"
    )
    for v in v1_viol:
        sys.stderr.write("  V1 VIOLATION: " + v + "\n")
    for v in v2_viol:
        sys.stderr.write("  V2 VIOLATION: " + v + "\n")
    if shared:
        sys.stderr.write("  SHARED DEFS: " + ", ".join(shared) + "\n")
    if not ok:
        sys.exit(1)
    sys.stdout.write("AST AUDIT PASS\n")


if __name__ == "__main__":
    main()
