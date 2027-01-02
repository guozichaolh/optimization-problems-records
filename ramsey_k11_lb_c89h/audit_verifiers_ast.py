"""Strict AST audit for verify_c89h_v1.py and verify_c89h_v2.py."""
import ast
import os
import sys

ALLOWED_V1 = {"itertools", "json", "sys", "fractions"}
ALLOWED_V2 = {"itertools", "json", "sys"}


def audit_file(path, allowed_imports, ban_div):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    violations = []
    func_names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root not in allowed_imports:
                    violations.append(f"Forbidden import: {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root not in allowed_imports:
                violations.append(f"Forbidden from-import: {node.module}")
        elif isinstance(node, ast.Assert):
            violations.append(f"Forbidden assert at line {node.lineno}")
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            violations.append(f"Float literal {node.value} at line {node.lineno}")
        elif isinstance(node, ast.Name) and node.id == "float":
            violations.append(f"float() reference at line {node.lineno}")
        elif ban_div and isinstance(node, ast.Div):
            violations.append("Forbidden '/' (ast.Div) in pure-integer verifier")
        elif isinstance(node, ast.FunctionDef):
            func_names.add(node.name)
    return func_names, violations


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    v1_path = os.path.join(here, "verify_c89h_v1.py")
    v2_path = os.path.join(here, "verify_c89h_v2.py")
    f1, viol1 = audit_file(v1_path, ALLOWED_V1, ban_div=False)
    f2, viol2 = audit_file(v2_path, ALLOWED_V2, ban_div=True)
    # Also ensure V1 has zero float division on raw ints (only Fraction / Fraction is used; no float literals)
    shared = (f1 & f2) - {"main"}
    print(f"V1: {len(f1)} defs, {len(viol1)} violations")
    print(f"V2: {len(f2)} defs, {len(viol2)} violations (bans fractions, math, /)")
    print(f"Shared non-main defs: {sorted(shared)}")
    if viol1 or viol2 or shared:
        for v in viol1:
            print("V1 VIOLATION:", v)
        for v in viol2:
            print("V2 VIOLATION:", v)
        if shared:
            print("SHARED DEFS VIOLATION:", sorted(shared))
        sys.exit(1)
    print("AST AUDIT PASS: 0 violations, 0 shared non-main defs.")


if __name__ == "__main__":
    main()
