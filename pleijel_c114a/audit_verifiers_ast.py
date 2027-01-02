"""
Static AST audit for verify_c114a_v1.py and verify_c114a_v2.py.
Checks:
- Zero float literals, zero ast.Div (/), zero assert statements, zero float()/eval()/exec() calls
- Zero forbidden imports (V1: only json/sys/time/fractions; V2: only json/sys/time — fractions BANNED!)
- Zero shared non-main top-level function definitions between V1 and V2
"""

import ast
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
V1_FILE = os.path.join(HERE, "verify_c114a_v1.py")
V2_FILE = os.path.join(HERE, "verify_c114a_v2.py")


def audit_one(path, allowed_imports):
    with open(path, "r", encoding="utf-8") as fh:
        src = fh.read()
    tree = ast.parse(src, filename=path)
    viols = []
    defs = set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            defs.add(node.name)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            viols.append("assert at line " + str(node.lineno))
        elif isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Div):
            viols.append("ast.Div operator at line " + str(node.lineno))
        elif isinstance(node, (ast.BinOp, ast.AugAssign)) and isinstance(node.op, ast.Pow):
            viols.append("ast.Pow operator at line " + str(node.lineno))
        elif isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            viols.append("float/complex literal at line " + str(node.lineno))
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name not in allowed_imports:
                    viols.append("forbidden import " + alias.name + " at line " + str(node.lineno))
        elif isinstance(node, ast.ImportFrom):
            if node.module not in allowed_imports:
                viols.append("forbidden from-import " + str(node.module) + " at line " + str(node.lineno))
        elif isinstance(node, ast.Call):
            fn = node.func
            if isinstance(fn, ast.Name) and fn.id in ("float", "eval", "exec", "compile"):
                viols.append("forbidden call " + fn.id + "() at line " + str(node.lineno))
            elif isinstance(fn, ast.Attribute) and fn.attr == "float":
                viols.append("forbidden .float() at line " + str(node.lineno))
    return viols, defs


def main():
    v1_viols, v1_defs = audit_one(V1_FILE, {"json", "sys", "time", "fractions"})
    v2_viols, v2_defs = audit_one(V2_FILE, {"json", "sys", "time"})
    shared = sorted((v1_defs & v2_defs) - {"main"})
    print("V1 (verify_c114a_v1.py): " + str(len(v1_viols)) + " violations, " + str(len(v1_defs)) + " top-level defs")
    print("V2 (verify_c114a_v2.py, fractions banned): " + str(len(v2_viols)) + " violations, " + str(len(v2_defs)) + " top-level defs")
    print("Shared non-main defs: " + str(len(shared)) + " " + str(shared))
    if v1_viols or v2_viols or shared:
        for v in v1_viols:
            print("  V1 VIOL:", v)
        for v in v2_viols:
            print("  V2 VIOL:", v)
        sys.exit(1)
    print("AST AUDIT PASS: 0 violations, 0 shared non-main defs.")


if __name__ == "__main__":
    main()
