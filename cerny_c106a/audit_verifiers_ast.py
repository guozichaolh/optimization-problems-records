"""Static AST auditor for verify_c106a_v1.py and verify_c106a_v2.py."""
import ast
from pathlib import Path
import sys

V1_ALLOWED_IMPORTS = {"fractions", "json", "pathlib", "sys"}
V2_ALLOWED_IMPORTS = {"json", "math", "pathlib", "sys"}
BANNED_CALLS = {"float", "complex", "eval", "exec", "compile", "__import__"}


def audit_file(path, allowed_imports, ban_fractions):
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    violations = []
    top_defs = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root not in allowed_imports:
                    violations.append("Disallowed import: " + alias.name)
                if ban_fractions and root == "fractions":
                    violations.append("fractions banned in V2")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root not in allowed_imports:
                violations.append("Disallowed from-import: " + str(node.module))
            if ban_fractions and root == "fractions":
                violations.append("fractions banned in V2")
        elif isinstance(node, ast.Assert):
            violations.append("assert statement banned (line " + str(node.lineno) + ")")
        elif isinstance(node, ast.Div):
            violations.append("True division '/' banned (line " + str(getattr(node, "lineno", "?")) + ")")
        elif isinstance(node, ast.Constant):
            if isinstance(node.value, (float, complex)):
                violations.append("Float/complex literal banned (line " + str(node.lineno) + ")")
        elif isinstance(node, ast.Name):
            if node.id in BANNED_CALLS:
                violations.append("Banned symbol reference: " + node.id + " (line " + str(node.lineno) + ")")
        elif isinstance(node, ast.Attribute):
            if node.attr in {"sqrt", "log", "exp", "sin", "cos", "tan", "pow", "fabs", "floor", "ceil"}:
                violations.append("Banned float-math attribute: " + node.attr + " (line " + str(node.lineno) + ")")
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name != "main":
            top_defs.add(node.name)
    return violations, top_defs


def main():
    base = Path(__file__).resolve().parent
    v1_path = base / "verify_c106a_v1.py"
    v2_path = base / "verify_c106a_v2.py"
    v1_viol, v1_defs = audit_file(v1_path, V1_ALLOWED_IMPORTS, ban_fractions=False)
    v2_viol, v2_defs = audit_file(v2_path, V2_ALLOWED_IMPORTS, ban_fractions=True)
    shared = sorted(v1_defs & v2_defs)
    if v1_viol or v2_viol or shared:
        for v in v1_viol:
            print("V1 VIOLATION: " + v)
        for v in v2_viol:
            print("V2 VIOLATION: " + v)
        if shared:
            print("SHARED NON-MAIN DEFS: " + ", ".join(shared))
        sys.exit(1)
    print("AST AUDIT PASS: V1(0 violations, " + str(len(v1_defs)) + " defs), "
          + "V2(0 violations, " + str(len(v2_defs)) + " defs, fractions banned), "
          + "0 shared non-main defs.")


if __name__ == "__main__":
    main()
