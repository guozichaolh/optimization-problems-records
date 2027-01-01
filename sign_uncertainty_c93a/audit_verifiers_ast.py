#!/usr/bin/env python3
"""Static AST & hygiene audit for verify_c93a_v1.py and verify_c93a_v2.py."""

import ast
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
V1 = os.path.join(ROOT, "verify_c93a_v1.py")
V2 = os.path.join(ROOT, "verify_c93a_v2.py")

BANNED_V1 = {"numpy", "scipy", "mpmath", "sympy", "flint", "gmpy2", "decimal", "float"}
BANNED_V2 = {"numpy", "scipy", "mpmath", "sympy", "flint", "gmpy2", "decimal", "fractions", "math", "ast", "re"}


def audit_file(path, banned_imports):
    raw = open(path, "rb").read()
    if b"\r" in raw:
        raise SystemExit("CR byte found in " + path)
    src = raw.decode("utf-8")
    tree = ast.parse(src, filename=path)
    defs = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            defs.add(node.name)
        elif isinstance(node, ast.Assert):
            raise SystemExit("ast.Assert forbidden in " + path)
        elif isinstance(node, ast.Div):
            raise SystemExit("ast.Div (/) forbidden in " + path)
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise SystemExit("Float literal forbidden in " + path)
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise SystemExit("float() call forbidden in " + path)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                if top in banned_imports:
                    raise SystemExit("Banned import " + top + " in " + path)
        elif isinstance(node, ast.ImportFrom):
            top = (node.module or "").split(".")[0]
            if top in banned_imports:
                raise SystemExit("Banned import " + top + " in " + path)
    return defs


def main():
    d1 = audit_file(V1, BANNED_V1)
    d2 = audit_file(V2, BANNED_V2)
    shared = (d1 & d2) - {"main"}
    if shared:
        raise SystemExit("Shared helper names between V1 and V2: " + str(sorted(shared)))
    for fn in sorted(os.listdir(ROOT)):
        fp = os.path.join(ROOT, fn)
        if not os.path.isfile(fp):
            continue
        raw = open(fp, "rb").read()
        if b"\r" in raw:
            raise SystemExit("CR byte found in " + fn)
        if fn.endswith(".md"):
            txt = raw.decode("utf-8")
            if "\u2014" in txt or "\u2013" in txt:
                raise SystemExit("Unicode em/en dash found in " + fn)
    print(
        f"AUDIT PASS: V1({len(d1)} defs) vs V2({len(d2)} defs) shared=0; "
        "0 floats, 0 ast.Div, 0 assert, 0 banned imports, 0 CR."
    )


if __name__ == "__main__":
    main()
