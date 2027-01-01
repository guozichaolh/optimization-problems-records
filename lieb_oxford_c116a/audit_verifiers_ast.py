#!/usr/bin/env python3
"""Static AST, zero-float, algorithmic-orthogonality, and repository hygiene auditor."""

import ast
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent
LOCAL_PATH_PREFIXES = ("file:///", "/home/", "/Users/", ":\\Users\\")
BANNED_COMMON_IMPORTS = {"math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy"}
BANNED_V2_EXTRA = {"fractions", "bisect"}


def check_verifier_ast(path, banned_imports):
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    errors = []
    defs = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            errors.append(f"{path.name}:{node.lineno}: forbidden float literal {node.value!r}")
        elif isinstance(node, ast.Div):
            errors.append(f"{path.name}: forbidden ast.Div (/) operator")
        elif isinstance(node, ast.Assert):
            errors.append(f"{path.name}:{node.lineno}: forbidden assert statement")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                mod = alias.name.split(".")[0]
                if mod in banned_imports:
                    errors.append(f"{path.name}:{node.lineno}: banned import {mod}")
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                mod = node.module.split(".")[0]
                if mod in banned_imports:
                    errors.append(f"{path.name}:{node.lineno}: banned from-import {mod}")
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name != "main":
                defs.add(node.name)
    return errors, defs


def check_json_no_floats(path):
    raw = path.read_text(encoding="utf-8")
    def bad_float(tok):
        raise ValueError("JSON float literal: " + tok)
    def bad_const(tok):
        raise ValueError("JSON constant: " + tok)
    json.loads(raw, parse_float=bad_float, parse_constant=bad_const)


def check_hygiene(root):
    errors = []
    text_exts = {".py", ".md", ".txt", ".json", ".cff", ".gitignore"}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if ".git" in p.parts or "__pycache__" in p.parts:
            continue
        if p.suffix.lower() not in text_exts and p.name not in ("LICENSE", ".gitignore"):
            continue
        raw = p.read_bytes()
        if b"\r" in raw:
            errors.append(f"{p.name}: contains CR (\\r) byte")
        text = raw.decode("utf-8")
        if "\u2014" in text:
            errors.append(f"{p.name}: contains em dash (U+2014)")
        if "\u2013" in text:
            errors.append(f"{p.name}: contains en dash (U+2013)")
        if p.name != "audit_verifiers_ast.py":
            for pref in LOCAL_PATH_PREFIXES:
                if pref in text:
                    errors.append(f"{p.name}: contains local path prefix {pref!r}")
    return errors


def main():
    v1 = ROOT / "verify_c116a_v1.py"
    v2 = ROOT / "verify_c116a_v2.py"
    errs1, defs1 = check_verifier_ast(v1, BANNED_COMMON_IMPORTS)
    errs2, defs2 = check_verifier_ast(v2, BANNED_COMMON_IMPORTS | BANNED_V2_EXTRA)
    shared = sorted(defs1 & defs2)
    errors = errs1 + errs2
    if shared:
        errors.append("Shared non-main definitions between V1 and V2: " + ", ".join(shared))

    for jf in ("c116a_certificate.json", "c116a_posctrl_but2026.json"):
        jp = ROOT / jf
        if jp.exists():
            try:
                check_json_no_floats(jp)
            except Exception as exc:
                errors.append(f"{jf}: {exc}")

    errors.extend(check_hygiene(ROOT))
    if errors:
        for e in errors:
            sys.stderr.write("AUDIT FAIL: " + e + "\n")
        sys.exit(1)
    print(f"AUDIT PASS: V1({len(defs1)} defs) vs V2({len(defs2)} defs) shared=0; "
          f"0 floats, 0 ast.Div, 0 assert, 0 banned imports, 0 CR, 0 em/en dashes, 0 local path leaks.")


if __name__ == "__main__":
    main()
