#!/usr/bin/env python3
"""Export verified NTIL JSON certificates to official RLE format for thomasprellberg.github.io/ntil/
and perform full round-trip zero-float verification."""
import json
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import verify_ntil  # noqa: E402


def encode_rle(n: int, points: list[list[int]]) -> str:
    rows: list[list[int]] = [[] for _ in range(n)]
    for x, y in points:
        rows[y].append(x)
    row_strs = []
    for y in range(n):
        xs = sorted(rows[y])
        if not xs:
            row_strs.append("")
            continue
        parts = []
        cursor = 0
        i = 0
        while i < len(xs):
            gap = xs[i] - cursor
            if gap == 1:
                parts.append("b")
            elif gap > 1:
                parts.append(f"{gap}b")
            run = 1
            while i + run < len(xs) and xs[i + run] == xs[i] + run:
                run += 1
            parts.append("o" if run == 1 else f"{run}o")
            cursor = xs[i] + run
            i += run
        row_strs.append("".join(parts))

    body = "$".join(row_strs) + "!"
    wrapped = "\n".join(body[i : i + 70] for i in range(0, len(body), 70))
    return f"x = {n}, y = {n}\n{wrapped}\n"


def decode_rle(rle_text: str) -> tuple[int, list[list[int]]]:
    lines = [ln.strip() for ln in rle_text.splitlines() if ln.strip() and not ln.strip().startswith("#")]
    m = re.match(r"x\s*=\s*(\d+)\s*,\s*y\s*=\s*(\d+)", lines[0])
    if not m or m.group(1) != m.group(2):
        raise ValueError(f"Invalid RLE header: {lines[0]}")
    n = int(m.group(1))
    body = "".join(lines[1:])
    pts = []
    x = 0
    y = 0
    for count_str, ch in re.findall(r"(\d*)([bo$!])", body):
        cnt = int(count_str) if count_str else 1
        if ch == "b":
            x += cnt
        elif ch == "o":
            for _ in range(cnt):
                pts.append([x, y])
                x += 1
        elif ch == "$":
            y += cnt
            x = 0
        elif ch == "!":
            break
    pts.sort()
    return n, pts


def export_and_verify(json_path: pathlib.Path, out_rle_path: pathlib.Path) -> None:
    verify_ntil.audit_zero_float(pathlib.Path(verify_ntil.__file__))
    data = json.loads(json_path.read_text(encoding="utf-8-sig"))
    n = data["n"]
    pts = sorted(data["points"])
    res1 = verify_ntil.verify_configuration(n, pts)

    rle_text = encode_rle(n, pts)
    out_rle_path.parent.mkdir(parents=True, exist_ok=True)
    out_rle_path.write_text(rle_text, encoding="utf-8")

    n2, pts2 = decode_rle(out_rle_path.read_text(encoding="utf-8"))
    if n2 != n or pts2 != pts:
        raise AssertionError(f"RLE round-trip mismatch for {json_path.name}")
    res2 = verify_ntil.verify_configuration(n2, pts2)
    assert res1 == res2
    print(
        f"RLE ROUND-TRIP PASS: {out_rle_path.name} | n={n} count={res2['count']} "
        f"defect={res2['defect']} symmetry={res2['symmetry']}"
    )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python export_rle.py <in.json> <out.rle>", file=sys.stderr)
        raise SystemExit(2)
    export_and_verify(pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]))
