#!/usr/bin/env python3
"""
Standalone zero-float exact integer verifier for C_111:
Maximum Number of Triangulations of a Planar Point Set
(asymptotic base lim_{N -> inf} max_{|P|=N} tr(P)^{1/N}).

Supports two exact certificate modes, both 100% integer (zero floats):
  1. "geometric_gadget":
     Verifies explicit integer planar coordinates P = [(x_0, y_0), ..., (x_n, y_n)]
     in strict general position (no 3 collinear, strictly increasing x), computes the
     exact bivariate triangulation polynomial P_G(x, y) = sum c_{i,j} x^i y^j from
     first-principles planar geometry, and proves the asymptotic double-chain lower
     bound beta(G) > B_num / B_den via exact integer exponentiation:
         max(Phi_{2,x}(P_G(x, 2)), Phi_{2,y}(P_G(2, y))) * B_den^n > B_num^n.
  2. "recursive_chain":
     Executes an explicit chain-algebra DAG built from base segment I and/or
     verified geometric pure-chain leaves under exact integer convex sum (join_v),
     concave sum (join_hat), reflection (flip), and binary Koch doubling (koch_step),
     optionally cross-checked by exact modular NTT (mod 998244353), and verifies
         max(Phi_2(U) * L(2), Phi_2(L) * U(2)) * B_den^n > B_num^n.

Self-audits via Python AST to guarantee zero float literals, zero float() calls,
and zero true-division (/) operators.
"""

import ast
import json
import math
import pathlib
import sys

NTT_MOD = 998244353
NTT_G = 3
PREC_F = 60
SCALE_F = 1 << PREC_F
HALF_F = 1 << (PREC_F - 1)
PI_LO_NUM = 314159265
PI_DEN = 100000000


def audit_zero_float(filepath: pathlib.Path) -> None:
    source = filepath.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(filepath))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"Float literal found in {filepath}: {node.value!r}")
        if isinstance(node, ast.Div):
            raise AssertionError(f"True-division (/) operator found in {filepath}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "float":
            raise AssertionError(f"float() call found in {filepath}")


def check_int(val, name: str) -> int:
    if not isinstance(val, int) or isinstance(val, bool):
        raise ValueError(f"{name} must be an exact int, got {val!r}")
    return val


def orient(a: tuple[int, int], b: tuple[int, int], c: tuple[int, int]) -> int:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def seg_proper_intersect(
    a: tuple[int, int], b: tuple[int, int], c: tuple[int, int], d: tuple[int, int]
) -> bool:
    o1 = orient(a, b, c)
    o2 = orient(a, b, d)
    o3 = orient(c, d, a)
    o4 = orient(c, d, b)
    return (o1 * o2 < 0) and (o3 * o4 < 0)


def exact_gadget_poly(pts: list[tuple[int, int]]) -> dict[tuple[int, int], int]:
    """
    Computes exact bivariate triangulation polynomial P_G(x, y) = sum c_{i,j} x^i y^j
    for a planar point set G = [p_0, ..., p_n] with strictly increasing x-coordinates
    and strict general position (no 3 collinear).
    """
    m = len(pts)
    if m < 2:
        raise ValueError("Point set must contain at least 2 points")
    n = m - 1
    for i in range(m - 1):
        if pts[i][0] >= pts[i + 1][0]:
            raise ValueError(f"x-coordinates must be strictly increasing at index {i}: {pts[i]} vs {pts[i + 1]}")
    for i in range(m):
        for j in range(i + 1, m):
            for k in range(j + 1, m):
                if orient(pts[i], pts[j], pts[k]) == 0:
                    raise ValueError(f"Collinear triple detected: indices ({i}, {j}, {k})")

    if m == 2:
        return {(1, 1): 1}

    valid_top = [[False] * m for _ in range(m)]
    valid_bot = [[False] * m for _ in range(m)]
    for a in range(m):
        for b in range(a + 1, m):
            ok_t = True
            ok_b = True
            for k in range(a + 1, b):
                o = orient(pts[a], pts[b], pts[k])
                if o > 0:
                    ok_t = False
                if o < 0:
                    ok_b = False
            valid_top[a][b] = ok_t
            valid_bot[a][b] = ok_b

    top_paths: list[tuple[int, ...]] = []
    bot_paths: list[tuple[int, ...]] = []

    def dfs_paths(u: int, path: list[int], valid: list[list[bool]], out: list[tuple[int, ...]]) -> None:
        if u == n:
            out.append(tuple(path))
            return
        for v in range(u + 1, m):
            if valid[u][v]:
                path.append(v)
                dfs_paths(v, path, valid, out)
                path.pop()

    dfs_paths(0, [0], valid_top, top_paths)
    dfs_paths(0, [0], valid_bot, bot_paths)

    empty_tri: set[tuple[int, int, int]] = set()
    for a in range(m):
        for b in range(m):
            if b == a:
                continue
            for c in range(m):
                if c == a or c == b:
                    continue
                if orient(pts[a], pts[b], pts[c]) <= 0:
                    continue
                ok = True
                for k in range(m):
                    if k == a or k == b or k == c:
                        continue
                    if (
                        orient(pts[a], pts[b], pts[k]) > 0
                        and orient(pts[b], pts[c], pts[k]) > 0
                        and orient(pts[c], pts[a], pts[k]) > 0
                    ):
                        ok = False
                        break
                if ok:
                    empty_tri.add((a, b, c))

    def point_in_poly_ccw(p_idx: int, poly: tuple[int, ...]) -> bool:
        px, py = pts[p_idx]
        wn = 0
        length = len(poly)
        for i in range(length):
            a = pts[poly[i]]
            b = pts[poly[(i + 1) % length]]
            if a[1] <= py:
                if b[1] > py and orient(a, b, (px, py)) > 0:
                    wn += 1
            else:
                if b[1] <= py and orient(a, b, (px, py)) < 0:
                    wn -= 1
        return wn != 0

    def seg_strictly_inside_poly(u_idx: int, v_idx: int, poly: tuple[int, ...]) -> bool:
        length = len(poly)
        pu = pts[u_idx]
        pv = pts[v_idx]
        for i in range(length):
            a_i = poly[i]
            b_i = poly[(i + 1) % length]
            if a_i == u_idx or a_i == v_idx or b_i == u_idx or b_i == v_idx:
                continue
            if seg_proper_intersect(pu, pv, pts[a_i], pts[b_i]):
                return False
        mx = pu[0] + pv[0]
        my = pu[1] + pv[1]
        wn = 0
        for i in range(length):
            ax = 2 * pts[poly[i]][0]
            ay = 2 * pts[poly[i]][1]
            bx = 2 * pts[poly[(i + 1) % length]][0]
            by = 2 * pts[poly[(i + 1) % length]][1]
            if ay <= my:
                if by > my and (bx - ax) * (my - ay) - (by - ay) * (mx - ax) > 0:
                    wn += 1
            else:
                if by <= my and (bx - ax) * (my - ay) - (by - ay) * (mx - ax) < 0:
                    wn -= 1
        return wn != 0

    memo_poly: dict[tuple[tuple[int, ...], int], int] = {}

    def count_tri(poly: tuple[int, ...], inside_mask: int) -> int:
        length = len(poly)
        if length == 3 and inside_mask == 0:
            return 1
        mi = min(range(length), key=lambda i: poly[i])
        poly = poly[mi:] + poly[:mi]
        key = (poly, inside_mask)
        if key in memo_poly:
            return memo_poly[key]
        u = poly[0]
        v = poly[1]
        total = 0
        for k in range(2, length):
            w = poly[k]
            if (u, v, w) not in empty_tri:
                continue
            if k < length - 1 and not seg_strictly_inside_poly(u, w, poly):
                continue
            if k > 2 and not seg_strictly_inside_poly(v, w, poly):
                continue
            p1 = poly[1 : k + 1] if k > 2 else None
            p2 = (w,) + poly[k + 1 :] + (u,) if k < length - 1 else None
            m1 = 0
            m2 = 0
            rem = inside_mask
            ok = True
            while rem:
                lsb = rem & -rem
                idx = lsb.bit_length() - 1
                rem ^= lsb
                if p1 is not None and point_in_poly_ccw(idx, p1):
                    m1 |= lsb
                elif p2 is not None and point_in_poly_ccw(idx, p2):
                    m2 |= lsb
                else:
                    ok = False
                    break
            if not ok:
                continue
            c1 = count_tri(p1, m1) if p1 is not None else 1
            if c1 == 0:
                continue
            c2 = count_tri(p2, m2) if p2 is not None else 1
            total += c1 * c2
        rem = inside_mask
        while rem:
            lsb = rem & -rem
            w = lsb.bit_length() - 1
            rem ^= lsb
            if (u, v, w) not in empty_tri:
                continue
            if not seg_strictly_inside_poly(u, w, poly) or not seg_strictly_inside_poly(v, w, poly):
                continue
            total += count_tri((u, w, v) + poly[2:], inside_mask ^ lsb)
        memo_poly[key] = total
        return total

    poly_counts: dict[tuple[int, int], int] = {}
    for pt_path in top_paths:
        i_len = len(pt_path) - 1
        top_pos = {v: idx for idx, v in enumerate(pt_path)}
        for pb_path in bot_paths:
            j_len = len(pb_path) - 1
            common = sorted(set(pt_path) & set(pb_path))
            bot_pos = {v: idx for idx, v in enumerate(pb_path)}
            prod = 1
            ok = True
            for ci in range(len(common) - 1):
                ca = common[ci]
                cb = common[ci + 1]
                t_sub = pt_path[top_pos[ca] : top_pos[cb] + 1]
                b_sub = pb_path[bot_pos[ca] : bot_pos[cb] + 1]
                if len(t_sub) == 2 and len(b_sub) == 2:
                    if cb > ca + 1:
                        ok = False
                        break
                    continue
                for ti in range(len(t_sub) - 1):
                    for bi in range(len(b_sub) - 1):
                        a1, a2 = t_sub[ti], t_sub[ti + 1]
                        b1, b2 = b_sub[bi], b_sub[bi + 1]
                        if a1 == b1 or a1 == b2 or a2 == b1 or a2 == b2:
                            continue
                        if seg_proper_intersect(pts[a1], pts[a2], pts[b1], pts[b2]):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
                ccw_poly = b_sub + tuple(reversed(t_sub[1:-1]))
                area2 = 0
                pl = len(ccw_poly)
                for k in range(pl):
                    p1 = pts[ccw_poly[k]]
                    p2 = pts[ccw_poly[(k + 1) % pl]]
                    area2 += p1[0] * p2[1] - p2[0] * p1[1]
                if area2 <= 0:
                    ok = False
                    break
                poly_set = set(ccw_poly)
                in_mask = 0
                for k in range(ca + 1, cb):
                    if k not in poly_set:
                        if not point_in_poly_ccw(k, ccw_poly):
                            ok = False
                            break
                        in_mask |= 1 << k
                if not ok:
                    break
                prod *= count_tri(ccw_poly, in_mask)
                if prod == 0:
                    ok = False
                    break
            if ok and prod > 0:
                poly_counts[(i_len, j_len)] = poly_counts.get((i_len, j_len), 0) + prod

    return poly_counts


def factorize_pure_chain_poly(poly: dict[tuple[int, int], int], n: int) -> tuple[list[int], list[int]]:
    """
    Checks exact rank-1 factorization P(x, y) == U(x) * L(y) over Z_{>=0}[x, y] with U[n] == 1, L[n] == 1
    (guaranteed for any pure chain since the full path p_0-...-p_n gives unique term x^n y^n).
    """
    if poly.get((n, n), 0) != 1:
        raise ValueError(f"Pure chain polynomial must have c[n,n] == 1, got {poly.get((n, n), 0)}")
    U = [poly.get((i, n), 0) for i in range(n + 1)]
    L = [poly.get((n, j), 0) for j in range(n + 1)]
    for i in range(n + 1):
        for j in range(n + 1):
            got = poly.get((i, j), 0)
            exp = U[i] * L[j]
            if got != exp:
                raise ValueError(f"Non-chain polynomial: P[{i},{j}]={got} != U[{i}]*L[{j}]={exp}")
    return U, L


def poly_mul_int(a: list[int], b: list[int]) -> list[int]:
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] += x * y
    return res


def poly_star_int(a: list[int], b: list[int]) -> list[int]:
    na = len(a) - 1
    nb = len(b) - 1
    out = poly_mul_int(a, b)
    s_next = [0] * (nb + 1)
    for r in range(na - 1, -1, -1):
        ar1 = a[r + 1]
        s_cur = [0] * (nb + 1)
        acc = 0
        for s in range(nb - 1, -1, -1):
            acc = ar1 * b[s + 1] + s_next[s] + acc
            s_cur[s] = acc
            out[r + s + 1] += acc
        s_next = s_cur
    return out


def eval2_int(a: list[int]) -> int:
    tot = 0
    for k, c in enumerate(a):
        if c:
            tot += c << k
    return tot


def phi2_int(a: list[int]) -> int:
    tot = 0
    for k, c in enumerate(a):
        if c:
            tot += (c * (k + 1)) << k
    return tot


def ntt_mod(a: list[int], invert: bool) -> None:
    n = len(a)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    while length <= n:
        wlen = pow(NTT_G, (NTT_MOD - 1) // length, NTT_MOD)
        if invert:
            wlen = pow(wlen, NTT_MOD - 2, NTT_MOD)
        half = length >> 1
        for i in range(0, n, length):
            w = 1
            for k in range(half):
                u = a[i + k]
                v = (a[i + k + half] * w) % NTT_MOD
                a[i + k] = (u + v) % NTT_MOD
                a[i + k + half] = (u - v) % NTT_MOD
                w = (w * wlen) % NTT_MOD
        length <<= 1
    if invert:
        inv_n = pow(n, NTT_MOD - 2, NTT_MOD)
        for i in range(n):
            a[i] = (a[i] * inv_n) % NTT_MOD


def mul_z_ntt(a: list[int], b: list[int]) -> list[int]:
    nc = len(a) + len(b) - 2
    m = 1
    while m <= nc:
        m <<= 1
    fa = [x % NTT_MOD for x in a] + [0] * (m - len(a))
    fb = [x % NTT_MOD for x in b] + [0] * (m - len(b))
    ntt_mod(fa, False)
    ntt_mod(fb, False)
    fc = [(fa[i] * fb[i]) % NTT_MOD for i in range(m)]
    ntt_mod(fc, True)
    return fc[: nc + 1]


def star_z_ntt(a: list[int], b: list[int]) -> list[int]:
    na = len(a) - 1
    nb = len(b) - 1
    nc = na + nb
    pa = [0] * (na + 2)
    for i, v in enumerate(a):
        vm = v % NTT_MOD
        pa[i] = (pa[i] + vm) % NTT_MOD
        pa[i + 1] = (pa[i + 1] + vm) % NTT_MOD
    pb = [0] * (nb + 2)
    for i, v in enumerate(b):
        vm = v % NTT_MOD
        pb[i] = (pb[i] + vm) % NTT_MOD
        pb[i + 1] = (pb[i + 1] + vm) % NTT_MOD
    m = 1
    while m < 2 * (nc + 3):
        m <<= 1
    fa = pa + [0] * (m - len(pa))
    fb = pb + [0] * (m - len(pb))
    ntt_mod(fa, False)
    ntt_mod(fb, False)
    w_base = pow(NTT_G, (NTT_MOD - 1) // m, NTT_MOD)
    w = 1
    dc = [0] * m
    half_m = m >> 1
    for j in range(1, m):
        w = (w * w_base) % NTT_MOD
        if j == half_m:
            continue
        inv_w = pow(w, NTT_MOD - 2, NTT_MOD)
        denom = (w - inv_w) % NTT_MOD
        da = (fa[j] - fa[m - j]) % NTT_MOD
        db = (fb[j] - fb[m - j]) % NTT_MOD
        dc[j] = ((da * db) % NTT_MOD * pow(denom, NTT_MOD - 2, NTT_MOD)) % NTT_MOD
    ntt_mod(dc, True)
    p = [0] * (nc + 2)
    for k in range(1, nc + 2):
        p[k] = dc[k]
    s0 = 0
    for k in range(1, nc + 2):
        if k & 1:
            s0 = (s0 + p[k]) % NTT_MOD
        else:
            s0 = (s0 - p[k]) % NTT_MOD
    p[0] = s0
    c = [0] * (nc + 1)
    c[0] = p[0]
    for k in range(1, nc + 1):
        c[k] = (p[k] - c[k - 1]) % NTT_MOD
    if c[nc] != p[nc + 1]:
        raise ValueError("Exact NTT polynomial division remainder mismatch")
    return c


def x_to_z_mod(a: list[int]) -> list[int]:
    n = len(a) - 1
    out = [0] * (n + 1)
    row = [1]
    for k, c in enumerate(a):
        cm = c % NTT_MOD
        if cm:
            for i, bval in enumerate(row):
                out[i] = (out[i] + cm * bval) % NTT_MOD
        if k < n:
            nxt = [0] * (len(row) + 1)
            for i, bval in enumerate(row):
                nxt[i] = (nxt[i] + bval) % NTT_MOD
                nxt[i + 1] = (nxt[i + 1] + bval) % NTT_MOD
            row = nxt
    return out


def integer_nth_root_scaled(val: int, n: int, scale: int = 1000000000000) -> str:
    """Computes exact decimal floor of val^(1/n) to 12 decimal places using pure integer binary search."""
    rhs = val * (scale ** n)
    lo = 0
    hi = 1
    while hi ** n <= rhs:
        hi <<= 1
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if mid ** n <= rhs:
            lo = mid
        else:
            hi = mid - 1
    int_part = lo // scale
    frac_part = lo % scale
    return f"{int_part}.{frac_part:012d}"


def conv_kronecker_int(a: list[int], b: list[int]) -> list[int]:
    na = len(a)
    nb = len(b)
    if na == 0 or nb == 0:
        return []
    max_a = max(a)
    max_b = max(b)
    if max_a == 0 or max_b == 0:
        return [0] * (na + nb - 1)
    max_prod = max_a * max_b * (na if na < nb else nb)
    nbytes = (max_prod.bit_length() + 9) // 8

    def pack(arr: list[int]) -> int:
        buf = bytearray(len(arr) * nbytes)
        for idx, val in enumerate(arr):
            if val:
                buf[idx * nbytes : (idx + 1) * nbytes] = val.to_bytes(nbytes, "little")
        return int.from_bytes(buf, "little")

    pc = pack(a) * pack(b)
    out_len = na + nb - 1
    raw = pc.to_bytes((out_len + 1) * nbytes, "little")
    return [int.from_bytes(raw[idx * nbytes : (idx + 1) * nbytes], "little") for idx in range(out_len)]


def xcorr_kronecker_int(a: list[int], b: list[int]) -> list[int]:
    nb = len(b)
    full = conv_kronecker_int(a, b[::-1])
    return full[nb - 1 : nb - 1 + len(a)]


def exp_neg_upper_scaled_int(num: int, den: int) -> int:
    if num <= 0:
        return SCALE_F
    if num >= 44 * den:
        return 1
    d = 16 * den
    d2 = d * d
    d3 = d2 * d
    d4 = d2 * d2
    n2 = num * num
    n3 = n2 * num
    n4 = n2 * n2
    t_num = 24 * d4 + 24 * d3 * num + 12 * d2 * n2 + 4 * d * n3 + n4
    t_den = 24 * d4
    r_shift = 80
    r = (t_num << r_shift) // t_den
    for _ in range(4):
        r = (r * r) >> r_shift
    val = ((1 << (PREC_F + r_shift)) + r - 1) // r
    return val if val < SCALE_F else SCALE_F


def rescale_floor_int(arr: list[int], target_bits: int) -> tuple[list[int], int]:
    m = max(arr) if arr else 0
    bl = m.bit_length()
    if bl <= target_bits:
        return arr, 0
    sh = bl - target_bits
    return [x >> sh for x in arr], sh


def trim_tail_int(arr: list[int], drop_bits: int) -> list[int]:
    if not arr:
        return arr
    thresh = max(arr) >> drop_bits
    end = len(arr)
    while end > 1 and arr[end - 1] <= thresh:
        end -= 1
    return arr[:end]


def coarsen_by_2_int(arr: list[int]) -> list[int]:
    out_len = (len(arr) + 1) // 2
    out = [0] * out_len
    n = len(arr)
    for i in range(out_len):
        v0 = arr[2 * i]
        v1 = arr[2 * i + 1] if 2 * i + 1 < n else 0
        out[i] = v0 if v0 < v1 else v1
    return out


def step_mul_renorm_int(a: list[int], h: int, target_bits: int) -> tuple[list[int], int]:
    b_len = len(a)
    cp = conv_kronecker_int(a, a)
    out = [0] * (2 * b_len)
    for k in range(2 * b_len):
        c_prev = cp[k - 1] if k - 1 >= 0 else 0
        c_cur = cp[k] if k < len(cp) else 0
        v1 = h * c_prev
        v2 = (h - 1) * c_cur + c_prev
        out[k] = v1 if v1 < v2 else v2
    return rescale_floor_int(out, target_bits)


def step_star_renorm_int(a: list[int], h: int, target_bits: int) -> tuple[list[int], int]:
    b_len = len(a)
    cp = conv_kronecker_int(a, a)
    suf_cp = [0] * (2 * b_len + 1)
    acc = 0
    for m in range(2 * b_len - 2, -1, -1):
        acc += cp[m]
        suf_cp[m] = acc

    pref_a = [0] * b_len
    acc = 0
    for j in range(b_len):
        acc += a[j]
        pref_a[j] = acc
    suf_a = [0] * (b_len + 1)
    acc = 0
    for j in range(b_len - 1, -1, -1):
        acc += a[j]
        suf_a[j] = acc

    t_unit = [0] * b_len
    if h == 1:
        cb_shift = 20
        cb_lo = [0] * b_len
        cb_up = [0] * b_len
        cb_lo[0] = HALF_F << cb_shift
        cb_up[0] = HALF_F << cb_shift
        for r in range(1, b_len):
            num = 2 * r - 1
            den = 2 * r
            cb_lo[r] = (cb_lo[r - 1] * num) // den
            cb_up[r] = (cb_up[r - 1] * num + den - 1) // den

        one_scaled = SCALE_F << cb_shift
        round_mask = (1 << cb_shift) - 1
        for r in range(b_len):
            tot_scaled = 0
            if r == 0:
                for j in range(b_len):
                    if j < PREC_F:
                        tot_scaled += a[j] << (PREC_F - 1 - j)
                    else:
                        tot_scaled += suf_a[j]
                        break
            else:
                tot_scaled += a[r] << (PREC_F - 1)
                d_cur = cb_up[r]
                f_cur = HALF_F << cb_shift
                for t in range(r):
                    f_cur += d_cur
                    j = r - 1 - t
                    if f_cur >= one_scaled:
                        tot_scaled += pref_a[j] << PREC_F
                        break
                    w = (f_cur + round_mask) >> cb_shift
                    tot_scaled += a[j] * w
                    num_r = 2 * (r - t)
                    den_r = 2 * r - t
                    d_cur = (d_cur * num_r + den_r - 1) // den_r

                e_cur = cb_lo[r]
                f_cur = HALF_F << cb_shift
                hoeff_start = 8 * math.isqrt(r) + 24
                for u in range(1, b_len - r):
                    j = r + u
                    e_cur = (e_cur * (2 * r + u)) // (2 * (r + u))
                    f_cur = f_cur - e_cur if f_cur > e_cur else 0
                    w = (f_cur + round_mask) >> cb_shift
                    if u >= hoeff_start:
                        delta = u + 1
                        d_val = 2 * r + u + 1
                        h_num = delta * delta
                        h_den = 2 * d_val
                        if h_num >= 44 * h_den:
                            tot_scaled += suf_a[j]
                            break
                        h_up = exp_neg_upper_scaled_int(h_num, h_den)
                        if h_up < w:
                            w = h_up
                    if w == 0:
                        w = 1
                    tot_scaled += a[j] * w
            t_unit[r] = (tot_scaled + SCALE_F - 1) >> PREC_F
    else:
        for r in range(b_len):
            r_star = (r + 1) * h - 1
            band_left = math.isqrt((4 * (r + 1)) // h) + 2
            j_start = r - band_left if r > band_left else 0
            tot_scaled = (pref_a[j_start - 1] << PREC_F) if j_start > 0 else 0
            for j in range(j_start, r + 1):
                num2 = 2 * (r - j + 1) * h - (h + 1)
                d_min = (r + j + 1) * h
                sq = math.isqrt(((8 * PI_LO_NUM * d_min) << 64) // PI_DEN)
                if sq > 0:
                    extra = ((num2 << (PREC_F + 32)) + sq - 1) // sq
                    w_scaled = HALF_F + extra
                    if w_scaled > SCALE_F:
                        w_scaled = SCALE_F
                else:
                    w_scaled = SCALE_F
                tot_scaled += a[j] * w_scaled

            if r + 1 < b_len:
                sq_r = math.isqrt(((PI_LO_NUM * r_star) << 64) // PI_DEN)
                denom_r = sq_r * h
                w_nb = (((r_star + 1) << (PREC_F + 31)) + denom_r - 1) // denom_r
                tot_scaled += a[r + 1] * (w_nb if w_nb < HALF_F else HALF_F)

            for j in range(r + 2, b_len):
                delta = (j - r - 1) * h + 2
                d_val = (j + r + 1) * h
                h_num = delta * delta
                h_den = 2 * d_val
                if h_num >= 44 * h_den:
                    tot_scaled += suf_a[j]
                    break
                h_up = exp_neg_upper_scaled_int(h_num, h_den)
                if h_up > HALF_F:
                    h_up = HALF_F
                tot_scaled += a[j] * h_up

            t_unit[r] = (tot_scaled + SCALE_F - 1) >> PREC_F

    d_corr = xcorr_kronecker_int(a, t_unit)
    out = [0] * (2 * b_len)
    h2 = h * h
    hh1 = (h * (h + 1)) // 2
    for k in range(2 * b_len):
        c_prev = cp[k - 1] if k - 1 >= 0 else 0
        c_cur = cp[k] if k < len(cp) else 0
        t1a = h * c_prev
        t1b = (h - 1) * c_cur + c_prev
        t1 = t1a if t1a < t1b else t1b
        t2_double = h2 * suf_cp[k + 1] + hh1 * c_cur
        if k < b_len:
            dk = d_corr[k] * h
            dk1 = d_corr[k + 1] * h if k + 1 < b_len else 0
            t3a = (h - 1) * dk + dk1
            t3b = h * dk1
            t3 = t3a if t3a > t3b else t3b
        else:
            t3 = 0
        val_double = (t1 << 1) + t2_double - (t3 << 1)
        out[k] = (val_double >> 1) if val_double > 0 else 0
    return rescale_floor_int(out, target_bits)


def verify_power_lower_bound_int(p_val: int, e_exp: int, b_num: int, b_den: int, s: int) -> bool:
    prec = 256
    r = ((b_num << prec) + b_den - 1) // b_den
    f_exp = -prec
    for _ in range(s):
        r_sq = r * r
        f_sq = 2 * f_exp
        bl = r_sq.bit_length()
        sh = bl - prec if bl > prec else 0
        if sh > 0:
            r = (r_sq + (1 << sh) - 1) >> sh
            f_exp = f_sq + sh
        else:
            r = r_sq
            f_exp = f_sq
    lhs_top = e_exp + p_val.bit_length()
    rhs_top = f_exp + r.bit_length()
    if lhs_top > rhs_top + 2:
        return True
    if lhs_top + 2 < rhs_top:
        return False
    if e_exp >= f_exp:
        return (p_val << (e_exp - f_exp)) > r
    return p_val > (r << (f_exp - e_exp))


def exact_floor_power_int(p_val: int, e_exp: int, s: int, scale: int = 1000000000000) -> str:
    lo = 8 * scale
    hi = 10 * scale
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if verify_power_lower_bound_int(p_val, e_exp, mid, scale, s):
            lo = mid
        else:
            hi = mid - 1
    int_part = lo // scale
    frac_part = lo % scale
    digits = len(str(scale)) - 1
    return f"{int_part}.{frac_part:0{digits}d}"


def verify_certificate(cert: dict) -> dict:
    mode = cert.get("mode")
    claim = cert.get("claim")
    if not isinstance(claim, dict):
        raise ValueError("Certificate missing claim dictionary")
    b_num = check_int(claim.get("B_num"), "claim.B_num")
    b_den = check_int(claim.get("B_den"), "claim.B_den")
    if b_num <= 0 or b_den <= 0:
        raise ValueError("claim.B_num and claim.B_den must be strictly positive integers")

    if mode == "geometric_gadget":
        raw_pts = cert.get("points")
        if not isinstance(raw_pts, list) or len(raw_pts) < 2:
            raise ValueError("geometric_gadget requires points list of length >= 2")
        pts: list[tuple[int, int]] = []
        for idx, p in enumerate(raw_pts):
            if not isinstance(p, list) or len(p) != 2:
                raise ValueError(f"points[{idx}] must be [x, y]")
            pts.append((check_int(p[0], f"points[{idx}][0]"), check_int(p[1], f"points[{idx}][1]")))
        n = len(pts) - 1
        poly = exact_gadget_poly(pts)
        if "expected_poly" in cert:
            exp_raw = cert["expected_poly"]
            if not isinstance(exp_raw, dict):
                raise ValueError("expected_poly must be a dict of 'i,j' -> int")
            exp_parsed: dict[tuple[int, int], int] = {}
            for k_str, val in exp_raw.items():
                parts = k_str.split(",")
                if len(parts) != 2:
                    raise ValueError(f"Invalid expected_poly key: {k_str}")
                exp_parsed[(int(parts[0]), int(parts[1]))] = check_int(val, f"expected_poly[{k_str}]")
            if exp_parsed != poly:
                raise ValueError(f"expected_poly mismatch: computed {poly}, expected {exp_parsed}")
        v1 = sum(c * (i + 1) * (1 << (i + j)) for (i, j), c in poly.items())
        v2 = sum(c * (j + 1) * (1 << (i + j)) for (i, j), c in poly.items())
        best_val = v1 if v1 >= v2 else v2
        lhs = best_val * (b_den ** n)
        rhs = b_num ** n
        if lhs <= rhs:
            raise ValueError(f"Lower bound claim failed: V * B_den^n <= B_num^n ({lhs} <= {rhs})")
        dec12 = integer_nth_root_scaled(best_val, n)
        return {
            "status": "PASS",
            "mode": mode,
            "n": n,
            "num_points": len(pts),
            "poly_terms": len(poly),
            "B_num": b_num,
            "B_den": b_den,
            "decimal_floor_12": dec12,
            "V_bit_length": best_val.bit_length(),
        }

    if mode == "recursive_chain":
        steps = cert.get("steps")
        if not isinstance(steps, list) or len(steps) == 0:
            raise ValueError("recursive_chain requires non-empty steps list")
        chains: list[tuple[list[int], list[int], int]] = []
        ntt_chains: list[tuple[list[int], list[int], int]] = []
        check_ntt = bool(cert.get("verify_ntt_crosscheck", False))

        for s_idx, st in enumerate(steps):
            if not isinstance(st, dict):
                raise ValueError(f"steps[{s_idx}] must be a dict")
            op = st.get("op")
            if op == "base_I":
                U, L, n_cur = [0, 1], [0, 1], 1
                chains.append((U, L, n_cur))
                if check_ntt:
                    ntt_chains.append(([1, 1], [1, 1], 1))
            elif op == "base_geom":
                raw_pts = st.get("points")
                if not isinstance(raw_pts, list) or len(raw_pts) < 2:
                    raise ValueError(f"steps[{s_idx}] base_geom requires points")
                pts = [
                    (check_int(p[0], f"steps[{s_idx}].pts[{i}][0]"), check_int(p[1], f"steps[{s_idx}].pts[{i}][1]"))
                    for i, p in enumerate(raw_pts)
                ]
                n_cur = len(pts) - 1
                poly = exact_gadget_poly(pts)
                U, L = factorize_pure_chain_poly(poly, n_cur)
                chains.append((U, L, n_cur))
                if check_ntt:
                    ntt_chains.append((x_to_z_mod(U), x_to_z_mod(L), n_cur))
            elif op in ("join_v", "join_hat"):
                li = check_int(st.get("left"), f"steps[{s_idx}].left")
                ri = check_int(st.get("right"), f"steps[{s_idx}].right")
                if not (0 <= li < s_idx and 0 <= ri < s_idx):
                    raise ValueError(f"steps[{s_idx}] invalid child indices ({li}, {ri})")
                U1, L1, n1 = chains[li]
                U2, L2, n2 = chains[ri]
                if op == "join_v":
                    U = poly_star_int(U1, U2)
                    L = poly_mul_int(L1, L2)
                else:
                    U = poly_mul_int(U1, U2)
                    L = poly_star_int(L1, L2)
                chains.append((U, L, n1 + n2))
                if check_ntt:
                    Uz1, Lz1, _ = ntt_chains[li]
                    Uz2, Lz2, _ = ntt_chains[ri]
                    if op == "join_v":
                        ntt_chains.append((star_z_ntt(Uz1, Uz2), mul_z_ntt(Lz1, Lz2), n1 + n2))
                    else:
                        ntt_chains.append((mul_z_ntt(Uz1, Uz2), star_z_ntt(Lz1, Lz2), n1 + n2))
            elif op == "flip":
                si = check_int(st.get("src"), f"steps[{s_idx}].src")
                if not (0 <= si < s_idx):
                    raise ValueError(f"steps[{s_idx}] invalid src index {si}")
                Us, Ls, ns = chains[si]
                chains.append((list(Ls), list(Us), ns))
                if check_ntt:
                    Uzs, Lzs, _ = ntt_chains[si]
                    ntt_chains.append((list(Lzs), list(Uzs), ns))
            elif op == "koch_step":
                si = check_int(st.get("src"), f"steps[{s_idx}].src")
                if not (0 <= si < s_idx):
                    raise ValueError(f"steps[{s_idx}] invalid src index {si}")
                Us, Ls, ns = chains[si]
                U = poly_star_int(Ls, Ls)
                L = poly_mul_int(Us, Us)
                chains.append((U, L, 2 * ns))
                if check_ntt:
                    Uzs, Lzs, _ = ntt_chains[si]
                    ntt_chains.append((star_z_ntt(Lzs, Lzs), mul_z_ntt(Uzs, Uzs), 2 * ns))
            else:
                raise ValueError(f"steps[{s_idx}] unknown op: {op!r}")

        U_fin, L_fin, n_fin = chains[-1]
        if "expected_n" in claim:
            exp_n = check_int(claim["expected_n"], "claim.expected_n")
            if exp_n != n_fin:
                raise ValueError(f"Final chain size mismatch: got {n_fin}, expected {exp_n}")

        u2 = eval2_int(U_fin)
        l2 = eval2_int(L_fin)
        pu = phi2_int(U_fin)
        pl = phi2_int(L_fin)

        if check_ntt:
            Uz_fin, Lz_fin, _ = ntt_chains[-1]
            u2_m = sum(Uz_fin) % NTT_MOD
            l2_m = sum(Lz_fin) % NTT_MOD
            pu_m = sum((2 * k + 1) * v for k, v in enumerate(Uz_fin)) % NTT_MOD
            pl_m = sum((2 * k + 1) * v for k, v in enumerate(Lz_fin)) % NTT_MOD
            if u2 % NTT_MOD != u2_m or l2 % NTT_MOD != l2_m or pu % NTT_MOD != pu_m or pl % NTT_MOD != pl_m:
                raise ValueError("Exact NTT cross-check mismatch against BigInt DP!")

        v1 = pu * l2
        v2 = pl * u2
        best_val = v1 if v1 >= v2 else v2
        lhs = best_val * (b_den ** n_fin)
        rhs = b_num ** n_fin
        if lhs <= rhs:
            raise ValueError(f"Lower bound claim failed: V * B_den^n <= B_num^n")
        dec12 = integer_nth_root_scaled(best_val, n_fin)
        return {
            "status": "PASS",
            "mode": mode,
            "n": n_fin,
            "num_steps": len(steps),
            "ntt_crosschecked": check_ntt,
            "B_num": b_num,
            "B_den": b_den,
            "decimal_floor_12": dec12,
            "V_bit_length": best_val.bit_length(),
        }

    if mode == "monotone_renorm":
        s_target = check_int(cert.get("s_target"), "s_target")
        b_max = check_int(cert.get("B_max"), "B_max")
        b_max_late = check_int(cert.get("B_max_late", b_max), "B_max_late")
        late_s = check_int(cert.get("late_s", s_target + 1), "late_s")
        drop_bits = check_int(cert.get("drop_bits", 48), "drop_bits")
        target_bits = check_int(cert.get("target_bits", 52), "target_bits")
        if s_target < 1 or b_max < 16 or b_max_late < 16 or drop_bits < 16 or target_bits < 32:
            raise ValueError("Invalid monotone_renorm parameters")

        au = [1 << 50]
        al = [1 << 50]
        eu = -49
        el = -49
        hu = 1
        hl = 1
        for s in range(1, s_target + 1):
            nu, shu = step_star_renorm_int(al, hl, target_bits)
            neu = 2 * el + shu
            nhu = hl

            nl, shl = step_mul_renorm_int(au, hu, target_bits)
            nel = 2 * eu + shl
            nhl = hu

            nu = trim_tail_int(nu, drop_bits)
            nl = trim_tail_int(nl, drop_bits)

            cur_b_max = b_max_late if s >= late_s else b_max
            while len(nu) > cur_b_max:
                nu = coarsen_by_2_int(nu)
                nhu *= 2
            while len(nl) > cur_b_max:
                nl = coarsen_by_2_int(nl)
                nhl *= 2

            au, eu, hu = nu, neu, nhu
            al, el, hl = nl, nel, nhl

        su = hu * sum(au)
        sl = hl * sum(al)
        pu = sum(au[i] * ((hu * (2 * i * hu + hu + 3)) // 2) for i in range(len(au)))
        pl = sum(al[i] * ((hl * (2 * i * hl + hl + 3)) // 2) for i in range(len(al)))
        v1 = pu * sl
        v2 = pl * su
        best_p = v1 if v1 >= v2 else v2
        best_e = eu + el
        if not verify_power_lower_bound_int(best_p, best_e, b_num, b_den, s_target):
            raise ValueError("Lower bound claim failed: monotone_renorm bound <= B_num/B_den")
        dec12 = exact_floor_power_int(best_p, best_e, s_target, scale=1000000000000)
        return {
            "status": "PASS",
            "mode": mode,
            "n": 1 << s_target,
            "s_target": s_target,
            "B_max": b_max,
            "B_num": b_num,
            "B_den": b_den,
            "decimal_floor_12": dec12,
            "V_bit_length": best_p.bit_length() + best_e,
        }

    raise ValueError(f"Unknown certificate mode: {mode!r}")


def main() -> int:
    audit_zero_float(pathlib.Path(__file__))
    if len(sys.argv) < 2:
        print("Usage: python verify_c111.py <certificate.json>", file=sys.stderr)
        return 2
    cert = json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8-sig"))
    res = verify_certificate(cert)
    print(
        f"VERIFIED C_111 > {res['B_num']}/{res['B_den']} "
        f"(exact floor: {res['decimal_floor_12']}..., mode={res['mode']}, n={res['n']}, "
        f"V_bits={res['V_bit_length']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
