#!/usr/bin/env python3
"""
Standalone Zero-Float Pure-Python 3 Stdlib Verifier for C_115 = p_c(K)
(Kagome Lattice Bond Percolation Critical Probability).

Supports both:
  - "3hex": 13-cell 3-hexagon D_3-symmetric patch (9 boundary ports, 8,767 D_3 orbits)
  - "6hex_tri": 22-cell 6-hexagon triangular D_3-symmetric patch (12 boundary ports, 648,906 D_3 orbits)

Supports arbitrary polynomial time-dependent marked-partition cancellation weights
c_e(X, Y) = sum_{k=0}^{d_c} c_{e,k} X^{d_c - k} Y^k (X = 1 - t, Y = t, d_c >= 0)
and cell-type-aware linear exterior-port deletion (q_A(t), q_B).

Self-audits via Python AST to guarantee ZERO float literals, ZERO float() calls,
and ZERO true-division (/) operators anywhere in this file.
"""

import ast
import json
import pathlib
import sys


# =============================================================================
# 0. AST ZERO-FLOAT SELF-AUDIT & INTEGER CHECKS
# =============================================================================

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


# =============================================================================
# 1. HONEYCOMB LATTICE GEOMETRY & PATCH DEFINITIONS
# =============================================================================

def cell_sign(z: tuple[int, int]) -> int:
    r1 = z[0] % 3
    r2 = z[1] % 3
    if r1 == 1 and r2 == 1:
        return 1
    if r1 == 2 and r2 == 2:
        return -1
    raise ValueError(f"Invalid honeycomb cell coordinate: {z}")


def neighbors(z: tuple[int, int]) -> list[tuple[int, int]]:
    s = cell_sign(z)
    return [
        (z[0] + s, z[1] + s),
        (z[0] - 2 * s, z[1] + s),
        (z[0] + s, z[1] - 2 * s),
    ]


def hex_cells(center: tuple[int, int]) -> list[tuple[int, int]]:
    cx, cy = center
    if cx % 3 != 0 or cy % 3 != 0:
        raise ValueError(f"Hexagon center must be in 3Z^2, got {center}")
    offsets = [(1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1)]
    return [(cx + dx, cy + dy) for dx, dy in offsets]


def patch_cells(patch_name: str) -> tuple[list[tuple[int, int]], tuple[int, int]]:
    g = (4, 1)
    if patch_name == "3hex":
        centers = [(3, 0), (6, 0), (3, 3)]
    elif patch_name == "6hex_tri":
        centers = [(3, 0), (6, 0), (3, 3), (6, -3), (6, 3), (0, 3)]
    else:
        raise ValueError(f"Unknown patch_name: {patch_name!r}")
    s = set()
    for c in centers:
        s.update(hex_cells(c))
    return sorted(s), g


def boundary_walk(cells: set[tuple[int, int]]) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    if not cells:
        raise ValueError("Empty patch")
    # Connectivity check
    start_cell = min(cells)
    vis = {start_cell}
    stack = [start_cell]
    while stack:
        u = stack.pop()
        for nb in neighbors(u):
            if nb in cells and nb not in vis:
                vis.add(nb)
                stack.append(nb)
    if len(vis) != len(cells):
        raise ValueError(f"Disconnected patch: {len(vis)} != {len(cells)}")

    start_x = None
    start_y = None
    for x in sorted(cells):
        for y in neighbors(x):
            if y not in cells:
                start_x, start_y = x, y
                break
        if start_x is not None:
            break
    if start_x is None:
        raise ValueError("Patch has no boundary ports")

    ports = []
    x, y = start_x, start_y
    while True:
        if y not in cells:
            port = (x, y)
            if ports and port == ports[0]:
                break
            ports.append(port)
        else:
            x, y = y, x
        nbrs = neighbors(x)
        idx = nbrs.index(y)
        y = nbrs[(idx + 2) % 3]

    all_cuts = [(u, v) for u in cells for v in neighbors(u) if v not in cells]
    if len(ports) != len(all_cuts) or set(ports) != set(all_cuts):
        raise ValueError(f"Patch is not simply connected: walk {len(ports)} != cuts {len(all_cuts)}")
    return ports


def all_linear_isometries():
    ops = []
    for pwr in range(3):
        for sw in range(2):
            def make_fn(p=pwr, s=sw):
                def fn(z: tuple[int, int]) -> tuple[int, int]:
                    i, j = z
                    if s:
                        i, j = j, i
                    for _ in range(p):
                        i, j = -i - j, i
                    return (i, j)
                return fn
            ops.append((pwr, sw, make_fn()))
    return ops


def find_colour_preserving_isometries(
    t1: set[tuple[int, int]], t2: set[tuple[int, int]]
) -> list[tuple[tuple[int, ...], tuple[int, int, int, int]]]:
    if len(t1) != len(t2):
        return []
    ports1 = boundary_walk(t1)
    ports2 = boundary_walk(t2)
    if len(ports1) != len(ports2):
        return []
    p1_idx = {p: i for i, p in enumerate(ports1)}
    m2 = min(t2)
    results = []
    seen_perms = set()
    for pwr, sw, fn in all_linear_isometries():
        for z in sorted(t1):
            fz = fn(z)
            dx = m2[0] - fz[0]
            dy = m2[1] - fz[1]
            if dx % 3 != 0 or dy % 3 != 0:
                continue
            mapped = {(fn(u)[0] + dx, fn(u)[1] + dy) for u in t1}
            if mapped == t2:
                for u in t1:
                    fu = (fn(u)[0] + dx, fn(u)[1] + dy)
                    if cell_sign(fu) != cell_sign(u):
                        raise ValueError("Isometry failed colour preservation")
                inv_port = {}
                for (x1, y1), i1 in p1_idx.items():
                    fx1 = (fn(x1)[0] + dx, fn(x1)[1] + dy)
                    fy1 = (fn(y1)[0] + dx, fn(y1)[1] + dy)
                    inv_port[(fx1, fy1)] = i1
                perm = tuple(inv_port[p2] for p2 in ports2)
                if perm not in seen_perms:
                    seen_perms.add(perm)
                    results.append((perm, (pwr, sw, dx, dy)))
    return results


# =============================================================================
# 2. PACKED-INTEGER NONCROSSING MARKED WORDS
# =============================================================================

EXPECTED_WORD_COUNTS = {
    3: 6, 4: 30, 5: 140, 6: 630, 7: 2772,
    8: 12012, 9: 51480, 10: 218790, 11: 923780, 12: 3879876,
}

_UNMARKED_MEMO: dict[int, list[tuple[int, ...]]] = {0: [()]}
_WORDS_CACHE: dict[int, tuple[list[int], dict[int, int]]] = {}


def gen_nc_unmarked(m: int) -> list[tuple[int, ...]]:
    if m in _UNMARKED_MEMO:
        return _UNMARKED_MEMO[m]
    out: list[tuple[int, ...]] = []
    lim = 1 << (m - 1)
    for mask in range(lim):
        pos = [0]
        for j in range(m - 1):
            if (mask >> j) & 1:
                pos.append(j + 1)
        gaps = []
        for i in range(len(pos)):
            nxt = pos[i + 1] if i + 1 < len(pos) else m
            gaps.append(nxt - pos[i] - 1)
        gparts = [gen_nc_unmarked(g) for g in gaps]
        cur: list[int] = []

        def combine(idx: int, next_lbl: int) -> None:
            if idx == len(gaps):
                out.append(tuple(cur))
                return
            cur.append(0)
            g = gaps[idx]
            if g == 0:
                combine(idx + 1, next_lbl)
            else:
                for gp in gparts[idx]:
                    mx = 0
                    for x in gp:
                        cur.append(x + next_lbl)
                        if x > mx:
                            mx = x
                    combine(idx + 1, next_lbl + mx + 1)
                    del cur[-g:]
            cur.pop()

        combine(0, 1)
    _UNMARKED_MEMO[m] = out
    return out


def norm_packed(raw: list[int] | tuple[int, ...], n: int, m0: int, m1: int) -> int:
    if m0 == m1:
        return -1
    first_m = -1
    has0 = False
    has1 = False
    for i in range(n):
        r = raw[i]
        if r == m0:
            has0 = True
            if first_m == -1:
                first_m = m0
        elif r == m1:
            has1 = True
            if first_m == -1:
                first_m = m1
    if not (has0 and has1):
        return -1
    second_m = m1 if first_m == m0 else m0
    mapping = {first_m: 0, second_m: 1}
    nxt = 2
    out = 0
    for i in range(n):
        r = raw[i]
        v = mapping.get(r)
        if v is None:
            v = nxt
            mapping[r] = v
            nxt += 1
        out |= v << (4 * i)
    return out


def permute_word_packed(w: int, perm: tuple[int, ...]) -> int:
    n = len(perm)
    raw = [(w >> (4 * p)) & 15 for p in perm]
    return norm_packed(raw, n, 0, 1)


def get_words(n: int) -> tuple[list[int], dict[int, int]]:
    if n in _WORDS_CACHE:
        return _WORDS_CACHE[n]
    unm = gen_nc_unmarked(n)
    ws = []
    for p in unm:
        nb = max(p) + 1
        if nb < 2:
            continue
        for b0 in range(nb):
            for b1 in range(b0 + 1, nb):
                ws.append(norm_packed(p, n, b0, b1))
    ws.sort()
    if len(ws) != EXPECTED_WORD_COUNTS[n]:
        raise ValueError(f"Words({n}) count mismatch: {len(ws)} != {EXPECTED_WORD_COUNTS[n]}")
    w2i = {w: i for i, w in enumerate(ws)}
    if len(w2i) != len(ws):
        raise ValueError(f"Duplicate packed words at n={n}")
    _WORDS_CACHE[n] = (ws, w2i)
    return ws, w2i


# =============================================================================
# 3. EXACT HOMOGENEOUS (X, Y) POLYNOMIAL & TRANSFER OPERATORS
# =============================================================================

MERGES_1CELL = (
    (),
    ((0, 1),),
    ((1, 2),),
    ((2, 0),),
    ((0, 1), (1, 2)),
)


def uf_find(par: list[int], a: int) -> int:
    while par[a] != a:
        par[a] = par[par[a]]
        a = par[a]
    return a


def uf_union(par: list[int], a: int, b: int) -> None:
    ra = uf_find(par, a)
    rb = uf_find(par, b)
    if ra != rb:
        if rb < ra:
            ra, rb = rb, ra
        par[rb] = ra


def poly_elevate(p: list[int], steps: int) -> list[int]:
    """Multiplies homogeneous (X, Y) polynomial p by (X + Y)^steps."""
    if steps < 0:
        raise ValueError(f"Negative elevation steps ({steps}); subpatch must contain at least one A-cell")
    cur = list(p)
    for _ in range(steps):
        nxt = [0] * (len(cur) + 1)
        for i, v in enumerate(cur):
            nxt[i] += v
            nxt[i + 1] += v
        cur = nxt
    return cur


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def lift_one_cell(
    vec: list[list[int]],
    cur_cells: set[tuple[int, int]],
    add_cell: tuple[int, int],
    law0_A: list[int],
    law1_A: list[int],
    law1_B: list[int],
) -> tuple[list[list[int]], set[tuple[int, int]]]:
    """
    Lifts a function `vec` defined on Words(|partial cur_cells|) to Words(|partial (cur_cells U {add_cell})|)
    by integrating out the newly added cell `add_cell`.
    Every entry of `vec` is a homogeneous (X, Y) polynomial of the same degree d.
    If add_cell is an A-cell, output degree is d + 1; if B-cell, output degree is d.
    """
    nxt_cells = set(cur_cells)
    nxt_cells.add(add_cell)
    ports_big = boundary_walk(nxt_cells)
    ports_small = boundary_walk(cur_cells)
    n_big = len(ports_big)
    n_small = len(ports_small)
    pbig_idx = {p: i for i, p in enumerate(ports_big)}
    ws_big, _ = get_words(n_big)
    _, w2i_small = get_words(n_small)

    is_a = cell_sign(add_cell) == 1
    nbrs = neighbors(add_cell)
    leg_src = [pbig_idx.get((add_cell, nbrs[k]), -(k + 1)) for k in range(3)]
    out_spec = []
    for p in ports_small:
        if p[1] == add_cell:
            out_spec.append((1, nbrs.index(p[0])))
        else:
            out_spec.append((0, pbig_idx[p]))

    deg_in = len(vec[0]) - 1
    deg_out = deg_in + (1 if is_a else 0)
    out_vec = [[0] * (deg_out + 1) for _ in range(len(ws_big))]

    for wi, w in enumerate(ws_big):
        warr = [(w >> (4 * i)) & 15 for i in range(n_big)]
        leg_lbl = [warr[s] if s >= 0 else (12 + k) for k, s in enumerate(leg_src)]
        acc = out_vec[wi]
        for j in range(5):
            par = list(range(16))
            for a, b in MERGES_1CELL[j]:
                uf_union(par, leg_lbl[a], leg_lbl[b])
            m0 = uf_find(par, 0)
            m1 = uf_find(par, 1)
            if m0 == m1:
                continue
            raw = [
                uf_find(par, leg_lbl[val]) if kind == 1 else uf_find(par, warr[val])
                for kind, val in out_spec
            ]
            pw = norm_packed(raw, n_small, m0, m1)
            if pw < 0:
                continue
            src_poly = vec[w2i_small[pw]]
            if is_a:
                w0 = law0_A[j]
                w1 = law1_A[j]
                for d_i, val in enumerate(src_poly):
                    if val:
                        acc[d_i] += val * w0
                        acc[d_i + 1] += val * w1
            else:
                wb = law1_B[j]
                for d_i, val in enumerate(src_poly):
                    if val:
                        acc[d_i] += val * wb
    return out_vec, nxt_cells


def apply_exterior_port_deletion(
    vec: list[list[int]],
    n_ports: int,
    port_idx: int,
    keep_poly: list[int],
    drop_poly: list[int],
) -> list[list[int]]:
    """
    Applies independent exterior-port deletion at port `port_idx` of a word of length `n_ports`.
    keep_poly and drop_poly are homogeneous (X, Y) polynomials of the same degree (0 for B-port, 1 for A-port).
    When dropped, port `port_idx` is detached into a fresh singleton component.
    """
    ws, w2i = get_words(n_ports)
    deg_in = len(vec[0]) - 1
    deg_k = len(keep_poly) - 1
    deg_out = deg_in + deg_k
    out_vec = [[0] * (deg_out + 1) for _ in range(len(ws))]

    for wi, w in enumerate(ws):
        acc = out_vec[wi]
        # Keep branch: word unchanged
        src_keep = vec[wi]
        for i, v in enumerate(src_keep):
            if v:
                for j, kv in enumerate(keep_poly):
                    acc[i + j] += v * kv
        # Drop branch: detach port_idx into fresh label 15
        warr = [(w >> (4 * i)) & 15 for i in range(n_ports)]
        warr[port_idx] = 15
        pw = norm_packed(warr, n_ports, 0, 1)
        if pw >= 0:
            src_drop = vec[w2i[pw]]
            for i, v in enumerate(src_drop):
                if v:
                    for j, dv in enumerate(drop_poly):
                        acc[i + j] += v * dv
    return out_vec


def lift_two_cells(
    vec: list[list[int]],
    cur_cells: set[tuple[int, int]],
    z0: tuple[int, int],
    z1: tuple[int, int],
    law0_A: list[int],
    law1_A: list[int],
    law1_B: list[int],
) -> tuple[list[list[int]], set[tuple[int, int]]]:
    """
    Fused 2-cell lift for an adjacent (A, B) pair (z0, z1), avoiding higher-port intermediate states.
    Output degree = input degree + 1 (since one cell is A and one cell is B).
    """
    nb0 = neighbors(z0)
    nb1 = neighbors(z1)
    if z1 not in nb0 or z0 not in nb1:
        raise ValueError("lift_two_cells requires adjacent cells")
    is_a0 = cell_sign(z0) == 1
    is_a1 = cell_sign(z1) == 1
    if is_a0 == is_a1:
        raise ValueError("Adjacent honeycomb cells must have opposite A/B signs")
    sh0 = nb0.index(z1)
    sh1 = nb1.index(z0)

    ext_ports = []
    leg6_node = [0] * 6
    for k in range(3):
        if k == sh0:
            leg6_node[k] = 4
        else:
            leg6_node[k] = len(ext_ports)
            ext_ports.append((z0, nb0[k]))
    for k in range(3):
        if k == sh1:
            leg6_node[3 + k] = 4
        else:
            leg6_node[3 + k] = len(ext_ports)
            ext_ports.append((z1, nb1[k]))

    part_weights: dict[tuple[int, ...], list[int]] = {}
    for j0 in range(5):
        for j1 in range(5):
            par = [0, 1, 2, 3, 4]
            for a, b in MERGES_1CELL[j0]:
                uf_union(par, leg6_node[a], leg6_node[b])
            for a, b in MERGES_1CELL[j1]:
                uf_union(par, leg6_node[3 + a], leg6_node[3 + b])
            mp: dict[int, int] = {}
            nxt = 0
            canon = []
            for e in range(4):
                r = uf_find(par, e)
                if r not in mp:
                    mp[r] = nxt
                    nxt += 1
                canon.append(mp[r])
            ckey = tuple(canon)
            if is_a0:
                pw0 = law0_A[j0] * law1_B[j1]
                pw1 = law1_A[j0] * law1_B[j1]
            else:
                pw0 = law1_B[j0] * law0_A[j1]
                pw1 = law1_B[j0] * law1_A[j1]
            if ckey not in part_weights:
                part_weights[ckey] = [0, 0]
            part_weights[ckey][0] += pw0
            part_weights[ckey][1] += pw1

    unique_parts = sorted(part_weights.keys())
    w0_list = [part_weights[p][0] for p in unique_parts]
    w1_list = [part_weights[p][1] for p in unique_parts]
    part_merges = []
    for p in unique_parts:
        mgs = []
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] == p[j]:
                    mgs.append((i, j))
                    break
        part_merges.append(tuple(mgs))

    nxt_cells = set(cur_cells)
    nxt_cells.add(z0)
    nxt_cells.add(z1)
    ports_big = boundary_walk(nxt_cells)
    ports_small = boundary_walk(cur_cells)
    n_big = len(ports_big)
    n_small = len(ports_small)
    pbig_idx = {p: i for i, p in enumerate(ports_big)}
    ws_big, _ = get_words(n_big)
    _, w2i_small = get_words(n_small)

    ext_src = [pbig_idx.get(ep, -(e + 1)) for e, ep in enumerate(ext_ports)]
    out_spec = []
    for p in ports_small:
        if p[1] == z0 or p[1] == z1:
            out_spec.append((1, ext_ports.index((p[1], p[0]))))
        else:
            out_spec.append((0, pbig_idx[p]))

    deg_in = len(vec[0]) - 1
    deg_out = deg_in + 1
    out_vec = [[0] * (deg_out + 1) for _ in range(len(ws_big))]

    for wi, w in enumerate(ws_big):
        warr = [(w >> (4 * i)) & 15 for i in range(n_big)]
        elbl = [warr[s] if s >= 0 else (12 + e) for e, s in enumerate(ext_src)]
        acc = out_vec[wi]
        for pid, mgs in enumerate(part_merges):
            par = list(range(16))
            for a, b in mgs:
                uf_union(par, elbl[a], elbl[b])
            m0 = uf_find(par, 0)
            m1 = uf_find(par, 1)
            if m0 == m1:
                continue
            raw = [
                uf_find(par, elbl[val]) if kind == 1 else uf_find(par, warr[val])
                for kind, val in out_spec
            ]
            pw = norm_packed(raw, n_small, m0, m1)
            if pw < 0:
                continue
            src_poly = vec[w2i_small[pw]]
            w0 = w0_list[pid]
            w1 = w1_list[pid]
            for d_i, val in enumerate(src_poly):
                if val:
                    acc[d_i] += val * w0
                    acc[d_i + 1] += val * w1
    return out_vec, nxt_cells


def find_step_plan(
    start_cells: set[tuple[int, int]], target_cells: set[tuple[int, int]]
) -> list[tuple[tuple[int, int], ...]]:
    """Finds a simply-connected 1-cell / adjacent-2-cell addition plan from start_cells to target_cells
    by peeling from target_cells down to start_cells, keeping intermediate boundary ports minimal."""
    cur = set(target_cells)
    peel_steps: list[tuple[tuple[int, int], ...]] = []
    while cur != start_cells:
        rem = sorted(cur - start_cells)
        best_step = None
        best_score = (10**9, 10**9)
        # Try 1-cell peels
        for z in rem:
            cand = cur - {z}
            try:
                pts = boundary_walk(cand)
            except ValueError:
                continue
            sc = (len(pts), 1)
            if sc < best_score:
                best_score = sc
                best_step = (z,)
        # Try adjacent 2-cell peels if 1-cell increases or doesn't decrease ports
        if best_score[0] >= len(boundary_walk(cur)):
            rem_set = set(rem)
            for z0 in rem:
                for z1 in neighbors(z0):
                    if z1 in rem_set and z0 < z1:
                        cand = cur - {z0, z1}
                        try:
                            pts = boundary_walk(cand)
                        except ValueError:
                            continue
                        sc = (len(pts), 2)
                        if sc < best_score:
                            best_score = sc
                            best_step = (z0, z1)
        if best_step is None:
            raise ValueError("Could not find simply-connected 1/2-cell peeling sequence")
        peel_steps.append(best_step)
        for z in best_step:
            cur.remove(z)
    peel_steps.reverse()
    return peel_steps


# =============================================================================
# 4. CERTIFICATE VERIFICATION
# =============================================================================

def verify_certificate(cert: dict) -> dict:
    patch_name = cert.get("patch")
    if patch_name not in ("3hex", "6hex_tri"):
        raise ValueError(f"Unsupported patch: {patch_name!r}")

    sigma = check_int(cert.get("sigma"), "sigma")
    if sigma not in (1, -1):
        raise ValueError(f"sigma must be +1 (lower bound) or -1 (upper bound), got {sigma}")

    Q = check_int(cert.get("Q"), "Q")
    P = check_int(cert.get("P"), "P")
    R = check_int(cert.get("R"), "R")
    M = check_int(cert.get("M"), "M")
    Q_del = check_int(cert.get("Q_del"), "Q_del")
    Q_B = check_int(cert.get("Q_B"), "Q_B")
    Q_A0 = check_int(cert.get("Q_A0"), "Q_A0")
    Q_A1 = check_int(cert.get("Q_A1"), "Q_A1")
    weight_deg = check_int(cert.get("weight_deg", 1), "weight_deg")

    if Q <= 0 or M <= 0 or Q_del <= 0 or weight_deg < 0 or weight_deg > 4:
        raise ValueError("Invalid positive integer scale or weight_deg")
    if not (0 < P < Q and 0 < R < Q):
        raise ValueError("P and R must lie strictly in (0, Q)")
    if not (0 < Q_B <= Q_del and 0 < Q_A0 <= Q_del and 0 < Q_A1 <= Q_del):
        raise ValueError("Exterior keep probabilities must lie in (0, Q_del]")

    # 1. Exact cell laws scaled by D = Q^3
    D = Q * Q * Q
    u0 = Q * R * R
    v0 = R * R * R
    u1 = P * Q * Q + P * P * (Q - P)
    v1 = P * P * (3 * Q - 2 * P)
    du = u1 - u0
    dv = v1 - v0
    if du <= 0 or dv <= 0:
        raise ValueError(f"Require du > 0 and dv > 0, got du={du}, dv={dv}")

    law0_A = [D - 3 * u0 + 2 * v0, u0 - v0, u0 - v0, u0 - v0, v0]
    law1_A = [D - 3 * u1 + 2 * v1, u1 - v1, u1 - v1, u1 - v1, v1]
    law1_B = list(law1_A)
    if any(x <= 0 for x in law0_A) or any(x <= 0 for x in law1_A):
        raise ValueError("Cell law probabilities must be strictly positive")

    # 2. Exact Martini duality polynomial G(p, r) = 3 u0 u1 - v0 v1 - D^2
    martini_val = 3 * u0 * u1 - v0 * v1 - D * D
    if sigma * martini_val >= 0:
        raise ValueError(f"Martini sign check failed: sigma * D^2 * G = {sigma * martini_val} >= 0")

    # 3. Exact positivity of modified exterior deletion laws
    if Q_B * u1 <= Q_del * v1 or Q_B * (D - u1) <= 2 * Q_del * (u1 - v1):
        raise ValueError("Exterior B-cell deletion law not strictly positive")

    # Degree-2 homogeneous polynomials for exterior A-cell deletion
    p_a1 = [
        Q_A0 * u0 - Q_del * v0,
        Q_A0 * u1 + Q_A1 * u0 - Q_del * (v0 + v1),
        Q_A1 * u1 - Q_del * v1,
    ]
    p_a2 = [
        Q_A0 * (D - u0) - 2 * Q_del * (u0 - v0),
        Q_A0 * (D - u1) + Q_A1 * (D - u0) - 2 * Q_del * ((u0 - v0) + (u1 - v1)),
        Q_A1 * (D - u1) - 2 * Q_del * (u1 - v1),
    ]
    if any(c <= 0 for c in p_a1) or any(c <= 0 for c in p_a2):
        raise ValueError("Exterior A-cell deletion law not strictly positive on [0, 1]")

    # 4. Patch geometry & D_3 symmetry
    s_cells_list, g_cell = patch_cells(patch_name)
    s_cells = set(s_cells_list)
    ports_S = boundary_walk(s_cells)
    n_ports_S = len(ports_S)
    ext_cells = [y for (_, y) in ports_S]
    if len(set(ext_cells)) != n_ports_S:
        raise ValueError("Exterior cells of patch S are not pairwise distinct")

    n_A_S = sum(1 for z in s_cells if cell_sign(z) == 1)
    n_B_S = len(s_cells) - n_A_S

    # Find D_3 symmetries of S fixing g
    all_isos_S = find_colour_preserving_isometries(s_cells, s_cells)
    d3_perms = []
    for perm, (pwr, sw, dx, dy) in all_isos_S:
        # Check that g maps to g
        i, j = g_cell
        if sw:
            i, j = j, i
        for _ in range(pwr):
            i, j = -i - j, i
        if (i + dx, j + dy) == g_cell:
            d3_perms.append(perm)
    if len(d3_perms) != 6:
        raise ValueError(f"Expected 6 D_3 symmetries fixing g, found {len(d3_perms)}")

    # 5. Parse subpatch dictionary & cancellation entries
    raw_subpatches = cert.get("subpatches", {})
    if not isinstance(raw_subpatches, dict):
        raise ValueError("subpatches must be a dict mapping id -> list of [x, y]")
    subpatches: dict[str, set[tuple[int, int]]] = {}
    for tid, coords in raw_subpatches.items():
        if not isinstance(coords, list):
            raise ValueError(f"subpatches[{tid}] must be a list of [x, y] pairs")
        pts = set()
        for c in coords:
            if not isinstance(c, list) or len(c) != 2:
                raise ValueError(f"subpatches[{tid}] coordinate must be a 2-element list, got {c!r}")
            pts.add((check_int(c[0], f"subpatches[{tid}][0]"), check_int(c[1], f"subpatches[{tid}][1]")))
        if not pts.issubset(s_cells):
            raise ValueError(f"Subpatch {tid} is not a subset of S")
        boundary_walk(pts)
        subpatches[tid] = pts

    # Group contributions by subpatch tid
    entries = cert.get("entries", [])
    if not isinstance(entries, list):
        raise ValueError("entries must be a list")

    # Verify every entry has a valid colour-preserving lattice isometry mapping T_a onto T_b
    # and pulling back word w_a to w_b!
    # Also allow per-subpatch full degree-matched polynomial weights:
    #   1 <= len(coeffs) <= weight_deg + n_A(T)  (since n_A(T) >= 1 and lifting T -> S adds n_A(S) - n_A(T)).
    iso_cache: dict[tuple[str, str], list[tuple[int, ...]]] = {}
    sub_n_a: dict[str, int] = {
        tid: sum(1 for z in pts if cell_sign(z) == 1) for tid, pts in subpatches.items()
    }
    parsed_entries = []
    sub_deg: dict[str, int] = {}

    for idx, ent in enumerate(entries):
        tid_a = ent.get("tid_a")
        tid_b = ent.get("tid_b")
        wa = check_int(ent.get("wa"), f"entries[{idx}].wa")
        wb = check_int(ent.get("wb"), f"entries[{idx}].wb")
        coeffs_raw = ent.get("coeffs")
        if tid_a not in subpatches or tid_b not in subpatches:
            raise ValueError(f"entries[{idx}] references unknown subpatch")
        ta = subpatches[tid_a]
        tb = subpatches[tid_b]
        n_a_t = sub_n_a[tid_a]
        if n_a_t < 1 or sub_n_a[tid_b] != n_a_t:
            raise ValueError(f"entries[{idx}] subpatch must contain at least one A-cell (got {n_a_t})")
        max_len = weight_deg + n_a_t
        if not isinstance(coeffs_raw, list) or len(coeffs_raw) < 1 or len(coeffs_raw) > max_len:
            raise ValueError(f"entries[{idx}].coeffs length must be in [1, {max_len}], got {len(coeffs_raw) if isinstance(coeffs_raw, list) else type(coeffs_raw)}")
        coeffs = [check_int(c, f"entries[{idx}].coeffs[{k}]") for k, c in enumerate(coeffs_raw)]
        n_pa = len(boundary_walk(ta))
        n_pb = len(boundary_walk(tb))
        if n_pa != n_pb:
            raise ValueError(f"entries[{idx}] subpatches have different boundary lengths")
        ws_a, w2i_a = get_words(n_pa)
        if wa not in w2i_a or wb not in w2i_a:
            raise ValueError(f"entries[{idx}] invalid packed word")

        pair_key = (tid_a, tid_b)
        if pair_key not in iso_cache:
            iso_cache[pair_key] = [p for p, _ in find_colour_preserving_isometries(ta, tb)]
        matched = False
        for perm in iso_cache[pair_key]:
            if permute_word_packed(wa, perm) == wb:
                matched = True
                break
        if not matched:
            raise ValueError(f"entries[{idx}]: no colour-preserving isometry maps (T_a, wa) to (T_b, wb)")

        edeg = len(coeffs) - 1
        if edeg > sub_deg.get(tid_a, -1):
            sub_deg[tid_a] = edeg
        if edeg > sub_deg.get(tid_b, -1):
            sub_deg[tid_b] = edeg
        parsed_entries.append((tid_a, wa, tid_b, wb, coeffs))

    sub_contribs: dict[str, dict[int, list[int]]] = {}
    for tid_a, wa, tid_b, wb, coeffs in parsed_entries:
        da = sub_deg[tid_a]
        ca_coeffs = poly_elevate(coeffs, da - (len(coeffs) - 1))
        ca = sub_contribs.setdefault(tid_a, {})
        poly_a = ca.setdefault(wa, [0] * (da + 1))
        for k in range(da + 1):
            poly_a[k] += dv * ca_coeffs[k]

        db = sub_deg[tid_b]
        cb_coeffs = poly_elevate(coeffs, db - (len(coeffs) - 1))
        cb = sub_contribs.setdefault(tid_b, {})
        poly_b = cb.setdefault(wb, [0] * (db + 1))
        for k in range(db + 1):
            poly_b[k] -= dv * cb_coeffs[k]

    # 6. Lift derivative term ({g}, -sigma * M * L(w)) and all subpatch contributions into S
    # Target common pre-deletion degree: D_base = n_A_S - 1 + weight_deg
    # Note: every term is scaled by M * D^{n_cells_S - n_cells_T} -> to keep common factor D^{n_cells_S - 1},
    # we multiply subpatch T (with |T| cells) by D^{|T| - 1}!
    d_base = n_A_S - 1 + weight_deg
    ws_S, w2i_S = get_words(n_ports_S)
    total_S = [[0] * (d_base + 1) for _ in range(len(ws_S))]

    # 6a. Derivative term at {g}
    ws_3, _ = get_words(3)
    vec_g = []
    for w in ws_3:
        lbls = [(w >> (4 * i)) & 15 for i in range(3)]
        n_opp = 0
        for a, b in ((0, 1), (1, 2), (2, 0)):
            if (lbls[a] == 0 and lbls[b] == 1) or (lbls[a] == 1 and lbls[b] == 0):
                n_opp += 1
        l_val = n_opp * du - (dv if n_opp == 2 else 0)
        vec_g.append([-sigma * M * l_val])

    cur_set = {g_cell}
    cur_vec = vec_g
    for step in find_step_plan(cur_set, s_cells):
        if len(step) == 1:
            cur_vec, cur_set = lift_one_cell(cur_vec, cur_set, step[0], law0_A, law1_A, law1_B)
        else:
            cur_vec, cur_set = lift_two_cells(cur_vec, cur_set, step[0], step[1], law0_A, law1_A, law1_B)
    for wi, p in enumerate(cur_vec):
        elev = poly_elevate(p, d_base - (len(p) - 1))
        acc = total_S[wi]
        for k, v in enumerate(elev):
            acc[k] += v

    # 6b. Subpatch cancellation terms
    for tid, wmap in sub_contribs.items():
        t_set = subpatches[tid]
        n_pt = len(boundary_walk(t_set))
        ws_t, w2i_t = get_words(n_pt)
        # Scale by D^{|T| - 1} so final common denominator is M * D^{|S| - 1}
        d_scale = D ** (len(t_set) - 1)
        d_t = sub_deg[tid]
        vec_t = [[0] * (d_t + 1) for _ in range(len(ws_t))]
        for w, poly in wmap.items():
            wi = w2i_t[w]
            vec_t[wi] = [v * d_scale for v in poly]
        cur_set = set(t_set)
        cur_vec = vec_t
        for step in find_step_plan(cur_set, s_cells):
            if len(step) == 1:
                cur_vec, cur_set = lift_one_cell(cur_vec, cur_set, step[0], law0_A, law1_A, law1_B)
            else:
                cur_vec, cur_set = lift_two_cells(cur_vec, cur_set, step[0], step[1], law0_A, law1_A, law1_B)
        for wi, p in enumerate(cur_vec):
            elev = poly_elevate(p, d_base - (len(p) - 1))
            acc = total_S[wi]
            for k, v in enumerate(elev):
                acc[k] += v

    # 7. Apply exterior port deletions on all boundary ports of S
    cur_S = total_S
    keep_B = [Q_B]
    drop_B = [Q_del - Q_B]
    keep_A = [Q_A0, Q_A1]
    drop_A = [Q_del - Q_A0, Q_del - Q_A1]
    for pidx, (_, ext_z) in enumerate(ports_S):
        if cell_sign(ext_z) == 1:
            cur_S = apply_exterior_port_deletion(cur_S, n_ports_S, pidx, keep_A, drop_A)
        else:
            cur_S = apply_exterior_port_deletion(cur_S, n_ports_S, pidx, keep_B, drop_B)

    final_deg = len(cur_S[0]) - 1

    # 8. Group into D_3 orbits and verify strict positivity of every homogeneous Bernstein coefficient
    visited = [False] * len(ws_S)
    num_orbits = 0
    min_coeff = None
    for wi, w in enumerate(ws_S):
        if visited[wi]:
            continue
        orbit_idxs = set()
        for perm in d3_perms:
            pw = permute_word_packed(w, perm)
            orbit_idxs.add(w2i_S[pw])
        for oi in orbit_idxs:
            visited[oi] = True
        num_orbits += 1
        orbit_poly = [0] * (final_deg + 1)
        for oi in orbit_idxs:
            p = cur_S[oi]
            for k in range(final_deg + 1):
                orbit_poly[k] += p[k]
        for k, val in enumerate(orbit_poly):
            if val <= 0:
                raise ValueError(
                    f"Non-positive Bernstein coefficient at orbit {num_orbits} (rep word {w:#x}), deg {k}: {val}"
                )
            if min_coeff is None or val < min_coeff:
                min_coeff = val

    return {
        "status": "PASS",
        "patch": patch_name,
        "sigma": sigma,
        "P": P,
        "Q": Q,
        "R": R,
        "num_entries": len(entries),
        "num_orbits": num_orbits,
        "final_degree": final_deg,
        "min_bernstein_coeff": min_coeff,
    }


def main() -> int:
    audit_zero_float(pathlib.Path(__file__))
    if len(sys.argv) < 2:
        print("Usage: python verify_c115.py <certificate.json>", file=sys.stderr)
        return 2
    cert = json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8-sig"))
    res = verify_certificate(cert)
    side = "LOWER" if res["sigma"] == 1 else "UPPER"
    print(
        f"VERIFIED C_115 {side} BOUND p = {res['P']}/{res['Q']} "
        f"(patch={res['patch']}, orbits={res['num_orbits']}, deg={res['final_degree']}, "
        f"entries={res['num_entries']}, min_coeff={res['min_bernstein_coeff']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
