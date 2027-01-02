"""Standalone zero-float Verifier V1 (Fraction + Bernstein) for Problems 89e (c_8) and 89g (c_9).
Pure Python standard library only (itertools, json, sys, fractions); zero float, zero assert.
"""
from fractions import Fraction
import itertools
import json
import sys

PINHO_C6_MAX = Fraction(8280981029, 250000000000000)
R_POW_V1 = 1 << 45


def require_int_v1(val, label):
    if type(val) is not int:
        raise ValueError(f"Expected exact int for {label}")
    return val


def parse_rat_v1(text, label):
    if not isinstance(text, str):
        raise ValueError(f"Expected rational string for {label}")
    parts = text.split("/")
    if len(parts) != 2:
        raise ValueError(f"Malformed rational string for {label}: {text}")
    try:
        num = int(parts[0])
        den = int(parts[1])
    except ValueError as exc:
        raise ValueError(f"Non-integer rational components for {label}") from exc
    if den <= 0:
        raise ValueError(f"Non-positive denominator for {label}")
    return Fraction(num, den)


def gcd_v1(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def lcm_v1(vals):
    res = 1
    for v in vals:
        if v <= 0:
            raise ValueError("Non-positive lcm argument")
        res = (res // gcd_v1(res, v)) * v
    return res


def comb_v1(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def newton_root_v1(v, p):
    if v < 0:
        raise ValueError("Negative radicand")
    if v == 0:
        return 0
    a = 1 << ((v.bit_length() + p - 1) // p)
    while a ** p > v:
        a = ((p - 1) * a + v // (a ** (p - 1))) // p
    if not (a ** p <= v < (a + 1) ** p):
        raise RuntimeError("Integer root invariant violated")
    return a


def canon_graph_v1(adj_mask, n):
    adj = [0] * n
    idx = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (adj_mask >> idx) & 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
            idx += 1
    cols = [adj[i].bit_count() for i in range(n)]
    for _ in range(2):
        sigs = [
            (cols[i], tuple(sorted(cols[j] for j in range(n) if (adj[i] >> j) & 1)))
            for i in range(n)
        ]
        uniq = {s: k for k, s in enumerate(sorted(set(sigs)))}
        cols = [uniq[s] for s in sigs]
    buckets = {}
    for v, c in enumerate(cols):
        buckets.setdefault(c, []).append(v)
    ordered = [buckets[c] for c in sorted(buckets)]
    best = None
    auts = 0
    for combo in itertools.product(*(list(itertools.permutations(b)) for b in ordered)):
        perm = [v for tup in combo for v in tup]
        code = 0
        bit = 0
        for i in range(n):
            ai = adj[perm[i]]
            for j in range(i + 1, n):
                if (ai >> perm[j]) & 1:
                    code |= 1 << bit
                bit += 1
        if best is None or code < best:
            best = code
            auts = 1
        elif code == best:
            auts += 1
    return best, auts


def enum_graphs_v1(n_max):
    graphs = [(0, 1)]
    for n in range(2, n_max + 1):
        seen = {}
        old_to_new = []
        idx_old = 0
        for i in range(n - 1):
            for j in range(i + 1, n - 1):
                old_to_new.append((idx_old, i * (2 * n - i - 1) // 2 + (j - i - 1)))
                idx_old += 1
        last_edges = [i * (2 * n - i - 1) // 2 + (n - 2 - i) for i in range(n - 1)]
        for g, _ in graphs:
            base = 0
            for oi, ni in old_to_new:
                if (g >> oi) & 1:
                    base |= 1 << ni
            for nb in range(1 << (n - 1)):
                mask = base
                for i in range(n - 1):
                    if (nb >> i) & 1:
                        mask |= 1 << last_edges[i]
                c, a = canon_graph_v1(mask, n)
                if c not in seen:
                    seen[c] = a
        graphs = sorted(seen.items())
    return graphs


def build_n7_tables_v1():
    g7 = enum_graphs_v1(7)
    if len(g7) != 1044:
        raise RuntimeError(f"Expected 1044 unlabeled 7-vertex graphs, got {len(g7)}")
    orb_sum = 0
    for _, a in g7:
        if 5040 % a != 0:
            raise RuntimeError("Automorphism group order does not divide 7!")
        orb_sum += 5040 // a
    if orb_sum != (1 << 21):
        raise RuntimeError(f"Orbit-Stabilizer sum mismatch: {orb_sum}")

    adj7 = []
    for mask, _ in g7:
        adj = [[0] * 7 for _ in range(7)]
        idx = 0
        for i in range(7):
            for j in range(i + 1, 7):
                if (mask >> idx) & 1:
                    adj[i][j] = 1
                    adj[j][i] = 1
                idx += 1
        adj7.append(adj)

    r_int = {}
    b_int = {}
    for k in range(3, 8):
        combs = list(itertools.combinations(range(7), k))
        mult = 2520 // len(combs)
        rc = []
        bc = []
        for adj in adj7:
            cr = 0
            cb = 0
            for c in combs:
                all_r = True
                all_b = True
                for i in range(k):
                    ci = c[i]
                    for j in range(i + 1, k):
                        if adj[ci][c[j]]:
                            all_b = False
                        else:
                            all_r = False
                if all_r:
                    cr += 1
                if all_b:
                    cb += 1
            rc.append(cr * mult)
            bc.append(cb * mult)
        r_int[k] = rc
        b_int[k] = bc

    type_tables = []
    verts = list(range(7))
    for k, m in [(1, 3), (3, 2), (5, 1)]:
        types_k = [mask for mask, _ in enum_graphs_v1(k)]
        flag_edges = [(i, j) for i in range(k + m) for j in range(max(i + 1, k), k + m)]
        e2b = {e: b for b, e in enumerate(flag_edges)}
        pmaps = []
        for perm in itertools.permutations(range(k, k + m)):
            mp = list(range(k)) + list(perm)
            pmaps.append([e2b[(min(mp[i], mp[j]), max(mp[i], mp[j]))] for i, j in flag_edges])
        raw_id = [0] * (1 << len(flag_edges))
        c2f = {}
        for raw in range(1 << len(flag_edges)):
            best = raw
            for bm in pmaps:
                code = 0
                for b, tb in enumerate(bm):
                    if (raw >> tb) & 1:
                        code |= 1 << b
                if code < best:
                    best = code
            if best not in c2f:
                c2f[best] = len(c2f)
            raw_id[raw] = c2f[best]
        nf = len(c2f)
        tmap = {mask: tid for tid, mask in enumerate(types_k)}
        root_edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
        splits = []
        for r_tup in itertools.permutations(verts, k):
            rem = [v for v in verts if v not in r_tup]
            for u_rest in itertools.combinations(rem[1:], m - 1):
                u1 = (rem[0],) + u_rest
                u2 = tuple(v for v in rem if v not in u1)
                splits.append((r_tup, u1, u2))
        mult = 2520 // len(splits)
        local_tbl = [[{} for _ in range(1044)] for _ in range(len(types_k))]
        for gi, adj in enumerate(adj7):
            for r_tup, u1, u2 in splits:
                rmask = 0
                for bit, (i, j) in enumerate(root_edges):
                    if adj[r_tup[i]][r_tup[j]]:
                        rmask |= 1 << bit
                tid = tmap.get(rmask, -1)
                if tid < 0:
                    continue
                mp1 = r_tup + u1
                mp2 = r_tup + u2
                raw1 = 0
                raw2 = 0
                for bit, (i, j) in enumerate(flag_edges):
                    if adj[mp1[i]][mp1[j]]:
                        raw1 |= 1 << bit
                    if adj[mp2[i]][mp2[j]]:
                        raw2 |= 1 << bit
                f1, f2 = raw_id[raw1], raw_id[raw2]
                if f1 > f2:
                    f1, f2 = f2, f1
                dg = local_tbl[tid][gi]
                dg[(f1, f2)] = dg.get((f1, f2), 0) + 1
        for tid in range(len(types_k)):
            type_tables.append((nf, mult, local_tbl[tid]))
    if len(type_tables) != 39:
        raise RuntimeError(f"Expected 39 N=7 types, got {len(type_tables)}")
    return r_int, b_int, type_tables


def check_n7_cert_v1(cert, r_int, b_int, type_tables):
    a = require_int_v1(cert["a"], "n7.a")
    b = require_int_v1(cert["b"], "n7.b")
    if not (3 <= a <= 7 and 3 <= b <= 7):
        raise ValueError(f"Invalid N=7 clique orders ({a}, {b})")
    g = parse_rat_v1(cert["g"], "n7.g")
    lb = parse_rat_v1(cert["lb"], "n7.lb")
    if g <= 0 or lb < 0:
        raise ValueError("Invalid N=7 g or lb")
    s_int = require_int_v1(cert["S_int"], "n7.S_int")
    if s_int <= 0:
        raise ValueError("Non-positive S_int")
    blocks = cert["blocks"]
    if not isinstance(blocks, list) or len(blocks) != 39:
        raise ValueError("N=7 certificate must have exactly 39 type blocks")

    sos_num = [0] * 1044
    for tid, blk in enumerate(blocks):
        if not isinstance(blk, list):
            raise ValueError(f"Block {tid} is not a list")
        nf, mult, g_dicts = type_tables[tid]
        if not blk:
            continue
        q_mat = [[0] * nf for _ in range(nf)]
        for row in blk:
            if not isinstance(row, list) or len(row) != nf:
                raise ValueError(f"Block {tid} row length mismatch (expected {nf})")
            nz = []
            for idx, val in enumerate(row):
                iv = require_int_v1(val, f"n7.block[{tid}]")
                if iv != 0:
                    nz.append((idx, iv))
            for i1, (i, vi) in enumerate(nz):
                qi = q_mat[i]
                qi[i] += vi * vi
                for j, vj in nz[i1 + 1:]:
                    qi[j] += vi * vj
        for gi in range(1044):
            dg = g_dicts[gi]
            if not dg:
                continue
            acc = 0
            for (f1, f2), cnt in dg.items():
                acc += q_mat[f1][f2] * cnt
            sos_num[gi] += acc * mult

    gn, gd = g.numerator, g.denominator
    s2 = s_int * s_int
    ra = r_int[a]
    bb = b_int[b]
    min_scaled = min((gd * ra[gi] + gn * bb[gi]) * s2 - gd * sos_num[gi] for gi in range(1044))
    exact_lb = Fraction(min_scaled, gd * 2520 * s2)
    if exact_lb < lb:
        raise ValueError(f"N=7 cert ({a},{b},g={g}) failed: exact {exact_lb} < claimed {lb}")
    return a, b, g, lb


def mm_eval_v1(l_ord, gamma, p):
    prod = Fraction(1)
    for j in range(1, l_ord):
        prod *= Fraction(1) - Fraction(j) * p
    return p + gamma * prod


def mm_deriv_v1(l_ord, gamma, p):
    factors = [Fraction(1) - Fraction(j) * p for j in range(1, l_ord)]
    deriv_prod = Fraction(0)
    for i in range(l_ord - 1):
        term = Fraction(-(i + 1))
        for j in range(l_ord - 1):
            if j != i:
                term *= factors[j]
        deriv_prod += term
    return Fraction(1) + gamma * deriv_prod


def check_mm_cert_v1(mc):
    k = require_int_v1(mc["k"], "mm.k")
    l_ord = require_int_v1(mc["l"], "mm.l")
    if k != 2 or not (3 <= l_ord <= 9):
        raise ValueError(f"Invalid Moon-Moser orders ({k}, {l_ord})")
    gamma = parse_rat_v1(mc["gamma"], "mm.gamma")
    lb = parse_rat_v1(mc["lb"], "mm.lb")
    p_l = parse_rat_v1(mc["p_L"], "mm.p_L")
    p_r = parse_rat_v1(mc["p_R"], "mm.p_R")
    right_end = Fraction(1, l_ord - 1)
    if gamma <= 0 or lb < 0 or not (Fraction(0) <= p_l <= p_r <= right_end):
        raise ValueError("Invalid Moon-Moser bounds or bracket")
    if p_l == p_r:
        if p_l == 0:
            if mm_deriv_v1(l_ord, gamma, Fraction(0)) < 0:
                raise ValueError("Moon-Moser left boundary derivative negative")
            if mm_eval_v1(l_ord, gamma, Fraction(0)) < lb:
                raise ValueError("Moon-Moser left boundary value below lb")
        elif p_r == right_end:
            if mm_deriv_v1(l_ord, gamma, right_end) > 0:
                raise ValueError("Moon-Moser right boundary derivative positive")
            if mm_eval_v1(l_ord, gamma, right_end) < lb:
                raise ValueError("Moon-Moser right boundary value below lb")
        else:
            if mm_deriv_v1(l_ord, gamma, p_l) != 0:
                raise ValueError("Moon-Moser interior single point not stationary")
            if mm_eval_v1(l_ord, gamma, p_l) < lb:
                raise ValueError("Moon-Moser interior point value below lb")
    else:
        dl = mm_deriv_v1(l_ord, gamma, p_l)
        dr = mm_deriv_v1(l_ord, gamma, p_r)
        if dl > 0 or dr < 0:
            raise ValueError("Moon-Moser bracket does not straddle stationary point")
        fl = mm_eval_v1(l_ord, gamma, p_l)
        fr = mm_eval_v1(l_ord, gamma, p_r)
        b1 = fl + dl * (p_r - p_l)
        b2 = fr + dr * (p_l - p_r)
        if max(b1, b2) < lb:
            raise ValueError("Moon-Moser tangent lower bound below claimed lb")
    return k, l_ord, gamma, lb


def hull_vertices_v1(claims, p, q):
    best_by_w = {}
    for i, j, w, t in claims:
        if i >= p and j >= q:
            if w not in best_by_w or t > best_by_w[w]:
                best_by_w[w] = t
    if not best_by_w:
        raise ValueError(f"Empty claim hull for ({p}, {q})")
    items = list(best_by_w.items())
    verts = {
        (max(best_by_w.values()), Fraction(0)),
        (Fraction(0), max(t / w for w, t in items)),
    }
    for w1, t1 in items:
        for w2, t2 in items:
            if w1 > w2:
                b = (t1 - t2) / (w1 - w2)
                a = t1 - w1 * b
                if a > 0 and b > 0 and all(a + x * b >= y for x, y in items):
                    verts.add((a, b))
    return sorted(verts)


def bernstein_subdivide_v1(coeffs, depth=0):
    if min(coeffs) >= 0:
        return True
    if depth >= 32 or coeffs[0] < 0 or coeffs[-1] < 0:
        return False
    left = []
    right = []
    cur = coeffs
    while cur:
        sh = len(cur) - 1
        left.append(cur[0] << sh)
        right.append(cur[-1] << sh)
        cur = [x + y for x, y in zip(cur, cur[1:])]
    return bernstein_subdivide_v1(left, depth + 1) and bernstein_subdivide_v1(right[::-1], depth + 1)


def prove_poly_01_v1(terms):
    deg = max(i + j for _, i, j in terms)
    acc = [Fraction(0)] * (deg + 1)
    for coeff, i, j in terms:
        if coeff == 0:
            continue
        w = [coeff]
        for a, b in (
            [(Fraction(0), Fraction(1))] * i
            + [(Fraction(1), Fraction(0))] * j
            + [(Fraction(1), Fraction(1))] * (deg - i - j)
        ):
            w = [a * x + b * y for x, y in zip(w + [Fraction(0)], [Fraction(0)] + w)]
        acc = [x + y for x, y in zip(acc, w)]
    bern = [acc[idx] / comb_v1(deg, idx) for idx in range(deg + 1)]
    den = lcm_v1([x.denominator for x in bern])
    return bernstein_subdivide_v1([(x * den).numerator for x in bern])


def check_ord_row_v1(row, claims):
    p = require_int_v1(row["p"], "ord.p")
    q = require_int_v1(row["q"], "ord.q")
    h = require_int_v1(row["h"], "ord.h")
    k = require_int_v1(row["k"], "ord.k")
    g = parse_rat_v1(row["g"], "ord.g")
    t_val = parse_rat_v1(row["T"], "ord.T")
    if not (3 <= p <= q and h >= 1 and k >= 1 and g > 0 and t_val > 0):
        raise ValueError("Invalid ORD parameters")
    if q * t_val * (h ** (p - 1)) > p or t_val * (k ** (q - 1)) > g:
        raise ValueError(f"ORD degree condition failed for ({p},{q},g={g})")
    a = Fraction(h, 1 + (p - 1) * h)
    b = Fraction(k, 1 + (q - 1) * k)
    ar, br = (p * a, (p - 1) * a) if h > 1 else (Fraction(1), Fraction(1))
    ab, bb = (q * b, (q - 1) * b) if k > 1 else (Fraction(1), Fraction(1))
    hull_a = hull_vertices_v1(claims, p - 1, q)
    hull_b = hull_vertices_v1(claims, p, q - 1)
    for r, s in hull_a:
        for m, f in hull_b:
            ok = prove_poly_01_v1([
                (ar * r, p, 0),
                (g * bb * s, q, 0),
                (br * m, 0, p),
                (g * ab * f, 0, q),
                (-t_val, 0, 0),
            ])
            if not ok:
                raise ValueError(f"ORD polynomial positivity failed for ({p},{q},g={g})")
    return p, q, g, t_val


def aff_monom_v1(r_exp, x_l, x_h, x_m):
    gm = x_m ** r_exp
    dgm = r_exp * (x_m ** (r_exp - 1))
    vl = gm + dgm * (x_l - x_m)
    vh = gm + dgm * (x_h - x_m)
    if vl >= 0 and vh >= 0:
        return vl, vh
    xlr = x_l ** r_exp
    return xlr, xlr


def aff_lin_monom_v1(q0, q1, r_exp, x_l, x_h, x_m):
    if q0 + q1 * x_l < 0 or q0 + q1 * x_h < 0:
        raise ValueError("Linear factor negative on segment")
    cl = (r_exp - 1) * q0 + (r_exp + 1) * q1 * x_l
    ch = (r_exp - 1) * q0 + (r_exp + 1) * q1 * x_h
    if cl >= 0 and ch >= 0:
        gm = (q0 + q1 * x_m) * (x_m ** r_exp)
        dgm = q1 * (x_m ** r_exp) + (q0 + q1 * x_m) * r_exp * (x_m ** (r_exp - 1))
        vl = gm + dgm * (x_l - x_m)
        vh = gm + dgm * (x_h - x_m)
        if vl >= 0 and vh >= 0:
            return vl, vh
    xlr = x_l ** r_exp
    return xlr * (q0 + q1 * x_l), xlr * (q0 + q1 * x_h)


def theta_grid_v1(u0, u1, v_arg, r_th, n_z):
    if v_arg < 0:
        raise ValueError("Negative V argument to Theta")
    grid = []
    for i in range(n_z + 1):
        u_val = u0 - u1 * Fraction(i, n_z)
        if u_val <= v_arg:
            grid.append((u_val.numerator * R_POW_V1) // u_val.denominator)
        elif v_arg == 0:
            grid.append(0)
        else:
            prod = (u_val ** (r_th - 1)) * v_arg
            scaled = (prod.numerator * (R_POW_V1 ** r_th)) // prod.denominator
            grid.append(newton_root_v1(scaled, r_th))
    return grid


def inner_z_bernstein_v1(a_p, p_deg, a_q, q_deg, b_lin, c_th, th_ints, n_z):
    if a_p < 0 or a_q < 0 or c_th < 0:
        raise ValueError("Negative coefficient in inner_z")
    d_deg = q_deg
    m0 = lcm_v1([a_p.denominator, a_q.denominator, b_lin.denominator, c_th.denominator])
    ap_m = (a_p.numerator * (m0 // a_p.denominator)) * R_POW_V1
    aq_m = (a_q.numerator * (m0 // a_q.denominator)) * R_POW_V1
    bl_m = (b_lin.numerator * (m0 // b_lin.denominator)) * R_POW_V1
    ct_m = c_th.numerator * (m0 // c_th.denominator)

    if p_deg < d_deg:
        c_list = [comb_v1(d_deg, j) for j in range(d_deg + 1)]
        m_c = lcm_v1(c_list)
        elev = []
        for j in range(d_deg + 1):
            cdj = c_list[j]
            row_w = []
            for k in range(max(0, j - (d_deg - p_deg)), min(p_deg, j) + 1):
                row_w.append((k, (comb_v1(p_deg, k) * comb_v1(d_deg - p_deg, j - k) * m_c) // cdj))
            elev.append(row_w)
    else:
        m_c = 1
        elev = None

    nd = n_z ** d_deg
    ap_s = ap_m * (n_z ** (d_deg - p_deg)) * d_deg
    aq_s = aq_m * d_deg * m_c
    bl_s = bl_m * (n_z ** (d_deg - 1)) * m_c
    ct_s = ct_m * nd * m_c
    y_vals = [bl_s * i + ct_s * th_ints[i] for i in range(n_z + 1)]
    best = None
    if p_deg == d_deg:
        comb_a = (ap_m + aq_m) * d_deg
        for i in range(1, n_z + 1):
            z0 = i - 1
            z1 = i
            y0 = y_vals[i - 1]
            y1 = y_vals[i]
            p0 = [1] * (d_deg + 1)
            p1 = [1] * (d_deg + 1)
            for k in range(1, d_deg + 1):
                p0[k] = p0[k - 1] * z0
                p1[k] = p1[k - 1] * z1
            for j in range(d_deg + 1):
                vv = (d_deg - j) * y0 + j * y1 + comb_a * p0[d_deg - j] * p1[j]
                if best is None or vv < best:
                    best = vv
    else:
        for i in range(1, n_z + 1):
            z0 = i - 1
            z1 = i
            y0 = y_vals[i - 1]
            y1 = y_vals[i]
            p0 = [1] * (d_deg + 1)
            p1 = [1] * (d_deg + 1)
            for k in range(1, d_deg + 1):
                p0[k] = p0[k - 1] * z0
                p1[k] = p1[k - 1] * z1
            for j in range(d_deg + 1):
                zp_j = 0
                for k, wt in elev[j]:
                    zp_j += wt * p0[p_deg - k] * p1[k]
                vv = (d_deg - j) * y0 + j * y1 + ap_s * zp_j + aq_s * p0[d_deg - j] * p1[j]
                if best is None or vv < best:
                    best = vv
    return Fraction(best, m0 * R_POW_V1 * nd * d_deg * m_c)


def bern7_basis_v1(t0_i, t1_i, n_z):
    s0_i = n_z - t0_i
    s1_i = n_z - t1_i
    c7 = (1, 7, 21, 35, 35, 21, 7, 1)

    def build_b(nt, ns):
        v = [1]
        for _ in range(nt):
            v = [t0_i * x + t1_i * y for x, y in zip(v + [0], [0] + v)]
        for _ in range(ns):
            v = [s0_i * x + s1_i * y for x, y in zip(v + [0], [0] + v)]
        for _ in range(7 - nt - ns):
            v = [n_z * x + n_z * y for x, y in zip(v + [0], [0] + v)]
        return [(v[j] * 105) // c7[j] for j in range(8)]

    return (build_b(6, 0), build_b(7, 0), build_b(0, 5), build_b(1, 5), build_b(0, 7))


def inner_t_k7_bernstein_v1(c6, x7, d_pos, b6_pos, kc_pos, rem_6, y0_v, y1_v, b_lin, c_th, th_ints, hull_57, swap_57, n_z):
    xc = x7 * c6
    hu_list = [(u, v) if not swap_57 else (v, u) for u, v in hull_57]
    coeffs_uv = [(d_pos * w1, b6_pos * w1, kc_pos * w2) for w1, w2 in hu_list]
    xc_y0 = xc * y0_v
    xc_y1 = xc * y1_v
    xc_rem = xc * rem_6
    dens = [xc_y0.denominator, xc_y1.denominator, xc_rem.denominator, b_lin.denominator, c_th.denominator]
    for a1, a2, a3 in coeffs_uv:
        dens.extend([a1.denominator, a2.denominator, a3.denominator])
    m0 = lcm_v1(dens)
    nz7 = n_z ** 7
    nz6 = n_z ** 6

    def scale_v1(x, mult_pow=1):
        return (x.numerator * (m0 // x.denominator)) * R_POW_V1 * mult_pow

    by0 = scale_v1(xc_y0, 7)
    by1 = scale_v1(xc_y1, 7)
    brem = scale_v1(xc_rem, 7)
    bbl = scale_v1(b_lin, nz6 * 105)
    bct = c_th.numerator * (m0 // c_th.denominator) * nz7 * 105
    yb = [bbl * i + bct * th_ints[i] for i in range(n_z + 1)]
    uv_b = [(scale_v1(a1, 7), scale_v1(a2, 7), scale_v1(a3, 7)) for a1, a2, a3 in coeffs_uv]

    best = None
    for i in range(1, n_z + 1):
        bt6, bt7, bs5, bs5t, bs7 = bern7_basis_v1(i - 1, i, n_z)
        t0_f = Fraction(i - 1, n_z)
        t1_f = Fraction(i, n_z)
        if y0_v + y1_v * t1_f <= rem_6:
            vb = [by0 * bt6[j] + by1 * bt7[j] for j in range(8)]
        elif y0_v + y1_v * t0_f >= rem_6:
            vb = [brem * bt6[j] for j in range(8)]
        else:
            m_cap = min(rem_6, y0_v + y1_v * t0_f)
            ccap = xc * m_cap
            bcap = (ccap.numerator * m0 * R_POW_V1 * 7) // ccap.denominator
            vb = [bcap * bt6[j] for j in range(8)]
        y0 = yb[i - 1]
        y1 = yb[i]
        for a1, a2, a3 in uv_b:
            for j in range(8):
                vv = vb[j] + a1 * bs5[j] + a2 * bs5t[j] + a3 * bs7[j] + (7 - j) * y0 + j * y1
                if best is None or vv < best:
                    best = vv
    return Fraction(best, m0 * R_POW_V1 * nz7 * 735)


def check_global_tangent_v1(hull, c_p, p_deg, c_q, q_deg, a0, b0):
    if a0 < 0 or b0 < 0:
        raise ValueError("Negative tangent coefficient")
    for r, s in hull:
        ap = c_p * r
        aq = c_q * s
        if ap == 0 and aq == 0:
            if a0 > 0 or b0 < 0:
                raise ValueError("Global tangent failed on zero vertex")
            continue

        def f_val(t):
            return ap * (t ** p_deg) + aq * (t ** q_deg) - a0 * t + b0

        def df_val(t):
            return p_deg * ap * (t ** (p_deg - 1)) + q_deg * aq * (t ** (q_deg - 1)) - a0

        if df_val(Fraction(0)) >= 0:
            if f_val(Fraction(0)) < 0:
                raise ValueError("Global tangent failed at t=0")
            continue
        lo = Fraction(0)
        hi = Fraction(1)
        while df_val(hi) < 0:
            hi *= 2
        for _ in range(44):
            mid = (lo + hi) / 2
            if df_val(mid) < 0:
                lo = mid
            else:
                hi = mid
        lb1 = f_val(lo) + df_val(lo) * (hi - lo)
        lb2 = f_val(hi) + df_val(hi) * (lo - hi)
        if max(lb1, lb2) < 0:
            raise ValueError("Global tangent inequality violated")


def eval_pw_l_v1(params, z):
    m0, s1, s2, fl = params
    half = Fraction(1, 2)
    return max(fl, m0 + s1 * (z - half)) + s2 * max(Fraction(0), z - half)


def check_pw_l_params_v1(raw_list, label):
    if not isinstance(raw_list, list) or len(raw_list) != 4:
        raise ValueError(f"Expected 4-element L list for {label}")
    m0, s1, s2, fl = [parse_rat_v1(x, f"{label}[{i}]") for i, x in enumerate(raw_list)]
    if fl <= 0 or m0 < fl or s1 < 0 or s1 + s2 < 0:
        raise ValueError(f"L parameters violate positivity/monotonicity for {label}")
    return (m0, s1, s2, fl)


def check_sym_ex_row_v1(row, claims):
    n = require_int_v1(row["n"], "sym.n")
    h_int = require_int_v1(row["h"], "sym.h")
    n_z = require_int_v1(row["N_z"], "sym.N_z")
    if n < 4 or h_int < 2 or n_z < 1:
        raise ValueError("Invalid SYM_EX integer parameters")
    p = n - 1
    f_val = Fraction(p, n)
    delta = Fraction(h_int - 1, h_int * n)
    t_val = parse_rat_v1(row["T"], "sym.T")
    xi = parse_rat_v1(row["xi"], "sym.xi")
    kap = parse_rat_v1(row["kap"], "sym.kap")
    tau0 = parse_rat_v1(row["tau0"], "sym.tau0")
    l_rat = parse_rat_v1(row["l"], "sym.l")
    alpha = parse_rat_v1(row["alpha"], "sym.alpha")
    m0 = parse_rat_v1(row["m0"], "sym.m0")
    theta = parse_rat_v1(row["theta"], "sym.theta")
    floor_v = parse_rat_v1(row["floor"], "sym.floor")

    if t_val <= 0 or t_val * (h_int ** p) > 1:
        raise ValueError("SYM_EX T*h^p <= 1 violated")
    if not (0 < xi < n - 2) or kap <= 0 or tau0 <= 0 or l_rat > 0:
        raise ValueError("SYM_EX parameter domain violated")
    if not (0 <= alpha <= 1 and 0 <= theta <= 1 and floor_v > 0 and m0 >= floor_v):
        raise ValueError("SYM_EX L-function parameters violated")

    r_rem = Fraction(n - 2) - xi
    hull_pp = hull_vertices_v1(claims, p, p)
    hull_pn = hull_vertices_v1(claims, p, n)
    d_hat = min(xi * u + kap * v for u, v in hull_pp)
    a0 = p * d_hat * (tau0 ** (p - 1))
    b0 = (p - 1) * d_hat * (tau0 ** p)
    c_min = min(r_rem * u + f_val * v for u, v in hull_pp)

    slope_m = theta * (Fraction(1) - alpha)
    x_kink = (m0 - floor_v) / (2 * slope_m) + Fraction(1, 2) if slope_m > 0 else Fraction(2)

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("SYM_EX empty segments")
    prev_x = Fraction(1, 2)
    prev_beta = Fraction(1)
    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 4:
            raise ValueError(f"SYM_EX malformed segment {si}")
        x_l = parse_rat_v1(seg[0], f"sym.seg[{si}].xL")
        x_h = parse_rat_v1(seg[1], f"sym.seg[{si}].xH")
        b_root = parse_rat_v1(seg[2], f"sym.seg[{si}].b")
        beta_min = parse_rat_v1(seg[3], f"sym.seg[{si}].beta_min")
        if x_l != prev_x or x_h <= x_l or x_h > 1:
            raise ValueError(f"SYM_EX segment partition broken at {si}")
        if x_l < x_kink < x_h:
            raise ValueError(f"SYM_EX floor kink lies inside segment {si}")
        if not (0 <= b_root <= f_val):
            raise ValueError(f"SYM_EX b_root out of range at {si}")
        if not (0 <= beta_min <= prev_beta):
            raise ValueError(f"SYM_EX beta_min not monotone nonincreasing at {si}")
        prev_x = x_h
        prev_beta = beta_min

        x_m = (x_l + x_h) / 2
        y_l = Fraction(1) - x_h
        y_h = Fraction(1) - x_l
        y_m = Fraction(1) - x_m
        a_min = (beta_min ** (p - 1)) * a0
        b_min_v = (beta_min ** p) * b0

        m_mid = m0 - slope_m * (2 * x_m - 1)
        if m_mid <= floor_v:
            lm0, lm1 = floor_v, Fraction(0)
        else:
            lm0, lm1 = m0 - slope_m, 2 * slope_m
        l_maj0 = lm0 + lm1 - (Fraction(1) - alpha)
        l_maj1 = 2 * (Fraction(1) - alpha) - lm1
        if l_maj1 < 0 or lm1 < 0:
            raise ValueError("SYM_EX negative L slope")

        c_maj = min(r_rem * u + (f_val - b_root) * v for u, v in hull_pp)
        xn_l, xn_h = aff_monom_v1(n, x_l, x_h, x_m)
        yn_l, yn_h = aff_monom_v1(n, y_l, y_h, y_m)
        x2_l, x2_h = aff_monom_v1(2, x_l, x_h, x_m)
        y2_l, y2_h = aff_monom_v1(2, y_l, y_h, y_m)
        qxp_l, qxp_h = aff_lin_monom_v1(-alpha, 2 * alpha, p, x_l, x_h, x_m)

        vmaj_l = (l_maj0 * x_l + l_maj1 * x2_l) / kap
        vmaj_h = (l_maj0 * x_h + l_maj1 * x2_h) / kap
        if vmaj_l < 0:
            l_at_l = l_maj0 + l_maj1 * x_l
            vmaj_l = l_at_l * x_l / kap
            vmaj_h = l_at_l * x_h / kap
        vmin_l = (lm0 * y_l + lm1 * y2_l) / kap
        vmin_h = (lm0 * y_h + lm1 * y2_h) / kap
        if vmin_l < 0:
            l_at_yl = lm0 + lm1 * y_l
            vmin_l = l_at_yl * y_l / kap
            vmin_h = l_at_yl * y_h / kap

        for (x, y, xn, yn, x2, y2, qxp, vmaj, vmin) in [
            (x_l, y_h, xn_l, yn_h, x2_l, y2_h, qxp_l, vmaj_l, vmin_h),
            (x_h, y_l, xn_h, yn_l, x2_h, y2_l, qxp_h, vmaj_h, vmin_l),
        ]:
            th_maj = theta_grid_v1(x * (Fraction(1) - x), x * x, vmaj, p, n_z)
            g_maj = inner_z_bernstein_v1(c_maj * xn, p, Fraction(0), p, -l_rat * x2, a0, th_maj, n_z) - y * b0
            th_min = theta_grid_v1(y * (Fraction(1) - y), y * y, vmin, p, n_z)
            g_min = inner_z_bernstein_v1(c_min * yn, p, Fraction(0), p, -l_rat * y2, a_min, th_min, n_z) - x * b_min_v
            h_term = min(u * qxp + v * b_root * xn for u, v in hull_pn)
            cross = l_rat * (x_m * (Fraction(1) - x_m) + (Fraction(1) - 2 * x_m) * (x - x_m))
            denom = x + (lm0 + lm1 * y) - delta
            if denom <= 0:
                raise ValueError(f"SYM_EX non-positive denominator at segment {si}")
            if g_maj + g_min + h_term + cross < t_val * denom:
                raise ValueError(f"SYM_EX bound failed at n={n} segment {si}")

    if prev_x != Fraction(1):
        raise ValueError("SYM_EX segments do not cover [1/2, 1]")
    return n, n, Fraction(1), t_val


def check_asym_ex_row_v1(row, claims):
    p = require_int_v1(row["p"], "asym.p")
    q = require_int_v1(row["q"], "asym.q")
    h_int = require_int_v1(row["h"], "asym.h")
    k_int = require_int_v1(row["k"], "asym.k")
    n_z = require_int_v1(row["N_z"], "asym.N_z")
    if not (3 <= p <= q and h_int >= 2 and k_int >= 2 and n_z >= 1):
        raise ValueError("Invalid ASYM_EX integer parameters")
    g = parse_rat_v1(row["g"], "asym.g")
    t_val = parse_rat_v1(row["T"], "asym.T")
    k_wt = parse_rat_v1(row["K"], "asym.K")
    xi_r = parse_rat_v1(row["xiR"], "asym.xiR")
    kap_r = parse_rat_v1(row["kapR"], "asym.kapR")
    xi_b = parse_rat_v1(row["xiB"], "asym.xiB")
    kap_b = parse_rat_v1(row["kapB"], "asym.kapB")
    a_r0 = parse_rat_v1(row["A_R0"], "asym.A_R0")
    b_r0 = parse_rat_v1(row["B_R0"], "asym.B_R0")
    a_b0 = parse_rat_v1(row["A_B0"], "asym.A_B0")
    b_b0 = parse_rat_v1(row["B_B0"], "asym.B_B0")
    m_lb = parse_rat_v1(row["m_lb"], "asym.m_lb")
    l_rat = parse_rat_v1(row["l"], "asym.l")
    lr_p = check_pw_l_params_v1(row["L_R"], "asym.L_R")
    lb_p = check_pw_l_params_v1(row["L_B"], "asym.L_B")

    if g <= 0 or t_val <= 0 or k_wt <= 0 or kap_r <= 0 or kap_b <= 0 or m_lb < 0 or l_rat > 0:
        raise ValueError("ASYM_EX parameter sign error")
    if q * t_val * (h_int ** (p - 1)) > p or t_val * (k_int ** (q - 1)) > g:
        raise ValueError("ASYM_EX degree bound violated")
    if not (0 < xi_r < p - 2) or not (0 < xi_b < g * k_wt * (q - 2)):
        raise ValueError("ASYM_EX xi reservation out of range")

    u_r = Fraction(p, q)
    c_val = Fraction(p - 1, p)
    f_val = Fraction(q - 1, q)
    d_r = Fraction(h_int - 1, h_int * p)
    d_b = Fraction(k_int - 1, k_int * q)
    d_rp = d_r + (Fraction(1) - u_r) * m_lb
    r_rem_r = Fraction(p - 2) - xi_r
    b_rem_b = g * k_wt * (q - 2) - xi_b

    hull_11 = hull_vertices_v1(claims, p - 1, q - 1)
    hull_1q = hull_vertices_v1(claims, p - 1, q)
    hull_q1 = hull_vertices_v1(claims, p, q - 1)
    check_global_tangent_v1(hull_11, xi_r, p - 1, g * k_wt * kap_r, q - 1, a_r0, b_r0)
    check_global_tangent_v1(hull_11, kap_b, p - 1, xi_b, q - 1, a_b0, b_b0)

    kinks = [Fraction(1, 2)]
    if lr_p[1] > 0:
        xk = Fraction(1, 2) - (lr_p[0] - lr_p[3]) / lr_p[1]
        if 0 < xk < 1:
            kinks.append(xk)
    if lb_p[1] > 0:
        yk = Fraction(1, 2) - (lb_p[0] - lb_p[3]) / lb_p[1]
        if 0 < Fraction(1) - yk < 1:
            kinks.append(Fraction(1) - yk)

    def h1_fn(x):
        return (Fraction(1) - x - d_rp + eval_pw_l_v1(lr_p, x)) / u_r

    def h2_fn(x):
        return k_wt * (x - d_b + eval_pw_l_v1(lb_p, Fraction(1) - x))

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("ASYM_EX empty segments")
    prev_x = Fraction(0)
    prev_bb = Fraction(0)
    prev_br = Fraction(1)
    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 6:
            raise ValueError(f"ASYM_EX malformed segment {si}")
        x_l = parse_rat_v1(seg[0], f"asym.seg[{si}].xL")
        x_h = parse_rat_v1(seg[1], f"asym.seg[{si}].xH")
        b_r = parse_rat_v1(seg[2], f"asym.seg[{si}].bR")
        b_b = parse_rat_v1(seg[3], f"asym.seg[{si}].bB")
        beta_b = parse_rat_v1(seg[4], f"asym.seg[{si}].betaB")
        beta_r = parse_rat_v1(seg[5], f"asym.seg[{si}].betaR")
        if x_l != prev_x or x_h <= x_l or x_h > 1:
            raise ValueError(f"ASYM_EX segment partition broken at {si}")
        for kn in kinks:
            if x_l < kn < x_h:
                raise ValueError(f"ASYM_EX kink {kn} inside segment {si}")
        if not (0 <= b_r <= f_val and 0 <= b_b <= c_val):
            raise ValueError(f"ASYM_EX bR/bB out of range at {si}")
        if not (prev_bb <= beta_b <= 1 and 0 <= beta_r <= prev_br):
            raise ValueError(f"ASYM_EX taper monotonicity violated at {si}")
        prev_x = x_h
        prev_bb = beta_b
        prev_br = beta_r

        diff_l = h1_fn(x_l) - h2_fn(x_l)
        diff_h = h1_fn(x_h) - h2_fn(x_h)
        if diff_l * diff_h < 0:
            raise ValueError(f"ASYM_EX H1=H2 crossing inside segment {si}")

        x_m = (x_l + x_h) / 2
        y_l = Fraction(1) - x_h
        y_h = Fraction(1) - x_l
        y_m = Fraction(1) - x_m

        ab_s = (beta_b ** (q - 2)) * a_b0
        bb_s = (beta_b ** (q - 1)) * b_b0
        ar_s = (beta_r ** (q - 2)) * a_r0
        br_s = (beta_r ** (q - 1)) * b_r0

        lr_l = eval_pw_l_v1(lr_p, x_l)
        lr_h = eval_pw_l_v1(lr_p, x_h)
        lr1 = (lr_h - lr_l) / (x_h - x_l)
        lr0 = lr_l - lr1 * x_l
        lb_h = eval_pw_l_v1(lb_p, y_h)
        lb_l = eval_pw_l_v1(lb_p, y_l)
        lb1 = (lb_h - lb_l) / (y_h - y_l)
        lb0 = lb_l - lb1 * y_l
        if lr1 < 0 or lb1 < 0:
            raise ValueError("ASYM_EX negative L slope on segment")

        h_l = max(h1_fn(x_l), h2_fn(x_l))
        h_h = max(h1_fn(x_h), h2_fn(x_h))
        if h_l <= 0 or h_h <= 0 or h_l < m_lb or h_h < m_lb:
            raise ValueError(f"ASYM_EX H(x) below m_lb or non-positive at {si}")

        qr_l = u_r * h_l - (y_h - d_rp + lr_l)
        qr_h = u_r * h_h - (y_l - d_rp + lr_h)
        qb_l = h_l - k_wt * (x_l - d_b + lb_h)
        qb_h = h_h - k_wt * (x_h - d_b + lb_l)
        if qr_l < 0 or qr_h < 0 or qb_l < 0 or qb_h < 0:
            raise ValueError("ASYM_EX negative slack Q_R/Q_B")
        qr1 = (qr_h - qr_l) / (x_h - x_l)
        qr0 = qr_l - qr1 * x_l
        qb1_y = (qb_l - qb_h) / (y_h - y_l)
        qb0_y = qb_h - qb1_y * y_l

        xp_l, xp_h = aff_monom_v1(p, x_l, x_h, x_m)
        xq_l, xq_h = aff_monom_v1(q, x_l, x_h, x_m)
        yp_l, yp_h = aff_monom_v1(p, y_l, y_h, y_m)
        yq_l, yq_h = aff_monom_v1(q, y_l, y_h, y_m)
        x2_l, x2_h = aff_monom_v1(2, x_l, x_h, x_m)
        y2_l, y2_h = aff_monom_v1(2, y_l, y_h, y_m)
        qrx_l, qrx_h = aff_lin_monom_v1(qr0, qr1, p - 1, x_l, x_h, x_m)
        qby_l, qby_h = aff_lin_monom_v1(qb0_y, qb1_y, q - 1, y_l, y_h, y_m)

        vr_l = (lr0 * x_l + lr1 * x2_l) / kap_b
        vr_h = (lr0 * x_h + lr1 * x2_h) / kap_b
        if vr_l < 0:
            vr_l = lr_l * x_l / kap_b
            vr_h = lr_l * x_h / kap_b
        vb_l = (lb0 * y_l + lb1 * y2_l) / kap_r
        vb_h = (lb0 * y_h + lb1 * y2_h) / kap_r
        if vb_l < 0:
            vb_l = lb_l * y_l / kap_r
            vb_h = lb_l * y_h / kap_r

        for (x, y, xp, xq, yp, yq, x2, y2, qrx, qby, vr, vb, h_ep) in [
            (x_l, y_h, xp_l, xq_l, yp_h, yq_h, x2_l, y2_h, qrx_l, qby_h, vr_l, vb_h, h_l),
            (x_h, y_l, xp_h, xq_h, yp_l, yq_l, x2_h, y2_l, qrx_h, qby_l, vr_h, vb_l, h_h),
        ]:
            thr = theta_grid_v1(x * (Fraction(1) - x), x * x, vr, p - 1, n_z)
            gr = min(
                inner_z_bernstein_v1(
                    r_rem_r * u * xp, p - 1, g * k_wt * (f_val - b_r) * v * xq, q - 1,
                    -l_rat * x2, ab_s, thr, n_z
                )
                for u, v in hull_11
            ) - y * bb_s
            rnr = min(u * qrx + v * g * k_wt * b_r * xq for u, v in hull_1q)

            thb = theta_grid_v1(y * (Fraction(1) - y), y * y, vb, q - 1, n_z)
            gb = min(
                inner_z_bernstein_v1(
                    (c_val - b_b) * u * yp, p - 1, b_rem_b * v * yq, q - 1,
                    -l_rat * y2, ar_s, thb, n_z
                )
                for u, v in hull_11
            ) - x * br_s
            rnb = min(u * b_b * yp + v * g * qby for u, v in hull_q1)

            cross = l_rat * (x_m * (Fraction(1) - x_m) + (Fraction(1) - 2 * x_m) * (x - x_m))
            if gr + rnr + gb + rnb + cross < t_val * h_ep:
                raise ValueError(f"ASYM_EX bound failed at ({p},{q},g={g}) segment {si}")

    if prev_x != Fraction(1):
        raise ValueError("ASYM_EX segments do not cover [0, 1]")
    return p, q, g, t_val


def check_inner_ex7_row_v1(row, c6_val, claims):
    p = require_int_v1(row["p"], "in7.p")
    q = require_int_v1(row["q"], "in7.q")
    h_int = require_int_v1(row["h"], "in7.h")
    k_int = require_int_v1(row["k"], "in7.k")
    n_z = require_int_v1(row["N_z"], "in7.N_z")
    if p != 7 or q != 7 or h_int < 2 or k_int < 2 or n_z < 3 or n_z % 3 != 0:
        raise ValueError("Invalid INNER_EX7 integer parameters")
    g = parse_rat_v1(row["g"], "in7.g")
    t_val = parse_rat_v1(row["T"], "in7.T")
    k_wt = parse_rat_v1(row["K"], "in7.K")
    kap_r = parse_rat_v1(row["kapR"], "in7.kapR")
    kap_b = parse_rat_v1(row["kapB"], "in7.kapB")
    tau_r = parse_rat_v1(row["tauR"], "in7.tauR")
    tau_b = parse_rat_v1(row["tauB"], "in7.tauB")
    a1_r = parse_rat_v1(row["alpha1R"], "in7.alpha1R")
    a1_b = parse_rat_v1(row["alpha1B"], "in7.alpha1B")
    l_rat = parse_rat_v1(row["l"], "in7.l")
    lr_p = check_pw_l_params_v1(row["L_R"], "in7.L_R")
    lb_p = check_pw_l_params_v1(row["L_B"], "in7.L_B")

    if g <= 0 or t_val <= 0 or k_wt <= 0 or kap_r <= 0 or kap_b <= 0 or tau_r <= 0 or tau_b <= 0 or l_rat > 0:
        raise ValueError("INNER_EX7 parameter sign error")
    if not (0 <= a1_r <= 1 and 0 <= a1_b <= 1):
        raise ValueError("INNER_EX7 alpha1 out of [0, 1]")
    if t_val * (h_int ** 6) > 1 or t_val * (k_int ** 6) > g:
        raise ValueError("INNER_EX7 degree bound violated")

    a2_r = Fraction(1) - a1_r
    a2_b = Fraction(1) - a1_b
    d_r = Fraction(h_int - 1, 7 * h_int)
    d_b = Fraction(k_int - 1, 7 * k_int)
    xi_r = g * k_wt * kap_r
    xi_b = kap_b
    ar0 = 6 * xi_r * c6_val * (tau_r ** 5)
    br0 = 5 * xi_r * c6_val * (tau_r ** 6)
    ab0 = 6 * xi_b * c6_val * (tau_b ** 5)
    bb0 = 5 * xi_b * c6_val * (tau_b ** 6)

    hull_57 = hull_vertices_v1(claims, 5, 7)
    hull_75 = hull_vertices_v1(claims, 7, 5)
    hull_67 = hull_vertices_v1(claims, 6, 7)
    hull_76 = hull_vertices_v1(claims, 7, 6)

    kinks = [Fraction(1, 2)]
    if lr_p[1] > 0:
        xk = Fraction(1, 2) - (lr_p[0] - lr_p[3]) / lr_p[1]
        if 0 < xk < 1:
            kinks.append(xk)
    if lb_p[1] > 0:
        yk = Fraction(1, 2) - (lb_p[0] - lb_p[3]) / lb_p[1]
        if 0 < Fraction(1) - yk < 1:
            kinks.append(Fraction(1) - yk)

    def h1_fn(x):
        return (Fraction(1) - x) - d_r + eval_pw_l_v1(lr_p, x)

    def h2_fn(x):
        return k_wt * (x - d_b + eval_pw_l_v1(lb_p, Fraction(1) - x))

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("INNER_EX7 empty segments")
    prev_x = Fraction(0)
    prev_bb = Fraction(0)
    prev_br = Fraction(1)
    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 12:
            raise ValueError(f"INNER_EX7 malformed segment {si}")
        vals = [parse_rat_v1(s, f"in7.seg[{si}][{j}]") for j, s in enumerate(seg)]
        x_l, x_h, beta_b, beta_r, b1_r, b2_r, bet_r, rho_r, b1_b, b2_b, bet_b, rho_b = vals
        if x_l != prev_x or x_h <= x_l or x_h > 1:
            raise ValueError(f"INNER_EX7 segment partition broken at {si}")
        for kn in kinks:
            if x_l < kn < x_h:
                raise ValueError(f"INNER_EX7 kink {kn} inside segment {si}")
        if not (prev_bb <= beta_b <= 1 and 0 <= beta_r <= prev_br):
            raise ValueError(f"INNER_EX7 taper monotonicity violated at {si}")
        prev_x = x_h
        prev_bb = beta_b
        prev_br = beta_r

        diff_l = h1_fn(x_l) - h2_fn(x_l)
        diff_h = h1_fn(x_h) - h2_fn(x_h)
        if diff_l * diff_h < 0:
            raise ValueError(f"INNER_EX7 H1=H2 crossing inside segment {si}")

        x_m = (x_l + x_h) / 2
        y_l = Fraction(1) - x_h
        y_h = Fraction(1) - x_l
        y_m = Fraction(1) - x_m

        if b1_r < 0 or b2_r < 0 or b1_r + b2_r > 1 or b1_b < 0 or b2_b < 0 or b1_b + b2_b > 1:
            raise ValueError(f"INNER_EX7 b1/b2 out of simplex at {si}")
        if not (0 <= bet_r <= Fraction(1, 5) and 0 <= bet_b <= Fraction(1, 5)):
            raise ValueError(f"INNER_EX7 betR/betB out of [0, 1/5] at {si}")
        rem_r6 = 5 * (Fraction(1) - bet_r) - xi_r
        rem_b6 = 5 * g * k_wt * (Fraction(1) - bet_b) - xi_b
        if rem_r6 < 0 or rem_b6 < 0:
            raise ValueError(f"INNER_EX7 insufficient R_6/B_6 budget at {si}")
        if rho_r < 0 or rho_r * (6 * k_int * x_l + 1) > 6 * k_int * x_l:
            raise ValueError(f"INNER_EX7 rhoR exceeds Lemma 9.6 bound at {si}")
        if rho_b < 0 or rho_b * (6 * h_int * y_l + 1) > 6 * h_int * y_l:
            raise ValueError(f"INNER_EX7 rhoB exceeds Lemma 9.6 bound at {si}")

        ab_s = (beta_b ** 5) * ab0
        bb_s = (beta_b ** 6) * bb0
        ar_s = (beta_r ** 5) * ar0
        br_s = (beta_r ** 6) * br0

        lr_l = eval_pw_l_v1(lr_p, x_l)
        lr_h = eval_pw_l_v1(lr_p, x_h)
        lr1 = (lr_h - lr_l) / (x_h - x_l)
        lr0 = lr_l - lr1 * x_l
        lb_h = eval_pw_l_v1(lb_p, y_h)
        lb_l = eval_pw_l_v1(lb_p, y_l)
        lb1 = (lb_h - lb_l) / (y_h - y_l)
        lb0 = lb_l - lb1 * y_l
        if lr1 < 0 or lb1 < 0:
            raise ValueError("INNER_EX7 negative L slope")

        h_l = max(h1_fn(x_l), h2_fn(x_l))
        h_h = max(h1_fn(x_h), h2_fn(x_h))
        if h_l <= 0 or h_h <= 0:
            raise ValueError("INNER_EX7 non-positive H")
        qr_l = h_l - h1_fn(x_l)
        qr_h = h_h - h1_fn(x_h)
        qb_l = h_l - h2_fn(x_l)
        qb_h = h_h - h2_fn(x_h)
        if a2_r * qr_l < bet_r * x_l or a2_r * qr_h < bet_r * x_h:
            raise ValueError(f"INNER_EX7 betR violates a2R*QR >= betR*x at {si}")
        if a2_b * qb_l < k_wt * bet_b * y_h or a2_b * qb_h < k_wt * bet_b * y_l:
            raise ValueError(f"INNER_EX7 betB violates a2B*QB >= K*betB*y at {si}")

        qr1 = (qr_h - qr_l) / (x_h - x_l)
        qr0 = qr_l - qr1 * x_l
        qb1_y = (qb_l - qb_h) / (y_h - y_l)
        qb0_y = qb_h - qb1_y * y_l

        x7_l, x7_h = aff_monom_v1(7, x_l, x_h, x_m)
        y7_l, y7_h = aff_monom_v1(7, y_l, y_h, y_m)
        x2_l, x2_h = aff_monom_v1(2, x_l, x_h, x_m)
        y2_l, y2_h = aff_monom_v1(2, y_l, y_h, y_m)
        qrx6_l, qrx6_h = aff_lin_monom_v1(qr0, qr1, 6, x_l, x_h, x_m)
        qby6_l, qby6_h = aff_lin_monom_v1(qb0_y, qb1_y, 6, y_l, y_h, y_m)
        dqrx6_l, dqrx6_h = aff_lin_monom_v1(a2_r * qr0, a2_r * qr1 - bet_r, 6, x_l, x_h, x_m)
        dqby6_l, dqby6_h = aff_lin_monom_v1(g * a2_b * qb0_y, g * a2_b * qb1_y - g * k_wt * bet_b, 6, y_l, y_h, y_m)

        vr_l = (lr0 * x_l + lr1 * x2_l) / kap_b
        vr_h = (lr0 * x_h + lr1 * x2_h) / kap_b
        if vr_l < 0:
            vr_l = lr_l * x_l / kap_b
            vr_h = lr_l * x_h / kap_b
        vb_l = (lb0 * y_l + lb1 * y2_l) / kap_r
        vb_h = (lb0 * y_h + lb1 * y2_h) / kap_r
        if vb_l < 0:
            vb_l = lb_l * y_l / kap_r
            vb_h = lb_l * y_h / kap_r

        for (x, y, x7, y7, x2, y2, qrx6, qby6, dqrx6, dqby6, vr, vb, h_ep) in [
            (x_l, y_h, x7_l, y7_h, x2_l, y2_h, qrx6_l, qby6_h, dqrx6_l, dqby6_h, vr_l, vb_h, h_l),
            (x_h, y_l, x7_h, y7_l, x2_h, y2_l, qrx6_h, qby6_l, dqrx6_h, dqby6_l, vr_h, vb_l, h_h),
        ]:
            thr = theta_grid_v1(x * (Fraction(1) - x), x * x, vr, 6, n_z)
            gr = inner_t_k7_bernstein_v1(
                c6_val, x7, dqrx6, 6 * bet_r * x7, g * k_wt * Fraction(6, 7) * rho_r * b2_r * x7,
                rem_r6, g * k_wt * Fraction(6, 7) * (Fraction(1) - b1_r - b2_r), g * k_wt * rho_r * b2_r,
                -l_rat * x2, ab_s, thr, hull_57, False, n_z
            ) - y * bb_s
            hr = min(a1_r * qrx6 * u + g * k_wt * Fraction(6, 7) * b1_r * x7 * v for u, v in hull_67)

            thb = theta_grid_v1(y * (Fraction(1) - y), y * y, vb, 6, n_z)
            gb = inner_t_k7_bernstein_v1(
                c6_val, y7, dqby6, 6 * g * k_wt * bet_b * y7, Fraction(6, 7) * rho_b * b2_b * y7,
                rem_b6, Fraction(6, 7) * (Fraction(1) - b1_b - b2_b), rho_b * b2_b,
                -l_rat * y2, ar_s, thb, hull_75, True, n_z
            ) - x * br_s
            hb = min(Fraction(6, 7) * b1_b * y7 * u + g * a1_b * qby6 * v for u, v in hull_76)

            cross = l_rat * (x_m * (Fraction(1) - x_m) + (Fraction(1) - 2 * x_m) * (x - x_m))
            if gr + hr + gb + hb + cross < t_val * h_ep:
                raise ValueError(f"INNER_EX7 bound failed at g={g} segment {si}")

    if prev_x != Fraction(1):
        raise ValueError("INNER_EX7 segments do not cover [0, 1]")
    return 7, 7, g, t_val


def main():
    cert_path = sys.argv[1] if len(sys.argv) > 1 else "c89eg_cert.json"
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)
    if cert.get("schema") != "c89eg_ramsey_k8k9_lb_v1":
        raise ValueError("Unexpected certificate schema")
    if require_int_v1(cert.get("n_flag"), "n_flag") != 7:
        raise ValueError("Expected n_flag == 7")

    c6_val = parse_rat_v1(cert["base_c6"]["bound"], "base_c6.bound")
    if c6_val <= 0 or c6_val > PINHO_C6_MAX:
        raise ValueError("base_c6 exceeds certified [Pin2026r3] bound")
    target_89e = parse_rat_v1(cert["target_89e"], "target_89e")
    target_89g = parse_rat_v1(cert["target_89g"], "target_89g")

    claims = []

    def add_claim_v1(i, j, w, t):
        claims.append((i, j, w, t))
        claims.append((j, i, Fraction(1) / w, t / w))

    # Goodman's theorem: R_3 + B_3 >= 1/4, plus un-asterisked [Pin2026r3] c_6
    add_claim_v1(3, 3, Fraction(1), Fraction(1, 4))
    add_claim_v1(6, 6, Fraction(1), c6_val)

    r_int, b_int, type_tables = build_n7_tables_v1()
    n7_list = cert["flag_n7_certs"]
    if not isinstance(n7_list, list) or not n7_list:
        raise ValueError("Missing flag_n7_certs")
    for nc in n7_list:
        a, b, g, lb = check_n7_cert_v1(nc, r_int, b_int, type_tables)
        add_claim_v1(a, b, g, lb)

    mm_list = cert["moon_moser_certs"]
    if not isinstance(mm_list, list) or not mm_list:
        raise ValueError("Missing moon_moser_certs")
    for mc in mm_list:
        k, l_ord, gamma, lb = check_mm_cert_v1(mc)
        add_claim_v1(k, l_ord, gamma, lb)

    rows = cert["cascade_rows"]
    if not isinstance(rows, list) or not rows:
        raise ValueError("Missing cascade_rows")
    best_c8 = Fraction(0)
    best_c9 = Fraction(0)
    for row in rows:
        kind = row.get("kind")
        if kind == "ORD":
            p, q, g, t_val = check_ord_row_v1(row, claims)
        elif kind == "INNER_EX7":
            p, q, g, t_val = check_inner_ex7_row_v1(row, c6_val, claims)
        elif kind == "ASYM_EX":
            p, q, g, t_val = check_asym_ex_row_v1(row, claims)
        elif kind == "SYM_EX":
            p, q, g, t_val = check_sym_ex_row_v1(row, claims)
        else:
            raise ValueError(f"Unknown cascade row kind: {kind}")
        add_claim_v1(p, q, g, t_val)
        if p == 8 and q == 8 and g == 1 and t_val > best_c8:
            best_c8 = t_val
        if p == 9 and q == 9 and g == 1 and t_val > best_c9:
            best_c9 = t_val

    if best_c8 < target_89e:
        raise ValueError(f"Verified c_8={best_c8} below target_89e={target_89e}")
    if best_c9 < target_89g:
        raise ValueError(f"Verified c_9={best_c9} below target_89g={target_89g}")

    print(
        f"V1 PASS: 1044 N=7 graphs (orbit=2^21), {len(n7_list)} N=7 certs, "
        f"{len(mm_list)} MM certs, {len(rows)} cascade rows | "
        f"c_8 >= {best_c8.numerator}/{best_c8.denominator} | "
        f"c_9 >= {best_c9.numerator}/{best_c9.denominator}"
    )


if __name__ == "__main__":
    main()
