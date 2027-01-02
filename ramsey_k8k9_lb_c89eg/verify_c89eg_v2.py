"""Standalone zero-float, zero-fractions, zero-math pure-integer Verifier V2 for Problems 89e (c_8) and 89g (c_9).
Allowed imports ONLY: itertools, json, sys. Bans float, assert, fractions, math, and '/' (ast.Div).
Uses completely independent algorithms from V1:
  - Pure (num, den) integer-pair arithmetic and binary-search integer roots
  - Matrix-based 1-round degree-signature N=7 enumeration with complement-involution bijection check
  - Direct rank-1 bilinear contraction for N=7 integer-factor Flag Algebra SOS certificates
  - Convex-derivative bisection bracket for ORD rows (no Bernstein)
  - Midpoint-tangent (convex) + secant (concave) + concavity-endpoint bounds for SYM_EX, ASYM_EX, INNER_EX7
"""
import itertools
import json
import sys

PINHO_C6_BOUND_V2 = (8280981029, 250000000000000)
R_SCALE_V2 = 1 << 45
Q_ZERO_V2 = (0, 1)
Q_ONE_V2 = (1, 1)
Q_HALF_V2 = (1, 2)


def exact_int_v2(val, tag):
    if type(val) is not int:
        raise ValueError(f"Expected exact int for {tag}")
    return val


def igcd_v2(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def ilcm_list_v2(nums):
    acc = 1
    for x in nums:
        if x <= 0:
            raise ValueError("Non-positive integer in ilcm")
        acc = (acc // igcd_v2(acc, x)) * x
    return acc


def qnorm_v2(n, d):
    if d == 0:
        raise ValueError("Zero denominator")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return Q_ZERO_V2
    g = igcd_v2(n, d)
    return (n // g, d // g)


def qparse_v2(raw, tag):
    if not isinstance(raw, str):
        raise ValueError(f"Expected string rational for {tag}")
    toks = raw.split("/")
    if len(toks) != 2:
        raise ValueError(f"Malformed rational string for {tag}")
    try:
        n = int(toks[0])
        d = int(toks[1])
    except ValueError as exc:
        raise ValueError(f"Invalid rational integers for {tag}") from exc
    if d <= 0:
        raise ValueError(f"Non-positive denominator for {tag}")
    return qnorm_v2(n, d)


def qadd_v2(x, y):
    return qnorm_v2(x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def qsub_v2(x, y):
    return qnorm_v2(x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def qmul_v2(x, y):
    return qnorm_v2(x[0] * y[0], x[1] * y[1])


def qdiv_v2(x, y):
    if y[0] == 0:
        raise ValueError("Rational division by zero")
    return qnorm_v2(x[0] * y[1], x[1] * y[0])


def qneg_v2(x):
    return (-x[0], x[1])


def qpow_v2(x, e):
    if e < 0:
        raise ValueError("Negative rational exponent")
    return (x[0] ** e, x[1] ** e)


def qlt_v2(x, y):
    return x[0] * y[1] < y[0] * x[1]


def qle_v2(x, y):
    return x[0] * y[1] <= y[0] * x[1]


def qeq_v2(x, y):
    return x[0] * y[1] == y[0] * x[1]


def qmax_v2(x, y):
    return x if qle_v2(y, x) else y


def qmin_v2(x, y):
    return x if qle_v2(x, y) else y


def qmin_seq_v2(seq):
    it = iter(seq)
    best = next(it)
    for item in it:
        if qlt_v2(item, best):
            best = item
    return best


def bin_kroot_v2(val, p):
    if val < 0:
        raise ValueError("Negative integer root radicand")
    if val == 0:
        return 0
    lo = 0
    hi = 1 << ((val.bit_length() + p - 1) // p)
    while hi ** p <= val:
        hi <<= 1
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid ** p <= val:
            lo = mid
        else:
            hi = mid
    if not (lo ** p <= val < (lo + 1) ** p):
        raise RuntimeError("Binary root verification failed")
    return lo


def canon_mat_v2(mat, n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    degs = [sum(mat[i]) for i in range(n)]
    sig = [(degs[i], tuple(sorted(degs[j] for j in range(n) if mat[i][j]))) for i in range(n)]
    groups = {}
    for v in range(n):
        groups.setdefault(sig[v], []).append(v)
    ordered = [groups[k] for k in sorted(groups)]
    best = None
    aut_cnt = 0
    for choice in itertools.product(*(list(itertools.permutations(g)) for g in ordered)):
        perm = [v for blk in choice for v in blk]
        code = 0
        for bit, (i, j) in enumerate(pairs):
            if mat[perm[i]][perm[j]]:
                code |= 1 << bit
        if best is None or code < best:
            best = code
            aut_cnt = 1
        elif code == best:
            aut_cnt += 1
    return best, aut_cnt


def generate_unlabeled_v2(n_target):
    cur = {0: 1}
    for n in range(2, n_target + 1):
        prev_pairs = [(i, j) for i in range(n - 1) for j in range(i + 1, n - 1)]
        nxt = {}
        for code in cur:
            mat = [[0] * n for _ in range(n)]
            for bit, (i, j) in enumerate(prev_pairs):
                if (code >> bit) & 1:
                    mat[i][j] = 1
                    mat[j][i] = 1
            for nb in range(1 << (n - 1)):
                for i in range(n - 1):
                    v = (nb >> i) & 1
                    mat[i][n - 1] = v
                    mat[n - 1][i] = v
                c, a = canon_mat_v2(mat, n)
                if c not in nxt:
                    nxt[c] = a
        cur = nxt
    return sorted(cur.items())


def build_n7_structures_v2():
    g7 = generate_unlabeled_v2(7)
    if len(g7) != 1044:
        raise RuntimeError(f"Expected 1044 graphs on 7 vertices, got {len(g7)}")
    orb_total = 0
    code_set = set()
    for code, aut in g7:
        if 5040 % aut != 0:
            raise RuntimeError("Invalid automorphism size")
        orb_total += 5040 // aut
        code_set.add(code)
    if orb_total != (1 << 21):
        raise RuntimeError(f"Orbit sum check failed: {orb_total}")

    pairs7 = [(i, j) for i in range(7) for j in range(i + 1, 7)]
    mats7 = []
    for code, _ in g7:
        mat = [[0] * 7 for _ in range(7)]
        comp = [[0] * 7 for _ in range(7)]
        for bit, (i, j) in enumerate(pairs7):
            if (code >> bit) & 1:
                mat[i][j] = 1
                mat[j][i] = 1
            else:
                comp[i][j] = 1
                comp[j][i] = 1
        comp_code, _ = canon_mat_v2(comp, 7)
        if comp_code not in code_set:
            raise RuntimeError("Complement closure failed on N=7 graphs")
        mats7.append(mat)

    red_scaled = {}
    blue_scaled = {}
    for k in range(3, 8):
        subs = list(itertools.combinations(range(7), k))
        scale = 2520 // len(subs)
        rs = []
        bs = []
        for mat in mats7:
            nr = 0
            nb = 0
            for sub in subs:
                rok = 1
                bok = 1
                for i in range(k):
                    u = sub[i]
                    for j in range(i + 1, k):
                        if mat[u][sub[j]]:
                            bok = 0
                        else:
                            rok = 0
                nr += rok
                nb += bok
            rs.append(nr * scale)
            bs.append(nb * scale)
        red_scaled[k] = rs
        blue_scaled[k] = bs

    flag_tables = []
    verts = list(range(7))
    for k, m in [(1, 3), (3, 2), (5, 1)]:
        root_types = [c for c, _ in generate_unlabeled_v2(k)]
        f_edges = [(i, j) for i in range(k + m) for j in range(max(i + 1, k), k + m)]
        edge_pos = {e: idx for idx, e in enumerate(f_edges)}
        perm_maps = []
        for perm in itertools.permutations(range(k, k + m)):
            mp = list(range(k)) + list(perm)
            perm_maps.append([edge_pos[(min(mp[i], mp[j]), max(mp[i], mp[j]))] for i, j in f_edges])
        raw_to_fid = [0] * (1 << len(f_edges))
        seen_f = {}
        for raw in range(1 << len(f_edges)):
            best = raw
            for pm in perm_maps:
                code = 0
                for b, tb in enumerate(pm):
                    if (raw >> tb) & 1:
                        code |= 1 << b
                if code < best:
                    best = code
            if best not in seen_f:
                seen_f[best] = len(seen_f)
            raw_to_fid[raw] = seen_f[best]
        nf = len(seen_f)
        root_to_tid = {c: idx for idx, c in enumerate(root_types)}
        r_edges = [(i, j) for i in range(k) for j in range(i + 1, k)]
        splits = []
        for r_tup in itertools.permutations(verts, k):
            rem = [v for v in verts if v not in r_tup]
            for comb in itertools.combinations(rem[1:], m - 1):
                u1 = (rem[0],) + comb
                u2 = tuple(v for v in rem if v not in u1)
                splits.append((r_tup, u1, u2))
        mult = 2520 // len(splits)
        local = [[{} for _ in range(1044)] for _ in range(len(root_types))]
        for gi, mat in enumerate(mats7):
            for r_tup, u1, u2 in splits:
                rmask = 0
                for b, (i, j) in enumerate(r_edges):
                    if mat[r_tup[i]][r_tup[j]]:
                        rmask |= 1 << b
                tid = root_to_tid.get(rmask, -1)
                if tid < 0:
                    continue
                m1 = r_tup + u1
                m2 = r_tup + u2
                raw1 = 0
                raw2 = 0
                for b, (i, j) in enumerate(f_edges):
                    if mat[m1[i]][m1[j]]:
                        raw1 |= 1 << b
                    if mat[m2[i]][m2[j]]:
                        raw2 |= 1 << b
                f1 = raw_to_fid[raw1]
                f2 = raw_to_fid[raw2]
                if f1 > f2:
                    f1, f2 = f2, f1
                dg = local[tid][gi]
                dg[(f1, f2)] = dg.get((f1, f2), 0) + 1
        for tid in range(len(root_types)):
            # Convert each graph's sparse dict to tuple list for fast bilinear contraction
            sparse_g = [list(local[tid][gi].items()) for gi in range(1044)]
            flag_tables.append((nf, mult, sparse_g))
    if len(flag_tables) != 39:
        raise RuntimeError(f"Expected 39 flag types, got {len(flag_tables)}")
    return red_scaled, blue_scaled, flag_tables


def verify_n7_factor_cert_v2(cert, red_scaled, blue_scaled, flag_tables):
    a = exact_int_v2(cert["a"], "n7.a")
    b = exact_int_v2(cert["b"], "n7.b")
    if not (3 <= a <= 7 and 3 <= b <= 7):
        raise ValueError("N=7 orders out of range")
    g = qparse_v2(cert["g"], "n7.g")
    lb = qparse_v2(cert["lb"], "n7.lb")
    if qle_v2(g, Q_ZERO_V2) or qlt_v2(lb, Q_ZERO_V2):
        raise ValueError("Invalid N=7 g or lb")
    s_int = exact_int_v2(cert["S_int"], "n7.S_int")
    if s_int <= 0:
        raise ValueError("Non-positive S_int")
    blocks = cert["blocks"]
    if not isinstance(blocks, list) or len(blocks) != 39:
        raise ValueError("Expected 39 blocks in N=7 cert")

    sos_scaled = [0] * 1044
    for tid, blk in enumerate(blocks):
        if not isinstance(blk, list):
            raise ValueError(f"Block {tid} not list")
        nf, mult, sparse_g = flag_tables[tid]
        if not blk:
            continue
        checked_rows = []
        for row in blk:
            if not isinstance(row, list) or len(row) != nf:
                raise ValueError(f"Block {tid} row size mismatch")
            checked_rows.append([exact_int_v2(v, f"n7.blk[{tid}]") for v in row])
        # Direct rank-1 bilinear contraction (no explicit Gram matrix formed)
        for gi in range(1044):
            entries = sparse_g[gi]
            if not entries:
                continue
            tot = 0
            for rvec in checked_rows:
                rsum = 0
                for (f1, f2), cnt in entries:
                    v1 = rvec[f1]
                    if v1 != 0:
                        v2 = rvec[f2]
                        if v2 != 0:
                            rsum += v1 * v2 * cnt
                tot += rsum
            sos_scaled[gi] += tot * mult

    gn, gd = g
    s2 = s_int * s_int
    ra = red_scaled[a]
    bb = blue_scaled[b]
    min_num = min((gd * ra[gi] + gn * bb[gi]) * s2 - gd * sos_scaled[gi] for gi in range(1044))
    exact_lb = qnorm_v2(min_num, gd * 2520 * s2)
    if qlt_v2(exact_lb, lb):
        raise ValueError(f"N=7 cert ({a},{b}) failed")
    return a, b, g, lb


def mm_poly_val_deriv_v2(l_ord, gamma, p):
    facs = [qsub_v2(Q_ONE_V2, qmul_v2((j, 1), p)) for j in range(1, l_ord)]
    prod = Q_ONE_V2
    for f in facs:
        prod = qmul_v2(prod, f)
    val = qadd_v2(p, qmul_v2(gamma, prod))
    dprod = Q_ZERO_V2
    for i in range(l_ord - 1):
        term = (-(i + 1), 1)
        for j in range(l_ord - 1):
            if j != i:
                term = qmul_v2(term, facs[j])
        dprod = qadd_v2(dprod, term)
    deriv = qadd_v2(Q_ONE_V2, qmul_v2(gamma, dprod))
    return val, deriv


def verify_mm_bracket_v2(mc):
    k = exact_int_v2(mc["k"], "mm.k")
    l_ord = exact_int_v2(mc["l"], "mm.l")
    if k != 2 or not (3 <= l_ord <= 9):
        raise ValueError("Invalid MM orders")
    gamma = qparse_v2(mc["gamma"], "mm.gamma")
    lb = qparse_v2(mc["lb"], "mm.lb")
    p_l = qparse_v2(mc["p_L"], "mm.p_L")
    p_r = qparse_v2(mc["p_R"], "mm.p_R")
    right_end = (1, l_ord - 1)
    if qle_v2(gamma, Q_ZERO_V2) or qlt_v2(lb, Q_ZERO_V2):
        raise ValueError("Invalid MM gamma/lb")
    if not (qle_v2(Q_ZERO_V2, p_l) and qle_v2(p_l, p_r) and qle_v2(p_r, right_end)):
        raise ValueError("Invalid MM bracket ordering")
    fl, dl = mm_poly_val_deriv_v2(l_ord, gamma, p_l)
    fr, dr = mm_poly_val_deriv_v2(l_ord, gamma, p_r)
    if qeq_v2(p_l, p_r):
        if qeq_v2(p_l, Q_ZERO_V2):
            if qlt_v2(dl, Q_ZERO_V2) or qlt_v2(fl, lb):
                raise ValueError("MM left endpoint failed")
        elif qeq_v2(p_r, right_end):
            if qlt_v2(Q_ZERO_V2, dr) or qlt_v2(fr, lb):
                raise ValueError("MM right endpoint failed")
        else:
            if not qeq_v2(dl, Q_ZERO_V2) or qlt_v2(fl, lb):
                raise ValueError("MM interior point failed")
    else:
        if qlt_v2(Q_ZERO_V2, dl) or qlt_v2(dr, Q_ZERO_V2):
            raise ValueError("MM bracket derivatives wrong sign")
        b1 = qadd_v2(fl, qmul_v2(dl, qsub_v2(p_r, p_l)))
        b2 = qadd_v2(fr, qmul_v2(dr, qsub_v2(p_l, p_r)))
        if qlt_v2(qmax_v2(b1, b2), lb):
            raise ValueError("MM tangent lower bound failed")
    return k, l_ord, gamma, lb


def extreme_hull_v2(claims, p, q):
    best_by_w = {}
    for i, j, w, t in claims:
        if i >= p and j >= q:
            if w not in best_by_w or qlt_v2(best_by_w[w], t):
                best_by_w[w] = t
    if not best_by_w:
        raise ValueError(f"Empty hull ({p},{q})")
    items = list(best_by_w.items())
    max_t = items[0][1]
    max_tw = qdiv_v2(items[0][1], items[0][0])
    for w, t in items[1:]:
        if qlt_v2(max_t, t):
            max_t = t
        tw = qdiv_v2(t, w)
        if qlt_v2(max_tw, tw):
            max_tw = tw
    verts = {(max_t, Q_ZERO_V2), (Q_ZERO_V2, max_tw)}
    for w1, t1 in items:
        for w2, t2 in items:
            if qlt_v2(w2, w1):
                b = qdiv_v2(qsub_v2(t1, t2), qsub_v2(w1, w2))
                a = qsub_v2(t1, qmul_v2(w1, b))
                if qlt_v2(Q_ZERO_V2, a) and qlt_v2(Q_ZERO_V2, b):
                    ok = True
                    for x, y in items:
                        if qlt_v2(qadd_v2(a, qmul_v2(x, b)), y):
                            ok = False
                            break
                    if ok:
                        verts.add((a, b))
    return sorted(verts)


def verify_ord_convex_v2(row, claims):
    """Independent convex-derivative bisection check for ORD rows (no Bernstein)."""
    p = exact_int_v2(row["p"], "ord.p")
    q = exact_int_v2(row["q"], "ord.q")
    h = exact_int_v2(row["h"], "ord.h")
    k = exact_int_v2(row["k"], "ord.k")
    g = qparse_v2(row["g"], "ord.g")
    t_val = qparse_v2(row["T"], "ord.T")
    if not (3 <= p <= q and h >= 1 and k >= 1):
        raise ValueError("Invalid ORD integers")
    if qle_v2(g, Q_ZERO_V2) or qle_v2(t_val, Q_ZERO_V2):
        raise ValueError("Non-positive ORD g or T")
    if qlt_v2((p, 1), qmul_v2(qmul_v2((q, 1), t_val), (h ** (p - 1), 1))):
        raise ValueError("ORD red degree condition failed")
    if qlt_v2(g, qmul_v2(t_val, (k ** (q - 1), 1))):
        raise ValueError("ORD blue degree condition failed")

    a = qnorm_v2(h, 1 + (p - 1) * h)
    b = qnorm_v2(k, 1 + (q - 1) * k)
    ar, br = (qmul_v2((p, 1), a), qmul_v2((p - 1, 1), a)) if h > 1 else (Q_ONE_V2, Q_ONE_V2)
    ab, bb = (qmul_v2((q, 1), b), qmul_v2((q - 1, 1), b)) if k > 1 else (Q_ONE_V2, Q_ONE_V2)
    hull_a = extreme_hull_v2(claims, p - 1, q)
    hull_b = extreme_hull_v2(claims, p, q - 1)

    for r, s in hull_a:
        c1 = qmul_v2(ar, r)
        c2 = qmul_v2(qmul_v2(g, bb), s)
        for m, f in hull_b:
            c3 = qmul_v2(br, m)
            c4 = qmul_v2(qmul_v2(g, ab), f)
            # Clear denominator once for fast exact integer evaluation on x = num / 2^shift!
            m0 = ilcm_list_v2([c1[1], c2[1], c3[1], c4[1], t_val[1]])
            i1 = c1[0] * (m0 // c1[1])
            i2 = c2[0] * (m0 // c2[1])
            i3 = c3[0] * (m0 // c3[1])
            i4 = c4[0] * (m0 // c4[1])
            it = t_val[0] * (m0 // t_val[1])

            def eval_f_df(xn, xd):
                yn = xd - xn
                # F(x) * xd^q, F'(x) * xd^{q-1} (note p <= q)
                xd_qp = xd ** (q - p)
                fv = (
                    i1 * (xn ** p) * xd_qp
                    + i2 * (xn ** q)
                    + i3 * (yn ** p) * xd_qp
                    + i4 * (yn ** q)
                    - it * (xd ** q)
                )
                dfv = (
                    p * i1 * (xn ** (p - 1)) * xd_qp
                    + q * i2 * (xn ** (q - 1))
                    - p * i3 * (yn ** (p - 1)) * xd_qp
                    - q * i4 * (yn ** (q - 1))
                )
                return fv, dfv

            f0, d0 = eval_f_df(0, 1)
            f1, d1 = eval_f_df(1, 1)
            if f0 < 0 or f1 < 0:
                raise ValueError("ORD endpoint negative")
            if d0 >= 0 or d1 <= 0:
                continue
            # Strictly convex F on [0,1] with F'(0) < 0 < F'(1): bisect dyadic bracket [lo, hi] / 2^bits!
            lo = 0
            hi = 1
            bits = 0
            certified = False
            for _ in range(44):
                lo <<= 1
                hi <<= 1
                bits += 1
                mid = (lo + hi) >> 1
                xd = 1 << bits
                fm, dm = eval_f_df(mid, xd)
                if dm == 0:
                    if fm >= 0:
                        certified = True
                    break
                if dm < 0:
                    lo = mid
                else:
                    hi = mid
                if bits >= 8:
                    flo, dlo = eval_f_df(lo, xd)
                    fhi, dhi = eval_f_df(hi, xd)
                    # lb1 = F(lo) + F'(lo)*(hi-lo)/xd = (flo + dlo) / xd^q (since hi - lo = 1!)
                    # lb2 = F(hi) + F'(hi)*(lo-hi)/xd = (fhi - dhi) / xd^q!
                    if flo + dlo >= 0 or fhi - dhi >= 0:
                        certified = True
                        break
            if not certified:
                raise ValueError(f"ORD convex bracket failed for ({p},{q})")
    return p, q, g, t_val


def lin_monom_lb_v2(r_exp, xl, xh, xm):
    gm = qpow_v2(xm, r_exp)
    dgm = qmul_v2((r_exp, 1), qpow_v2(xm, r_exp - 1))
    vl = qadd_v2(gm, qmul_v2(dgm, qsub_v2(xl, xm)))
    vh = qadd_v2(gm, qmul_v2(dgm, qsub_v2(xh, xm)))
    if qle_v2(Q_ZERO_V2, vl) and qle_v2(Q_ZERO_V2, vh):
        return vl, vh
    xlr = qpow_v2(xl, r_exp)
    return xlr, xlr


def lin_poly_monom_lb_v2(q0, q1, r_exp, xl, xh, xm):
    fl_val = qadd_v2(q0, qmul_v2(q1, xl))
    fh_val = qadd_v2(q0, qmul_v2(q1, xh))
    if qlt_v2(fl_val, Q_ZERO_V2) or qlt_v2(fh_val, Q_ZERO_V2):
        raise ValueError("Linear factor negative on segment")
    cl = qadd_v2(qmul_v2((r_exp - 1, 1), q0), qmul_v2((r_exp + 1, 1), qmul_v2(q1, xl)))
    ch = qadd_v2(qmul_v2((r_exp - 1, 1), q0), qmul_v2((r_exp + 1, 1), qmul_v2(q1, xh)))
    if qle_v2(Q_ZERO_V2, cl) and qle_v2(Q_ZERO_V2, ch):
        fm = qadd_v2(q0, qmul_v2(q1, xm))
        xmr = qpow_v2(xm, r_exp)
        gm = qmul_v2(fm, xmr)
        dgm = qadd_v2(qmul_v2(q1, xmr), qmul_v2(qmul_v2(fm, (r_exp, 1)), qpow_v2(xm, r_exp - 1)))
        vl = qadd_v2(gm, qmul_v2(dgm, qsub_v2(xl, xm)))
        vh = qadd_v2(gm, qmul_v2(dgm, qsub_v2(xh, xm)))
        if qle_v2(Q_ZERO_V2, vl) and qle_v2(Q_ZERO_V2, vh):
            return vl, vh
    xlr = qpow_v2(xl, r_exp)
    return qmul_v2(xlr, fl_val), qmul_v2(xlr, fh_val)


def theta_floor_grid_v2(u0, u1, v_arg, r_th, n_z):
    if qlt_v2(v_arg, Q_ZERO_V2):
        raise ValueError("Negative V argument in Theta")
    out = []
    for i in range(n_z + 1):
        u_val = qsub_v2(u0, qmul_v2(u1, (i, n_z)))
        if qle_v2(u_val, v_arg):
            out.append((u_val[0] * R_SCALE_V2) // u_val[1])
        elif v_arg[0] == 0:
            out.append(0)
        else:
            prod = qmul_v2(qpow_v2(u_val, r_th - 1), v_arg)
            rad = (prod[0] * (R_SCALE_V2 ** r_th)) // prod[1]
            out.append(bin_kroot_v2(rad, r_th))
    return out


def inner_z_tangent_v2(ap, p_deg, aq, q_deg, b_lin, c_th, th_ints, n_z):
    """Independent midpoint-tangent + concavity-endpoint lower bound (no Bernstein)."""
    if qlt_v2(ap, Q_ZERO_V2) or qlt_v2(aq, Q_ZERO_V2) or qlt_v2(c_th, Q_ZERO_V2):
        raise ValueError("Negative coeff in inner_z")
    d_deg = q_deg
    m0 = ilcm_list_v2([ap[1], aq[1], b_lin[1], c_th[1]])
    n2 = 2 * n_z
    n2_d = n2 ** d_deg
    ap_m = (ap[0] * (m0 // ap[1])) * R_SCALE_V2 * (n2 ** (d_deg - p_deg))
    aq_m = (aq[0] * (m0 // aq[1])) * R_SCALE_V2
    bl_m = (b_lin[0] * (m0 // b_lin[1])) * R_SCALE_V2 * (n2 ** (d_deg - 1))
    ct_m = (c_th[0] * (m0 // c_th[1])) * n2_d
    yv = [bl_m * (2 * i) + ct_m * th_ints[i] for i in range(n_z + 1)]
    best = None
    for i in range(1, n_z + 1):
        um = 2 * i - 1
        ump1 = um ** (p_deg - 1)
        ump = ump1 * um
        umd1 = um ** (d_deg - 1)
        umd = umd1 * um
        pm = ap_m * ump + aq_m * umd
        dpm = p_deg * ap_m * ump1 + d_deg * aq_m * umd1
        vl = pm - dpm + yv[i - 1]
        vh = pm + dpm + yv[i]
        vv = vl if vl < vh else vh
        if best is None or vv < best:
            best = vv
    return qnorm_v2(best, m0 * R_SCALE_V2 * n2_d)


def inner_t_k7_tangent_v2(c6, x7, d_pos, b6_pos, kc_pos, rem_6, y0_v, y1_v, b_lin, c_th, th_ints, hull_57, swap_57, n_z):
    """Independent midpoint-tangent (convex) + secant (concave s^5(1-s) on s>=2/3) bound for INNER_EX7."""
    n2 = 2 * n_z
    xc = qmul_v2(x7, c6)
    hu = [(u, v) if not swap_57 else (v, u) for u, v in hull_57]
    c_uv = [(qmul_v2(d_pos, w1), qmul_v2(b6_pos, w1), qmul_v2(kc_pos, w2)) for w1, w2 in hu]
    xc_y0 = qmul_v2(xc, y0_v)
    xc_y1 = qmul_v2(xc, y1_v)
    xc_rem = qmul_v2(xc, rem_6)
    dens = [xc_y0[1], xc_y1[1], xc_rem[1], b_lin[1], c_th[1]]
    for a1, a2, a3 in c_uv:
        dens.append(a1[1])
        dens.append(a2[1])
        dens.append(a3[1])
    m0 = ilcm_list_v2(dens)
    n2_7 = n2 ** 7
    n2_6 = n2 ** 6

    def scale_v2(q_pair, mul_p):
        return (q_pair[0] * (m0 // q_pair[1])) * R_SCALE_V2 * mul_p

    cy0 = scale_v2(xc_y0, n2)
    cy1 = scale_v2(xc_y1, 1)
    crem = scale_v2(xc_rem, n2)
    cbl = scale_v2(b_lin, n2_6)
    cct = (c_th[0] * (m0 // c_th[1])) * n2_7
    ylin = [cbl * (2 * i) + cct * th_ints[i] for i in range(n_z + 1)]
    uv_i = [(scale_v2(a1, n2 * n2), scale_v2(a2, n2), scale_v2(a3, 1)) for a1, a2, a3 in c_uv]

    n_third = n_z // 3
    best = None
    for i in range(1, n_z + 1):
        t0_u = 2 * (i - 1)
        tm_u = 2 * i - 1
        t1_u = 2 * i
        s1_u = n2 - t1_u
        sm_u = n2 - tm_u
        s0_u = n2 - t0_u
        t0_q = (i - 1, n_z)
        t1_q = (i, n_z)
        tm5 = tm_u ** 5
        tm6 = tm5 * tm_u
        tm7 = tm6 * tm_u
        if qle_v2(qadd_v2(y0_v, qmul_v2(y1_v, t1_q)), rem_6):
            vm = cy0 * tm6 + cy1 * tm7
            dvm = 6 * cy0 * tm5 + 7 * cy1 * tm6
            vl = vm - dvm
            vh = vm + dvm
        elif qle_v2(rem_6, qadd_v2(y0_v, qmul_v2(y1_v, t0_q))):
            vm = crem * tm6
            dvm = 6 * crem * tm5
            vl = vm - dvm
            vh = vm + dvm
        else:
            m_cap = qmin_v2(rem_6, qadd_v2(y0_v, qmul_v2(y1_v, t0_q)))
            ccap = qmul_v2(xc, m_cap)
            ccap_i = (ccap[0] * m0 * R_SCALE_V2 * n2) // ccap[1]
            vm = ccap_i * tm6
            dvm = 6 * ccap_i * tm5
            vl = vm - dvm
            vh = vm + dvm
        if vl < 0 or vh < 0:
            vl = 0
            vh = 0

        sm4 = sm_u ** 4
        sm5 = sm4 * sm_u
        sm6 = sm5 * sm_u
        sm7 = sm6 * sm_u
        f5_0 = sm5 + 5 * sm4
        f5_1 = sm5 - 5 * sm4
        if f5_0 < 0 or f5_1 < 0:
            f5_0 = 0
            f5_1 = 0
        f7_0 = sm7 + 7 * sm6
        f7_1 = sm7 - 7 * sm6
        if f7_0 < 0 or f7_1 < 0:
            f7_0 = 0
            f7_1 = 0
        if i <= n_third:
            f51_0 = (s0_u ** 5) * (n2 - s0_u)
            f51_1 = (s1_u ** 5) * (n2 - s1_u)
        else:
            gm51 = sm5 * (n2 - sm_u)
            dgm51 = 5 * n2 * sm4 - 6 * sm5
            f51_0 = gm51 + dgm51
            f51_1 = gm51 - dgm51
            if f51_0 < 0 or f51_1 < 0:
                f51_0 = 0
                f51_1 = 0

        u0 = min(a1 * f5_0 + a2 * f51_0 + a3 * f7_0 for a1, a2, a3 in uv_i)
        u1 = min(a1 * f5_1 + a2 * f51_1 + a3 * f7_1 for a1, a2, a3 in uv_i)
        val0 = vl + u0 + ylin[i - 1]
        val1 = vh + u1 + ylin[i]
        vv = val0 if val0 < val1 else val1
        if best is None or vv < best:
            best = vv
    return qnorm_v2(best, m0 * R_SCALE_V2 * n2_7)


def verify_global_tangent_v2(hull, cp, p_deg, cq, q_deg, a0, b0):
    if qlt_v2(a0, Q_ZERO_V2) or qlt_v2(b0, Q_ZERO_V2):
        raise ValueError("Negative global tangent parameter")
    for r, s in hull:
        ap = qmul_v2(cp, r)
        aq = qmul_v2(cq, s)
        if ap[0] == 0 and aq[0] == 0:
            if qlt_v2(Q_ZERO_V2, a0) or qlt_v2(b0, Q_ZERO_V2):
                raise ValueError("Global tangent failed on zero vertex")
            continue

        def f_df(t_q):
            tp1 = qpow_v2(t_q, p_deg - 1)
            tq1 = qpow_v2(t_q, q_deg - 1)
            fv = qadd_v2(
                qsub_v2(qadd_v2(qmul_v2(ap, qmul_v2(tp1, t_q)), qmul_v2(aq, qmul_v2(tq1, t_q))), qmul_v2(a0, t_q)),
                b0,
            )
            dfv = qsub_v2(
                qadd_v2(qmul_v2((p_deg, 1), qmul_v2(ap, tp1)), qmul_v2((q_deg, 1), qmul_v2(aq, tq1))),
                a0,
            )
            return fv, dfv

        f0, d0 = f_df(Q_ZERO_V2)
        if qle_v2(Q_ZERO_V2, d0):
            if qlt_v2(f0, Q_ZERO_V2):
                raise ValueError("Global tangent negative at 0")
            continue
        lo = Q_ZERO_V2
        hi = Q_ONE_V2
        while qlt_v2(f_df(hi)[1], Q_ZERO_V2):
            hi = qmul_v2((2, 1), hi)
        for _ in range(44):
            mid = qmul_v2(Q_HALF_V2, qadd_v2(lo, hi))
            if qlt_v2(f_df(mid)[1], Q_ZERO_V2):
                lo = mid
            else:
                hi = mid
        flo, dlo = f_df(lo)
        fhi, dhi = f_df(hi)
        lb1 = qadd_v2(flo, qmul_v2(dlo, qsub_v2(hi, lo)))
        lb2 = qadd_v2(fhi, qmul_v2(dhi, qsub_v2(lo, hi)))
        if qlt_v2(qmax_v2(lb1, lb2), Q_ZERO_V2):
            raise ValueError("Global tangent violated")


def eval_pw_l_v2(params, z):
    m0, s1, s2, fl = params
    dz = qsub_v2(z, Q_HALF_V2)
    t1 = qmax_v2(fl, qadd_v2(m0, qmul_v2(s1, dz)))
    t2 = qmul_v2(s2, qmax_v2(Q_ZERO_V2, dz))
    return qadd_v2(t1, t2)


def parse_pw_l_v2(raw_list, tag):
    if not isinstance(raw_list, list) or len(raw_list) != 4:
        raise ValueError(f"Expected 4 L-params for {tag}")
    m0, s1, s2, fl = [qparse_v2(x, f"{tag}[{i}]") for i, x in enumerate(raw_list)]
    if qle_v2(fl, Q_ZERO_V2) or qlt_v2(m0, fl) or qlt_v2(s1, Q_ZERO_V2) or qlt_v2(qadd_v2(s1, s2), Q_ZERO_V2):
        raise ValueError(f"Invalid L-params for {tag}")
    return (m0, s1, s2, fl)


def verify_sym_ex_v2(row, claims):
    n = exact_int_v2(row["n"], "sym.n")
    h_int = exact_int_v2(row["h"], "sym.h")
    n_z = exact_int_v2(row["N_z"], "sym.N_z")
    if n < 4 or h_int < 2 or n_z < 1:
        raise ValueError("Invalid SYM_EX ints")
    p = n - 1
    f_val = qnorm_v2(p, n)
    delta = qnorm_v2(h_int - 1, h_int * n)
    t_val = qparse_v2(row["T"], "sym.T")
    xi = qparse_v2(row["xi"], "sym.xi")
    kap = qparse_v2(row["kap"], "sym.kap")
    tau0 = qparse_v2(row["tau0"], "sym.tau0")
    l_rat = qparse_v2(row["l"], "sym.l")
    alpha = qparse_v2(row["alpha"], "sym.alpha")
    m0 = qparse_v2(row["m0"], "sym.m0")
    theta = qparse_v2(row["theta"], "sym.theta")
    floor_v = qparse_v2(row["floor"], "sym.floor")

    if qle_v2(t_val, Q_ZERO_V2) or qlt_v2(Q_ONE_V2, qmul_v2(t_val, (h_int ** p, 1))):
        raise ValueError("SYM_EX degree bound violated")
    if not (qlt_v2(Q_ZERO_V2, xi) and qlt_v2(xi, (n - 2, 1))):
        raise ValueError("SYM_EX xi out of bounds")
    if qle_v2(kap, Q_ZERO_V2) or qle_v2(tau0, Q_ZERO_V2) or qlt_v2(Q_ZERO_V2, l_rat):
        raise ValueError("SYM_EX kap/tau0/l out of bounds")
    if not (
        qle_v2(Q_ZERO_V2, alpha) and qle_v2(alpha, Q_ONE_V2)
        and qle_v2(Q_ZERO_V2, theta) and qle_v2(theta, Q_ONE_V2)
        and qlt_v2(Q_ZERO_V2, floor_v) and qle_v2(floor_v, m0)
    ):
        raise ValueError("SYM_EX L-function bounds violated")

    r_rem = qsub_v2((n - 2, 1), xi)
    hull_pp = extreme_hull_v2(claims, p, p)
    hull_pn = extreme_hull_v2(claims, p, n)
    d_hat = qmin_seq_v2(qadd_v2(qmul_v2(xi, u), qmul_v2(kap, v)) for u, v in hull_pp)
    a0 = qmul_v2(qmul_v2((p, 1), d_hat), qpow_v2(tau0, p - 1))
    b0 = qmul_v2(qmul_v2((p - 1, 1), d_hat), qpow_v2(tau0, p))
    c_min = qmin_seq_v2(qadd_v2(qmul_v2(r_rem, u), qmul_v2(f_val, v)) for u, v in hull_pp)

    one_m_a = qsub_v2(Q_ONE_V2, alpha)
    slope_m = qmul_v2(theta, one_m_a)
    if qlt_v2(Q_ZERO_V2, slope_m):
        x_kink = qadd_v2(qdiv_v2(qsub_v2(m0, floor_v), qmul_v2((2, 1), slope_m)), Q_HALF_V2)
    else:
        x_kink = (2, 1)

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("SYM_EX missing segments")
    prev_x = Q_HALF_V2
    prev_beta = Q_ONE_V2
    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 4:
            raise ValueError(f"SYM_EX bad segment {si}")
        xl = qparse_v2(seg[0], f"sym.seg[{si}].xL")
        xh = qparse_v2(seg[1], f"sym.seg[{si}].xH")
        b_root = qparse_v2(seg[2], f"sym.seg[{si}].b")
        beta_min = qparse_v2(seg[3], f"sym.seg[{si}].beta_min")
        if not qeq_v2(xl, prev_x) or qle_v2(xh, xl) or qlt_v2(Q_ONE_V2, xh):
            raise ValueError(f"SYM_EX partition broken at {si}")
        if qlt_v2(xl, x_kink) and qlt_v2(x_kink, xh):
            raise ValueError(f"SYM_EX interior kink at {si}")
        if qlt_v2(b_root, Q_ZERO_V2) or qlt_v2(f_val, b_root):
            raise ValueError(f"SYM_EX b_root invalid at {si}")
        if qlt_v2(beta_min, Q_ZERO_V2) or qlt_v2(prev_beta, beta_min):
            raise ValueError(f"SYM_EX beta_min not monotone nonincreasing at {si}")
        prev_x = xh
        prev_beta = beta_min

        xm = qmul_v2(Q_HALF_V2, qadd_v2(xl, xh))
        yl = qsub_v2(Q_ONE_V2, xh)
        yh = qsub_v2(Q_ONE_V2, xl)
        ym = qsub_v2(Q_ONE_V2, xm)
        a_min = qmul_v2(qpow_v2(beta_min, p - 1), a0)
        b_min_v = qmul_v2(qpow_v2(beta_min, p), b0)

        m_mid = qsub_v2(m0, qmul_v2(slope_m, qsub_v2(qmul_v2((2, 1), xm), Q_ONE_V2)))
        if qle_v2(m_mid, floor_v):
            lm0, lm1 = floor_v, Q_ZERO_V2
        else:
            lm0, lm1 = qsub_v2(m0, slope_m), qmul_v2((2, 1), slope_m)
        lmaj0 = qsub_v2(qadd_v2(lm0, lm1), one_m_a)
        lmaj1 = qsub_v2(qmul_v2((2, 1), one_m_a), lm1)
        if qlt_v2(lmaj1, Q_ZERO_V2) or qlt_v2(lm1, Q_ZERO_V2):
            raise ValueError("SYM_EX negative L slope")

        fb = qsub_v2(f_val, b_root)
        c_maj = qmin_seq_v2(qadd_v2(qmul_v2(r_rem, u), qmul_v2(fb, v)) for u, v in hull_pp)
        xn_l, xn_h = lin_monom_lb_v2(n, xl, xh, xm)
        yn_l, yn_h = lin_monom_lb_v2(n, yl, yh, ym)
        x2_l, x2_h = lin_monom_lb_v2(2, xl, xh, xm)
        y2_l, y2_h = lin_monom_lb_v2(2, yl, yh, ym)
        qxp_l, qxp_h = lin_poly_monom_lb_v2(qneg_v2(alpha), qmul_v2((2, 1), alpha), p, xl, xh, xm)

        vmaj_l = qdiv_v2(qadd_v2(qmul_v2(lmaj0, xl), qmul_v2(lmaj1, x2_l)), kap)
        vmaj_h = qdiv_v2(qadd_v2(qmul_v2(lmaj0, xh), qmul_v2(lmaj1, x2_h)), kap)
        if qlt_v2(vmaj_l, Q_ZERO_V2):
            latl = qadd_v2(lmaj0, qmul_v2(lmaj1, xl))
            vmaj_l = qdiv_v2(qmul_v2(latl, xl), kap)
            vmaj_h = qdiv_v2(qmul_v2(latl, xh), kap)
        vmin_l = qdiv_v2(qadd_v2(qmul_v2(lm0, yl), qmul_v2(lm1, y2_l)), kap)
        vmin_h = qdiv_v2(qadd_v2(qmul_v2(lm0, yh), qmul_v2(lm1, y2_h)), kap)
        if qlt_v2(vmin_l, Q_ZERO_V2):
            latyl = qadd_v2(lm0, qmul_v2(lm1, yl))
            vmin_l = qdiv_v2(qmul_v2(latyl, yl), kap)
            vmin_h = qdiv_v2(qmul_v2(latyl, yh), kap)

        neg_l = qneg_v2(l_rat)
        xm_1mxm = qmul_v2(xm, qsub_v2(Q_ONE_V2, xm))
        slope_cross = qsub_v2(Q_ONE_V2, qmul_v2((2, 1), xm))

        for (x, y, xn, yn, x2, y2, qxp, vmaj, vmin) in [
            (xl, yh, xn_l, yn_h, x2_l, y2_h, qxp_l, vmaj_l, vmin_h),
            (xh, yl, xn_h, yn_l, x2_h, y2_l, qxp_h, vmaj_h, vmin_l),
        ]:
            th_maj = theta_floor_grid_v2(qmul_v2(x, y), qmul_v2(x, x), vmaj, p, n_z)
            gmaj = qsub_v2(
                inner_z_tangent_v2(qmul_v2(c_maj, xn), p, Q_ZERO_V2, p, qmul_v2(neg_l, x2), a0, th_maj, n_z),
                qmul_v2(y, b0),
            )
            th_min = theta_floor_grid_v2(qmul_v2(y, x), qmul_v2(y, y), vmin, p, n_z)
            gmin = qsub_v2(
                inner_z_tangent_v2(qmul_v2(c_min, yn), p, Q_ZERO_V2, p, qmul_v2(neg_l, y2), a_min, th_min, n_z),
                qmul_v2(x, b_min_v),
            )
            bxn = qmul_v2(b_root, xn)
            hterm = qmin_seq_v2(qadd_v2(qmul_v2(u, qxp), qmul_v2(v, bxn)) for u, v in hull_pn)
            cross = qmul_v2(l_rat, qadd_v2(xm_1mxm, qmul_v2(slope_cross, qsub_v2(x, xm))))
            denom = qsub_v2(qadd_v2(x, qadd_v2(lm0, qmul_v2(lm1, y))), delta)
            if qle_v2(denom, Q_ZERO_V2):
                raise ValueError(f"SYM_EX non-positive denom at {si}")
            lhs = qadd_v2(qadd_v2(gmaj, gmin), qadd_v2(hterm, cross))
            if qlt_v2(lhs, qmul_v2(t_val, denom)):
                raise ValueError(f"SYM_EX bound failed n={n} seg={si}")

    if not qeq_v2(prev_x, Q_ONE_V2):
        raise ValueError("SYM_EX incomplete coverage")
    return n, n, Q_ONE_V2, t_val


def verify_asym_ex_v2(row, claims):
    p = exact_int_v2(row["p"], "asym.p")
    q = exact_int_v2(row["q"], "asym.q")
    h_int = exact_int_v2(row["h"], "asym.h")
    k_int = exact_int_v2(row["k"], "asym.k")
    n_z = exact_int_v2(row["N_z"], "asym.N_z")
    if not (3 <= p <= q and h_int >= 2 and k_int >= 2 and n_z >= 1):
        raise ValueError("Invalid ASYM_EX ints")
    g = qparse_v2(row["g"], "asym.g")
    t_val = qparse_v2(row["T"], "asym.T")
    k_wt = qparse_v2(row["K"], "asym.K")
    xi_r = qparse_v2(row["xiR"], "asym.xiR")
    kap_r = qparse_v2(row["kapR"], "asym.kapR")
    xi_b = qparse_v2(row["xiB"], "asym.xiB")
    kap_b = qparse_v2(row["kapB"], "asym.kapB")
    a_r0 = qparse_v2(row["A_R0"], "asym.A_R0")
    b_r0 = qparse_v2(row["B_R0"], "asym.B_R0")
    a_b0 = qparse_v2(row["A_B0"], "asym.A_B0")
    b_b0 = qparse_v2(row["B_B0"], "asym.B_B0")
    m_lb = qparse_v2(row["m_lb"], "asym.m_lb")
    l_rat = qparse_v2(row["l"], "asym.l")
    lr_p = parse_pw_l_v2(row["L_R"], "asym.L_R")
    lb_p = parse_pw_l_v2(row["L_B"], "asym.L_B")

    if (
        qle_v2(g, Q_ZERO_V2) or qle_v2(t_val, Q_ZERO_V2) or qle_v2(k_wt, Q_ZERO_V2)
        or qle_v2(kap_r, Q_ZERO_V2) or qle_v2(kap_b, Q_ZERO_V2)
        or qlt_v2(m_lb, Q_ZERO_V2) or qlt_v2(Q_ZERO_V2, l_rat)
    ):
        raise ValueError("ASYM_EX sign error")
    if qlt_v2((p, 1), qmul_v2(qmul_v2((q, 1), t_val), (h_int ** (p - 1), 1))):
        raise ValueError("ASYM_EX red degree bound failed")
    if qlt_v2(g, qmul_v2(t_val, (k_int ** (q - 1), 1))):
        raise ValueError("ASYM_EX blue degree bound failed")
    gk = qmul_v2(g, k_wt)
    if not (qlt_v2(Q_ZERO_V2, xi_r) and qlt_v2(xi_r, (p - 2, 1))):
        raise ValueError("ASYM_EX xiR invalid")
    if not (qlt_v2(Q_ZERO_V2, xi_b) and qlt_v2(xi_b, qmul_v2(gk, (q - 2, 1)))):
        raise ValueError("ASYM_EX xiB invalid")

    u_r = qnorm_v2(p, q)
    c_val = qnorm_v2(p - 1, p)
    f_val = qnorm_v2(q - 1, q)
    d_r = qnorm_v2(h_int - 1, h_int * p)
    d_b = qnorm_v2(k_int - 1, k_int * q)
    d_rp = qadd_v2(d_r, qmul_v2(qsub_v2(Q_ONE_V2, u_r), m_lb))
    r_rem_r = qsub_v2((p - 2, 1), xi_r)
    b_rem_b = qsub_v2(qmul_v2(gk, (q - 2, 1)), xi_b)

    hull_11 = extreme_hull_v2(claims, p - 1, q - 1)
    hull_1q = extreme_hull_v2(claims, p - 1, q)
    hull_q1 = extreme_hull_v2(claims, p, q - 1)
    verify_global_tangent_v2(hull_11, xi_r, p - 1, qmul_v2(gk, kap_r), q - 1, a_r0, b_r0)
    verify_global_tangent_v2(hull_11, kap_b, p - 1, xi_b, q - 1, a_b0, b_b0)

    kinks = [Q_HALF_V2]
    if qlt_v2(Q_ZERO_V2, lr_p[1]):
        xk = qsub_v2(Q_HALF_V2, qdiv_v2(qsub_v2(lr_p[0], lr_p[3]), lr_p[1]))
        if qlt_v2(Q_ZERO_V2, xk) and qlt_v2(xk, Q_ONE_V2):
            kinks.append(xk)
    if qlt_v2(Q_ZERO_V2, lb_p[1]):
        yk = qsub_v2(Q_HALF_V2, qdiv_v2(qsub_v2(lb_p[0], lb_p[3]), lb_p[1]))
        xkb = qsub_v2(Q_ONE_V2, yk)
        if qlt_v2(Q_ZERO_V2, xkb) and qlt_v2(xkb, Q_ONE_V2):
            kinks.append(xkb)

    def h1_q(x):
        return qdiv_v2(qadd_v2(qsub_v2(qsub_v2(Q_ONE_V2, x), d_rp), eval_pw_l_v2(lr_p, x)), u_r)

    def h2_q(x):
        return qmul_v2(k_wt, qadd_v2(qsub_v2(x, d_b), eval_pw_l_v2(lb_p, qsub_v2(Q_ONE_V2, x))))

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("ASYM_EX empty segments")
    prev_x = Q_ZERO_V2
    prev_bb = Q_ZERO_V2
    prev_br = Q_ONE_V2
    neg_l = qneg_v2(l_rat)

    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 6:
            raise ValueError(f"ASYM_EX bad segment {si}")
        xl = qparse_v2(seg[0], f"asym.seg[{si}].xL")
        xh = qparse_v2(seg[1], f"asym.seg[{si}].xH")
        br = qparse_v2(seg[2], f"asym.seg[{si}].bR")
        bb = qparse_v2(seg[3], f"asym.seg[{si}].bB")
        beta_b = qparse_v2(seg[4], f"asym.seg[{si}].betaB")
        beta_r = qparse_v2(seg[5], f"asym.seg[{si}].betaR")
        if not qeq_v2(xl, prev_x) or qle_v2(xh, xl) or qlt_v2(Q_ONE_V2, xh):
            raise ValueError(f"ASYM_EX partition broken at {si}")
        for kn in kinks:
            if qlt_v2(xl, kn) and qlt_v2(kn, xh):
                raise ValueError(f"ASYM_EX interior kink at {si}")
        if qlt_v2(br, Q_ZERO_V2) or qlt_v2(f_val, br) or qlt_v2(bb, Q_ZERO_V2) or qlt_v2(c_val, bb):
            raise ValueError(f"ASYM_EX bR/bB invalid at {si}")
        if qlt_v2(beta_b, prev_bb) or qlt_v2(Q_ONE_V2, beta_b) or qlt_v2(beta_r, Q_ZERO_V2) or qlt_v2(prev_br, beta_r):
            raise ValueError(f"ASYM_EX taper monotonicity failed at {si}")
        prev_x = xh
        prev_bb = beta_b
        prev_br = beta_r

        h1l, h2l = h1_q(xl), h2_q(xl)
        h1h, h2h = h1_q(xh), h2_q(xh)
        dl = qsub_v2(h1l, h2l)
        dh = qsub_v2(h1h, h2h)
        if dl[0] * dh[0] < 0:
            raise ValueError(f"ASYM_EX interior H1=H2 crossing at {si}")

        xm = qmul_v2(Q_HALF_V2, qadd_v2(xl, xh))
        yl = qsub_v2(Q_ONE_V2, xh)
        yh = qsub_v2(Q_ONE_V2, xl)
        ym = qsub_v2(Q_ONE_V2, xm)
        dx = qsub_v2(xh, xl)

        ab_s = qmul_v2(qpow_v2(beta_b, q - 2), a_b0)
        bb_s = qmul_v2(qpow_v2(beta_b, q - 1), b_b0)
        ar_s = qmul_v2(qpow_v2(beta_r, q - 2), a_r0)
        br_s = qmul_v2(qpow_v2(beta_r, q - 1), b_r0)

        lr_l = eval_pw_l_v2(lr_p, xl)
        lr_h = eval_pw_l_v2(lr_p, xh)
        lr1 = qdiv_v2(qsub_v2(lr_h, lr_l), dx)
        lr0 = qsub_v2(lr_l, qmul_v2(lr1, xl))
        lb_h = eval_pw_l_v2(lb_p, yh)
        lb_l = eval_pw_l_v2(lb_p, yl)
        lb1 = qdiv_v2(qsub_v2(lb_h, lb_l), dx)
        lb0 = qsub_v2(lb_l, qmul_v2(lb1, yl))
        if qlt_v2(lr1, Q_ZERO_V2) or qlt_v2(lb1, Q_ZERO_V2):
            raise ValueError("ASYM_EX negative L slope")

        hl = qmax_v2(h1l, h2l)
        hh = qmax_v2(h1h, h2h)
        if qle_v2(hl, Q_ZERO_V2) or qle_v2(hh, Q_ZERO_V2) or qlt_v2(hl, m_lb) or qlt_v2(hh, m_lb):
            raise ValueError(f"ASYM_EX H below m_lb at {si}")

        qr_l = qsub_v2(qmul_v2(u_r, hl), qadd_v2(qsub_v2(yh, d_rp), lr_l))
        qr_h = qsub_v2(qmul_v2(u_r, hh), qadd_v2(qsub_v2(yl, d_rp), lr_h))
        qb_l = qsub_v2(hl, qmul_v2(k_wt, qadd_v2(qsub_v2(xl, d_b), lb_h)))
        qb_h = qsub_v2(hh, qmul_v2(k_wt, qadd_v2(qsub_v2(xh, d_b), lb_l)))
        if qlt_v2(qr_l, Q_ZERO_V2) or qlt_v2(qr_h, Q_ZERO_V2) or qlt_v2(qb_l, Q_ZERO_V2) or qlt_v2(qb_h, Q_ZERO_V2):
            raise ValueError("ASYM_EX negative Q")
        qr1 = qdiv_v2(qsub_v2(qr_h, qr_l), dx)
        qr0 = qsub_v2(qr_l, qmul_v2(qr1, xl))
        qb1_y = qdiv_v2(qsub_v2(qb_l, qb_h), dx)
        qb0_y = qsub_v2(qb_h, qmul_v2(qb1_y, yl))

        xp_l, xp_h = lin_monom_lb_v2(p, xl, xh, xm)
        xq_l, xq_h = lin_monom_lb_v2(q, xl, xh, xm)
        yp_l, yp_h = lin_monom_lb_v2(p, yl, yh, ym)
        yq_l, yq_h = lin_monom_lb_v2(q, yl, yh, ym)
        x2_l, x2_h = lin_monom_lb_v2(2, xl, xh, xm)
        y2_l, y2_h = lin_monom_lb_v2(2, yl, yh, ym)
        qrx_l, qrx_h = lin_poly_monom_lb_v2(qr0, qr1, p - 1, xl, xh, xm)
        qby_l, qby_h = lin_poly_monom_lb_v2(qb0_y, qb1_y, q - 1, yl, yh, ym)

        vr_l = qdiv_v2(qadd_v2(qmul_v2(lr0, xl), qmul_v2(lr1, x2_l)), kap_b)
        vr_h = qdiv_v2(qadd_v2(qmul_v2(lr0, xh), qmul_v2(lr1, x2_h)), kap_b)
        if qlt_v2(vr_l, Q_ZERO_V2):
            vr_l = qdiv_v2(qmul_v2(lr_l, xl), kap_b)
            vr_h = qdiv_v2(qmul_v2(lr_l, xh), kap_b)
        vb_l = qdiv_v2(qadd_v2(qmul_v2(lb0, yl), qmul_v2(lb1, y2_l)), kap_r)
        vb_h = qdiv_v2(qadd_v2(qmul_v2(lb0, yh), qmul_v2(lb1, y2_h)), kap_r)
        if qlt_v2(vb_l, Q_ZERO_V2):
            vb_l = qdiv_v2(qmul_v2(lb_l, yl), kap_r)
            vb_h = qdiv_v2(qmul_v2(lb_l, yh), kap_r)

        gk_fbr = qmul_v2(gk, qsub_v2(f_val, br))
        gk_br = qmul_v2(gk, br)
        c_m_bb = qsub_v2(c_val, bb)
        xm_1mxm = qmul_v2(xm, qsub_v2(Q_ONE_V2, xm))
        sl_cr = qsub_v2(Q_ONE_V2, qmul_v2((2, 1), xm))

        for (x, y, xp, xq, yp, yq, x2, y2, qrx, qby, vr, vb, hep) in [
            (xl, yh, xp_l, xq_l, yp_h, yq_h, x2_l, y2_h, qrx_l, qby_h, vr_l, vb_h, hl),
            (xh, yl, xp_h, xq_h, yp_l, yq_l, x2_h, y2_l, qrx_h, qby_l, vr_h, vb_l, hh),
        ]:
            thr = theta_floor_grid_v2(qmul_v2(x, y), qmul_v2(x, x), vr, p - 1, n_z)
            gr = qsub_v2(
                qmin_seq_v2(
                    inner_z_tangent_v2(
                        qmul_v2(qmul_v2(r_rem_r, u), xp), p - 1,
                        qmul_v2(qmul_v2(gk_fbr, v), xq), q - 1,
                        qmul_v2(neg_l, x2), ab_s, thr, n_z
                    )
                    for u, v in hull_11
                ),
                qmul_v2(y, bb_s),
            )
            gk_br_xq = qmul_v2(gk_br, xq)
            rnr = qmin_seq_v2(qadd_v2(qmul_v2(u, qrx), qmul_v2(v, gk_br_xq)) for u, v in hull_1q)

            thb = theta_floor_grid_v2(qmul_v2(y, x), qmul_v2(y, y), vb, q - 1, n_z)
            gb = qsub_v2(
                qmin_seq_v2(
                    inner_z_tangent_v2(
                        qmul_v2(qmul_v2(c_m_bb, u), yp), p - 1,
                        qmul_v2(qmul_v2(b_rem_b, v), yq), q - 1,
                        qmul_v2(neg_l, y2), ar_s, thb, n_z
                    )
                    for u, v in hull_11
                ),
                qmul_v2(x, br_s),
            )
            bb_yp = qmul_v2(bb, yp)
            g_qby = qmul_v2(g, qby)
            rnb = qmin_seq_v2(qadd_v2(qmul_v2(u, bb_yp), qmul_v2(v, g_qby)) for u, v in hull_q1)

            cross = qmul_v2(l_rat, qadd_v2(xm_1mxm, qmul_v2(sl_cr, qsub_v2(x, xm))))
            lhs = qadd_v2(qadd_v2(qadd_v2(gr, rnr), qadd_v2(gb, rnb)), cross)
            if qlt_v2(lhs, qmul_v2(t_val, hep)):
                raise ValueError(f"ASYM_EX bound failed ({p},{q}) seg={si}")

    if not qeq_v2(prev_x, Q_ONE_V2):
        raise ValueError("ASYM_EX incomplete coverage")
    return p, q, g, t_val


def verify_inner_ex7_v2(row, c6_val, claims):
    p = exact_int_v2(row["p"], "in7.p")
    q = exact_int_v2(row["q"], "in7.q")
    h_int = exact_int_v2(row["h"], "in7.h")
    k_int = exact_int_v2(row["k"], "in7.k")
    n_z = exact_int_v2(row["N_z"], "in7.N_z")
    if p != 7 or q != 7 or h_int < 2 or k_int < 2 or n_z < 3 or n_z % 3 != 0:
        raise ValueError("Invalid INNER_EX7 ints")
    g = qparse_v2(row["g"], "in7.g")
    t_val = qparse_v2(row["T"], "in7.T")
    k_wt = qparse_v2(row["K"], "in7.K")
    kap_r = qparse_v2(row["kapR"], "in7.kapR")
    kap_b = qparse_v2(row["kapB"], "in7.kapB")
    tau_r = qparse_v2(row["tauR"], "in7.tauR")
    tau_b = qparse_v2(row["tauB"], "in7.tauB")
    a1_r = qparse_v2(row["alpha1R"], "in7.alpha1R")
    a1_b = qparse_v2(row["alpha1B"], "in7.alpha1B")
    l_rat = qparse_v2(row["l"], "in7.l")
    lr_p = parse_pw_l_v2(row["L_R"], "in7.L_R")
    lb_p = parse_pw_l_v2(row["L_B"], "in7.L_B")

    if (
        qle_v2(g, Q_ZERO_V2) or qle_v2(t_val, Q_ZERO_V2) or qle_v2(k_wt, Q_ZERO_V2)
        or qle_v2(kap_r, Q_ZERO_V2) or qle_v2(kap_b, Q_ZERO_V2)
        or qle_v2(tau_r, Q_ZERO_V2) or qle_v2(tau_b, Q_ZERO_V2)
        or qlt_v2(Q_ZERO_V2, l_rat)
    ):
        raise ValueError("INNER_EX7 sign error")
    if not (qle_v2(Q_ZERO_V2, a1_r) and qle_v2(a1_r, Q_ONE_V2) and qle_v2(Q_ZERO_V2, a1_b) and qle_v2(a1_b, Q_ONE_V2)):
        raise ValueError("INNER_EX7 alpha1 invalid")
    if qlt_v2(Q_ONE_V2, qmul_v2(t_val, (h_int ** 6, 1))) or qlt_v2(g, qmul_v2(t_val, (k_int ** 6, 1))):
        raise ValueError("INNER_EX7 degree bound failed")

    a2_r = qsub_v2(Q_ONE_V2, a1_r)
    a2_b = qsub_v2(Q_ONE_V2, a1_b)
    d_r = qnorm_v2(h_int - 1, 7 * h_int)
    d_b = qnorm_v2(k_int - 1, 7 * k_int)
    gk = qmul_v2(g, k_wt)
    xi_r = qmul_v2(gk, kap_r)
    xi_b = kap_b
    ar0 = qmul_v2(qmul_v2((6, 1), qmul_v2(xi_r, c6_val)), qpow_v2(tau_r, 5))
    br0 = qmul_v2(qmul_v2((5, 1), qmul_v2(xi_r, c6_val)), qpow_v2(tau_r, 6))
    ab0 = qmul_v2(qmul_v2((6, 1), qmul_v2(xi_b, c6_val)), qpow_v2(tau_b, 5))
    bb0 = qmul_v2(qmul_v2((5, 1), qmul_v2(xi_b, c6_val)), qpow_v2(tau_b, 6))

    hull_57 = extreme_hull_v2(claims, 5, 7)
    hull_75 = extreme_hull_v2(claims, 7, 5)
    hull_67 = extreme_hull_v2(claims, 6, 7)
    hull_76 = extreme_hull_v2(claims, 7, 6)

    kinks = [Q_HALF_V2]
    if qlt_v2(Q_ZERO_V2, lr_p[1]):
        xk = qsub_v2(Q_HALF_V2, qdiv_v2(qsub_v2(lr_p[0], lr_p[3]), lr_p[1]))
        if qlt_v2(Q_ZERO_V2, xk) and qlt_v2(xk, Q_ONE_V2):
            kinks.append(xk)
    if qlt_v2(Q_ZERO_V2, lb_p[1]):
        yk = qsub_v2(Q_HALF_V2, qdiv_v2(qsub_v2(lb_p[0], lb_p[3]), lb_p[1]))
        xkb = qsub_v2(Q_ONE_V2, yk)
        if qlt_v2(Q_ZERO_V2, xkb) and qlt_v2(xkb, Q_ONE_V2):
            kinks.append(xkb)

    def h1_q(x):
        return qadd_v2(qsub_v2(qsub_v2(Q_ONE_V2, x), d_r), eval_pw_l_v2(lr_p, x))

    def h2_q(x):
        return qmul_v2(k_wt, qadd_v2(qsub_v2(x, d_b), eval_pw_l_v2(lb_p, qsub_v2(Q_ONE_V2, x))))

    segs = row["segments"]
    if not isinstance(segs, list) or not segs:
        raise ValueError("INNER_EX7 empty segments")
    prev_x = Q_ZERO_V2
    prev_bb = Q_ZERO_V2
    prev_br = Q_ONE_V2
    neg_l = qneg_v2(l_rat)
    q67 = (6, 7)
    q15 = (1, 5)

    for si, seg in enumerate(segs):
        if not isinstance(seg, list) or len(seg) != 12:
            raise ValueError(f"INNER_EX7 bad segment {si}")
        vals = [qparse_v2(s, f"in7.seg[{si}][{j}]") for j, s in enumerate(seg)]
        xl, xh, beta_b, beta_r, b1_r, b2_r, bet_r, rho_r, b1_b, b2_b, bet_b, rho_b = vals
        if not qeq_v2(xl, prev_x) or qle_v2(xh, xl) or qlt_v2(Q_ONE_V2, xh):
            raise ValueError(f"INNER_EX7 partition broken at {si}")
        for kn in kinks:
            if qlt_v2(xl, kn) and qlt_v2(kn, xh):
                raise ValueError(f"INNER_EX7 interior kink at {si}")
        if qlt_v2(beta_b, prev_bb) or qlt_v2(Q_ONE_V2, beta_b) or qlt_v2(beta_r, Q_ZERO_V2) or qlt_v2(prev_br, beta_r):
            raise ValueError(f"INNER_EX7 taper monotonicity violated at {si}")
        prev_x = xh
        prev_bb = beta_b
        prev_br = beta_r

        h1l, h2l = h1_q(xl), h2_q(xl)
        h1h, h2h = h1_q(xh), h2_q(xh)
        if qsub_v2(h1l, h2l)[0] * qsub_v2(h1h, h2h)[0] < 0:
            raise ValueError(f"INNER_EX7 interior crossing at {si}")

        xm = qmul_v2(Q_HALF_V2, qadd_v2(xl, xh))
        yl = qsub_v2(Q_ONE_V2, xh)
        yh = qsub_v2(Q_ONE_V2, xl)
        ym = qsub_v2(Q_ONE_V2, xm)
        dx = qsub_v2(xh, xl)

        if (
            qlt_v2(b1_r, Q_ZERO_V2) or qlt_v2(b2_r, Q_ZERO_V2) or qlt_v2(Q_ONE_V2, qadd_v2(b1_r, b2_r))
            or qlt_v2(b1_b, Q_ZERO_V2) or qlt_v2(b2_b, Q_ZERO_V2) or qlt_v2(Q_ONE_V2, qadd_v2(b1_b, b2_b))
        ):
            raise ValueError(f"INNER_EX7 b1/b2 invalid at {si}")
        if qlt_v2(bet_r, Q_ZERO_V2) or qlt_v2(q15, bet_r) or qlt_v2(bet_b, Q_ZERO_V2) or qlt_v2(q15, bet_b):
            raise ValueError(f"INNER_EX7 betR/betB invalid at {si}")
        rem_r6 = qsub_v2(qmul_v2((5, 1), qsub_v2(Q_ONE_V2, bet_r)), xi_r)
        rem_b6 = qsub_v2(qmul_v2(qmul_v2((5, 1), gk), qsub_v2(Q_ONE_V2, bet_b)), xi_b)
        if qlt_v2(rem_r6, Q_ZERO_V2) or qlt_v2(rem_b6, Q_ZERO_V2):
            raise ValueError(f"INNER_EX7 negative R6/B6 reserve at {si}")

        r_num = qmul_v2((6 * k_int, 1), xl)
        if qlt_v2(rho_r, Q_ZERO_V2) or qlt_v2(r_num, qmul_v2(rho_r, qadd_v2(r_num, Q_ONE_V2))):
            raise ValueError(f"INNER_EX7 rhoR invalid at {si}")
        b_num = qmul_v2((6 * h_int, 1), yl)
        if qlt_v2(rho_b, Q_ZERO_V2) or qlt_v2(b_num, qmul_v2(rho_b, qadd_v2(b_num, Q_ONE_V2))):
            raise ValueError(f"INNER_EX7 rhoB invalid at {si}")

        ab_s = qmul_v2(qpow_v2(beta_b, 5), ab0)
        bb_s = qmul_v2(qpow_v2(beta_b, 6), bb0)
        ar_s = qmul_v2(qpow_v2(beta_r, 5), ar0)
        br_s = qmul_v2(qpow_v2(beta_r, 6), br0)

        lr_l = eval_pw_l_v2(lr_p, xl)
        lr_h = eval_pw_l_v2(lr_p, xh)
        lr1 = qdiv_v2(qsub_v2(lr_h, lr_l), dx)
        lr0 = qsub_v2(lr_l, qmul_v2(lr1, xl))
        lb_h = eval_pw_l_v2(lb_p, yh)
        lb_l = eval_pw_l_v2(lb_p, yl)
        lb1 = qdiv_v2(qsub_v2(lb_h, lb_l), dx)
        lb0 = qsub_v2(lb_l, qmul_v2(lb1, yl))
        if qlt_v2(lr1, Q_ZERO_V2) or qlt_v2(lb1, Q_ZERO_V2):
            raise ValueError("INNER_EX7 negative L slope")

        hl = qmax_v2(h1l, h2l)
        hh = qmax_v2(h1h, h2h)
        if qle_v2(hl, Q_ZERO_V2) or qle_v2(hh, Q_ZERO_V2):
            raise ValueError("INNER_EX7 non-positive H")
        qr_l = qsub_v2(hl, h1l)
        qr_h = qsub_v2(hh, h1h)
        qb_l = qsub_v2(hl, h2l)
        qb_h = qsub_v2(hh, h2h)
        if qlt_v2(qmul_v2(a2_r, qr_l), qmul_v2(bet_r, xl)) or qlt_v2(qmul_v2(a2_r, qr_h), qmul_v2(bet_r, xh)):
            raise ValueError(f"INNER_EX7 betR bound violated at {si}")
        if qlt_v2(qmul_v2(a2_b, qb_l), qmul_v2(qmul_v2(k_wt, bet_b), yh)) or qlt_v2(qmul_v2(a2_b, qb_h), qmul_v2(qmul_v2(k_wt, bet_b), yl)):
            raise ValueError(f"INNER_EX7 betB bound violated at {si}")

        qr1 = qdiv_v2(qsub_v2(qr_h, qr_l), dx)
        qr0 = qsub_v2(qr_l, qmul_v2(qr1, xl))
        qb1_y = qdiv_v2(qsub_v2(qb_l, qb_h), dx)
        qb0_y = qsub_v2(qb_h, qmul_v2(qb1_y, yl))

        x7_l, x7_h = lin_monom_lb_v2(7, xl, xh, xm)
        y7_l, y7_h = lin_monom_lb_v2(7, yl, yh, ym)
        x2_l, x2_h = lin_monom_lb_v2(2, xl, xh, xm)
        y2_l, y2_h = lin_monom_lb_v2(2, yl, yh, ym)
        qrx6_l, qrx6_h = lin_poly_monom_lb_v2(qr0, qr1, 6, xl, xh, xm)
        qby6_l, qby6_h = lin_poly_monom_lb_v2(qb0_y, qb1_y, 6, yl, yh, ym)
        dqrx6_l, dqrx6_h = lin_poly_monom_lb_v2(qmul_v2(a2_r, qr0), qsub_v2(qmul_v2(a2_r, qr1), bet_r), 6, xl, xh, xm)
        ga2b = qmul_v2(g, a2_b)
        dqby6_l, dqby6_h = lin_poly_monom_lb_v2(qmul_v2(ga2b, qb0_y), qsub_v2(qmul_v2(ga2b, qb1_y), qmul_v2(gk, bet_b)), 6, yl, yh, ym)

        vr_l = qdiv_v2(qadd_v2(qmul_v2(lr0, xl), qmul_v2(lr1, x2_l)), kap_b)
        vr_h = qdiv_v2(qadd_v2(qmul_v2(lr0, xh), qmul_v2(lr1, x2_h)), kap_b)
        if qlt_v2(vr_l, Q_ZERO_V2):
            vr_l = qdiv_v2(qmul_v2(lr_l, xl), kap_b)
            vr_h = qdiv_v2(qmul_v2(lr_l, xh), kap_b)
        vb_l = qdiv_v2(qadd_v2(qmul_v2(lb0, yl), qmul_v2(lb1, y2_l)), kap_r)
        vb_h = qdiv_v2(qadd_v2(qmul_v2(lb0, yh), qmul_v2(lb1, y2_h)), kap_r)
        if qlt_v2(vb_l, Q_ZERO_V2):
            vb_l = qdiv_v2(qmul_v2(lb_l, yl), kap_r)
            vb_h = qdiv_v2(qmul_v2(lb_l, yh), kap_r)

        yr0 = qmul_v2(qmul_v2(gk, q67), qsub_v2(qsub_v2(Q_ONE_V2, b1_r), b2_r))
        yr1 = qmul_v2(gk, qmul_v2(rho_r, b2_r))
        kcr_base = qmul_v2(q67, yr1)
        yb0 = qmul_v2(q67, qsub_v2(qsub_v2(Q_ONE_V2, b1_b), b2_b))
        yb1 = qmul_v2(rho_b, b2_b)
        kcb_base = qmul_v2(q67, yb1)
        c_hr_v = qmul_v2(qmul_v2(gk, q67), b1_r)
        c_hb_u = qmul_v2(q67, b1_b)
        ga1b = qmul_v2(g, a1_b)
        xm_1mxm = qmul_v2(xm, qsub_v2(Q_ONE_V2, xm))
        sl_cr = qsub_v2(Q_ONE_V2, qmul_v2((2, 1), xm))

        for (x, y, x7, y7, x2, y2, qrx6, qby6, dqrx6, dqby6, vr, vb, hep) in [
            (xl, yh, x7_l, y7_h, x2_l, y2_h, qrx6_l, qby6_h, dqrx6_l, dqby6_h, vr_l, vb_h, hl),
            (xh, yl, x7_h, y7_l, x2_h, y2_l, qrx6_h, qby6_l, dqrx6_h, dqby6_l, vr_h, vb_l, hh),
        ]:
            thr = theta_floor_grid_v2(qmul_v2(x, y), qmul_v2(x, x), vr, 6, n_z)
            gr = qsub_v2(
                inner_t_k7_tangent_v2(
                    c6_val, x7, dqrx6, qmul_v2((6, 1), qmul_v2(bet_r, x7)), qmul_v2(kcr_base, x7),
                    rem_r6, yr0, yr1, qmul_v2(neg_l, x2), ab_s, thr, hull_57, False, n_z
                ),
                qmul_v2(y, bb_s),
            )
            a1r_q = qmul_v2(a1_r, qrx6)
            hr_v = qmul_v2(c_hr_v, x7)
            hr = qmin_seq_v2(qadd_v2(qmul_v2(a1r_q, u), qmul_v2(hr_v, v)) for u, v in hull_67)

            thb = theta_floor_grid_v2(qmul_v2(y, x), qmul_v2(y, y), vb, 6, n_z)
            gb = qsub_v2(
                inner_t_k7_tangent_v2(
                    c6_val, y7, dqby6, qmul_v2((6, 1), qmul_v2(gk, qmul_v2(bet_b, y7))), qmul_v2(kcb_base, y7),
                    rem_b6, yb0, yb1, qmul_v2(neg_l, y2), ar_s, thb, hull_75, True, n_z
                ),
                qmul_v2(x, br_s),
            )
            hb_u = qmul_v2(c_hb_u, y7)
            ga1b_q = qmul_v2(ga1b, qby6)
            hb = qmin_seq_v2(qadd_v2(qmul_v2(hb_u, u), qmul_v2(ga1b_q, v)) for u, v in hull_76)

            cross = qmul_v2(l_rat, qadd_v2(xm_1mxm, qmul_v2(sl_cr, qsub_v2(x, xm))))
            lhs = qadd_v2(qadd_v2(qadd_v2(gr, hr), qadd_v2(gb, hb)), cross)
            if qlt_v2(lhs, qmul_v2(t_val, hep)):
                raise ValueError(f"INNER_EX7 bound failed seg={si}")

    if not qeq_v2(prev_x, Q_ONE_V2):
        raise ValueError("INNER_EX7 incomplete coverage")
    return 7, 7, g, t_val


def main():
    cert_path = sys.argv[1] if len(sys.argv) > 1 else "c89eg_cert.json"
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)
    if cert.get("schema") != "c89eg_ramsey_k8k9_lb_v1":
        raise ValueError("Unexpected schema")
    if exact_int_v2(cert.get("n_flag"), "n_flag") != 7:
        raise ValueError("Expected n_flag == 7")

    c6_val = qparse_v2(cert["base_c6"]["bound"], "base_c6.bound")
    if qle_v2(c6_val, Q_ZERO_V2) or qlt_v2(PINHO_C6_BOUND_V2, c6_val):
        raise ValueError("base_c6 exceeds [Pin2026r3]")
    target_89e = qparse_v2(cert["target_89e"], "target_89e")
    target_89g = qparse_v2(cert["target_89g"], "target_89g")

    claims = []

    def push_claim_v2(i, j, w, t):
        claims.append((i, j, w, t))
        claims.append((j, i, qdiv_v2(Q_ONE_V2, w), qdiv_v2(t, w)))

    push_claim_v2(3, 3, Q_ONE_V2, (1, 4))
    push_claim_v2(6, 6, Q_ONE_V2, c6_val)

    red_scaled, blue_scaled, flag_tables = build_n7_structures_v2()
    n7_list = cert["flag_n7_certs"]
    if not isinstance(n7_list, list) or not n7_list:
        raise ValueError("Empty flag_n7_certs")
    for nc in n7_list:
        a, b, g, lb = verify_n7_factor_cert_v2(nc, red_scaled, blue_scaled, flag_tables)
        push_claim_v2(a, b, g, lb)

    mm_list = cert["moon_moser_certs"]
    if not isinstance(mm_list, list) or not mm_list:
        raise ValueError("Empty moon_moser_certs")
    for mc in mm_list:
        k, l_ord, gamma, lb = verify_mm_bracket_v2(mc)
        push_claim_v2(k, l_ord, gamma, lb)

    rows = cert["cascade_rows"]
    if not isinstance(rows, list) or not rows:
        raise ValueError("Empty cascade_rows")
    best_c8 = Q_ZERO_V2
    best_c9 = Q_ZERO_V2
    for row in rows:
        kind = row.get("kind")
        if kind == "ORD":
            p, q, g, t_val = verify_ord_convex_v2(row, claims)
        elif kind == "INNER_EX7":
            p, q, g, t_val = verify_inner_ex7_v2(row, c6_val, claims)
        elif kind == "ASYM_EX":
            p, q, g, t_val = verify_asym_ex_v2(row, claims)
        elif kind == "SYM_EX":
            p, q, g, t_val = verify_sym_ex_v2(row, claims)
        else:
            raise ValueError(f"Unknown cascade row kind: {kind}")
        push_claim_v2(p, q, g, t_val)
        if p == 8 and q == 8 and qeq_v2(g, Q_ONE_V2) and qlt_v2(best_c8, t_val):
            best_c8 = t_val
        if p == 9 and q == 9 and qeq_v2(g, Q_ONE_V2) and qlt_v2(best_c9, t_val):
            best_c9 = t_val

    if qlt_v2(best_c8, target_89e):
        raise ValueError("Verified c_8 below target_89e")
    if qlt_v2(best_c9, target_89g):
        raise ValueError("Verified c_9 below target_89g")

    print(
        f"V2 PASS: 1044 N=7 graphs (orbit=2^21, complement-closed), {len(n7_list)} N=7 certs, "
        f"{len(mm_list)} MM certs, {len(rows)} cascade rows | "
        f"c_8 >= {best_c8[0]}/{best_c8[1]} | "
        f"c_9 >= {best_c9[0]}/{best_c9[1]}"
    )


if __name__ == "__main__":
    main()
