"""Standalone zero-float, zero-fractions, zero-math pure-integer Verifier V2 for C_89h."""
import itertools
import json
import sys


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def qnorm(n, d):
    if d == 0:
        raise ValueError("Zero denominator")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return (0, 1)
    g = igcd(n, d)
    return (n // g, d // g)


def qparse(text):
    if not isinstance(text, str):
        raise ValueError("Expected rational string")
    toks = text.split("/")
    if len(toks) != 2:
        raise ValueError("Malformed rational string")
    num = int(toks[0])
    den = int(toks[1])
    if den <= 0:
        raise ValueError("Denominator must be positive")
    return qnorm(num, den)


def qadd(x, y):
    return qnorm(x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def qsub(x, y):
    return qnorm(x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def qmul(x, y):
    return qnorm(x[0] * y[0], x[1] * y[1])


def qdiv(x, y):
    if y[0] == 0:
        raise ValueError("Division by zero")
    return qnorm(x[0] * y[1], x[1] * y[0])


def qpow(x, e):
    if e < 0:
        raise ValueError("Negative exponent")
    return (x[0] ** e, x[1] ** e)


def qlt(x, y):
    return x[0] * y[1] < y[0] * x[1]


def qle(x, y):
    return x[0] * y[1] <= y[0] * x[1]


def qeq(x, y):
    return x[0] * y[1] == y[0] * x[1]


def canon_wl_n(adj, n):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    degs = [sum(adj[i]) for i in range(n)]
    sig = [(degs[i], tuple(sorted(degs[j] for j in range(n) if adj[i][j]))) for i in range(n)]
    groups_map = {}
    for v in range(n):
        groups_map.setdefault(sig[v], []).append(v)
    ordered_groups = [groups_map[k] for k in sorted(groups_map)]
    best = 1 << len(pairs)
    for choice in itertools.product(*(itertools.permutations(g) for g in ordered_groups)):
        p = [v for blk in choice for v in blk]
        code = 0
        for bit, (i, j) in enumerate(pairs):
            if adj[p[i]][p[j]]:
                code |= 1 << bit
        if code < best:
            best = code
    return best


def generate_n6_by_extension():
    cur = [0]
    for n in range(2, 7):
        prev_pairs = [(i, j) for i in range(n - 1) for j in range(i + 1, n - 1)]
        seen = set()
        nxt = []
        for mask in cur:
            adj = [[0] * n for _ in range(n)]
            for bit, (i, j) in enumerate(prev_pairs):
                if (mask >> bit) & 1:
                    adj[i][j] = 1
                    adj[j][i] = 1
            for nb in range(1 << (n - 1)):
                for i in range(n - 1):
                    val = (nb >> i) & 1
                    adj[i][n - 1] = val
                    adj[n - 1][i] = val
                code = canon_wl_n(adj, n)
                if code not in seen:
                    seen.add(code)
                    nxt.append(code)
        cur = nxt
    if len(cur) != 156:
        raise RuntimeError("Extension failed to produce 156 graphs")
    pairs6 = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    mats = []
    for code in sorted(cur):
        adj = [[0] * 6 for _ in range(6)]
        for bit, (i, j) in enumerate(pairs6):
            if (code >> bit) & 1:
                adj[i][j] = 1
                adj[j][i] = 1
        mats.append(adj)
    return mats


def compute_clique_nums_v2(mats):
    red_q = {}
    blue_q = {}
    for k in range(2, 7):
        subs = list(itertools.combinations(range(6), k))
        tot = len(subs)
        rq = []
        bq = []
        for adj in mats:
            nr = 0
            nb = 0
            for sub in subs:
                r_ok = 1
                b_ok = 1
                for i in range(k):
                    u = sub[i]
                    for j in range(i + 1, k):
                        if adj[u][sub[j]]:
                            b_ok = 0
                        else:
                            r_ok = 0
                nr += r_ok
                nb += b_ok
            rq.append(qnorm(nr, tot))
            bq.append(qnorm(nb, tot))
        red_q[k] = rq
        blue_q[k] = bq
    return red_q, blue_q


def build_flag_products_v2(mats, type_specs):
    grouped = {}
    for sp in type_specs:
        grouped.setdefault(int(sp["s"]), []).append(sp)
    out = {}
    all_v = (0, 1, 2, 3, 4, 5)
    for s, specs in grouped.items():
        if s not in (0, 2, 4):
            raise ValueError("Unsupported s")
        m = (6 + s) // 2
        e_m = [(i, j) for i in range(m) for j in range(i + 1, m)]
        e_s = [(i, j) for i in range(s) for j in range(i + 1, s)]
        pos_m = {e: idx for idx, e in enumerate(e_m)}
        pos_s = {e: idx for idx, e in enumerate(e_s)}
        perms = [tuple(range(s)) + p for p in itertools.permutations(range(s, m))]
        cache = {}

        def canon_flag_mask(mk):
            if mk in cache:
                return cache[mk]
            best = mk
            for p in perms[1:]:
                c = 0
                for idx, (i, j) in enumerate(e_m):
                    u, v = p[i], p[j]
                    if u > v:
                        u, v = v, u
                    if (mk >> pos_m[(u, v)]) & 1:
                        c |= 1 << idx
                if c < best:
                    best = c
            cache[mk] = best
            return best

        fmaps = {}
        pmats = {}
        for sp in specs:
            tm = int(sp["type_mask"])
            free_idx = [idx for idx, (_, j) in enumerate(e_m) if j >= s]
            base_mk = 0
            for idx, (i, j) in enumerate(e_m):
                if j < s and ((tm >> pos_s[(i, j)]) & 1):
                    base_mk |= 1 << idx
            fm = {}
            for bits in range(1 << len(free_idx)):
                mk = base_mk
                for b_i, e_pos in enumerate(free_idx):
                    if (bits >> b_i) & 1:
                        mk |= 1 << e_pos
                cf = canon_flag_mask(mk)
                if cf not in fm:
                    fm[cf] = len(fm)
            nf = len(fm)
            if nf != int(sp["nf"]):
                raise ValueError("nf mismatch")
            fmaps[tm] = fm
            pmats[tm] = [[[0] * nf for _ in range(nf)] for _ in range(156)]

        rsize = m - s
        splits = []
        for lbl in itertools.permutations(all_v, s):
            lset = set(lbl)
            rest = [v for v in all_v if v not in lset]
            for left in itertools.combinations(rest, rsize):
                left_s = set(left)
                right = tuple(v for v in rest if v not in left_s)
                splits.append((lbl, left, right))
        denom = len(splits)
        for sp in specs:
            if denom != int(sp["denom"]):
                raise ValueError("denom mismatch")

        for gi, adj in enumerate(mats):
            for lbl, left, right in splits:
                tm = 0
                for idx, (i, j) in enumerate(e_s):
                    if adj[lbl[i]][lbl[j]]:
                        tm |= 1 << idx
                if tm not in pmats:
                    continue
                u1 = lbl + left
                k1 = 0
                for idx, (i, j) in enumerate(e_m):
                    if adj[u1[i]][u1[j]]:
                        k1 |= 1 << idx
                u2 = lbl + right
                k2 = 0
                for idx, (i, j) in enumerate(e_m):
                    if adj[u2[i]][u2[j]]:
                        k2 |= 1 << idx
                fm = fmaps[tm]
                pmats[tm][gi][fm[canon_flag_mask(k1)]][fm[canon_flag_mask(k2)]] += 1

        for sp in specs:
            tm = int(sp["type_mask"])
            out[sp["name"]] = (int(sp["nf"]), denom, pmats[tm])
    return out


def verify_flag_layer_v2(flag_certs, red_q, blue_q, fprod):
    db = {}
    for entry in flag_certs:
        k = int(entry["k"])
        l = int(entry["l"])
        if not (2 <= k <= 6 and 2 <= l <= 6):
            raise ValueError("Bad (k, l) in flag cert")
        gam = qparse(entry["gamma"])
        lb = qparse(entry["lb"])
        if not qlt((0, 1), gam) or qlt(lb, (0, 1)):
            raise ValueError("Bad gamma or lb")
        wd = int(entry["w_denom"])
        if wd <= 0:
            raise ValueError("Bad w_denom")
        # Accumulate integer SOS over common denominator wd * 720
        cden = wd * 720
        sos_num = [0] * 156
        for term in entry["terms"]:
            tname = term["type"]
            if tname not in fprod:
                raise ValueError("Unknown type")
            nf, denom, plist = fprod[tname]
            if 720 % denom != 0:
                raise ValueError("Unexpected denom")
            mult = 720 // denom
            w = int(term["w"])
            if w <= 0:
                raise ValueError("Non-positive weight")
            vec = [int(x) for x in term["v"]]
            if len(vec) != nf:
                raise ValueError("Vector length mismatch")
            active = [(i, x) for i, x in enumerate(vec) if x != 0]
            wm = w * mult
            for gi in range(156):
                mg = plist[gi]
                sval = 0
                for i, vi in active:
                    row = mg[i]
                    inner = 0
                    for j, vj in active:
                        inner += row[j] * vj
                    sval += vi * inner
                sos_num[gi] += wm * sval
        for gi in range(156):
            lhs = qadd(red_q[k][gi], qmul(gam, blue_q[l][gi]))
            rhs = qadd(lb, qnorm(sos_num[gi], cden))
            if qlt(lhs, rhs):
                raise ValueError(f"Flag SOS violation at ({k},{l}) graph {gi}")
        db.setdefault((k, l), []).append((gam, lb))
    for key in db:
        db[key].sort(key=lambda item: item[0][0] * 10**30 // item[0][1])
    return db


def mm_f_v2(l, gam, p):
    prod = (1, 1)
    for j in range(1, l):
        prod = qmul(prod, qsub((1, 1), qmul((j, 1), p)))
    return qadd(p, qmul(gam, prod))


def mm_df_v2(l, gam, p):
    rend = (1, l - 1)
    if qeq(p, rend):
        prod = (l - 1, 1)
        for j in range(1, l - 1):
            prod = qmul(prod, qsub((1, 1), qmul((j, 1), p)))
        return qsub((1, 1), qmul(gam, prod))
    prod = (1, 1)
    acc = (0, 1)
    for j in range(1, l):
        fac = qsub((1, 1), qmul((j, 1), p))
        prod = qmul(prod, fac)
        acc = qadd(acc, qdiv((j, 1), fac))
    return qsub((1, 1), qmul(gam, qmul(prod, acc)))


def verify_mm_layer_v2(mm_certs, db):
    zero = (0, 1)
    for entry in mm_certs:
        k = int(entry["k"])
        l = int(entry["l"])
        if k != 2 or l < 3:
            raise ValueError("Bad Moon-Moser (k, l)")
        gam = qparse(entry["gamma"])
        lb = qparse(entry["lb"])
        pl = qparse(entry["p_L"])
        pr = qparse(entry["p_R"])
        rend = (1, l - 1)
        if not qlt(zero, gam) or qlt(lb, zero):
            raise ValueError("Bad gamma/lb in Moon-Moser")
        if not (qle(zero, pl) and qle(pl, pr) and qle(pr, rend)):
            raise ValueError("Bad p_L/p_R range")
        if qeq(pl, zero) and qeq(pr, zero):
            if qlt(mm_df_v2(l, gam, zero), zero):
                raise ValueError("Left derivative negative")
            if qlt(mm_f_v2(l, gam, zero), lb):
                raise ValueError("Left endpoint bound failed")
        elif qeq(pl, rend) and qeq(pr, rend):
            if qlt(zero, mm_df_v2(l, gam, rend)):
                raise ValueError("Right derivative positive")
            if qlt(rend, lb):
                raise ValueError("Right endpoint bound failed")
        else:
            dl = mm_df_v2(l, gam, pl)
            dr = mm_df_v2(l, gam, pr)
            if qlt(zero, dl) or qlt(dr, zero):
                raise ValueError("Invalid derivative bracket")
            b1 = qadd(mm_f_v2(l, gam, pl), qmul(dl, qsub(pr, pl)))
            b2 = qadd(mm_f_v2(l, gam, pr), qmul(dr, qsub(pl, pr)))
            best = b1 if qle(b2, b1) else b2
            if qlt(best, lb):
                raise ValueError("Moon-Moser convexity check failed")
        db.setdefault((2, l), []).append((gam, lb))
    for l in range(3, 12):
        if (2, l) in db:
            db[(2, l)] = sort_knots_v2(db[(2, l)])


def sort_knots_v2(pts):
    # Insertion sort using exact qlt comparison (no floats, no scaled approximations)
    arr = list(pts)
    for i in range(1, len(arr)):
        cur = arr[i]
        j = i - 1
        while j >= 0 and qlt(cur[0], arr[j][0]):
            arr[j + 1] = arr[j]
            j -= 1
        arr[j + 1] = cur
    return arr


def fetch_knots_v2(db, k, l):
    if (k, l) in db:
        return db[(k, l)]
    if (l, k) in db:
        sym = [(qdiv((1, 1), g), qdiv(v, g)) for g, v in db[(l, k)]]
        return sort_knots_v2(sym)
    raise ValueError(f"Missing knots for ({k},{l})")


def eval_affine_v2(pts, spec, ulo, uhi):
    zero = (0, 1)
    mode = spec["mode"]
    if mode == "const":
        idx = int(spec["i"])
        if not (0 <= idx < len(pts)):
            raise ValueError("const idx out of range")
        g0, v0 = pts[idx]
        if qlt(ulo, g0):
            raise ValueError("const domain fail")
        return v0, zero
    if mode == "linear":
        idx = int(spec["i"])
        if not (0 <= idx < len(pts)):
            raise ValueError("linear idx out of range")
        g0, v0 = pts[idx]
        if qlt(g0, uhi):
            raise ValueError("linear domain fail")
        return zero, qdiv(v0, g0)
    if mode == "secant":
        i = int(spec["i"])
        j = int(spec["j"])
        if not (0 <= i < j < len(pts)):
            raise ValueError("secant idx out of range")
        g0, v0 = pts[i]
        g1, v1 = pts[j]
        if qle(g1, g0) or qlt(ulo, g0) or qlt(g1, uhi):
            raise ValueError("secant domain fail")
        dg = qsub(g1, g0)
        a = qdiv(qsub(qmul(g1, v0), qmul(g0, v1)), dg)
        b = qdiv(qsub(v1, v0), dg)
        if qlt(a, zero) or qlt(b, zero):
            raise ValueError("secant negative coeff")
        return a, b
    raise ValueError("Bad affine mode")


def poly_val_v2(a1, b1, a2, b2, k, l, gam, t):
    q = qsub((1, 1), t)
    t1 = qmul(a1, qpow(t, k))
    t2 = qmul(qmul(b1, gam), qpow(t, l))
    t3 = qmul(a2, qpow(q, k))
    t4 = qmul(qmul(b2, gam), qpow(q, l))
    return qadd(qadd(t1, t2), qadd(t3, t4))


def poly_der_v2(a1, b1, a2, b2, k, l, gam, t):
    q = qsub((1, 1), t)
    p1 = qmul(qmul(a1, (k, 1)), qpow(t, k - 1))
    p2 = qmul(qmul(qmul(b1, gam), (l, 1)), qpow(t, l - 1))
    n1 = qmul(qmul(a2, (k, 1)), qpow(q, k - 1))
    n2 = qmul(qmul(qmul(b2, gam), (l, 1)), qpow(q, l - 1))
    return qsub(qadd(p1, p2), qadd(n1, n2))


def verify_cascade_layer_v2(cascade_certs, db):
    zero = (0, 1)
    one = (1, 1)
    for entry in cascade_certs:
        k = int(entry["k"])
        l = int(entry["l"])
        if k < 3 or l < k:
            raise ValueError("Bad cascade (k, l)")
        gam = qparse(entry["gamma"])
        lb = qparse(entry["lb"])
        if not qlt(zero, gam) or qlt(lb, zero):
            raise ValueError("Bad cascade gamma/lb")
        pts1 = fetch_knots_v2(db, k - 1, l)
        pts2 = fetch_knots_v2(db, k, l - 1)
        mode = entry["mode"]
        if mode == "diag_sym":
            if k != l or not qeq(gam, one):
                raise ValueError("Bad diag_sym")
            i1 = int(entry["i1"])
            if not (0 <= i1 < len(pts1)):
                raise ValueError("Bad diag_sym idx")
            g1, v1 = pts1[i1]
            if not qeq(g1, one):
                raise ValueError("diag_sym knot gamma != 1")
            if qlt(v1, qmul(lb, (1 << (k - 1), 1))):
                raise ValueError("diag_sym bound failed")
        elif mode == "pieces":
            pieces = entry["pieces"]
            if not pieces:
                raise ValueError("No pieces")
            d = l - k
            cur_t = zero
            for pc in pieces:
                ta = qparse(pc["ta"])
                tb = qparse(pc["tb"])
                if not qeq(ta, cur_t) or not qlt(ta, tb) or qlt(one, tb):
                    raise ValueError("Partition error")
                u1a = qmul(gam, qpow(ta, d))
                u1b = qmul(gam, qpow(tb, d))
                u2a = qmul(gam, qpow(qsub(one, tb), d))
                u2b = qmul(gam, qpow(qsub(one, ta), d))
                a1, b1 = eval_affine_v2(pts1, pc["r1"], u1a, u1b)
                a2, b2 = eval_affine_v2(pts2, pc["r2"], u2a, u2b)
                tm_raw = pc.get("tm")
                if tm_raw is None:
                    da = poly_der_v2(a1, b1, a2, b2, k, l, gam, ta)
                    db_v = poly_der_v2(a1, b1, a2, b2, k, l, gam, tb)
                    if qle(zero, da):
                        plb = poly_val_v2(a1, b1, a2, b2, k, l, gam, ta)
                    elif qle(db_v, zero):
                        plb = poly_val_v2(a1, b1, a2, b2, k, l, gam, tb)
                    else:
                        raise ValueError("Missing tm for interior min")
                else:
                    tm = qparse(tm_raw)
                    if not (qle(ta, tm) and qle(tm, tb)):
                        raise ValueError("tm out of piece")
                    pm = poly_val_v2(a1, b1, a2, b2, k, l, gam, tm)
                    dm = poly_der_v2(a1, b1, a2, b2, k, l, gam, tm)
                    e1 = qmul(dm, qsub(ta, tm))
                    e2 = qmul(dm, qsub(tb, tm))
                    emin = e1 if qle(e1, e2) else e2
                    plb = qadd(pm, emin)
                if qlt(plb, lb):
                    raise ValueError(f"Piece bound failed at ({k},{l})")
                cur_t = tb
            if not qeq(cur_t, one):
                raise ValueError("Pieces incomplete")
        else:
            raise ValueError("Unknown cascade mode")
        db.setdefault((k, l), []).append((gam, lb))
        db[(k, l)] = sort_knots_v2(db[(k, l)])


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: verify_c89h_v2.py <cert.json>")
    with open(sys.argv[1], "r", encoding="utf-8") as fh:
        data = json.load(fh)
    if data.get("problem") != "89h" or int(data.get("n_flag", 0)) != 6:
        raise ValueError("Bad certificate header")
    target = qparse(data["target_bound"])
    mats = generate_n6_by_extension()
    red_q, blue_q = compute_clique_nums_v2(mats)
    fprod = build_flag_products_v2(mats, data["flag_types"])
    db = verify_flag_layer_v2(data["flag_certs"], red_q, blue_q, fprod)
    verify_mm_layer_v2(data["moon_moser_certs"], db)
    verify_cascade_layer_v2(data["cascade_certs"], db)
    if (11, 11) not in db:
        raise ValueError("No (11, 11) bound")
    hits = [v for g, v in db[(11, 11)] if qeq(g, (1, 1))]
    if not hits:
        raise ValueError("No (11, 11) gamma=1 bound")
    best = hits[0]
    for h in hits[1:]:
        if qlt(best, h):
            best = h
    if qlt(best, target):
        raise ValueError("Final bound below target")
    print(
        f"V2 PASS: C_89h >= {target[0]}/{target[1]} "
        f"(flag_certs={len(data['flag_certs'])}, mm_certs={len(data['moon_moser_certs'])}, "
        f"cascade_certs={len(data['cascade_certs'])})"
    )


if __name__ == "__main__":
    main()
