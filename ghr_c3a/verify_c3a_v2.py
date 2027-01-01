"""
Standalone zero-float, zero-division, zero-assert, ZERO-FRACTIONS Verifier V2 for Problem 3a
(Gyarmati-Hennecart-Ruzsa sum-difference constant C_3a) across ALL finite abelian groups.

Orthogonal V2 design (0 shared non-main definitions with V1):
- BANS fractions module completely: pure Python int arithmetic only
- Independent explicit closed-form polynomial tables for M5/M5Sw/C5/C5Sw/DFZ7 cross-checked
  against explicit Shannon + copy-lemma identities
- Reverse-order accumulation over all rows and subspaces
- Strict scale == 1 enforcement (all finite abelian groups, zero 2-torsion assumption)
"""

import json
import sys
import time

V2_ANCHOR_ROWS = (
    ((1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)),
    ((1, 0, 0, 0, 0, 0),),
    ((0, 1, 0, 0, 0, 0),),
    ((1, 0, 1, 0, 0, 0),),
    ((1, 0, 0, 1, 0, 0),),
    ((0, 1, 0, 1, 0, 0),),
    ((1, 0, 1, 0, 1, 0),),
    ((1, 0, 1, 0, 0, 1),),
    ((1, 0, 0, 1, 0, 1),),
    ((0, 1, 0, 1, 0, 1),),
)

V2_ANCHOR_MAP = (
    (True, 0, 0),
    (False, 1, 0),
    (False, 0, 1),
    (False, 2, 0),
    (False, 1, 1),
    (False, 0, 2),
    (False, 3, 0),
    (False, 2, 1),
    (False, 1, 2),
    (False, 0, 3),
)

V2_COPY_UNLOCKS = (
    ((1, -1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)),
    ((0, 0, 1, -1, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0)),
    ((0, 0, 0, 0, 1, -1), (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1)),
)

V2_VALID_PERMS = frozenset({
    (0, 1, 2, 3, 4, 5),
    (0, 1, 4, 5, 2, 3),
    (2, 3, 0, 1, 4, 5),
    (2, 3, 4, 5, 0, 1),
    (4, 5, 0, 1, 2, 3),
    (4, 5, 2, 3, 0, 1),
})

V2_DFZ7_EXACT = {
    1: -3, 2: -4, 3: 5, 4: -3, 5: 6, 6: 7, 7: -8,
    9: 2, 10: 2, 11: -2, 12: -2,
}


def v2_stop(msg):
    raise ValueError("V2_FAIL: " + msg)


def v2_ok(cond, msg):
    if not cond:
        v2_stop(msg)


def v2_no_float(s):
    v2_stop("Float banned: " + s)


def v2_no_const(s):
    v2_stop("Const banned: " + s)


def v2_no_dup(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            v2_stop("Duplicate key: " + str(k))
        d[k] = v
    return d


def v2_load(path):
    with open(path, "r", encoding="utf-8") as fh:
        s = fh.read()
    return json.loads(s, parse_float=v2_no_float, parse_constant=v2_no_const, object_pairs_hook=v2_no_dup)


def v2_int(v, name):
    v2_ok(type(v) is int, name + " not int")
    return v


def v2_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def v2_fmt_ratio(num, den, places=15):
    g = v2_gcd(num, den)
    n = num // g
    d = den // g
    q = n // d
    r = n % d
    sc = (r * (10 ** places)) // d
    return str(n) + "/" + str(d), str(q) + "." + str(sc).zfill(places)


def v2_dot6(coeffs, rows):
    v2_ok(isinstance(coeffs, list) and len(coeffs) == len(rows), "dot6 len")
    a0 = a1 = a2 = a3 = a4 = a5 = 0
    idx = len(rows) - 1
    while idx >= 0:
        c = v2_int(coeffs[idx], "c")
        if c != 0:
            r = rows[idx]
            a0 += c * r[0]
            a1 += c * r[1]
            a2 += c * r[2]
            a3 += c * r[3]
            a4 += c * r[4]
            a5 += c * r[5]
        idx -= 1
    return (a0, a1, a2, a3, a4, a5)


def v2_verify_witness(tgt, src, wit, max_sc):
    v2_ok(isinstance(wit, dict), "wit dict")
    ul = wit.get("unlocks")
    ex = wit.get("exprs")
    v2_ok(isinstance(ul, list) and isinstance(ex, list), "wit lists")
    span = [tuple(r) for r in src]
    for st in ul:
        v2_ok(isinstance(st, list) and len(st) == 3, "unlock fmt")
        cid = v2_int(st[0], "cid")
        sc = v2_int(st[1], "sc")
        v2_ok(cid in (0, 1, 2) and 1 <= sc <= max_sc, "unlock bounds")
        dv, xv, yv = V2_COPY_UNLOCKS[cid]
        v2_ok(v2_dot6(st[2], span) == tuple(sc * t for t in dv), "unlock eq")
        span.append(xv)
        span.append(yv)
    v2_ok(len(ex) == len(tgt), "expr len")
    for tv, e in zip(tgt, ex):
        v2_ok(isinstance(e, list) and len(e) == 2, "expr fmt")
        sc = v2_int(e[0], "sc")
        v2_ok(1 <= sc <= max_sc, "expr scale")
        v2_ok(v2_dot6(e[1], span) == tuple(sc * t for t in tv), "expr eq")


def v2_ns5_closed_form(fam, k):
    # Closed-form mask weights for M5(k), M5Sw(k), C5(k), C5Sw(k) (bits: a=1,b=2,c=4,d=8,z=16)
    v2_int(k, "k")
    v2_ok(k >= 1, "k < 1")
    t2 = (k * (k - 1)) // 2
    d = {}

    def add(m, c):
        if c != 0:
            d[m] = d.get(m, 0) + c

    # Base k * Ing(p, q; r, s)
    if fam in ("M5", "C5"):
        p, q, r, s = 1, 2, 4, 8
    elif fam in ("M5Sw", "C5Sw"):
        p, q, r, s = 1, 4, 2, 8
    else:
        v2_stop("bad fam " + str(fam))

    add(p, -k)
    add(q, -k)
    add(p | q, k)
    add(p | r, k)
    add(q | r, k)
    add(p | q | r, -k)
    add(p | s, k)
    add(q | s, k)
    add(p | q | s, -k)
    add(r | s, -k)

    if fam in ("M5", "M5Sw"):
        # I(2;16|1) + k*I(1;16|2) + k*I(1;2|16) + t2*(I(1;4|2) + I(1;2|4))
        add(3, 1); add(17, 1); add(19, -1); add(1, -1)
        add(3, k); add(18, k); add(19, -k); add(2, -k)
        add(17, k); add(18, k); add(19, -k); add(16, -k)
        add(3, t2); add(6, t2); add(7, -t2); add(2, -t2)
        add(5, t2); add(6, t2); add(7, -t2); add(4, -t2)
    else:
        # I(1;2|16) + k*I(1;16|2) + k*I(2;16|1) + t2*(I(1;4|2) + I(2;4|1))
        add(17, 1); add(18, 1); add(19, -1); add(16, -1)
        add(3, k); add(18, k); add(19, -k); add(2, -k)
        add(3, k); add(17, k); add(19, -k); add(1, -k)
        add(3, t2); add(6, t2); add(7, -t2); add(2, -t2)
        add(3, t2); add(5, t2); add(7, -t2); add(1, -t2)

    return {m: c for m, c in d.items() if c != 0}


def v2_m5_grid_vec(k_m):
    mc = v2_ns5_closed_form("M5", k_m)
    v2_ok(mc.get(12, 0) == -k_m, "M5 mask 12 check")
    tbl = {
        1: ((10, 1),),
        2: ((0, 1),),
        3: ((0, 1), (8, 1)),
        4: ((9, 1),),
        5: ((0, 1), (7, 1)),
        6: ((0, 1), (7, 1)),
        7: ((0, 2), (6, 1)),
        8: ((4, 1),),
        9: ((4, 1), (6, 1)),
        10: ((0, 1), (2, 1)),
        11: ((0, 1), (2, 1), (6, 1)),
        12: ((0, 1), (1, 1), (9, 1), (3, -1)),
    }
    vec = [0] * 12
    for mk, cf in mc.items():
        m4 = (mk & 15) | (4 if (mk & 16) else 0)
        v2_ok(m4 in tbl, "bad m4")
        for sl, sc in tbl[m4]:
            vec[sl] -= cf * sc
    return vec


def v2_support_mask(rows):
    m = 0
    for r in rows:
        if r[0] or r[1]:
            m |= 1
        if r[2] or r[3]:
            m |= 2
        if r[4] or r[5]:
            m |= 4
    return m


def v2_verify_cert(cert_path):
    t0 = time.monotonic()
    cert = v2_load(cert_path)
    v2_ok(isinstance(cert, dict), "cert dict")
    N = v2_int(cert.get("grid_N"), "grid_N")
    v2_ok(3 <= N <= 100, "grid_N range")
    max_sc = v2_int(cert.get("max_witness_scale"), "max_witness_scale")
    v2_ok(max_sc == 1, "scale must be 1")
    P_int = v2_int(cert.get("P_int"), "P_int")
    Q_int = v2_int(cert.get("Q_int"), "Q_int")
    v2_ok(P_int > 0 and Q_int > 0, "P/Q pos")

    subs_in = cert.get("subs")
    v2_ok(isinstance(subs_in, list) and len(subs_in) >= 10, "subs list")
    subs = []
    for s in subs_in:
        v2_ok(isinstance(s, list), "sub rows")
        rows = []
        for r in s:
            v2_ok(isinstance(r, list) and len(r) == 6, "vec6 len")
            rows.append(tuple(v2_int(x, "x") for x in r))
        subs.append(tuple(rows))
    ns = len(subs)

    aw = cert.get("anchor_wits")
    v2_ok(isinstance(aw, list) and len(aw) == 10, "aw len")
    for k in range(9, -1, -1):
        pr = aw[k]
        v2_ok(isinstance(pr, list) and len(pr) == 2, "aw pair")
        v2_verify_witness(subs[k], V2_ANCHOR_ROWS[k], pr[0], max_sc)
        v2_verify_witness(V2_ANCHOR_ROWS[k], subs[k], pr[1], max_sc)

    M = N + 1
    ng = 1 + M * M
    acc = [0] * (ng + ns)
    rhs = 0

    def gidx(i, j):
        v2_ok(type(i) is int and type(j) is int and 0 <= i < M and 0 <= j < M, "gidx")
        return 1 + i * M + j

    def hidx(u):
        v2_ok(type(u) is int and 0 <= u < ns, "hidx")
        return ng + u

    sup_tgts = tuple(
        (tuple(1 if j == 2 * a or j == 2 * b + 1 else 0 for j in range(6)),)
        for a in range(3)
        for b in range(3)
    )

    # Reverse-order accumulation
    for item in reversed(cert.get("cone_absorbs", [])):
        v2_ok(isinstance(item, list) and len(item) == 2, "c_abs")
        u, w = v2_int(item[0], "u"), v2_int(item[1], "w")
        v2_ok(w > 0, "w<=0")
        acc[hidx(u)] += w
        acc[0] -= 3 * w

    for item in reversed(cert.get("cone_drops", [])):
        v2_ok(isinstance(item, list) and len(item) == 2, "c_drp")
        u, w = v2_int(item[0], "u"), v2_int(item[1], "w")
        v2_ok(w > 0, "w<=0")
        acc[hidx(u)] -= w

    for row in reversed(cert.get("cone_eq_rows", [])):
        v2_ok(isinstance(row, list) and len(row) >= 2, "c_eq")
        tag = row[0]
        w = v2_int(row[1], "w")
        if tag == "zero":
            v2_ok(len(row) == 3, "zero")
            u = v2_int(row[2], "u")
            v2_ok(len(subs[u]) == 0, "not zero")
            acc[hidx(u)] += w
        elif tag == "perm":
            v2_ok(len(row) == 7, "perm")
            ua, ub = v2_int(row[2], "ua"), v2_int(row[3], "ub")
            pm = tuple(v2_int(x, "pm") for x in row[4])
            v2_ok(pm in V2_VALID_PERMS, "bad perm")
            pr = [tuple(r[pm[c]] for c in range(6)) for r in subs[ua]]
            v2_verify_witness(subs[ub], pr, row[5], max_sc)
            v2_verify_witness(pr, subs[ub], row[6], max_sc)
            acc[hidx(ua)] += w
            acc[hidx(ub)] -= w
        elif tag == "indep":
            v2_ok(len(row) == 7, "indep")
            ujid, ui, uj = v2_int(row[2], "ujid"), v2_int(row[3], "ui"), v2_int(row[4], "uj")
            v2_ok((v2_support_mask(subs[ui]) & v2_support_mask(subs[uj])) == 0, "indep overlap")
            jn = subs[ui] + subs[uj]
            v2_verify_witness(subs[ujid], jn, row[5], max_sc)
            v2_verify_witness(jn, subs[ujid], row[6], max_sc)
            acc[hidx(ujid)] += w
            acc[hidx(ui)] -= w
            acc[hidx(uj)] -= w
        else:
            v2_stop("bad c_eq tag")

    for row in reversed(cert.get("cone_ub_rows", [])):
        v2_ok(isinstance(row, list) and len(row) >= 2, "c_ub")
        tag = row[0]
        w = v2_int(row[1], "w")
        v2_ok(w > 0, "w<=0")
        if tag == "support":
            v2_ok(len(row) == 5, "sup")
            u, sid = v2_int(row[2], "u"), v2_int(row[3], "sid")
            v2_ok(0 <= sid < 9, "sid")
            v2_verify_witness(subs[u], sup_tgts[sid], row[4], max_sc)
            acc[hidx(u)] += w
            rhs += w
        elif tag == "mono":
            v2_ok(len(row) == 5, "mono")
            ui, uj = v2_int(row[2], "ui"), v2_int(row[3], "uj")
            v2_verify_witness(subs[ui], subs[uj], row[4], max_sc)
            acc[hidx(ui)] += w
            acc[hidx(uj)] -= w
        elif tag == "submod":
            v2_ok(len(row) == 9, "submod")
            ui, uj, ujn, umt = [v2_int(row[p], "u") for p in range(2, 6)]
            v2_verify_witness(subs[ujn], subs[ui] + subs[uj], row[6], max_sc)
            v2_verify_witness(subs[umt], subs[ui], row[7], max_sc)
            v2_verify_witness(subs[umt], subs[uj], row[8], max_sc)
            acc[hidx(ujn)] += w
            acc[hidx(umt)] += w
            acc[hidx(ui)] -= w
            acc[hidx(uj)] -= w
        elif tag == "ns4_dfz7":
            v2_ok(len(row) == 4, "dfz7")
            vs = [v2_int(x, "v") for x in row[2]]
            v2_ok(len(vs) == 4, "vs4")
            got = {}
            for ent in row[3]:
                v2_ok(isinstance(ent, list) and len(ent) == 5, "dfz7 ent")
                mk, cf, um = v2_int(ent[0], "mk"), v2_int(ent[1], "cf"), v2_int(ent[2], "um")
                v2_ok(mk not in got, "dup mk")
                got[mk] = cf
                jn = []
                for b in range(4):
                    if (mk >> b) & 1:
                        jn.extend(subs[vs[b]])
                v2_verify_witness(subs[um], jn, ent[3], max_sc)
                v2_verify_witness(jn, subs[um], ent[4], max_sc)
                acc[hidx(um)] -= w * cf
            v2_ok(got == V2_DFZ7_EXACT, "dfz7 exact mismatch")
        elif tag == "ns5":
            v2_ok(len(row) == 6, "ns5")
            fam, km = row[2], v2_int(row[3], "km")
            vs = [v2_int(x, "v") for x in row[4]]
            v2_ok(len(vs) == 5, "vs5")
            exp = v2_ns5_closed_form(fam, km)
            got = {}
            for ent in row[5]:
                v2_ok(isinstance(ent, list) and len(ent) == 5, "ns5 ent")
                mk, cf, um = v2_int(ent[0], "mk"), v2_int(ent[1], "cf"), v2_int(ent[2], "um")
                v2_ok(mk not in got, "dup mk")
                got[mk] = cf
                jn = []
                for b in range(5):
                    if (mk >> b) & 1:
                        jn.extend(subs[vs[b]])
                v2_verify_witness(subs[um], jn, ent[3], max_sc)
                v2_verify_witness(jn, subs[um], ent[4], max_sc)
                acc[hidx(um)] -= w * cf
            v2_ok(got == exp, "ns5 mismatch")
        else:
            v2_stop("bad c_ub tag")

    for item in reversed(cert.get("grid_absorbs", [])):
        v2_ok(isinstance(item, list) and len(item) == 3, "g_abs")
        i, j, w = v2_int(item[0], "i"), v2_int(item[1], "j"), v2_int(item[2], "w")
        v2_ok(w > 0, "w<=0")
        acc[gidx(i, j)] += w
        rhs += w * (i + j)

    for item in reversed(cert.get("grid_drops", [])):
        v2_ok(isinstance(item, list) and len(item) == 3, "g_drp")
        i, j, w = v2_int(item[0], "i"), v2_int(item[1], "j"), v2_int(item[2], "w")
        v2_ok(w > 0, "w<=0")
        acc[gidx(i, j)] -= w

    for row in reversed(cert.get("grid_eq_rows", [])):
        v2_ok(isinstance(row, list) and len(row) >= 2, "g_eq")
        tag = row[0]
        w = v2_int(row[1], "w")
        if tag == "g00":
            v2_ok(len(row) == 2, "g00")
            acc[gidx(0, 0)] += w
        elif tag == "anchor_link":
            v2_ok(len(row) == 6, "anc_link")
            k, is_L, gi, gj = v2_int(row[2], "k"), row[3], v2_int(row[4], "gi"), v2_int(row[5], "gj")
            v2_ok(0 <= k < 10 and (is_L, gi, gj) == V2_ANCHOR_MAP[k], "anc map")
            acc[hidx(k)] += w
            if is_L:
                acc[0] -= w
            else:
                acc[gidx(gi, gj)] -= w
        else:
            v2_stop("bad g_eq tag")

    m5_c = {}
    for row in reversed(cert.get("grid_ub_rows", [])):
        v2_ok(isinstance(row, list) and len(row) >= 2, "g_ub")
        tag = row[0]
        w = v2_int(row[1], "w")
        v2_ok(w > 0, "w<=0")
        if tag == "g11_le_S":
            v2_ok(len(row) == 2, "g11")
            acc[gidx(1, 1)] += w
            rhs += w
        elif tag == "g_absorb":
            v2_ok(len(row) == 4, "g_ab")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i, j)] += w
            rhs += w * (i + j)
        elif tag == "mono_i":
            v2_ok(len(row) == 4, "mi")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i, j)] += w
            acc[gidx(i + 1, j)] -= w
        elif tag == "mono_j":
            v2_ok(len(row) == 4, "mj")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i, j)] += w
            acc[gidx(i, j + 1)] -= w
        elif tag == "conc_i":
            v2_ok(len(row) == 4, "ci")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i + 2, j)] += w
            acc[gidx(i, j)] += w
            acc[gidx(i + 1, j)] -= 2 * w
        elif tag == "conc_j":
            v2_ok(len(row) == 4, "cj")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i, j + 2)] += w
            acc[gidx(i, j)] += w
            acc[gidx(i, j + 1)] -= 2 * w
        elif tag == "madiman2d":
            v2_ok(len(row) == 4, "mad")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[gidx(i + 1, j + 1)] += w
            acc[gidx(i, j)] += w
            acc[gidx(i + 1, j)] -= w
            acc[gidx(i, j + 1)] -= w
        elif tag == "link":
            v2_ok(len(row) == 4, "lnk")
            i, j = v2_int(row[2], "i"), v2_int(row[3], "j")
            acc[0] += w
            acc[gidx(i, j)] += w
            acc[gidx(i + 1, j)] -= w
            acc[gidx(i, j + 1)] -= w
        elif tag in ("m5_new", "m5_new_sw"):
            v2_ok(len(row) == 5, "m5n")
            km, si, sj = v2_int(row[2], "km"), v2_int(row[3], "si"), v2_int(row[4], "sj")
            if km not in m5_c:
                m5_c[km] = v2_m5_grid_vec(km)
            y = m5_c[km]
            if tag == "m5_new":
                sl = (
                    0, gidx(1, 0), gidx(0, 1), gidx(2, 0), gidx(1, 1), gidx(0, 2),
                    gidx(si, sj), gidx(si + 1, sj), gidx(si, sj + 1),
                    gidx(si + 2, sj), gidx(si + 1, sj + 1), gidx(si, sj + 2),
                )
            else:
                sl = (
                    0, gidx(0, 1), gidx(1, 0), gidx(0, 2), gidx(1, 1), gidx(2, 0),
                    gidx(si, sj), gidx(si, sj + 1), gidx(si + 1, sj),
                    gidx(si, sj + 2), gidx(si + 1, sj + 1), gidx(si + 2, sj),
                )
            for k_i in range(12):
                if y[k_i] != 0:
                    acc[sl[k_i]] += w * y[k_i]
        else:
            v2_stop("bad g_ub tag")

    for k in range(1, len(acc)):
        v2_ok(acc[k] == 0, "nonzero slot " + str(k))
    v2_ok(acc[0] == P_int, "P_int mismatch")
    v2_ok(rhs == Q_int, "Q_int mismatch")

    lam_r, lam_d = v2_fmt_ratio(Q_int, P_int, 15)
    c3a_r, c3a_d = v2_fmt_ratio(2 * Q_int - P_int, Q_int, 15)
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    return {
        "P_int": P_int,
        "Q_int": Q_int,
        "lambda": lam_r,
        "lambda_dec": lam_d,
        "C_3a": c3a_r,
        "C_3a_dec": c3a_d,
        "subs": ns,
        "elapsed_ms": elapsed_ms,
    }


def main():
    v2_ok(len(sys.argv) >= 2, "Usage: verify_c3a_v2.py <cert.json>")
    res = v2_verify_cert(sys.argv[1])
    print("V2_PASS:", res)


if __name__ == "__main__":
    main()
