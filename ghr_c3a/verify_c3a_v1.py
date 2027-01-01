"""
Standalone zero-float, zero-division, zero-assert Verifier V1 for Problem 3a
(Gyarmati-Hennecart-Ruzsa sum-difference constant C_3a) across ALL finite abelian groups.

Orthogonal V1 design:
- Uses fractions.Fraction for exact rational bound formatting and comparison
- Direct CMI-expansion derivation of M5/M5Sw/C5/C5Sw/DFZ7 and shifted grid family M5_new/M5_new_sw
- Enforces strict scale == 1 (all finite abelian groups, zero 2-torsion assumption)
- Left-to-right exact integer dual accumulation over grid and 3-copy Z^6 subspace variables
"""

import json
import sys
import time
from fractions import Fraction

V1_DIM = 6

V1_ANCHORS = (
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

V1_ANCHOR_SPECS = (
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

V1_UNLOCKS = (
    ((1, -1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)),
    ((0, 0, 1, -1, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0)),
    ((0, 0, 0, 0, 1, -1), (0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1)),
)

V1_S3_PERMS = frozenset({
    (0, 1, 2, 3, 4, 5),
    (0, 1, 4, 5, 2, 3),
    (2, 3, 0, 1, 4, 5),
    (2, 3, 4, 5, 0, 1),
    (4, 5, 0, 1, 2, 3),
    (4, 5, 2, 3, 0, 1),
})

V1_SUPPORT_TARGETS = tuple(
    (tuple(1 if j == 2 * a or j == 2 * b + 1 else 0 for j in range(6)),)
    for a in range(3)
    for b in range(3)
)


def v1_err(msg):
    raise ValueError("V1_FAIL: " + msg)


def v1_req(cond, msg):
    if not cond:
        v1_err(msg)


def v1_ban_float(s):
    v1_err("Float banned in JSON: " + s)


def v1_ban_const(s):
    v1_err("Constant banned in JSON: " + s)


def v1_ban_dup(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            v1_err("Duplicate JSON key: " + str(k))
        out[k] = v
    return out


def v1_read_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    return json.loads(
        raw,
        parse_float=v1_ban_float,
        parse_constant=v1_ban_const,
        object_pairs_hook=v1_ban_dup,
    )


def v1_int(x, lbl):
    v1_req(type(x) is int, lbl + " must be int")
    return x


def v1_lincomb(coeffs, rows):
    v1_req(isinstance(coeffs, list) and len(coeffs) == len(rows), "lincomb length mismatch")
    acc = [0, 0, 0, 0, 0, 0]
    for c, r in zip(coeffs, rows):
        v1_int(c, "coeff")
        if c != 0:
            for j in range(V1_DIM):
                acc[j] += c * r[j]
    return tuple(acc)


def v1_check_wit(target_rows, source_rows, wit, max_scale):
    v1_req(isinstance(wit, dict), "witness not dict")
    unlocks = wit.get("unlocks")
    exprs = wit.get("exprs")
    v1_req(isinstance(unlocks, list) and isinstance(exprs, list), "witness missing fields")
    cur = [tuple(r) for r in source_rows]
    for step in unlocks:
        v1_req(isinstance(step, list) and len(step) == 3, "bad unlock step")
        cid = v1_int(step[0], "cid")
        sc = v1_int(step[1], "sc")
        v1_req(cid in (0, 1, 2), "cid out of range")
        v1_req(1 <= sc <= max_scale, "unlock scale out of range")
        dv, xv, yv = V1_UNLOCKS[cid]
        lhs = v1_lincomb(step[2], cur)
        rhs = tuple(sc * z for z in dv)
        v1_req(lhs == rhs, "unlock check failed")
        cur.append(xv)
        cur.append(yv)
    v1_req(len(exprs) == len(target_rows), "expr count mismatch")
    for tv, ex in zip(target_rows, exprs):
        v1_req(isinstance(ex, list) and len(ex) == 2, "bad expr entry")
        sc = v1_int(ex[0], "expr scale")
        v1_req(1 <= sc <= max_scale, "expr scale out of range")
        lhs = v1_lincomb(ex[1], cur)
        rhs = tuple(sc * z for z in tv)
        v1_req(lhs == rhs, "expr check failed")


def v1_cmi_add(acc, x, y, z, w):
    acc[x | z] = acc.get(x | z, 0) + w
    acc[y | z] = acc.get(y | z, 0) + w
    acc[x | y | z] = acc.get(x | y | z, 0) - w
    if z != 0:
        acc[z] = acc.get(z, 0) - w


def v1_ing_add(acc, p, q, r, s, w):
    v1_cmi_add(acc, p, q, 0, -w)
    v1_cmi_add(acc, p, q, r, w)
    v1_cmi_add(acc, p, q, s, w)
    v1_cmi_add(acc, r, s, 0, w)


def v1_ns5_masks(fam, k):
    v1_int(k, "ns5 k")
    v1_req(k >= 1, "ns5 k < 1")
    acc = {}
    c2 = (k * (k - 1)) // 2
    if fam == "M5":
        v1_ing_add(acc, 1, 2, 4, 8, k)
        v1_cmi_add(acc, 2, 16, 1, 1)
        v1_cmi_add(acc, 1, 16, 2, k)
        v1_cmi_add(acc, 1, 2, 16, k)
        if c2:
            v1_cmi_add(acc, 1, 4, 2, c2)
            v1_cmi_add(acc, 1, 2, 4, c2)
    elif fam == "M5Sw":
        v1_ing_add(acc, 1, 4, 2, 8, k)
        v1_cmi_add(acc, 2, 16, 1, 1)
        v1_cmi_add(acc, 1, 16, 2, k)
        v1_cmi_add(acc, 1, 2, 16, k)
        if c2:
            v1_cmi_add(acc, 1, 4, 2, c2)
            v1_cmi_add(acc, 1, 2, 4, c2)
    elif fam == "C5":
        v1_ing_add(acc, 1, 2, 4, 8, k)
        v1_cmi_add(acc, 1, 2, 16, 1)
        v1_cmi_add(acc, 1, 16, 2, k)
        v1_cmi_add(acc, 2, 16, 1, k)
        if c2:
            v1_cmi_add(acc, 1, 4, 2, c2)
            v1_cmi_add(acc, 2, 4, 1, c2)
    elif fam == "C5Sw":
        v1_ing_add(acc, 1, 4, 2, 8, k)
        v1_cmi_add(acc, 1, 2, 16, 1)
        v1_cmi_add(acc, 1, 16, 2, k)
        v1_cmi_add(acc, 2, 16, 1, k)
        if c2:
            v1_cmi_add(acc, 1, 4, 2, c2)
            v1_cmi_add(acc, 2, 4, 1, c2)
    else:
        v1_err("unknown ns5 family " + str(fam))
    return {m: c for m, c in acc.items() if c != 0}


def v1_dfz7_masks():
    # Dougherty-Freiling-Zeger (2011) DFZ_7 >= 0:
    # 2*Ing(1,2;4,8) + 3*I(1;2|4) + 2*I(1;4|2) + I(2;4|1)
    acc = {}
    v1_ing_add(acc, 1, 2, 4, 8, 2)
    v1_cmi_add(acc, 1, 2, 4, 3)
    v1_cmi_add(acc, 1, 4, 2, 2)
    v1_cmi_add(acc, 2, 4, 1, 1)
    return {m: c for m, c in acc.items() if c != 0}


def v1_m5_new_coeffs(k_m):
    mc = v1_ns5_masks("M5", k_m)
    m4_anc = {
        1: {10: 1},
        2: {0: 1},
        3: {0: 1, 8: 1},
        4: {9: 1},
        5: {0: 1, 7: 1},
        6: {0: 1, 7: 1},
        7: {0: 2, 6: 1},
        8: {4: 1},
        9: {4: 1, 6: 1},
        10: {0: 1, 2: 1},
        11: {0: 1, 2: 1, 6: 1},
        12: {0: 1, 1: 1, 9: 1, 3: -1},
    }
    v1_req(mc.get(12, 0) < 0, "M5 mask 12 must be negative")
    y = [0] * 12
    for mk, cf in mc.items():
        m4 = (mk & 15) | (4 if (mk & 16) else 0)
        v1_req(m4 in m4_anc, "unexpected mask in M5_new")
        for sl, sc in m4_anc[m4].items():
            y[sl] += (-cf) * sc
    return y


def v1_block_mask(rows):
    m = 0
    for r in rows:
        if r[0] != 0 or r[1] != 0:
            m |= 1
        if r[2] != 0 or r[3] != 0:
            m |= 2
        if r[4] != 0 or r[5] != 0:
            m |= 4
    return m


def v1_dec_str(frac, digits=15):
    q, r = divmod(frac.numerator, frac.denominator)
    sc = (r * (10 ** digits)) // frac.denominator
    return str(q) + "." + str(sc).zfill(digits)


def v1_verify_cert(cert_path):
    t0 = time.monotonic()
    cert = v1_read_json(cert_path)
    v1_req(isinstance(cert, dict), "cert not dict")
    N_grid = v1_int(cert.get("grid_N"), "grid_N")
    v1_req(3 <= N_grid <= 100, "grid_N out of range")
    max_scale = v1_int(cert.get("max_witness_scale"), "max_witness_scale")
    v1_req(max_scale == 1, "strictly all-abelian scale=1 required")
    P_int = v1_int(cert.get("P_int"), "P_int")
    Q_int = v1_int(cert.get("Q_int"), "Q_int")
    v1_req(P_int > 0 and Q_int > 0, "P_int/Q_int non-positive")

    subs_raw = cert.get("subs")
    v1_req(isinstance(subs_raw, list) and len(subs_raw) >= 10, "subs invalid")
    subs = []
    for u, rows in enumerate(subs_raw):
        v1_req(isinstance(rows, list), "sub not list")
        trows = []
        for r in rows:
            v1_req(isinstance(r, list) and len(r) == V1_DIM, "bad vec6")
            trows.append(tuple(v1_int(x, "vec6") for x in r))
        subs.append(tuple(trows))
    n_sub = len(subs)

    anc_wits = cert.get("anchor_wits")
    v1_req(isinstance(anc_wits, list) and len(anc_wits) == 10, "anchor_wits len")
    for k in range(10):
        pair = anc_wits[k]
        v1_req(isinstance(pair, list) and len(pair) == 2, "anchor_wits pair")
        v1_check_wit(subs[k], V1_ANCHORS[k], pair[0], max_scale)
        v1_check_wit(V1_ANCHORS[k], subs[k], pair[1], max_scale)

    M = N_grid + 1
    n_gvar = 1 + M * M

    def gs(i, j):
        v1_req(type(i) is int and type(j) is int and 0 <= i < M and 0 <= j < M, "grid idx")
        return 1 + i * M + j

    def hs(u):
        v1_req(type(u) is int and 0 <= u < n_sub, "sub idx")
        return n_gvar + u

    lin = [0] * (n_gvar + n_sub)
    rhs_total = 0
    m5_cache = {}
    dfz7_ref = v1_dfz7_masks()

    for row in cert.get("grid_ub_rows", []):
        v1_req(isinstance(row, list) and len(row) >= 2, "bad grid_ub_row")
        tag = row[0]
        w = v1_int(row[1], "grid_ub weight")
        v1_req(w > 0, "non-positive grid_ub weight")
        if tag == "g11_le_S":
            v1_req(len(row) == 2, "g11_le_S len")
            lin[gs(1, 1)] += w
            rhs_total += w
        elif tag == "g_absorb":
            v1_req(len(row) == 4, "g_absorb len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i, j)] += w
            rhs_total += w * (i + j)
        elif tag == "mono_i":
            v1_req(len(row) == 4, "mono_i len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i, j)] += w
            lin[gs(i + 1, j)] -= w
        elif tag == "mono_j":
            v1_req(len(row) == 4, "mono_j len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i, j)] += w
            lin[gs(i, j + 1)] -= w
        elif tag == "conc_i":
            v1_req(len(row) == 4, "conc_i len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i + 2, j)] += w
            lin[gs(i, j)] += w
            lin[gs(i + 1, j)] -= 2 * w
        elif tag == "conc_j":
            v1_req(len(row) == 4, "conc_j len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i, j + 2)] += w
            lin[gs(i, j)] += w
            lin[gs(i, j + 1)] -= 2 * w
        elif tag == "madiman2d":
            v1_req(len(row) == 4, "madiman2d len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[gs(i + 1, j + 1)] += w
            lin[gs(i, j)] += w
            lin[gs(i + 1, j)] -= w
            lin[gs(i, j + 1)] -= w
        elif tag == "link":
            v1_req(len(row) == 4, "link len")
            i, j = v1_int(row[2], "i"), v1_int(row[3], "j")
            lin[0] += w
            lin[gs(i, j)] += w
            lin[gs(i + 1, j)] -= w
            lin[gs(i, j + 1)] -= w
        elif tag in ("m5_new", "m5_new_sw"):
            v1_req(len(row) == 5, "m5_new len")
            k_m = v1_int(row[2], "k_m")
            si = v1_int(row[3], "si")
            sj = v1_int(row[4], "sj")
            if k_m not in m5_cache:
                m5_cache[k_m] = v1_m5_new_coeffs(k_m)
            y12 = m5_cache[k_m]
            if tag == "m5_new":
                slots = (
                    0, gs(1, 0), gs(0, 1), gs(2, 0), gs(1, 1), gs(0, 2),
                    gs(si, sj), gs(si + 1, sj), gs(si, sj + 1),
                    gs(si + 2, sj), gs(si + 1, sj + 1), gs(si, sj + 2),
                )
            else:
                slots = (
                    0, gs(0, 1), gs(1, 0), gs(0, 2), gs(1, 1), gs(2, 0),
                    gs(si, sj), gs(si, sj + 1), gs(si + 1, sj),
                    gs(si, sj + 2), gs(si + 1, sj + 1), gs(si + 2, sj),
                )
            for idx_k in range(12):
                if y12[idx_k] != 0:
                    lin[slots[idx_k]] += w * y12[idx_k]
        else:
            v1_err("unknown grid_ub tag " + str(tag))

    for row in cert.get("grid_eq_rows", []):
        v1_req(isinstance(row, list) and len(row) >= 2, "bad grid_eq_row")
        tag = row[0]
        w = v1_int(row[1], "grid_eq weight")
        if tag == "g00":
            v1_req(len(row) == 2, "g00 len")
            lin[gs(0, 0)] += w
        elif tag == "anchor_link":
            v1_req(len(row) == 6, "anchor_link len")
            k = v1_int(row[2], "k")
            is_L = row[3]
            gi = v1_int(row[4], "gi")
            gj = v1_int(row[5], "gj")
            v1_req(0 <= k < 10 and (is_L, gi, gj) == V1_ANCHOR_SPECS[k], "bad anchor_link spec")
            lin[hs(k)] += w
            if is_L:
                lin[0] -= w
            else:
                lin[gs(gi, gj)] -= w
        else:
            v1_err("unknown grid_eq tag " + str(tag))

    for item in cert.get("grid_drops", []):
        v1_req(isinstance(item, list) and len(item) == 3, "bad grid_drop")
        i, j, w = v1_int(item[0], "i"), v1_int(item[1], "j"), v1_int(item[2], "w")
        v1_req(w > 0, "non-pos grid_drop")
        lin[gs(i, j)] -= w

    for item in cert.get("grid_absorbs", []):
        v1_req(isinstance(item, list) and len(item) == 3, "bad grid_absorb")
        i, j, w = v1_int(item[0], "i"), v1_int(item[1], "j"), v1_int(item[2], "w")
        v1_req(w > 0, "non-pos grid_absorb")
        lin[gs(i, j)] += w
        rhs_total += w * (i + j)

    for row in cert.get("cone_ub_rows", []):
        v1_req(isinstance(row, list) and len(row) >= 2, "bad cone_ub_row")
        tag = row[0]
        w = v1_int(row[1], "cone_ub w")
        v1_req(w > 0, "non-pos cone_ub w")
        if tag == "support":
            v1_req(len(row) == 5, "support len")
            u = v1_int(row[2], "u")
            sid = v1_int(row[3], "sid")
            v1_req(0 <= sid < 9, "sid range")
            v1_check_wit(subs[u], V1_SUPPORT_TARGETS[sid], row[4], max_scale)
            lin[hs(u)] += w
            rhs_total += w
        elif tag == "mono":
            v1_req(len(row) == 5, "mono len")
            ui, uj = v1_int(row[2], "ui"), v1_int(row[3], "uj")
            v1_check_wit(subs[ui], subs[uj], row[4], max_scale)
            lin[hs(ui)] += w
            lin[hs(uj)] -= w
        elif tag == "submod":
            v1_req(len(row) == 9, "submod len")
            ui, uj, ujn, umt = [v1_int(row[p], "submod u") for p in range(2, 6)]
            v1_check_wit(subs[ujn], subs[ui] + subs[uj], row[6], max_scale)
            v1_check_wit(subs[umt], subs[ui], row[7], max_scale)
            v1_check_wit(subs[umt], subs[uj], row[8], max_scale)
            lin[hs(ujn)] += w
            lin[hs(umt)] += w
            lin[hs(ui)] -= w
            lin[hs(uj)] -= w
        elif tag == "ns4_dfz7":
            v1_req(len(row) == 4, "ns4_dfz7 len")
            vs = [v1_int(x, "v4") for x in row[2]]
            v1_req(len(vs) == 4, "vs4 len")
            seen = {}
            for ent in row[3]:
                v1_req(isinstance(ent, list) and len(ent) == 5, "dfz7 ent")
                mk, cf, um = v1_int(ent[0], "mk"), v1_int(ent[1], "cf"), v1_int(ent[2], "um")
                v1_req(mk not in seen, "dup dfz7 mask")
                seen[mk] = cf
                joined = []
                for b in range(4):
                    if (mk >> b) & 1:
                        joined.extend(subs[vs[b]])
                v1_check_wit(subs[um], joined, ent[3], max_scale)
                v1_check_wit(joined, subs[um], ent[4], max_scale)
                lin[hs(um)] -= w * cf
            v1_req(seen == dfz7_ref, "dfz7 mask mismatch")
        elif tag == "ns5":
            v1_req(len(row) == 6, "ns5 len")
            fam = row[2]
            k_m = v1_int(row[3], "k_m")
            vs = [v1_int(x, "v5") for x in row[4]]
            v1_req(len(vs) == 5, "vs5 len")
            ref = v1_ns5_masks(fam, k_m)
            seen = {}
            for ent in row[5]:
                v1_req(isinstance(ent, list) and len(ent) == 5, "ns5 ent")
                mk, cf, um = v1_int(ent[0], "mk"), v1_int(ent[1], "cf"), v1_int(ent[2], "um")
                v1_req(mk not in seen, "dup ns5 mask")
                seen[mk] = cf
                joined = []
                for b in range(5):
                    if (mk >> b) & 1:
                        joined.extend(subs[vs[b]])
                v1_check_wit(subs[um], joined, ent[3], max_scale)
                v1_check_wit(joined, subs[um], ent[4], max_scale)
                lin[hs(um)] -= w * cf
            v1_req(seen == ref, "ns5 mask mismatch")
        else:
            v1_err("unknown cone_ub tag " + str(tag))

    for row in cert.get("cone_eq_rows", []):
        v1_req(isinstance(row, list) and len(row) >= 2, "bad cone_eq_row")
        tag = row[0]
        w = v1_int(row[1], "cone_eq w")
        if tag == "zero":
            v1_req(len(row) == 3, "zero len")
            u = v1_int(row[2], "u")
            v1_req(len(subs[u]) == 0, "zero sub non-empty")
            lin[hs(u)] += w
        elif tag == "perm":
            v1_req(len(row) == 7, "perm len")
            ua, ub = v1_int(row[2], "ua"), v1_int(row[3], "ub")
            perm = tuple(v1_int(x, "perm") for x in row[4])
            v1_req(perm in V1_S3_PERMS, "invalid S3 perm")
            prows = [tuple(r[perm[c]] for c in range(V1_DIM)) for r in subs[ua]]
            v1_check_wit(subs[ub], prows, row[5], max_scale)
            v1_check_wit(prows, subs[ub], row[6], max_scale)
            lin[hs(ua)] += w
            lin[hs(ub)] -= w
        elif tag == "indep":
            v1_req(len(row) == 7, "indep len")
            ujid, ui, uj = v1_int(row[2], "ujid"), v1_int(row[3], "ui"), v1_int(row[4], "uj")
            v1_req((v1_block_mask(subs[ui]) & v1_block_mask(subs[uj])) == 0, "indep blocks overlap")
            joined = subs[ui] + subs[uj]
            v1_check_wit(subs[ujid], joined, row[5], max_scale)
            v1_check_wit(joined, subs[ujid], row[6], max_scale)
            lin[hs(ujid)] += w
            lin[hs(ui)] -= w
            lin[hs(uj)] -= w
        else:
            v1_err("unknown cone_eq tag " + str(tag))

    for item in cert.get("cone_drops", []):
        v1_req(isinstance(item, list) and len(item) == 2, "bad cone_drop")
        u, w = v1_int(item[0], "u"), v1_int(item[1], "w")
        v1_req(w > 0, "non-pos cone_drop")
        lin[hs(u)] -= w

    for item in cert.get("cone_absorbs", []):
        v1_req(isinstance(item, list) and len(item) == 2, "bad cone_absorb")
        u, w = v1_int(item[0], "u"), v1_int(item[1], "w")
        v1_req(w > 0, "non-pos cone_absorb")
        lin[hs(u)] += w
        lin[0] -= 3 * w

    for idx in range(1, len(lin)):
        v1_req(lin[idx] == 0, "nonzero residual at slot " + str(idx))
    v1_req(lin[0] == P_int, "P_int mismatch")
    v1_req(rhs_total == Q_int, "Q_int mismatch")

    lam_f = Fraction(Q_int, P_int)
    c3a_f = Fraction(2 * Q_int - P_int, Q_int)
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    return {
        "P_int": P_int,
        "Q_int": Q_int,
        "lambda": str(lam_f.numerator) + "/" + str(lam_f.denominator),
        "lambda_dec": v1_dec_str(lam_f, 15),
        "C_3a": str(c3a_f.numerator) + "/" + str(c3a_f.denominator),
        "C_3a_dec": v1_dec_str(c3a_f, 15),
        "subs": n_sub,
        "elapsed_ms": elapsed_ms,
    }


def main():
    v1_req(len(sys.argv) >= 2, "Usage: verify_c3a_v1.py <cert.json>")
    res = v1_verify_cert(sys.argv[1])
    print("V1_PASS:", res)


if __name__ == "__main__":
    main()
