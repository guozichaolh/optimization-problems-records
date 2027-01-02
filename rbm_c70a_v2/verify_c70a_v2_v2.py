#!/usr/bin/env python3
"""
Standalone Zero-Float Pure-Stdlib Verifier V2 for C_70a v2 (Guo2027-70a-v2):
  Milman's Reverse Brunn-Minkowski Constant C_70 < 347/200 = 1.735
  Companion Symmetric Slicing Constant L_sym < 296857/1000000 = 0.296857.

Engine V2 design (algorithmically orthogonal to V1, zero shared non-main defs):
  - `fractions` module BANNED; uses raw (num, den) integer pairs + decimal
    fixed-point S = 10^75 outward-rounded interval arithmetic.
  - Exact symbolic 1D-collapsibility proof via independent integer bivariate
    expansion + Mobius-Descartes sign-variation positivity on every univariate
    y-slice (both [0, 1] and [1, inf)).
  - Exact decimal 10^75 outward-rounded dual-interval TERNARY (3-way) MVT
    subdivision for all four global inequalities (op_L, op_R, env_L, env_R).
  - Stormer-Gauss 3-term pi + decimal 10^75 binary-squaring exp.

Zero float literals, zero ast.Div, zero assert statements, zero fractions import.
"""
import hashlib
import json
import os
import sys

SOTA_C70_PAIR = (216899, 125000)  # Guo2027-70a (PR #1783, 1.735192*)
DEC_DIGITS = 75
DEC_ONE = 10 ** DEC_DIGITS


def check_gate(flag, reason):
    if not flag:
        raise RuntimeError(f"V2 CHECK FAILED: {reason}")


def _forbid_float(raw):
    raise RuntimeError(f"Float literal disallowed: {raw}")


def _forbid_const(raw):
    raise RuntimeError(f"Non-finite JSON constant disallowed: {raw}")


def _forbid_dup_keys(items):
    box = {}
    for key, val in items:
        if key in box:
            raise RuntimeError(f"Duplicate JSON key: {key}")
        box[key] = val
    return box


def read_json_strict(filepath):
    with open(filepath, "rb") as stream:
        blob = stream.read()
    sha_hex = hashlib.sha256(blob).hexdigest()
    obj = json.loads(
        blob.decode("utf-8"),
        parse_float=_forbid_float,
        parse_constant=_forbid_const,
        object_pairs_hook=_forbid_dup_keys,
    )
    return obj, sha_hex


# --- Raw integer-pair exact rational arithmetic (no fractions module) ---

def igcd(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def q_norm(n, d):
    check_gate(d != 0, "Zero denominator in rational pair")
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return (0, 1)
    g = igcd(n, d)
    return (n // g, d // g)


def read_rat_pair(raw, tag):
    check_gate(isinstance(raw, list) and len(raw) == 2, f"{tag}: expected [n, d]")
    n, d = raw[0], raw[1]
    check_gate(
        isinstance(n, int) and not isinstance(n, bool)
        and isinstance(d, int) and not isinstance(d, bool),
        f"{tag}: non-integer pair",
    )
    check_gate(d > 0, f"{tag}: denominator must be positive")
    return q_norm(n, d)


def q_add(a, b):
    return q_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def q_sub(a, b):
    return q_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def q_mul(a, b):
    return q_norm(a[0] * b[0], a[1] * b[1])


def q_div(a, b):
    check_gate(b[0] != 0, "Division by zero rational")
    return q_norm(a[0] * b[1], a[1] * b[0])


def q_lt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def q_gt(a, b):
    return a[0] * b[1] > b[0] * a[1]


# --- Outward-rounded decimal 10^75 fixed-point & Dual Intervals ---

def dfloor(a, b):
    check_gate(b > 0, "dfloor requires b > 0")
    return a // b


def dceil(a, b):
    check_gate(b > 0, "dceil requires b > 0")
    return -((-a) // b)


def pair_to_dec_iv(qp):
    num = qp[0] * DEC_ONE
    den = qp[1]
    return (dfloor(num, den), dceil(num, den))


def dec_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def dec_sub(u, v):
    return (u[0] - v[1], u[1] - v[0])


def dec_mul(u, v):
    c0 = u[0] * v[0]
    c1 = u[0] * v[1]
    c2 = u[1] * v[0]
    c3 = u[1] * v[1]
    return (dfloor(min(c0, c1, c2, c3), DEC_ONE), dceil(max(c0, c1, c2, c3), DEC_ONE))


def dec_scale(u, k):
    if k >= 0:
        return (u[0] * k, u[1] * k)
    return (u[1] * k, u[0] * k)


def dec_div_pos(u, v):
    check_gate(v[0] > 0, "dec_div_pos requires positive denominator")
    if u[0] >= 0:
        return (dfloor(u[0] * DEC_ONE, v[1]), dceil(u[1] * DEC_ONE, v[0]))
    if u[1] <= 0:
        return (dfloor(u[0] * DEC_ONE, v[0]), dceil(u[1] * DEC_ONE, v[1]))
    return (dfloor(u[0] * DEC_ONE, v[0]), dceil(u[1] * DEC_ONE, v[0]))


def dec_pow_nonneg(u, n):
    if n == 0:
        return (DEC_ONE, DEC_ONE)
    r_lo, r_hi = DEC_ONE, DEC_ONE
    b_lo, b_hi = u[0], u[1]
    e = n
    while e > 0:
        if e & 1:
            r_lo = dfloor(r_lo * b_lo, DEC_ONE)
            r_hi = dceil(r_hi * b_hi, DEC_ONE)
        e >>= 1
        if e:
            b_lo = dfloor(b_lo * b_lo, DEC_ONE)
            b_hi = dceil(b_hi * b_hi, DEC_ONE)
    return (r_lo, r_hi)


def dd_const(iv):
    return (iv, (0, 0))


def dd_add(a, b):
    return (dec_add(a[0], b[0]), dec_add(a[1], b[1]))


def dd_sub(a, b):
    return (dec_sub(a[0], b[0]), dec_sub(a[1], b[1]))


def dd_mul(a, b):
    v = dec_mul(a[0], b[0])
    d = dec_add(dec_mul(a[1], b[0]), dec_mul(a[0], b[1]))
    return (v, d)


def dd_div_pos(a, b):
    v = dec_div_pos(a[0], b[0])
    num = dec_sub(dec_mul(a[1], b[0]), dec_mul(a[0], b[1]))
    den = dec_mul(b[0], b[0])
    d = dec_div_pos(num, den)
    return (v, d)


def dd_pow_nonneg(a, n):
    if n == 0:
        return ((DEC_ONE, DEC_ONE), (0, 0))
    if n == 1:
        return a
    am1 = dec_pow_nonneg(a[0], n - 1)
    v = dec_mul(am1, a[0])
    d = dec_mul(dec_scale(am1, n), a[1])
    return (v, d)


def dd_horner(coeffs_iv, x_dd):
    v = coeffs_iv[-1]
    d = (0, 0)
    for idx in range(len(coeffs_iv) - 2, -1, -1):
        v, d = dd_mul((v, d), x_dd)
        v = dec_add(v, coeffs_iv[idx])
    return (v, d)


# --- Mobius-Descartes sign-variation positivity for 1D-collapsibility y-slices ---

def zpoly_strip(cs):
    out = list(cs)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def zpoly_sum(a, b, s=1):
    m = max(len(a), len(b))
    res = [0] * m
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += s * b[i]
    return zpoly_strip(res)


def zpoly_prod(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return zpoly_strip(res)


def zpoly_eval_pair(cs, num, den):
    deg = len(cs) - 1
    acc = 0
    dp = 1
    np = [1] * (deg + 1)
    for i in range(1, deg + 1):
        np[i] = np[i - 1] * num
    for i in range(deg, -1, -1):
        acc += cs[i] * np[i] * dp
        dp *= den
    return acc


def mobius_transform_coeffs(cs, lo, hi, den):
    """Exact integer coefficients of den^d * (z+1)^d * P((lo*z + hi)/(den*(z+1))) in z >= 0.
    If all coefficients are >= 0, Descartes' rule certifies P(x) >= 0 on [lo/den, hi/den]!
    """
    deg = len(cs) - 1
    # Compute sum_{k=0}^d cs[k] * (lo*z + hi)^k * (den*z + den)^{d-k}
    pow_a = [[1]]
    for _ in range(deg):
        pow_a.append(zpoly_prod(pow_a[-1], [hi, lo]))
    pow_b = [[1]]
    for _ in range(deg):
        pow_b.append(zpoly_prod(pow_b[-1], [den, den]))
    acc = [0] * (deg + 1)
    for k, ck in enumerate(cs):
        if ck == 0:
            continue
        term = zpoly_prod(pow_a[k], pow_b[deg - k])
        for j, tj in enumerate(term):
            acc[j] += ck * tj
    return acc


def certify_mobius_descartes_01(cs_in, tag, node_cap=512):
    cs = zpoly_strip(cs_in)
    while len(cs) > 1 and cs[0] == 0:
        cs.pop(0)
    check_gate(cs[0] >= 0, f"{tag}: negative at 0")
    while len(cs) > 1 and sum(cs) == 0:
        q = [0] * (len(cs) - 1)
        q[0] = cs[0]
        for i in range(1, len(q)):
            q[i] = cs[i] + q[i - 1]
        cs = zpoly_strip(q)
    check_gate(sum(cs) >= 0, f"{tag}: negative at 1")
    work = [(0, 1, 1)]
    nodes = 0
    while work:
        lo, hi, den = work.pop()
        mc = mobius_transform_coeffs(cs, lo, hi, den)
        if min(mc) >= 0:
            nodes += 1
            continue
        mid = lo + hi
        den2 = den * 2
        check_gate(zpoly_eval_pair(cs, mid, den2) >= 0, f"{tag}: negative at {mid}/{den2}")
        check_gate(nodes + len(work) < node_cap, f"{tag}: exceeded Mobius-Descartes cap")
        work.append((mid, hi * 2, den2))
        work.append((lo * 2, mid, den2))
    return nodes


# --- Independent symbolic 1D-collapsibility proof ---

def binom_int(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def spec_pq(kind):
    if kind == "const":
        return (0, 0)
    if kind == "lin1":
        return (2, 2)
    if kind == "lin2":
        return (4, 2)
    if kind == "h5_15":
        return (3, 5)
    if kind == "h7_2":
        return (4, 7)
    raise RuntimeError(f"Unsupported kind: {kind}")


def audit_1d_collapsible_md(kind, k):
    if kind == "const":
        check_gate(k == 0, "const requires k=0")
        return 0
    check_gate(isinstance(k, int) and not isinstance(k, bool) and 1 <= k <= 32, f"Bad k={k}")
    p2, q2 = spec_pq(kind)
    m2 = q2 * k + p2
    c2 = p2 * (p2 + 2)
    c0 = m2 * (m2 + 2)
    c1 = (m2 + 2) * (p2 + m2) + q2 * p2 - q2 * (k + 1) * m2
    check_gate(c2 > 0 and c0 > 0 and c1 >= 0, f"Cond(2) failed for {kind}(k={k})")

    s_seq = [[2], [2, 1]]
    u_seq = [[0], [1]]
    lim = max(m2, q2)
    for _ in range(2, lim + 1):
        s_seq.append(zpoly_sum(zpoly_prod([2, 1], s_seq[-1]), s_seq[-2], -1))
        u_seq.append(zpoly_sum(zpoly_prod([2, 1], u_seq[-1]), u_seq[-2], -1))

    left_map = {}
    for j in range(k + 1):
        w_j = 2 * binom_int(k, j)
        up = [w_j * c for c in u_seq[m2 - q2 * j]]
        for i in range(k + 2):
            w_i = binom_int(k + 1, i)
            left_map[j + i] = zpoly_sum(left_map.get(j + i, [0]), [w_i * c for c in up])

    # Binary exponentiation for (X^2 + S_{q2}(y)*X + 1)^k
    def bmul(bm1, bm2):
        out = {}
        for d1, p1 in bm1.items():
            for d2, p2p in bm2.items():
                out[d1 + d2] = zpoly_sum(out.get(d1 + d2, [0]), zpoly_prod(p1, p2p))
        return out

    q_pow = {0: [1]}
    q_base = {0: [1], 1: s_seq[q2], 2: [1]}
    ek = k
    while ek > 0:
        if ek & 1:
            q_pow = bmul(q_pow, q_base)
        ek >>= 1
        if ek:
            q_base = bmul(q_base, q_base)

    right_map = {}
    for dx, py in q_pow.items():
        py2 = zpoly_prod(py, [2, 1])
        right_map[dx] = zpoly_sum(right_map.get(dx, [0]), [m2 * c for c in py2])
        right_map[dx + 1] = zpoly_sum(right_map.get(dx + 1, [0]), [p2 * c for c in py2])

    max_x = max(max(left_map.keys()), max(right_map.keys()))
    max_y = max(max(len(v) for v in left_map.values()), max(len(v) for v in right_map.values())) - 1

    total_nodes = 0
    for dy in range(max_y + 1):
        row = []
        for dx in range(max_x + 1):
            lp = left_map.get(dx, [0])
            rp = right_map.get(dx, [0])
            row.append((lp[dy] if dy < len(lp) else 0) - (rp[dy] if dy < len(rp) else 0))
        row = zpoly_strip(row)
        if all(c >= 0 for c in row):
            continue
        total_nodes += certify_mobius_descartes_01(row, f"MD_{kind}_k{k}_y{dy}_01")
        total_nodes += certify_mobius_descartes_01(list(reversed(row)), f"MD_{kind}_k{k}_y{dy}_inf")
    return total_nodes


# --- Raw integer-pair polynomial builder for R_L(w) and v^2 R_R(u) ---

def qp_mul(a, b):
    res = [(0, 1)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x[0] != 0:
            for j, y in enumerate(b):
                if y[0] != 0:
                    res[i + j] = q_add(res[i + j], q_mul(x, y))
    return res


def qp_add(a, b):
    m = max(len(a), len(b))
    res = [(0, 1)] * m
    for i in range(len(a)):
        res[i] = q_add(res[i], a[i])
    for i in range(len(b)):
        res[i] = q_add(res[i], b[i])
    return res


def construct_wu_surrogates(M):
    check_gate(isinstance(M, int) and not isinstance(M, bool) and 1 <= M <= 12, f"Bad M={M}")
    S = [(0, 1)] * (2 * M)
    for j in range(M):
        S[2 * j] = (1, 2 * j + 1)
    ql = qp_mul([(1, 1), (-2, 1), (1, 1)], S)
    dl = [q_sub((1, 1), ql[0])] + [(-c[0], c[1]) for c in ql[1:]]
    check_gate(dl[0][0] == 0, "R_L(w) cancellation failed")
    p_rl = qp_mul([(1, 4), (1, 2), (1, 4)], dl[1:])

    qr = qp_mul([(1, 1), (2, 1), (1, 1)], S)
    dr = [q_sub(qr[0], (1, 1))] + list(qr[1:])
    check_gate(dr[0][0] == 0, "R_R(u) cancellation failed")
    b1 = qp_mul([(1, 1), (-1, 1)], dr[1:])
    tr = [(0, 1)] * (2 * M - 1) + [(1, 2 * M + 1), (1, 2 * M + 1)]
    p_rr = qp_mul([(1, 4), (-3, 4), (3, 4), (-1, 4)], qp_add(b1, tr))
    return p_rl, p_rr


# --- Decimal 10^75 dual-interval zero-cancellation evaluators ---

def dd_yt(t_dd, q2, d_iv):
    a, b = t_dd[0]
    aq_lo, aq_hi = dec_pow_nonneg((a, a), q2)
    bq_lo, bq_hi = dec_pow_nonneg((b, b), q2)
    y_lo = dfloor(aq_lo * DEC_ONE, aq_hi + d_iv[1])
    y_hi = dceil(bq_hi * DEC_ONE, bq_lo + d_iv[0])
    if y_hi > DEC_ONE:
        y_hi = DEC_ONE
    tm1 = dec_pow_nonneg((a, b), q2 - 1)
    num = dec_scale(dec_mul(d_iv, tm1), q2)
    da = aq_lo + d_iv[0]
    db = bq_hi + d_iv[1]
    den = (dfloor(da * da, DEC_ONE), dceil(db * db, DEC_ONE))
    return ((y_lo, y_hi), dec_div_pos(num, den))


def dd_zv(v_dd, q2, d_iv):
    a, b = v_dd[0]
    aq_lo, aq_hi = dec_pow_nonneg((a, a), q2)
    bq_lo, bq_hi = dec_pow_nonneg((b, b), q2)
    da = DEC_ONE + dfloor(d_iv[0] * aq_lo, DEC_ONE)
    db = DEC_ONE + dceil(d_iv[1] * bq_hi, DEC_ONE)
    z_lo = dfloor(DEC_ONE * DEC_ONE, db)
    z_hi = dceil(DEC_ONE * DEC_ONE, da)
    if z_hi > DEC_ONE:
        z_hi = DEC_ONE
    vm1 = dec_pow_nonneg((a, b), q2 - 1)
    mag_n = dec_scale(dec_mul(d_iv, vm1), q2)
    den = (dfloor(da * da, DEC_ONE), dceil(db * db, DEC_ONE))
    mag = dec_div_pos(mag_n, den)
    return ((z_lo, z_hi), (-mag[1], -mag[0]))


def dd_f0_t(terms_dec, t_dd):
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_dec:
        if kind == "const":
            acc = dd_add(acc, dd_const(w_iv))
        else:
            yd = dd_yt(t_dd, q2, d_iv)
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_mul(dd_pow_nonneg(t_dd, p2), dd_pow_nonneg(yd, k))))
    return acc


def dd_r2g_t(terms_dec, t_dd):
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_dec:
        if kind == "const":
            acc = dd_add(acc, dd_const(w_iv))
        else:
            yd = dd_yt(t_dd, q2, d_iv)
            cm = dd_const(pair_to_dec_iv((m + 2, 2)))
            cq = dd_const(pair_to_dec_iv((q2 * k, 2)))
            fac = dd_sub(cm, dd_mul(cq, yd))
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_mul(dd_mul(dd_pow_nonneg(t_dd, p2), dd_pow_nonneg(yd, k)), fac)))
    return acc


def dd_v4_f0_v(terms_dec, v_dd):
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_dec:
        if kind == "const":
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_pow_nonneg(v_dd, 4)))
        else:
            zd = dd_zv(v_dd, q2, d_iv)
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_mul(dd_pow_nonneg(v_dd, 4 - p2), dd_pow_nonneg(zd, k))))
    return acc


def dd_v4_r2g_v(terms_dec, v_dd):
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_dec:
        if kind == "const":
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_pow_nonneg(v_dd, 4)))
        else:
            zd = dd_zv(v_dd, q2, d_iv)
            cm = dd_const(pair_to_dec_iv((m + 2, 2)))
            cq = dd_const(pair_to_dec_iv((q2 * k, 2)))
            fac = dd_sub(cm, dd_mul(cq, zd))
            acc = dd_add(acc, dd_mul(dd_const(w_iv), dd_mul(dd_mul(dd_pow_nonneg(v_dd, 4 - p2), dd_pow_nonneg(zd, k)), fac)))
    return acc


def certify_ternary_mvt_01(gap_dd_fn, tag, leaf_cap=12000):
    """Ternary (3-way) MVT + monotonicity subdivision on [0, DEC_ONE]."""
    stack = [(0, DEC_ONE)]
    leaves = 0
    while stack:
        a, b = stack.pop()
        v_iv, d_iv = gap_dd_fn(((a, b), (DEC_ONE, DEC_ONE)))
        if v_iv[0] >= 0:
            leaves += 1
            continue
        if d_iv[0] >= 0:
            va, _ = gap_dd_fn(((a, a), (DEC_ONE, DEC_ONE)))
            if va[0] >= 0:
                leaves += 1
                continue
        elif d_iv[1] <= 0:
            vb, _ = gap_dd_fn(((b, b), (DEC_ONE, DEC_ONE)))
            if vb[0] >= 0:
                leaves += 1
                continue
        mid = (a + b) // 2
        vm, _ = gap_dd_fn(((mid, mid), (DEC_ONE, DEC_ONE)))
        check_gate(vm[0] >= 0, f"{tag}: negative midpoint at {mid}")
        h = max(mid - a, b - mid)
        dmax = max(abs(d_iv[0]), abs(d_iv[1]))
        if vm[0] - dceil(h * dmax, DEC_ONE) >= 0:
            leaves += 1
            continue
        check_gate(b - a > 2, f"{tag}: interval collapsed at {a}")
        check_gate(leaves + len(stack) < leaf_cap, f"{tag}: exceeded {leaf_cap} ternary leaves")
        step = (b - a) // 3
        p1 = a + step
        p2 = a + 2 * step
        stack.append((p2, b))
        stack.append((p1, p2))
        stack.append((a, p1))
    return leaves


# --- Stormer-Gauss 3-term pi and decimal 10^75 binary-squaring exp ---

def dec_atan_inv(k, terms):
    lo = 0
    hi = 0
    k2 = k * k
    den = k
    for j in range(terms):
        t_lo = dfloor(DEC_ONE, (2 * j + 1) * den)
        t_hi = dceil(DEC_ONE, (2 * j + 1) * den)
        if j & 1:
            lo -= t_hi
            hi -= t_lo
        else:
            lo += t_lo
            hi += t_hi
        den *= k2
    rem = dceil(DEC_ONE, (2 * terms + 1) * den)
    if terms & 1:
        return (lo - rem, hi)
    return (lo, hi + rem)


def stormer_gauss_pi_iv():
    # pi = 24*atan(1/8) + 8*atan(1/57) + 4*atan(1/239)
    a = dec_atan_inv(8, 45)
    b = dec_atan_inv(57, 25)
    c = dec_atan_inv(239, 18)
    lo = 24 * a[0] + 8 * b[0] + 4 * c[0]
    hi = 24 * a[1] + 8 * b[1] + 4 * c[1]
    return (lo, hi)


def dec_exp_binsq_iv(qp):
    """Outward-rounded decimal 10^75 exp(qp) via argument halving (K=12) + binary squaring."""
    check_gate(abs(qp[0]) <= qp[1], "exp argument |x| <= 1")
    K = 12
    # y = qp / 2^K
    y_iv = pair_to_dec_iv((qp[0], qp[1] << K))
    # Taylor 24 terms for exp(y) where |y| <= 1/4096
    s_iv = (DEC_ONE, DEC_ONE)
    t_iv = (DEC_ONE, DEC_ONE)
    for j in range(1, 25):
        t_iv = dec_mul(t_iv, y_iv)
        t_iv = (dfloor(t_iv[0], j), dceil(t_iv[1], j))
        s_iv = dec_add(s_iv, t_iv)
    # Remainder <= 2 * |last term|
    rem = 2 * max(abs(t_iv[0]), abs(t_iv[1]))
    res = (s_iv[0] - rem, s_iv[1] + rem)
    check_gate(res[0] > 0, "Non-positive exp base")
    for _ in range(K):
        res = (dfloor(res[0] * res[0], DEC_ONE), dceil(res[1] * res[1], DEC_ONE))
    return res


def run_v2_audit(cert_path, quiet=False):
    cert, sha = read_json_strict(cert_path)
    check_gate(cert.get("schema") == "c70a_halfint_v2", "Unexpected schema")
    M = cert["surrogate_order_M"]
    c_qp = read_rat_pair(cert["h_param_c"], "h_param_c")
    check_gate(c_qp[0] > 0, "h_param_c must be positive")

    tb = cert["target_bounds"]
    c70_qp = read_rat_pair(tb["C_70_upper"], "C_70_upper")
    lsym_qp = read_rat_pair(tb["L_sym_upper"], "L_sym_upper")
    check_gate(q_lt(c70_qp, SOTA_C70_PAIR), f"C_70_upper {c70_qp} does not beat SOTA {SOTA_C70_PAIR}")

    # 1. Symbolic 1D-collapsibility via Mobius-Descartes
    basis = cert["basis_terms"]
    check_gate(isinstance(basis, list) and len(basis) >= 1, "Empty basis_terms")
    checked_fams = {}
    terms_dec = []
    for idx, item in enumerate(basis):
        kind = item["kind"]
        k = item["k"]
        pole = read_rat_pair(item["pole"], f"basis[{idx}].pole")
        weight = read_rat_pair(item["weight"], f"basis[{idx}].weight")
        check_gate(weight[0] > 0, f"basis[{idx}]: non-positive weight")
        if kind != "const":
            check_gate(pole[0] > 0, f"basis[{idx}]: non-positive pole")
        if (kind, k) not in checked_fams:
            checked_fams[(kind, k)] = audit_1d_collapsible_md(kind, k)
        p2, q2 = spec_pq(kind)
        m = q2 * k + p2
        terms_dec.append((kind, k, p2, q2, m, pair_to_dec_iv(pole), pair_to_dec_iv(weight)))

    # 2. Construct well-conditioned w/u surrogates
    p_rl_q, p_rr_q = construct_wu_surrogates(M)
    p_rl_iv = [pair_to_dec_iv(c) for c in p_rl_q]
    p_rr_iv = [pair_to_dec_iv(c) for c in p_rr_q]
    c_dd = dd_const(pair_to_dec_iv(c_qp))
    one_dd = dd_const((DEC_ONE, DEC_ONE))

    # 3. op_L on [0, 1]
    def op_l_dd(t_dd):
        lhs = dd_r2g_t(terms_dec, t_dd)
        w_dd = dd_div_pos(dd_sub(one_dd, t_dd), dd_add(one_dd, t_dd))
        r_dd = dd_horner(p_rl_iv, w_dd)
        rb = dd_add(r_dd, dd_mul(c_dd, dd_pow_nonneg(t_dd, 2)))
        return dd_sub(lhs, dd_mul(rb, rb))

    check_gate(op_l_dd(((0, 0), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "op_L failed at 0")
    check_gate(op_l_dd(((DEC_ONE, DEC_ONE), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "op_L failed at 1")
    op_l_n = certify_ternary_mvt_01(op_l_dd, "op_L_v2")

    # 4. op_R on [0, 1]
    def op_r_dd(v_dd):
        lhs = dd_v4_r2g_v(terms_dec, v_dd)
        u_dd = dd_div_pos(dd_sub(one_dd, v_dd), dd_add(one_dd, v_dd))
        r_dd = dd_div_pos(dd_horner(p_rr_iv, u_dd), dd_pow_nonneg(dd_add(one_dd, u_dd), 2))
        rb = dd_add(r_dd, c_dd)
        return dd_sub(lhs, dd_mul(rb, rb))

    check_gate(op_r_dd(((0, 0), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "op_R failed at 0")
    check_gate(op_r_dd(((DEC_ONE, DEC_ONE), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "op_R failed at 1")
    op_r_n = certify_ternary_mvt_01(op_r_dd, "op_R_v2")

    # 5. Upper envelope
    ue = cert["upper_envelope"]
    C0 = read_rat_pair(ue["C0"], "C0")
    C1 = read_rat_pair(ue["C1"], "C1")
    C2 = read_rat_pair(ue["C2"], "C2")
    C3 = read_rat_pair(ue["C3"], "C3")
    check_gate(C0[0] > 0 and C2[0] > 0 and C3[0] >= 0, "Invalid envelope constants")
    c3_dd = dd_const(pair_to_dec_iv(C3))
    c0_m_c1_p_c2 = q_add(q_sub(C0, C1), C2)
    c1_m_2c2 = q_sub(C1, q_mul((2, 1), C2))
    ql_iv = [pair_to_dec_iv(c0_m_c1_p_c2), (0, 0), pair_to_dec_iv(c1_m_2c2), (0, 0), pair_to_dec_iv(C2)]
    qr_iv = [pair_to_dec_iv(C2), (0, 0), pair_to_dec_iv(c1_m_2c2), (0, 0), pair_to_dec_iv(c0_m_c1_p_c2)]
    odd_dd = [dd_const(pair_to_dec_iv((4, 2 * j + 1))) for j in range(M)]
    tail_dd = dd_const(pair_to_dec_iv((1, 2 * M + 1)))

    def env_l_dd(t_dd):
        q_dd = dd_horner(ql_iv, t_dd)
        w_dd = dd_div_pos(dd_sub(one_dd, t_dd), dd_add(one_dd, t_dd))
        w2_dd = dd_mul(w_dd, w_dd)
        s_dd = ((0, 0), (0, 0))
        wp = w_dd
        for j in range(M):
            s_dd = dd_add(s_dd, dd_mul(odd_dd[j], wp))
            if j + 1 < M:
                wp = dd_mul(wp, w2_dd)
        e_dd = dd_add(dd_sub(dd_pow_nonneg(t_dd, 2), one_dd), s_dd)
        return dd_sub(dd_add(q_dd, dd_mul(c3_dd, e_dd)), dd_f0_t(terms_dec, t_dd))

    check_gate(env_l_dd(((0, 0), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "env_L failed at 0")
    check_gate(env_l_dd(((DEC_ONE, DEC_ONE), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "env_L failed at 1")
    env_l_n = certify_ternary_mvt_01(env_l_dd, "env_L_v2")

    def env_r_dd(v_dd):
        q_dd = dd_horner(qr_iv, v_dd)
        u_dd = dd_div_pos(dd_sub(one_dd, v_dd), dd_add(one_dd, v_dd))
        u2_dd = dd_mul(u_dd, u_dd)
        s_dd = ((0, 0), (0, 0))
        up = u_dd
        for j in range(M):
            s_dd = dd_add(s_dd, dd_mul(odd_dd[j], up))
            up = dd_mul(up, u2_dd)
        v2 = dd_pow_nonneg(v_dd, 2)
        v3 = dd_mul(v2, v_dd)
        v4 = dd_mul(v2, v2)
        vp1_2 = dd_pow_nonneg(dd_add(one_dd, v_dd), 2)
        tail = dd_mul(tail_dd, dd_mul(v3, dd_mul(vp1_2, up)))
        e_dd = dd_sub(dd_sub(dd_sub(v2, v4), dd_mul(v4, s_dd)), tail)
        return dd_sub(dd_add(q_dd, dd_mul(c3_dd, e_dd)), dd_v4_f0_v(terms_dec, v_dd))

    check_gate(env_r_dd(((0, 0), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "env_R failed at 0")
    check_gate(env_r_dd(((DEC_ONE, DEC_ONE), (DEC_ONE, DEC_ONE)))[0][0] >= 0, "env_R failed at 1")
    env_r_n = certify_ternary_mvt_01(env_r_dd, "env_R_v2")

    # 6. Quadratic envelope in raw integer pairs
    eqe = cert["entropy_quadratic_envelope"]
    v0 = read_rat_pair(eqe["v0"], "v0")
    j0 = read_rat_pair(eqe["j0"], "j0")
    check_gate(v0[0] > 0 and j0[0] > 0, "v0 and j0 must be positive")
    B = q_sub(q_mul((2, 1), c_qp), q_mul(C3, (1, 2)))
    Q2 = q_add(q_sub(q_mul((2, 1), C2), q_mul(q_mul((2, 1), c_qp), C3)), q_mul(q_mul(C3, C3), (1, 4)))
    D = q_sub(B, q_div((1, 1), q_add((3, 1), v0)))
    disc = q_add(q_sub(q_mul(q_mul((4, 1), Q2), q_mul(j0, j0)), q_mul(q_mul((4, 1), D), q_mul(C0, j0))), q_mul(C0, C0))
    check_gate(B[0] > 0 and Q2[0] > 0 and D[0] > 0, "Quadratic envelope positivity failed")
    check_gate(q_gt(q_mul(D, D), Q2), "D^2 <= Q2")
    check_gate(disc[0] < 0, f"disc_j >= 0: {disc}")

    # 7. Final transcendental bounds via Stormer-Gauss pi and binary-squaring exp
    pref_sq = pair_to_dec_iv(q_mul((2, 1), q_add((1, 1), q_mul(v0, (1, 3)))))
    shift = q_div(v0, q_mul((2, 1), q_add((3, 1), v0)))
    exp_arg = q_sub(j0, shift)
    exp_iv = dec_exp_binsq_iv(exp_arg)
    exp_sq_hi = dceil(exp_iv[1] * exp_iv[1], DEC_ONE)
    c70_sq_hi = dceil(pref_sq[1] * exp_sq_hi, DEC_ONE)
    c70_ub_sq_lo = pair_to_dec_iv(q_mul(c70_qp, c70_qp))[0]
    check_gate(c70_sq_hi < c70_ub_sq_lo, "Certified C_70 exceeds target C_70_upper")

    pi_iv = stormer_gauss_pi_iv()
    e_iv = dec_exp_binsq_iv((1, 1))
    denom_lo = 4 * dfloor(pi_iv[0] * e_iv[0], DEC_ONE)
    lsym_sq_hi = dceil(c70_sq_hi * DEC_ONE, denom_lo)
    lsym_ub_sq_lo = pair_to_dec_iv(q_mul(lsym_qp, lsym_qp))[0]
    check_gate(lsym_sq_hi < lsym_ub_sq_lo, "Certified L_sym exceeds target L_sym_upper")

    if not quiet:
        print("=== C_70a v2 ZERO-FLOAT VERIFICATION V2 PASSED ===")
        print(f"  Certificate SHA-256: {sha}")
        print(f"  Basis terms:         {len(terms_dec)} ({len(checked_fams)} families Mobius-Descartes 1D-collapsible, {sum(checked_fams.values())} MD y-slice nodes)")
        print(f"  Surrogate order M:   {M}")
        print(f"  Ternary MVT leaves:  op_L={op_l_n}, op_R={op_r_n}, env_L={env_l_n}, env_R={env_r_n}")
        print(f"  Target C_70 upper:   {c70_qp[0]}/{c70_qp[1]} (< SOTA {SOTA_C70_PAIR[0]}/{SOTA_C70_PAIR[1]})")
        print(f"  Target L_sym upper:  {lsym_qp[0]}/{lsym_qp[1]}")
    return {
        "sha256": sha,
        "leaves": (op_l_n, op_r_n, env_l_n, env_r_n),
        "c70_ub": c70_qp,
        "lsym_ub": lsym_qp,
    }


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    cert_file = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "certificates", "c70a_v2_record.json")
    run_v2_audit(cert_file)


if __name__ == "__main__":
    main()
