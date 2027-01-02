#!/usr/bin/env python3
"""
Engine V2 (fractions & math BANNED; raw (num, den) integer pairs + binary 2^80
fixed-point + Stormer-Gauss 3-term pi + ternary secant-curvature subdivision)
Zero-float, zero-div (`/`), zero-assert pure-Python 3 stdlib verifier for
C_20c (KLS constant) three-pillar exact rational certificate.
"""
import hashlib
import json
import pathlib
import sys

BIN_BITS = 80
BIN_ONE = 1 << BIN_BITS


def v2_abort(msg):
    sys.stderr.write("V2 VERIFICATION FAILED: " + str(msg) + "\n")
    raise SystemExit(1)


def v2_require(ok, msg):
    if not ok:
        v2_abort(msg)


def v2_ban_float(tok):
    v2_abort("Forbidden float literal: " + str(tok))


def v2_ban_const(tok):
    v2_abort("Forbidden JSON constant: " + str(tok))


def v2_strict_pairs(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            v2_abort("Duplicate JSON key: " + str(k))
        d[k] = v
    return d


def v2_read_cert(path):
    raw = pathlib.Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=v2_ban_float,
        parse_constant=v2_ban_const,
        object_pairs_hook=v2_strict_pairs,
    )
    return data, digest


def v2_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def v2_qnorm(n, d):
    v2_require(d != 0, "Zero denominator in rational pair")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return (0, 1)
    g = v2_gcd(n, d)
    if g > 1:
        return (n // g, d // g)
    return (n, d)


def v2_qparse(pair, tag):
    v2_require(isinstance(pair, list) and len(pair) == 2, tag + ": bad pair")
    n, d = pair[0], pair[1]
    v2_require(type(n) is int and type(d) is int and d > 0, tag + ": bad ints")
    return v2_qnorm(n, d)


def v2_qadd(a, b):
    return v2_qnorm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def v2_qsub(a, b):
    return v2_qnorm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def v2_qmul(a, b):
    return v2_qnorm(a[0] * b[0], a[1] * b[1])


def v2_qinv(a):
    v2_require(a[0] != 0, "Zero inverse")
    return v2_qnorm(a[1], a[0])


def v2_qdiv(a, b):
    v2_require(b[0] != 0, "Zero division")
    return v2_qnorm(a[0] * b[1], a[1] * b[0])


def v2_qneg(a):
    return (-a[0], a[1])


def v2_qpow(a, e):
    v2_require(e >= 0, "Negative power")
    return (a[0] ** e, a[1] ** e)


def v2_qlt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def v2_qle(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def v2_qgt(a, b):
    return a[0] * b[1] > b[0] * a[1]


def v2_qge(a, b):
    return a[0] * b[1] >= b[0] * a[1]


def v2_qeq(a, b):
    return a[0] * b[1] == b[0] * a[1]


def v2_qmax(a, b):
    return a if v2_qge(a, b) else b


def v2_isqrt_floor(n):
    v2_require(n >= 0, "isqrt_floor negative")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v2_cdiv(a, b):
    v2_require(b > 0, "cdiv nonpos")
    return (a + b - 1) // b


def v2_q_to_bin_lo(q):
    return (q[0] << BIN_BITS) // q[1]


def v2_q_to_bin_hi(q):
    return -((-(q[0] << BIN_BITS)) // q[1])


def v2_sqrt_bin_lo(q):
    v2_require(q[0] >= 0, "sqrt_bin_lo negative")
    return v2_isqrt_floor((q[0] << (2 * BIN_BITS)) // q[1])


def v2_sqrt_bin_hi(q):
    v2_require(q[0] >= 0, "sqrt_bin_hi negative")
    val = v2_cdiv(q[0] << (2 * BIN_BITS), q[1])
    r = v2_isqrt_floor(val)
    if r * r < val:
        r += 1
    return r


def v2_atan_inv_bin(m):
    m2 = m * m
    lo = 0
    hi = 0
    dp = m
    k = 0
    while True:
        den = (2 * k + 1) * dp
        t_lo = BIN_ONE // den
        t_hi = v2_cdiv(BIN_ONE, den)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        if k % 2 == 1 and t_lo == 0:
            break
        dp *= m2
        k += 1
    return lo, hi


def v2_pi_stormer_bin():
    # Stormer-Gauss 3-term: pi/4 = 12*atan(1/18) + 8*atan(1/57) - 5*atan(1/239)
    a18_lo, a18_hi = v2_atan_inv_bin(18)
    a57_lo, a57_hi = v2_atan_inv_bin(57)
    a239_lo, a239_hi = v2_atan_inv_bin(239)
    pi_lo = 4 * (12 * a18_lo + 8 * a57_lo - 5 * a239_hi)
    pi_hi = 4 * (12 * a18_hi + 8 * a57_hi - 5 * a239_lo)
    v2_require(pi_lo < pi_hi and pi_lo > 3 * BIN_ONE, "Stormer pi sanity")
    return pi_lo, pi_hi


def v2_exp_neg_bin(q):
    v2_require(q[0] >= 0, "exp_neg_bin negative")
    if q[0] == 0:
        return BIN_ONE, BIN_ONE
    n, d = q[0], q[1]
    if n >= 60 * d:
        # exp(-60) < 2^-86 < 1 / 2^80
        return 0, 1
    sh = 0
    while n * 8 > d:
        d *= 2
        sh += 1
    lo = 0
    hi = 0
    num = BIN_ONE
    den = 1
    k = 0
    while True:
        t_lo = num // den
        t_hi = v2_cdiv(num, den)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        if k >= 5 and k % 2 == 1 and t_lo == 0:
            break
        k += 1
        num *= n
        den *= d * k
    if lo < 0:
        lo = 0
    for _ in range(sh):
        lo = (lo * lo) >> BIN_BITS
        hi = ((hi * hi) + BIN_ONE - 1) >> BIN_BITS
    return lo, hi


def v2_eval_barrier(u_q, polys, poles):
    sp = (0, 1)
    sd = (0, 1)
    one = (1, 1)
    for k, pk in polys:
        um1 = v2_qpow(u_q, k - 1)
        sp = v2_qadd(sp, v2_qmul(pk, v2_qmul(um1, u_q)))
        sd = v2_qadd(sd, v2_qmul(pk, v2_qmul((k, 1), um1)))
    for m, b, qj in poles:
        den = v2_qsub(one, v2_qmul(b, u_q))
        v2_require(den[0] > 0, "pole denom <= 0")
        inv_d = v2_qinv(den)
        inv_d2 = v2_qmul(inv_d, inv_d)
        um1 = v2_qpow(u_q, m - 1)
        um = v2_qmul(um1, u_q)
        sp = v2_qadd(sp, v2_qmul(qj, v2_qmul(um, inv_d)))
        term_d = v2_qadd(v2_qmul((m, 1), inv_d), v2_qmul(v2_qmul(b, u_q), inv_d2))
        sd = v2_qadd(sd, v2_qmul(qj, v2_qmul(um1, term_d)))
    return v2_qsub(one, sp), sd


def v2_check_p1(p1):
    H = v2_qparse(p1["H_raw"], "H_raw")
    v2_require(v2_qeq(H, (802604693, 2000000)), "H_raw mismatch")
    J = p1["J"]
    v2_require(type(J) is int and J > 0, "J invalid")
    J_q = (J, 1)

    polys = []
    seen_k1 = False
    for row in p1["phi_poly_terms"]:
        v2_require(isinstance(row, list) and len(row) == 3, "poly row")
        k, n, d = row
        v2_require(type(k) is int and k >= 1 and type(n) is int and type(d) is int and n > 0 and d > 0, "poly vals")
        if k == 1:
            seen_k1 = True
        polys.append((k, v2_qnorm(n, d)))
    v2_require(seen_k1, "missing k=1 term")

    poles = []
    for row in p1["phi_pole_terms"]:
        v2_require(isinstance(row, list) and len(row) == 5, "pole row")
        m, bn, bd, qn, qd = row
        v2_require(type(m) is int and m >= 1, "pole m")
        b = v2_qparse([bn, bd], "pole.b")
        q = v2_qparse([qn, qd], "pole.q")
        v2_require(b[0] > 0 and v2_qlt(b, (1, 1)) and q[0] > 0, "pole domain")
        poles.append((m, b, q))

    ph0, nd0 = v2_eval_barrier((0, 1), polys, poles)
    ph1, nd1 = v2_eval_barrier((1, 1), polys, poles)
    v2_require(v2_qeq(ph0, (1, 1)) and nd0[0] > 0 and ph1[0] > 0 and v2_qgt(nd1, nd0), "phi endpoints")

    ivs = p1["intervals"]
    v2_require(isinstance(ivs, list) and len(ivs) >= 1, "empty intervals")
    pos = (0, 1)
    inv_H = v2_qinv(H)
    J_H = v2_qmul(J_q, inv_H)
    for idx, iv in enumerate(ivs):
        v2_require(isinstance(iv, list) and len(iv) == 5, "iv fmt")
        nL, nR, den, an, ad = iv
        v2_require(type(nL) is int and type(nR) is int and type(den) is int and den > 0 and nL < nR, "iv ints")
        uL = v2_qnorm(nL, den)
        uR = v2_qnorm(nR, den)
        v2_require(v2_qeq(uL, pos), "iv gap")
        pos = uR
        al = v2_qparse([an, ad], "iv.al")
        v2_require(al[0] > 0 and v2_qlt(al, (1, 1)), "iv.al range")

        phL, ndL = v2_eval_barrier(uL, polys, poles)
        phR, _ = v2_eval_barrier(uR, polys, poles)
        v2_require(phR[0] > 0 and ndL[0] > 0, "iv phi/nd pos")

        t1 = v2_qmul(v2_qmul(al, J_H), phR)
        c_al = v2_qsub(v2_qdiv((44, 1), v2_qsub((1, 1), al)), (32, 1))
        t2 = v2_qmul(c_al, uR)
        s384_hi = v2_sqrt_bin_hi(v2_qmul(v2_qmul((384, 1), uR), inv_H))
        inner_lo = v2_q_to_bin_lo(v2_qsub(t1, t2)) - 2 * s384_hi
        v2_require(inner_lo > 0, "iv inner_lo <= 0")

        s176_hi = v2_sqrt_bin_hi(v2_qmul(v2_qmul((176, 1), H), uR))
        s110_hi = v2_sqrt_bin_hi((110592, 1))
        sJph_lo = v2_sqrt_bin_lo(v2_qmul(J_q, phR))
        v2_require(sJph_lo > 0, "iv sJph_lo <= 0")
        rhs_hi = (29 << BIN_BITS) + v2_cdiv((2 * (s176_hi + s110_hi)) << BIN_BITS, sJph_lo)

        rat = v2_qdiv(ndL, phL)
        lhs_lo = (rat[0] * inner_lo) // rat[1]
        v2_require(lhs_lo > rhs_hi, "iv barrier margin <= 0")

    v2_require(v2_qeq(pos, (1, 1)), "iv end != 1")
    u0 = v2_qparse(p1["u0"], "u0")
    v2_require(u0[0] >= 0 and v2_qle(u0, (1, 1)), "u0 range")
    A_sup = v2_qparse(p1["A_support"], "A_sup")
    B_sup = v2_qparse(p1["B_support"], "B_sup")
    phu, ndu = v2_eval_barrier(u0, polys, poles)
    A_exp = v2_qdiv(v2_qmul(J_q, ndu), v2_qmul((16, 1), H))
    B_exp = v2_qdiv(v2_qmul(J_q, v2_qadd(phu, v2_qmul(u0, ndu))), (576, 1))
    v2_require(v2_qeq(A_sup, A_exp) and v2_qeq(B_sup, B_exp), "A/B support mismatch")
    slope4 = v2_qsub(B_sup, v2_qmul(A_sup, v2_qmul(H, (1, 36))))
    v2_require(slope4[0] > 0, "quartic slope <= 0")
    return H, J, A_sup, B_sup, len(ivs)


def v2_check_p2(p2, H, A_sup, B_sup):
    M = p2["M"]
    v2_require(type(M) is int and M >= 10, "M >= 10")
    K = v2_qparse(p2["K"], "K")
    C = v2_qparse(p2["C"], "C")
    c = v2_qparse(p2["c"], "c")
    at = v2_qparse(p2["alpha_tail"], "at")
    v2_require(K[0] > 0 and C[0] > 0 and c[0] > 0 and at[0] > 0 and v2_qlt(at, (1, 1)), "P2 scalars")

    v2_require(len(p2["t"]) == M - 1 and len(p2["young"]) == M - 1 and len(p2["alpha"]) == 2 * M - 2, "P2 lens")
    t = [(0, 1), (0, 1)] + [v2_qparse(x, "t") for x in p2["t"]]
    y = [(0, 1), (0, 1)] + [v2_qparse(x, "y") for x in p2["young"]]
    al = [(0, 1), (0, 1)] + [v2_qparse(x, "al") for x in p2["alpha"]]
    for d in range(2, M + 1):
        v2_require(t[d][0] > 0 and y[d][0] > 0, "t,y > 0")
    for d in range(2, 2 * M):
        v2_require(al[d][0] > 0 and v2_qlt(al[d], (1, 1)), "al in (0,1)")

    z = [(0, 1)] * (M + 1)
    used_z = set()
    for row in p2["zeta"]:
        v2_require(isinstance(row, list) and len(row) == 3, "zeta row")
        d, zn, zd = row
        v2_require(type(d) is int and 2 <= d < M and d not in used_z, "zeta d")
        used_z.add(d)
        zf = v2_qparse([zn, zd], "zeta")
        v2_require(zf[0] >= 0, "zeta >= 0")
        z[d] = zf

    ecap = [(0, 1), (0, 1), (0, 1), (864, 1), (13824, 1)]
    for n in range(5, M + 2):
        ft = v2_qadd(v2_qnorm(864 * n * (n - 1) * (n - 2) * (3 * n - 8), 6), (9 * n * (n - 1) * (n - 2) * (n - 3) * (n - 4), 1))
        rm = v2_qnorm(n * (n - 1) * (n - 5), (n - 2) * (n - 3) * (n - 4))
        ecap.append(v2_qadd(ft, v2_qmul(rm, ecap[n - 2])))

    hinv = [(1, 1)] * (M + 1)
    for b in range(2, M):
        if z[b][0] > 0:
            r3 = v2_qnorm(6 * (3 * b - 2), b * (b + 1) * (b + 2))
            v2_require(v2_qlt(v2_qmul(r3, z[b]), (1, 1)), "zeta_cap")
            hinv[b] = v2_qinv(v2_qadd((1, 1), v2_qmul(v2_qsub((1, 1), r3), z[b])))

    gt = lambda d: t[d] if d < M else t[M]
    gy = lambda d: y[d] if d < M else y[M]
    inv_K = v2_qinv(K)
    inv_K2 = v2_qmul(inv_K, inv_K)
    inv_t = [(0, 1)] * (2 * M)
    yt = [(0, 1)] * (2 * M)
    for d in range(2, 2 * M):
        inv_t[d] = v2_qinv(gt(d))
        yt[d] = v2_qmul(gy(d), inv_t[d])

    def gam(d):
        if 3 <= d + 1 <= M:
            return v2_qadd((1, 1), v2_qmul(v2_qmul(gt(d + 1), inv_t[d]), v2_qmul(inv_K, (1, 2 * (d + 1)))))
        return (1, 1)

    def kap(d):
        if 2 <= d <= M - 1:
            return v2_qmul(v2_qmul(t[2], v2_qnorm(d * d, 4)), v2_qmul(inv_K, v2_qinv(gy(d))))
        return (0, 1)

    def dloss(d):
        g = gam(d)
        gg = v2_qmul(g, g)
        kp = kap(d)
        ioma = v2_qinv(v2_qsub((1, 1), al[d]))
        gg_i = v2_qmul(gg, ioma)
        if d == 2:
            b1 = v2_qsub(v2_qsub(v2_qmul((16, 1), gg_i), (12, 1)), v2_qmul((4, 1), kp))
            b2 = v2_qsub(v2_qsub(v2_qmul((64, 3), gg_i), (20, 1)), v2_qmul((8, 1), kp))
            return v2_qadd(v2_qmax(b1, b2), (2, 1))
        e1 = v2_qnorm(8 * d * (d - 2), 3 * (d - 1))
        L1 = v2_qadd((4 * d * d, 1), e1)
        P1 = v2_qadd((2 * d * d + 2 * d, 1), e1)
        lr = v2_qadd((4, 1), v2_qnorm(8 * (d - 2), 3 * (d - 1)))
        L2 = v2_qadd((4 * d * d, 1), v2_qnorm(8 * d, 3))
        P2 = (2 * d * d + 6 * d, 1)
        b1 = v2_qsub(v2_qsub(v2_qmul(gg_i, L1), P1), v2_qmul(kp, lr))
        b2 = v2_qsub(v2_qsub(v2_qmul(gg_i, L2), P2), v2_qmul((8, 1), kp))
        return v2_qadd(v2_qmax(b1, b2), (d, 1))

    costs = [(0, 1)] * (2 * M)
    for d in range(2, 2 * M):
        tn = (0, 1)
        if d < M and z[d][0] > 0:
            n = d + 2
            rm = v2_qnorm(n * (n - 1) * (n - 5), (n - 2) * (n - 3) * (n - 4)) if n >= 5 else (0, 1)
            ar = v2_qadd((9 * n * (n - 1) * (n - 2) * (n - 3) * (n - 4), 1), v2_qmul(rm, ecap[d]))
            tn = v2_qmul(v2_qmul(z[d], ar), v2_qmul(inv_K2, v2_qmul((1, n * n * (d + 1) * (d + 1)), v2_qinv(gy(d)))))
        rfc_bin_hi = 0
        if d >= 3:
            sa = 3 if d <= M else 2
            for a in range(sa, d):
                b = d - a + 1
                term = v2_qmul(inv_t[a], yt[b])
                if a == 3 and d >= 4 and b < M and z[b][0] > 0:
                    term = v2_qmul(term, hinv[b])
                rfc_bin_hi += v2_cdiv(term[0] << BIN_BITS, term[1])
            rfc = v2_qmul(v2_qnorm(rfc_bin_hi, BIN_ONE), gt(d))
        else:
            rfc = (0, 1)
        c_quad = v2_qmul(v2_qmul(K, C), v2_qmul(v2_qinv(gy(d)), (d * d, 1)))
        costs[d] = v2_qadd(v2_qadd(c_quad, v2_qmul(t[3], tn)), rfc)

    for d in range(5, 2 * M):
        lhs = v2_qmul(v2_qmul(K, v2_qmul(gt(d - 1), inv_t[d])), v2_qmul(al[d - 1], (d * d, 1)))
        rhs = v2_qadd(v2_qadd(dloss(d), (1, 1)), v2_qadd(costs[d], c))
        v2_require(v2_qgt(lhs, rhs), "finite degree fail")

    v2_require(v2_qge(al[2 * M - 1], at), "alpha_tail order")
    s_yt_hi = 0
    s_it_hi = 0
    for d in range(2, M):
        s_yt_hi += v2_cdiv(yt[d][0] << BIN_BITS, yt[d][1])
        s_it_hi += v2_cdiv(inv_t[d][0] << BIN_BITS, inv_t[d][1])
    s_yt = v2_qnorm(s_yt_hi, BIN_ONE)
    s_it = v2_qnorm(s_it_hi, BIN_ONE)
    F0 = v2_qsub(v2_qadd(s_yt, v2_qmul(y[M], s_it)), v2_qmul((2 * M - 2, 1), yt[M]))
    i1mat = v2_qinv(v2_qsub((1, 1), at))
    Q2 = v2_qsub(v2_qsub(v2_qmul(K, at), v2_qsub(v2_qmul((4, 1), i1mat), (2, 1))), v2_qmul(v2_qmul(K, C), v2_qinv(y[M])))
    v2_require(Q2[0] > 0, "tail Q2 <= 0")
    Q1 = v2_qadd(v2_qsub(v2_qmul((8, 3), i1mat), (11, 3)), yt[M])
    tail_lb = v2_qsub(v2_qneg(v2_qadd(v2_qadd(F0, (1, 1)), c)), v2_qdiv(v2_qmul(Q1, Q1), v2_qmul((4, 1), Q2)))
    v2_require(tail_lb[0] > 0, "tail_lb <= 0")

    c2h = v2_qadd(v2_qadd(c, dloss(2)), v2_qadd((1, 1), costs[2]))
    cmc3 = v2_qadd(v2_qsub(c, v2_qmul(v2_qmul(K, v2_qmul(t[2], inv_t[3])), v2_qmul(al[2], (9, 1)))), v2_qadd(dloss(3), v2_qadd((1, 1), costs[3])))
    cmc4 = v2_qadd(v2_qsub(c, v2_qmul(v2_qmul(K, v2_qmul(t[3], inv_t[4])), v2_qmul(al[3], (16, 1)))), v2_qadd(dloss(4), v2_qadd((1, 1), costs[4])))
    v2_require(cmc3[0] > 0 and cmc4[0] > 0, "cmc3, cmc4 <= 0")
    inv_K3 = v2_qmul(inv_K2, inv_K)
    inv_K4 = v2_qmul(inv_K2, inv_K2)
    cub = v2_qmul(v2_qmul(cmc3, t[3]), inv_K3)
    qua = v2_qmul(v2_qmul(cmc4, t[4]), inv_K4)
    H36 = v2_qmul(H, (1, 36))
    hb1 = v2_qadd(v2_qmul(cub, H36), v2_qmul(qua, v2_qsub(B_sup, v2_qmul(A_sup, H36))))
    hb2 = v2_qmul(qua, B_sup)
    hb34 = v2_qmax(hb1, hb2)
    head_cost = v2_qadd(v2_qmul(v2_qmul(c2h, v2_qmul((2, 1), t[2])), inv_K2), hb34)
    v2_require(v2_qgt(v2_qmul(c, C), head_cost), "head budget fail")

    bell = p2["bellman"]
    N = bell["N_stages"]
    v2_require(type(N) is int and N >= 1, "N_stages")
    qb = v2_qparse(bell["q"], "q")
    v2_require(len(bell["lines"]) == N + 1 and len(bell["mus"]) == N, "bell lens")
    lines = [(v2_qparse(x[0], "la"), v2_qparse(x[1], "lb")) for x in bell["lines"]]
    mus = [v2_qparse(m, "mu") for m in bell["mus"]]
    v2_require(v2_qeq(lines[N][0], t[M]) and v2_qeq(lines[N][1], v2_qneg(t[M])), "terminal line")
    A2 = v2_qmul((2, 1), inv_K2)

    for i in range(N):
        wi = gt(i + 2)
        ac, bc = lines[i]
        an, bn = lines[i + 1]
        mu = mus[i]
        v2_require(ac[0] >= 0 and an[0] > 0 and v2_qadd(ac, bc)[0] <= 0 and mu[0] >= 0, "stage signs")
        if mu[0] == 0:
            v2_require(v2_qle(ac, wi), "mu0 ac > wi")
            diff = v2_qsub(bn, ac)
            v2_require(v2_qge(v2_qmul(v2_qmul((4, 1), an), v2_qneg(bc)), v2_qmul(diff, diff)), "mu0 disc")
        else:
            Delta = v2_qmul(mu, v2_qsub(v2_qmul((4, 1), an), mu))
            v2_require(Delta[0] > 0, "Delta <= 0")
            lr = v2_qsub(wi, ac)
            ls = v2_qsub(bn, wi)
            c0 = v2_qsub(v2_qneg(bc), v2_qmul(mu, A2))
            rhs_sos = v2_qadd(v2_qmul(an, v2_qmul(lr, lr)), v2_qadd(v2_qmul(mu, v2_qmul(lr, ls)), v2_qmul(mu, v2_qmul(ls, ls))))
            v2_require(v2_qge(v2_qmul(Delta, c0), rhs_sos), "SOS fail")

    l0q = v2_qadd(v2_qmul(lines[0][0], qb), lines[0][1])
    v2_require(v2_qge(qb, (1, 1)) and l0q[0] > 0 and v2_qgt(v2_qmul(qb, l0q), C), "initial contradiction")
    cp_iso = v2_qadd((1, 1), v2_qmul(K, qb))
    return cp_iso, N


def v2_check_p3(p3):
    a_q = v2_qparse(p3["a"], "p3.a")
    w0_q = v2_qparse(p3["w0"], "p3.w0")
    u_tail = p3["u_tail"]
    v2_require(a_q[0] > 0 and v2_qgt(w0_q, (1, 1)) and type(u_tail) is int and u_tail >= 2, "p3 scalars")

    atoms = []
    for row in p3["atoms"]:
        v2_require(isinstance(row, list) and len(row) == 4, "p3 atom")
        sq = v2_qparse([row[0], row[1]], "p3.s")
        cq = v2_qparse([row[2], row[3]], "p3.c")
        v2_require(sq[0] > 0 and cq[0] > 0, "p3 atom > 0")
        atoms.append((sq, cq))
    v2_require(len(atoms) >= 1, "p3 empty")

    _, et_hi = v2_exp_neg_bin(v2_qmul(a_q, (u_tail, 1)))
    tail_lo = (w0_q[0] * (BIN_ONE - et_hi)) // w0_q[1]
    v2_require(tail_lo > BIN_ONE, "p3 tail <= 1")

    def eval_pt_lo(u_q):
        _, e0_hi = v2_exp_neg_bin(v2_qmul(a_q, u_q))
        tot = (w0_q[0] * (BIN_ONE - e0_hi)) // w0_q[1]
        for sq, cq in atoms:
            ek_lo, _ = v2_exp_neg_bin(v2_qmul(sq, u_q))
            cu = v2_qmul(cq, u_q)
            tot += (cu[0] * ek_lo) // cu[1]
        return tot

    # Ternary (3-way) secant-curvature subdivision on [1, u_tail] seeded on base-3 geometric grid
    _, exp_m3_hi = v2_exp_neg_bin((3, 1))
    leaves = 0
    grid = [(1, 1)]
    cur = 1
    while cur * 3 < u_tail:
        cur *= 3
        grid.append((cur, 1))
    grid.append((u_tail, 1))
    gvals = [eval_pt_lo(p) for p in grid]
    stack = []
    for idx in range(len(grid) - 1, 0, -1):
        stack.append((grid[idx - 1], grid[idx], gvals[idx - 1], gvals[idx], 0))
    while stack:
        uL, uR, vL, vR, dep = stack.pop()
        h = v2_qsub(uR, uL)
        h2_8 = v2_qmul(v2_qmul(h, h), (1, 8))
        curv_hi = 0
        for sq, cq in atoms:
            zR = v2_qmul(sq, uR)
            if v2_qgt(zR, (2, 1)):
                zL = v2_qmul(sq, uL)
                if v2_qge(zL, (3, 1)):
                    _, ek_hi = v2_exp_neg_bin(zL)
                    fac = v2_qmul(h2_8, v2_qmul(v2_qmul(cq, sq), v2_qsub(zL, (2, 1))))
                elif v2_qle(zR, (3, 1)):
                    _, ek_hi = v2_exp_neg_bin(zR)
                    fac = v2_qmul(h2_8, v2_qmul(v2_qmul(cq, sq), v2_qsub(zR, (2, 1))))
                else:
                    ek_hi = exp_m3_hi
                    fac = v2_qmul(h2_8, v2_qmul(cq, sq))
                curv_hi += v2_cdiv(fac[0] * ek_hi, fac[1])
        lb = (vL if vL <= vR else vR) - curv_hi
        if lb > BIN_ONE:
            leaves += 1
        else:
            v2_require(dep < 28, "p3 ternary depth exceeded")
            step = v2_qmul(h, (1, 3))
            u1 = v2_qadd(uL, step)
            u2 = v2_qsub(uR, step)
            v1 = eval_pt_lo(u1)
            v2 = eval_pt_lo(u2)
            stack.append((u2, uR, v2, vR, dep + 1))
            stack.append((u1, u2, v1, v2, dep + 1))
            stack.append((uL, u1, vL, v1, dep + 1))

    sa_hi = v2_sqrt_bin_hi(a_q)
    I_hi = v2_cdiv(2 * w0_q[0] * sa_hi, w0_q[1])
    for sq, cq in atoms:
        ss_lo = v2_sqrt_bin_lo(sq)
        v2_require(ss_lo > 0, "p3 ss_lo == 0")
        I_hi += v2_cdiv((cq[0] << (2 * BIN_BITS)), cq[1] * ss_lo)

    pi_lo, _ = v2_pi_stormer_bin()
    cb_hi = v2_cdiv(I_hi * I_hi, pi_lo)
    return cb_hi, leaves


def main():
    if len(sys.argv) < 2:
        cpath = pathlib.Path(__file__).resolve().parent.joinpath("certificates", "c20c_record.json")
    else:
        cpath = pathlib.Path(sys.argv[1])
    cert, digest = v2_read_cert(cpath)
    v2_require(cert.get("schema") == "c20c_kls_three_pillar_v2", "schema")
    v2_require(cert.get("constant") == "20c", "constant")

    sota = v2_qparse(cert["sota_c20c"], "sota")
    target = v2_qparse(cert["target_c20c"], "target")
    v2_require(v2_qlt(target, sota), "target >= sota")

    H, J, A_sup, B_sup, n_ivs = v2_check_p1(cert["pillar1_concave_quartic_barrier"])
    cp_iso, n_bell = v2_check_p2(cert["pillar2_poincare_weighted_appell"], H, A_sup, B_sup)
    cb_hi, p3_leaves = v2_check_p3(cert["pillar3_buser_spectral"])

    lhs = cb_hi * cp_iso[0] * target[1] * target[1]
    rhs = BIN_ONE * cp_iso[1] * target[0] * target[0]
    v2_require(lhs < rhs, "final C_20c < target failed")

    prod_hi = v2_cdiv(cb_hi * cp_iso[0], cp_iso[1])
    c20c_12 = v2_isqrt_floor((prod_hi * (10 ** 24)) >> BIN_BITS) + 1
    cp_12 = (cp_iso[0] * (10 ** 12)) // cp_iso[1]
    cb_12 = (cb_hi * (10 ** 12)) >> BIN_BITS

    sys.stdout.write("=== C_20c THREE-PILLAR ZERO-FLOAT VERIFICATION V2 PASSED ===\n")
    sys.stdout.write(f"  Certificate SHA-256: {digest}\n")
    sys.stdout.write(f"  Pillar 1 (J={J}): {n_ivs} dyadic intervals (2^80 binary outward)\n")
    sys.stdout.write(f"  Pillar 2 (M={cert['pillar2_poincare_weighted_appell']['M']}, N={n_bell}): C_P_iso <= {cp_12 // 10**12}.{cp_12 % 10**12:012d}\n")
    sys.stdout.write(f"  Pillar 3 (K={len(cert['pillar3_buser_spectral']['atoms'])}): {p3_leaves} ternary leaves, C_buser <= {cb_12 // 10**12}.{cb_12 % 10**12:012d}\n")
    sys.stdout.write(f"  Combined C_20c <= {c20c_12 // 10**12}.{c20c_12 % 10**12:012d} < target {target[0]}/{target[1]} (< SOTA {sota[0]}/{sota[1]})\n")


if __name__ == "__main__":
    main()
