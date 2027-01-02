#!/usr/bin/env python3
"""
Engine V1 (fractions.Fraction + base-10 10^24 fixed-point + Machin pi)
Zero-float, zero-div (`/`), zero-assert pure-Python 3 stdlib verifier for
C_20c (KLS constant) three-pillar exact rational certificate.
"""
import hashlib
import json
import pathlib
import sys
from fractions import Fraction

DEC_SCALE = 10 ** 24


def v1_fail(msg):
    sys.stderr.write("V1 VERIFICATION FAILED: " + str(msg) + "\n")
    raise SystemExit(1)


def v1_check(cond, msg):
    if not cond:
        v1_fail(msg)


def v1_reject_float(s):
    v1_fail("Float literal forbidden in certificate: " + str(s))


def v1_reject_const(s):
    v1_fail("JSON constant forbidden in certificate: " + str(s))


def v1_no_dup_pairs(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            v1_fail("Duplicate JSON key: " + str(k))
        out[k] = v
    return out


def v1_load_json(path):
    raw = pathlib.Path(path).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(
        raw.decode("utf-8"),
        parse_float=v1_reject_float,
        parse_constant=v1_reject_const,
        object_pairs_hook=v1_no_dup_pairs,
    )
    return obj, sha


def v1_is_int(x):
    return type(x) is int


def v1_frac(pair, label):
    v1_check(isinstance(pair, list) and len(pair) == 2, label + ": expected [n, d]")
    n, d = pair[0], pair[1]
    v1_check(v1_is_int(n) and v1_is_int(d) and d > 0, label + ": invalid rational")
    return Fraction(n, d)


def v1_isqrt(n):
    v1_check(n >= 0, "isqrt negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v1_sqrt_lo_dec(fr, scale=DEC_SCALE):
    v1_check(fr >= 0, "sqrt_lo negative")
    num = fr.numerator * scale * scale
    return v1_isqrt(num // fr.denominator)


def v1_sqrt_hi_dec(fr, scale=DEC_SCALE):
    v1_check(fr >= 0, "sqrt_hi negative")
    n, d = fr.numerator, fr.denominator
    num = n * scale * scale
    q = (num + d - 1) // d
    r = v1_isqrt(q)
    if r * r < q:
        r += 1
    return r


def v1_div_lo(a, b):
    v1_check(b > 0, "div_lo nonpos denom")
    return a // b


def v1_div_hi(a, b):
    v1_check(b > 0, "div_hi nonpos denom")
    return (a + b - 1) // b


def v1_frac_to_dec_lo(fr, scale=DEC_SCALE):
    return (fr.numerator * scale) // fr.denominator


def v1_frac_to_dec_hi(fr, scale=DEC_SCALE):
    n, d = fr.numerator * scale, fr.denominator
    return -((-n) // d)


def v1_atan_inv_dec(m, scale=DEC_SCALE):
    # Returns (lo, hi) for atan(1/m) * scale using alternating series
    m2 = m * m
    term_hi = v1_div_hi(scale, m)
    term_lo = v1_div_lo(scale, m)
    lo = 0
    hi = 0
    k = 0
    cur_num = scale
    den_pow = m
    while True:
        d = (2 * k + 1) * den_pow
        t_lo = cur_num // d
        t_hi = (cur_num + d - 1) // d
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        if k % 2 == 1 and t_lo == 0:
            break
        den_pow *= m2
        k += 1
    return lo, hi


def v1_pi_bounds_dec(scale=DEC_SCALE):
    # Machin: pi = 16*atan(1/5) - 4*atan(1/239)
    a5_lo, a5_hi = v1_atan_inv_dec(5, scale)
    a239_lo, a239_hi = v1_atan_inv_dec(239, scale)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    v1_check(pi_lo < pi_hi and pi_lo > 3 * scale, "Machin pi sanity")
    return pi_lo, pi_hi


def v1_exp_neg_dec(x_fr, scale=DEC_SCALE):
    # Certified (lo, hi) for exp(-x) * scale where x_fr >= 0
    v1_check(x_fr >= 0, "exp_neg requires x >= 0")
    if x_fr == 0:
        return scale, scale
    n, d = x_fr.numerator, x_fr.denominator
    if n >= 60 * d:
        # exp(-60) < 10^-26 < 1 / 10^24
        return 0, 1
    # Range reduction: halve x until x/2^s <= 1/8
    s = 0
    while n * 8 > d:
        d *= 2
        s += 1
    # Alternating Taylor series for exp(-y) with 0 < y = n/d <= 1/2
    # Term k: y^k / k!
    lo = 0
    hi = 0
    num = scale
    den = 1
    k = 0
    while True:
        t_lo = num // den
        t_hi = (num + den - 1) // den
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
    # Repeated squaring s times
    for _ in range(s):
        lo = (lo * lo) // scale
        hi = (hi * hi + scale - 1) // scale
    return lo, hi


def v1_eval_phi_nd(u_fr, polys, poles):
    s_phi = Fraction(0)
    s_nd = Fraction(0)
    for k, pk in polys:
        ukm1 = u_fr ** (k - 1)
        s_phi += pk * ukm1 * u_fr
        s_nd += pk * k * ukm1
    for m, b, qj in poles:
        den = Fraction(1) - b * u_fr
        v1_check(den > 0, "Pole denominator non-positive")
        um1 = u_fr ** (m - 1)
        um = um1 * u_fr
        inv_den = Fraction(den.denominator, den.numerator)
        inv_den2 = inv_den * inv_den
        s_phi += qj * um * inv_den
        s_nd += qj * um1 * (m * inv_den + b * u_fr * inv_den2)
    return Fraction(1) - s_phi, s_nd


def v1_inv(fr):
    v1_check(fr != 0, "Division by zero in Fraction inverse")
    return Fraction(fr.denominator, fr.numerator)


def v1_verify_pillar1(p1):
    H_raw = v1_frac(p1["H_raw"], "H_raw")
    v1_check(H_raw == Fraction(802604693, 2000000), "H_raw must match Zhao Lean constant")
    J = p1["J"]
    v1_check(v1_is_int(J) and J > 0, "J must be positive integer")

    polys = []
    has_k1 = False
    for item in p1["phi_poly_terms"]:
        v1_check(isinstance(item, list) and len(item) == 3, "poly term format")
        k, n, d = item
        v1_check(v1_is_int(k) and k >= 1 and v1_is_int(n) and v1_is_int(d) and n > 0 and d > 0, "poly term invalid")
        if k == 1:
            has_k1 = True
        polys.append((k, Fraction(n, d)))
    v1_check(has_k1, "phi must contain linear term k=1 for -phi'(0) > 0")

    poles = []
    for item in p1["phi_pole_terms"]:
        v1_check(isinstance(item, list) and len(item) == 5, "pole term format")
        m, bn, bd, qn, qd = item
        v1_check(v1_is_int(m) and m >= 1, "pole m >= 1")
        b = Fraction(bn, bd)
        q = Fraction(qn, qd)
        v1_check(b > 0 and b < 1 and q > 0, "pole beta in (0,1), q > 0")
        poles.append((m, b, q))

    phi0, nd0 = v1_eval_phi_nd(Fraction(0), polys, poles)
    phi1, nd1 = v1_eval_phi_nd(Fraction(1), polys, poles)
    v1_check(phi0 == 1 and nd0 > 0 and phi1 > 0 and nd1 > nd0, "phi boundary & concavity check")

    # Verify gap-free dyadic cover of [0, 1] and strict barrier margin on each interval
    ivs = p1["intervals"]
    v1_check(isinstance(ivs, list) and len(ivs) >= 1, "intervals non-empty")
    cur_pos = Fraction(0)
    inv_H = v1_inv(H_raw)
    J_fr = Fraction(J)
    J_over_H = J_fr * inv_H
    min_margin_dec = None

    for idx, iv in enumerate(ivs):
        v1_check(isinstance(iv, list) and len(iv) == 5, "interval format")
        nL, nR, den, an, ad = iv
        v1_check(v1_is_int(nL) and v1_is_int(nR) and v1_is_int(den) and den > 0 and nL < nR, "interval bounds")
        uL = Fraction(nL, den)
        uR = Fraction(nR, den)
        v1_check(uL == cur_pos, f"interval {idx} gap: uL={uL} != {cur_pos}")
        cur_pos = uR
        al = Fraction(an, ad)
        v1_check(al > 0 and al < 1, f"interval {idx} alpha in (0,1)")

        phL, ndL = v1_eval_phi_nd(uL, polys, poles)
        phR, _ = v1_eval_phi_nd(uR, polys, poles)
        v1_check(phR > 0 and ndL > 0, f"interval {idx} phi/nd positivity")

        # inner_lo <= al*(J/H)*phR - (44/(1-al) - 32)*uR - 2*sqrt(384*uR/H)
        t1 = al * J_over_H * phR
        t2 = (Fraction(44) * v1_inv(Fraction(1) - al) - Fraction(32)) * uR
        s384_hi = v1_sqrt_hi_dec(Fraction(384) * uR * inv_H)
        inner_lo = v1_frac_to_dec_lo(t1 - t2) - 2 * s384_hi
        v1_check(inner_lo > 0, f"interval {idx} inner_lo <= 0")

        # rhs_hi >= 29 + 2*(sqrt(176*H*uR) + sqrt(110592)) / sqrt(J*phR)
        s176_hi = v1_sqrt_hi_dec(Fraction(176) * H_raw * uR)
        s110_hi = v1_sqrt_hi_dec(Fraction(110592))
        sJph_lo = v1_sqrt_lo_dec(J_fr * phR)
        v1_check(sJph_lo > 0, f"interval {idx} sJph_lo <= 0")
        rhs_hi = 29 * DEC_SCALE + v1_div_hi(2 * (s176_hi + s110_hi) * DEC_SCALE, sJph_lo)

        # (ndL / phL) * inner_lo - rhs_hi > 0
        ratio_fr = ndL * v1_inv(phL)
        lhs_lo = (ratio_fr.numerator * inner_lo) // ratio_fr.denominator
        margin = lhs_lo - rhs_hi
        v1_check(margin > 0, f"interval {idx} barrier margin <= 0")
        if min_margin_dec is None or margin < min_margin_dec:
            min_margin_dec = margin

    v1_check(cur_pos == Fraction(1), "intervals do not end at 1")

    u0 = v1_frac(p1["u0"], "u0")
    v1_check(u0 >= 0 and u0 <= 1, "u0 in [0,1]")
    A_sup = v1_frac(p1["A_support"], "A_support")
    B_sup = v1_frac(p1["B_support"], "B_support")
    ph_u0, nd_u0 = v1_eval_phi_nd(u0, polys, poles)
    A_chk = J_fr * nd_u0 * v1_inv(Fraction(16) * H_raw)
    B_chk = J_fr * (ph_u0 + u0 * nd_u0) * Fraction(1, 576)
    v1_check(A_sup == A_chk, "A_support mismatch")
    v1_check(B_sup == B_chk, "B_support mismatch")
    v1_check(B_sup - A_sup * H_raw * Fraction(1, 36) > 0, "quartic slope must be > 0")
    return H_raw, J, A_sup, B_sup, len(ivs), min_margin_dec


def v1_verify_pillar2(p2, H_raw, A_sup, B_sup):
    M = p2["M"]
    v1_check(v1_is_int(M) and M >= 10, "M >= 10")
    K = v1_frac(p2["K"], "K")
    C = v1_frac(p2["C"], "C")
    c = v1_frac(p2["c"], "c")
    at = v1_frac(p2["alpha_tail"], "alpha_tail")
    v1_check(K > 0 and C > 0 and c > 0 and at > 0 and at < 1, "P2 scalar bounds")

    t_raw = p2["t"]
    y_raw = p2["young"]
    al_raw = p2["alpha"]
    v1_check(len(t_raw) == M - 1 and len(y_raw) == M - 1 and len(al_raw) == 2 * M - 2, "P2 array lengths")
    t = [Fraction(0), Fraction(0)] + [v1_frac(x, "t") for x in t_raw]
    y = [Fraction(0), Fraction(0)] + [v1_frac(x, "y") for x in y_raw]
    al = [Fraction(0), Fraction(0)] + [v1_frac(x, "al") for x in al_raw]
    for d in range(2, M + 1):
        v1_check(t[d] > 0 and y[d] > 0, "t, y > 0")
    for d in range(2, 2 * M):
        v1_check(al[d] > 0 and al[d] < 1, "alpha in (0,1)")

    z = [Fraction(0)] * (M + 1)
    seen_z = set()
    for item in p2["zeta"]:
        v1_check(isinstance(item, list) and len(item) == 3, "zeta entry")
        d, zn, zd = item
        v1_check(v1_is_int(d) and 2 <= d < M and d not in seen_z, "zeta index")
        seen_z.add(d)
        zf = Fraction(zn, zd)
        v1_check(zf >= 0, "zeta >= 0")
        z[d] = zf

    ecap = [Fraction(0), Fraction(0), Fraction(0), Fraction(864), Fraction(13824)]
    for n in range(5, M + 2):
        ft = Fraction(864 * n * (n - 1) * (n - 2) * (3 * n - 8), 6) + Fraction(9 * n * (n - 1) * (n - 2) * (n - 3) * (n - 4))
        rm = Fraction(n * (n - 1) * (n - 5), (n - 2) * (n - 3) * (n - 4))
        ecap.append(ft + rm * ecap[n - 2])

    hinv = [Fraction(1)] * (M + 1)
    for b in range(2, M):
        if z[b] > 0:
            r3 = Fraction(6 * (3 * b - 2), b * (b + 1) * (b + 2))
            v1_check(r3 * z[b] < 1, f"zeta_cap violated at b={b}")
            hinv[b] = v1_inv(Fraction(1) + (Fraction(1) - r3) * z[b])

    gt = lambda d: t[d] if d < M else t[M]
    gy = lambda d: y[d] if d < M else y[M]
    inv_K = v1_inv(K)
    inv_K2 = inv_K * inv_K

    inv_t = [Fraction(0)] * (2 * M)
    yt = [Fraction(0)] * (2 * M)
    for d in range(2, 2 * M):
        inv_t[d] = v1_inv(gt(d))
        yt[d] = gy(d) * inv_t[d]

    def gam(d):
        if 3 <= d + 1 <= M:
            return Fraction(1) + gt(d + 1) * inv_t[d] * inv_K * Fraction(1, 2 * (d + 1))
        return Fraction(1)

    def kap(d):
        if 2 <= d <= M - 1:
            return t[2] * Fraction(d * d, 4) * inv_K * v1_inv(gy(d))
        return Fraction(0)

    def dloss(d):
        g = gam(d)
        gg = g * g
        kp = kap(d)
        inv_oma = v1_inv(Fraction(1) - al[d])
        if d == 2:
            b1 = 16 * gg * inv_oma - 12 - 4 * kp
            b2 = Fraction(64, 3) * gg * inv_oma - 20 - 8 * kp
            return (b1 if b1 >= b2 else b2) + 2
        L1 = Fraction(4 * d * d) + Fraction(8 * d * (d - 2), 3 * (d - 1))
        P1 = Fraction(2 * d * d + 2 * d) + Fraction(8 * d * (d - 2), 3 * (d - 1))
        lr = Fraction(4) + Fraction(8 * (d - 2), 3 * (d - 1))
        L2 = Fraction(4 * d * d) + Fraction(8 * d, 3)
        P2 = Fraction(2 * d * d + 6 * d)
        b1 = gg * L1 * inv_oma - P1 - kp * lr
        b2 = gg * L2 * inv_oma - P2 - 8 * kp
        return (b1 if b1 >= b2 else b2) + d

    costs = [Fraction(0)] * (2 * M)
    for d in range(2, 2 * M):
        tn = Fraction(0)
        if d < M and z[d] > 0:
            n = d + 2
            rm = Fraction(n * (n - 1) * (n - 5), (n - 2) * (n - 3) * (n - 4)) if n >= 5 else Fraction(0)
            ar = Fraction(9 * n * (n - 1) * (n - 2) * (n - 3) * (n - 4)) + rm * ecap[d]
            tn = z[d] * ar * inv_K2 * Fraction(1, n * n * (d + 1) * (d + 1)) * v1_inv(gy(d))
        rfc = Fraction(0)
        if d >= 3:
            sa = 3 if d <= M else 2
            for a in range(sa, d):
                b = d - a + 1
                term = inv_t[a] * yt[b]
                if a == 3 and d >= 4 and b < M and z[b] > 0:
                    term *= hinv[b]
                rfc += term
            rfc *= gt(d)
        costs[d] = K * C * v1_inv(gy(d)) * (d * d) + t[3] * tn + rfc

    min_gap = None
    for d in range(5, 2 * M):
        gap = K * gt(d - 1) * inv_t[d] * al[d - 1] * (d * d) - dloss(d) - 1 - costs[d] - c
        v1_check(gap > 0, f"Finite degree {d} gap <= 0")
        if min_gap is None or gap < min_gap:
            min_gap = gap

    v1_check(al[2 * M - 1] >= at, "alpha[2M-1] < alpha_tail")
    F0 = sum(yt[d] for d in range(2, M)) + y[M] * sum(inv_t[d] for d in range(2, M)) - Fraction(2 * M - 2) * yt[M]
    inv_1mat = v1_inv(Fraction(1) - at)
    Q2 = K * at - (4 * inv_1mat - 2) - K * C * v1_inv(y[M])
    v1_check(Q2 > 0, "Tail Q2 <= 0")
    Q1 = Fraction(8, 3) * inv_1mat - Fraction(11, 3) + yt[M]
    tail_lb = -(F0 + 1 + c) - Q1 * Q1 * v1_inv(4 * Q2)
    v1_check(tail_lb > 0, "Infinite tail lower bound <= 0")

    c2h = c + dloss(2) + 1 + costs[2]
    cmc3 = c - K * t[2] * inv_t[3] * al[2] * 9 + dloss(3) + 1 + costs[3]
    cmc4 = c - K * t[3] * inv_t[4] * al[3] * 16 + dloss(4) + 1 + costs[4]
    v1_check(cmc3 > 0 and cmc4 > 0, "cmc3, cmc4 must be > 0")
    cub = cmc3 * t[3] * inv_K2 * inv_K
    qua = cmc4 * t[4] * inv_K2 * inv_K2
    v1_check(cub >= 0 and qua >= 0, "cub, qua >= 0")
    hb1 = cub * H_raw * Fraction(1, 36) + qua * (B_sup - A_sup * H_raw * Fraction(1, 36))
    hb2 = qua * B_sup
    hb34 = hb1 if hb1 >= hb2 else hb2
    hm = c * C - (c2h * 2 * t[2] * inv_K2 + hb34)
    v1_check(hm > 0, "Head budget margin <= 0")

    # Bellman SOS verification
    bell = p2["bellman"]
    N = bell["N_stages"]
    v1_check(v1_is_int(N) and N >= 1, "N_stages >= 1")
    qb = v1_frac(bell["q"], "bellman.q")
    lines_raw = bell["lines"]
    mus_raw = bell["mus"]
    v1_check(len(lines_raw) == N + 1 and len(mus_raw) == N, "bellman lengths")
    lines = [(v1_frac(x[0], "a"), v1_frac(x[1], "b")) for x in lines_raw]
    mus = [v1_frac(m, "mu") for m in mus_raw]
    v1_check(lines[N][0] == t[M] and lines[N][1] == -t[M], "Bellman terminal line must be (t_M, -t_M)")
    A2 = Fraction(2) * inv_K2

    for i in range(N):
        wi = gt(i + 2)
        ac, bc = lines[i]
        an, bn = lines[i + 1]
        mu = mus[i]
        v1_check(ac >= 0 and an > 0 and ac + bc <= 0 and mu >= 0, f"Bellman stage {i} signs")
        if mu == 0:
            v1_check(ac <= wi, f"Bellman stage {i} ac > wi")
            v1_check(4 * an * (-bc) >= (bn - ac) * (bn - ac), f"Bellman stage {i} mu=0 disc")
        else:
            Delta = mu * (4 * an - mu)
            v1_check(Delta > 0, f"Bellman stage {i} Delta <= 0")
            lr = wi - ac
            ls = bn - wi
            c0 = -bc - mu * A2
            v1_check(Delta * c0 >= an * lr * lr + mu * lr * ls + mu * ls * ls, f"Bellman stage {i} SOS fail")

    v1_check(qb >= 1 and lines[0][0] * qb + lines[0][1] > 0 and qb * (lines[0][0] * qb + lines[0][1]) > C, "Bellman initial contradiction")
    cp_iso = Fraction(1) + K * qb
    return cp_iso, min_gap, tail_lb, hm, N


def v1_verify_pillar3(p3):
    a_fr = v1_frac(p3["a"], "p3.a")
    w0_fr = v1_frac(p3["w0"], "p3.w0")
    u_tail = p3["u_tail"]
    v1_check(a_fr > 0 and w0_fr > 1 and v1_is_int(u_tail) and u_tail >= 2, "P3 scalar bounds")

    atoms = []
    for item in p3["atoms"]:
        v1_check(isinstance(item, list) and len(item) == 4, "P3 atom format")
        s_fr = Fraction(item[0], item[1])
        c_fr = Fraction(item[2], item[3])
        v1_check(s_fr > 0 and c_fr > 0, "P3 atom > 0")
        atoms.append((s_fr, c_fr))
    v1_check(len(atoms) >= 1, "P3 atoms non-empty")

    # 1. Tail check: w0*(1 - exp(-a*u_tail)) > 1
    _, exp_tail_hi = v1_exp_neg_dec(a_fr * u_tail)
    tail_lo = (w0_fr.numerator * (DEC_SCALE - exp_tail_hi)) // w0_fr.denominator
    v1_check(tail_lo > DEC_SCALE, "P3 tail check failed")

    # 2. Adaptive secant-curvature bisection on [1, u_tail]
    # Note: g_0(u) = w0*(1 - exp(-a*u)) is strictly concave => g_0(u) >= secant on [uL, uR]!
    # For each atom g_k(u) = c_k * u * exp(-s_k * u):
    #   g_k''(u) = c_k * s_k * (s_k * u - 2) * exp(-s_k * u).
    #   On [uL, uR]: if s_k*uL >= 2, g_k is convex, and min on [uL, uR] >= min_secant - (h^2/8)*max_u(g_k''(u))!
    #   Wait: even simpler & tighter:
    #   - If s_k*uR <= 2: g_k''(u) <= 0 (concave), so g_k(u) >= secant(u) >= min(g_k(uL), g_k(uR))!
    #   - For any [uL, uR]: g_k''(u) <= max(0, c_k * s_k * (s_k*uR - 2) * exp(-s_k*uL)) =: M2_k.
    #     So g_k(u) >= secant_k(u) - (h^2/8) * M2_k for ALL u in [uL, uR]!
    #   Summing over g_0 + all atoms:
    #     Phi_w(u) >= min(Phi_w(uL), Phi_w(uR)) - (h^2/8) * sum_k M2_k !
    def phi_lo_point(u_fr):
        _, e0_hi = v1_exp_neg_dec(a_fr * u_fr)
        tot = (w0_fr.numerator * (DEC_SCALE - e0_hi)) // w0_fr.denominator
        for s_fr, c_fr in atoms:
            ek_lo, _ = v1_exp_neg_dec(s_fr * u_fr)
            cu = c_fr * u_fr
            tot += (cu.numerator * ek_lo) // cu.denominator
        return tot

    _, exp_m3_hi = v1_exp_neg_dec(Fraction(3))
    leaves = 0
    pts = [Fraction(1)]
    cur = 1
    while cur * 2 < u_tail:
        cur *= 2
        pts.append(Fraction(cur))
    pts.append(Fraction(u_tail))
    vals = [phi_lo_point(p) for p in pts]
    stack = []
    for idx in range(len(pts) - 1, 0, -1):
        stack.append((pts[idx - 1], pts[idx], vals[idx - 1], vals[idx], 0))
    min_phi_lb = tail_lo
    while stack:
        uL, uR, vL, vR, depth = stack.pop()
        h = uR - uL
        h2_8 = h * h * Fraction(1, 8)
        curv_hi = 0
        for s_fr, c_fr in atoms:
            zR = s_fr * uR
            if zR > 2:
                zL = s_fr * uL
                # f(z) = (z - 2) * exp(-z) is strictly increasing on [2, 3] and decreasing on [3, inf)
                if zL >= 3:
                    _, ek_hi = v1_exp_neg_dec(zL)
                    fac = h2_8 * c_fr * s_fr * (zL - 2)
                elif zR <= 3:
                    _, ek_hi = v1_exp_neg_dec(zR)
                    fac = h2_8 * c_fr * s_fr * (zR - 2)
                else:
                    ek_hi = exp_m3_hi
                    fac = h2_8 * c_fr * s_fr
                curv_hi += v1_div_hi(fac.numerator * ek_hi, fac.denominator)
        lb = (vL if vL <= vR else vR) - curv_hi
        if lb > DEC_SCALE:
            leaves += 1
            if lb < min_phi_lb:
                min_phi_lb = lb
        else:
            v1_check(depth < 40, f"P3 bisection exceeded depth at [{uL}, {uR}]")
            uM = (uL + uR) * Fraction(1, 2)
            vM = phi_lo_point(uM)
            stack.append((uM, uR, vM, vR, depth + 1))
            stack.append((uL, uM, vL, vM, depth + 1))

    # 3. Upper bound on I(w) = 2*w0*sqrt(a) + sum c_k / sqrt(s_k) and C_buser = I(w)^2 / pi
    sa_hi = v1_sqrt_hi_dec(a_fr)
    I_hi = v1_div_hi(2 * w0_fr.numerator * sa_hi, w0_fr.denominator)
    for s_fr, c_fr in atoms:
        ss_lo = v1_sqrt_lo_dec(s_fr)
        v1_check(ss_lo > 0, "sqrt(s_k) lo == 0")
        I_hi += v1_div_hi(c_fr.numerator * DEC_SCALE * DEC_SCALE, c_fr.denominator * ss_lo)

    pi_lo, _ = v1_pi_bounds_dec()
    # C_buser_hi (scaled by DEC_SCALE) >= (I_hi / DEC_SCALE)^2 / (pi_lo / DEC_SCALE) * DEC_SCALE = I_hi^2 / pi_lo
    c_buser_hi = v1_div_hi(I_hi * I_hi, pi_lo)
    return c_buser_hi, I_hi, leaves, min_phi_lb


def main():
    if len(sys.argv) < 2:
        cert_path = pathlib.Path(__file__).resolve().parent.joinpath("certificates", "c20c_record.json")
    else:
        cert_path = pathlib.Path(sys.argv[1])
    cert, sha = v1_load_json(cert_path)
    v1_check(cert.get("schema") == "c20c_kls_three_pillar_v2", "Invalid schema")
    v1_check(cert.get("constant") == "20c", "Invalid constant")

    sota = v1_frac(cert["sota_c20c"], "sota_c20c")
    target = v1_frac(cert["target_c20c"], "target_c20c")
    v1_check(target < sota, "target must strictly beat SOTA")

    H_raw, J, A_sup, B_sup, n_p1_ivs, p1_min_m = v1_verify_pillar1(cert["pillar1_concave_quartic_barrier"])
    cp_iso, p2_min_gap, p2_tail, p2_hm, n_bell = v1_verify_pillar2(cert["pillar2_poincare_weighted_appell"], H_raw, A_sup, B_sup)
    c_buser_hi, I_hi, p3_leaves, p3_min_phi = v1_verify_pillar3(cert["pillar3_buser_spectral"])

    # Final check: C_buser * C_P_iso < target^2
    # c_buser_hi / DEC_SCALE * cp_iso < target^2
    lhs = c_buser_hi * cp_iso.numerator * target.denominator * target.denominator
    rhs = DEC_SCALE * cp_iso.denominator * target.numerator * target.numerator
    v1_check(lhs < rhs, "Final bound C_20c < target failed")

    # Compute printable 12-digit decimal enclosure of C_20c (pure integer)
    prod_hi = v1_div_hi(c_buser_hi * cp_iso.numerator, cp_iso.denominator)
    c20c_hi_12 = v1_isqrt(prod_hi * (10 ** 24) // DEC_SCALE) + 1
    cp_12 = (cp_iso.numerator * (10 ** 12)) // cp_iso.denominator
    cb_12 = (c_buser_hi * (10 ** 12)) // DEC_SCALE

    sys.stdout.write("=== C_20c THREE-PILLAR ZERO-FLOAT VERIFICATION V1 PASSED ===\n")
    sys.stdout.write(f"  Certificate SHA-256: {sha}\n")
    sys.stdout.write(f"  Pillar 1 (J={J}): {n_p1_ivs} dyadic intervals, min_margin_1e-6={(p1_min_m * (10 ** 6)) // DEC_SCALE}\n")
    sys.stdout.write(f"  Pillar 2 (M={cert['pillar2_poincare_weighted_appell']['M']}, N={n_bell}): C_P_iso <= {cp_12 // 10**12}.{cp_12 % 10**12:012d}\n")
    sys.stdout.write(f"  Pillar 3 (K={len(cert['pillar3_buser_spectral']['atoms'])}): {p3_leaves} secant leaves, C_buser <= {cb_12 // 10**12}.{cb_12 % 10**12:012d}\n")
    sys.stdout.write(f"  Combined C_20c <= {c20c_hi_12 // 10**12}.{c20c_hi_12 % 10**12:012d} < target {target.numerator}/{target.denominator} (< SOTA {sota.numerator}/{sota.denominator})\n")


if __name__ == "__main__":
    main()
