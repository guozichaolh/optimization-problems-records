"""Independent zero-float verifier V2 for C_117a (Reverse Sidorenko upper bound).

Strictly forbids fractions, math, decimal, float, ast.Div ('/'), and assert.
Uses pure scaled-integer direct symbolic polynomial antiderivative integration
(integrating (la*g + lb)*(p2*g^2 + p1*g + p0) analytically on each kink-free
subinterval) plus exact 2D/4D dyadic measure conservation checks.
"""

import json
import sys


def p2_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def p2_lin_mul(a1, a0, b1, b0):
    # (a1*g + a0) * (b1*g + b0)
    return (a1 * b1, a1 * b0 + a0 * b1, a0 * b0)


def p2_lin_sq(a1, a0):
    return (a1 * a1, 2 * a1 * a0, a0 * a0)


def p2_scale(c, p):
    return (c * p[0], c * p[1], c * p[2])


def int12_lin_poly2_v2(ga, gb, la, lb, p):
    # Exact 12 * int_{ga}^{gb} (la*g + lb) * (p2*g^2 + p1*g + p0) dg
    dg = gb - ga
    if dg <= 0:
        return 0
    p2, p1, p0 = p
    c3 = la * p2
    c2 = la * p1 + lb * p2
    c1 = la * p0 + lb * p1
    c0 = lb * p0
    ga2 = ga * ga
    gb2 = gb * gb
    ga3 = ga2 * ga
    gb3 = gb2 * gb
    ga4 = ga2 * ga2
    gb4 = gb2 * gb2
    return (
        3 * c3 * (gb4 - ga4)
        + 4 * c2 * (gb3 - ga3)
        + 6 * c1 * (gb2 - ga2)
        + 12 * c0 * dg
    )


def poly24_max_q1_v2(gm, lo1, lo0, hi1, hi0, cap):
    # Exact polynomial in g for 24 * int_{lo(g)}^{hi(g)} max(cap, (x + 3*g)/4) dx
    lo_m = lo1 * gm + lo0
    hi_m = hi1 * gm + hi0
    if hi_m <= lo_m:
        return (0, 0, 0)
    d1 = hi1 - lo1
    d0 = hi0 - lo0
    c4 = 4 * cap
    if hi_m + 3 * gm <= c4:
        return (0, 24 * cap * d1, 24 * cap * d0)
    if lo_m + 3 * gm >= c4:
        hi2 = p2_lin_sq(hi1, hi0)
        lo2 = p2_lin_sq(lo1, lo0)
        part1 = (3 * (hi2[0] - lo2[0]), 3 * (hi2[1] - lo2[1]), 3 * (hi2[2] - lo2[2]))
        part2 = (18 * d1, 18 * d0, 0)
        return p2_add(part1, part2)
    # Interior kink: 24*cap*(hi - lo) + 3*(hi + 3*g - 4*cap)^2
    sq = p2_lin_sq(hi1 + 3, hi0 - c4)
    return (3 * sq[0], 24 * cap * d1 + 3 * sq[1], 24 * cap * d0 + 3 * sq[2])


def poly24_min_q1_v2(gm, lo1, lo0, hi1, hi0, cap):
    # Exact polynomial in g for 24 * int_{lo(g)}^{hi(g)} min(cap, (x + 3*g)/4) dx
    lo_m = lo1 * gm + lo0
    hi_m = hi1 * gm + hi0
    if hi_m <= lo_m:
        return (0, 0, 0)
    d1 = hi1 - lo1
    d0 = hi0 - lo0
    c4 = 4 * cap
    if hi_m + 3 * gm <= c4:
        hi2 = p2_lin_sq(hi1, hi0)
        lo2 = p2_lin_sq(lo1, lo0)
        part1 = (3 * (hi2[0] - lo2[0]), 3 * (hi2[1] - lo2[1]), 3 * (hi2[2] - lo2[2]))
        part2 = (18 * d1, 18 * d0, 0)
        return p2_add(part1, part2)
    if lo_m + 3 * gm >= c4:
        return (0, 24 * cap * d1, 24 * cap * d0)
    # Interior kink: 24*cap*(hi - lo) - 3*(4*cap - lo - 3*g)^2
    sq = p2_lin_sq(-(lo1 + 3), c4 - lo0)
    return (-3 * sq[0], 24 * cap * d1 - 3 * sq[1], 24 * cap * d0 - 3 * sq[2])


def poly24_max_q3_v2(gm, lo1, lo0, hi1, hi0, cap):
    # Exact polynomial in g for 24 * int_{lo(g)}^{hi(g)} max(cap, (3*x + g)/4) dx
    lo_m = lo1 * gm + lo0
    hi_m = hi1 * gm + hi0
    if hi_m <= lo_m:
        return (0, 0, 0)
    d1 = hi1 - lo1
    d0 = hi0 - lo0
    c4 = 4 * cap
    if 3 * hi_m + gm <= c4:
        return (0, 24 * cap * d1, 24 * cap * d0)
    if 3 * lo_m + gm >= c4:
        hi2 = p2_lin_sq(hi1, hi0)
        lo2 = p2_lin_sq(lo1, lo0)
        part1 = (9 * (hi2[0] - lo2[0]), 9 * (hi2[1] - lo2[1]), 9 * (hi2[2] - lo2[2]))
        part2 = (6 * d1, 6 * d0, 0)
        return p2_add(part1, part2)
    # Interior kink: 24*cap*(hi - lo) + (3*hi + g - 4*cap)^2
    sq = p2_lin_sq(3 * hi1 + 1, 3 * hi0 - c4)
    return (sq[0], 24 * cap * d1 + sq[1], 24 * cap * d0 + sq[2])


def poly24_min_q3_v2(gm, lo1, lo0, hi1, hi0, cap):
    # Exact polynomial in g for 24 * int_{lo(g)}^{hi(g)} min(cap, (3*x + g)/4) dx
    lo_m = lo1 * gm + lo0
    hi_m = hi1 * gm + hi0
    if hi_m <= lo_m:
        return (0, 0, 0)
    d1 = hi1 - lo1
    d0 = hi0 - lo0
    c4 = 4 * cap
    if 3 * hi_m + gm <= c4:
        hi2 = p2_lin_sq(hi1, hi0)
        lo2 = p2_lin_sq(lo1, lo0)
        part1 = (9 * (hi2[0] - lo2[0]), 9 * (hi2[1] - lo2[1]), 9 * (hi2[2] - lo2[2]))
        part2 = (6 * d1, 6 * d0, 0)
        return p2_add(part1, part2)
    if 3 * lo_m + gm >= c4:
        return (0, 24 * cap * d1, 24 * cap * d0)
    # Interior kink: 24*cap*(hi - lo) - (4*cap - 3*lo - g)^2
    sq = p2_lin_sq(-(3 * lo1 + 1), c4 - 3 * lo0)
    return (-sq[0], 24 * cap * d1 - sq[1], 24 * cap * d0 - sq[2])


def poly1536_ir_v2(gm, a3_d, tp, a3_w, G):
    if a3_d > gm:
        ulo1, ulo0 = 0, a3_d
    else:
        ulo1, ulo0 = 1, 0
    if a3_w > gm:
        cr1, cr0 = 0, a3_w
    else:
        cr1, cr0 = 1, 0
    ulo2 = p2_lin_sq(ulo1, ulo0)
    p_cr = p2_lin_mul(cr1, cr0, -ulo1, tp - ulo0)
    p_ce2 = (
        2 * p_cr[0] - ulo2[0],
        2 * p_cr[1] - ulo2[1],
        2 * p_cr[2] + G * G - ulo2[2] + 2 * G * (tp - G),
    )
    p_b7a = poly24_max_q1_v2(gm, ulo1, ulo0, 0, tp, a3_w)
    p_b7b_lo = (-6 * ulo1 - 9 * ulo2[0], 6 * (G - ulo0) - 9 * ulo2[1], 9 * (G * G - ulo2[2]))
    p_b7b_hi = poly24_min_q3_v2(gm, 0, G, 0, tp, G)
    p_b7 = p2_add(p_b7a, p2_add(p_b7b_lo, p_b7b_hi))
    return p2_add(p2_scale(180, p_ce2), p2_scale(17, p_b7))


def poly1536_il_v2(gm, tau, b1_d, b1_w):
    if b1_d < gm:
        shi1, shi0 = 0, b1_d
    else:
        shi1, shi0 = 1, 0
    if b1_w < gm:
        el1, el0 = 0, b1_w
    else:
        el1, el0 = 1, 0
    shi2 = p2_lin_sq(shi1, shi0)
    p_el = p2_lin_mul(el1, el0, shi1, shi0 - tau)
    p_ce2 = (
        shi2[0] + 2 * p_el[0],
        shi2[1] + 2 * p_el[1],
        shi2[2] + 2 * p_el[2],
    )
    p_b7a1 = poly24_max_q3_v2(gm, 0, tau, 0, 0, 0)
    p_b7a2 = (9 * shi2[0] + 6 * shi1, 9 * shi2[1] + 6 * shi0, 9 * shi2[2])
    p_b7b = poly24_min_q1_v2(gm, 0, tau, shi1, shi0, b1_w)
    p_b7 = p2_add(p2_add(p_b7a1, p_b7a2), p_b7b)
    return p2_add(p2_scale(180, p_ce2), p2_scale(17, p_b7))


def poly1536_m_left_v2(gm, s_fix, b1_w):
    # Exact linear polynomial (0, m1, m0) for 1536 * M(s_fix, g; 0, b1_w) = 6 * 256 * M
    c_val = s_fix if s_fix > 0 else 0
    if b1_w < gm:
        e1, e0 = 0, b1_w
    else:
        e1, e0 = 1, 0
    c4 = 4 * c_val
    if c4 >= 3 * s_fix + gm:
        m1_1, m1_0 = 0, c4
    else:
        m1_1, m1_0 = 1, 3 * s_fix
    b4 = 4 * b1_w
    if b4 <= s_fix + 3 * gm:
        m2_1, m2_0 = 0, b4
    else:
        m2_1, m2_0 = 3, s_fix
    lin1 = 6 * (60 * e1 + 17 * (m1_1 + m2_1))
    lin0 = 6 * (60 * (c_val + e0) + 17 * (m1_0 + m2_0))
    return (0, lin1, lin0)


def unique_sorted_ints_v2(raw_vals, lo_lim, hi_lim):
    out = []
    for v in raw_vals:
        if lo_lim <= v <= hi_lim and v not in out:
            out.append(v)
    out.sort()
    return out


def r18432_fubini_v2(tau, b1_d, a3_d, tp, b1_w, a3_w, G):
    # Exact 18432 * R = 12 * 1536 * R via direct polynomial antiderivatives
    raw = (
        0, G, b1_d, a3_d, b1_w, a3_w,
        (4 * a3_w - a3_d) // 3,
        (4 * a3_w - tp) // 3,
        4 * G - 3 * tp,
        (4 * b1_w - b1_d) // 3,
        (4 * b1_w - tau) // 3,
        -3 * tau,
    )
    kinks = unique_sorted_ints_v2(raw, 0, G)
    total = 0
    for idx in range(len(kinks) - 1):
        ga = kinks[idx]
        gb = kinks[idx + 1]
        gm = (ga + gb) >> 1
        if b1_d < gm:
            sa, sb = 0, b1_d - tau
        else:
            sa, sb = 1, -tau
        if a3_d > gm:
            ua, ub = 0, tp - a3_d
        else:
            ua, ub = -1, tp
        p_ir = poly1536_ir_v2(gm, a3_d, tp, a3_w, G)
        p_il = poly1536_il_v2(gm, tau, b1_d, b1_w)
        total += int12_lin_poly2_v2(ga, gb, sa, sb, p_ir) - int12_lin_poly2_v2(ga, gb, ua, ub, p_il)
    return total


def r18432_slice_s_v2(s_fix, a3_d, tp, b1_w, a3_w, G):
    g0 = s_fix if s_fix > 0 else 0
    if g0 >= G:
        return 0
    raw = (
        g0, G, a3_d, a3_w, b1_w,
        (4 * a3_w - a3_d) // 3,
        (4 * a3_w - tp) // 3,
        4 * G - 3 * tp,
        -3 * s_fix,
        (4 * b1_w - s_fix) // 3,
    )
    kinks = unique_sorted_ints_v2(raw, g0, G)
    total = 0
    for idx in range(len(kinks) - 1):
        ga = kinks[idx]
        gb = kinks[idx + 1]
        gm = (ga + gb) >> 1
        if a3_d > gm:
            ua, ub = 0, tp - a3_d
        else:
            ua, ub = -1, tp
        p_ir = poly1536_ir_v2(gm, a3_d, tp, a3_w, G)
        p_ml = poly1536_m_left_v2(gm, s_fix, b1_w)
        total += int12_lin_poly2_v2(ga, gb, 0, 1, p_ir) - int12_lin_poly2_v2(ga, gb, ua, ub, p_ml)
    return total


def r18432_slice_u_v2(u_fix, tau, b1_d, b1_w, a3_w, G):
    return r18432_slice_s_v2(G - u_fix, G - b1_d, G - tau, G - a3_w, G - b1_w, G)


def rho1536_pt_v2(s, u, b1_w, a3_w, G):
    # Direct integration of 1536 * (M(g, u; a3_w, G) - M(s, g; 0, b1_w)) over [lo, hi]
    if s >= u:
        return 0
    lo = s if s > 0 else 0
    hi = u if u < G else G
    if lo >= hi:
        return 0
    # 2 * int max(a3_w, g) + 2*hi*(hi-lo)
    if hi <= a3_w:
        i_max = 2 * a3_w * (hi - lo)
    elif lo >= a3_w:
        i_max = hi * hi - lo * lo
    else:
        d = hi - a3_w
        i_max = 2 * a3_w * (hi - lo) + d * d
    if hi <= b1_w:
        i_min = hi * hi - lo * lo
    elif lo >= b1_w:
        i_min = 2 * b1_w * (hi - lo)
    else:
        d = b1_w - lo
        i_min = 2 * b1_w * (hi - lo) - d * d
    ce_diff2 = (i_max + 2 * hi * (hi - lo)) - (2 * lo * (hi - lo) + i_min)

    # 24 * B7 terms
    c4_a = 4 * a3_w
    if 3 * hi + u <= c4_a:
        r1 = 24 * a3_w * (hi - lo)
    elif 3 * lo + u >= c4_a:
        r1 = 9 * (hi * hi - lo * lo) + 6 * u * (hi - lo)
    else:
        d = 3 * hi + u - c4_a
        r1 = 24 * a3_w * (hi - lo) + d * d

    c4_h = 4 * hi
    if hi + 3 * u <= c4_h:
        r2 = 3 * (hi * hi - lo * lo) + 18 * u * (hi - lo)
    elif lo + 3 * u >= c4_h:
        r2 = 24 * hi * (hi - lo)
    else:
        d = c4_h - lo - 3 * u
        r2 = 24 * hi * (hi - lo) - 3 * d * d

    c4_l = 4 * lo
    if hi + 3 * s <= c4_l:
        l1 = 24 * lo * (hi - lo)
    elif lo + 3 * s >= c4_l:
        l1 = 3 * (hi * hi - lo * lo) + 18 * s * (hi - lo)
    else:
        d = hi + 3 * s - c4_l
        l1 = 24 * lo * (hi - lo) + 3 * d * d

    c4_b = 4 * b1_w
    if 3 * hi + s <= c4_b:
        l2 = 9 * (hi * hi - lo * lo) + 6 * s * (hi - lo)
    elif 3 * lo + s >= c4_b:
        l2 = 24 * b1_w * (hi - lo)
    else:
        d = c4_b - 3 * lo - s
        l2 = 24 * b1_w * (hi - lo) - d * d

    val = 180 * ce_diff2 + 17 * ((r1 + r2) - (l1 + l2))
    return val if val > 0 else 0


def n6_slice_s_v2(s_fix, a3_d, tp, G):
    lo = s_fix if s_fix > 0 else 0
    u0 = a3_d if a3_d > lo else lo
    res = 6 * (tp - G) * (G - lo)
    if u0 < G:
        res += 3 * ((G - lo) * (G - lo) - (u0 - lo) * (u0 - lo))
    return res


def n6_slice_u_v2(u_fix, tau, b1_d, G):
    return n6_slice_s_v2(G - u_fix, G - b1_d, G - tau, G)


def lplus_v2(s, u, G):
    if s >= u:
        return 0
    lo = s if s > 0 else 0
    hi = u if u < G else G
    return hi - lo if hi > lo else 0


def pos_cube_v2(x):
    return x * x * x if x > 0 else 0


def pos_sq_v2(x):
    return x * x if x > 0 else 0


def n6_rect_v2(sa, sb, ua, ub, G):
    if sb <= sa or ub <= ua:
        return 0
    total = 0
    for si in (0, 1):
        s0 = sa if si == 0 else (sa if sa > 0 else 0)
        s1 = (sb if sb < 0 else 0) if si == 0 else sb
        if s1 <= s0:
            continue
        ds = s1 - s0
        for ui in (0, 1):
            u0 = ua if ui == 0 else (ua if ua > G else G)
            u1 = (ub if ub < G else G) if ui == 0 else ub
            if u1 <= u0:
                continue
            du = u1 - u0
            if si == 0 and ui == 1:
                total += 6 * G * ds * du
            elif si == 0 and ui == 0:
                total += 3 * ds * (u1 * u1 - u0 * u0)
            elif si == 1 and ui == 1:
                total += du * (6 * G * ds - 3 * (s1 * s1 - s0 * s0))
            else:
                total += (
                    pos_cube_v2(u1 - s0)
                    + pos_cube_v2(u0 - s1)
                    - pos_cube_v2(u1 - s1)
                    - pos_cube_v2(u0 - s0)
                )
    return total


def d2_rect_v2(sa, sb, ua, ub):
    if sb <= sa or ub <= ua:
        return 0
    return (
        pos_sq_v2(ub - sa)
        + pos_sq_v2(ua - sb)
        - pos_sq_v2(ub - sb)
        - pos_sq_v2(ua - sa)
    )


def n6_nf_v2(tau, b1, a3, tp, G):
    out = (
        6 * (-tau) * (tp - G) * G
        + 3 * (-tau) * (G * G - a3 * a3)
        + 3 * (tp - G) * (2 * G * b1 - b1 * b1)
        + 3 * b1 * (G * G - a3 * a3)
        - 3 * (G - a3) * b1 * b1
    )
    if b1 > a3:
        d = b1 - a3
        out += d * d * d
    return out


def d2_nf_v2(tau, b1, a3, tp):
    out = 2 * (b1 - tau) * (tp - a3)
    if b1 > a3:
        d = b1 - a3
        out -= d * d
    return out


def q_ineq_v2(n6, d2, r18432, cn, cd):
    # (n6 / 6)^2 <= (cn / cd) * (d2 / 2) * (r18432 / 18432)
    # <=> n6^2 * 1024 * cd <= cn * d2 * r18432
    if n6 <= 0:
        return True
    if d2 <= 0 or r18432 <= 0:
        return False
    return n6 * n6 * 1024 * cd <= cn * d2 * r18432


def check_p1_leaf_v2(ea, ka, ep, kp, cn, cd):
    em = ea if ea > ep else ep
    G = 6 << em
    a0 = ka * (6 << (em - ea))
    a1 = (ka + 1) * (6 << (em - ea))
    p0 = kp * (6 << (em - ep))
    p1 = (kp + 1) * (6 << (em - ep))
    da3 = a1 - a0
    dtp = p1 - p0

    n0 = n6_slice_s_v2(-G, a1, p0, G)
    d0 = 2 * (p0 - a1)
    r0 = r18432_slice_s_v2(-G, a1, p0, G, a0, G)
    nd = 6 * da3 * a1
    dd = 2 * da3
    rd = r18432_slice_s_v2(-G, a0, p0, G, a0, G) - r0
    if rd < 0:
        rd = 0
    nb = 6 * G * dtp
    db = 2 * dtp
    rb = 12 * dtp * rho1536_pt_v2(-G, p0, G, a0, G)

    for d_bit in (0, 1):
        for b_bit in (0, 1):
            nc = n0 + (nd if d_bit else 0) + (nb if b_bit else 0)
            dc = d0 + (dd if d_bit else 0) + (db if b_bit else 0)
            rc = r0 + (rd if d_bit else 0) + (rb if b_bit else 0)
            if not q_ineq_v2(nc, dc, rc, cn, cd):
                return False
    return True


def check_p0_leaf_v2(mode, et, kt, eb, kb, ea, ka, ep, kp, cn, cd):
    em = et
    if eb > em:
        em = eb
    if ea > em:
        em = ea
    if ep > em:
        em = ep
    G = 6 << em
    st = 6 << (em - et)
    sb = 6 << (em - eb)
    sa = 6 << (em - ea)
    sp = 6 << (em - ep)
    t0 = kt * st
    t1 = (kt + 1) * st
    b0 = kb * sb
    b1 = (kb + 1) * sb
    a0 = ka * sa
    a1 = (ka + 1) * sa
    p0 = kp * sp
    p1 = (kp + 1) * sp

    if mode == "A":
        dtau = t1 - t0
        db1 = b1 - b0
        da3 = a1 - a0
        dtp = p1 - p0
        n00 = n6_nf_v2(t1, b0, a1, p0, G)
        d00 = d2_nf_v2(t1, b0, a1, p0)
        r00 = r18432_fubini_v2(t1, b0, a1, p0, b1, a0, G)

        na0 = n6_rect_v2(t0, t1, a1, p0, G)
        da0 = 2 * dtau * (p0 - a1)
        rs_base = r18432_slice_s_v2(t1, a1, p0, b1, a0, G)
        ra0 = dtau * rs_base

        n0b = n6_rect_v2(t1, b0, p0, p1, G)
        d0b = 2 * dtp * (b0 - t1)
        ru_base = r18432_slice_u_v2(p0, t1, b0, b1, a0, G)
        r0b = dtp * ru_base

        nab = 6 * G * dtau * dtp
        dab = 2 * dtau * dtp
        rab = 12 * dtau * dtp * rho1536_pt_v2(t1, p0, b1, a0, G)

        ng0 = db1 * n6_slice_s_v2(b0, a1, p0, G)
        dg0 = d2_rect_v2(b0, b1, a1, p0)
        r_b1_a1 = r18432_fubini_v2(t1, b1, a1, p0, b1, a0, G)
        rg0 = r_b1_a1 - r00
        if rg0 < 0:
            rg0 = 0

        n0d = da3 * n6_slice_u_v2(a1, t1, b0, G)
        d0d = d2_rect_v2(t1, b0, a0, a1)
        r_b0_a0 = r18432_fubini_v2(t1, b0, a0, p0, b1, a0, G)
        r0d = r_b0_a0 - r00
        if r0d < 0:
            r0d = 0

        ngd = 6 * db1 * da3 * lplus_v2(b0, a1, G)
        dgd = d2_rect_v2(b0, b1, a0, a1)
        r_b1_a0 = r18432_fubini_v2(t1, b1, a0, p0, b1, a0, G)
        rgd = r_b1_a0 - r_b1_a1 - r_b0_a0 + r00
        if rgd < 0:
            rgd = 0

        ngb = 6 * db1 * dtp * (G - b0)
        dgb = 2 * db1 * dtp
        rgb_diff = r18432_slice_u_v2(p0, t1, b1, b1, a0, G) - ru_base
        rgb = dtp * (rgb_diff if rgb_diff > 0 else 0)

        nad = 6 * dtau * da3 * a1
        dad = 2 * dtau * da3
        rad_diff = r18432_slice_s_v2(t1, a0, p0, b1, a0, G) - rs_base
        rad = dtau * (rad_diff if rad_diff > 0 else 0)

        for a_bit in (0, 1):
            for b_bit in (0, 1):
                for g_bit in (0, 1):
                    for d_bit in (0, 1):
                        nc = n00
                        dc = d00
                        rc = r00
                        if a_bit:
                            nc += na0; dc += da0; rc += ra0
                        if b_bit:
                            nc += n0b; dc += d0b; rc += r0b
                        if a_bit and b_bit:
                            nc += nab; dc += dab; rc += rab
                        if g_bit:
                            nc += ng0; dc += dg0; rc += rg0
                        if d_bit:
                            nc += n0d; dc += d0d; rc += r0d
                        if g_bit and d_bit:
                            nc += ngd; dc += dgd; rc += rgd
                        if g_bit and b_bit:
                            nc += ngb; dc += dgb; rc += rgb
                        if a_bit and d_bit:
                            nc += nad; dc += dad; rc += rad
                        if not q_ineq_v2(nc, dc, rc, cn, cd):
                            return False
        return True

    if mode == "B":
        hi_w = a1 if a1 > b1 else b1
        ds_lo = p0 - hi_w
        if ds_lo <= 0:
            return False
        ns_hi = n6_slice_s_v2(t0, a0, p1, G)
        rs_lo = r18432_slice_s_v2(b1, a1, p0, b1, a0, G)
        return q_ineq_v2(ns_hi, 2 * ds_lo, rs_lo, cn, cd)

    if mode == "C":
        m1 = G - b0
        m2 = G - a0
        hi_w = m1 if m1 > m2 else m2
        du_lo = (G - t1) - hi_w
        if du_lo <= 0:
            return False
        nu_hi = n6_slice_s_v2(G - p1, G - b1, G - t0, G)
        ru_lo = r18432_slice_s_v2(G - a0, G - b0, G - t1, G - a0, G - b1, G)
        return q_ineq_v2(nu_hi, 2 * du_lo, ru_lo, cn, cd)

    return False


def igcd_v2(a, b):
    while b:
        a, b = b, a % b
    return a


def verify_certificate_v2(cert_path):
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)

    if cert.get("problem") != "117a":
        raise ValueError("Invalid problem tag")
    rm = cert.get("rule_M", {})
    if (
        rm.get("w_ce_num") != 15
        or rm.get("w_b7_num") != 17
        or rm.get("w_den") != 64
        or rm.get("lam_num") != 1
        or rm.get("lam_den") != 4
    ):
        raise ValueError("Rule M parameters mismatch")
    if cert.get("cutoff_S") != 1:
        raise ValueError("cutoff_S must be 1")

    cn = cert.get("bound_num")
    cd = cert.get("bound_den")
    if not (isinstance(cn, int) and isinstance(cd, int) and cn > 0 and cd > 0):
        raise ValueError("Invalid rational bound")

    # (P3)
    r_p3_1536 = rho1536_pt_v2(-1, 2, 1, 0, 1)
    if 1536 * cd > cn * r_p3_1536:
        raise ValueError("P3 check failed")
    g_p3 = igcd_v2(r_p3_1536, 1536)

    # (P1) with exact area conservation
    p1_tree = cert.get("p1_tree", "")
    if not isinstance(p1_tree, str) or len(p1_tree) == 0:
        raise ValueError("Empty p1_tree")
    stack1 = [(0, 0, 0, 1, 0)]
    pos1 = 0
    leaves1 = 0
    vol1 = 0
    shift1 = 64
    while stack1:
        if pos1 >= len(p1_tree):
            raise ValueError("Truncated p1_tree")
        ch = p1_tree[pos1]
        pos1 += 1
        ea, ka, ep, kp, dep = stack1.pop()
        if ch == "A":
            if not check_p1_leaf_v2(ea, ka, ep, kp, cn, cd):
                raise ValueError("P1 leaf failed at pos " + str(pos1))
            leaves1 += 1
            vol1 += 1 << (shift1 - dep)
        elif ch == "0":
            stack1.append((ea + 1, 2 * ka + 1, ep, kp, dep + 1))
            stack1.append((ea + 1, 2 * ka, ep, kp, dep + 1))
        elif ch == "1":
            stack1.append((ea, ka, ep + 1, 2 * kp + 1, dep + 1))
            stack1.append((ea, ka, ep + 1, 2 * kp, dep + 1))
        else:
            raise ValueError("Illegal char in p1_tree")
    if pos1 != len(p1_tree) or leaves1 != cert.get("p1_leaves"):
        raise ValueError("p1_tree mismatch")
    if vol1 != (1 << shift1):
        raise ValueError("p1_tree area conservation failed")

    # (P0) with exact 4D volume conservation
    p0_tree = cert.get("p0_tree", "")
    if not isinstance(p0_tree, str) or len(p0_tree) == 0:
        raise ValueError("Empty p0_tree")
    stack0 = [(0, -1, 0, 0, 0, 0, 0, 1, 0)]
    pos0 = 0
    leaves0 = 0
    sym0 = 0
    vol0 = 0
    shift0 = 80
    while stack0:
        if pos0 >= len(p0_tree):
            raise ValueError("Truncated p0_tree")
        ch = p0_tree[pos0]
        pos0 += 1
        et, kt, eb, kb, ea, ka, ep, kp, dep = stack0.pop()
        if ch == "S":
            em = eb if eb > ea else ea
            if (kb << (em - eb)) + (ka << (em - ea)) < (1 << em):
                raise ValueError("Invalid symmetry prune at pos " + str(pos0))
            sym0 += 1
            vol0 += 1 << (shift0 - dep)
        elif ch in ("A", "B", "C"):
            if not check_p0_leaf_v2(ch, et, kt, eb, kb, ea, ka, ep, kp, cn, cd):
                raise ValueError("P0 leaf failed at pos " + str(pos0))
            leaves0 += 1
            vol0 += 1 << (shift0 - dep)
        elif ch == "0":
            stack0.append((et + 1, 2 * kt + 1, eb, kb, ea, ka, ep, kp, dep + 1))
            stack0.append((et + 1, 2 * kt, eb, kb, ea, ka, ep, kp, dep + 1))
        elif ch == "1":
            stack0.append((et, kt, eb + 1, 2 * kb + 1, ea, ka, ep, kp, dep + 1))
            stack0.append((et, kt, eb + 1, 2 * kb, ea, ka, ep, kp, dep + 1))
        elif ch == "2":
            stack0.append((et, kt, eb, kb, ea + 1, 2 * ka + 1, ep, kp, dep + 1))
            stack0.append((et, kt, eb, kb, ea + 1, 2 * ka, ep, kp, dep + 1))
        elif ch == "3":
            stack0.append((et, kt, eb, kb, ea, ka, ep + 1, 2 * kp + 1, dep + 1))
            stack0.append((et, kt, eb, kb, ea, ka, ep + 1, 2 * kp, dep + 1))
        else:
            raise ValueError("Illegal char in p0_tree")
    if pos0 != len(p0_tree) or leaves0 != cert.get("p0_leaves") or sym0 != cert.get("p0_sym_pruned"):
        raise ValueError("p0_tree mismatch")
    if vol0 != (1 << shift0):
        raise ValueError("p0_tree volume conservation failed")

    return {
        "bound_num": cn,
        "bound_den": cd,
        "p3_rho_num": r_p3_1536 // g_p3,
        "p3_rho_den": 1536 // g_p3,
        "p1_leaves": leaves1,
        "p0_leaves": leaves0,
        "p0_sym_pruned": sym0,
    }


def main():
    if len(sys.argv) != 2:
        sys.stderr.write("Usage: python verify_c117a_v2.py <cert.json>\n")
        sys.exit(2)
    res = verify_certificate_v2(sys.argv[1])
    sys.stdout.write(
        "V2 PASS: C_117 <= "
        + str(res["bound_num"])
        + "/"
        + str(res["bound_den"])
        + " | P3 rho="
        + str(res["p3_rho_num"])
        + "/"
        + str(res["p3_rho_den"])
        + " | P1 leaves="
        + str(res["p1_leaves"])
        + " | P0 leaves="
        + str(res["p0_leaves"])
        + " (sym="
        + str(res["p0_sym_pruned"])
        + ") | exact-volume=1\n"
    )


if __name__ == "__main__":
    main()
