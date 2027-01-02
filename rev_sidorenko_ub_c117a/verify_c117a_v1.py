"""Independent zero-float verifier V1 for C_117a (Reverse Sidorenko upper bound).

Pure-stdlib exact scaled-integer arithmetic using exact piecewise-cubic Simpson
quadrature on kink-free subintervals of g in [0, G] (where G = 6 * 2^E so every
endpoint, kink, and midpoint is an exact integer).
Zero float, zero ast.Div ('/'), zero assert.
"""

from fractions import Fraction
import json
import sys


# All length quantities are scaled by G = 6 * 2^E (divisible by 6).
# Exact 24 * int_a^b max(cap, (num_m * x + num_k) / 4) dx for num_m in {1, 3}:
def int24_max_q1_v1(a, b, cap, k3):
    # 24 * int_a^b max(cap, (x + 3*k3) / 4) dx
    if b <= a:
        return 0
    c4 = 4 * cap
    if b + 3 * k3 <= c4:
        return 24 * cap * (b - a)
    if a + 3 * k3 >= c4:
        return 3 * (b * b - a * a) + 18 * k3 * (b - a)
    d = b + 3 * k3 - c4
    return 24 * cap * (b - a) + 3 * d * d


def int24_min_q1_v1(a, b, cap, k3):
    # 24 * int_a^b min(cap, (x + 3*k3) / 4) dx
    if b <= a:
        return 0
    c4 = 4 * cap
    if b + 3 * k3 <= c4:
        return 3 * (b * b - a * a) + 18 * k3 * (b - a)
    if a + 3 * k3 >= c4:
        return 24 * cap * (b - a)
    d = c4 - a - 3 * k3
    return 24 * cap * (b - a) - 3 * d * d


def int24_max_q3_v1(a, b, cap, k1):
    # 24 * int_a^b max(cap, (3*x + k1) / 4) dx
    if b <= a:
        return 0
    c4 = 4 * cap
    if 3 * b + k1 <= c4:
        return 24 * cap * (b - a)
    if 3 * a + k1 >= c4:
        return 9 * (b * b - a * a) + 6 * k1 * (b - a)
    d = 3 * b + k1 - c4
    return 24 * cap * (b - a) + d * d


def int24_min_q3_v1(a, b, cap, k1):
    # 24 * int_a^b min(cap, (3*x + k1) / 4) dx
    if b <= a:
        return 0
    c4 = 4 * cap
    if 3 * b + k1 <= c4:
        return 9 * (b * b - a * a) + 6 * k1 * (b - a)
    if 3 * a + k1 >= c4:
        return 24 * cap * (b - a)
    d = c4 - 3 * a - k1
    return 24 * cap * (b - a) - d * d


def int2_max_id_v1(a, b, cap):
    # 2 * int_a^b max(cap, x) dx
    if b <= a:
        return 0
    if b <= cap:
        return 2 * cap * (b - a)
    if a >= cap:
        return b * b - a * a
    d = b - cap
    return 2 * cap * (b - a) + d * d


def int2_min_id_v1(a, b, cap):
    # 2 * int_a^b min(cap, x) dx
    if b <= a:
        return 0
    if b <= cap:
        return b * b - a * a
    if a >= cap:
        return 2 * cap * (b - a)
    d = cap - a
    return 2 * cap * (b - a) - d * d


def m256_v1(x, y, wl, wr):
    # Exact 256 * M(x, y; wl, wr)
    c = wl if wl > x else x
    e = wr if wr < y else y
    c4 = 4 * c
    e4 = 4 * e
    t1 = 3 * x + y
    t2 = x + 3 * y
    m1 = c4 if c4 > t1 else t1
    m2 = e4 if e4 < t2 else t2
    return 60 * (c + e) + 17 * (m1 + m2)


def rho1536_pt_v1(s, u, b1_w, a3_w, G):
    # Exact 1536 * rho(s, u; b1_w, a3_w) on [0, G]
    if s >= u:
        return 0
    lo = s if s > 0 else 0
    hi = u if u < G else G
    if lo >= hi:
        return 0
    ce_r2 = int2_max_id_v1(lo, hi, a3_w) + 2 * hi * (hi - lo)
    ce_l2 = 2 * lo * (hi - lo) + int2_min_id_v1(lo, hi, b1_w)
    b7_r24 = int24_max_q3_v1(lo, hi, a3_w, u) + int24_min_q1_v1(lo, hi, hi, u)
    b7_l24 = int24_max_q1_v1(lo, hi, lo, s) + int24_min_q3_v1(lo, hi, b1_w, s)
    val = 180 * (ce_r2 - ce_l2) + 17 * (b7_r24 - b7_l24)
    return val if val > 0 else 0


def eval_fubini1536_g_v1(g, tau, b1_d, a3_d, tp, b1_w, a3_w, G):
    # Exact 1536 * F(g) on [0, G]
    s_hi = b1_d if b1_d < g else g
    u_lo = a3_d if a3_d > g else g
    c_r = a3_w if a3_w > g else g
    # 2 * I_R_ce
    ir_ce2 = 2 * c_r * (tp - u_lo) + (G * G - u_lo * u_lo) + 2 * G * (tp - G)
    # 24 * I_R_b7
    ir_b7_24 = (
        int24_max_q1_v1(u_lo, tp, a3_w, g)
        + 6 * g * (G - u_lo)
        + 9 * (G * G - u_lo * u_lo)
        + int24_min_q3_v1(G, tp, G, g)
    )
    ir1536 = 180 * ir_ce2 + 17 * ir_b7_24

    e_l = b1_w if b1_w < g else g
    il_ce2 = s_hi * s_hi + 2 * e_l * (s_hi - tau)
    il_b7_24 = (
        int24_max_q3_v1(tau, 0, 0, g)
        + 9 * s_hi * s_hi
        + 6 * g * s_hi
        + int24_min_q1_v1(tau, s_hi, b1_w, g)
    )
    il1536 = 180 * il_ce2 + 17 * il_b7_24
    return (s_hi - tau) * ir1536 - (tp - u_lo) * il1536


def r9216_fubini_v1(tau, b1_d, a3_d, tp, b1_w, a3_w, G):
    # Exact 9216 * R = 6 * 1536 * R via exact Simpson on kink-free subintervals.
    # All inputs are divisible by 6, so all kinks and midpoints are exact integers.
    raw = (
        0, G, b1_d, a3_d, b1_w, a3_w,
        (4 * a3_w - a3_d) // 3,
        (4 * a3_w - tp) // 3,
        4 * G - 3 * tp,
        (4 * b1_w - b1_d) // 3,
        (4 * b1_w - tau) // 3,
        -3 * tau,
    )
    kinks = sorted({k for k in raw if 0 <= k <= G})
    total = 0
    for idx in range(len(kinks) - 1):
        ga = kinks[idx]
        gb = kinks[idx + 1]
        gm = (ga + gb) >> 1
        fa = eval_fubini1536_g_v1(ga, tau, b1_d, a3_d, tp, b1_w, a3_w, G)
        fm = eval_fubini1536_g_v1(gm, tau, b1_d, a3_d, tp, b1_w, a3_w, G)
        fb = eval_fubini1536_g_v1(gb, tau, b1_d, a3_d, tp, b1_w, a3_w, G)
        total += (gb - ga) * (fa + 4 * fm + fb)
    return total


def eval_slice1536_g_v1(g, s_fix, a3_d, tp, b1_w, a3_w, G):
    u_lo = a3_d if a3_d > g else g
    c_r = a3_w if a3_w > g else g
    ir_ce2 = 2 * c_r * (tp - u_lo) + (G * G - u_lo * u_lo) + 2 * G * (tp - G)
    ir_b7_24 = (
        int24_max_q1_v1(u_lo, tp, a3_w, g)
        + 6 * g * (G - u_lo)
        + 9 * (G * G - u_lo * u_lo)
        + int24_min_q3_v1(G, tp, G, g)
    )
    ir1536 = 180 * ir_ce2 + 17 * ir_b7_24
    return ir1536 - (tp - u_lo) * 6 * m256_v1(s_fix, g, 0, b1_w)


def r9216_slice_s_v1(s_fix, a3_d, tp, b1_w, a3_w, G):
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
    kinks = sorted({k for k in raw if g0 <= k <= G})
    total = 0
    for idx in range(len(kinks) - 1):
        ga = kinks[idx]
        gb = kinks[idx + 1]
        gm = (ga + gb) >> 1
        fa = eval_slice1536_g_v1(ga, s_fix, a3_d, tp, b1_w, a3_w, G)
        fm = eval_slice1536_g_v1(gm, s_fix, a3_d, tp, b1_w, a3_w, G)
        fb = eval_slice1536_g_v1(gb, s_fix, a3_d, tp, b1_w, a3_w, G)
        total += (gb - ga) * (fa + 4 * fm + fb)
    return total


def r9216_slice_u_v1(u_fix, tau, b1_d, b1_w, a3_w, G):
    return r9216_slice_s_v1(G - u_fix, G - b1_d, G - tau, G - a3_w, G - b1_w, G)


def n6_slice_s_v1(s_fix, a3_d, tp, G):
    # Exact 6 * n_slice_s
    lo = s_fix if s_fix > 0 else 0
    u0 = a3_d if a3_d > lo else lo
    res = 6 * (tp - G) * (G - lo)
    if u0 < G:
        d1 = G - lo
        d0 = u0 - lo
        res += 3 * (d1 * d1 - d0 * d0)
    return res


def n6_slice_u_v1(u_fix, tau, b1_d, G):
    return n6_slice_s_v1(G - u_fix, G - b1_d, G - tau, G)


def lplus_int_v1(s, u, G):
    if s >= u:
        return 0
    lo = s if s > 0 else 0
    hi = u if u < G else G
    return hi - lo if hi > lo else 0


def f3_6_v1(s, u):
    d = u - s
    return d * d * d if d > 0 else 0


def f2_2_v1(s, u):
    d = u - s
    return d * d if d > 0 else 0


def n6_rect_v1(sa, sb, ua, ub, G):
    # Exact 6 * N_rect
    if sb <= sa or ub <= ua:
        return 0
    total = 0
    s_segs = []
    if sa < 0:
        s_segs.append((sa, sb if sb < 0 else 0, True))
    if sb > 0:
        s_segs.append((sa if sa > 0 else 0, sb, False))
    u_segs = []
    if ua < G:
        u_segs.append((ua, ub if ub < G else G, False))
    if ub > G:
        u_segs.append((ua if ua > G else G, ub, True))
    for s0, s1, s_neg in s_segs:
        ds = s1 - s0
        for u0, u1, u_gt1 in u_segs:
            du = u1 - u0
            if s_neg and u_gt1:
                total += 6 * G * ds * du
            elif s_neg and not u_gt1:
                total += 3 * ds * (u1 * u1 - u0 * u0)
            elif not s_neg and u_gt1:
                total += du * (6 * G * ds - 3 * (s1 * s1 - s0 * s0))
            else:
                total += -f3_6_v1(s1, u1) + f3_6_v1(s0, u1) + f3_6_v1(s1, u0) - f3_6_v1(s0, u0)
    return total


def d2_rect_v1(sa, sb, ua, ub):
    if sb <= sa or ub <= ua:
        return 0
    return -f2_2_v1(sb, ub) + f2_2_v1(sa, ub) + f2_2_v1(sb, ua) - f2_2_v1(sa, ua)


def n6_nf_v1(tau, b1, a3, tp, G):
    n1 = 6 * (-tau) * (tp - G) * G
    n2 = 3 * (-tau) * (G * G - a3 * a3)
    n3 = 3 * (tp - G) * (2 * G * b1 - b1 * b1)
    n4 = 3 * b1 * (G * G - a3 * a3) - 3 * (G - a3) * b1 * b1
    if b1 > a3:
        d = b1 - a3
        n4 += d * d * d
    return n1 + n2 + n3 + n4


def d2_nf_v1(tau, b1, a3, tp):
    d = 2 * (b1 - tau) * (tp - a3)
    if b1 > a3:
        diff = b1 - a3
        d -= diff * diff
    return d


def q_int_ok_v1(n6, d2, r9216, cn, cd):
    # (n6 / 6)^2 <= (cn / cd) * (d2 / 2) * (r9216 / 9216)
    # <=> n6^2 * 512 * cd <= cn * d2 * r9216
    if n6 <= 0:
        return True
    if d2 <= 0 or r9216 <= 0:
        return False
    return n6 * n6 * 512 * cd <= cn * d2 * r9216


def check_p1_leaf_v1(ea, ka, ep, kp, cn, cd):
    e_max = ea if ea > ep else ep
    G = 6 << e_max
    a0 = ka * (6 << (e_max - ea))
    a1 = (ka + 1) * (6 << (e_max - ea))
    p0 = kp * (6 << (e_max - ep))
    p1 = (kp + 1) * (6 << (e_max - ep))
    da3 = a1 - a0
    dtp = p1 - p0

    n0 = n6_slice_s_v1(-G, a1, p0, G)
    d0 = 2 * (p0 - a1)
    r0 = r9216_slice_s_v1(-G, a1, p0, G, a0, G)
    nd = 6 * da3 * a1
    dd = 2 * da3
    rd = r9216_slice_s_v1(-G, a0, p0, G, a0, G) - r0
    if rd < 0:
        rd = 0
    nb = 6 * G * dtp
    db = 2 * dtp
    rb = 6 * dtp * rho1536_pt_v1(-G, p0, G, a0, G)

    for d_bit in (0, 1):
        for b_bit in (0, 1):
            nc = n0 + (nd if d_bit else 0) + (nb if b_bit else 0)
            dc = d0 + (dd if d_bit else 0) + (db if b_bit else 0)
            rc = r0 + (rd if d_bit else 0) + (rb if b_bit else 0)
            if not q_int_ok_v1(nc, dc, rc, cn, cd):
                return False
    return True


def check_p0_leaf_v1(mode, et, kt, eb, kb, ea, ka, ep, kp, cn, cd):
    e_max = et
    if eb > e_max:
        e_max = eb
    if ea > e_max:
        e_max = ea
    if ep > e_max:
        e_max = ep
    G = 6 << e_max
    st = 6 << (e_max - et)
    sb = 6 << (e_max - eb)
    sa = 6 << (e_max - ea)
    sp = 6 << (e_max - ep)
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
        n00 = n6_nf_v1(t1, b0, a1, p0, G)
        d00 = d2_nf_v1(t1, b0, a1, p0)
        r00 = r9216_fubini_v1(t1, b0, a1, p0, b1, a0, G)

        na0 = n6_rect_v1(t0, t1, a1, p0, G)
        da0 = 2 * dtau * (p0 - a1)
        rs_base = r9216_slice_s_v1(t1, a1, p0, b1, a0, G)
        ra0 = dtau * rs_base

        n0b = n6_rect_v1(t1, b0, p0, p1, G)
        d0b = 2 * dtp * (b0 - t1)
        ru_base = r9216_slice_u_v1(p0, t1, b0, b1, a0, G)
        r0b = dtp * ru_base

        nab = 6 * G * dtau * dtp
        dab = 2 * dtau * dtp
        rab = 6 * dtau * dtp * rho1536_pt_v1(t1, p0, b1, a0, G)

        ng0 = db1 * n6_slice_s_v1(b0, a1, p0, G)
        dg0 = d2_rect_v1(b0, b1, a1, p0)
        r_b1_a1 = r9216_fubini_v1(t1, b1, a1, p0, b1, a0, G)
        rg0 = r_b1_a1 - r00
        if rg0 < 0:
            rg0 = 0

        n0d = da3 * n6_slice_u_v1(a1, t1, b0, G)
        d0d = d2_rect_v1(t1, b0, a0, a1)
        r_b0_a0 = r9216_fubini_v1(t1, b0, a0, p0, b1, a0, G)
        r0d = r_b0_a0 - r00
        if r0d < 0:
            r0d = 0

        ngd = 6 * db1 * da3 * lplus_int_v1(b0, a1, G)
        dgd = d2_rect_v1(b0, b1, a0, a1)
        r_b1_a0 = r9216_fubini_v1(t1, b1, a0, p0, b1, a0, G)
        rgd = r_b1_a0 - r_b1_a1 - r_b0_a0 + r00
        if rgd < 0:
            rgd = 0

        ngb = 6 * db1 * dtp * (G - b0)
        dgb = 2 * db1 * dtp
        rgb_diff = r9216_slice_u_v1(p0, t1, b1, b1, a0, G) - ru_base
        rgb = dtp * (rgb_diff if rgb_diff > 0 else 0)

        nad = 6 * dtau * da3 * a1
        dad = 2 * dtau * da3
        rad_diff = r9216_slice_s_v1(t1, a0, p0, b1, a0, G) - rs_base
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
                        if not q_int_ok_v1(nc, dc, rc, cn, cd):
                            return False
        return True

    if mode == "B":
        hi_w = a1 if a1 > b1 else b1
        ds_lo = p0 - hi_w
        if ds_lo <= 0:
            return False
        ns_hi = n6_slice_s_v1(t0, a0, p1, G)
        rs_lo = r9216_slice_s_v1(b1, a1, p0, b1, a0, G)
        return q_int_ok_v1(ns_hi, 2 * ds_lo, rs_lo, cn, cd)

    if mode == "C":
        m1 = G - b0
        m2 = G - a0
        hi_w = m1 if m1 > m2 else m2
        du_lo = (G - t1) - hi_w
        if du_lo <= 0:
            return False
        nu_hi = n6_slice_s_v1(G - p1, G - b1, G - t0, G)
        ru_lo = r9216_slice_s_v1(G - a0, G - b0, G - t1, G - a0, G - b1, G)
        return q_int_ok_v1(nu_hi, 2 * du_lo, ru_lo, cn, cd)

    return False


def verify_certificate_v1(cert_path):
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

    # (P3) exact single check: 1 <= (cn/cd) * rho(-1, 2; 1, 0)
    r_p3_1536 = rho1536_pt_v1(-1, 2, 1, 0, 1)
    p3_frac = Fraction(r_p3_1536, 1536)
    if 1536 * cd > cn * r_p3_1536:
        raise ValueError("P3 check failed")

    # (P1) exact 2D tree traversal on [0, 1] x [1, 2]
    p1_tree = cert.get("p1_tree", "")
    if not isinstance(p1_tree, str) or len(p1_tree) == 0:
        raise ValueError("Empty p1_tree")
    stack1 = [(0, 0, 0, 1)]
    pos1 = 0
    leaves1 = 0
    while stack1:
        if pos1 >= len(p1_tree):
            raise ValueError("Truncated p1_tree")
        ch = p1_tree[pos1]
        pos1 += 1
        ea, ka, ep, kp = stack1.pop()
        if ch == "A":
            if not check_p1_leaf_v1(ea, ka, ep, kp, cn, cd):
                raise ValueError("P1 leaf failed at pos " + str(pos1))
            leaves1 += 1
        elif ch == "0":
            stack1.append((ea + 1, 2 * ka + 1, ep, kp))
            stack1.append((ea + 1, 2 * ka, ep, kp))
        elif ch == "1":
            stack1.append((ea, ka, ep + 1, 2 * kp + 1))
            stack1.append((ea, ka, ep + 1, 2 * kp))
        else:
            raise ValueError("Illegal char in p1_tree")
    if pos1 != len(p1_tree) or leaves1 != cert.get("p1_leaves"):
        raise ValueError("p1_tree mismatch")

    # (P0) exact 4D tree traversal on [-1, 0] x [0, 1] x [0, 1] x [1, 2]
    p0_tree = cert.get("p0_tree", "")
    if not isinstance(p0_tree, str) or len(p0_tree) == 0:
        raise ValueError("Empty p0_tree")
    stack0 = [(0, -1, 0, 0, 0, 0, 0, 1)]
    pos0 = 0
    leaves0 = 0
    sym0 = 0
    while stack0:
        if pos0 >= len(p0_tree):
            raise ValueError("Truncated p0_tree")
        ch = p0_tree[pos0]
        pos0 += 1
        et, kt, eb, kb, ea, ka, ep, kp = stack0.pop()
        if ch == "S":
            # b0 + a0 >= 1 <=> kb * 2^(-eb) + ka * 2^(-ea) >= 1
            em = eb if eb > ea else ea
            if (kb << (em - eb)) + (ka << (em - ea)) < (1 << em):
                raise ValueError("Invalid symmetry prune at pos " + str(pos0))
            sym0 += 1
        elif ch in ("A", "B", "C"):
            if not check_p0_leaf_v1(ch, et, kt, eb, kb, ea, ka, ep, kp, cn, cd):
                raise ValueError("P0 leaf failed at pos " + str(pos0))
            leaves0 += 1
        elif ch == "0":
            stack0.append((et + 1, 2 * kt + 1, eb, kb, ea, ka, ep, kp))
            stack0.append((et + 1, 2 * kt, eb, kb, ea, ka, ep, kp))
        elif ch == "1":
            stack0.append((et, kt, eb + 1, 2 * kb + 1, ea, ka, ep, kp))
            stack0.append((et, kt, eb + 1, 2 * kb, ea, ka, ep, kp))
        elif ch == "2":
            stack0.append((et, kt, eb, kb, ea + 1, 2 * ka + 1, ep, kp))
            stack0.append((et, kt, eb, kb, ea + 1, 2 * ka, ep, kp))
        elif ch == "3":
            stack0.append((et, kt, eb, kb, ea, ka, ep + 1, 2 * kp + 1))
            stack0.append((et, kt, eb, kb, ea, ka, ep + 1, 2 * kp))
        else:
            raise ValueError("Illegal char in p0_tree")
    if pos0 != len(p0_tree) or leaves0 != cert.get("p0_leaves") or sym0 != cert.get("p0_sym_pruned"):
        raise ValueError("p0_tree mismatch")

    return {
        "bound_num": cn,
        "bound_den": cd,
        "p3_rho_num": p3_frac.numerator,
        "p3_rho_den": p3_frac.denominator,
        "p1_leaves": leaves1,
        "p0_leaves": leaves0,
        "p0_sym_pruned": sym0,
    }


def main():
    if len(sys.argv) != 2:
        sys.stderr.write("Usage: python verify_c117a_v1.py <cert.json>\n")
        sys.exit(2)
    res = verify_certificate_v1(sys.argv[1])
    sys.stdout.write(
        "V1 PASS: C_117 <= "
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
        + ")\n"
    )


if __name__ == "__main__":
    main()
