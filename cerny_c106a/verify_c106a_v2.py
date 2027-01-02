"""Verifier V2 (pure integer-pair arithmetic, NO fractions, zero-float, zero-Div, pure stdlib) for C_106 < 219/2000."""
import json
import math
from pathlib import Path
import sys


def _ban_float_json(tok):
    raise ValueError("Float token forbidden in certificate: " + str(tok))


def norm_rat(n, d):
    if d == 0:
        raise ValueError("Zero denominator in integer-pair rational")
    if d < 0:
        n = -n
        d = -d
    g = math.gcd(n, d)
    return (n // g, d // g)


def rat_parse(pair, tag):
    if (not isinstance(pair, list)) or len(pair) != 2:
        raise ValueError("Malformed rational pair for " + tag)
    n, d = pair[0], pair[1]
    if (type(n) is not int) or (type(d) is not int) or d <= 0:
        raise ValueError("Non-integer or non-positive denominator for " + tag)
    return norm_rat(n, d)


def rat_add(a, b):
    return norm_rat(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def rat_sub(a, b):
    return norm_rat(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def rat_mul(a, b):
    return norm_rat(a[0] * b[0], a[1] * b[1])


def rat_quo(a, b):
    if b[0] == 0:
        raise ValueError("Division by zero in integer-pair rational")
    return norm_rat(a[0] * b[1], a[1] * b[0])


def rat_lt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def rat_le(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def rat_gt(a, b):
    return a[0] * b[1] > b[0] * a[1]


def rat_ge(a, b):
    return a[0] * b[1] >= b[0] * a[1]


def rat_eq(a, b):
    return a[0] * b[1] == b[0] * a[1]


def rat_max(a, b):
    return a if rat_ge(a, b) else b


def rat_min(a, b):
    return a if rat_le(a, b) else b


def rat_pow2(a):
    return rat_mul(a, a)


def rat_pow3(a):
    return rat_mul(rat_mul(a, a), a)


def rat_ceil_m(a):
    scale = 1000000
    num = a[0] * scale
    den = a[1]
    ceiled = (num + den - 1) // den
    return norm_rat(ceiled, scale)


R0 = (0, 1)
R1 = (1, 1)
R2 = (2, 1)
R3 = (3, 1)
R4 = (4, 1)
R6 = (6, 1)
R8 = (8, 1)
R12 = (12, 1)
R_HALF = (1, 2)
R_THIRD = (1, 3)
R_QUARTER = (1, 4)
R_TWELFTH = (1, 12)


def fn_A(c):
    c2 = rat_pow2(c)
    poly = rat_add(rat_sub(R8, rat_mul((16, 1), c)), rat_mul((25, 1), c2))
    return rat_quo(rat_mul(c, poly), (72, 1))


def fn_J_bound(d, e, delta, res):
    num = rat_add(rat_sub(fn_A(d), delta), res)
    denom = rat_sub(R1, d) if rat_ge(num, R0) else rat_sub(R1, e)
    return rat_quo(rat_mul(R3, num), denom)


def fn_b(c):
    return rat_quo(rat_sub(R1, rat_pow2(c)), R3)


def fn_h(c):
    return rat_quo(rat_add(R1, rat_mul((11, 1), rat_pow2(c))), R6)


def fn_p(c):
    return rat_quo(rat_sub(R1, rat_pow2(c)), R12)


def fn_Q_bound(d, e, v, u, w):
    if rat_gt(e, (1, 50)):
        raise ValueError("Reserve Q(I) requires e <= 1/50")
    pref = rat_quo(rat_mul((23, 500), rat_add(R1, d)), rat_sub(R1, d))
    tot = R0
    six_e = rat_mul(R6, e)
    if rat_gt(v, six_e):
        t1 = rat_quo(rat_pow3(v), R3)
        t2 = rat_mul(rat_mul(R3, e), rat_pow2(v))
        t3 = rat_mul((36, 1), rat_pow3(e))
        tot = rat_add(tot, rat_add(rat_sub(t1, t2), t3))
    if rat_gt(w, u) and rat_ge(u, six_e):
        t1 = rat_quo(rat_sub(rat_pow3(w), rat_pow3(u)), R3)
        t2 = rat_mul(rat_mul(R3, e), rat_sub(rat_pow2(w), rat_pow2(u)))
        tot = rat_add(tot, rat_sub(t1, t2))
    return rat_mul(pref, tot)


def iter_rank_bound(fs, a_val, use_half):
    y = R1
    for f in fs:
        if rat_le(f, R0):
            raise ValueError("Non-positive F_j in rank recurrence")
        single = rat_max(R0, rat_sub(rat_mul(R2, a_val), y))

        def _loss_at(x):
            s_xyf = rat_sub(rat_add(rat_add(x, y), f), R1)
            p = rat_max(R0, rat_min(rat_min(x, y), rat_min(f, rat_quo(s_xyf, R2))))
            if rat_le(x, single):
                return R1
            return rat_quo(rat_mul(p, rat_sub(s_xyf, p)), rat_sub(x, single))

        loss = _loss_at(y)
        if use_half:
            loss = rat_max(loss, _loss_at(R_HALF))
            if rat_gt(rat_mul(R3, a_val), R1):
                denom_s = rat_sub(R1, rat_mul(R2, single))
                if rat_le(denom_s, R0):
                    loss = R1
                else:
                    s_loss = rat_quo(rat_mul(rat_sub(rat_mul(R3, a_val), R1), rat_pow2(f)), denom_s)
                    loss = rat_max(loss, s_loss)
        y = rat_ceil_m(rat_max(R0, rat_sub(y, loss)))
    return y


def iter_add_bound(f_t0, n_steps, eta, use_half):
    y = R1
    for _ in range(n_steps):
        s2 = rat_sub(rat_add(rat_mul(R2, y), f_t0), R1)
        p = rat_max(R0, rat_min(rat_min(y, f_t0), rat_quo(s2, R2)))
        loss = rat_quo(rat_mul(p, rat_sub(s2, p)), y) if rat_gt(y, R0) else R0
        if use_half:
            sh = rat_sub(rat_add(rat_add(R_HALF, y), f_t0), R1)
            p2 = rat_max(R0, rat_min(rat_min(R_HALF, y), rat_min(f_t0, rat_quo(sh, R2))))
            loss = rat_max(loss, rat_mul(rat_mul(p2, rat_sub(sh, p2)), R2))
        y = rat_ceil_m(rat_max(R0, rat_add(rat_sub(y, loss), eta)))
    return y


def audit_prelim(cert):
    if cert.get("schema") != "c106a_exact_rational_certificate_v1":
        raise ValueError("Schema mismatch")
    beta = rat_parse(cert["beta"], "beta")
    delta = rat_parse(cert["delta"], "delta")
    if not rat_eq(beta, (219, 2000)):
        raise ValueError("beta != 219/2000")
    if not rat_eq(delta, rat_sub((1, 9), beta)):
        raise ValueError("delta != 1/9 - beta")
    if not rat_lt((2, 27), beta):
        raise ValueError("No-intermediate-regular-time bound failed")
    c0 = rat_parse(cert["c_alpha_half_cutoff"], "c_alpha_half_cutoff")
    if not (rat_lt(R0, c0) and rat_lt(c0, R_QUARTER)):
        raise ValueError("c0 out of range")
    if not rat_lt(rat_add((3, 32), rat_quo(rat_mul(R3, rat_pow2(c0)), R2)), beta):
        raise ValueError("alpha <= m/2 check 1 failed")
    if not rat_lt((1, 10), beta):
        raise ValueError("alpha <= m/2 check 2 failed")
    if not rat_lt(rat_sub((1, 9), rat_quo(rat_mul(R2, c0), (63, 1))), beta):
        raise ValueError("alpha <= m/2 check 3 failed")
    alpha_min = rat_parse(cert["alpha_min_global"], "alpha_min_global")
    if not (rat_lt(R0, alpha_min) and rat_lt(alpha_min, R_HALF)):
        raise ValueError("alpha_min out of range")
    if not rat_lt(rat_quo(rat_mul(alpha_min, rat_sub(R1, alpha_min)), R2), beta):
        raise ValueError("alpha_min bound failed")
    c_max = rat_parse(cert["c_max"], "c_max")
    if not (rat_lt(R0, c_max) and rat_le(c_max, R_HALF)):
        raise ValueError("c_max out of range")
    c_max_num = rat_sub(rat_sub(R1, rat_pow2(c_max)), rat_mul(c_max, rat_pow2(rat_sub(R1, rat_mul(R2, c_max)))))
    if not rat_lt(rat_quo(c_max_num, R8), beta):
        raise ValueError("c_max bound failed")
    c_split = rat_parse(cert["c_split"], "c_split")
    c_large = rat_parse(cert["c_large"], "c_large")
    if not (rat_lt(R0, c_split) and rat_le(c_split, (1, 50))):
        raise ValueError("c_split out of range")
    if not (rat_lt(c_split, c_large) and rat_lt(c_large, c_max)):
        raise ValueError("c_split/c_large/c_max ordering invalid")
    return beta, delta, alpha_min, c_split, c_large, c_max


def audit_r0_block(rows, delta, alpha_min, c_split):
    if not rows:
        raise ValueError("Empty low_r0")
    cur_left = R0
    for idx, row in enumerate(rows):
        d = rat_parse(row["d"], "r0.d")
        e = rat_parse(row["e"], "r0.e")
        if (not rat_eq(d, cur_left)) or (not rat_lt(d, e)) or rat_gt(e, (1, 50)):
            raise ValueError("r0 continuity/bounds failed at " + str(idx))
        cur_left = e
        v_full = rat_min(alpha_min, rat_quo(rat_sub(R1, e), R3))
        q_full = fn_Q_bound(d, e, v_full, R0, R0)
        mode = row.get("mode")
        if mode == "direct_reserve":
            v_c = rat_parse(row["v"], "r0.v")
            if not (rat_lt(R0, v_c) and rat_le(v_c, v_full)):
                raise ValueError("r0 direct_reserve v invalid at " + str(idx))
            if not rat_gt(rat_add(fn_A(d), fn_Q_bound(d, e, v_c, R0, R0)), delta):
                raise ValueError("r0 direct_reserve failed at " + str(idx))
        elif mode == "greedy_area_r0":
            a_lo = rat_parse(row["a_lo"], "r0.a_lo")
            a_req = rat_sub(R_THIRD, rat_quo(rat_mul(R6, rat_sub(rat_sub(delta, q_full), fn_A(d))), rat_sub(R1, e)))
            if not (rat_lt(R0, a_lo) and rat_le(a_lo, a_req)):
                raise ValueError("r0 a_lo invalid at " + str(idx))
            alpha_lo = rat_mul(rat_sub(R1, e), a_lo)
            x_e = rat_parse(row["x_early"], "r0.x_early")
            l_e = rat_parse(row["L_early"], "r0.L_early")
            if not (rat_lt(R0, x_e) and rat_le(x_e, R_TWELFTH) and rat_gt(l_e, R0)):
                raise ValueError("r0 early params invalid at " + str(idx))
            q_e = fn_Q_bound(d, e, rat_quo(rat_sub(R1, e), R4), rat_mul(rat_sub(R1, d), rat_add(R_QUARTER, x_e)), alpha_lo)
            j_e = fn_J_bound(d, e, delta, q_e)
            d2 = rat_pow2(d)
            e2 = rat_pow2(e)
            lhs_e = rat_mul(rat_mul(R3, x_e), rat_add(rat_sub(rat_mul(R2, l_e), fn_p(e)), rat_quo(rat_mul(rat_sub(R1, d2), x_e), R2)))
            if not rat_lt(lhs_e, j_e):
                raise ValueError("r0 early cap failed at " + str(idx))
            i_w = row["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("r0 i_w invalid at " + str(idx))
            fs_w = [rat_sub(rat_mul(R2, l_e), rat_mul((j + 2, 1), e2)) for j in range(1, i_w + 1)]
            if not rat_lt(iter_rank_bound(fs_w, a_lo, False), rat_mul(R2, a_lo)):
                raise ValueError("r0 B_{i_w} >= 2*a_lo at " + str(idx))
            w_val = rat_quo(rat_mul((i_w, 1), e2), R2)
            x_c = rat_parse(row["x_cap"], "r0.x_cap")
            l_c = rat_parse(row["L_cur"], "r0.L_cur")
            if not (rat_lt(R0, x_c) and rat_le(x_c, R_TWELFTH) and rat_gt(l_c, R0)):
                raise ValueError("r0 cap params invalid at " + str(idx))
            q_c = fn_Q_bound(d, e, rat_quo(rat_sub(R1, e), R4), rat_mul(rat_sub(R1, d), rat_add(R_QUARTER, x_c)), alpha_lo)
            j_c = fn_J_bound(d, e, delta, q_c)
            lhs_c = rat_mul(rat_mul(R3, x_c), rat_add(rat_sub(rat_add(l_c, w_val), fn_p(e)), rat_quo(rat_mul(rat_sub(R1, d2), x_c), R2)))
            if not rat_lt(lhs_c, j_c):
                raise ValueError("r0 pushed cap failed at " + str(idx))
            i_a = row["i_area"]
            if type(i_a) is not int or i_a < 1:
                raise ValueError("r0 i_area invalid at " + str(idx))
            fs_a = [rat_sub(rat_mul(R2, l_c), rat_mul((j + 2, 1), e2)) for j in range(1, i_a + 1)]
            b_comp = iter_rank_bound(fs_a, a_lo, False)
            b_cert = rat_parse(row["B"], "r0.B")
            if not (rat_le(b_comp, b_cert) and rat_lt(b_cert, R_HALF)):
                raise ValueError("r0 B invalid at " + str(idx))
            t0 = rat_parse(row["t0"], "r0.t0")
            n_st = row["N"]
            if type(n_st) is not int or n_st < 1 or rat_le(t0, e2):
                raise ValueError("r0 t0/N invalid at " + str(idx))
            ell = rat_quo(rat_mul((i_a, 1), e2), R2)
            f_t0 = rat_min(R1, rat_quo(rat_mul(R2, rat_sub(t0, e2)), rat_sub(R1, e2)))
            r0_g = rat_sub(rat_quo(rat_sub(R1, b_cert), R2), t0)
            t_ceil = rat_add(t0, rat_mul((n_st, 1), ell))
            if not (rat_gt(r0_g, R0) and rat_lt((1, 6), t_ceil) and rat_lt(t_ceil, rat_quo(rat_sub(R1, b_cert), R2))):
                raise ValueError("r0 greedy T invalid at " + str(idx))
            eta = rat_parse(row["eta"], "r0.eta")
            if rat_le(eta, R0) or not rat_lt(iter_add_bound(f_t0, n_st, eta, False), a_lo):
                raise ValueError("r0 additive bound failed at " + str(idx))
            s_top = rat_quo(rat_sub(R_HALF, t0), rat_sub(R1, e))
            if rat_gt(s_top, (3, 10)):
                raise ValueError("r0 S_top > 3/10 at " + str(idx))
            pts = [rat_parse(pt, "r0.K_pts") for pt in row["K_pts"]]
            if len(pts) < 2 or (not rat_eq(pts[0], R0)) or (not rat_eq(pts[-1], s_top)):
                raise ValueError("r0 K_pts endpoints invalid at " + str(idx))
            d_mix = rat_max(R0, rat_sub(rat_sub(R1, b_cert), f_t0))
            k_tot = R0
            for p0, p1 in zip(pts, pts[1:]):
                if not rat_lt(p0, p1):
                    raise ValueError("r0 K_pts not increasing at " + str(idx))
                if rat_le(p0, d_mix):
                    m_lb = eta
                else:
                    m_lb = rat_max(eta, rat_quo(rat_pow2(rat_sub(p0, d_mix)), rat_mul(R4, p0)))
                k_tot = rat_add(k_tot, rat_quo(rat_sub(p1, p0), m_lb))
            k_cert = rat_parse(row["K"], "r0.K")
            if rat_gt(k_tot, k_cert):
                raise ValueError("r0 K bound failed at " + str(idx))
            eb2 = rat_quo(rat_mul(e, b_cert), R2)
            if rat_lt(rat_add(r0_g, eb2), rat_mul((2 * (n_st - 1), 1), ell)):
                raise ValueError("r0 ell monotonicity failed at " + str(idx))
            t_pos = rat_quo(rat_mul(rat_sub(R1, e), rat_pow2(rat_sub(r0_g, rat_mul((n_st, 1), ell)))), R2)
            t_neg = rat_quo(rat_mul(rat_mul(k_cert, ell), rat_sub(rat_add(r0_g, eb2), rat_mul((n_st - 1, 1), ell))), R2)
            area_lb = rat_sub(t_pos, t_neg)
            v_lo = rat_quo(rat_mul(rat_sub(R1, e), b_cert), R2)
            u_res = rat_max(rat_sub(R_HALF, t_ceil), v_lo)
            q_area = fn_Q_bound(d, e, v_lo, u_res, alpha_lo)
            if not rat_gt(rat_add(rat_add(fn_A(d), area_lb), q_area), delta):
                raise ValueError("r0 greedy area failed at " + str(idx))
        else:
            raise ValueError("r0 unknown mode")
    if not rat_eq(cur_left, c_split):
        raise ValueError("r0 does not cover [0, c_split]")


def audit_rpos_block(rows, delta, c_split):
    if not rows:
        raise ValueError("Empty low_rpos")
    cur_left = R0
    for idx, row in enumerate(rows):
        d = rat_parse(row["d"], "rpos.d")
        e = rat_parse(row["e"], "rpos.e")
        if (not rat_eq(d, cur_left)) or (not rat_lt(d, e)) or rat_gt(e, (1, 50)):
            raise ValueError("rpos continuity/bounds failed at " + str(idx))
        cur_left = e
        d2, e2 = rat_pow2(d), rat_pow2(e)
        x_e = rat_parse(row["x_early"], "rpos.x_early")
        l_cur = rat_parse(row["L_early"], "rpos.L_early")
        if not (rat_lt(R0, x_e) and rat_le(x_e, R_TWELFTH) and rat_lt(R0, l_cur) and rat_le(l_cur, rat_mul(rat_sub(R1, e2), x_e))):
            raise ValueError("rpos early params invalid at " + str(idx))
        q_e = fn_Q_bound(d, e, rat_quo(rat_sub(R1, e), R4), rat_mul(rat_sub(R1, d), rat_add(R_QUARTER, x_e)), rat_quo(rat_sub(R1, e), R3))
        j_e = fn_J_bound(d, e, delta, q_e)
        lhs_e = rat_mul(rat_mul(R3, x_e), rat_add(rat_sub(rat_mul(R2, l_cur), fn_p(e)), rat_quo(rat_mul(rat_sub(R1, d2), x_e), R2)))
        if not rat_lt(lhs_e, j_e):
            raise ValueError("rpos early cap failed at " + str(idx))
        q_c = fn_Q_bound(d, e, rat_quo(rat_sub(R1, e), R4), R0, R0)
        j_c = fn_J_bound(d, e, delta, q_c)
        for p_idx, pr in enumerate(row["passes"]):
            i_w = pr["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("rpos pass i_w invalid at " + str(idx))
            fs_w = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_w + 1)]
            b_comp = iter_rank_bound(fs_w, R_THIRD, True)
            b_w = rat_parse(pr["B_w"], "rpos.pass.B_w")
            if not (rat_le(b_comp, b_w) and rat_lt(b_w, (2, 3))):
                raise ValueError("rpos pass B_w failed at " + str(idx) + ":" + str(p_idx))
            w_val = rat_sub(rat_quo(rat_mul((i_w, 1), e2), R2), rat_quo(rat_mul(rat_sub(R1, e2), rat_max(R0, rat_sub(R_HALF, b_w))), R2))
            x_cap = rat_parse(pr["x_cap"], "rpos.pass.x_cap")
            l_out = rat_parse(pr["L_out"], "rpos.pass.L_out")
            if not (rat_lt(R0, x_cap) and rat_le(x_cap, R_TWELFTH) and rat_lt(l_cur, l_out) and rat_le(l_out, rat_mul(rat_sub(R1, e2), x_cap))):
                raise ValueError("rpos pass x_cap/L_out invalid at " + str(idx))
            lhs_p = rat_mul(rat_mul(R3, x_cap), rat_add(rat_sub(rat_add(l_out, w_val), fn_p(e)), rat_quo(rat_mul(rat_sub(R1, d2), x_cap), R2)))
            if not rat_lt(lhs_p, j_c):
                raise ValueError("rpos pass cap failed at " + str(idx))
            l_cur = l_out
        if not rat_eq(l_cur, rat_parse(row["L_cur"], "rpos.L_cur")):
            raise ValueError("rpos L_cur mismatch at " + str(idx))
        i_a = row["i_area"]
        if type(i_a) is not int or i_a < 1:
            raise ValueError("rpos i_area invalid at " + str(idx))
        fs_a = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_a + 1)]
        b_comp = iter_rank_bound(fs_a, R_THIRD, True)
        b_cert = rat_parse(row["B"], "rpos.B")
        if not (rat_le(b_comp, b_cert) and rat_le(b_cert, R_HALF)):
            raise ValueError("rpos B failed at " + str(idx))
        z_lo = rat_sub(l_cur, rat_quo(rat_mul((i_a + 3, 1), e2), R2))
        if rat_le(z_lo, R0):
            raise ValueError("rpos z_lo <= 0 at " + str(idx))
        e_num = rat_mul(rat_mul(rat_mul(rat_sub(R1, d), rat_sub(rat_mul(R2, b_cert), R_THIRD)), rat_sub(b_cert, R_THIRD)), rat_mul(l_cur, e2))
        e_calc = rat_quo(e_num, rat_mul(R8, rat_pow3(z_lo)))
        e_ub = rat_parse(row["E_ub"], "rpos.E_ub")
        if rat_lt(e_ub, e_calc):
            raise ValueError("rpos E_ub too small at " + str(idx))
        t0 = rat_parse(row["t0"], "rpos.t0")
        n_st = row["N"]
        if type(n_st) is not int or n_st < 1 or rat_le(t0, e2):
            raise ValueError("rpos t0/N invalid at " + str(idx))
        ell = rat_quo(rat_mul((i_a, 1), e2), R2)
        f_t0 = rat_min(R1, rat_quo(rat_mul(R2, rat_sub(t0, e2)), rat_sub(R1, e2)))
        r0_g = rat_sub(rat_quo(rat_sub(R1, b_cert), R2), t0)
        t_ceil = rat_add(t0, rat_mul((n_st, 1), ell))
        if not (rat_gt(r0_g, R0) and rat_lt((1, 6), t_ceil) and rat_lt(t_ceil, rat_quo(rat_sub(R1, b_cert), R2))):
            raise ValueError("rpos greedy T invalid at " + str(idx))
        eta = rat_parse(row["eta"], "rpos.eta")
        if rat_le(eta, R0) or not rat_lt(iter_add_bound(f_t0, n_st, eta, True), R_THIRD):
            raise ValueError("rpos additive bound failed at " + str(idx))
        k_cert = rat_parse(row["K"], "rpos.K")
        if rat_lt(k_cert, rat_quo(rat_sub(R_HALF, t0), rat_mul(eta, rat_sub(R1, e)))):
            raise ValueError("rpos clique K bound failed at " + str(idx))
        eb2 = rat_quo(rat_mul(e, b_cert), R2)
        if rat_lt(rat_add(r0_g, eb2), rat_mul((2 * (n_st - 1), 1), ell)):
            raise ValueError("rpos ell monotonicity failed at " + str(idx))
        t_pos = rat_quo(rat_mul(rat_sub(R1, e), rat_pow2(rat_sub(r0_g, rat_mul((n_st, 1), ell)))), R2)
        t_neg = rat_quo(rat_mul(rat_mul(k_cert, ell), rat_sub(rat_add(r0_g, eb2), rat_mul((n_st - 1, 1), ell))), R2)
        area_lb = rat_sub(t_pos, t_neg)
        v_lo = rat_quo(rat_mul(rat_sub(R1, e), b_cert), R2)
        u_res = rat_max(rat_sub(R_HALF, t_ceil), v_lo)
        q_area = fn_Q_bound(d, e, v_lo, u_res, rat_quo(rat_sub(R1, e), R3))
        if not rat_gt(rat_add(rat_add(rat_sub(fn_A(d), e_ub), area_lb), q_area), delta):
            raise ValueError("rpos greedy area failed at " + str(idx))
    if not rat_eq(cur_left, c_split):
        raise ValueError("rpos does not cover (0, c_split]")


def audit_mid_block(rows, delta, c_split, c_large):
    if not rows:
        raise ValueError("Empty mid_high")
    cur_left = c_split
    for idx, row in enumerate(rows):
        d = rat_parse(row["d"], "mid.d")
        e = rat_parse(row["e"], "mid.e")
        if (not rat_eq(d, cur_left)) or (not rat_lt(d, e)):
            raise ValueError("mid continuity/bounds failed at " + str(idx))
        cur_left = e
        d2, e2 = rat_pow2(d), rat_pow2(e)
        res = fn_Q_bound(d, e, rat_quo(rat_sub(R1, e), R4), R0, R0) if rat_le(e, (1, 50)) else R0
        j_d = fn_J_bound(d, e, delta, res)
        if not rat_gt(j_d, R0):
            raise ValueError("mid J_d <= 0 at " + str(idx))
        h_d, b_d = fn_h(d), fn_b(d)
        h_e, b_e, p_e = fn_h(e), fn_b(e), fn_p(e)
        r0 = rat_parse(row["r0"], "mid.r0")
        if rat_lt(r0, R0) or (not rat_lt(rat_mul(rat_mul(R2, b_e), r0), h_e)) or (not rat_gt(j_d, rat_mul(r0, rat_sub(h_e, rat_mul(b_e, r0))))):
            raise ValueError("mid r0 invalid at " + str(idx))
        a0 = rat_quo(rat_add(R1, r0), R3)
        l_cur = rat_parse(row["L_early"], "mid.L_early")
        x_e = rat_quo(l_cur, rat_sub(R1, e2))
        if not (rat_lt(R0, x_e) and rat_le(x_e, R_TWELFTH)):
            raise ValueError("mid L_early out of range at " + str(idx))
        lhs_e = rat_mul(rat_mul(R3, x_e), rat_add(rat_sub(rat_mul(R2, l_cur), p_e), rat_quo(rat_mul(rat_sub(R1, d2), x_e), R2)))
        if not rat_lt(lhs_e, j_d):
            raise ValueError("mid L_early cap failed at " + str(idx))
        for p_idx, pr in enumerate(row["passes"]):
            i_w = pr["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("mid pass i_w invalid at " + str(idx))
            fs_w = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_w + 1)]
            b_comp = iter_rank_bound(fs_w, a0, True)
            b_w = rat_parse(pr["B_w"], "mid.pass.B_w")
            if not (rat_le(b_comp, b_w) and rat_lt(b_w, rat_mul(R2, a0))):
                raise ValueError("mid pass B_w failed at " + str(idx) + ":" + str(p_idx))
            w_val = rat_sub(rat_quo(rat_mul((i_w, 1), e2), R2), rat_quo(rat_mul(rat_sub(R1, e2), rat_max(R0, rat_sub(R_HALF, b_w))), R2))
            l_out = rat_parse(pr["L_out"], "mid.pass.L_out")
            if not rat_gt(l_out, l_cur):
                raise ValueError("mid pass L_out non-increasing at " + str(idx))
            if rat_le(l_out, rat_quo(rat_sub(R1, e2), R12)):
                x_p = rat_quo(l_out, rat_sub(R1, e2))
                lhs_p = rat_mul(rat_mul(R3, x_p), rat_add(rat_sub(rat_add(l_out, w_val), p_e), rat_quo(rat_mul(rat_sub(R1, d2), x_p), R2)))
                if not rat_lt(lhs_p, j_d):
                    raise ValueError("mid pass cap1 failed at " + str(idx))
            else:
                if not rat_gt(l_out, rat_quo(b_d, R4)):
                    raise ValueError("mid pass P <= b(d)/4 at " + str(idx))
                r_cap = rat_parse(pr["r_cap"], "mid.pass.r_cap")
                req1 = rat_quo(rat_sub(h_e, l_out), b_e)
                req2 = rat_quo(rat_sub(h_e, rat_quo(b_e, R4)), rat_mul(R2, b_e))
                if rat_lt(r_cap, req1) or rat_lt(r_cap, req2):
                    raise ValueError("mid pass r_cap invalid at " + str(idx))
                t1 = rat_mul(r_cap, rat_sub(l_out, rat_quo(b_e, R4)))
                t2 = rat_quo(rat_add(rat_sub(rat_add(l_out, w_val), p_e), rat_quo(rat_sub(R1, d2), (24, 1))), R4)
                if not rat_lt(rat_add(t1, t2), j_d):
                    raise ValueError("mid pass cap2 failed at " + str(idx))
            l_cur = l_out
        mode = row.get("mode")
        if mode == "rank_cap":
            cap = row["cap"]
            i_w = cap["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("mid rank_cap i_w invalid at " + str(idx))
            fs_c = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_w + 1)]
            b_comp = iter_rank_bound(fs_c, a0, True)
            b_w = rat_parse(cap["B_w"], "mid.cap.B_w")
            if not (rat_le(b_comp, b_w) and rat_lt(b_w, rat_mul(R2, a0))):
                raise ValueError("mid rank_cap B_w failed at " + str(idx))
            w_val = rat_sub(rat_quo(rat_mul((i_w, 1), e2), R2), rat_quo(rat_mul(rat_sub(R1, e2), rat_max(R0, rat_sub(R_HALF, b_w))), R2))
            x_c = rat_parse(cap["x"], "mid.cap.x")
            if not (rat_lt(R0, x_c) and rat_le(x_c, R_TWELFTH)) or rat_lt(rat_sub(h_d, rat_mul(rat_mul(R6, b_d), x_c)), R0):
                raise ValueError("mid rank_cap x invalid at " + str(idx))
            t1 = rat_quo(rat_pow2(rat_sub(h_e, rat_mul(rat_mul(R6, b_e), x_c))), rat_mul(R4, b_e))
            t2 = rat_mul(rat_mul(R3, x_c), rat_add(rat_sub(rat_add(h_e, w_val), p_e), rat_quo(rat_mul(rat_sub(R1, d2), x_c), R2)))
            if not rat_lt(rat_add(t1, t2), j_d):
                raise ValueError("mid rank_cap failed at " + str(idx))
        elif mode == "tail2":
            i_t = row["i_tail"]
            if type(i_t) is not int or i_t < 1:
                raise ValueError("mid tail2 i_tail invalid at " + str(idx))
            fs_t = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_t + 1)]
            b_comp = iter_rank_bound(fs_t, a0, True)
            b_t = rat_parse(row["B_tail"], "mid.B_tail")
            if not (rat_le(b_comp, b_t) and rat_le(b_t, R_HALF)):
                raise ValueError("mid tail2 B_tail failed at " + str(idx))
            t_val = (i_t + 3, 2)
            if rat_lt(l_cur, rat_mul(rat_add(t_val, (15, 4)), e2)):
                raise ValueError("mid tail2 z >= 15k/2 failed at " + str(idx))
            z1 = rat_quo(j_d, e)
            z2 = rat_sub(R1, rat_quo(rat_mul(t_val, e2), l_cur))
            z3 = rat_sub(rat_mul(R8, l_cur), rat_mul(rat_sub(rat_mul(R8, t_val), R6), e2))
            z_val = rat_mul(rat_mul(rat_pow2(z1), rat_pow2(z2)), z3)
            u_val = rat_sub(rat_mul(R3, b_t), R1)
            v_val = rat_sub(rat_quo(rat_mul(R3, b_t), R2), R_QUARTER)
            if not rat_lt(r0, u_val):
                raise ValueError("mid tail2 r0 >= U at " + str(idx))
            r_lo = rat_parse(row["r_lo_pk"], "mid.r_lo_pk")
            r_hi = rat_parse(row["r_hi_pk"], "mid.r_hi_pk")
            uv_sum = rat_add(u_val, v_val)
            uv_prd = rat_mul(u_val, v_val)

            def _dp(r):
                return rat_add(rat_sub(rat_mul(R3, rat_pow2(r)), rat_mul(rat_mul(R2, uv_sum), r)), uv_prd)

            if rat_eq(r_lo, r_hi):
                if (not rat_eq(r_lo, r0)) or rat_gt(_dp(r0), R0):
                    raise ValueError("mid tail2 boundary peak invalid at " + str(idx))
                lhs_ub = rat_quo(rat_mul(rat_mul(R4, r0), rat_mul(rat_sub(u_val, r0), rat_sub(v_val, r0))), R3)
            else:
                if not (rat_le(R0, r_lo) and rat_lt(r_lo, r_hi) and rat_le(r_hi, u_val)):
                    raise ValueError("mid tail2 peak bracket invalid at " + str(idx))
                if rat_lt(_dp(r_lo), R0) or rat_gt(_dp(r_hi), R0):
                    raise ValueError("mid tail2 peak derivative signs invalid at " + str(idx))
                lhs_ub = rat_quo(rat_mul(rat_mul(R4, r_hi), rat_mul(rat_sub(u_val, r_lo), rat_sub(v_val, r_lo))), R3)
            if rat_ge(r0, rat_quo(v_val, R3)):
                rq2 = rat_mul(r0, rat_pow2(rat_sub(v_val, r0)))
            else:
                rq2 = rat_quo(rat_mul(R4, rat_pow3(v_val)), (27, 1))
            c2 = rat_quo((1, 8), rq2)
            if not rat_gt(rat_add(z_val, rat_mul(c2, rat_pow2(z_val))), lhs_ub):
                raise ValueError("mid tail2 failed at " + str(idx))
        elif mode == "uv":
            i_t = row["i_tail"]
            if type(i_t) is not int or i_t < 1:
                raise ValueError("mid uv i_tail invalid at " + str(idx))
            fs_t = [rat_sub(rat_mul(R2, l_cur), rat_mul((j + 2, 1), e2)) for j in range(1, i_t + 1)]
            b_comp = iter_rank_bound(fs_t, a0, True)
            b_t = rat_parse(row["B_tail"], "mid.B_tail")
            if not (rat_le(b_comp, b_t) and rat_le(b_t, R_HALF)):
                raise ValueError("mid uv B_tail failed at " + str(idx))
            t_val = (i_t + 3, 2)
            if not rat_gt(l_cur, rat_mul(t_val, e2)):
                raise ValueError("mid uv L_cur <= t*e^2 at " + str(idx))
            u_val = rat_sub(rat_mul(R3, b_t), R1)
            v_val = rat_sub(rat_quo(rat_mul(R3, b_t), R2), R_QUARTER)
            fac = rat_sub(R1, rat_quo(rat_mul(t_val, e2), l_cur))
            rhs_uv = rat_quo(rat_mul(rat_mul(rat_mul(R8, rat_pow2(l_cur)), rat_pow3(fac)), j_d), e2)
            lhs_uv = rat_quo(rat_mul(rat_mul(R4, u_val), v_val), R3)
            if not rat_gt(rhs_uv, lhs_uv):
                raise ValueError("mid uv failed at " + str(idx))
        else:
            raise ValueError("mid unknown mode")
    if not rat_eq(cur_left, c_large):
        raise ValueError("mid_high does not cover [c_split, c_large]")


def audit_large_block(delta, c_large, c_max):
    for c_ep in (c_large, c_max):
        lhs = rat_quo(rat_pow2(fn_h(c_ep)), rat_mul(R4, fn_b(c_ep)))
        rhs = rat_sub(rat_mul((3, 10), c_ep), rat_quo(rat_mul(R3, delta), rat_sub(R1, c_ep)))
        if not rat_lt(lhs, rhs):
            raise ValueError("large_c endpoint check failed")


def run_v2_audit(cert_path):
    raw = Path(cert_path).read_text(encoding="utf-8")
    cert = json.loads(raw, parse_float=_ban_float_json)
    beta, delta, alpha_min, c_split, c_large, c_max = audit_prelim(cert)
    audit_r0_block(cert["low_r0"], delta, alpha_min, c_split)
    audit_rpos_block(cert["low_rpos"], delta, c_split)
    audit_mid_block(cert["mid_high"], delta, c_split, c_large)
    audit_large_block(delta, c_large, c_max)
    return {
        "beta": str(beta[0]) + "/" + str(beta[1]),
        "delta": str(delta[0]) + "/" + str(delta[1]),
        "n_low_r0": len(cert["low_r0"]),
        "n_low_rpos": len(cert["low_rpos"]),
        "n_mid_high": len(cert["mid_high"]),
    }


def main():
    default_cert = Path(__file__).resolve().parent.joinpath("certificates", "cert_c106a_record.json")
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else default_cert
    summary = run_v2_audit(target)
    print("V2 PASS: C_106 < " + summary["beta"] + " (delta=" + summary["delta"]
          + ", low_r0=" + str(summary["n_low_r0"])
          + ", low_rpos=" + str(summary["n_low_rpos"])
          + ", mid_high=" + str(summary["n_mid_high"]) + ")")


if __name__ == "__main__":
    main()
