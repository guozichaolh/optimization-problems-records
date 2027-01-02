"""Verifier V1 (fractions.Fraction, zero-float, zero-Div, pure stdlib) for C_106 < 219/2000."""
from fractions import Fraction
import json
from pathlib import Path
import sys


def _reject_float(token):
    raise ValueError("Floating-point literal forbidden in certificate: " + str(token))


def q_from_pair(pair, label):
    if (not isinstance(pair, list)) or len(pair) != 2:
        raise ValueError("Expected [num, den] pair for " + label)
    num, den = pair[0], pair[1]
    if (type(num) is not int) or (type(den) is not int) or den <= 0:
        raise ValueError("Invalid integer rational for " + label)
    return Fraction(num, den)


def q_div(a, b):
    if b == 0:
        raise ValueError("Division by zero in exact rational arithmetic")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def q_ceil_e6(x):
    scale = 1000000
    num = x.numerator * scale
    den = x.denominator
    ceiled = (num + den - 1) // den
    return Fraction(ceiled, scale)


def eval_A(c):
    return q_div(c * (8 - 16 * c + 25 * c * c), Fraction(72))


def eval_J_lo(d, e, delta, res):
    num = eval_A(d) - delta + res
    denom = (1 - d) if num >= 0 else (1 - e)
    return q_div(3 * num, denom)


def eval_b(c):
    return q_div(1 - c * c, Fraction(3))


def eval_h(c):
    return q_div(1 + 11 * c * c, Fraction(6))


def eval_p(c):
    return q_div(1 - c * c, Fraction(12))


def eval_reserve_lo(d, e, v, u, w):
    if e > Fraction(1, 50):
        raise ValueError("Cubic reserve Q(I) requires e <= 1/50")
    pref = q_div(Fraction(23, 500) * (1 + d), 1 - d)
    tot = Fraction(0)
    if v > 6 * e:
        tot = tot + q_div(v * v * v, Fraction(3)) - 3 * e * v * v + 36 * e * e * e
    if w > u and u >= 6 * e:
        tot = tot + q_div(w * w * w - u * u * u, Fraction(3)) - 3 * e * (w * w - u * u)
    return pref * tot


def step_recurrence(fs, a_val, use_half):
    y = Fraction(1)
    half_q = Fraction(1, 2)
    for f in fs:
        if f <= 0:
            raise ValueError("Non-positive degree argument F_j in recurrence")
        single = max(Fraction(0), 2 * a_val - y)
        def _mix(x):
            p = max(Fraction(0), min(x, y, f, q_div(x + y + f - 1, Fraction(2))))
            if x <= single:
                return Fraction(1)
            return q_div(p * (x + y + f - 1 - p), x - single)
        loss = _mix(y)
        if use_half:
            loss = max(loss, _mix(half_q))
            if 3 * a_val > 1:
                denom_s = 1 - 2 * single
                if denom_s <= 0:
                    loss = Fraction(1)
                else:
                    loss = max(loss, q_div((3 * a_val - 1) * f * f, denom_s))
        y_next = max(Fraction(0), y - loss)
        y = q_ceil_e6(y_next)
    return y


def step_additive(f_t0, n_steps, eta, use_half):
    y = Fraction(1)
    half_q = Fraction(1, 2)
    for _ in range(n_steps):
        p = max(Fraction(0), min(y, f_t0, q_div(2 * y + f_t0 - 1, Fraction(2))))
        loss = q_div(p * (2 * y + f_t0 - 1 - p), y) if y > 0 else Fraction(0)
        if use_half:
            p2 = max(Fraction(0), min(half_q, y, f_t0, q_div(half_q + y + f_t0 - 1, Fraction(2))))
            loss = max(loss, p2 * (half_q + y + f_t0 - 1 - p2) * 2)
        y_next = max(Fraction(0), y - loss + eta)
        y = q_ceil_e6(y_next)
    return y


def check_preliminaries(cert):
    if cert.get("schema") != "c106a_exact_rational_certificate_v1":
        raise ValueError("Unexpected certificate schema")
    beta = q_from_pair(cert["beta"], "beta")
    delta = q_from_pair(cert["delta"], "delta")
    if beta != Fraction(219, 2000):
        raise ValueError("Target beta must equal 219/2000")
    if delta != Fraction(1, 9) - beta:
        raise ValueError("delta must equal 1/9 - beta")
    if not (Fraction(2, 27) < beta):
        raise ValueError("No-intermediate-regular-time reduction failed")
    c0 = q_from_pair(cert["c_alpha_half_cutoff"], "c_alpha_half_cutoff")
    if not (Fraction(0) < c0 < Fraction(1, 4)):
        raise ValueError("Invalid c_alpha_half_cutoff")
    if not (Fraction(3, 32) + q_div(3 * c0 * c0, Fraction(2)) < beta):
        raise ValueError("alpha > m/2 branch 1 failed")
    if not (Fraction(1, 10) < beta):
        raise ValueError("alpha > m/2 branch 2 failed")
    if not (Fraction(1, 9) - q_div(2 * c0, Fraction(63)) < beta):
        raise ValueError("alpha > m/2 branch 3 failed")
    alpha_min = q_from_pair(cert["alpha_min_global"], "alpha_min_global")
    if not (Fraction(0) < alpha_min < Fraction(1, 2)):
        raise ValueError("Invalid alpha_min_global")
    if not (q_div(alpha_min * (1 - alpha_min), Fraction(2)) < beta):
        raise ValueError("Global alpha lower bound failed")
    c_max = q_from_pair(cert["c_max"], "c_max")
    if not (Fraction(0) < c_max <= Fraction(1, 2)):
        raise ValueError("Invalid c_max")
    if not (q_div(1 - c_max * c_max - c_max * (1 - 2 * c_max) * (1 - 2 * c_max), Fraction(8)) < beta):
        raise ValueError("Global c_max upper bound failed")
    c_split = q_from_pair(cert["c_split"], "c_split")
    c_large = q_from_pair(cert["c_large"], "c_large")
    if not (Fraction(0) < c_split <= Fraction(1, 50)):
        raise ValueError("c_split must lie in (0, 1/50]")
    if not (c_split < c_large < c_max):
        raise ValueError("Invalid c_split / c_large / c_max ordering")
    return beta, delta, alpha_min, c_split, c_large, c_max


def check_low_r0(rows, delta, alpha_min, c_split):
    if not rows:
        raise ValueError("Empty low_r0 partition")
    prev_e = Fraction(0)
    for idx, row in enumerate(rows):
        d = q_from_pair(row["d"], "low_r0.d")
        e = q_from_pair(row["e"], "low_r0.e")
        if d != prev_e or not (d < e <= Fraction(1, 50)):
            raise ValueError("low_r0 partition gap or invalid endpoints at index " + str(idx))
        prev_e = e
        v_full = min(alpha_min, q_div(1 - e, Fraction(3)))
        q_full = eval_reserve_lo(d, e, v_full, Fraction(0), Fraction(0))
        mode = row.get("mode")
        if mode == "direct_reserve":
            v_cert = q_from_pair(row["v"], "low_r0.v")
            if not (Fraction(0) < v_cert <= v_full):
                raise ValueError("Invalid direct_reserve v")
            if not (eval_A(d) + eval_reserve_lo(d, e, v_cert, Fraction(0), Fraction(0)) > delta):
                raise ValueError("direct_reserve contradiction failed at low_r0 index " + str(idx))
        elif mode == "greedy_area_r0":
            a_lo = q_from_pair(row["a_lo"], "low_r0.a_lo")
            a_req = Fraction(1, 3) - q_div(6 * (delta - q_full - eval_A(d)), 1 - e)
            if not (Fraction(0) < a_lo <= a_req):
                raise ValueError("Invalid a_lo at low_r0 index " + str(idx))
            alpha_lo = (1 - e) * a_lo
            x_e = q_from_pair(row["x_early"], "low_r0.x_early")
            l_early = q_from_pair(row["L_early"], "low_r0.L_early")
            if not (Fraction(0) < x_e <= Fraction(1, 12)) or l_early <= 0:
                raise ValueError("Invalid x_early or L_early at low_r0 index " + str(idx))
            q_e = eval_reserve_lo(d, e, q_div(1 - e, Fraction(4)), (1 - d) * (Fraction(1, 4) + x_e), alpha_lo)
            j_e = eval_J_lo(d, e, delta, q_e)
            if not (3 * x_e * (2 * l_early - eval_p(e) + q_div((1 - d * d) * x_e, Fraction(2))) < j_e):
                raise ValueError("Early L cap failed at low_r0 index " + str(idx))
            i_w = row["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("Invalid i_w at low_r0 index " + str(idx))
            fs_w = [2 * l_early - (j + 2) * e * e for j in range(1, i_w + 1)]
            b_w = step_recurrence(fs_w, a_lo, False)
            if not (b_w < 2 * a_lo):
                raise ValueError("B_{i_w} < 2*a_lo failed at low_r0 index " + str(idx))
            w_val = q_div(i_w * e * e, Fraction(2))
            x_cap = q_from_pair(row["x_cap"], "low_r0.x_cap")
            l_cur = q_from_pair(row["L_cur"], "low_r0.L_cur")
            if not (Fraction(0) < x_cap <= Fraction(1, 12)) or l_cur <= 0:
                raise ValueError("Invalid x_cap or L_cur at low_r0 index " + str(idx))
            q_c = eval_reserve_lo(d, e, q_div(1 - e, Fraction(4)), (1 - d) * (Fraction(1, 4) + x_cap), alpha_lo)
            j_c = eval_J_lo(d, e, delta, q_c)
            if not (3 * x_cap * (l_cur + w_val - eval_p(e) + q_div((1 - d * d) * x_cap, Fraction(2))) < j_c):
                raise ValueError("Pushed L_cur cap failed at low_r0 index " + str(idx))
            i_area = row["i_area"]
            if type(i_area) is not int or i_area < 1:
                raise ValueError("Invalid i_area at low_r0 index " + str(idx))
            fs_a = [2 * l_cur - (j + 2) * e * e for j in range(1, i_area + 1)]
            b_comp = step_recurrence(fs_a, a_lo, False)
            b_cert = q_from_pair(row["B"], "low_r0.B")
            if not (b_comp <= b_cert < Fraction(1, 2)):
                raise ValueError("Area B bound failed at low_r0 index " + str(idx))
            t0 = q_from_pair(row["t0"], "low_r0.t0")
            n_steps = row["N"]
            if type(n_steps) is not int or n_steps < 1:
                raise ValueError("Invalid N at low_r0 index " + str(idx))
            if not (t0 > e * e):
                raise ValueError("t0 <= e^2 at low_r0 index " + str(idx))
            ell = q_div(i_area * e * e, Fraction(2))
            f_t0 = min(Fraction(1), q_div(2 * (t0 - e * e), 1 - e * e))
            r0_gap = q_div(1 - b_cert, Fraction(2)) - t0
            t_ceil = t0 + n_steps * ell
            if not (r0_gap > 0 and Fraction(1, 6) < t_ceil < q_div(1 - b_cert, Fraction(2))):
                raise ValueError("Invalid greedy ceiling T at low_r0 index " + str(idx))
            eta = q_from_pair(row["eta"], "low_r0.eta")
            if eta <= 0:
                raise ValueError("Non-positive eta at low_r0 index " + str(idx))
            y_add = step_additive(f_t0, n_steps, eta, False)
            if not (y_add < a_lo):
                raise ValueError("Additive recurrence failed at low_r0 index " + str(idx))
            s_top = q_div(Fraction(1, 2) - t0, 1 - e)
            if not (s_top <= Fraction(3, 10)):
                raise ValueError("S_top > 3/10 at low_r0 index " + str(idx))
            k_pts = [q_from_pair(pt, "low_r0.K_pts") for pt in row["K_pts"]]
            if len(k_pts) < 2 or k_pts[0] != Fraction(0) or k_pts[-1] != s_top:
                raise ValueError("Invalid K_pts endpoints at low_r0 index " + str(idx))
            d_mix = max(Fraction(0), 1 - b_cert - f_t0)
            k_sum = Fraction(0)
            for p0, p1 in zip(k_pts, k_pts[1:]):
                if not (p0 < p1):
                    raise ValueError("K_pts not strictly increasing at low_r0 index " + str(idx))
                if p0 <= d_mix:
                    m_lb = eta
                else:
                    m_lb = max(eta, q_div((p0 - d_mix) * (p0 - d_mix), 4 * p0))
                k_sum = k_sum + q_div(p1 - p0, m_lb)
            k_cert = q_from_pair(row["K"], "low_r0.K")
            if not (k_sum <= k_cert):
                raise ValueError("K Riemann bound failed at low_r0 index " + str(idx))
            if not (r0_gap + q_div(e * b_cert, Fraction(2)) >= 2 * (n_steps - 1) * ell):
                raise ValueError("ell monotonicity condition failed at low_r0 index " + str(idx))
            area_lb = (q_div((1 - e) * (r0_gap - n_steps * ell) * (r0_gap - n_steps * ell), Fraction(2))
                       - q_div(k_cert * ell * (r0_gap + q_div(e * b_cert, Fraction(2)) - (n_steps - 1) * ell), Fraction(2)))
            u_res = max(Fraction(1, 2) - t_ceil, q_div((1 - e) * b_cert, Fraction(2)))
            q_area = eval_reserve_lo(d, e, q_div((1 - e) * b_cert, Fraction(2)), u_res, alpha_lo)
            if not (eval_A(d) + area_lb + q_area > delta):
                raise ValueError("Greedy area contradiction failed at low_r0 index " + str(idx))
        else:
            raise ValueError("Unknown low_r0 mode: " + str(mode))
    if prev_e != c_split:
        raise ValueError("low_r0 partition does not reach c_split")


def check_low_rpos(rows, delta, c_split):
    if not rows:
        raise ValueError("Empty low_rpos partition")
    prev_e = Fraction(0)
    a_lo = Fraction(1, 3)
    for idx, row in enumerate(rows):
        d = q_from_pair(row["d"], "low_rpos.d")
        e = q_from_pair(row["e"], "low_rpos.e")
        if d != prev_e or not (d < e <= Fraction(1, 50)):
            raise ValueError("low_rpos partition gap or invalid endpoints at index " + str(idx))
        prev_e = e
        x_e = q_from_pair(row["x_early"], "low_rpos.x_early")
        l_cur = q_from_pair(row["L_early"], "low_rpos.L_early")
        if not (Fraction(0) < x_e <= Fraction(1, 12)) or not (Fraction(0) < l_cur <= (1 - e * e) * x_e):
            raise ValueError("Invalid x_early or L_early at low_rpos index " + str(idx))
        q_e = eval_reserve_lo(d, e, q_div(1 - e, Fraction(4)), (1 - d) * (Fraction(1, 4) + x_e), q_div(1 - e, Fraction(3)))
        j_e = eval_J_lo(d, e, delta, q_e)
        if not (3 * x_e * (2 * l_cur - eval_p(e) + q_div((1 - d * d) * x_e, Fraction(2))) < j_e):
            raise ValueError("Early L cap failed at low_rpos index " + str(idx))
        q_c = eval_reserve_lo(d, e, q_div(1 - e, Fraction(4)), Fraction(0), Fraction(0))
        j_c = eval_J_lo(d, e, delta, q_c)
        for p_idx, p_row in enumerate(row["passes"]):
            i_w = p_row["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("Invalid pass i_w at low_rpos index " + str(idx))
            fs_w = [2 * l_cur - (j + 2) * e * e for j in range(1, i_w + 1)]
            b_comp = step_recurrence(fs_w, a_lo, True)
            b_w = q_from_pair(p_row["B_w"], "low_rpos.pass.B_w")
            if not (b_comp <= b_w < Fraction(2, 3)):
                raise ValueError("Pass B_w bound failed at low_rpos index " + str(idx) + " pass " + str(p_idx))
            w_val = q_div(i_w * e * e, Fraction(2)) - q_div((1 - e * e) * max(Fraction(0), Fraction(1, 2) - b_w), Fraction(2))
            x_cap = q_from_pair(p_row["x_cap"], "low_rpos.pass.x_cap")
            l_out = q_from_pair(p_row["L_out"], "low_rpos.pass.L_out")
            if not (Fraction(0) < x_cap <= Fraction(1, 12)) or not (l_cur < l_out <= (1 - e * e) * x_cap):
                raise ValueError("Invalid pass x_cap or L_out at low_rpos index " + str(idx))
            if not (3 * x_cap * (l_out + w_val - eval_p(e) + q_div((1 - d * d) * x_cap, Fraction(2))) < j_c):
                raise ValueError("Pass L_out cap failed at low_rpos index " + str(idx))
            l_cur = l_out
        if l_cur != q_from_pair(row["L_cur"], "low_rpos.L_cur"):
            raise ValueError("L_cur mismatch at low_rpos index " + str(idx))
        i_area = row["i_area"]
        if type(i_area) is not int or i_area < 1:
            raise ValueError("Invalid i_area at low_rpos index " + str(idx))
        fs_a = [2 * l_cur - (j + 2) * e * e for j in range(1, i_area + 1)]
        b_comp = step_recurrence(fs_a, a_lo, True)
        b_cert = q_from_pair(row["B"], "low_rpos.B")
        if not (b_comp <= b_cert <= Fraction(1, 2)):
            raise ValueError("Area B bound failed at low_rpos index " + str(idx))
        z_lo = l_cur - q_div((i_area + 3) * e * e, Fraction(2))
        if z_lo <= 0:
            raise ValueError("z_lo <= 0 at low_rpos index " + str(idx))
        e_calc = q_div((1 - d) * (2 * b_cert - Fraction(1, 3)) * (b_cert - Fraction(1, 3)) * l_cur * e * e, 8 * z_lo * z_lo * z_lo)
        e_ub = q_from_pair(row["E_ub"], "low_rpos.E_ub")
        if not (e_ub >= e_calc):
            raise ValueError("Singleton E_ub bound failed at low_rpos index " + str(idx))
        t0 = q_from_pair(row["t0"], "low_rpos.t0")
        n_steps = row["N"]
        if type(n_steps) is not int or n_steps < 1 or not (t0 > e * e):
            raise ValueError("Invalid t0 or N at low_rpos index " + str(idx))
        ell = q_div(i_area * e * e, Fraction(2))
        f_t0 = min(Fraction(1), q_div(2 * (t0 - e * e), 1 - e * e))
        r0_gap = q_div(1 - b_cert, Fraction(2)) - t0
        t_ceil = t0 + n_steps * ell
        if not (r0_gap > 0 and Fraction(1, 6) < t_ceil < q_div(1 - b_cert, Fraction(2))):
            raise ValueError("Invalid greedy ceiling T at low_rpos index " + str(idx))
        eta = q_from_pair(row["eta"], "low_rpos.eta")
        if eta <= 0:
            raise ValueError("Non-positive eta at low_rpos index " + str(idx))
        if not (step_additive(f_t0, n_steps, eta, True) < a_lo):
            raise ValueError("Additive recurrence failed at low_rpos index " + str(idx))
        k_cert = q_from_pair(row["K"], "low_rpos.K")
        if not (q_div(Fraction(1, 2) - t0, eta * (1 - e)) <= k_cert):
            raise ValueError("Clique K bound failed at low_rpos index " + str(idx))
        if not (r0_gap + q_div(e * b_cert, Fraction(2)) >= 2 * (n_steps - 1) * ell):
            raise ValueError("ell monotonicity condition failed at low_rpos index " + str(idx))
        area_lb = (q_div((1 - e) * (r0_gap - n_steps * ell) * (r0_gap - n_steps * ell), Fraction(2))
                   - q_div(k_cert * ell * (r0_gap + q_div(e * b_cert, Fraction(2)) - (n_steps - 1) * ell), Fraction(2)))
        u_res = max(Fraction(1, 2) - t_ceil, q_div((1 - e) * b_cert, Fraction(2)))
        q_area = eval_reserve_lo(d, e, q_div((1 - e) * b_cert, Fraction(2)), u_res, q_div(1 - e, Fraction(3)))
        if not (eval_A(d) - e_ub + area_lb + q_area > delta):
            raise ValueError("Greedy area contradiction failed at low_rpos index " + str(idx))
    if prev_e != c_split:
        raise ValueError("low_rpos partition does not reach c_split")


def check_mid_high(rows, delta, c_split, c_large):
    if not rows:
        raise ValueError("Empty mid_high partition")
    prev_e = c_split
    for idx, row in enumerate(rows):
        d = q_from_pair(row["d"], "mid_high.d")
        e = q_from_pair(row["e"], "mid_high.e")
        if d != prev_e or not (d < e):
            raise ValueError("mid_high partition gap or invalid endpoints at index " + str(idx))
        prev_e = e
        res = eval_reserve_lo(d, e, q_div(1 - e, Fraction(4)), Fraction(0), Fraction(0)) if e <= Fraction(1, 50) else Fraction(0)
        j_d = eval_J_lo(d, e, delta, res)
        if not (j_d > 0):
            raise ValueError("J_d <= 0 at mid_high index " + str(idx))
        h_d, b_d = eval_h(d), eval_b(d)
        h_e, b_e, p_e = eval_h(e), eval_b(e), eval_p(e)
        r0 = q_from_pair(row["r0"], "mid_high.r0")
        if r0 < 0 or not (2 * b_e * r0 < h_e) or not (j_d > r0 * (h_e - b_e * r0)):
            raise ValueError("Invalid r0 lower bound at mid_high index " + str(idx))
        a0 = q_div(1 + r0, Fraction(3))
        l_cur = q_from_pair(row["L_early"], "mid_high.L_early")
        x_e = q_div(l_cur, 1 - e * e)
        if not (Fraction(0) < x_e <= Fraction(1, 12)):
            raise ValueError("Invalid L_early at mid_high index " + str(idx))
        if not (3 * x_e * (2 * l_cur - p_e + q_div((1 - d * d) * x_e, Fraction(2))) < j_d):
            raise ValueError("L_early cap failed at mid_high index " + str(idx))
        for p_idx, p_row in enumerate(row["passes"]):
            i_w = p_row["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("Invalid pass i_w at mid_high index " + str(idx))
            fs_w = [2 * l_cur - (j + 2) * e * e for j in range(1, i_w + 1)]
            b_comp = step_recurrence(fs_w, a0, True)
            b_w = q_from_pair(p_row["B_w"], "mid_high.pass.B_w")
            if not (b_comp <= b_w < 2 * a0):
                raise ValueError("Pass B_w bound failed at mid_high index " + str(idx) + " pass " + str(p_idx))
            w_val = q_div(i_w * e * e, Fraction(2)) - q_div((1 - e * e) * max(Fraction(0), Fraction(1, 2) - b_w), Fraction(2))
            l_out = q_from_pair(p_row["L_out"], "mid_high.pass.L_out")
            if not (l_out > l_cur):
                raise ValueError("Pass L_out did not increase at mid_high index " + str(idx))
            if l_out <= q_div(1 - e * e, Fraction(12)):
                x_p = q_div(l_out, 1 - e * e)
                if not (3 * x_p * (l_out + w_val - p_e + q_div((1 - d * d) * x_p, Fraction(2))) < j_d):
                    raise ValueError("Pass x=P/(1-e^2) cap failed at mid_high index " + str(idx))
            else:
                if not (l_out > q_div(b_d, Fraction(4))):
                    raise ValueError("Pass P <= b(d)/4 at mid_high index " + str(idx))
                r_cap = q_from_pair(p_row["r_cap"], "mid_high.pass.r_cap")
                if not (r_cap >= q_div(h_e - l_out, b_e) and r_cap >= q_div(h_e - q_div(b_e, Fraction(4)), 2 * b_e)):
                    raise ValueError("Pass r_cap conditions failed at mid_high index " + str(idx))
                lhs_cap = r_cap * (l_out - q_div(b_e, Fraction(4))) + q_div(l_out + w_val - p_e + q_div(1 - d * d, Fraction(24)), Fraction(4))
                if not (lhs_cap < j_d):
                    raise ValueError("Pass x=1/12 r_cap failed at mid_high index " + str(idx))
            l_cur = l_out
        mode = row.get("mode")
        if mode == "rank_cap":
            cap = row["cap"]
            i_w = cap["i_w"]
            if type(i_w) is not int or i_w < 1:
                raise ValueError("Invalid rank_cap i_w at mid_high index " + str(idx))
            fs_c = [2 * l_cur - (j + 2) * e * e for j in range(1, i_w + 1)]
            b_comp = step_recurrence(fs_c, a0, True)
            b_w = q_from_pair(cap["B_w"], "mid_high.cap.B_w")
            if not (b_comp <= b_w < 2 * a0):
                raise ValueError("rank_cap B_w failed at mid_high index " + str(idx))
            w_val = q_div(i_w * e * e, Fraction(2)) - q_div((1 - e * e) * max(Fraction(0), Fraction(1, 2) - b_w), Fraction(2))
            x_c = q_from_pair(cap["x"], "mid_high.cap.x")
            if not (Fraction(0) < x_c <= Fraction(1, 12)) or (h_d - 6 * b_d * x_c < 0):
                raise ValueError("Invalid rank_cap x at mid_high index " + str(idx))
            cap_ub = (q_div((h_e - 6 * b_e * x_c) * (h_e - 6 * b_e * x_c), 4 * b_e)
                      + 3 * x_c * (h_e + w_val - p_e + q_div((1 - d * d) * x_c, Fraction(2))))
            if not (cap_ub < j_d):
                raise ValueError("rank_cap contradiction failed at mid_high index " + str(idx))
        elif mode == "tail2":
            i_t = row["i_tail"]
            if type(i_t) is not int or i_t < 1:
                raise ValueError("Invalid tail2 i_tail at mid_high index " + str(idx))
            fs_t = [2 * l_cur - (j + 2) * e * e for j in range(1, i_t + 1)]
            b_comp = step_recurrence(fs_t, a0, True)
            b_t = q_from_pair(row["B_tail"], "mid_high.B_tail")
            if not (b_comp <= b_t <= Fraction(1, 2)):
                raise ValueError("tail2 B_tail failed at mid_high index " + str(idx))
            t_val = Fraction(i_t + 3, 2)
            if not (l_cur >= (t_val + Fraction(15, 4)) * e * e):
                raise ValueError("tail2 z >= 15k/2 condition failed at mid_high index " + str(idx))
            z_fac1 = q_div(j_d, e)
            z_fac2 = 1 - q_div(t_val * e * e, l_cur)
            z_val = z_fac1 * z_fac1 * z_fac2 * z_fac2 * (8 * l_cur - (8 * t_val - 6) * e * e)
            u_val = 3 * b_t - 1
            v_val = q_div(3 * b_t, Fraction(2)) - Fraction(1, 4)
            if not (r0 < u_val):
                raise ValueError("tail2 expects r0 < U at mid_high index " + str(idx))
            r_lo_pk = q_from_pair(row["r_lo_pk"], "mid_high.r_lo_pk")
            r_hi_pk = q_from_pair(row["r_hi_pk"], "mid_high.r_hi_pk")
            def _deriv(r):
                return 3 * r * r - 2 * (u_val + v_val) * r + u_val * v_val
            if r_lo_pk == r_hi_pk:
                if r_lo_pk != r0 or not (_deriv(r0) <= 0):
                    raise ValueError("Invalid boundary peak r0 at mid_high index " + str(idx))
                lhs_ub = q_div(4 * r0 * (u_val - r0) * (v_val - r0), Fraction(3))
            else:
                if not (Fraction(0) <= r_lo_pk < r_hi_pk <= u_val):
                    raise ValueError("Invalid peak bracket range at mid_high index " + str(idx))
                if not (_deriv(r_lo_pk) >= 0 and _deriv(r_hi_pk) <= 0):
                    raise ValueError("Invalid peak bracket derivative signs at mid_high index " + str(idx))
                lhs_ub = q_div(4 * r_hi_pk * (u_val - r_lo_pk) * (v_val - r_lo_pk), Fraction(3))
            rq2_max = r0 * (v_val - r0) * (v_val - r0) if r0 >= q_div(v_val, Fraction(3)) else q_div(4 * v_val * v_val * v_val, Fraction(27))
            c2_val = q_div(Fraction(1, 8), rq2_max)
            if not (z_val + c2_val * z_val * z_val > lhs_ub):
                raise ValueError("tail2 contradiction failed at mid_high index " + str(idx))
        elif mode == "uv":
            i_t = row["i_tail"]
            if type(i_t) is not int or i_t < 1:
                raise ValueError("Invalid uv i_tail at mid_high index " + str(idx))
            fs_t = [2 * l_cur - (j + 2) * e * e for j in range(1, i_t + 1)]
            b_comp = step_recurrence(fs_t, a0, True)
            b_t = q_from_pair(row["B_tail"], "mid_high.B_tail")
            if not (b_comp <= b_t <= Fraction(1, 2)):
                raise ValueError("uv B_tail failed at mid_high index " + str(idx))
            t_val = Fraction(i_t + 3, 2)
            if not (l_cur > t_val * e * e):
                raise ValueError("uv L_cur <= t*e^2 at mid_high index " + str(idx))
            u_val = 3 * b_t - 1
            v_val = q_div(3 * b_t, Fraction(2)) - Fraction(1, 4)
            fac = 1 - q_div(t_val * e * e, l_cur)
            rhs_uv = q_div(8 * l_cur * l_cur * fac * fac * fac * j_d, e * e)
            lhs_uv = q_div(4 * u_val * v_val, Fraction(3))
            if not (rhs_uv > lhs_uv):
                raise ValueError("uv contradiction failed at mid_high index " + str(idx))
        else:
            raise ValueError("Unknown mid_high mode: " + str(mode))
    if prev_e != c_large:
        raise ValueError("mid_high partition does not reach c_large")


def check_large_c(delta, c_large, c_max):
    for c_ep in (c_large, c_max):
        lhs = q_div(eval_h(c_ep) * eval_h(c_ep), 4 * eval_b(c_ep))
        rhs = Fraction(3, 10) * c_ep - q_div(3 * delta, 1 - c_ep)
        if not (lhs < rhs):
            raise ValueError("large_c convexity endpoint check failed at c=" + str(c_ep))


def verify_certificate(cert_path):
    raw = Path(cert_path).read_text(encoding="utf-8")
    cert = json.loads(raw, parse_float=_reject_float)
    beta, delta, alpha_min, c_split, c_large, c_max = check_preliminaries(cert)
    check_low_r0(cert["low_r0"], delta, alpha_min, c_split)
    check_low_rpos(cert["low_rpos"], delta, c_split)
    check_mid_high(cert["mid_high"], delta, c_split, c_large)
    check_large_c(delta, c_large, c_max)
    return {
        "beta": str(beta),
        "delta": str(delta),
        "n_low_r0": len(cert["low_r0"]),
        "n_low_rpos": len(cert["low_rpos"]),
        "n_mid_high": len(cert["mid_high"]),
    }


def main():
    default_cert = Path(__file__).resolve().parent.joinpath("certificates", "cert_c106a_record.json")
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else default_cert
    summary = verify_certificate(target)
    print("V1 PASS: C_106 < " + summary["beta"] + " (delta=" + summary["delta"]
          + ", low_r0=" + str(summary["n_low_r0"])
          + ", low_rpos=" + str(summary["n_low_rpos"])
          + ", mid_high=" + str(summary["n_mid_high"]) + ")")


if __name__ == "__main__":
    main()
