#!/usr/bin/env python3
"""
Verifier V1 for Problem 93a (1D Positive Sign Uncertainty Constant C_93 = A_+(1)^2).
Zero-float, zero-ast.Div, zero-assert pure Python 3 stdlib verifier.
Algorithmic family V1:
  - Binary fixed-point Q = 2^128 arithmetic with outward-rounded integer intervals
  - Machin formula pi/4 = 4*arctan(1/5) - arctan(1/239)
  - Exact 8-fold IBP Fourier evaluation + exact 1st & 2nd derivatives + 3rd-order Taylor enclosures
  - Parallel piece/block verification via ProcessPoolExecutor with adaptive dyadic bisection
"""

import concurrent.futures
from fractions import Fraction
import hashlib
import json
import math
import os
import sys

QBITS = 128
Q = 1 << QBITS


def die_v1(msg):
    sys.stderr.write("[V1 FAIL] " + msg + "\n")
    sys.exit(1)


def reject_float_v1(s):
    raise ValueError("JSON float literal forbidden: " + s)


def reject_const_v1(s):
    raise ValueError("JSON constant forbidden: " + s)


def load_cert_v1(path):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    try:
        data = json.loads(
            raw.decode("utf-8"),
            parse_float=reject_float_v1,
            parse_constant=reject_const_v1,
        )
    except Exception as exc:
        die_v1("Strict JSON parse failed: " + str(exc))
    if not isinstance(data, dict):
        die_v1("Root JSON must be object")
    req = [
        "schema", "L_int", "degree", "gaps_num", "gaps_den",
        "lam_num", "lam_den", "ub_num", "ub_den", "W_tail", "scale_bits", "coef",
    ]
    for k in req:
        if k not in data:
            die_v1("Missing key: " + k)
    if data["schema"] != "c93a_spline_v1":
        die_v1("Unexpected schema: " + str(data["schema"]))
    if not isinstance(data["L_int"], int) or data["L_int"] < 4:
        die_v1("Invalid L_int")
    if data["degree"] != 7 or data["gaps_den"] != 8:
        die_v1("Degree must be 7 and gaps_den must be 8")
    L_int = data["L_int"]
    M = 4 * L_int
    if data["gaps_num"] != [1, 3, 3, 1] * L_int:
        die_v1("gaps_num must repeat [1,3,3,1] L_int times")
    for k in ["lam_num", "lam_den", "ub_num", "ub_den", "W_tail", "scale_bits"]:
        if not isinstance(data[k], int) or data[k] <= 0:
            die_v1("Non-positive integer field: " + k)
    coef = data["coef"]
    if not isinstance(coef, list) or len(coef) != 7 * M:
        die_v1("coef length must equal 7 * M")
    for v in coef:
        if not isinstance(v, int) or isinstance(v, bool):
            die_v1("Non-integer coefficient")
    return data, sha


def div_floor_v1(a, b):
    if b <= 0:
        die_v1("Non-positive denominator in div_floor_v1")
    return a // b


def div_ceil_v1(a, b):
    if b <= 0:
        die_v1("Non-positive denominator in div_ceil_v1")
    return -((-a) // b)


def iv_mul_v1(a_lo, a_hi, b_lo, b_hi):
    p1 = a_lo * b_lo
    p2 = a_lo * b_hi
    p3 = a_hi * b_lo
    p4 = a_hi * b_hi
    lo = min(p1, p2, p3, p4)
    hi = max(p1, p2, p3, p4)
    return div_floor_v1(lo, Q), div_ceil_v1(hi, Q)


def quad_min_lb_v1(fp_abs, fpp_lo, h_num, h_den):
    """
    Exact lower bound on min_{|delta| <= h} (fp * delta + 0.5 * fpp * delta^2)
    where |fp| <= fp_abs, fpp >= fpp_lo, and h = h_num / h_den > 0 (all in Q-scale).
    """
    if fpp_lo > 0 and fp_abs * h_den <= fpp_lo * h_num:
        # Interior minimum at |delta| = fp_abs / fpp_lo <= h: value = -fp_abs^2 / (2 * fpp_lo)
        return -div_ceil_v1(fp_abs * fp_abs, 2 * fpp_lo)
    # Boundary at |delta| = h: -fp_abs * h + 0.5 * fpp_lo * h^2
    lin = div_ceil_v1(fp_abs * h_num, h_den)
    if fpp_lo >= 0:
        qterm = div_floor_v1(fpp_lo * h_num * h_num, 2 * h_den * h_den)
    else:
        qterm = -div_ceil_v1((-fpp_lo) * h_num * h_num, 2 * h_den * h_den)
    return qterm - lin


def atan_inv_v1(k, terms):
    lo = 0
    hi = 0
    k2 = k * k
    denom_pow = k
    for j in range(terms):
        d = (2 * j + 1) * denom_pow
        t_lo = div_floor_v1(Q, d)
        t_hi = div_ceil_v1(Q, d)
        if j % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        denom_pow *= k2
    d_next = (2 * terms + 1) * denom_pow
    rem = div_ceil_v1(Q, d_next)
    if terms % 2 == 0:
        hi += rem
    else:
        lo -= rem
    return lo, hi


def pi_enclosure_v1():
    a_lo, a_hi = atan_inv_v1(5, 34)
    b_lo, b_hi = atan_inv_v1(239, 14)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def cos_sin_quad_v1(x_lo, x_hi):
    xm = (x_lo + x_hi) >> 1
    rad = x_hi - xm
    c_lo = Q
    c_hi = Q
    s_lo = xm
    s_hi = xm
    p_lo = xm
    p_hi = xm
    for n in range(2, 42):
        p_lo = div_floor_v1(p_lo * xm, Q * n)
        p_hi = div_ceil_v1(p_hi * xm, Q * n)
        rem_mod = n % 4
        if rem_mod == 2:
            c_lo -= p_hi
            c_hi -= p_lo
        elif rem_mod == 3:
            s_lo -= p_hi
            s_hi -= p_lo
        elif rem_mod == 0:
            c_lo += p_lo
            c_hi += p_hi
        else:
            s_lo += p_lo
            s_hi += p_hi
    tail = p_hi + 2 + rad
    c_lo = max(-Q, c_lo - tail)
    c_hi = min(Q, c_hi + tail)
    s_lo = max(-Q, s_lo - tail)
    s_hi = min(Q, s_hi + tail)
    return c_lo, c_hi, s_lo, s_hi


def cos_sin_v1(x_lo, x_hi, half_pi_lo, half_pi_hi):
    xm = (x_lo + x_hi) >> 1
    hp_mid = (half_pi_lo + half_pi_hi) >> 1
    k = xm // hp_mid
    r_lo = x_lo - k * half_pi_hi
    r_hi = x_hi - k * half_pi_lo
    while r_lo < 0:
        k -= 1
        r_lo = x_lo - k * half_pi_hi
        r_hi = x_hi - k * half_pi_lo
    while r_lo > half_pi_hi:
        k += 1
        r_lo = x_lo - k * half_pi_hi
        r_hi = x_hi - k * half_pi_lo
    if r_hi > half_pi_hi + (Q >> 2):
        return -Q, Q, -Q, Q
    c_lo, c_hi, s_lo, s_hi = cos_sin_quad_v1(r_lo, r_hi)
    q_mod = k % 4
    if q_mod == 0:
        return c_lo, c_hi, s_lo, s_hi
    if q_mod == 1:
        return -s_hi, -s_lo, c_lo, c_hi
    if q_mod == 2:
        return -c_hi, -c_lo, -s_hi, -s_lo
    return s_lo, s_hi, -c_hi, -c_lo


def build_exact_jumps_v1(L_int, coef_int):
    M = 4 * L_int
    gaps_num = [1, 3, 3, 1] * L_int
    C = coef_int + [0]
    D0 = [[0] * 8 for _ in range(8)]
    D1 = [[0] * 8 for _ in range(8)]
    for r in range(1, 8):
        fac = math.perm(7, r)
        for i in range(r + 1):
            sgn0 = -1 if ((r - i) % 2 == 1) else 1
            sgn1 = -1 if (i % 2 == 1) else 1
            D0[r][i] = fac * sgn0 * math.comb(r, i)
            D1[r][7 - i] = fac * sgn1 * math.comb(r, i)
    J_int = [[0] * (M + 1) for _ in range(8)]
    for k in range(M):
        gn = gaps_num[k]
        base = 7 * k
        for r in range(1, 8):
            mult = (24 // gn) ** r
            s0 = 0
            s1 = 0
            for j in range(8):
                cj = C[base + j]
                s0 += D0[r][j] * cj
                s1 += D1[r][j] * cj
            J_int[r][k] -= s0 * mult
            J_int[r][k + 1] += s1 * mult
    return J_int


def eval_T_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi):
    """Evaluate T, T', T'' for r=1..7 at exact w = w_q / Q."""
    M_plus_1 = len(knots_num)
    c_lo_arr = [0] * M_plus_1
    c_hi_arr = [0] * M_plus_1
    s_lo_arr = [0] * M_plus_1
    s_hi_arr = [0] * M_plus_1
    c_lo_arr[0] = Q
    c_hi_arr[0] = Q
    for m in range(1, M_plus_1):
        kn = knots_num[m]
        ang_lo = (w_q * kn) >> 3
        cl, ch, sl, sh = cos_sin_v1(ang_lo, ang_lo + 1, half_pi_lo, half_pi_hi)
        c_lo_arr[m] = cl
        c_hi_arr[m] = ch
        s_lo_arr[m] = sl
        s_hi_arr[m] = sh

    T_lo = [0] * 8
    T_hi = [0] * 8
    Tp_lo = [0] * 8
    Tp_hi = [0] * 8
    Tpp_lo = [0] * 8
    Tpp_hi = [0] * 8
    for r in range(1, 8):
        tl = th = tpl = tph = tppl = tpph = 0
        odd = (r % 2 == 1)
        for m, v_lo, v_hi in J_scaled_q[r]:
            kn = knots_num[m]
            if odd:
                pl, ph = iv_mul_v1(v_lo, v_hi, c_lo_arr[m], c_hi_arr[m])
                tl += pl
                th += ph
                if kn > 0:
                    dl, dh = iv_mul_v1(v_lo, v_hi, -s_hi_arr[m], -s_lo_arr[m])
                    tpl += div_floor_v1(dl * kn, 8)
                    tph += div_ceil_v1(dh * kn, 8)
                    # T'' = -x_m^2 * (v * cos) = -(kn^2/64) * [pl, ph]
                    kn2 = kn * kn
                    tppl += div_floor_v1(-ph * kn2, 64)
                    tpph += div_ceil_v1(-pl * kn2, 64)
            else:
                if kn > 0:
                    pl, ph = iv_mul_v1(v_lo, v_hi, s_lo_arr[m], s_hi_arr[m])
                    tl += pl
                    th += ph
                    dl, dh = iv_mul_v1(v_lo, v_hi, c_lo_arr[m], c_hi_arr[m])
                    tpl += div_floor_v1(dl * kn, 8)
                    tph += div_ceil_v1(dh * kn, 8)
                    kn2 = kn * kn
                    tppl += div_floor_v1(-ph * kn2, 64)
                    tpph += div_ceil_v1(-pl * kn2, 64)
        T_lo[r] = tl
        T_hi[r] = th
        Tp_lo[r] = tpl
        Tp_hi[r] = tph
        Tpp_lo[r] = tppl
        Tpp_hi[r] = tpph
    return T_lo, T_hi, Tp_lo, Tp_hi, Tpp_lo, Tpp_hi


def eval_H_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi):
    T_lo, T_hi, Tp_lo, Tp_hi, Tpp_lo, Tpp_hi = eval_T_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi)
    iw_lo = div_floor_v1(Q * Q, w_q)
    iw_hi = div_ceil_v1(Q * Q, w_q)
    pw_lo = [Q]
    pw_hi = [Q]
    for _ in range(10):
        pl, ph = iv_mul_v1(pw_lo[-1], pw_hi[-1], iw_lo, iw_hi)
        pw_lo.append(pl)
        pw_hi.append(ph)

    H_lo = H_hi = Hp_lo = Hp_hi = Hpp_lo = Hpp_hi = 0
    for r in range(1, 8):
        al, ah = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r + 1], pw_hi[r + 1])
        H_lo += al
        H_hi += ah
        bl, bh = iv_mul_v1(Tp_lo[r], Tp_hi[r], pw_lo[r + 1], pw_hi[r + 1])
        cl, ch = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r + 2], pw_hi[r + 2])
        Hp_lo += bl - (r + 1) * ch
        Hp_hi += bh - (r + 1) * cl
        dl, dh = iv_mul_v1(Tpp_lo[r], Tpp_hi[r], pw_lo[r + 1], pw_hi[r + 1])
        el, eh = iv_mul_v1(Tp_lo[r], Tp_hi[r], pw_lo[r + 2], pw_hi[r + 2])
        fl, fh = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r + 3], pw_hi[r + 3])
        Hpp_lo += dl - 2 * (r + 1) * eh + (r + 1) * (r + 2) * fl
        Hpp_hi += dh - 2 * (r + 1) * el + (r + 1) * (r + 2) * fh
    return H_lo, H_hi, Hp_lo, Hp_hi, Hpp_lo, Hpp_hi


def eval_W_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi):
    T_lo, T_hi, Tp_lo, Tp_hi, Tpp_lo, Tpp_hi = eval_T_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi)
    iw_lo = div_floor_v1(Q * Q, w_q)
    iw_hi = div_ceil_v1(Q * Q, w_q)
    pw_lo = [Q]
    pw_hi = [Q]
    for _ in range(9):
        pl, ph = iv_mul_v1(pw_lo[-1], pw_hi[-1], iw_lo, iw_hi)
        pw_lo.append(pl)
        pw_hi.append(ph)

    W_lo, W_hi = T_lo[1], T_hi[1]
    Wp_lo, Wp_hi = Tp_lo[1], Tp_hi[1]
    Wpp_lo, Wpp_hi = Tpp_lo[1], Tpp_hi[1]
    for r in range(2, 8):
        al, ah = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r - 1], pw_hi[r - 1])
        W_lo += al
        W_hi += ah
        bl, bh = iv_mul_v1(Tp_lo[r], Tp_hi[r], pw_lo[r - 1], pw_hi[r - 1])
        cl, ch = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r], pw_hi[r])
        Wp_lo += bl - (r - 1) * ch
        Wp_hi += bh - (r - 1) * cl
        dl, dh = iv_mul_v1(Tpp_lo[r], Tpp_hi[r], pw_lo[r - 1], pw_hi[r - 1])
        el, eh = iv_mul_v1(Tp_lo[r], Tp_hi[r], pw_lo[r], pw_hi[r])
        fl, fh = iv_mul_v1(T_lo[r], T_hi[r], pw_lo[r + 1], pw_hi[r + 1])
        Wpp_lo += dl - 2 * (r - 1) * eh + (r - 1) * r * fl
        Wpp_hi += dh - 2 * (r - 1) * el + (r - 1) * r * fh
    return W_lo, W_hi, Wp_lo, Wp_hi, Wpp_lo, Wpp_hi


def eval_G_jet2_v1(c_piece, scale_bits, g_num, t_num, t_den):
    u_num = t_den - t_num
    num_g = 0
    for j in range(8):
        num_g += math.comb(7, j) * c_piece[j] * (t_num ** j) * (u_num ** (7 - j))
    den_g = (t_den ** 7) << scale_bits
    g_lo = div_floor_v1(num_g * Q, den_g)

    num_gp = 0
    for j in range(7):
        num_gp += math.comb(6, j) * (c_piece[j + 1] - c_piece[j]) * (t_num ** j) * (u_num ** (6 - j))
    num_gp *= 56
    den_gp = g_num * (t_den ** 6) * (1 << scale_bits)
    gp_lo = div_floor_v1(num_gp * Q, den_gp)
    gp_hi = div_ceil_v1(num_gp * Q, den_gp)

    num_gpp = 0
    for j in range(6):
        d2 = c_piece[j + 2] - 2 * c_piece[j + 1] + c_piece[j]
        num_gpp += math.comb(5, j) * d2 * (t_num ** j) * (u_num ** (5 - j))
    num_gpp *= 42 * 64
    den_gpp = g_num * g_num * (t_den ** 5) * (1 << scale_bits)
    gpp_lo = div_floor_v1(num_gpp * Q, den_gpp)
    return g_lo, gp_lo, gp_hi, gpp_lo


def worker_u_piece_v1(args):
    (k, c_piece, scale_bits, g_num, xk_num, knots_num, J_scaled_q,
     lam_num, lam_den, r_lo, r_hi, half_pi_lo, half_pi_hi, M3_q) = args
    stack = [(i, 3) for i in range(7, -1, -1)]
    checked = 0
    while stack:
        idx, depth = stack.pop()
        if depth > 22:
            return (False, k, "Max depth exceeded in u-piece")
        t_num = 2 * idx + 1
        t_den = 1 << (depth + 1)
        g_lo, gp_lo, gp_hi, gpp_lo = eval_G_jet2_v1(c_piece, scale_bits, g_num, t_num, t_den)
        u_num = xk_num * t_den + g_num * t_num
        u_den = 8 * t_den
        w_q = div_floor_v1(lam_num * u_num * Q, lam_den * u_den)
        H_lo, H_hi, Hp_lo, Hp_hi, Hpp_lo, Hpp_hi = eval_H_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi)
        hp_abs = max(abs(Hp_lo), abs(Hp_hi))
        hpp_abs = max(abs(Hpp_lo), abs(Hpp_hi))
        H_lo -= div_ceil_v1(hp_abs, Q) + 2
        Hp_lo -= div_ceil_v1(hpp_abs, Q) + 2
        Hp_hi += div_ceil_v1(hpp_abs, Q) + 2
        # Account for 1 ULP w_q rounding in Hpp via M3_q
        Hpp_lo -= div_ceil_v1(M3_q, Q) + 2

        rH_lo, _ = iv_mul_v1(r_lo, r_hi, H_lo, H_hi)
        F_lo = g_lo + rH_lo
        rHp_lo, rHp_hi = iv_mul_v1(r_lo, r_hi, Hp_lo, Hp_hi)
        Fp_lo = gp_lo + div_floor_v1(rHp_lo * lam_num, lam_den)
        Fp_hi = gp_hi + div_ceil_v1(rHp_hi * lam_num, lam_den)
        Fp_abs = max(abs(Fp_lo), abs(Fp_hi))
        rHpp_lo, _ = iv_mul_v1(r_lo, r_hi, Hpp_lo, Hpp_hi)
        Fpp_lo = gpp_lo + div_floor_v1(rHpp_lo * lam_num * lam_num, lam_den * lam_den)

        h_num = g_num
        h_den = 8 * t_den
        qmin = quad_min_lb_v1(Fp_abs, Fpp_lo, h_num, h_den)
        cub_err = div_ceil_v1(M3_q * (h_num ** 3), 6 * (h_den ** 3))
        if F_lo + qmin - cub_err > 0:
            checked += 1
        else:
            stack.append((2 * idx + 1, depth + 1))
            stack.append((2 * idx, depth + 1))
    return (True, k, checked)


def worker_w_block_v1(args):
    (blk_id, w_a_num, w_b_num, w_den, knots_num, J_scaled_q,
     half_pi_lo, half_pi_hi, J_norms_q) = args
    stack = [(w_a_num, w_b_num, w_den, 0)]
    checked = 0
    while stack:
        a, b, den, depth = stack.pop()
        if depth > 22:
            return (False, blk_id, "Max depth exceeded in w-block")
        mid_num = a + b
        mid_den = 2 * den
        w_q = div_floor_v1(mid_num * Q, mid_den)
        W_lo, W_hi, Wp_lo, Wp_hi, Wpp_lo, Wpp_hi = eval_W_jet2_v1(w_q, knots_num, J_scaled_q, half_pi_lo, half_pi_hi)
        w_min_int = a // den
        M3_w = J_norms_q[1][3]
        w_pow = w_min_int
        for r in range(2, 8):
            m0, m1, m2, m3 = J_norms_q[r]
            M3_w += div_ceil_v1(m3, w_pow)
            M3_w += div_ceil_v1(3 * (r - 1) * m2, w_pow * w_min_int)
            M3_w += div_ceil_v1(3 * (r - 1) * r * m1, w_pow * w_min_int * w_min_int)
            M3_w += div_ceil_v1((r - 1) * r * (r + 1) * m0, w_pow * w_min_int * w_min_int * w_min_int)
            w_pow *= w_min_int
        wp_abs = max(abs(Wp_lo), abs(Wp_hi))
        wpp_abs = max(abs(Wpp_lo), abs(Wpp_hi))
        W_lo -= div_ceil_v1(wp_abs, Q) + 2
        Wp_abs = wp_abs + div_ceil_v1(wpp_abs, Q) + 2
        Wpp_lo -= div_ceil_v1(M3_w, Q) + 2

        h_num = b - a
        h_den = 2 * den
        qmin = quad_min_lb_v1(Wp_abs, Wpp_lo, h_num, h_den)
        cub_err = div_ceil_v1(M3_w * (h_num ** 3), 6 * (h_den ** 3))
        if W_lo + qmin - cub_err > 0:
            checked += 1
        else:
            stack.append((mid_num, 2 * b, mid_den, depth + 1))
            stack.append((2 * a, mid_num, mid_den, depth + 1))
    return (True, blk_id, checked)


def verify_periodic_tail_v1(W_tail, knots_num, J_scaled_q, half_pi_lo, half_pi_hi, J_norms_q, rem4_q):
    end_q = 32 * half_pi_hi + 16
    W2 = W_tail * W_tail
    M3_tail = J_norms_q[1][3] + div_ceil_v1(J_norms_q[2][3], W_tail) + div_ceil_v1(J_norms_q[3][3], W2)
    n_init = 256
    stack = []
    for i in range(n_init - 1, -1, -1):
        a = (end_q * i) // n_init
        b = (end_q * (i + 1)) // n_init + 1
        stack.append((a, b, 0))
    checked = 0
    while stack:
        a, b, depth = stack.pop()
        if depth > 20:
            die_v1("Max depth exceeded in periodic tail check")
        mid = (a + b) >> 1
        rad = b - mid
        T_lo, T_hi, Tp_lo, Tp_hi, Tpp_lo, Tpp_hi = eval_T_jet2_v1(mid, knots_num, J_scaled_q, half_pi_lo, half_pi_hi)
        ok_all = True
        for s3 in (-1, 1):
            for s4 in (-1, 1):
                val_lo = T_lo[1] + (div_floor_v1(T_lo[2], W_tail) if s3 > 0 else div_floor_v1(-T_hi[2], W_tail)) + (div_floor_v1(T_lo[3], W2) if s4 > 0 else div_floor_v1(-T_hi[3], W2))
                dp_lo = Tp_lo[1] + (div_floor_v1(Tp_lo[2], W_tail) if s3 > 0 else div_floor_v1(-Tp_hi[2], W_tail)) + (div_floor_v1(Tp_lo[3], W2) if s4 > 0 else div_floor_v1(-Tp_hi[3], W2))
                dp_hi = Tp_hi[1] + (div_ceil_v1(Tp_hi[2], W_tail) if s3 > 0 else div_ceil_v1(-Tp_lo[2], W_tail)) + (div_ceil_v1(Tp_hi[3], W2) if s4 > 0 else div_ceil_v1(-Tp_lo[3], W2))
                dpp_lo = Tpp_lo[1] + (div_floor_v1(Tpp_lo[2], W_tail) if s3 > 0 else div_floor_v1(-Tpp_hi[2], W_tail)) + (div_floor_v1(Tpp_lo[3], W2) if s4 > 0 else div_floor_v1(-Tpp_hi[3], W2))
                qmin = quad_min_lb_v1(max(abs(dp_lo), abs(dp_hi)), dpp_lo, rad, Q)
                cub_err = div_ceil_v1(M3_tail * (rad ** 3), 6 * (Q ** 3))
                if val_lo + qmin - cub_err - rem4_q <= 0:
                    ok_all = False
                    break
            if not ok_all:
                break
        if ok_all:
            checked += 1
        else:
            stack.append((mid, b, depth + 1))
            stack.append((a, mid, depth + 1))
    return checked


def main():
    if len(sys.argv) < 2:
        die_v1("Usage: python3 verify_c93a_v1.py <cert.json> [--serial]")
    cert_path = sys.argv[1]
    serial = "--serial" in sys.argv[2:]
    data, sha = load_cert_v1(cert_path)

    L_int = data["L_int"]
    M = 4 * L_int
    gaps_num = data["gaps_num"]
    lam_num = data["lam_num"]
    lam_den = data["lam_den"]
    ub_num = data["ub_num"]
    ub_den = data["ub_den"]
    W_tail = data["W_tail"]
    scale_bits = data["scale_bits"]
    coef = data["coef"]

    knots_num = [0]
    for gn in gaps_num:
        knots_num.append(knots_num[-1] + gn)

    # STAGE 1
    J_int = build_exact_jumps_v1(L_int, coef)
    for m in range(1, M):
        if m % 4 != 0:
            if J_int[1][m] != 0 or J_int[2][m] != 0:
                die_v1("Non-zero J1 or J2 at non-integer knot m=" + str(m))

    pi_lo, pi_hi = pi_enclosure_v1()
    half_pi_lo = pi_lo >> 1
    half_pi_hi = (pi_hi + 1) >> 1
    if not (lam_num * Q * ub_den < 2 * pi_lo * lam_den * ub_num):
        die_v1("Claimed upper bound does not strictly exceed lam/(2*pi)")

    r2_lo_q2 = div_floor_v1(lam_num * Q * Q * Q, 2 * pi_hi * lam_den)
    r2_hi_q2 = div_ceil_v1(lam_num * Q * Q * Q, 2 * pi_lo * lam_den)
    r_lo = math.isqrt(r2_lo_q2)
    r_hi = math.isqrt(r2_hi_q2) + 1

    # STAGE 2
    C_full = coef + [0]
    h0_num = 0
    for k in range(M):
        s_piece = 0
        for j in range(8):
            s_piece += C_full[7 * k + j]
        h0_num += gaps_num[k] * s_piece
    g0_hi = div_ceil_v1(coef[0] * Q, 1 << scale_bits)
    h0_lo = div_floor_v1(h0_num * Q, 32 << scale_bits)
    h0_hi = div_ceil_v1(h0_num * Q, 32 << scale_bits)
    _, rH0_hi = iv_mul_v1(r_lo, r_hi, h0_lo, h0_hi)
    if g0_hi + rH0_hi >= 0:
        die_v1("Origin negativity failed: f(0)_hi >= 0")

    J_scaled_q = [[] for _ in range(8)]
    J_norms_q = [[0, 0, 0, 0] for _ in range(8)]
    for r in range(1, 8):
        sgn = (1 if ((r - 1) // 2) % 2 == 0 else -1) if (r % 2 == 1) else (1 if (r // 2) % 2 == 0 else -1)
        den_r = (3 ** r) << scale_bits
        m0 = m1 = m2 = m3 = 0
        for m in range(M + 1):
            jv = J_int[r][m]
            if jv == 0 or (r % 2 == 0 and m == 0):
                continue
            num_v = 2 * sgn * jv * Q
            v_lo = div_floor_v1(num_v, den_r)
            v_hi = div_ceil_v1(num_v, den_r)
            J_scaled_q[r].append((m, v_lo, v_hi))
            va = max(abs(v_lo), abs(v_hi))
            kn = knots_num[m]
            m0 += va
            m1 += div_ceil_v1(va * kn, 8)
            m2 += div_ceil_v1(va * kn * kn, 64)
            m3 += div_ceil_v1(va * kn * kn * kn, 512)
        J_norms_q[r] = [m0, m1, m2, m3]

    # Global bound on |H'''(w)| <= 2 * sum_k (g_num/8) * (x_{k+1}/8)^3 * max_j |c_{7k+j}|
    mh3_num = 0
    for k in range(M):
        mx = max(abs(C_full[7 * k + j]) for j in range(8))
        xh = knots_num[k + 1]
        mh3_num += 2 * gaps_num[k] * xh * xh * xh * mx
    M_H3_q = div_ceil_v1(mh3_num * Q, 4096 << scale_bits)
    r_lam3_MH3_q = div_ceil_v1(r_hi * (lam_num ** 3) * M_H3_q, Q * (lam_den ** 3))

    # STAGE 3
    u_tasks = []
    for k in range(4, M):
        c_piece = C_full[7 * k:7 * k + 8]
        mx3 = max(abs(c_piece[j + 3] - 3 * c_piece[j + 2] + 3 * c_piece[j + 1] - c_piece[j]) for j in range(5))
        M_G3_k = div_ceil_v1(210 * 512 * mx3 * Q, (gaps_num[k] ** 3) << scale_bits)
        u_tasks.append((
            k, c_piece, scale_bits, gaps_num[k], knots_num[k], knots_num, J_scaled_q,
            lam_num, lam_den, r_lo, r_hi, half_pi_lo, half_pi_hi, M_G3_k + r_lam3_MH3_q,
        ))
    u_panels = 0
    if serial:
        u_results = [worker_u_piece_v1(t) for t in u_tasks]
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 1)) as ex:
            u_results = list(ex.map(worker_u_piece_v1, u_tasks))
    for res in u_results:
        if not res[0]:
            die_v1("Stage 3 failed on piece " + str(res[1]) + ": " + str(res[2]))
        u_panels += res[2]

    # STAGE 4
    w_den = 100
    w_start_num = (lam_num * L_int * w_den) // lam_den
    w_end_num = W_tail * w_den
    n_blks = 64
    w_tasks = []
    for b in range(n_blks):
        a_n = w_start_num + ((w_end_num - w_start_num) * b) // n_blks
        b_n = w_start_num + ((w_end_num - w_start_num) * (b + 1)) // n_blks
        w_tasks.append((b, a_n, b_n, w_den, knots_num, J_scaled_q, half_pi_lo, half_pi_hi, J_norms_q))
    w_panels = 0
    if serial:
        w_results = [worker_w_block_v1(t) for t in w_tasks]
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 1)) as ex:
            w_results = list(ex.map(worker_w_block_v1, w_tasks))
    for res in w_results:
        if not res[0]:
            die_v1("Stage 4 failed on block " + str(res[1]) + ": " + str(res[2]))
        w_panels += res[2]

    # STAGE 5
    rem4_q = 0
    w_pow = W_tail ** 3
    for r in range(4, 8):
        rem4_q += div_ceil_v1(J_norms_q[r][0], w_pow)
        w_pow *= W_tail
    tail_panels = verify_periodic_tail_v1(
        W_tail, knots_num, J_scaled_q, half_pi_lo, half_pi_hi, J_norms_q, rem4_q
    )

    print(
        "[V1] ALL 5 STAGES PASS: sha256=" + sha[:16]
        + "... L=" + str(L_int)
        + " u_panels=" + str(u_panels)
        + " w_panels=" + str(w_panels)
        + " tail_panels=" + str(tail_panels)
        + " C_93<" + str(ub_num) + "/" + str(ub_den)
    )


if __name__ == "__main__":
    main()
