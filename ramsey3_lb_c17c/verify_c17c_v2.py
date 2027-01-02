#!/usr/bin/env python3
"""
Verifier V2 (Pure Integer Fixed-Point 2^160 Interval Arithmetic) for C_17c & C_89f.

Strict orthogonal constraints:
  - Pure Python 3 stdlib only; bans fractions, math, decimal, ast, re
  - Zero float literals, zero float() calls, zero ast.Div ('/'), zero assert
  - Zero shared helper function names with V1 outside main()
  - Independent algorithms:
      * Stormer 4-term arctan formula for pi
      * Binary-search integer square root
      * Positive-term Taylor series + repeated squaring for exp
      * Binary range reduction + alternating Mercator series for log
      * Positive-term Hermite series Phi(w) = 1/2 + phi(w) * sum w^(2n+1)/(2n+1)!!
"""

import json
import sys

BITS = 160
ONE = 1 << BITS


def die(msg):
    sys.stderr.write("V2 FAIL: " + msg + "\n")
    sys.exit(1)


def strict_json_hook(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            die("duplicate key: " + str(k))
        d[k] = v
    return d


def ban_float(tok):
    die("float forbidden: " + str(tok))


def ban_const(tok):
    die("non-finite constant forbidden: " + str(tok))


def parse_pair(val, tag):
    if not isinstance(val, str) or not val:
        die(tag + " must be rational string")
    for ch in (" ", "\t", "\n", "\r"):
        if ch in val:
            die(tag + " has whitespace")
    parts = val.split("/")
    if len(parts) == 1:
        ns, ds = parts[0], "1"
    elif len(parts) == 2:
        ns, ds = parts[0], parts[1]
    else:
        die(tag + " bad rational")
    if not ns or not ds:
        die(tag + " empty part")
    body = ns[1:] if ns[0] == "-" else ns
    if not body or not body.isdigit() or not ds.isdigit():
        die(tag + " non-digit")
    n = int(ns)
    d = int(ds)
    if d <= 0:
        die(tag + " non-positive denominator")
    return (n, d)


def floor_div(a, b):
    if b <= 0:
        die("floor_div non-positive denominator")
    return a // b


def ceil_div(a, b):
    if b <= 0:
        die("ceil_div non-positive denominator")
    return -((-a) // b)


def pair_to_fp(pair):
    n, d = pair
    num = n << BITS
    return (floor_div(num, d), ceil_div(num, d))


def bin_isqrt(n):
    if n < 0:
        die("bin_isqrt negative")
    if n < 2:
        return n
    lo = 1 << ((n.bit_length() - 1) >> 1)
    hi = 1 << ((n.bit_length() + 1) >> 1)
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid <= n:
            lo = mid
        else:
            hi = mid
    return lo


def fp_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def fp_sub(x, y):
    return (x[0] - y[1], x[1] - y[0])


def fp_neg(x):
    return (-x[1], -x[0])


def fp_mul(x, y):
    p1 = x[0] * y[0]
    p2 = x[0] * y[1]
    p3 = x[1] * y[0]
    p4 = x[1] * y[1]
    lo = floor_div(min(p1, p2, p3, p4), ONE)
    hi = ceil_div(max(p1, p2, p3, p4), ONE)
    return (lo, hi)


def fp_inv(x):
    if x[0] <= 0 and x[1] >= 0:
        die("fp_inv zero")
    num = ONE * ONE
    if x[0] > 0:
        return (floor_div(num, x[1]), ceil_div(num, x[0]))
    return (-ceil_div(num, -x[0]), -floor_div(num, -x[1]))


def fp_div(x, y):
    return fp_mul(x, fp_inv(y))


def fp_sqrt(x):
    if x[0] < 0:
        die("fp_sqrt negative")
    lo = bin_isqrt(x[0] << BITS)
    hi_in = x[1] << BITS
    hi = bin_isqrt(hi_in)
    if hi * hi < hi_in:
        hi += 1
    return (lo, hi)


def stormer_atan_inv(m, terms):
    guard = 32
    scale = 1 << (BITS + guard)
    m2 = m * m
    cur_lo = floor_div(scale, m)
    cur_hi = ceil_div(scale, m)
    acc_lo = 0
    acc_hi = 0
    for k in range(terms):
        d = 2 * k + 1
        t_lo = floor_div(cur_lo, d)
        t_hi = ceil_div(cur_hi, d)
        if k & 1:
            acc_lo -= t_hi
            acc_hi -= t_lo
        else:
            acc_lo += t_lo
            acc_hi += t_hi
        cur_lo = floor_div(cur_lo, m2)
        cur_hi = ceil_div(cur_hi, m2)
    nxt_hi = ceil_div(cur_hi, 2 * terms + 1)
    if terms & 1:
        acc_lo -= nxt_hi
    else:
        acc_hi += nxt_hi
    return (acc_lo >> guard, ceil_div(acc_hi, 1 << guard))


def stormer_pi():
    a1 = stormer_atan_inv(57, 20)
    a2 = stormer_atan_inv(239, 14)
    a3 = stormer_atan_inv(682, 12)
    a4 = stormer_atan_inv(12943, 8)
    s1 = (44 * a1[0], 44 * a1[1])
    s2 = (7 * a2[0], 7 * a2[1])
    s3 = (12 * a3[0], 12 * a3[1])
    s4 = (24 * a4[0], 24 * a4[1])
    tot = fp_add(fp_add(s1, s2), fp_sub(s4, s3))
    return (4 * tot[0], 4 * tot[1])


def fp_exp_pos_scalar(x_int):
    if x_int == 0:
        return (ONE, ONE)
    s = 0
    limit = ONE >> 8
    while (x_int >> s) > limit:
        s += 1
    g = s + 24
    sc = 1 << (BITS + g)
    xs = x_int << 24
    acc_lo = sc
    acc_hi = sc
    t_lo = sc
    t_hi = sc
    n_t = 24
    for k in range(1, n_t + 1):
        t_lo = floor_div(t_lo * xs, sc * k)
        t_hi = ceil_div(t_hi * xs, sc * k)
        acc_lo += t_lo
        acc_hi += t_hi
    rem = ceil_div(2 * t_hi * xs, sc * (n_t + 1))
    acc_hi += rem
    for _ in range(s):
        acc_lo = floor_div(acc_lo * acc_lo, sc)
        acc_hi = ceil_div(acc_hi * acc_hi, sc)
    return (acc_lo >> g, ceil_div(acc_hi, 1 << g))


def fp_exp_scalar(x_int):
    if x_int >= 0:
        return fp_exp_pos_scalar(x_int)
    pos = fp_exp_pos_scalar(-x_int)
    return fp_inv(pos)


def fp_exp(iv):
    return (fp_exp_scalar(iv[0])[0], fp_exp_scalar(iv[1])[1])


def fp_mercator_log1p(y_int):
    guard = 24
    sc = 1 << (BITS + guard)
    ys = y_int << guard
    n_t = 140
    if ys == 0:
        return (0, 0)
    if ys > 0:
        p_lo = ys
        p_hi = ys
        acc_lo = 0
        acc_hi = 0
        for k in range(1, n_t + 1):
            t_lo = floor_div(p_lo, k)
            t_hi = ceil_div(p_hi, k)
            if k & 1:
                acc_lo += t_lo
                acc_hi += t_hi
            else:
                acc_lo -= t_hi
                acc_hi -= t_lo
            p_lo = floor_div(p_lo * ys, sc)
            p_hi = ceil_div(p_hi * ys, sc)
        rem = ceil_div(p_hi, n_t + 1)
        if n_t & 1:
            acc_lo -= rem
        else:
            acc_hi += rem
        return (acc_lo >> guard, ceil_div(acc_hi, 1 << guard))
    else:
        u = -ys
        p_lo = u
        p_hi = u
        acc_lo = 0
        acc_hi = 0
        for k in range(1, n_t + 1):
            acc_lo += floor_div(p_lo, k)
            acc_hi += ceil_div(p_hi, k)
            p_lo = floor_div(p_lo * u, sc)
            p_hi = ceil_div(p_hi * u, sc)
        denom = (n_t + 1) * (sc - u)
        tail = ceil_div(p_hi * sc, denom)
        acc_hi += tail
        return (-ceil_div(acc_hi, 1 << guard), -(acc_lo >> guard))


def fp_log2_const():
    l_5_4 = fp_mercator_log1p(ONE >> 2)
    l_125_128 = fp_mercator_log1p(-(3 * (ONE >> 7)))
    return fp_sub((3 * l_5_4[0], 3 * l_5_4[1]), l_125_128)


def fp_log_scalar(x_int, log2_iv):
    if x_int <= 0:
        die("fp_log_scalar non-positive")
    k2 = 0
    z_lo = x_int
    z_hi = x_int
    hi_lim = floor_div(4 * ONE, 3)
    lo_lim = (3 * ONE) >> 2
    while z_hi > hi_lim:
        z_lo = z_lo >> 1
        z_hi = ceil_div(z_hi, 2)
        k2 += 1
    while z_lo < lo_lim:
        z_lo = z_lo << 1
        z_hi = z_hi << 1
        k2 -= 1
    ly_lo = fp_mercator_log1p(z_lo - ONE)[0]
    ly_hi = fp_mercator_log1p(z_hi - ONE)[1]
    if k2 == 0:
        return (ly_lo, ly_hi)
    if k2 > 0:
        sh = (k2 * log2_iv[0], k2 * log2_iv[1])
    else:
        sh = (k2 * log2_iv[1], k2 * log2_iv[0])
    return fp_add((ly_lo, ly_hi), sh)


def fp_log(iv, log2_iv):
    if iv[0] <= 0:
        die("fp_log non-positive")
    return (fp_log_scalar(iv[0], log2_iv)[0], fp_log_scalar(iv[1], log2_iv)[1])


def hermite_phi_cdf(w_pair, sqrt2pi_iv):
    w_fp = pair_to_fp(w_pair)
    w2_fp = fp_mul(w_fp, w_fp)
    half_w2 = (w2_fp[0] >> 1, ceil_div(w2_fp[1], 2))
    exp_neg = fp_exp(fp_neg(half_w2))
    phi_iv = fp_div(exp_neg, sqrt2pi_iv)

    neg = w_pair[0] < 0
    aw_pair = (-w_pair[0], w_pair[1]) if neg else w_pair
    aw = pair_to_fp(aw_pair)
    aw2 = fp_mul(aw, aw)
    if aw2[1] > (16 * ONE):
        die("|w| > 4 out of Hermite series bound")

    n_t = 90
    t_iv = aw
    acc = (0, 0)
    for n in range(n_t):
        acc = fp_add(acc, t_iv)
        num_iv = fp_mul(t_iv, aw2)
        denom = 2 * n + 3
        t_iv = (floor_div(num_iv[0], denom), ceil_div(num_iv[1], denom))
    ratio_num = aw2[1]
    ratio_den = (2 * n_t + 3) * ONE
    if ratio_num >= ratio_den:
        die("Hermite tail ratio >= 1")
    tail_hi = ceil_div(t_iv[1] * ratio_den, ratio_den - ratio_num)
    sum_iv = (acc[0], acc[1] + tail_hi)
    prod_iv = fp_mul(phi_iv, sum_iv)
    half = (ONE >> 1, ONE >> 1)
    if neg:
        cdf_iv = fp_sub(half, prod_iv)
    else:
        cdf_iv = fp_add(half, prod_iv)
    if cdf_iv[0] <= 0 or cdf_iv[1] >= ONE:
        die("Phi(w) out of (0,1)")
    return phi_iv, cdf_iv


def clique_int_fp(A_iv, log2_iv):
    if A_iv[0] <= 0:
        die("A_c <= 0")

    def eval_scalar(a_int):
        a_iv = (a_int, a_int)
        if a_int < (ONE >> 2):
            p_iv = (ONE, ONE)
            acc = (0, 0)
            n_t = 60
            for k in range(n_t):
                d = k + 3
                t = (floor_div(p_iv[0], d), ceil_div(p_iv[1], d))
                if k & 1:
                    acc = fp_sub(acc, t)
                else:
                    acc = fp_add(acc, t)
                p_iv = fp_mul(p_iv, a_iv)
            nxt_hi = ceil_div(p_iv[1], n_t + 3)
            return (acc[0], acc[1] + nxt_hi)
        else:
            l1pa = fp_log((ONE + a_int, ONE + a_int), log2_iv)
            a2 = fp_mul(a_iv, a_iv)
            half_a2 = (a2[0] >> 1, ceil_div(a2[1], 2))
            num = fp_add(fp_sub(half_a2, a_iv), l1pa)
            a3 = fp_mul(a2, a_iv)
            return fp_div(num, a3)

    return (eval_scalar(A_iv[1])[0], eval_scalar(A_iv[0])[1])


def ind_int_fp(th_pair, rate_iv, log2_iv):
    if th_pair[0] == 0:
        return (0, 0)
    if rate_iv[0] <= 0:
        die("rate <= 0")
    th_fp = pair_to_fp(th_pair)
    A_hi_iv = fp_mul(rate_iv, th_fp)
    if A_hi_iv[1] >= ONE:
        die("rate * theta >= 1")
    th2 = fp_mul(th_fp, th_fp)
    th3 = fp_mul(th2, th_fp)

    def eval_scalar(r_int):
        r_iv = (r_int, r_int)
        A_iv = fp_mul(r_iv, th_fp)
        if A_iv[1] <= (ONE >> 1):
            p_iv = (ONE, ONE)
            acc = (0, 0)
            n_t = 120
            for k in range(n_t):
                d = k + 3
                acc = fp_add(acc, (floor_div(p_iv[0], d), ceil_div(p_iv[1], d)))
                p_iv = fp_mul(p_iv, A_iv)
            one_m_A = ONE - A_iv[1]
            tail_hi = ceil_div(p_iv[1] * ONE, one_m_A * (n_t + 3))
            return fp_mul(th3, (acc[0], acc[1] + tail_hi))
        else:
            one_m_A_iv = (ONE - A_iv[1], ONE - A_iv[0])
            l1ma = fp_log(one_m_A_iv, log2_iv)
            A2 = fp_mul(A_iv, A_iv)
            half_A2 = (A2[0] >> 1, ceil_div(A2[1], 2))
            num = fp_sub(fp_neg(fp_add(half_A2, A_iv)), l1ma)
            r3 = fp_mul(fp_mul(r_iv, r_iv), r_iv)
            return fp_div(num, r3)

    return (eval_scalar(rate_iv[0])[0], eval_scalar(rate_iv[1])[1])


def pairs_equal(p1, p2):
    return p1[0] * p2[1] == p2[0] * p1[1]


def pairs_lt(p1, p2):
    return p1[0] * p2[1] < p2[0] * p1[1]


def main():
    if len(sys.argv) != 2:
        die("usage: verify_c17c_v2.py <cert.json>")
    try:
        with open(sys.argv[1], "r", encoding="utf-8") as fh:
            doc = json.load(
                fh,
                object_pairs_hook=strict_json_hook,
                parse_float=ban_float,
                parse_constant=ban_const,
            )
    except Exception as exc:
        die("JSON load failed: " + str(exc))

    if not isinstance(doc, dict):
        die("root must be object")
    expected = {
        "schema_version", "description", "target_alpha", "target_c17c",
        "target_c89f", "tau", "D", "w_c", "intervals",
    }
    if set(doc.keys()) != expected:
        die("keys mismatch")
    if doc["schema_version"] != "c17c_bartlett_gaussian_v1":
        die("bad schema_version")

    t_alpha_p = parse_pair(doc["target_alpha"], "target_alpha")
    t_c17c_p = parse_pair(doc["target_c17c"], "target_c17c")
    t_c89f_p = parse_pair(doc["target_c89f"], "target_c89f")
    tau_p = parse_pair(doc["tau"], "tau")
    D_p = parse_pair(doc["D"], "D")
    wc_p = parse_pair(doc["w_c"], "w_c")

    if D_p[0] <= 0:
        die("D <= 0")
    ivs = doc["intervals"]
    if not isinstance(ivs, list) or len(ivs) < 1:
        die("empty intervals")

    pi_iv = stormer_pi()
    sqrt2pi_iv = fp_sqrt((2 * pi_iv[0], 2 * pi_iv[1]))
    log2_iv = fp_log2_const()
    D_fp = pair_to_fp(D_p)
    inv_D_fp = fp_inv(D_fp)
    tau_fp = pair_to_fp(tau_p)
    wc_fp = pair_to_fp(wc_p)

    phi_c, cdf_c = hermite_phi_cdf(wc_p, sqrt2pi_iv)
    lam_c = fp_div(phi_c, cdf_c)
    log_cdf_c = fp_log(cdf_c, log2_iv)
    diff_c = fp_sub(fp_neg(tau_fp), wc_fp)
    T_c = fp_add(log_cdf_c, fp_mul(lam_c, diff_c))
    A_c = fp_mul(lam_c, inv_D_fp)
    I_c = clique_int_fp(A_c, log2_iv)
    lam_c3 = fp_mul(fp_mul(lam_c, lam_c), lam_c)
    half_inv_D = (inv_D_fp[0] >> 1, ceil_div(inv_D_fp[1], 2))
    sav_c = fp_mul(fp_mul(lam_c3, half_inv_D), I_c)
    neg_half_Tc = (floor_div(-T_c[1], 2), ceil_div(-T_c[0], 2))
    m_c_iv = fp_add(neg_half_Tc, sav_c)
    m_c_lo = m_c_iv[0]
    if m_c_lo <= 0:
        die("m_c_lo <= 0")

    t_alpha_hi = pair_to_fp(t_alpha_p)[1]
    prev_p = (0, 1)
    min_alpha_lo = None

    for idx, item in enumerate(ivs):
        if not isinstance(item, dict) or set(item.keys()) != {"theta_lo", "theta_hi", "w_I"}:
            die("bad interval object " + str(idx))
        th0_p = parse_pair(item["theta_lo"], "theta_lo")
        th1_p = parse_pair(item["theta_hi"], "theta_hi")
        wI_p = parse_pair(item["w_I"], "w_I")
        if not pairs_equal(th0_p, prev_p):
            die("partition discontinuity at " + str(idx))
        if not pairs_lt(th0_p, th1_p) or pairs_lt((1, 1), th1_p):
            die("bad endpoints at " + str(idx))
        prev_p = th1_p

        phi_i, cdf_i = hermite_phi_cdf(wI_p, sqrt2pi_iv)
        lam_i = fp_div(phi_i, cdf_i)
        rate_iv = fp_mul(lam_i, inv_D_fp)
        th1_fp = pair_to_fp(th1_p)
        if fp_mul(rate_iv, th1_fp)[1] >= ONE:
            die("rate * th1 >= 1 at " + str(idx))

        log_cdf_i = fp_log(cdf_i, log2_iv)
        wI_fp = pair_to_fp(wI_p)
        T_i = fp_add(log_cdf_i, fp_mul(lam_i, fp_sub(tau_fp, wI_fp)))
        if T_i[1] >= 0:
            die("T_i >= 0 at " + str(idx))
        a_lo = floor_div(-T_i[1], 2)
        if a_lo <= 0:
            die("a_lo <= 0 at " + str(idx))

        lam_i3 = fp_mul(fp_mul(lam_i, lam_i), lam_i)
        pref_hi = fp_mul(lam_i3, half_inv_D)[1]
        J0 = ind_int_fp(th0_p, rate_iv, log2_iv)
        J1 = ind_int_fp(th1_p, rate_iv, log2_iv)
        h0_lo = -ceil_div(pref_hi * J0[1], ONE)
        h1_lo = -ceil_div(pref_hi * J1[1], ONE)

        th0_fp = pair_to_fp(th0_p)
        dth_exact_p = (th1_p[0] * th0_p[1] - th0_p[0] * th1_p[1], th1_p[1] * th0_p[1])
        dth_fp = pair_to_fp(dth_exact_p)
        a_iv = (a_lo, a_lo)
        mc_iv = (m_c_lo, m_c_lo)
        A_u = fp_mul(a_iv, fp_mul(dth_fp, dth_fp))
        if A_u[0] <= 0:
            die("A_u <= 0")
        B_u = fp_add(
            fp_sub(fp_mul((2 * a_lo, 2 * a_lo), fp_mul(th0_fp, dth_fp)), fp_mul(mc_iv, dth_fp)),
            (h1_lo - h0_lo, h1_lo - h0_lo),
        )
        one_m_th0 = (ONE - th0_fp[1], ONE - th0_fp[0])
        C_u = fp_add(
            fp_add(fp_mul(mc_iv, one_m_th0), fp_mul(a_iv, fp_mul(th0_fp, th0_fp))),
            (h0_lo, h0_lo),
        )
        Au0, Bu0, Cu0 = A_u[0], B_u[0], C_u[0]
        if Bu0 >= 0:
            q_lo = Cu0
        elif Bu0 <= -2 * Au0:
            q_lo = Au0 + Bu0 + Cu0
        else:
            q_lo = Cu0 - ceil_div(Bu0 * Bu0, 4 * Au0)

        if q_lo <= t_alpha_hi:
            die("interval " + str(idx) + " failed target_alpha")
        if min_alpha_lo is None or q_lo < min_alpha_lo:
            min_alpha_lo = q_lo

    if not pairs_equal(prev_p, (1, 1)):
        die("partition does not reach 1")

    sqrt2_lo = fp_sqrt((2 * ONE, 2 * ONE))[0]
    exp_a_lo = fp_exp_scalar(min_alpha_lo)[0]
    c17c_lo = floor_div(sqrt2_lo * exp_a_lo, ONE)
    if c17c_lo <= pair_to_fp(t_c17c_p)[1]:
        die("C_17c lower bound failed")

    c89f_lo = (log2_iv[0] >> 1) + min_alpha_lo
    if c89f_lo <= pair_to_fp(t_c89f_p)[1]:
        die("C_89f lower bound failed")

    sc12 = 10 ** 12
    print("V2 PASS")
    print("  intervals_checked :", len(ivs))
    print("  m_c_lo (1e-12)    :", floor_div(m_c_lo * sc12, ONE))
    print("  alpha_lo (1e-12)  :", floor_div(min_alpha_lo * sc12, ONE))
    print("  C_17c_lo (1e-12)  :", floor_div(c17c_lo * sc12, ONE))
    print("  C_89f_lo (1e-12)  :", floor_div(c89f_lo * sc12, ONE))


if __name__ == "__main__":
    main()
