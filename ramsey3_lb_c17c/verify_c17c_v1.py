#!/usr/bin/env python3
"""
Verifier V1 (Exact Fraction Interval Arithmetic) for C_17c & C_89f lower bounds
via Bartlett QR Gaussian random graph backward induction.

Strict constraints:
  - Pure Python 3 stdlib only (no third-party libs)
  - Zero float literals, zero float() calls, zero ast.Div ('/'), zero assert
  - Bans math, decimal, numpy, scipy
  - Uses fractions.Fraction outward-rounded intervals [lo, hi]
  - Algorithms: Machin pi, Newton isqrt, alternating Taylor exp & Phi, atanh log
"""

import json
import sys
from fractions import Fraction


def v1_fail(msg):
    sys.stderr.write("V1 FAIL: " + msg + "\n")
    sys.exit(1)


def v1_strict_pairs_hook(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            v1_fail("duplicate JSON key: " + str(k))
        out[k] = v
    return out


def v1_reject_float(s):
    v1_fail("float literal forbidden in certificate JSON: " + str(s))


def v1_reject_const(s):
    v1_fail("non-finite JSON constant forbidden: " + str(s))


def v1_parse_rat(val, label):
    if not isinstance(val, str) or not val:
        v1_fail(label + " must be a non-empty rational string")
    if " " in val or "\t" in val or "\n" in val or "\r" in val:
        v1_fail(label + " contains whitespace: " + val)
    parts = val.split("/")
    if len(parts) == 1:
        num_s, den_s = parts[0], "1"
    elif len(parts) == 2:
        num_s, den_s = parts[0], parts[1]
    else:
        v1_fail(label + " invalid rational syntax: " + val)
    if not num_s or not den_s:
        v1_fail(label + " empty numerator/denominator: " + val)
    sign_ok = num_s[1:] if num_s[0] == "-" else num_s
    if not sign_ok or not sign_ok.isdigit() or not den_s.isdigit():
        v1_fail(label + " non-integer rational components: " + val)
    num = int(num_s)
    den = int(den_s)
    if den <= 0:
        v1_fail(label + " denominator must be positive: " + val)
    return Fraction(num, den)


def v1_isqrt_newton(n):
    if n < 0:
        v1_fail("isqrt negative input")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v1_round_down(q, bits):
    shift = 1 << bits
    num = q.numerator * shift
    den = q.denominator
    return Fraction(num // den, shift)


def v1_round_up(q, bits):
    shift = 1 << bits
    num = q.numerator * shift
    den = q.denominator
    return Fraction(-((-num) // den), shift)


def v1_iv_trim(iv, bits=160):
    lo, hi = iv
    if lo > hi:
        v1_fail("inverted interval encountered")
    return (v1_round_down(lo, bits), v1_round_up(hi, bits))


def v1_iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v1_iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def v1_iv_neg(a):
    return (-a[1], -a[0])


def v1_iv_mul(a, b, bits=160):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4)
    hi = max(p1, p2, p3, p4)
    return v1_iv_trim((lo, hi), bits)


def v1_iv_inv(a, bits=160):
    if a[0] <= 0 and a[1] >= 0:
        v1_fail("division by interval containing zero")
    return v1_iv_trim((Fraction(1, 1) * Fraction(a[1].denominator, a[1].numerator),
                       Fraction(1, 1) * Fraction(a[0].denominator, a[0].numerator)), bits)


def v1_iv_div(a, b, bits=160):
    return v1_iv_mul(a, v1_iv_inv(b, bits), bits)


def v1_sqrt_rat(q, bits=160):
    if q < 0:
        v1_fail("sqrt of negative rational")
    if q == 0:
        return (Fraction(0, 1), Fraction(0, 1))
    shift = 1 << (2 * bits)
    scaled_lo = (q.numerator * shift) // q.denominator
    s_lo = v1_isqrt_newton(scaled_lo)
    scaled_hi = -((-(q.numerator * shift)) // q.denominator)
    s_hi = v1_isqrt_newton(scaled_hi)
    if s_hi * s_hi < scaled_hi:
        s_hi += 1
    denom = 1 << bits
    return (Fraction(s_lo, denom), Fraction(s_hi, denom))


def v1_iv_sqrt(a, bits=160):
    if a[0] < 0:
        v1_fail("interval sqrt of negative value")
    lo = v1_sqrt_rat(a[0], bits)[0]
    hi = v1_sqrt_rat(a[1], bits)[1]
    return (lo, hi)


def v1_atan_inv_int(m, terms):
    m2 = m * m
    p = m
    total = Fraction(0, 1)
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        if k & 1:
            total -= term
        else:
            total += term
        p *= m2
    nxt = Fraction(1, (2 * terms + 1) * p)
    if terms & 1:
        return (total - nxt, total)
    else:
        return (total, total + nxt)


def v1_pi_iv(bits=160):
    a5 = v1_atan_inv_int(5, 42)
    a239 = v1_atan_inv_int(239, 16)
    p1 = (16 * a5[0], 16 * a5[1])
    p2 = (4 * a239[0], 4 * a239[1])
    return v1_iv_trim(v1_iv_sub(p1, p2), bits)


def v1_exp_neg_small_rat(x, bits=160):
    if x < 0 or x > 1:
        v1_fail("exp_neg_small_rat out of [0, 1]")
    total = Fraction(0, 1)
    term = Fraction(1, 1)
    n_terms = 44
    for k in range(n_terms):
        if k & 1:
            total -= term
        else:
            total += term
        term = term * x * Fraction(1, k + 1)
    return v1_iv_trim((total, total + term), bits)


def v1_exp_rat(x, bits=160):
    if x == 0:
        return (Fraction(1, 1), Fraction(1, 1))
    neg = x < 0
    ax = -x if neg else x
    s = 0
    while ax > Fraction(1, 2):
        ax = ax * Fraction(1, 2)
        s += 1
    iv = v1_exp_neg_small_rat(ax, bits + s + 16)
    for _ in range(s):
        iv = v1_iv_mul(iv, iv, bits + s + 16)
    if not neg:
        iv = v1_iv_inv(iv, bits + 16)
    return v1_iv_trim(iv, bits)


def v1_iv_exp(a, bits=160):
    lo = v1_exp_rat(a[0], bits)[0]
    hi = v1_exp_rat(a[1], bits)[1]
    return (lo, hi)


def v1_log_rat(x, bits=160):
    if x <= 0:
        v1_fail("log of non-positive rational")
    k2 = 0
    y = x
    while y > Fraction(3, 2):
        y = y * Fraction(1, 2)
        k2 += 1
    while y < Fraction(3, 4):
        y = y * 2
        k2 -= 1

    def atanh_series(u_val):
        u2 = u_val * u_val
        p = u_val
        acc = Fraction(0, 1)
        n_t = 40
        for j in range(n_t):
            acc += p * Fraction(1, 2 * j + 1)
            p *= u2
        ap = -p if p < 0 else p
        one_minus_u2 = Fraction(1, 1) - u2
        tail = ap * Fraction(one_minus_u2.denominator, one_minus_u2.numerator * (2 * n_t + 1))
        if u_val >= 0:
            return (2 * acc, 2 * (acc + tail))
        else:
            return (2 * (acc - tail), 2 * acc)

    num_u = y - Fraction(1, 1)
    den_u = y + Fraction(1, 1)
    u = num_u * Fraction(den_u.denominator, den_u.numerator)
    ly = atanh_series(u)
    if k2 == 0:
        return v1_iv_trim(ly, bits)
    l2 = atanh_series(Fraction(1, 3))
    if k2 > 0:
        shift_iv = (k2 * l2[0], k2 * l2[1])
    else:
        shift_iv = (k2 * l2[1], k2 * l2[0])
    return v1_iv_trim(v1_iv_add(ly, shift_iv), bits)


def v1_iv_log(a, bits=160):
    if a[0] <= 0:
        v1_fail("interval log of non-positive value")
    lo = v1_log_rat(a[0], bits)[0]
    hi = v1_log_rat(a[1], bits)[1]
    return (lo, hi)


def v1_phi_and_cdf_rat(w, sqrt2pi_iv, bits=160):
    w2 = w * w
    half_w2 = w2 * Fraction(1, 2)
    exp_iv = v1_exp_rat(-half_w2, bits + 16)
    phi_iv = v1_iv_div(exp_iv, sqrt2pi_iv, bits)

    n_terms = 90
    if w2 > 16:
        v1_fail("w magnitude exceeds safe series range |w| <= 4")
    gbits = bits + 32
    acc_iv = (Fraction(0, 1), Fraction(0, 1))
    base_iv = (w, w)
    neg_hw2 = (-half_w2, -half_w2)
    for n in range(n_terms):
        inv_2np1 = Fraction(1, 2 * n + 1)
        term_iv = (base_iv[0] * inv_2np1, base_iv[1] * inv_2np1)
        acc_iv = v1_iv_trim(v1_iv_add(acc_iv, term_iv), gbits)
        step_iv = (neg_hw2[0] * Fraction(1, n + 1), neg_hw2[1] * Fraction(1, n + 1))
        base_iv = v1_iv_mul(base_iv, step_iv, gbits)
    inv_last = Fraction(1, 2 * n_terms + 1)
    nxt_iv = (base_iv[0] * inv_last, base_iv[1] * inv_last)
    if w >= 0:
        int_iv = (acc_iv[0], acc_iv[1] + nxt_iv[1])
    else:
        int_iv = (acc_iv[0] + nxt_iv[0], acc_iv[1])
    scaled_iv = v1_iv_div(int_iv, sqrt2pi_iv, bits + 16)
    half = (Fraction(1, 2), Fraction(1, 2))
    cdf_iv = v1_iv_trim(v1_iv_add(half, scaled_iv), bits)
    if cdf_iv[0] <= 0 or cdf_iv[1] >= 1:
        v1_fail("Phi(w) interval out of (0, 1)")
    return phi_iv, cdf_iv


def v1_integral_clique(A_iv, bits=160):
    if A_iv[0] <= 0:
        v1_fail("clique A must be positive")

    def eval_at(A_val):
        if A_val < Fraction(1, 4):
            p = Fraction(1, 1)
            acc = Fraction(0, 1)
            n_t = 60
            for k in range(n_t):
                if k & 1:
                    acc -= p * Fraction(1, k + 3)
                else:
                    acc += p * Fraction(1, k + 3)
                p *= A_val
            nxt = p * Fraction(1, n_t + 3)
            return v1_iv_trim((acc, acc + nxt), bits)
        else:
            l1pA = v1_log_rat(Fraction(1, 1) + A_val, bits + 32)
            poly = A_val * A_val * Fraction(1, 2) - A_val
            num_iv = (l1pA[0] + poly, l1pA[1] + poly)
            A3 = A_val * A_val * A_val
            inv_A3 = Fraction(A3.denominator, A3.numerator)
            return v1_iv_trim((num_iv[0] * inv_A3, num_iv[1] * inv_A3), bits)

    lo = eval_at(A_iv[1])[0]
    hi = eval_at(A_iv[0])[1]
    return (lo, hi)


def v1_integral_ind_scaled(th, rate_iv, bits=160):
    if th == 0:
        return (Fraction(0, 1), Fraction(0, 1))
    if rate_iv[0] <= 0:
        v1_fail("ind rate must be positive")
    A_hi = rate_iv[1] * th
    if A_hi >= Fraction(1, 1):
        v1_fail("Hubbard-Stratonovich convergence condition rate * theta < 1 violated")
    th3 = th * th * th

    def eval_at(r_val):
        A = r_val * th
        if A <= Fraction(1, 2):
            gbits = bits + 32
            p_iv = (Fraction(1, 1), Fraction(1, 1))
            A_pt = (A, A)
            acc_iv = (Fraction(0, 1), Fraction(0, 1))
            n_t = 120
            for k in range(n_t):
                inv_kp3 = Fraction(1, k + 3)
                acc_iv = v1_iv_trim(v1_iv_add(acc_iv, (p_iv[0] * inv_kp3, p_iv[1] * inv_kp3)), gbits)
                p_iv = v1_iv_mul(p_iv, A_pt, gbits)
            one_m_A = Fraction(1, 1) - A
            tail = p_iv[1] * Fraction(one_m_A.denominator, one_m_A.numerator * (n_t + 3))
            return v1_iv_trim((th3 * acc_iv[0], th3 * (acc_iv[1] + tail)), bits)
        else:
            l1mA = v1_log_rat(Fraction(1, 1) - A, bits + 32)
            poly = -A * A * Fraction(1, 2) - A
            num_iv = (poly - l1mA[1], poly - l1mA[0])
            r3 = r_val * r_val * r_val
            inv_r3 = Fraction(r3.denominator, r3.numerator)
            return v1_iv_trim((num_iv[0] * inv_r3, num_iv[1] * inv_r3), bits)

    lo = eval_at(rate_iv[0])[0]
    hi = eval_at(rate_iv[1])[1]
    return (lo, hi)


def main():
    if len(sys.argv) != 2:
        v1_fail("usage: verify_c17c_v1.py <cert.json>")
    path = sys.argv[1]
    try:
        with open(path, "r", encoding="utf-8") as fh:
            data = json.load(
                fh,
                object_pairs_hook=v1_strict_pairs_hook,
                parse_float=v1_reject_float,
                parse_constant=v1_reject_const,
            )
    except Exception as exc:
        v1_fail("failed to load JSON: " + str(exc))

    if not isinstance(data, dict):
        v1_fail("certificate root must be a JSON object")

    req_keys = {
        "schema_version", "description", "target_alpha", "target_c17c",
        "target_c89f", "tau", "D", "w_c", "intervals",
    }
    if set(data.keys()) != req_keys:
        v1_fail("unexpected or missing top-level keys")
    if data["schema_version"] != "c17c_bartlett_gaussian_v1":
        v1_fail("unsupported schema_version")

    target_alpha = v1_parse_rat(data["target_alpha"], "target_alpha")
    target_c17c = v1_parse_rat(data["target_c17c"], "target_c17c")
    target_c89f = v1_parse_rat(data["target_c89f"], "target_c89f")
    tau = v1_parse_rat(data["tau"], "tau")
    D = v1_parse_rat(data["D"], "D")
    w_c = v1_parse_rat(data["w_c"], "w_c")

    if D <= 0:
        v1_fail("D must be strictly positive")

    intervals = data["intervals"]
    if not isinstance(intervals, list) or len(intervals) < 1:
        v1_fail("intervals must be a non-empty list")

    bits = 160
    pi_iv = v1_pi_iv(bits)
    two_pi_iv = (2 * pi_iv[0], 2 * pi_iv[1])
    sqrt2pi_iv = v1_iv_sqrt(two_pi_iv, bits)

    phi_c_iv, cdf_c_iv = v1_phi_and_cdf_rat(w_c, sqrt2pi_iv, bits)
    lam_c_iv = v1_iv_div(phi_c_iv, cdf_c_iv, bits)
    log_cdf_c_iv = v1_iv_log(cdf_c_iv, bits)
    diff_c = -tau - w_c
    if diff_c >= 0:
        lin_c_iv = (lam_c_iv[0] * diff_c, lam_c_iv[1] * diff_c)
    else:
        lin_c_iv = (lam_c_iv[1] * diff_c, lam_c_iv[0] * diff_c)
    T_c_iv = v1_iv_add(log_cdf_c_iv, lin_c_iv)
    inv_D = Fraction(D.denominator, D.numerator)
    A_c_iv = (lam_c_iv[0] * inv_D, lam_c_iv[1] * inv_D)
    I_c_iv = v1_integral_clique(A_c_iv, bits)
    lam_c2_iv = v1_iv_mul(lam_c_iv, lam_c_iv, bits)
    lam_c3_iv = v1_iv_mul(lam_c2_iv, lam_c_iv, bits)
    half_inv_D = inv_D * Fraction(1, 2)
    saving_c_iv = v1_iv_mul((lam_c3_iv[0] * half_inv_D, lam_c3_iv[1] * half_inv_D), I_c_iv, bits)
    m_c_iv = v1_iv_add((-T_c_iv[1] * Fraction(1, 2), -T_c_iv[0] * Fraction(1, 2)), saving_c_iv)
    m_c_lo = m_c_iv[0]
    if m_c_lo <= 0:
        v1_fail("certified m_c_lo must be strictly positive")

    prev_hi = Fraction(0, 1)
    global_alpha_lo = None
    for idx, entry in enumerate(intervals):
        if not isinstance(entry, dict) or set(entry.keys()) != {"theta_lo", "theta_hi", "w_I"}:
            v1_fail("invalid interval entry at index " + str(idx))
        th0 = v1_parse_rat(entry["theta_lo"], "theta_lo")
        th1 = v1_parse_rat(entry["theta_hi"], "theta_hi")
        w_I = v1_parse_rat(entry["w_I"], "w_I")
        if th0 != prev_hi:
            v1_fail("partition gap or overlap at index " + str(idx))
        if th1 <= th0 or th1 > Fraction(1, 1):
            v1_fail("invalid interval endpoints at index " + str(idx))
        prev_hi = th1

        phi_i_iv, cdf_i_iv = v1_phi_and_cdf_rat(w_I, sqrt2pi_iv, bits)
        lam_i_iv = v1_iv_div(phi_i_iv, cdf_i_iv, bits)
        rate_iv = (lam_i_iv[0] * inv_D, lam_i_iv[1] * inv_D)
        if rate_iv[1] * th1 >= Fraction(1, 1):
            v1_fail("Hubbard-Stratonovich condition violated at interval " + str(idx))

        log_cdf_i_iv = v1_iv_log(cdf_i_iv, bits)
        diff_i = tau - w_I
        if diff_i >= 0:
            lin_i_iv = (lam_i_iv[0] * diff_i, lam_i_iv[1] * diff_i)
        else:
            lin_i_iv = (lam_i_iv[1] * diff_i, lam_i_iv[0] * diff_i)
        T_i_iv = v1_iv_add(log_cdf_i_iv, lin_i_iv)
        if T_i_iv[1] >= 0:
            v1_fail("T_I must be strictly negative at interval " + str(idx))
        a_lo = -T_i_iv[1] * Fraction(1, 2)

        lam_i2_iv = v1_iv_mul(lam_i_iv, lam_i_iv, bits)
        lam_i3_iv = v1_iv_mul(lam_i2_iv, lam_i_iv, bits)
        pref_hi = lam_i3_iv[1] * half_inv_D

        J0_iv = v1_integral_ind_scaled(th0, rate_iv, bits)
        J1_iv = v1_integral_ind_scaled(th1, rate_iv, bits)
        h0_lo = -pref_hi * J0_iv[1]
        h1_lo = -pref_hi * J1_iv[1]

        dth = th1 - th0
        inv_dth = Fraction(dth.denominator, dth.numerator)
        slope = (h1_lo - h0_lo) * inv_dth
        b_coef = -m_c_lo + slope
        c_coef = m_c_lo + h0_lo - slope * th0

        two_a = 2 * a_lo
        th_star = (-b_coef) * Fraction(two_a.denominator, two_a.numerator)
        if th_star < th0:
            th_star = th0
        elif th_star > th1:
            th_star = th1
        q_min = a_lo * th_star * th_star + b_coef * th_star + c_coef
        if q_min <= target_alpha:
            v1_fail("interval " + str(idx) + " failed target_alpha")
        if global_alpha_lo is None or q_min < global_alpha_lo:
            global_alpha_lo = q_min

    if prev_hi != Fraction(1, 1):
        v1_fail("partition does not cover [0, 1] completely")

    sqrt2_lo = v1_sqrt_rat(Fraction(2, 1), bits)[0]
    exp_alpha_lo = v1_exp_rat(global_alpha_lo, bits)[0]
    c17c_lo = sqrt2_lo * exp_alpha_lo
    if c17c_lo <= target_c17c:
        v1_fail("certified C_17c lower bound does not strictly exceed target_c17c")

    log2_lo = v1_log_rat(Fraction(2, 1), bits)[0]
    c89f_lo = log2_lo * Fraction(1, 2) + global_alpha_lo
    if c89f_lo <= target_c89f:
        v1_fail("certified C_89f lower bound does not strictly exceed target_c89f")

    scale12 = 10 ** 12
    print("V1 PASS")
    print("  intervals_checked :", len(intervals))
    print("  m_c_lo (1e-12)    :", (m_c_lo.numerator * scale12) // m_c_lo.denominator)
    print("  alpha_lo (1e-12)  :", (global_alpha_lo.numerator * scale12) // global_alpha_lo.denominator)
    print("  C_17c_lo (1e-12)  :", (c17c_lo.numerator * scale12) // c17c_lo.denominator)
    print("  C_89f_lo (1e-12)  :", (c89f_lo.numerator * scale12) // c89f_lo.denominator)


if __name__ == "__main__":
    main()
