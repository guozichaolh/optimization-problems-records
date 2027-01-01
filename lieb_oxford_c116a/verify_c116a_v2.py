#!/usr/bin/env python3
"""Independent zero-float pure-stdlib Verifier V2 for the Lieb-Oxford constant C_116a.

Orthogonal architecture (distinct from V1 on every axis):
  - Pure Python 3 stdlib ONLY: hashlib, json, pathlib, sys, time.
    (BANS fractions, bisect, math, numpy, scipy completely!)
  - Custom raw (numerator, denominator) integer rational arithmetic with Euclidean GCD.
  - Base-10 decimal fixed-point arithmetic: DEC_UNIT = 10**20 (and 10**38 for pi / kappa).
  - Stormer-Gauss 3-term pi formula: 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239).
  - Binary-search integer square root and cube root (independent of Newton iteration).
  - Pure-integer de Casteljau midpoint Bernstein subdivision for Lemma 1 variance verification.
  - Independent n = 320 Rogers simplex radial-cap deficit computation.
  - Independent 24576-entry degree-28 Taylor cosine table with custom binary search.
  - Direct row-major (v outer, c inner) outward-rounded row traversal (no prefix-sum diff array).
  - Independent decimal-fixed-point single-pass verification of all spike-box witnesses.
  - Independent Stormer-Gauss cube-root enclosure of (9/10 - delta) * (4*pi/3)^(1/3) < UB.
"""

import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
import time


DEC_UNIT = 10 ** 20
DEC_HI = 10 ** 38


def abort_v2(reason):
    raise RuntimeError("V2 FAIL: " + reason)


def forbid_float_v2(tok):
    raise ValueError("Certificate contains forbidden float token: " + tok)


def forbid_const_v2(tok):
    raise ValueError("Certificate contains forbidden JSON constant: " + tok)


def euclid_gcd_v2(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def q_norm_v2(num, den):
    if den == 0:
        abort_v2("Zero denominator in rational")
    if den < 0:
        num = -num
        den = -den
    if num == 0:
        return (0, 1)
    g = euclid_gcd_v2(num, den)
    return (num // g, den // g)


def q_parse_v2(text):
    if not isinstance(text, str):
        abort_v2("Expected rational string")
    pieces = text.split("/")
    if len(pieces) == 1:
        return (int(pieces[0]), 1)
    if len(pieces) == 2:
        den = int(pieces[1])
        if den <= 0:
            abort_v2("Non-positive denominator: " + text)
        return q_norm_v2(int(pieces[0]), den)
    abort_v2("Invalid rational text: " + text)


def q_add_v2(a, b):
    return q_norm_v2(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def q_sub_v2(a, b):
    return q_norm_v2(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def q_mul_v2(a, b):
    return q_norm_v2(a[0] * b[0], a[1] * b[1])


def q_inv_v2(a):
    if a[0] == 0:
        abort_v2("Inverse of zero rational")
    return q_norm_v2(a[1], a[0])


def q_div_v2(a, b):
    if b[0] == 0:
        abort_v2("Division by zero rational")
    return q_norm_v2(a[0] * b[1], a[1] * b[0])


def q_neg_v2(a):
    return (-a[0], a[1])


def q_pow_v2(a, exp):
    if exp < 0:
        return q_pow_v2(q_inv_v2(a), -exp)
    res = (1, 1)
    base = a
    e = exp
    while e > 0:
        if e & 1:
            res = q_mul_v2(res, base)
        base = q_mul_v2(base, base)
        e >>= 1
    return res


def q_lt_v2(a, b):
    return a[0] * b[1] < b[0] * a[1]


def q_le_v2(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def q_gt_v2(a, b):
    return a[0] * b[1] > b[0] * a[1]


def q_ge_v2(a, b):
    return a[0] * b[1] >= b[0] * a[1]


def q_eq_v2(a, b):
    return a[0] * b[1] == b[0] * a[1]


def q_min_v2(a, b):
    return a if q_le_v2(a, b) else b


def q_max_v2(a, b):
    return a if q_ge_v2(a, b) else b


def q_str_v2(a):
    return str(a[0]) + "/" + str(a[1])


def div_up_v2(num, den):
    if den <= 0:
        abort_v2("Non-positive divisor in div_up_v2")
    return -((-num) // den)


def q_to_dec_lo_v2(q):
    return (q[0] * DEC_UNIT) // q[1]


def q_to_dec_hi_v2(q):
    return div_up_v2(q[0] * DEC_UNIT, q[1])


def dmul_lo_v2(a, b):
    return (a * b) // DEC_UNIT


def dmul_hi_v2(a, b):
    return -((-a * b) // DEC_UNIT)


def ddiv_lo_v2(a, b):
    if b <= 0:
        abort_v2("Non-positive divisor in ddiv_lo_v2")
    return (a * DEC_UNIT) // b


def ddiv_hi_v2(a, b):
    if b <= 0:
        abort_v2("Non-positive divisor in ddiv_hi_v2")
    return -((-(a * DEC_UNIT)) // b)


def isqrt_bsearch_v2(n):
    """Binary-search floor integer square root (independent of Newton)."""
    if n < 0:
        abort_v2("Negative sqrt argument")
    if n < 2:
        return n
    lo = 1
    hi = 1 << ((n.bit_length() + 1) >> 1)
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid <= n:
            lo = mid
        else:
            hi = mid
    return hi if hi * hi <= n else lo


def isqrt_up_v2(n):
    if n <= 0:
        return 0
    r = isqrt_bsearch_v2(n)
    return r if r * r == n else r + 1


def icbrt_bsearch_v2(n):
    """Binary-search floor integer cube root."""
    if n < 0:
        abort_v2("Negative cbrt argument")
    if n < 2:
        return n
    lo = 1
    hi = 1 << ((n.bit_length() + 2) // 3 + 1)
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid * mid <= n:
            lo = mid
        else:
            hi = mid
    return lo


def dsqrt_lo_v2(a):
    if a <= 0:
        return 0
    return isqrt_bsearch_v2(a * DEC_UNIT)


def dsqrt_hi_v2(a):
    if a <= 0:
        return 0
    return isqrt_up_v2(a * DEC_UNIT)


def stormer_pi_bounds_v2():
    """Stormer-Gauss 3-term pi = 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239) at 10**38."""
    def atan_recip(k, n_pairs):
        lo = 0
        hi = 0
        pwr = k
        k2 = k * k
        for j in range(2 * n_pairs):
            d = pwr * (2 * j + 1)
            if j % 2 == 0:
                lo += DEC_HI // d
                hi += div_up_v2(DEC_HI, d)
            else:
                lo -= div_up_v2(DEC_HI, d)
                hi -= DEC_HI // d
            pwr *= k2
        rem = div_up_v2(DEC_HI, pwr * (4 * n_pairs + 1))
        return lo, hi + rem

    l18, h18 = atan_recip(18, 22)
    l57, h57 = atan_recip(57, 16)
    l239, h239 = atan_recip(239, 12)
    pi_lo = 48 * l18 + 32 * l57 - 20 * h239
    pi_hi = 48 * h18 + 32 * h57 - 20 * l239
    if not (3 * DEC_HI < pi_lo < pi_hi < 4 * DEC_HI):
        abort_v2("Stormer-Gauss pi out of range")
    return pi_lo, pi_hi


def check_rogers_kappa_v2(kappa_q, pi_hi):
    """Independent base-10 proof that 6*sqrt(2)*(pi/12 - atan(3 - 2*sqrt(2))) < kappa_q."""
    s2_hi = isqrt_up_v2(2 * DEC_HI * DEC_HI)
    t_lo = 3 * DEC_HI - 2 * s2_hi
    if t_lo <= 0 or t_lo >= DEC_HI:
        abort_v2("Invalid 3 - 2*sqrt(2) bound")
    t2_lo = (t_lo * t_lo) // DEC_HI
    t2_hi = div_up_v2(t_lo * t_lo, DEC_HI)
    p_lo = t_lo
    p_hi = t_lo
    atan_lo = 0
    for k in range(46):
        d = 2 * k + 1
        if k % 2 == 0:
            atan_lo += p_lo // d
        else:
            atan_lo -= div_up_v2(p_hi, d)
        p_lo = (p_lo * t2_lo) // DEC_HI
        p_hi = div_up_v2(p_hi * t2_hi, DEC_HI)
    diff_hi = div_up_v2(pi_hi, 12) - atan_lo
    if diff_hi <= 0:
        abort_v2("Invalid pi/12 - atan bound")
    kappa_hi = div_up_v2(6 * s2_hi * diff_hi, DEC_HI)
    if not (kappa_hi * kappa_q[1] < kappa_q[0] * DEC_HI):
        abort_v2("kappa does not strictly bound Rogers simplex constant")
    return kappa_hi


def binom_v2(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def qp_add_v2(*polys):
    m = 0
    for p in polys:
        if len(p) > m:
            m = len(p)
    out = []
    for i in range(m):
        acc = (0, 1)
        for p in polys:
            if i < len(p):
                acc = q_add_v2(acc, p[i])
        out.append(acc)
    return out


def qp_scale_v2(c, p):
    return [q_mul_v2(c, x) for x in p]


def qp_mul_v2(p, q):
    out = [(0, 1)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a[0] == 0:
            continue
        for j, b in enumerate(q):
            if b[0] == 0:
                continue
            out[i + j] = q_add_v2(out[i + j], q_mul_v2(a, b))
    return out


def qp_mon_v2(c, deg):
    return [(0, 1)] * deg + [c]


def qp_eval_v2(p, x):
    acc = (0, 1)
    for c in reversed(p):
        acc = q_add_v2(q_mul_v2(acc, x), c)
    return acc


def power_to_bernstein_q_v2(p, a, b):
    """Convert power-basis rational polynomial p on [a, b] to Bernstein control points."""
    q = [(0, 1)]
    lin = [a, q_sub_v2(b, a)]
    for c in reversed(p):
        q = qp_add_v2(qp_mul_v2(q, lin), [c])
    deg = len(p) - 1
    ctrl = []
    for j in range(deg + 1):
        s = (0, 1)
        for k in range(j + 1):
            w = q_norm_v2(binom_v2(j, k), binom_v2(deg, k))
            s = q_add_v2(s, q_mul_v2(w, q[k]))
        ctrl.append(s)
    return ctrl


def decasteljau_split_int_v2(ctrl):
    """Pure-integer de Casteljau midpoint split: returns (left, right) scaled by 2^deg."""
    deg = len(ctrl) - 1
    tri = [list(ctrl)]
    for r in range(1, deg + 1):
        prev = tri[-1]
        row = []
        for i in range(deg + 1 - r):
            row.append(prev[i] + prev[i + 1])
        tri.append(row)
    left = [tri[r][0] << (deg - r) for r in range(deg + 1)]
    right = [tri[deg - r][r] << r for r in range(deg + 1)]
    return left, right


def clear_denoms_v2(ctrl_lists):
    lcm = 1
    for cl in ctrl_lists:
        for num, den in cl:
            g = euclid_gcd_v2(lcm, den)
            lcm = (lcm // g) * den
    return [[num * (lcm // den) for num, den in cl] for cl in ctrl_lists]


def decasteljau_pos_v2(ctrl_int, depth):
    all_pos = True
    for v in ctrl_int:
        if v <= 0:
            all_pos = False
            break
    if all_pos:
        return True
    if depth <= 0:
        return False
    left, right = decasteljau_split_int_v2(ctrl_int)
    return decasteljau_pos_v2(left, depth - 1) and decasteljau_pos_v2(right, depth - 1)


def decasteljau_triple_v2(b0, b1, b2, depth):
    ok = True
    for u, v, w in zip(b0, b1, b2):
        if u < 0 or w < 0 or (v < 0 and v * v > u * w):
            ok = False
            break
    if ok:
        return True
    if depth <= 0:
        return False
    l0, r0 = decasteljau_split_int_v2(b0)
    l1, r1 = decasteljau_split_int_v2(b1)
    l2, r2 = decasteljau_split_int_v2(b2)
    return decasteljau_triple_v2(l0, l1, l2, depth - 1) and decasteljau_triple_v2(r0, r1, r2, depth - 1)


def check_variance_v2(var_cfg, tau_q):
    n_bins = var_cfg["N"]
    scale = var_cfg["scale"]
    table = var_cfg["table"]
    if not isinstance(n_bins, int) or n_bins < 1 or not isinstance(scale, int) or scale <= 0:
        abort_v2("Invalid variance N/scale")
    if len(table) != n_bins:
        abort_v2("Variance table length mismatch")
    param = {}
    uniq = set()
    for i, row in enumerate(table):
        if len(row) != n_bins - i:
            abort_v2("Variance row length mismatch")
        for off, pair in enumerate(row):
            if len(pair) != 2 or not isinstance(pair[0], int) or not isinstance(pair[1], int):
                abort_v2("Malformed variance pair")
            eq = q_norm_v2(pair[0], scale)
            lq = q_norm_v2(pair[1], scale)
            param[(i, i + off)] = (eq, lq)
            uniq.add((eq, lq))

    zero = (0, 1)
    one = (1, 1)
    half = (1, 2)
    for eq, lq in uniq:
        if not (q_gt_v2(eq, zero) and q_le_v2(eq, half) and q_ge_v2(lq, zero)):
            abort_v2("Variance (e, l) out of domain")
        c0 = q_add_v2(q_sub_v2(one, eq), q_mul_v2((2, 1), lq))
        p = qp_add_v2(qp_mul_v2([c0, lq], [one, (-2, 1), one]), qp_mon_v2(eq, 2))
        p1 = qp_add_v2(p, qp_mon_v2((-1, 2), 2))
        p2 = qp_mon_v2(lq, 3)
        b0_q = power_to_bernstein_q_v2(p, zero, one)
        b1_q = power_to_bernstein_q_v2(p1, zero, one)
        b2_q = power_to_bernstein_q_v2(p2, zero, one)
        b0_i, b1_i, b2_i = clear_denoms_v2([b0_q, b1_q, b2_q])
        if not decasteljau_triple_v2(b0_i, b1_i, b2_i, 14):
            abort_v2("Pointwise de Casteljau check failed")

    grid = [q_norm_v2(i, n_bins) for i in range(n_bins + 1)]
    F = [zero, (3, 2), zero, (-1, 2)]
    g = qp_add_v2([one], qp_scale_v2((-1, 1), F))
    M = qp_add_v2(qp_mon_v2((9, 8), 4), qp_mon_v2((-1, 4), 6))
    N_p = qp_add_v2(qp_mon_v2(one, 3), qp_scale_v2((-1, 1), M))
    c1 = q_sub_v2(q_sub_v2(one, tau_q), q_mul_v2((1, 5), q_sub_v2(one, q_pow_v2(tau_q, 5))))
    c2 = q_add_v2((-1, 1), q_mul_v2(half, q_add_v2(q_pow_v2(tau_q, -2), q_pow_v2(tau_q, 2))))
    low_p = qp_add_v2(qp_mon_v2(q_mul_v2((3, 4), c1), 6), qp_mon_v2(q_mul_v2((-1, 2), c2), 9))
    q4 = (1, 4)
    high_c0 = q_mul_v2(q4, q_sub_v2(q_mul_v2((1, 11), q_pow_v2(tau_q, 11)), q_mul_v2((1, 7), q_pow_v2(tau_q, 7))))
    high_p = qp_add_v2(
        [high_c0],
        qp_mon_v2(q_mul_v2(q4, q_sub_v2((1, 7), (4, 1))), 7),
        qp_mon_v2(q_mul_v2(q4, q_sub_v2(q_sub_v2((3, 5), (1, 11)), one)), 11),
        qp_mon_v2(q_mul_v2(q4, (12, 5)), 6),
        qp_mon_v2(q_mul_v2(q4, (2, 1)), 9),
    )
    if not q_eq_v2(qp_eval_v2(low_p, tau_q), qp_eval_v2(high_p, tau_q)):
        abort_v2("Variance continuity mismatch at tau")

    m_vals = [qp_eval_v2(M, x) for x in grid]
    n_vals = [qp_eval_v2(N_p, x) for x in grid]
    integral = zero
    for i in range(n_bins):
        a = grid[i]
        b = grid[i + 1]
        K_p = [zero]
        L_p = [zero]
        for j in range(i, n_bins):
            eq, lq = param[(i, j)]
            if i == j:
                h = qp_add_v2([n_vals[j + 1]], qp_scale_v2((-1, 1), N_p))
            else:
                h = [q_sub_v2(n_vals[j + 1], n_vals[j])]
            K_p = qp_add_v2(K_p, qp_scale_v2(q_mul_v2((2, 1), q_sub_v2(one, eq)), qp_mul_v2(F, h)))
            L_p = qp_add_v2(L_p, qp_scale_v2(q_mul_v2((2, 1), lq), qp_mul_v2(F, h)))
        for j in range(i + 1):
            eq, _ = param[(j, i)]
            if i == j:
                h = qp_add_v2(M, [q_neg_v2(m_vals[j])])
            else:
                h = [q_sub_v2(m_vals[j + 1], m_vals[j])]
            K_p = qp_add_v2(K_p, qp_scale_v2(q_mul_v2((2, 1), eq), qp_mul_v2(g, h)))
        U_p = [zero] * 5 + [q_mul_v2(q_norm_v2(3, idx + 5), c) for idx, c in enumerate(K_p)]
        U_p[0] = q_sub_v2(integral, qp_eval_v2(U_p, a))
        integral = qp_eval_v2(U_p, b)
        S_p = qp_add_v2(U_p, qp_mul_v2(qp_mon_v2((3, 4), 5), L_p))
        for lo, hi, V_p in ((a, q_min_v2(b, tau_q), low_p), (q_max_v2(a, tau_q), b, high_p)):
            if q_ge_v2(lo, hi):
                continue
            P_p = qp_add_v2(V_p, qp_scale_v2((-1, 1), S_p))
            if q_eq_v2(lo, zero):
                for c0 in P_p[:6]:
                    if c0[0] != 0:
                        abort_v2("Variance bin 0 leading coefficients non-zero")
                P_p = P_p[6:]
            ctrl_q = power_to_bernstein_q_v2(P_p, lo, hi)
            ctrl_i = clear_denoms_v2([ctrl_q])[0]
            if not decasteljau_pos_v2(ctrl_i, 14):
                abort_v2("de Casteljau positivity failed on bin " + str(i))
    return len(uniq)


def check_budget_v2(rho_q, vc_q, share, tau_q):
    def q_bstar(t):
        return q_mul_v2((3, 10), q_sub_v2(q_mul_v2((1, 3), q_pow_v2(t, 3)), q_mul_v2((1, 7), q_pow_v2(t, 7))))

    if len(share) != len(rho_q):
        abort_v2("Share row length mismatch")
    for r in rho_q:
        if q_lt_v2(r, (27, 25)):
            abort_v2("rho below 27/25")
    for vc in vc_q:
        if q_lt_v2(vc, (0, 1)):
            abort_v2("negative vc")
    s_tot = 0
    for row in share:
        if len(row) != len(vc_q):
            abort_v2("Share col length mismatch")
        for s in row:
            if not isinstance(s, int) or s < 0:
                abort_v2("Invalid share entry")
            s_tot += s
    if s_tot != 10000:
        abort_v2("Share sum != 10000")

    b_all = q_bstar(tau_q)
    b_short = q_bstar((27, 50))
    coef_q = []
    w_all = (0, 1)
    w_short = (0, 1)
    for r, row in zip(rho_q, share):
        r2 = q_mul_v2(r, r)
        r4 = q_mul_v2(r2, r2)
        c_row = []
        for s in row:
            cbar = q_div_v2(q_mul_v2(q_norm_v2(s, 10000), b_all), r2)
            cf = q_div_v2(q_mul_v2((2, 3), cbar), r2)
            c_row.append(cf)
            w = q_mul_v2((3, 2), q_mul_v2(cf, r4))
            w_all = q_add_v2(w_all, w)
            if q_lt_v2(r, (6, 5)):
                w_short = q_add_v2(w_short, w)
        coef_q.append(c_row)
    if q_gt_v2(w_all, b_all) or q_gt_v2(w_short, b_short):
        abort_v2("Budget constraint violated")
    return coef_q


def build_cos_table_v2(pi_lo, pi_hi, mesh_n):
    """Independent 24576-entry degree-28 Taylor cosine brackets in base-10 fixed point."""
    cos_lo = [0] * (mesh_n + 1)
    cos_hi = [0] * (mesh_n + 1)
    cos_lo[0] = DEC_UNIT
    cos_hi[0] = DEC_UNIT
    cos_lo[mesh_n] = -DEC_UNIT
    cos_hi[mesh_n] = -DEC_UNIT
    half_n = mesh_n // 2
    cos_lo[half_n] = 0
    cos_hi[half_n] = 0
    fact = [1] * 31
    for k in range(1, 31):
        fact[k] = fact[k - 1] * k
    down = DEC_HI // DEC_UNIT
    for j in range(1, half_n):
        x_lo = (pi_lo * j) // mesh_n
        x_hi = div_up_v2(pi_hi * j, mesh_n)
        x2_lo = (x_lo * x_lo) // DEC_HI
        x2_hi = div_up_v2(x_hi * x_hi, DEC_HI)
        p_lo = DEC_HI
        p_hi = DEC_HI
        s_lo = DEC_HI
        s_hi = DEC_HI
        for k in range(1, 15):
            p_lo = (p_lo * x2_lo) // DEC_HI
            p_hi = div_up_v2(p_hi * x2_hi, DEC_HI)
            f2k = fact[2 * k]
            if k % 2 == 1:
                s_lo -= div_up_v2(p_hi, f2k)
                s_hi -= p_lo // f2k
            else:
                s_lo += p_lo // f2k
                s_hi += div_up_v2(p_hi, f2k)
        # k = 14 (+x^28/28!) positive; next term k = 15 (-x^30/30!) negative -> subtract from s_lo!
        p30_hi = div_up_v2(p_hi * x2_hi, DEC_HI)
        s_lo -= div_up_v2(p30_hi, fact[30])
        c_lo = s_lo // down
        c_hi = div_up_v2(s_hi, down)
        cos_lo[j] = c_lo
        cos_hi[j] = c_hi
        cos_lo[mesh_n - j] = -c_hi
        cos_hi[mesh_n - j] = -c_lo
    for j in range(mesh_n):
        if not (cos_lo[j] > cos_lo[j + 1] and cos_hi[j] > cos_hi[j + 1]):
            abort_v2("Cosine table non-monotonic at " + str(j))
    return cos_lo, cos_hi, mesh_n


def arccos_hi_v2(t_lo, cos_hi, mesh_n):
    """Smallest j with cos_hi[j] <= t_lo via custom binary search (zero bisect)."""
    if t_lo >= DEC_UNIT:
        return 0
    if t_lo <= -DEC_UNIT:
        return DEC_UNIT
    lo = 0
    hi = mesh_n
    while lo < hi:
        mid = (lo + hi) >> 1
        if cos_hi[mid] > t_lo:
            lo = mid + 1
        else:
            hi = mid
    if lo >= mesh_n:
        return DEC_UNIT
    return div_up_v2(lo * DEC_UNIT, mesh_n)


def arccos_lo_v2(t_hi, cos_lo, mesh_n):
    """Largest j with cos_lo[j] >= t_hi via custom binary search."""
    if t_hi <= -DEC_UNIT:
        return DEC_UNIT
    if t_hi >= DEC_UNIT:
        return 0
    lo = 0
    hi = mesh_n
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if cos_lo[mid] >= t_hi:
            lo = mid
        else:
            hi = mid - 1
    if lo <= 0:
        return 0
    return (lo * DEC_UNIT) // mesh_n


def thresh_lo_fast_v2(c_lo, xc_hi, s_lo, s_hi):
    a_lo = c_lo - xc_hi
    if a_lo > 0:
        if a_lo >= s_hi:
            return DEC_UNIT
        return (a_lo * DEC_UNIT) // s_hi
    if a_lo < 0:
        if s_lo == 0 or -a_lo >= s_lo:
            return -DEC_UNIT
        return (a_lo * DEC_UNIT) // s_lo
    return 0


def thresh_hi_fast_v2(c_hi, xc_lo, s_lo, s_hi):
    a_hi = c_hi - xc_lo
    if a_hi > 0:
        if s_lo == 0 or a_hi >= s_lo:
            return DEC_UNIT
        return -((-(a_hi * DEC_UNIT)) // s_lo)
    if a_hi < 0:
        if -a_hi >= s_hi:
            return -DEC_UNIT
        return -((-(a_hi * DEC_UNIT)) // s_hi)
    return 0


def azim_up_fast_v2(c_lo, xa_lo, xb_lo, xb_hi, ca_lo, cb_lo, cb_hi,
                    xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                    xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                    xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                    oxb_hi, ocb_hi, cos_hi, mesh_n):
    if c_lo >= DEC_UNIT:
        return 0
    t = thresh_lo_fast_v2(c_lo, xb_cb_h, s_xb_cb_l, s_xb_cb_h)
    t2 = thresh_lo_fast_v2(c_lo, xb_ca_h, s_xb_ca_l, s_xb_ca_h)
    if t2 < t:
        t = t2
    t3 = thresh_lo_fast_v2(c_lo, xa_cb_h, s_xa_cb_l, s_xa_cb_h)
    if t3 < t:
        t = t3
    if c_lo > xb_lo:
        if ((ca_lo * c_lo) // DEC_UNIT) <= xb_hi and xb_lo <= -((-cb_hi * c_lo) // DEC_UNIT):
            num = ((c_lo * c_lo) // DEC_UNIT) - (-((-xb_hi * xb_hi) // DEC_UNIT))
            te = dsqrt_lo_v2((num * DEC_UNIT) // oxb_hi) if (num > 0 and oxb_hi > 0) else 0
            if te < t:
                t = te
    if cb_hi > 0 and c_lo > cb_lo:
        if ((xa_lo * c_lo) // DEC_UNIT) <= cb_hi and cb_lo <= -((-xb_hi * c_lo) // DEC_UNIT):
            num = ((c_lo * c_lo) // DEC_UNIT) - (-((-cb_hi * cb_hi) // DEC_UNIT))
            te = dsqrt_lo_v2((num * DEC_UNIT) // ocb_hi) if (num > 0 and ocb_hi > 0) else 0
            if te < t:
                t = te
    return arccos_hi_v2(t, cos_hi, mesh_n)


def azim_low_fast_v2(c_hi, xa_ca_l, s_xa_ca_l, s_xa_ca_h,
                     xa_cb_l, s_xa_cb_l, s_xa_cb_h,
                     xb_ca_l, s_xb_ca_l, s_xb_ca_h,
                     xb_cb_l, s_xb_cb_l, s_xb_cb_h, cos_lo, mesh_n):
    t = thresh_hi_fast_v2(c_hi, xa_ca_l, s_xa_ca_l, s_xa_ca_h)
    t2 = thresh_hi_fast_v2(c_hi, xa_cb_l, s_xa_cb_l, s_xa_cb_h)
    if t2 > t:
        t = t2
    t3 = thresh_hi_fast_v2(c_hi, xb_ca_l, s_xb_ca_l, s_xb_ca_h)
    if t3 > t:
        t = t3
    t4 = thresh_hi_fast_v2(c_hi, xb_cb_l, s_xb_cb_l, s_xb_cb_h)
    if t4 > t:
        t = t4
    return arccos_lo_v2(t, cos_lo, mesh_n)


def rogers_cap_v2(t_num, t_den, n_mesh, cache):
    """Independent n = 320 Rogers simplex radial-cap deficit upper bound."""
    key = (t_num, t_den)
    if key in cache:
        return cache[key]
    unit = 10 ** 9
    unit2 = unit * unit
    d_sum = 0
    n2 = n_mesh * n_mesh
    nb = 6 * n2 * t_num * t_num
    nb3 = nb * nb * nb
    db = t_den * t_den
    for a in range(1, n_mesh + 1):
        ba = 6 * n2 + 2 * a * a
        for b in range(1, a + 1):
            k = ba + b * b
            dk = db * k
            if dk <= nb:
                continue
            dk3 = dk * dk * dk
            v = isqrt_bsearch_v2((unit2 * nb3) // dk3)
            d_sum += (unit - v) * (1 if a == b else 2)
    res = q_norm_v2(d_sum, n2 * unit)
    cache[key] = res
    return res


def cubic_c_grid_v2(nth):
    out = []
    for j in range(nth + 1):
        u = q_norm_v2(2 * j - nth, nth)
        c = q_mul_v2((1, 2), q_mul_v2(u, q_sub_v2((3, 1), q_mul_v2(u, u))))
        out.append(c)
    if not (q_eq_v2(out[0], (-1, 1)) and q_eq_v2(out[-1], (1, 1))):
        abort_v2("Bad c-grid endpoints")
    for j in range(nth):
        if not q_lt_v2(out[j], out[j + 1]):
            abort_v2("Non-increasing c-grid")
    return out


def sort_unique_q_v2(items):
    # Exact rational sort by cross-product key: map to common-denominator integers or merge sort!
    # Simple merge sort with q_lt_v2 (O(n log n), zero float!)
    arr = list(items)
    if len(arr) <= 1:
        return arr

    def msort(seq):
        n = len(seq)
        if n <= 1:
            return seq
        mid = n >> 1
        left = msort(seq[:mid])
        right = msort(seq[mid:])
        merged = []
        il = 0
        ir = 0
        nl = len(left)
        nr = len(right)
        while il < nl and ir < nr:
            if q_lt_v2(left[il], right[ir]):
                merged.append(left[il])
                il += 1
            elif q_gt_v2(left[il], right[ir]):
                merged.append(right[ir])
                ir += 1
            else:
                merged.append(left[il])
                il += 1
                ir += 1
        while il < nl:
            merged.append(left[il])
            il += 1
        while ir < nr:
            merged.append(right[ir])
            ir += 1
        return merged

    return msort(arr)


def check_row_v2(row_cfg, tiers, rho_q, vc_q, coef_q, mu_q, kappa_q, rs_q, z0_int, r_cut_q,
                 delta_q, cos_lo, cos_hi, mesh_n, cap_cache):
    rp = q_parse_v2(row_cfg["rp"])
    bp = q_parse_v2(row_cfg["bp"])
    rmax = q_parse_v2(row_cfg["rmax"])
    lam = q_parse_v2(row_cfg["lam"])
    y0 = q_parse_v2(row_cfg["y0"])
    y1 = q_parse_v2(row_cfg["y1"])
    m_in = q_parse_v2(row_cfg["m_in"])
    m_out = q_parse_v2(row_cfg["m_out"])
    ti = row_cfg["tier"]
    if not (isinstance(ti, int) and 0 <= ti < len(tiers)):
        abort_v2("Invalid row tier")
    n0, n1, n2, nth, nr = tiers[ti]
    end_q = q_mul_v2(rs_q, rp)
    zero = (0, 1)
    one = (1, 1)
    two = (2, 1)

    if not (q_ge_v2(rp, zero) and q_lt_v2(rp, one) and q_ge_v2(m_out, zero) and q_le_v2(m_out, m_in) and q_le_v2(m_in, one)):
        abort_v2("Invalid rp or m_in/m_out")
    if q_gt_v2(bp, zero):
        if not (q_lt_v2(rp, bp) and q_lt_v2(bp, rmax) and q_lt_v2(rmax, one) and q_gt_v2(lam, zero) and q_le_v2(lam, one) and nr >= 1):
            abort_v2("Invalid bp/rmax/lam")

    v_raw = []
    for k in range(n0 + 1):
        v_raw.append(q_norm_v2(3 * k, 4 * n0))
    for k in range(n1 + 1):
        v_raw.append(q_add_v2((3, 4), q_norm_v2(6 * k, 5 * n1)))
    for k in range(n2 + 1):
        v_raw.append(q_add_v2((39, 20), q_norm_v2(k, 20 * n2)))
    for r in rho_q:
        if q_lt_v2(r, two):
            v_raw.append(r)
    for vc in vc_q:
        if q_lt_v2(vc, two):
            v_raw.append(vc)
    for sp_pt in (rp, end_q, q_mul_v2(two, rmax), r_cut_q):
        if q_ge_v2(sp_pt, zero) and q_le_v2(sp_pt, two):
            v_raw.append(sp_pt)
    v_q = sort_unique_q_v2(v_raw)
    if not (q_eq_v2(v_q[0], zero) and q_eq_v2(v_q[-1], two)):
        abort_v2("Bad v-grid endpoints")
    nv = len(v_q) - 1

    c_q = cubic_c_grid_v2(nth)
    c_lo = [q_to_dec_lo_v2(x) for x in c_q]
    c_hi = [q_to_dec_hi_v2(x) for x in c_q]
    om_c2_lo = [q_to_dec_lo_v2(q_sub_v2(one, q_mul_v2(x, x))) for x in c_q]
    om_c2_hi = [q_to_dec_hi_v2(q_sub_v2(one, q_mul_v2(x, x))) for x in c_q]
    sin_c_lo = [dsqrt_lo_v2(x) for x in om_c2_lo]
    sin_c_hi = [dsqrt_hi_v2(x) for x in om_c2_hi]
    sin_p_hi = []
    for j in range(nth):
        if q_le_v2(c_q[j], zero) and q_ge_v2(c_q[j + 1], zero):
            sin_p_hi.append(DEC_UNIT)
        else:
            p_m = c_q[j] if q_gt_v2(c_q[j], zero) else q_neg_v2(c_q[j + 1])
            sin_p_hi.append(dsqrt_hi_v2(q_to_dec_hi_v2(q_sub_v2(one, q_mul_v2(p_m, p_m)))))

    v1_q = v_q[:-1]
    v2_q = v_q[1:]
    v1_lo = [q_to_dec_lo_v2(x) for x in v1_q]
    v2_hi = [q_to_dec_hi_v2(x) for x in v2_q]
    big_lo = [x // 2 for x in v1_lo]
    dv3_lo = [q_to_dec_lo_v2(q_sub_v2(q_pow_v2(v2_q[i], 3), q_pow_v2(v1_q[i], 3))) for i in range(nv)]
    dv3_hi = [q_to_dec_hi_v2(q_sub_v2(q_pow_v2(v2_q[i], 3), q_pow_v2(v1_q[i], 3))) for i in range(nv)]
    dc2_hi = [q_to_dec_hi_v2(q_mul_v2((1, 2), q_sub_v2(c_q[j + 1], c_q[j]))) for j in range(nth)]

    # Direct row-major K_mat[i][j], w_mat[i][j] (independent traversal order from V1!)
    K_mat = [[0] * nth for _ in range(nv)]
    w_mat = [[0] * nth for _ in range(nv)]
    E_lo = 0

    if q_gt_v2(bp, zero):
        xb_q = one
        dr_q = q_mul_v2(q_sub_v2(rmax, bp), (1, nr))
        dec3 = DEC_UNIT * DEC_UNIT * DEC_UNIT
        for s_idx in range(1, nr + 1):
            r_q = q_add_v2(bp, q_mul_v2(dr_q, (s_idx, 1)))
            xa_q = q_div_v2(bp, r_q)
            if not (q_lt_v2(bp, r_q) and q_le_v2(r_q, rmax) and q_lt_v2(xa_q, xb_q)):
                abort_v2("Invalid ring step")
            r3 = q_pow_v2(r_q, 3)
            e_q = q_mul_v2(q_sub_v2(one, r3), q_sub_v2(q_sub_v2(one, y0), q_mul_v2(y1, q_norm_v2(s_idx, nr))))
            if not q_gt_v2(e_q, zero):
                abort_v2("Non-positive ring e")
            qq = q_add_v2(r3, e_q)
            if not (q_gt_v2(qq, zero) and q_lt_v2(qq, one)):
                abort_v2("Ring q out of (0,1)")
            z_lo = icbrt_bsearch_v2((qq[0] * dec3) // qq[1])
            z_hi = z_lo + 1
            if z_lo <= 0 or z_hi >= DEC_UNIT:
                abort_v2("Ring z out of (0,1)")
            r_lo = q_to_dec_lo_v2(r_q)
            r_hi = q_to_dec_hi_v2(r_q)
            om_zh = DEC_UNIT - z_hi
            om_zl = DEC_UNIT - z_lo
            phi0_lo = ddiv_lo_v2(dmul_lo_v2(dmul_lo_v2(om_zh, om_zh), 2 * DEC_UNIT + z_hi), 2 * r_hi)
            phi1_hi = ddiv_hi_v2(dmul_hi_v2(dmul_hi_v2(om_zl, om_zl), 2 * DEC_UNIT + z_lo), 2 * r_lo)
            zh2_hi = dmul_hi_v2(z_hi, z_hi)
            zl2_lo = dmul_lo_v2(z_lo, z_lo)
            s0_lo = ddiv_lo_v2(DEC_UNIT - zh2_hi, 2 * dmul_hi_v2(zh2_hi, r_hi))
            s1_hi = ddiv_hi_v2(DEC_UNIT - zl2_lo, 2 * dmul_lo_v2(zl2_lo, r_lo))
            fac_q = q_div_v2(q_mul_v2(q_mul_v2(lam, q_sub_v2(xb_q, xa_q)), q_mul_v2((1, 2), r_q)), q_sub_v2(one, r_q))
            fac_lo = q_to_dec_lo_v2(fac_q)
            fac_hi = q_to_dec_hi_v2(fac_q)
            e_lo = q_to_dec_lo_v2(e_q)
            E_lo += dmul_lo_v2(fac_lo, dmul_lo_v2(phi0_lo, (phi0_lo // 2) + dmul_lo_v2(s0_lo, e_lo)))

            k_cf_hi = dmul_hi_v2(fac_hi, dmul_hi_v2(phi1_hi, s1_hi))
            gr_q = q_div_v2(q_mul_v2((1, 2), q_mul_v2(q_sub_v2(one, r_q), q_add_v2(two, r_q))),
                            q_add_v2(one, q_add_v2(r_q, q_mul_v2(r_q, r_q))))
            w_cf_hi = dmul_hi_v2(fac_hi, dmul_hi_v2(phi1_hi, q_to_dec_hi_v2(gr_q)))

            two_r_hi = 2 * r_hi
            two_r_lo = 2 * r_lo
            small_lo = [ddiv_lo_v2(v1_lo[i], two_r_hi) for i in range(nv)]
            outer_hi = [ddiv_hi_v2(v2_hi[i], two_r_lo) for i in range(nv)]

            xa_lo = q_to_dec_lo_v2(xa_q)
            xa_hi = q_to_dec_hi_v2(xa_q)
            xb_lo = q_to_dec_lo_v2(xb_q)
            xb_hi = q_to_dec_hi_v2(xb_q)
            oxa_q = q_sub_v2(one, q_mul_v2(xa_q, xa_q))
            oxb_q = q_sub_v2(one, q_mul_v2(xb_q, xb_q))
            oxa_lo = q_to_dec_lo_v2(oxa_q)
            oxa_hi = q_to_dec_hi_v2(oxa_q)
            oxb_lo = q_to_dec_lo_v2(oxb_q)
            oxb_hi = q_to_dec_hi_v2(oxb_q)
            sxa_lo = dsqrt_lo_v2(oxa_lo)
            sxa_hi = dsqrt_hi_v2(oxa_hi)
            sxb_lo = dsqrt_lo_v2(oxb_lo)
            sxb_hi = dsqrt_hi_v2(oxb_hi)

            # Precompute corner invariants per j (row-major scan over i, zero isqrt in inner loop!)
            bf_arr = [0] * nth
            be_arr = [0] * nth
            corner_j = [None] * nth
            for j in range(nth):
                ca_l = c_lo[j]
                ca_h = c_hi[j]
                cb_l = c_lo[j + 1]
                cb_h = c_hi[j + 1]
                L_j = dmul_lo_v2(xa_lo, ca_l) if ca_l >= 0 else dmul_lo_v2(xb_hi, ca_l)
                H_j = dmul_hi_v2(xb_hi, cb_h) if cb_h >= 0 else dmul_hi_v2(xa_lo, cb_h)
                wid_j = dmul_hi_v2(sxa_hi, sin_p_hi[j])
                bf_arr[j] = L_j - wid_j
                be_arr[j] = H_j + wid_j
                scal = sin_c_lo[j]
                scah = sin_c_hi[j]
                scbl = sin_c_lo[j + 1]
                scbh = sin_c_hi[j + 1]
                corner_j[j] = (
                    ca_l, cb_l, cb_h, om_c2_hi[j + 1],
                    dmul_hi_v2(xb_hi, cb_h) if cb_h >= 0 else dmul_hi_v2(xb_lo, cb_h),
                    dmul_lo_v2(sxb_lo, scbl), dmul_hi_v2(sxb_hi, scbh),
                    dmul_hi_v2(xb_hi, ca_h) if ca_h >= 0 else dmul_hi_v2(xb_lo, ca_h),
                    dmul_lo_v2(sxb_lo, scal), dmul_hi_v2(sxb_hi, scah),
                    dmul_hi_v2(xa_hi, cb_h) if cb_h >= 0 else dmul_hi_v2(xa_lo, cb_h),
                    dmul_lo_v2(sxa_lo, scbl), dmul_hi_v2(sxa_hi, scbh),
                    dmul_lo_v2(xa_lo, ca_l) if ca_l >= 0 else dmul_lo_v2(xa_hi, ca_l),
                    dmul_lo_v2(sxa_lo, scal), dmul_hi_v2(sxa_hi, scah),
                    dmul_lo_v2(xa_lo, cb_l) if cb_l >= 0 else dmul_lo_v2(xa_hi, cb_l),
                    dmul_lo_v2(xb_lo, ca_l) if ca_l >= 0 else dmul_lo_v2(xb_hi, ca_l),
                    dmul_lo_v2(xb_lo, cb_l) if cb_l >= 0 else dmul_lo_v2(xb_hi, cb_l),
                )

            for i in range(nv):
                sm_i = small_lo[i]
                bg_i = big_lo[i]
                ou_i = outer_hi[i]
                K_row = K_mat[i]
                w_row = w_mat[i]
                for j in range(nth):
                    lo_b = bf_arr[j]
                    if ou_i <= lo_b:
                        K_row[j] += k_cf_hi
                    elif bg_i < be_arr[j]:
                        hi_b = be_arr[j]
                        (ca_l, cb_l, cb_h, ocb_h,
                         xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                         xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                         xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                         xa_ca_l, s_xa_ca_l, s_xa_ca_h,
                         xa_cb_l, xb_ca_l, xb_cb_l) = corner_j[j]
                        if sm_i <= lo_b:
                            K_row[j] += k_cf_hi
                        elif sm_i < hi_b:
                            su_s = azim_up_fast_v2(sm_i, xa_lo, xb_lo, xb_hi, ca_l, cb_l, cb_h,
                                                   xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                                                   xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                                                   xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                                                   oxb_hi, ocb_h, cos_hi, mesh_n)
                            if su_s > 0:
                                K_row[j] += -((-k_cf_hi * su_s) // DEC_UNIT)
                        if bg_i <= lo_b:
                            su_b = DEC_UNIT
                        else:
                            su_b = azim_up_fast_v2(bg_i, xa_lo, xb_lo, xb_hi, ca_l, cb_l, cb_h,
                                                   xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                                                   xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                                                   xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                                                   oxb_hi, ocb_h, cos_hi, mesh_n)
                        if ou_i >= hi_b:
                            sl_o = 0
                        else:
                            sl_o = azim_low_fast_v2(ou_i, xa_ca_l, s_xa_ca_l, s_xa_ca_h,
                                                    xa_cb_l, s_xa_cb_l, s_xa_cb_h,
                                                    xb_ca_l, s_xb_ca_l, s_xb_ca_h,
                                                    xb_cb_l, s_xb_cb_l, s_xb_cb_h, cos_lo, mesh_n)
                        cov = su_b - sl_o
                        if cov > 0:
                            w_row[j] += -((-w_cf_hi * cov) // DEC_UNIT)
            xb_q = xa_q

    rho_lo_all = [q_to_dec_lo_v2(r) for r in rho_q]
    rho_hi_all = [q_to_dec_hi_v2(r) for r in rho_q]
    vc_hi_all = [q_to_dec_hi_v2(v) for v in vc_q]
    nz_pairs = []
    for ri in range(len(rho_q)):
        for tc in range(len(vc_q)):
            if coef_q[ri][tc][0] > 0:
                nz_pairs.append((
                    ri, tc,
                    q_to_dec_lo_v2(coef_q[ri][tc]),
                    q_to_dec_hi_v2(coef_q[ri][tc]),
                ))

    d_m_q = q_sub_v2(m_in, m_out)
    if q_gt_v2(rp, zero) and q_gt_v2(end_q, r_cut_q) and q_gt_v2(d_m_q, zero):
        t_int = (1000 * r_cut_q[0] * rp[1]) // (r_cut_q[1] * rp[0])
        h_def_q = rogers_cap_v2(t_int, 1000, 320, cap_cache)
    else:
        h_def_q = zero

    if q_gt_v2(rp, zero):
        rp3 = q_pow_v2(rp, 3)
        bc_q = q_div_v2(q_sub_v2(m_in, q_mul_v2(d_m_q, h_def_q)), kappa_q)
        pack_q = q_mul_v2(mu_q, q_add_v2(q_sub_v2(rp3, one), q_mul_v2(rp3, q_sub_v2(bc_q, m_in))))
    else:
        pack_q = q_neg_v2(mu_q)
    pack_lo = q_to_dec_lo_v2(pack_q)
    pack_hi = q_to_dec_hi_v2(pack_q)

    mu_2_9_lo = q_to_dec_lo_v2(q_mul_v2(mu_q, (2, 9)))
    mu_2_9_hi = q_to_dec_hi_v2(q_mul_v2(mu_q, (2, 9)))
    mu_4_3_lo = q_to_dec_lo_v2(q_mul_v2(mu_q, (4, 3)))
    mu_4_3_hi = q_to_dec_hi_v2(q_mul_v2(mu_q, (4, 3)))
    mu_4_3_sq_hi = dmul_hi_v2(mu_4_3_hi, mu_4_3_hi)
    mu_4_3_sq_lo = dmul_lo_v2(mu_4_3_lo, mu_4_3_lo)
    ks_shift_lo = q_to_dec_lo_v2(q_mul_v2(mu_q, q_mul_v2((4, 3), (170997, 100000))))
    z0_dec = z0_int * DEC_UNIT
    base_cuts_dec = [DEC_UNIT, (3 * DEC_UNIT) // 2, 2 * DEC_UNIT, 3 * DEC_UNIT, 4 * DEC_UNIT, z0_dec]
    v2_lo = [q_to_dec_lo_v2(x) for x in v2_q]
    mu_hi_dec = q_to_dec_hi_v2(mu_q)
    one_third_hi = div_up_v2(DEC_UNIT, 3)
    dec2 = DEC_UNIT * DEC_UNIT

    int_max_hi = 0
    int_low0_hi = 0
    int_low0_lo = 0
    Kv_hi = [0] * nv
    Ks_hi = [0] * nv

    for i in range(nv):
        v1f = v1_q[i]
        v2f = v2_q[i]
        is_inn = q_le_v2(v2f, rp)
        is_sh = q_ge_v2(v1f, rp) and q_le_v2(v2f, end_q)
        w_sh_q = m_in if q_le_v2(v2f, r_cut_q) else m_out
        mu_wm1_hi = q_to_dec_hi_v2(q_mul_v2(mu_q, q_sub_v2(w_sh_q, one)))
        mu_wm1_lo = q_to_dec_lo_v2(q_mul_v2(mu_q, q_sub_v2(w_sh_q, one)))

        v2_h = v2_hi[i]
        v2_l = v2_lo[i]
        v1_l = v1_lo[i]
        cm_lo = 0
        cm_hi = 0
        for ri, tc, c_lo_d, c_hi_d in nz_pairs:
            if q_ge_v2(rho_q[ri], v2f) and q_ge_v2(vc_q[tc], v2f):
                cm_lo += ddiv_lo_v2(c_lo_d, v2_h)
                cm_hi += ddiv_hi_v2(c_hi_d, v2_l)

        cut_set = set(base_cuts_dec)
        act_items = []
        for ri, tc, c_lo_d, _ in nz_pairs:
            if q_lt_v2(rho_q[ri], v2f):
                continue
            r_div_v2 = ddiv_lo_v2(rho_lo_all[ri], v2_h)
            rcap = dmul_lo_v2(dmul_lo_v2(r_div_v2, r_div_v2), r_div_v2)
            if rcap < DEC_UNIT:
                rcap = DEC_UNIT
            elif rcap > z0_dec:
                rcap = z0_dec
            cut_set.add(rcap)
            if v1_l == 0:
                zact = z0_dec
            else:
                vc_d = ddiv_hi_v2(vc_hi_all[tc], v1_l)
                if vc_d >= z0_dec:
                    vc_cut = z0_dec
                else:
                    vc_cut = dmul_hi_v2(dmul_hi_v2(vc_d, vc_d), vc_d)
                r_d = ddiv_hi_v2(rho_hi_all[ri], v1_l)
                if r_d >= z0_dec:
                    r_top = z0_dec
                else:
                    r_top = dmul_hi_v2(dmul_hi_v2(r_d, r_d), r_d)
                zact = vc_cut if vc_cut < r_top else r_top
                if zact < DEC_UNIT:
                    zact = DEC_UNIT
                elif zact > z0_dec:
                    zact = z0_dec
            cut_set.add(zact)
            act_items.append((ddiv_lo_v2(c_lo_d, v2_h), rcap, zact))
        cuts = sorted(cut_set)

        seg_data = []
        for si in range(len(cuts) - 1):
            af = cuts[si]
            bf = cuts[si + 1]
            if bf <= af:
                continue
            Ai_l = 0
            Di_l = 0
            for tc_l, rcap_l, zact_h in act_items:
                if zact_h <= af:
                    if rcap_l > af:
                        Ai_l += tc_l
                    else:
                        rm1 = rcap_l - DEC_UNIT
                        Di_l += dmul_lo_v2(tc_l, dmul_lo_v2(rm1, rm1))
            if is_inn:
                u_dec = icbrt_bsearch_v2(af * dec2)
                if u_dec < DEC_UNIT:
                    u_dec = DEC_UNIT
                elif u_dec > 2 * DEC_UNIT:
                    u_dec = 2 * DEC_UNIT
                sl_l = dmul_lo_v2(mu_4_3_lo, u_dec)
                u2_h = dmul_hi_v2(u_dec, u_dec)
                u4_h = dmul_hi_v2(u2_h, u2_h)
                Di_l += sl_l - dmul_hi_v2(mu_hi_dec, DEC_UNIT + dmul_hi_v2(u4_h, one_third_hi))
            else:
                sl_l = 0
            seg_data.append((Ai_l, Di_l, sl_l, af - DEC_UNIT, bf - DEC_UNIT))

        q0_lo = cm_lo + mu_2_9_lo
        q0_hi = cm_hi + mu_2_9_hi
        if q0_lo > 0:
            hq = ddiv_hi_v2(mu_4_3_sq_hi, 4 * q0_lo)
            H0_hi = mu_4_3_hi if mu_4_3_hi < hq else hq
        else:
            H0_hi = mu_4_3_hi - q0_lo
        if q0_hi > 0:
            hl = ddiv_lo_v2(mu_4_3_sq_lo, 4 * q0_hi)
            H0_lo = mu_4_3_lo if mu_4_3_lo < hl else hl
        else:
            H0_lo = mu_4_3_lo - q0_hi

        if is_inn:
            low0_hi_val = H0_hi
            low0_lo_val = H0_lo
        elif is_sh:
            th = mu_wm1_hi + H0_hi
            low0_hi_val = th if th > 0 else 0
            tl = mu_wm1_lo + H0_lo
            low0_lo_val = tl if tl > 0 else 0
        else:
            low0_hi_val = 0
            low0_lo_val = 0

        int_low0_hi += dmul_hi_v2(dv3_hi[i], low0_hi_val)
        int_low0_lo += dmul_lo_v2(dv3_lo[i], low0_lo_val)

        k_row_max = 0
        row_acc_hi = 0
        K_row = K_mat[i]
        w_row = w_mat[i]
        g_memo = {}
        for j in range(nth):
            kv = K_row[j]
            if kv > k_row_max:
                k_row_max = kv
            wv = w_row[j]
            g_best = g_memo.get(kv)
            if g_best is None:
                g_best = 0
                for Ai_l, Di_l, sl_l, lx, hx in seg_data:
                    N_h = kv - sl_l
                    if N_h <= 0 and -Di_l <= g_best:
                        continue
                    if Ai_l > 0:
                        y = (N_h * DEC_UNIT) // (2 * Ai_l)
                        if y < lx:
                            y = lx
                        elif y > hx:
                            y = hx
                        y2_h = -((-y * y) // DEC_UNIT)
                        ay2_h = -((-Ai_l * y2_h) // DEC_UNIT)
                        two_ay = 2 * ((Ai_l * y) // DEC_UNIT)
                        v_lo = ay2_h + (-((-N_h * lx) // DEC_UNIT)) - ((two_ay * lx) // DEC_UNIT) - Di_l
                        v_hi = ay2_h + (-((-N_h * hx) // DEC_UNIT)) - ((two_ay * hx) // DEC_UNIT) - Di_l
                        val = v_lo if v_lo > v_hi else v_hi
                    else:
                        v_lo = (-((-N_h * lx) // DEC_UNIT)) - Di_l
                        v_hi = (-((-N_h * hx) // DEC_UNIT)) - Di_l
                        val = v_lo if v_lo > v_hi else v_hi
                    if val > g_best:
                        g_best = val
                g_memo[kv] = g_best
            qw_lo = cm_lo - wv + mu_2_9_lo
            lin_hi = mu_4_3_hi + (-qw_lo if qw_lo < 0 else 0)
            if qw_lo > 0:
                hq = ddiv_hi_v2(mu_4_3_sq_hi, 4 * qw_lo)
                Hw_hi = lin_hi if lin_hi < hq else hq
            else:
                Hw_hi = lin_hi
            rest_hi = wv - cm_lo if wv > cm_lo else 0
            if is_inn:
                lw_hi = Hw_hi
            elif is_sh:
                ts = mu_wm1_hi + Hw_hi
                lw_hi = ts if ts > rest_hi else rest_hi
            else:
                lw_hi = rest_hi
            cell_hi = g_best if g_best > lw_hi else lw_hi
            row_acc_hi += dmul_hi_v2(dc2_hi[j], cell_hi)
        int_max_hi += dmul_hi_v2(dv3_hi[i], row_acc_hi)
        Kv_hi[i] = k_row_max
        if is_inn:
            ks_v = k_row_max - ks_shift_lo
            Ks_hi[i] = ks_v if ks_v > 0 else 0
        else:
            Ks_hi[i] = k_row_max

    Phi_lo = E_lo + pack_lo - int_max_hi
    delta_hi = q_to_dec_hi_v2(delta_q)
    delta_lo = q_to_dec_lo_v2(delta_q)
    if Phi_lo < delta_hi:
        abort_v2("Row Phi_lo < delta at rp=" + q_str_v2(rp))
    n_hi = delta_hi - pack_lo + int_low0_hi
    n_lo = delta_lo - pack_hi + int_low0_lo
    reserve_lo = Phi_lo - delta_hi
    if reserve_lo < 0:
        reserve_lo = 0
    return Phi_lo, n_lo, n_hi, reserve_lo, v_q, Kv_hi, Ks_hi


def bin_profile_v2(v_q, vals):
    bins = [0] * 200
    for i, val in enumerate(vals):
        if val <= 0:
            continue
        a = v_q[i]
        b = v_q[i + 1]
        i0 = (100 * a[0]) // a[1]
        i1 = div_up_v2(100 * b[0], b[1])
        if i0 < 0:
            i0 = 0
        if i1 > 200:
            i1 = 200
        for idx in range(i0, i1):
            if val > bins[idx]:
                bins[idx] = val
    return bins


def init_spike_mesh_v2(dims, tau_q, dball_q, z0_int):
    nt, na, nd, nx, nz = dims
    t0_q = q_norm_v2(584804, 1000000)
    if q_lt_v2(q_mul_v2(q_pow_v2(t0_q, 3), (z0_int, 1)), (1, 1)):
        abort_v2("Spike t0^3 * Z0 < 1")
    t1_q = (19, 20)
    a0_q = (1, 5)
    a1_q = tau_q
    t_q = [q_add_v2(t0_q, q_mul_v2(q_sub_v2(t1_q, t0_q), q_norm_v2(k, nt))) for k in range(nt + 1)]
    a_q = [q_add_v2(a0_q, q_mul_v2(q_sub_v2(a1_q, a0_q), q_norm_v2(k, na))) for k in range(na + 1)]
    D_q = q_pow_v2(dball_q, 3)

    def p_tA(x):
        return q_neg_v2(q_div_v2((1, 4), q_mul_v2(D_q, q_pow_v2(x, 4))))

    def p_aA(x):
        return q_sub_v2(q_mul_v2((1, 8), q_pow_v2(x, 4)), q_mul_v2((1, 16), q_pow_v2(x, 8)))

    def p_tB(x):
        return q_neg_v2(q_div_v2((1, 7), q_mul_v2(D_q, q_pow_v2(x, 7))))

    def p_aB(x):
        return q_sub_v2(q_mul_v2((1, 2), x), q_mul_v2((1, 10), q_pow_v2(x, 5)))

    tA = [q_sub_v2(p_tA(t_q[k + 1]), p_tA(t_q[k])) for k in range(nt)]
    aA = [q_sub_v2(p_aA(a_q[k + 1]), p_aA(a_q[k])) for k in range(na)]
    tB = [q_sub_v2(p_tB(t_q[k + 1]), p_tB(t_q[k])) for k in range(nt)]
    aB = [q_sub_v2(p_aB(a_q[k + 1]), p_aB(a_q[k])) for k in range(na)]

    A_lo = [[q_to_dec_lo_v2(q_mul_v2(tA[it], aA[ia])) for ia in range(na)] for it in range(nt)]
    B_hi = [[q_to_dec_hi_v2(q_mul_v2(tB[it], aB[ia])) for ia in range(na)] for it in range(nt)]

    dmax_q = q_mul_v2((2, 1), q_mul_v2(t1_q, a1_q))
    d_q = [q_mul_v2(dmax_q, q_norm_v2(k, nd)) for k in range(nd + 1)]
    d_lo = [q_to_dec_lo_v2(x) for x in d_q]
    d_hi = [q_to_dec_hi_v2(x) for x in d_q]
    t2_hi = [q_to_dec_hi_v2(x) for x in t_q[1:]]
    a2_hi = [q_to_dec_hi_v2(x) for x in a_q[1:]]
    ov_hi = []
    two_d = 2 * DEC_UNIT
    four_d = 4 * DEC_UNIT
    for it in range(nt):
        t2h = t2_hi[it]
        rt = []
        for ia in range(na):
            R_hi = dmul_hi_v2(t2h, a2_hi[ia])
            ra = []
            for id_i in range(nd + 1):
                q_lo = ddiv_lo_v2(d_lo[id_i], R_hi)
                if q_lo >= two_d:
                    ra.append(0)
                else:
                    dmq = two_d - q_lo
                    ov_v = div_up_v2(dmul_hi_v2(dmul_hi_v2(dmq, dmq), four_d + q_lo), 16)
                    ra.append(ov_v)
            rt.append(ra)
        ov_hi.append(rt)

    z_q = [q_add_v2((1, 1), q_mul_v2((z0_int - 1, 1), q_norm_v2(k * (k + nz), 2 * nz * nz))) for k in range(nz + 1)]
    z_lo = [q_to_dec_lo_v2(z) for z in z_q]
    z_m1_hi = [q_to_dec_hi_v2(q_sub_v2(z, (1, 1))) for z in z_q]
    f_hi = []
    for it in range(nt):
        t2_3 = q_pow_v2(t_q[it + 1], 3)
        rf = []
        for iz in range(nz):
            val = q_mul_v2(t2_3, z_q[iz + 1])
            rf.append(DEC_UNIT if q_ge_v2(val, (1, 1)) else q_to_dec_hi_v2(val))
        f_hi.append(rf)

    x_q = [q_add_v2((-1, 1), q_norm_v2(2 * k, nx)) for k in range(nx + 1)]
    x_lo = [q_to_dec_lo_v2(x) for x in x_q]
    x_hi = [q_to_dec_hi_v2(x) for x in x_q]
    w1_hi = []
    w2_hi = []
    for id_i in range(nd):
        b = d_q[id_i]
        h = q_sub_v2(d_q[id_i + 1], b)
        b2 = q_mul_v2(b, b)
        bh = q_mul_v2(b, h)
        h2 = q_mul_v2(h, h)
        p1 = q_add_v2(q_mul_v2((3, 2), b2), q_add_v2(bh, q_mul_v2((1, 4), h2)))
        p2 = q_add_v2(q_mul_v2((3, 2), b2), q_add_v2(q_mul_v2((2, 1), bh), q_mul_v2((3, 4), h2)))
        r1 = []
        r2 = []
        for ix in range(nx):
            area = q_mul_v2((1, 2), q_mul_v2(h, q_sub_v2(x_q[ix + 1], x_q[ix])))
            r1.append(q_to_dec_hi_v2(q_mul_v2(area, p1)))
            r2.append(q_to_dec_hi_v2(q_mul_v2(area, p2)))
        w1_hi.append(r1)
        w2_hi.append(r2)

    a2_3_hi = [q_to_dec_hi_v2(q_pow_v2(a_q[ia + 1], 3)) for ia in range(na)]
    return {
        "dims": dims, "t1_q": t_q[:-1], "a2_q": a_q[1:], "a2_3_hi": a2_3_hi,
        "A_lo": A_lo, "B_hi": B_hi, "ov_hi": ov_hi, "z_lo": z_lo, "z_m1_hi": z_m1_hi,
        "f_hi": f_hi, "d_lo": d_lo, "d_hi": d_hi, "x_lo": x_lo, "x_hi": x_hi,
        "w1_hi": w1_hi, "w2_hi": w2_hi,
    }


def check_spike_box_v2(box, sp, n_lo, n_hi, reserve_lo, Kb, Ksb, rho_q, vc_q, coef_q, dball_q):
    i_bin = box["i"]
    j_bin = box["j"]
    if not (isinstance(i_bin, int) and isinstance(j_bin, int) and 0 <= i_bin < j_bin <= 200):
        abort_v2("Invalid spike box bounds")
    k_max = 0
    for b in range(i_bin, j_bin):
        if Ksb[b] > k_max:
            k_max = Ksb[b]
    if k_max == 0:
        return
    P_lo = ddiv_lo_v2((n_lo if n_lo > 0 else 0) + reserve_lo, k_max)

    nt, na, nd, nx, nz = sp["dims"]
    va = q_norm_v2(i_bin, 100)
    vb = q_norm_v2(j_bin, 100)
    s_int = box["s"]
    if not (isinstance(s_int, int) and s_int > 0):
        abort_v2("Spike s must be positive int")
    s_lo = q_to_dec_lo_v2(q_norm_v2(s_int, 1000))
    s_hi = q_to_dec_hi_v2(q_norm_v2(s_int, 1000))
    mode = box["m"]

    if mode == "c":
        c_int = box["c"]
        if not (isinstance(c_int, int) and c_int >= 0):
            abort_v2("Invalid constant c")
        c_cap = q_to_dec_lo_v2(q_norm_v2(c_int, 10000))
    elif mode == "r1":
        qt = box["qt"]
        qa = box["qa"]
        if len(qt) != nt or len(qa) != na:
            abort_v2("Rank-1 witness dimension mismatch")
    elif mode == "f":
        qf = box["q"]
        if len(qf) != nt:
            abort_v2("Full witness dimension mismatch")
    else:
        abort_v2("Unknown spike witness mode")

    t1_q = sp["t1_q"]
    a2_q = sp["a2_q"]
    a2_3_hi = sp["a2_3_hi"]
    A_lo = sp["A_lo"]
    B_hi = sp["B_hi"]
    ov_hi = sp["ov_hi"]
    f_hi = sp["f_hi"]

    paid_lo = 0
    td_hi = [[0] * (nd + 1) for _ in range(nt)]
    for it in range(nt):
        vb_over_t1 = q_div_v2(vb, t1_q[it])
        A_r = A_lo[it]
        B_r = B_hi[it]
        ov_t = ov_hi[it]
        td_r = td_hi[it]
        for ia in range(na):
            if q_gt_v2(q_add_v2(vb_over_t1, a2_q[ia]), dball_q):
                continue
            p_lim = ddiv_lo_v2(P_lo, a2_3_hi[ia])
            if p_lim > DEC_UNIT:
                p_lim = DEC_UNIT
            if p_lim <= 0:
                continue
            if mode == "c":
                qv = c_cap
            elif mode == "r1":
                if qt[it] < 0 or qa[ia] < 0:
                    abort_v2("Negative rank-1 entry")
                qv = (qt[it] * qa[ia] * DEC_UNIT) // (10 ** 8)
            else:
                qe = qf[it][ia]
                if qe < 0:
                    abort_v2("Negative full entry")
                qv = (qe * DEC_UNIT) // 10000
            if qv > p_lim:
                qv = p_lim
            if qv <= 0:
                continue
            paid_lo += dmul_lo_v2(A_r[ia], dmul_lo_v2(qv, 2 * DEC_UNIT - qv))
            w_ta = 2 * dmul_hi_v2(qv, B_r[ia])
            ov_ta = ov_t[ia]
            for id_i in range(nd + 1):
                ov_v = ov_ta[id_i]
                if ov_v > 0:
                    td_r[id_i] += dmul_hi_v2(w_ta, ov_v)

    F_hi = [[0] * nz for _ in range(nd + 1)]
    for id_i in range(nd + 1):
        F_r = F_hi[id_i]
        for it in range(nt):
            v_td = td_hi[it][id_i]
            if v_td == 0:
                continue
            f_r = f_hi[it]
            for iz in range(nz):
                F_r[iz] += dmul_hi_v2(v_td, f_r[iz])

    rho_lo = [q_to_dec_lo_v2(r) for r in rho_q]
    vc_hi = [q_to_dec_hi_v2(v) for v in vc_q]
    coef_lo = [[q_to_dec_lo_v2(c) for c in row] for row in coef_q]
    n_rho = len(rho_q)
    n_vc = len(vc_q)
    va_lo = q_to_dec_lo_v2(va)
    va_hi = q_to_dec_hi_v2(va)
    vb_lo = q_to_dec_lo_v2(vb)
    vb_hi = q_to_dec_hi_v2(vb)
    d_lo = sp["d_lo"]
    d_hi = sp["d_hi"]
    x_lo = sp["x_lo"]
    x_hi = sp["x_hi"]
    z_lo = sp["z_lo"]
    z_m1_hi = sp["z_m1_hi"]
    w1_hi = sp["w1_hi"]
    w2_hi = sp["w2_hi"]

    def d2_lo_dec(r_l, r_h, d_l, d_h, x_l):
        cr = dmul_lo_v2(dmul_lo_v2(r_l, d_l), x_l) if x_l >= 0 else dmul_lo_v2(dmul_hi_v2(r_h, d_h), x_l)
        v = dmul_lo_v2(r_l, r_l) + dmul_lo_v2(d_l, d_l) + 2 * cr
        return v if v > 0 else 0

    loss_hi = 0
    for id_i in range(nd):
        d1_l = d_lo[id_i]
        d1_h = d_hi[id_i]
        d2_l = d_lo[id_i + 1]
        d2_h = d_hi[id_i + 1]
        F1 = F_hi[id_i]
        F2 = F_hi[id_i + 1]
        w1_r = w1_hi[id_i]
        w2_r = w2_hi[id_i]
        for ix in range(nx):
            x1_l = x_lo[ix]
            x2_h = x_hi[ix + 1]
            if x1_l >= 0:
                min2_lo = d2_lo_dec(va_lo, va_hi, d1_l, d1_h, x1_l)
            else:
                om_x1_sq_lo = DEC_UNIT - dmul_hi_v2(-x1_l, -x1_l)
                if om_x1_sq_lo < 0:
                    om_x1_sq_lo = 0
                c_d_lo = dmul_lo_v2(va_lo, -x1_l)
                c_d_hi = dmul_hi_v2(va_hi, -x1_l)
                if c_d_hi <= d1_l:
                    m1 = d2_lo_dec(va_lo, va_hi, d1_l, d1_h, x1_l)
                elif c_d_lo >= d2_h:
                    m1 = d2_lo_dec(va_lo, va_hi, d2_l, d2_h, x1_l)
                else:
                    m1 = dmul_lo_v2(dmul_lo_v2(va_lo, va_lo), om_x1_sq_lo)
                c_r_lo = dmul_lo_v2(d1_l, -x1_l)
                c_r_hi = dmul_hi_v2(d1_h, -x1_l)
                if c_r_hi <= va_lo:
                    m2 = d2_lo_dec(va_lo, va_hi, d1_l, d1_h, x1_l)
                elif c_r_lo >= vb_hi:
                    m2 = d2_lo_dec(vb_lo, vb_hi, d1_l, d1_h, x1_l)
                else:
                    m2 = dmul_lo_v2(dmul_lo_v2(d1_l, d1_l), om_x1_sq_lo)
                min2_lo = m1 if m1 < m2 else m2
            max2_hi = 0
            for rl_c, rh_c in ((va_lo, va_hi), (vb_lo, vb_hi)):
                for dl_c, dh_c in ((d1_l, d1_h), (d2_l, d2_h)):
                    cr = dmul_hi_v2(dmul_hi_v2(rh_c, dh_c), x2_h) if x2_h >= 0 else dmul_hi_v2(dmul_lo_v2(rl_c, dl_c), x2_h)
                    dv = dmul_hi_v2(rh_c, rh_c) + dmul_hi_v2(dh_c, dh_c) + 2 * cr
                    if dv > max2_hi:
                        max2_hi = dv
            lo_dist = dsqrt_lo_v2(min2_lo)
            hi_dist = dsqrt_hi_v2(max2_hi)

            active_r = []
            if hi_dist > 0:
                for ri in range(n_rho):
                    if rho_lo[ri] < hi_dist:
                        continue
                    c_sum = 0
                    c_row = coef_lo[ri]
                    for tc in range(n_vc):
                        if vc_hi[tc] <= lo_dist:
                            c_sum += c_row[tc]
                    if c_sum > 0:
                        co_val = ddiv_lo_v2(c_sum, hi_dist)
                        r_rat = ddiv_lo_v2(rho_lo[ri], hi_dist)
                        cap_val = dmul_lo_v2(dmul_lo_v2(r_rat, r_rat), r_rat)
                        active_r.append((co_val, cap_val))

            b0 = (100 * lo_dist) // DEC_UNIT
            b1 = (100 * hi_dist) // DEC_UNIT
            if b0 < 0:
                b0 = 0
            km_hi = 0
            if b0 < 200:
                lim = b1 if b1 < 199 else 199
                for bb in range(b0, lim + 1):
                    kv = Kb[bb]
                    if kv > km_hi:
                        km_hi = kv

            max_h1 = None
            max_h2 = None
            for iz in range(nz):
                zl = z_lo[iz]
                T_lo = 0
                for co_val, cap_val in active_r:
                    zc = zl if zl < cap_val else cap_val
                    if zc > DEC_UNIT:
                        y_lo = zc - DEC_UNIT
                        T_lo += dmul_lo_v2(co_val, dmul_lo_v2(y_lo, y_lo))
                km_term = dmul_hi_v2(km_hi, z_m1_hi[iz + 1])
                tex_lo = T_lo - km_term if T_lo > km_term else 0
                debit_lo = dmul_lo_v2(s_lo, T_lo) + tex_lo
                h1 = F1[iz] - debit_lo
                h2 = F2[iz] - debit_lo
                if max_h1 is None or h1 > max_h1:
                    max_h1 = h1
                if max_h2 is None or h2 > max_h2:
                    max_h2 = h2
            loss_hi += dmul_hi_v2(w1_r[ix], max_h1) + dmul_hi_v2(w2_r[ix], max_h2)

    rhs_hi = loss_hi + dmul_hi_v2(DEC_UNIT + s_hi, n_hi)
    if paid_lo < rhs_hi:
        abort_v2("Spike box [" + str(i_bin) + "," + str(j_bin) + ") failed")


def check_upper_enclosure_v2(delta_q, ub_q, pi_hi):
    c_q = q_sub_v2((9, 10), delta_q)
    if c_q[0] <= 0 or ub_q[0] <= 0:
        abort_v2("Invalid delta or UB")
    lhs = (c_q[0] ** 3) * 4 * pi_hi * (ub_q[1] ** 3)
    rhs = (ub_q[0] ** 3) * 3 * DEC_HI * (c_q[1] ** 3)
    if not (lhs < rhs):
        abort_v2("Final UB^3 inequality failed")


_STATE_V2 = {}


def setup_pool_v2(state):
    _STATE_V2.clear()
    _STATE_V2.update(state)


def exec_row_job_v2(job):
    idx, row_cfg = job
    st = _STATE_V2
    Phi_lo, n_lo, n_hi, reserve_lo, v_q, Kv_hi, Ks_hi = check_row_v2(
        row_cfg, st["row_tiers"], st["rho_q"], st["vc_q"], st["coef_q"],
        st["mu_q"], st["kappa_q"], st["rs_q"], st["z0_int"], st["r_cut_q"],
        st["delta_q"], st["cos_lo"], st["cos_hi"], st["mesh_n"], st["cap_cache"]
    )
    n_boxes = 0
    if n_hi > 0:
        Kb = bin_profile_v2(v_q, Kv_hi)
        Ksb = bin_profile_v2(v_q, Ks_hi)
        covered = [False] * 200
        spike_models = st["spike_models"]
        for box in row_cfg["spikes"]:
            sti = box["st"]
            if not (isinstance(sti, int) and 0 <= sti < len(spike_models)):
                abort_v2("Invalid spike tier")
            check_spike_box_v2(box, spike_models[sti], n_lo, n_hi, reserve_lo,
                               Kb, Ksb, st["rho_q"], st["vc_q"], st["coef_q"], st["dball_q"])
            for b in range(box["i"], box["j"]):
                covered[b] = True
            n_boxes += 1
        for b in range(200):
            if Ksb[b] > 0 and not covered[b]:
                abort_v2("Uncovered spike bin " + str(b) + " at row " + str(idx))
    return idx, Phi_lo, n_boxes


def main():
    t_start = time.time()
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    serial_mode = "--serial" in sys.argv[1:]
    cert_path = Path(args[0]) if args else Path(__file__).resolve().parent.joinpath("c116a_certificate.json")
    raw = cert_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"), parse_float=forbid_float_v2, parse_constant=forbid_const_v2)

    if data.get("schema") != "c116a_lieb_oxford_exact_cert_v1":
        abort_v2("Unexpected schema")

    delta_q = q_parse_v2(data["delta"])
    ub_q = q_parse_v2(data["upper_bound"])
    mu_q = q_parse_v2(data["mu"])
    kappa_q = q_parse_v2(data["kappa"])
    rs_q = q_parse_v2(data["rs"])
    z0_int = data["z0"]
    dball_q = q_parse_v2(data["dball"])
    r_cut_q = q_parse_v2(data["r_cut"])
    tau_q = q_parse_v2(data["tau"])

    if not (isinstance(z0_int, int) and z0_int == 5):
        abort_v2("Expected z0 == 5")
    if not (q_eq_v2(mu_q, (4, 100000)) and q_eq_v2(dball_q, (7, 2)) and q_eq_v2(r_cut_q, (27, 25))):
        abort_v2("Unsupported core parameters")
    if not (2 * rs_q[0] * rs_q[0] > 3 * rs_q[1] * rs_q[1]):
        abort_v2("rs^2 <= 3/2")
    if not (170997 ** 3 < 5 * (100000 ** 3)):
        abort_v2("170997/100000 cube check failed")

    # Stage 1: Stormer-Gauss pi & Rogers kappa
    pi_lo, pi_hi = stormer_pi_bounds_v2()
    check_rogers_kappa_v2(kappa_q, pi_hi)
    print("[V2] Stage 1 PASS: Stormer-Gauss pi & Rogers kappa <", q_str_v2(kappa_q), flush=True)

    # Stage 2: Pure-integer de Casteljau Lemma 1 variance verification
    n_uniq = check_variance_v2(data["variance"], tau_q)
    print("[V2] Stage 2 PASS: Lemma 1 de Casteljau variance N=" + str(data["variance"]["N"]) +
          " tau=" + q_str_v2(tau_q) + " (" + str(n_uniq) + " unique pairs) in " +
          str(int(time.time() - t_start)) + "s", flush=True)

    # Stage 3: Exact rational Lemma 3 pair budget
    rho_q = [q_parse_v2(x) for x in data["rho"]]
    vc_q = [q_parse_v2(x) for x in data["vc"]]
    share = data["share"]
    coef_q = check_budget_v2(rho_q, vc_q, share, tau_q)
    print("[V2] Stage 3 PASS: Lemma 3 exact pair budget", flush=True)

    # Stage 4: Validate global coverage & precompute cap deficits, cos table, spike meshes
    rows = data["rows"]
    row_tiers = data["row_tiers"]
    if len(rows) < 2:
        abort_v2("Too few rows")
    prev_rp = (0, 1)
    cap_cache = {}
    for idx, row_cfg in enumerate(rows):
        rp_i = q_parse_v2(row_cfg["rp"])
        bp_i = q_parse_v2(row_cfg["bp"])
        m_in_i = q_parse_v2(row_cfg["m_in"])
        m_out_i = q_parse_v2(row_cfg["m_out"])
        if idx == 0:
            if not (q_eq_v2(bp_i, (0, 1)) and q_gt_v2(rp_i, (0, 1)) and q_lt_v2(rp_i, (1, 1))):
                abort_v2("Row 0 invalid")
        else:
            if not (q_eq_v2(bp_i, prev_rp) and q_ge_v2(rp_i, (0, 1)) and q_lt_v2(rp_i, bp_i)):
                abort_v2("Row coverage error at " + str(idx))
        prev_rp = rp_i
        if q_gt_v2(rp_i, (0, 1)) and q_gt_v2(q_mul_v2(rs_q, rp_i), r_cut_q) and q_gt_v2(m_in_i, m_out_i):
            t_int = (1000 * r_cut_q[0] * rp_i[1]) // (r_cut_q[1] * rp_i[0])
            rogers_cap_v2(t_int, 1000, 320, cap_cache)
    if not q_eq_v2(prev_rp, (0, 1)):
        abort_v2("Last row must end at rp = 0")

    check_upper_enclosure_v2(delta_q, ub_q, pi_hi)

    cos_lo, cos_hi, mesh_n = build_cos_table_v2(pi_lo, pi_hi, 24576)
    spike_models = [init_spike_mesh_v2(dims, tau_q, dball_q, z0_int) for dims in data["spike_tiers"]]
    state = {
        "row_tiers": row_tiers, "rho_q": rho_q, "vc_q": vc_q, "coef_q": coef_q,
        "mu_q": mu_q, "kappa_q": kappa_q, "rs_q": rs_q, "z0_int": z0_int,
        "r_cut_q": r_cut_q, "delta_q": delta_q, "dball_q": dball_q,
        "cos_lo": cos_lo, "cos_hi": cos_hi, "mesh_n": mesh_n,
        "cap_cache": cap_cache, "spike_models": spike_models,
    }

    # Stage 5 & 6: Direct row-major verification across worker pool (natural order in --serial)
    n_procs = 1 if serial_mode or len(rows) <= 4 else min(16, os.cpu_count() or 1)
    jobs = list(enumerate(rows)) if n_procs == 1 else sorted(enumerate(rows), key=lambda kv: (-kv[1]["tier"], kv[0]))
    total_boxes = 0
    if n_procs == 1:
        setup_pool_v2(state)
        for job in jobs:
            _, _, nb = exec_row_job_v2(job)
            total_boxes += nb
    else:
        with mp.Pool(processes=n_procs, initializer=setup_pool_v2, initargs=(state,)) as pool:
            for _, _, nb in pool.imap_unordered(exec_row_job_v2, jobs):
                total_boxes += nb

    # Stage 7: Final Stormer-Gauss cube-root enclosure
    check_upper_enclosure_v2(delta_q, ub_q, pi_hi)

    elapsed = int(time.time() - t_start)
    print("[V2] ALL 7 STAGES PASS (" + str(elapsed) + "s): cert=" + cert_path.name +
          " sha256=" + sha[:16] + "... rows=" + str(len(rows)) +
          " boxes=" + str(total_boxes) + " delta=" + q_str_v2(delta_q) +
          " C_LO<" + q_str_v2(ub_q), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write(str(exc) + "\n")
        sys.exit(1)
