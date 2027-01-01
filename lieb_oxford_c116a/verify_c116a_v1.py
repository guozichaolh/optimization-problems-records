#!/usr/bin/env python3
"""Independent zero-float pure-stdlib Verifier V1 for the Lieb-Oxford constant C_116a.

Mathematical scope:
  Verifies the complete conditional upper bound C_LO <= (9/10 - delta) * (4*pi/3)^(1/3) < UB
  under the Palsson-Lieb-Oxford radial-density reduction (P1)-(P4), comprising:
    1. Exact Machin 2-term pi enclosure and first-principles proof of Rogers constant kappa.
    2. Exact rational Bernstein-subdivision verification of the N-bin Lemma 1 variance inequality.
    3. Exact rational verification of the Lemma 3 pair-weight budget (total and short-range).
    4. Exact integer Rogers simplex radial-cap deficit computation (n = 256).
    5. Exact 64-bit binary fixed-point outward-rounded row verification (c-band prefix sums,
       16384-entry degree-24 Taylor cosine table) covering beta in [0, infinity).
    6. Exact 64-bit binary fixed-point single-pass verification of all spike-box witnesses.
    7. Exact Machin cube-root enclosure of (9/10 - delta) * (4*pi/3)^(1/3) < UB.

Architecture (V1):
  - Pure Python 3 stdlib only (bisect, fractions, hashlib, json, pathlib, sys, time).
  - Zero float literals, zero ast.Div (/), zero assert, zero math/numpy/scipy.
  - Rejects any JSON float or NaN/Infinity constant on load.
"""

from bisect import bisect_left, bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import sys
import time


BITS_V1 = 64
ONE_V1 = 1 << BITS_V1
HI_BITS_V1 = 128
HI_ONE_V1 = 1 << HI_BITS_V1


def fail_v1(msg):
    raise RuntimeError("V1 FAIL: " + msg)


def reject_json_float_v1(token):
    raise ValueError("Forbidden float literal in certificate JSON: " + token)


def reject_json_const_v1(token):
    raise ValueError("Forbidden JSON constant in certificate JSON: " + token)


def parse_frac_v1(text):
    if not isinstance(text, str):
        fail_v1("Expected rational string, got " + type(text).__name__)
    parts = text.split("/")
    if len(parts) == 1:
        num = int(parts[0])
        return Fraction(num, 1)
    if len(parts) == 2:
        num = int(parts[0])
        den = int(parts[1])
        if den <= 0:
            fail_v1("Non-positive denominator in " + text)
        return Fraction(num, den)
    fail_v1("Malformed rational string: " + text)


def comb_int_v1(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def isqrt_newton_v1(n):
    if n < 0:
        fail_v1("Square root of negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def isqrt_ceil_v1(n):
    if n <= 0:
        return 0
    r = isqrt_newton_v1(n)
    return r if r * r == n else r + 1


def icbrt_newton_v1(n):
    if n < 0:
        fail_v1("Cube root of negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            while (x + 1) ** 3 <= n:
                x += 1
            while x ** 3 > n:
                x -= 1
            return x
        x = y


def ceil_div_v1(num, den):
    if den <= 0:
        fail_v1("Non-positive divisor in ceil_div_v1")
    return -((-num) // den)


def frac_to_lo_v1(fr):
    return (fr.numerator * ONE_V1) // fr.denominator


def frac_to_hi_v1(fr):
    return ceil_div_v1(fr.numerator * ONE_V1, fr.denominator)


def fmul_lo_v1(a, b):
    return (a * b) >> BITS_V1


def fmul_hi_v1(a, b):
    return -((-a * b) >> BITS_V1)


def fdiv_lo_v1(a, b):
    if b <= 0:
        fail_v1("Non-positive divisor in fdiv_lo_v1")
    return (a << BITS_V1) // b


def fdiv_hi_v1(a, b):
    if b <= 0:
        fail_v1("Non-positive divisor in fdiv_hi_v1")
    return -((-(a << BITS_V1)) // b)


def fsqrt_lo_v1(a):
    if a <= 0:
        return 0
    return isqrt_newton_v1(a << BITS_V1)


def fsqrt_hi_v1(a):
    if a <= 0:
        return 0
    return isqrt_ceil_v1(a << BITS_V1)


def machin_pi_bounds_v1():
    """Machin 2-term pi = 16*atan(1/5) - 4*atan(1/239) at 128-bit precision."""
    def atan_inv_bounds(k, n_pairs):
        lo = 0
        hi = 0
        pwr = k
        k2 = k * k
        for j in range(2 * n_pairs):
            d = pwr * (2 * j + 1)
            if j % 2 == 0:
                lo += HI_ONE_V1 // d
                hi += ceil_div_v1(HI_ONE_V1, d)
            else:
                lo -= ceil_div_v1(HI_ONE_V1, d)
                hi -= HI_ONE_V1 // d
            pwr *= k2
        rem = ceil_div_v1(HI_ONE_V1, pwr * (4 * n_pairs + 1))
        return lo, hi + rem

    l5, h5 = atan_inv_bounds(5, 36)
    l239, h239 = atan_inv_bounds(239, 14)
    pi_lo = 16 * l5 - 4 * h239
    pi_hi = 16 * h5 - 4 * l239
    if not (3 * HI_ONE_V1 < pi_lo < pi_hi < 4 * HI_ONE_V1):
        fail_v1("Machin pi sanity check failed")
    return pi_lo, pi_hi


def verify_rogers_kappa_v1(kappa_fr, pi_hi):
    """Prove exact Rogers constant 6*sqrt(2)*(pi/3 - atan(sqrt(2))) < kappa_fr."""
    s2_hi = isqrt_ceil_v1(2 * HI_ONE_V1 * HI_ONE_V1)
    t_lo = 3 * HI_ONE_V1 - 2 * s2_hi
    if t_lo <= 0 or t_lo >= HI_ONE_V1:
        fail_v1("Invalid t_lo = 3 - 2*sqrt(2) bound")
    # Alternating series for atan(t_lo): even number of terms -> strict lower bound!
    t2_lo = (t_lo * t_lo) >> HI_BITS_V1
    t2_hi = ceil_div_v1(t_lo * t_lo, HI_ONE_V1)
    # Track exact bounds on t_lo^(2k+1): even k adds positive term (need lower bound),
    # odd k subtracts positive term (need upper bound).
    p_lo = t_lo
    p_hi = t_lo
    atan_lo = 0
    for k in range(44):
        d = 2 * k + 1
        if k % 2 == 0:
            atan_lo += p_lo // d
        else:
            atan_lo -= ceil_div_v1(p_hi, d)
        p_lo = (p_lo * t2_lo) >> HI_BITS_V1
        p_hi = ceil_div_v1(p_hi * t2_hi, HI_ONE_V1)
    diff_hi = ceil_div_v1(pi_hi, 12) - atan_lo
    if diff_hi <= 0:
        fail_v1("Invalid pi/12 - atan(3-2*sqrt(2)) bound")
    kappa_hi = ceil_div_v1(6 * s2_hi * diff_hi, HI_ONE_V1)
    if not (kappa_hi * kappa_fr.denominator < kappa_fr.numerator * HI_ONE_V1):
        fail_v1("Certified kappa does not strictly upper-bound Rogers constant")
    return kappa_hi


def poly_add_v1(*polys):
    m = 0
    for p in polys:
        if len(p) > m:
            m = len(p)
    out = []
    for i in range(m):
        s = Fraction(0)
        for p in polys:
            if i < len(p):
                s += p[i]
        out.append(s)
    return out


def poly_scale_v1(c, p):
    return [c * x for x in p]


def poly_mul_v1(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_mon_v1(c, deg):
    return [Fraction(0)] * deg + [Fraction(c)]


def poly_eval_v1(p, x):
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def bernstein_coeffs_v1(p, a, b):
    q = [Fraction(0)]
    lin = [a, b - a]
    for c in reversed(p):
        q = poly_add_v1(poly_mul_v1(q, lin), [c])
    n = len(p) - 1
    out = []
    for j in range(n + 1):
        s = Fraction(0)
        for k in range(j + 1):
            s += Fraction(comb_int_v1(j, k), comb_int_v1(n, k)) * q[k]
        out.append(s)
    return out


def bernstein_cover_v1(pred, a, b, depth):
    if pred(a, b):
        return True
    if depth <= 0:
        return False
    m = (a + b) * Fraction(1, 2)
    return bernstein_cover_v1(pred, a, m, depth - 1) and bernstein_cover_v1(pred, m, b, depth - 1)


def verify_variance_v1(var_cfg, tau_fr):
    n_bins = var_cfg["N"]
    scale = var_cfg["scale"]
    table = var_cfg["table"]
    if not isinstance(n_bins, int) or n_bins < 1 or not isinstance(scale, int) or scale <= 0:
        fail_v1("Invalid variance N or scale")
    if len(table) != n_bins:
        fail_v1("Variance table row count mismatch")
    param = {}
    unique_pairs = set()
    for i, row in enumerate(table):
        if len(row) != n_bins - i:
            fail_v1("Variance table triangle shape mismatch at row " + str(i))
        for off, pair in enumerate(row):
            if len(pair) != 2 or not isinstance(pair[0], int) or not isinstance(pair[1], int):
                fail_v1("Malformed variance entry")
            ef = Fraction(pair[0], scale)
            lf = Fraction(pair[1], scale)
            param[(i, i + off)] = (ef, lf)
            unique_pairs.add((ef, lf))

    # Pointwise check on all unique (e, l) pairs
    half = Fraction(1, 2)
    zero = Fraction(0)
    one = Fraction(1)
    for ef, lf in unique_pairs:
        if not (zero < ef <= half and lf >= zero):
            fail_v1("Variance (e, l) out of valid domain")
        p = poly_add_v1(poly_mul_v1([one - ef + 2 * lf, lf], [one, -2, one]), poly_mon_v1(ef, 2))
        ps = [p, poly_add_v1(p, poly_mon_v1(Fraction(-1, 2), 2)), poly_mon_v1(lf, 3)]

        def pt_test(a, b, ps_loc=ps):
            b0 = bernstein_coeffs_v1(ps_loc[0], a, b)
            b1 = bernstein_coeffs_v1(ps_loc[1], a, b)
            b2 = bernstein_coeffs_v1(ps_loc[2], a, b)
            for u, v, w in zip(b0, b1, b2):
                if u < 0 or w < 0 or (v < 0 and v * v > u * w):
                    return False
            return True

        if not bernstein_cover_v1(pt_test, zero, one, 14):
            fail_v1("Variance pointwise Bernstein check failed")

    # Integrated polynomial positivity across all N bins
    grid = [Fraction(i, n_bins) for i in range(n_bins + 1)]
    F = [zero, Fraction(3, 2), zero, Fraction(-1, 2)]
    g = poly_add_v1([one], poly_scale_v1(-one, F))
    M = poly_add_v1(poly_mon_v1(Fraction(9, 8), 4), poly_mon_v1(Fraction(-1, 4), 6))
    N_p = poly_add_v1(poly_mon_v1(one, 3), poly_scale_v1(-one, M))
    c1 = (one - tau_fr) - (one - tau_fr ** 5) * Fraction(1, 5)
    tau_inv2 = Fraction(tau_fr.denominator * tau_fr.denominator, tau_fr.numerator * tau_fr.numerator)
    c2 = -one + (tau_inv2 + tau_fr * tau_fr) * Fraction(1, 2)
    low_p = poly_add_v1(poly_mon_v1(Fraction(3, 4) * c1, 6), poly_mon_v1(-c2 * Fraction(1, 2), 9))
    q = Fraction(1, 4)
    high_p = poly_add_v1(
        [q * (tau_fr ** 11 * Fraction(1, 11) - tau_fr ** 7 * Fraction(1, 7))],
        poly_mon_v1(q * (Fraction(1, 7) - 4), 7),
        poly_mon_v1(q * (Fraction(3, 5) - Fraction(1, 11) - 1), 11),
        poly_mon_v1(q * Fraction(12, 5), 6),
        poly_mon_v1(q * 2, 9),
    )
    if poly_eval_v1(low_p, tau_fr) != poly_eval_v1(high_p, tau_fr):
        fail_v1("Variance low/high continuity mismatch at tau")

    m_vals = [poly_eval_v1(M, x) for x in grid]
    n_vals = [poly_eval_v1(N_p, x) for x in grid]
    integral = zero
    for i in range(n_bins):
        a = grid[i]
        b = grid[i + 1]
        K_p = [zero]
        L_p = [zero]
        for j in range(i, n_bins):
            ef, lf = param[(i, j)]
            if i == j:
                h = poly_add_v1([n_vals[j + 1]], poly_scale_v1(-one, N_p))
            else:
                h = [n_vals[j + 1] - n_vals[j]]
            K_p = poly_add_v1(K_p, poly_scale_v1(2 * (one - ef), poly_mul_v1(F, h)))
            L_p = poly_add_v1(L_p, poly_scale_v1(2 * lf, poly_mul_v1(F, h)))
        for j in range(i + 1):
            ef, _ = param[(j, i)]
            if i == j:
                h = poly_add_v1(M, [-m_vals[j]])
            else:
                h = [m_vals[j + 1] - m_vals[j]]
            K_p = poly_add_v1(K_p, poly_scale_v1(2 * ef, poly_mul_v1(g, h)))
        U_p = [zero] * 5 + [3 * c * Fraction(1, idx + 5) for idx, c in enumerate(K_p)]
        U_p[0] = integral - poly_eval_v1(U_p, a)
        integral = poly_eval_v1(U_p, b)
        S_p = poly_add_v1(U_p, poly_mul_v1(poly_mon_v1(Fraction(3, 4), 5), L_p))
        pieces = [(a, min(b, tau_fr), low_p), (max(a, tau_fr), b, high_p)]
        for lo, hi, V_p in pieces:
            if lo >= hi:
                continue
            P_p = poly_add_v1(V_p, poly_scale_v1(-one, S_p))
            if lo == zero:
                for c0 in P_p[:6]:
                    if c0 != zero:
                        fail_v1("Variance bin 0 leading terms non-zero")
                P_p = P_p[6:]

            def pos_test(la, lb, poly_loc=P_p):
                bs = bernstein_coeffs_v1(poly_loc, la, lb)
                for bv in bs:
                    if bv <= 0:
                        return False
                return True

            if not bernstein_cover_v1(pos_test, lo, hi, 14):
                fail_v1("Variance positivity failed on bin " + str(i))
    return len(unique_pairs)


def verify_budget_v1(rho_fr, vc_fr, share, tau_fr):
    def q_budget(t):
        return Fraction(3, 10) * (t ** 3 * Fraction(1, 3) - t ** 7 * Fraction(1, 7))

    if len(share) != len(rho_fr):
        fail_v1("Share row count mismatch")
    for r in rho_fr:
        if r < Fraction(27, 25):
            fail_v1("Rho below 27/25")
    for v in vc_fr:
        if v < 0:
            fail_v1("Negative vc threshold")
    total_share = 0
    for row in share:
        if len(row) != len(vc_fr):
            fail_v1("Share col count mismatch")
        for s in row:
            if not isinstance(s, int) or s < 0:
                fail_v1("Negative or non-int share entry")
            total_share += s
    if total_share != 10000:
        fail_v1("Share sum must equal 10000")

    b_total = q_budget(tau_fr)
    b_short = q_budget(Fraction(27, 50))
    coef_fr = []
    tot_w = Fraction(0)
    short_w = Fraction(0)
    for r, row in zip(rho_fr, share):
        r2 = r * r
        r4 = r2 * r2
        c_row = []
        for s in row:
            cbar = Fraction(s, 10000) * b_total * Fraction(r2.denominator, r2.numerator)
            cf = Fraction(2, 3) * cbar * Fraction(r2.denominator, r2.numerator)
            c_row.append(cf)
            w = cf * r4 * Fraction(3, 2)
            tot_w += w
            if r < Fraction(6, 5):
                short_w += w
        coef_fr.append(c_row)
    if tot_w > b_total or short_w > b_short:
        fail_v1("Pair budget violated")
    return coef_fr


def build_cos_table_v1(pi_lo, pi_hi, mesh_n):
    """Exact outward brackets [cos_lo[j], cos_hi[j]] for cos(pi*j/mesh_n) via deg-24 Taylor."""
    cos_lo = [0] * (mesh_n + 1)
    cos_hi = [0] * (mesh_n + 1)
    cos_lo[0] = ONE_V1
    cos_hi[0] = ONE_V1
    cos_lo[mesh_n] = -ONE_V1
    cos_hi[mesh_n] = -ONE_V1
    half_n = mesh_n // 2
    cos_lo[half_n] = 0
    cos_hi[half_n] = 0
    # Compute j = 1..half_n-1 on [0, pi/2) where cos(x) > 0, then mirror!
    # For x <= pi/2 < 1.58, degree-24 alternating Taylor has remainder < 1.58^26/26! < 4e-22 << 2^-64!
    fact = [1] * 27
    for k in range(1, 27):
        fact[k] = fact[k - 1] * k
    for j in range(1, half_n):
        x_lo = (pi_lo * j) // (mesh_n * (1 << (HI_BITS_V1 - BITS_V1)))
        x_hi = ceil_div_v1(pi_hi * j, mesh_n * (1 << (HI_BITS_V1 - BITS_V1)))
        # Wait: compute in 128-bit for zero drift, then round outward to 64-bit!
        xh_lo = (pi_lo * j) // mesh_n
        xh_hi = ceil_div_v1(pi_hi * j, mesh_n)
        x2_lo = (xh_lo * xh_lo) >> HI_BITS_V1
        x2_hi = ceil_div_v1(xh_hi * xh_hi, HI_ONE_V1)
        p_lo = HI_ONE_V1
        p_hi = HI_ONE_V1
        s_lo = HI_ONE_V1
        s_hi = HI_ONE_V1
        for k in range(1, 13):
            p_lo = (p_lo * x2_lo) >> HI_BITS_V1
            p_hi = ceil_div_v1(p_hi * x2_hi, HI_ONE_V1)
            f2k = fact[2 * k]
            if k % 2 == 1:
                s_lo -= ceil_div_v1(p_hi, f2k)
                s_hi -= p_lo // f2k
            else:
                s_lo += p_lo // f2k
                s_hi += ceil_div_v1(p_hi, f2k)
        # k = 12 was positive (+x^24/24!), next term k = 13 is negative (-x^26/26!).
        # So s_hi is already an upper bound; subtract x^26/26! from s_lo!
        p26_hi = ceil_div_v1(p_hi * x2_hi, HI_ONE_V1)
        s_lo -= ceil_div_v1(p26_hi, fact[26])
        shift = HI_BITS_V1 - BITS_V1
        c_lo = s_lo >> shift
        c_hi = ceil_div_v1(s_hi, 1 << shift)
        cos_lo[j] = c_lo
        cos_hi[j] = c_hi
        cos_lo[mesh_n - j] = -c_hi
        cos_hi[mesh_n - j] = -c_lo
    # Verify strict monotonic decrease
    for j in range(mesh_n):
        if not (cos_lo[j] > cos_lo[j + 1] and cos_hi[j] > cos_hi[j + 1]):
            fail_v1("Cosine table monotonicity failed at index " + str(j))
    # Build reversed negative lists for bisect: neg_cos_hi[j] = -cos_hi[j] (strictly increasing!)
    neg_cos_hi = [-x for x in cos_hi]
    neg_cos_lo = [-x for x in cos_lo]
    return neg_cos_hi, neg_cos_lo, mesh_n


def angle_hi_v1(t_lo, neg_cos_hi, mesh_n):
    """Upper bound on arccos(t)/pi for t >= t_lo: smallest j with cos_hi[j] <= t_lo."""
    if t_lo >= ONE_V1:
        return 0
    if t_lo <= -ONE_V1:
        return ONE_V1
    # cos_hi[j] <= t_lo  <=>  -cos_hi[j] >= -t_lo
    j = bisect_left(neg_cos_hi, -t_lo)
    if j >= mesh_n:
        return ONE_V1
    return ceil_div_v1(j * ONE_V1, mesh_n)


def angle_lo_v1(t_hi, neg_cos_lo, mesh_n):
    """Lower bound on arccos(t)/pi for t <= t_hi: largest j with cos_lo[j] >= t_hi."""
    if t_hi <= -ONE_V1:
        return ONE_V1
    if t_hi >= ONE_V1:
        return 0
    # cos_lo[j] >= t_hi  <=>  -cos_lo[j] <= -t_hi
    j = bisect_right(neg_cos_lo, -t_hi) - 1
    if j <= 0:
        return 0
    return (j * ONE_V1) // mesh_n


def thr_lo_fast_v1(c_lo, xc_hi, s_lo, s_hi):
    a_lo = c_lo - xc_hi
    if a_lo > 0:
        if a_lo >= s_hi:
            return ONE_V1
        return (a_lo << BITS_V1) // s_hi
    if a_lo < 0:
        if s_lo == 0 or -a_lo >= s_lo:
            return -ONE_V1
        return (a_lo << BITS_V1) // s_lo
    return 0


def thr_hi_fast_v1(c_hi, xc_lo, s_lo, s_hi):
    a_hi = c_hi - xc_lo
    if a_hi > 0:
        if s_lo == 0 or a_hi >= s_lo:
            return ONE_V1
        return -((-(a_hi << BITS_V1)) // s_lo)
    if a_hi < 0:
        if -a_hi >= s_hi:
            return -ONE_V1
        return -((-(a_hi << BITS_V1)) // s_hi)
    return 0


def share_up_fast_v1(c_lo, xa_lo, xb_lo, xb_hi, ca_lo, cb_lo, cb_hi,
                     xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                     xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                     xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                     om_xb2_hi, om_cb2_hi, neg_cos_hi, mesh_n):
    if c_lo >= ONE_V1:
        return 0
    t = thr_lo_fast_v1(c_lo, xb_cb_h, s_xb_cb_l, s_xb_cb_h)
    t2 = thr_lo_fast_v1(c_lo, xb_ca_h, s_xb_ca_l, s_xb_ca_h)
    if t2 < t:
        t = t2
    t3 = thr_lo_fast_v1(c_lo, xa_cb_h, s_xa_cb_l, s_xa_cb_h)
    if t3 < t:
        t = t3
    if c_lo > xb_lo:
        if ((ca_lo * c_lo) >> BITS_V1) <= xb_hi and xb_lo <= -((-cb_hi * c_lo) >> BITS_V1):
            num = ((c_lo * c_lo) >> BITS_V1) - (-((-xb_hi * xb_hi) >> BITS_V1))
            te = fsqrt_lo_v1((num << BITS_V1) // om_xb2_hi) if (num > 0 and om_xb2_hi > 0) else 0
            if te < t:
                t = te
    if cb_hi > 0 and c_lo > cb_lo:
        if ((xa_lo * c_lo) >> BITS_V1) <= cb_hi and cb_lo <= -((-xb_hi * c_lo) >> BITS_V1):
            num = ((c_lo * c_lo) >> BITS_V1) - (-((-cb_hi * cb_hi) >> BITS_V1))
            te = fsqrt_lo_v1((num << BITS_V1) // om_cb2_hi) if (num > 0 and om_cb2_hi > 0) else 0
            if te < t:
                t = te
    return angle_hi_v1(t, neg_cos_hi, mesh_n)


def share_low_fast_v1(c_hi, xa_ca_l, s_xa_ca_l, s_xa_ca_h,
                      xa_cb_l, s_xa_cb_l, s_xa_cb_h,
                      xb_ca_l, s_xb_ca_l, s_xb_ca_h,
                      xb_cb_l, s_xb_cb_l, s_xb_cb_h, neg_cos_lo, mesh_n):
    t = thr_hi_fast_v1(c_hi, xa_ca_l, s_xa_ca_l, s_xa_ca_h)
    t2 = thr_hi_fast_v1(c_hi, xa_cb_l, s_xa_cb_l, s_xa_cb_h)
    if t2 > t:
        t = t2
    t3 = thr_hi_fast_v1(c_hi, xb_ca_l, s_xb_ca_l, s_xb_ca_h)
    if t3 > t:
        t = t3
    t4 = thr_hi_fast_v1(c_hi, xb_cb_l, s_xb_cb_l, s_xb_cb_h)
    if t4 > t:
        t = t4
    return angle_lo_v1(t, neg_cos_lo, mesh_n)


def radial_cap_deficit_v1(t_num, t_den, n_mesh, cache):
    """Rigorous rational upper bound on Rogers radial-cap deficit H(T) with n_mesh = 256."""
    key = (t_num, t_den)
    if key in cache:
        return cache[key]
    unit = 10 ** 9
    unit2 = unit * unit
    d_sum = 0
    n2 = n_mesh * n_mesh
    num_base = 6 * n2 * t_num * t_num
    num_base3 = num_base * num_base * num_base
    den_base = t_den * t_den
    for a in range(1, n_mesh + 1):
        base_a = 6 * n2 + 2 * a * a
        for b in range(1, a + 1):
            k = base_a + b * b
            dk = den_base * k
            if dk <= num_base:
                continue
            dk3 = dk * dk * dk
            v = isqrt_newton_v1((unit2 * num_base3) // dk3)
            d_sum += (unit - v) * (1 if a == b else 2)
    res = Fraction(d_sum, n2 * unit)
    cache[key] = res
    return res


def exact_c_nodes_v1(nth):
    """Exact rational partition u_j = 2*j/nth - 1, c_j = u_j*(3 - u_j^2)/2 in [-1, 1]."""
    out = []
    for j in range(nth + 1):
        u = Fraction(2 * j - nth, nth)
        c = u * (3 - u * u) * Fraction(1, 2)
        out.append(c)
    if out[0] != Fraction(-1) or out[-1] != Fraction(1):
        fail_v1("Invalid c-grid endpoints")
    for j in range(nth):
        if not (out[j] < out[j + 1]):
            fail_v1("Non-increasing c-grid")
    return out


def verify_row_v1(row_cfg, tiers, rho_fr, vc_fr, coef_fr, mu_fr, kappa_fr, rs_fr, z0_int, r_cut_fr,
                  delta_fr, neg_cos_hi, neg_cos_lo, mesh_n, cap_cache):
    rp = parse_frac_v1(row_cfg["rp"])
    bp = parse_frac_v1(row_cfg["bp"])
    rmax = parse_frac_v1(row_cfg["rmax"])
    lam = parse_frac_v1(row_cfg["lam"])
    y0 = parse_frac_v1(row_cfg["y0"])
    y1 = parse_frac_v1(row_cfg["y1"])
    m_in = parse_frac_v1(row_cfg["m_in"])
    m_out = parse_frac_v1(row_cfg["m_out"])
    ti = row_cfg["tier"]
    if not (isinstance(ti, int) and 0 <= ti < len(tiers)):
        fail_v1("Invalid row tier index")
    n0, n1, n2, nth, nr = tiers[ti]
    end_fr = rs_fr * rp

    if not (Fraction(0) <= rp < Fraction(1) and Fraction(0) <= m_out <= m_in <= Fraction(1)):
        fail_v1("Invalid rp or m_in/m_out bounds")
    if bp > 0:
        if not (rp < bp < rmax < Fraction(1) and Fraction(0) < lam <= Fraction(1) and nr >= 1):
            fail_v1("Invalid row bp/rmax/lam parameters")

    # Exact rational v-grid
    v_set = set()
    for k in range(n0 + 1):
        v_set.add(Fraction(3 * k, 4 * n0))
    for k in range(n1 + 1):
        v_set.add(Fraction(3, 4) + Fraction(6 * k, 5 * n1))
    for k in range(n2 + 1):
        v_set.add(Fraction(39, 20) + Fraction(k, 20 * n2))
    two_fr = Fraction(2)
    for r in rho_fr:
        if r < two_fr:
            v_set.add(r)
    for vc in vc_fr:
        if vc < two_fr:
            v_set.add(vc)
    for sp_pt in (rp, end_fr, 2 * rmax, r_cut_fr):
        if Fraction(0) <= sp_pt <= two_fr:
            v_set.add(sp_pt)
    v_fr = sorted(v_set)
    if v_fr[0] != Fraction(0) or v_fr[-1] != two_fr:
        fail_v1("Invalid v-grid endpoints")
    nv = len(v_fr) - 1

    c_fr = exact_c_nodes_v1(nth)
    c_lo = [frac_to_lo_v1(x) for x in c_fr]
    c_hi = [frac_to_hi_v1(x) for x in c_fr]
    om_c2_lo = []
    om_c2_hi = []
    sin_c_lo = []
    sin_c_hi = []
    for k in range(nth + 1):
        x2_fr = Fraction(1) - c_fr[k] * c_fr[k]
        ol = frac_to_lo_v1(x2_fr)
        oh = frac_to_hi_v1(x2_fr)
        om_c2_lo.append(ol)
        om_c2_hi.append(oh)
        sin_c_lo.append(fsqrt_lo_v1(ol))
        sin_c_hi.append(fsqrt_hi_v1(oh))

    # Precompute cell polar metadata for c_j = [c_fr[j], c_fr[j+1]]
    ca_lo_arr = c_lo[:-1]
    ca_hi_arr = c_hi[:-1]
    cb_lo_arr = c_lo[1:]
    cb_hi_arr = c_hi[1:]
    om_cb2_hi = om_c2_hi[1:]
    sca_lo = sin_c_lo[:-1]
    sca_hi = sin_c_hi[:-1]
    scb_lo = sin_c_lo[1:]
    scb_hi = sin_c_hi[1:]
    sin_p_hi = []
    for j in range(nth):
        if c_fr[j] <= 0 <= c_fr[j + 1]:
            sin_p_hi.append(ONE_V1)
        else:
            p_min = c_fr[j] if c_fr[j] > 0 else -c_fr[j + 1]
            sin_p_hi.append(fsqrt_hi_v1(frac_to_hi_v1(Fraction(1) - p_min * p_min)))

    v1_fr = v_fr[:-1]
    v2_fr = v_fr[1:]
    v1_lo = [frac_to_lo_v1(x) for x in v1_fr]
    v2_hi = [frac_to_hi_v1(x) for x in v2_fr]
    big_lo = [x >> 1 for x in v1_lo]

    # Exact outward volumes: vol = (v2^3 - v1^3) * (cb - ca) / 2
    dv3_lo = [frac_to_lo_v1(v2_fr[i] ** 3 - v1_fr[i] ** 3) for i in range(nv)]
    dv3_hi = [frac_to_hi_v1(v2_fr[i] ** 3 - v1_fr[i] ** 3) for i in range(nv)]
    dc2_lo = [frac_to_lo_v1((c_fr[j + 1] - c_fr[j]) * Fraction(1, 2)) for j in range(nth)]
    dc2_hi = [frac_to_hi_v1((c_fr[j + 1] - c_fr[j]) * Fraction(1, 2)) for j in range(nth)]

    # K[j][i], w[j][i] stored column-major by j for fast c-band prefix sums!
    K_col = [[0] * nv for _ in range(nth)]
    K_diff = [[0] * (nv + 1) for _ in range(nth)]
    w_col = [[0] * nv for _ in range(nth)]
    E_lo = 0

    if bp > 0:
        xb_fr = Fraction(1)
        dr_fr = (rmax - bp) * Fraction(1, nr)
        for step_idx in range(1, nr + 1):
            r_fr = bp + dr_fr * step_idx
            xa_fr = bp * Fraction(r_fr.denominator, r_fr.numerator)
            if not (bp < r_fr <= rmax and xa_fr < xb_fr):
                fail_v1("Invalid ring step in row")
            r3 = r_fr * r_fr * r_fr
            e_fr = (Fraction(1) - r3) * (Fraction(1) - y0 - y1 * Fraction(step_idx, nr))
            if e_fr <= 0:
                fail_v1("Non-positive ring density excess e")
            q_fr = r3 + e_fr
            if not (Fraction(0) < q_fr < Fraction(1)):
                fail_v1("Ring q out of (0, 1)")
            # Exact cube-root enclosure z_lo <= q^(1/3) <= z_hi in 64-bit fixed point!
            # z_lo = floor(q^(1/3) * 2^64) = icbrt(floor(q * 2^192))
            q_scaled_lo = (q_fr.numerator << (3 * BITS_V1)) // q_fr.denominator
            z_lo = icbrt_newton_v1(q_scaled_lo)
            z_hi = z_lo + 1
            if z_lo <= 0 or z_hi >= ONE_V1:
                fail_v1("Ring z out of (0, 1)")
            r_lo = frac_to_lo_v1(r_fr)
            r_hi = frac_to_hi_v1(r_fr)
            # phi(z) = (1-z)^2 * (2+z) / (2*r) is strictly decreasing in z!
            om_zh = ONE_V1 - z_hi
            om_zl = ONE_V1 - z_lo
            phi0_lo = fdiv_lo_v1(fmul_lo_v1(fmul_lo_v1(om_zh, om_zh), 2 * ONE_V1 + z_hi), 2 * r_hi)
            phi1_hi = fdiv_hi_v1(fmul_hi_v1(fmul_hi_v1(om_zl, om_zl), 2 * ONE_V1 + z_lo), 2 * r_lo)
            # s(z) = (1 - z^2) / (2 * z^2 * r) is strictly decreasing in z!
            zh2_hi = fmul_hi_v1(z_hi, z_hi)
            zl2_lo = fmul_lo_v1(z_lo, z_lo)
            s0_lo = fdiv_lo_v1(ONE_V1 - zh2_hi, 2 * fmul_hi_v1(zh2_hi, r_hi))
            s1_hi = fdiv_hi_v1(ONE_V1 - zl2_lo, 2 * fmul_lo_v1(zl2_lo, r_lo))
            fac_fr = lam * (xb_fr - xa_fr) * Fraction(1, 2) * r_fr * Fraction((Fraction(1) - r_fr).denominator, (Fraction(1) - r_fr).numerator)
            fac_lo = frac_to_lo_v1(fac_fr)
            fac_hi = frac_to_hi_v1(fac_fr)
            e_lo = frac_to_lo_v1(e_fr)
            # E_lo += fac_lo * phi0_lo * (phi0_lo/2 + s0_lo * e_lo)
            E_lo += fmul_lo_v1(fac_lo, fmul_lo_v1(phi0_lo, (phi0_lo >> 1) + fmul_lo_v1(s0_lo, e_lo)))

            k_coef_hi = fmul_hi_v1(fac_hi, fmul_hi_v1(phi1_hi, s1_hi))
            gr_fr = Fraction(1, 2) * (Fraction(1) - r_fr) * (Fraction(2) + r_fr) * Fraction((Fraction(1) + r_fr + r_fr * r_fr).denominator, (Fraction(1) + r_fr + r_fr * r_fr).numerator)
            w_coef_hi = fmul_hi_v1(fac_hi, fmul_hi_v1(phi1_hi, frac_to_hi_v1(gr_fr)))

            two_r_hi = 2 * r_hi
            two_r_lo = 2 * r_lo
            small_lo = [fdiv_lo_v1(v1_lo[i], two_r_hi) for i in range(nv)]
            outer_hi = [fdiv_hi_v1(v2_hi[i], two_r_lo) for i in range(nv)]

            xa_lo = frac_to_lo_v1(xa_fr)
            xa_hi = frac_to_hi_v1(xa_fr)
            xb_lo = frac_to_lo_v1(xb_fr)
            xb_hi = frac_to_hi_v1(xb_fr)
            om_xa2_fr = Fraction(1) - xa_fr * xa_fr
            om_xb2_fr = Fraction(1) - xb_fr * xb_fr
            om_xa2_lo = frac_to_lo_v1(om_xa2_fr)
            om_xa2_hi = frac_to_hi_v1(om_xa2_fr)
            om_xb2_lo = frac_to_lo_v1(om_xb2_fr)
            om_xb2_hi = frac_to_hi_v1(om_xb2_fr)
            sxa_lo = fsqrt_lo_v1(om_xa2_lo)
            sxa_hi = fsqrt_hi_v1(om_xa2_hi)
            sxb_lo = fsqrt_lo_v1(om_xb2_lo)
            sxb_hi = fsqrt_hi_v1(om_xb2_hi)

            for j in range(nth):
                ca_l = ca_lo_arr[j]
                ca_h = ca_hi_arr[j]
                cb_l = cb_lo_arr[j]
                cb_h = cb_hi_arr[j]
                L_j = fmul_lo_v1(xa_lo, ca_l) if ca_l >= 0 else fmul_lo_v1(xb_hi, ca_l)
                H_j = fmul_hi_v1(xb_hi, cb_h) if cb_h >= 0 else fmul_hi_v1(xa_lo, cb_h)
                wid_j = fmul_hi_v1(sxa_hi, sin_p_hi[j])
                lo_band = L_j - wid_j
                hi_band = H_j + wid_j
                i_full = bisect_right(outer_hi, lo_band)
                i_empty = bisect_left(big_lo, hi_band)
                if i_full > 0:
                    kd = K_diff[j]
                    kd[0] += k_coef_hi
                    kd[i_full] -= k_coef_hi
                if i_empty > i_full:
                    kc = K_col[j]
                    wc = w_col[j]
                    # Hoist all 4 corner xc and sin_x*sin_c products ONCE per (r, j)!
                    scal = sca_lo[j]
                    scah = sca_hi[j]
                    scbl = scb_lo[j]
                    scbh = scb_hi[j]
                    xb_cb_h = fmul_hi_v1(xb_hi, cb_h) if cb_h >= 0 else fmul_hi_v1(xb_lo, cb_h)
                    xb_ca_h = fmul_hi_v1(xb_hi, ca_h) if ca_h >= 0 else fmul_hi_v1(xb_lo, ca_h)
                    xa_cb_h = fmul_hi_v1(xa_hi, cb_h) if cb_h >= 0 else fmul_hi_v1(xa_lo, cb_h)
                    xa_ca_l = fmul_lo_v1(xa_lo, ca_l) if ca_l >= 0 else fmul_lo_v1(xa_hi, ca_l)
                    xa_cb_l = fmul_lo_v1(xa_lo, cb_l) if cb_l >= 0 else fmul_lo_v1(xa_hi, cb_l)
                    xb_ca_l = fmul_lo_v1(xb_lo, ca_l) if ca_l >= 0 else fmul_lo_v1(xb_hi, ca_l)
                    xb_cb_l = fmul_lo_v1(xb_lo, cb_l) if cb_l >= 0 else fmul_lo_v1(xb_hi, cb_l)
                    s_xb_cb_l = fmul_lo_v1(sxb_lo, scbl)
                    s_xb_cb_h = fmul_hi_v1(sxb_hi, scbh)
                    s_xb_ca_l = fmul_lo_v1(sxb_lo, scal)
                    s_xb_ca_h = fmul_hi_v1(sxb_hi, scah)
                    s_xa_cb_l = fmul_lo_v1(sxa_lo, scbl)
                    s_xa_cb_h = fmul_hi_v1(sxa_hi, scbh)
                    s_xa_ca_l = fmul_lo_v1(sxa_lo, scal)
                    s_xa_ca_h = fmul_hi_v1(sxa_hi, scah)
                    ocb_h = om_cb2_hi[j]
                    for i in range(i_full, i_empty):
                        sm_i = small_lo[i]
                        if sm_i <= lo_band:
                            kc[i] += k_coef_hi
                        elif sm_i < hi_band:
                            su_s = share_up_fast_v1(sm_i, xa_lo, xb_lo, xb_hi, ca_l, cb_l, cb_h,
                                                    xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                                                    xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                                                    xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                                                    om_xb2_hi, ocb_h, neg_cos_hi, mesh_n)
                            if su_s > 0:
                                kc[i] += -((-k_coef_hi * su_s) >> BITS_V1)
                        bg_i = big_lo[i]
                        if bg_i <= lo_band:
                            su_b = ONE_V1
                        else:
                            su_b = share_up_fast_v1(bg_i, xa_lo, xb_lo, xb_hi, ca_l, cb_l, cb_h,
                                                    xb_cb_h, s_xb_cb_l, s_xb_cb_h,
                                                    xb_ca_h, s_xb_ca_l, s_xb_ca_h,
                                                    xa_cb_h, s_xa_cb_l, s_xa_cb_h,
                                                    om_xb2_hi, ocb_h, neg_cos_hi, mesh_n)
                        ou_i = outer_hi[i]
                        if ou_i >= hi_band:
                            sl_o = 0
                        else:
                            sl_o = share_low_fast_v1(ou_i, xa_ca_l, s_xa_ca_l, s_xa_ca_h,
                                                     xa_cb_l, s_xa_cb_l, s_xa_cb_h,
                                                     xb_ca_l, s_xb_ca_l, s_xb_ca_h,
                                                     xb_cb_l, s_xb_cb_l, s_xb_cb_h, neg_cos_lo, mesh_n)
                        cov = su_b - sl_o
                        if cov > 0:
                            wc[i] += -((-w_coef_hi * cov) >> BITS_V1)
            xb_fr = xa_fr

    # Flush prefix-sum K_diff into K_col
    for j in range(nth):
        acc = 0
        kd = K_diff[j]
        kc = K_col[j]
        for i in range(nv):
            acc += kd[i]
            kc[i] += acc

    # Precompute active nonzero (rho_idx, vc_idx) pairs in fixed point (zero Fraction GCDs in hot loop!)
    rho_lo_all = [frac_to_lo_v1(r) for r in rho_fr]
    rho_hi_all = [frac_to_hi_v1(r) for r in rho_fr]
    vc_lo_all = [frac_to_lo_v1(v) for v in vc_fr]
    vc_hi_all = [frac_to_hi_v1(v) for v in vc_fr]
    nz_pairs = []
    for ri in range(len(rho_fr)):
        for ti_c in range(len(vc_fr)):
            if coef_fr[ri][ti_c] > 0:
                nz_pairs.append((
                    ri, ti_c,
                    frac_to_lo_v1(coef_fr[ri][ti_c]),
                    frac_to_hi_v1(coef_fr[ri][ti_c]),
                ))

    # Exact packing term (outward lower AND upper bounds for Phi and n_lo/n_hi!)
    d_m_fr = m_in - m_out
    if rp > 0 and end_fr > r_cut_fr and d_m_fr > 0:
        # T_0 = floor(1000 * r_cut / rp) / 1000 <= r_cut / rp -> H(T) <= H(T_0)!
        t_int = (1000 * r_cut_fr.numerator * rp.denominator) // (r_cut_fr.denominator * rp.numerator)
        h_def_hi_fr = radial_cap_deficit_v1(t_int, 1000, 256, cap_cache)
        # For n_lo we need an upper bound on pack -> lower bound on H_def >= 0 (0 is always valid,
        # or tight lower bound? Wait: H_def >= 0 is trivial, wait: check if H_def=0 shifts n_lo too much!
        # Let's check: MU * rp^3 * (m_in-m_out) * H_def / kappa ~ 4e-5 * 0.8 * 0.04 * 0.05 / 0.78 ~ 8e-8,
        # tiny compared to n ~ 3e-6! Still, let's compute exact H_def_lo using left-endpoint sum?
        # Even simpler: pack_hi with H_def = 0 is 100% rigorous since H(T) >= 0, OR let's check magnitude:
        # 8e-8 is 2.5% of n! Even better: H(T) >= 0 is valid, AND we can compute H_def_lo = H_def_hi - 2/n_mesh
        # Wait: on triangle 0<=b<=a<=n, the integrand f(a,b) in [0,1] is increasing in a,b, so
        # sum_{a=1..n-1} sum_{b=1..a} f(a,b) <= integral <= sum_{a=1..n} sum_{b=1..a} f(a,b)!
        # Even simpler: pack_hi with H_def = 0 is 100% rigorous since H(T) >= 0, OR compute H_def_lo directly.
        h_def_lo_fr = max(Fraction(0), h_def_hi_fr - Fraction(2, 256))
    else:
        h_def_hi_fr = Fraction(0)
        h_def_lo_fr = Fraction(0)

    rp3 = rp * rp * rp
    if rp > 0:
        bc_lo_fr = (m_in - d_m_fr * h_def_hi_fr) * Fraction(kappa_fr.denominator, kappa_fr.numerator)
        pack_lo_fr = mu_fr * (rp3 - Fraction(1) + rp3 * (bc_lo_fr - m_in))
        # Upper bound on pack uses exact Rogers kappa_lo (from kappa_fr * (1 - 1e-6) or exact!)
        # Actually kappa_true > 0.7796355 = 7796355/10^7, verify below? Better: use exact kappa_lo_fr = 779635/10^6 < kappa_true!
        # Wait: in fact, in §9, n_true is the deficit of the FIXED lower bound pack_cert = pack_lo_fr!!
        # STOP AND CHECK THAT! In the proof (§8-9), pack_cert is a fixed constant lower bound on the Rogers packing term!
        # Since packing >= pack_lo_fr ALWAYS, we replace the true packing term by pack_lo_fr ONCE before §8 AND §9!
        # Then the SAME pack_lo_fr appears in BOTH Phi = E + pack_lo - ... AND n = DELTA - pack_lo + low(0)!!
        # Let's verify: true_excess = E + true_pack - integral >= E + pack_lo - integral = Phi!
        # And with spikes, true_excess >= (pack_lo - low(0)) + spike_gain >= DELTA  <=>  spike_gain >= DELTA - pack_lo + low(0) = n!!
        # YES!! Replacing true_pack by its lower bound pack_lo ONCE makes pack_lo IDENTICAL in both Phi and n!!
        pack_lo = frac_to_lo_v1(pack_lo_fr)
        pack_hi = frac_to_hi_v1(pack_lo_fr)
    else:
        pack_lo = frac_to_lo_v1(-mu_fr)
        pack_hi = frac_to_hi_v1(-mu_fr)

    mu_2_9_lo = frac_to_lo_v1(mu_fr * Fraction(2, 9))
    mu_2_9_hi = frac_to_hi_v1(mu_fr * Fraction(2, 9))
    mu_4_3_lo = frac_to_lo_v1(mu_fr * Fraction(4, 3))
    mu_4_3_hi = frac_to_hi_v1(mu_fr * Fraction(4, 3))
    mu_4_3_sq_hi = fmul_hi_v1(mu_4_3_hi, mu_4_3_hi)
    mu_4_3_sq_lo = fmul_lo_v1(mu_4_3_lo, mu_4_3_lo)
    ks_shift_lo = frac_to_lo_v1(mu_fr * Fraction(4, 3) * Fraction(170997, 100000))
    z0_fp = z0_int * ONE_V1
    base_cuts_fp = [ONE_V1, (3 * ONE_V1) >> 1, 2 * ONE_V1, 3 * ONE_V1, 4 * ONE_V1, z0_fp]
    v2_lo = [frac_to_lo_v1(x) for x in v2_fr]
    v1_hi = [frac_to_hi_v1(x) for x in v1_fr]
    mu_lo_fp = frac_to_lo_v1(mu_fr)
    mu_hi_fp = frac_to_hi_v1(mu_fr)
    one_third_hi = ceil_div_v1(ONE_V1, 3)

    int_max_hi = 0
    int_low0_hi = 0
    int_low0_lo = 0
    Kv_hi = [0] * nv
    Ks_hi = [0] * nv

    for i in range(nv):
        v1f = v1_fr[i]
        v2f = v2_fr[i]
        is_inn = v2f <= rp
        is_sh = (v1f >= rp) and (v2f <= end_fr)
        w_sh_fr = m_in if v2f <= r_cut_fr else m_out
        mu_wm1_hi = frac_to_hi_v1(mu_fr * (w_sh_fr - Fraction(1)))
        mu_wm1_lo = frac_to_lo_v1(mu_fr * (w_sh_fr - Fraction(1)))

        v2_h = v2_hi[i]
        v2_l = v2_lo[i]
        v1_l = v1_lo[i]
        # cm = sum_{rho >= v2, vc >= v2} coef / v2 in pure fixed-point!
        cm_lo = 0
        cm_hi = 0
        for ri, ti_c, c_lo_fp, c_hi_fp in nz_pairs:
            if rho_fr[ri] >= v2f and vc_fr[ti_c] >= v2f:
                cm_lo += fdiv_lo_v1(c_lo_fp, v2_h)
                cm_hi += fdiv_hi_v1(c_hi_fp, v2_l)

        # Build exact outward fixed-point cuts for this v-slice (zero Fraction GCDs!)
        cut_set = set(base_cuts_fp)
        act_items = []
        for ri, ti_c, c_lo_fp, _ in nz_pairs:
            if rho_fr[ri] < v2f:
                continue
            r_div_v2 = fdiv_lo_v1(rho_lo_all[ri], v2_h)
            rcap = fmul_lo_v1(fmul_lo_v1(r_div_v2, r_div_v2), r_div_v2)
            if rcap < ONE_V1:
                rcap = ONE_V1
            elif rcap > z0_fp:
                rcap = z0_fp
            cut_set.add(rcap)
            if v1_l == 0:
                zact = z0_fp
            else:
                vc_d = fdiv_hi_v1(vc_hi_all[ti_c], v1_l)
                if vc_d >= z0_fp:
                    vc_cut = z0_fp
                else:
                    vc_cut = fmul_hi_v1(fmul_hi_v1(vc_d, vc_d), vc_d)
                r_d = fdiv_hi_v1(rho_hi_all[ri], v1_l)
                if r_d >= z0_fp:
                    r_top = z0_fp
                else:
                    r_top = fmul_hi_v1(fmul_hi_v1(r_d, r_d), r_d)
                zact = vc_cut if vc_cut < r_top else r_top
                if zact < ONE_V1:
                    zact = ONE_V1
                elif zact > z0_fp:
                    zact = z0_fp
            cut_set.add(zact)
            act_items.append((fdiv_lo_v1(c_lo_fp, v2_h), rcap, zact))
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
                        rm1 = rcap_l - ONE_V1
                        Di_l += fmul_lo_v1(tc_l, fmul_lo_v1(rm1, rm1))
            if is_inn:
                # Choose exact integer fixed-point u in [1, 2] near a^(1/3); tangent valid for ANY u!
                u_fp = icbrt_newton_v1(af << (2 * BITS_V1))
                if u_fp < ONE_V1:
                    u_fp = ONE_V1
                elif u_fp > 2 * ONE_V1:
                    u_fp = 2 * ONE_V1
                # slope_lo <= MU * (4/3) * u_fp; Di_inn_lo <= slope_lo - MU * (1 + u_fp^4 / 3)
                sl_l = fmul_lo_v1(mu_4_3_lo, u_fp)
                u2_h = fmul_hi_v1(u_fp, u_fp)
                u4_h = fmul_hi_v1(u2_h, u2_h)
                Di_l += sl_l - fmul_hi_v1(mu_hi_fp, ONE_V1 + fmul_hi_v1(u4_h, one_third_hi))
            else:
                sl_l = 0
            seg_data.append((Ai_l, Di_l, sl_l, af - ONE_V1, bf - ONE_V1))

        # Low part at w = 0 (depends ONLY on v_i, not j!)
        q0_lo = cm_lo + mu_2_9_lo
        q0_hi = cm_hi + mu_2_9_hi
        if q0_lo > 0:
            h0_quad_hi = fdiv_hi_v1(mu_4_3_sq_hi, 4 * q0_lo)
            H0_hi = mu_4_3_hi if mu_4_3_hi < h0_quad_hi else h0_quad_hi
        else:
            H0_hi = mu_4_3_hi + (-q0_lo)
        if q0_hi > 0:
            h0_quad_lo = fdiv_lo_v1(mu_4_3_sq_lo, 4 * q0_hi)
            H0_lo = mu_4_3_lo if mu_4_3_lo < h0_quad_lo else h0_quad_lo
        else:
            H0_lo = mu_4_3_lo + (-q0_hi)

        if is_inn:
            low0_hi_val = H0_hi
            low0_lo_val = H0_lo
        elif is_sh:
            t_hi = mu_wm1_hi + H0_hi
            low0_hi_val = t_hi if t_hi > 0 else 0
            t_lo = mu_wm1_lo + H0_lo
            low0_lo_val = t_lo if t_lo > 0 else 0
        else:
            low0_hi_val = 0
            low0_lo_val = 0

        int_low0_hi += fmul_hi_v1(dv3_hi[i], low0_hi_val)
        int_low0_lo += fmul_lo_v1(dv3_lo[i], low0_lo_val)

        k_row_max = 0
        dv3_i_hi = dv3_hi[i]
        row_acc_hi = 0
        g_cache = {}
        for j in range(nth):
            kv = K_col[j][i]
            if kv > k_row_max:
                k_row_max = kv
            wv = w_col[j][i]

            g_best = g_cache.get(kv)
            if g_best is None:
                g_best = 0
                for Ai_l, Di_l, sl_l, lx, hx in seg_data:
                    N_h = kv - sl_l
                    if N_h <= 0 and -Di_l <= g_best:
                        continue
                    if Ai_l > 0:
                        y = (N_h << BITS_V1) // (2 * Ai_l)
                        if y < lx:
                            y = lx
                        elif y > hx:
                            y = hx
                        y2_h = -((-y * y) >> BITS_V1)
                        ay2_h = -((-Ai_l * y2_h) >> BITS_V1)
                        two_ay = 2 * ((Ai_l * y) >> BITS_V1)
                        v_lo = ay2_h + (-((-N_h * lx) >> BITS_V1)) - ((two_ay * lx) >> BITS_V1) - Di_l
                        v_hi = ay2_h + (-((-N_h * hx) >> BITS_V1)) - ((two_ay * hx) >> BITS_V1) - Di_l
                        val = v_lo if v_lo > v_hi else v_hi
                    else:
                        v_lo = (-((-N_h * lx) >> BITS_V1)) - Di_l
                        v_hi = (-((-N_h * hx) >> BITS_V1)) - Di_l
                        val = v_lo if v_lo > v_hi else v_hi
                    if val > g_best:
                        g_best = val
                g_cache[kv] = g_best

            # Evaluate low_part(wv) rounded UP
            qw_lo = cm_lo - wv + mu_2_9_lo
            lin_hi = mu_4_3_hi + (-qw_lo if qw_lo < 0 else 0)
            if qw_lo > 0:
                hq_hi = fdiv_hi_v1(mu_4_3_sq_hi, 4 * qw_lo)
                Hw_hi = lin_hi if lin_hi < hq_hi else hq_hi
            else:
                Hw_hi = lin_hi
            rest_hi = wv - cm_lo if wv > cm_lo else 0
            if is_inn:
                lw_hi = Hw_hi
            elif is_sh:
                t_sh = mu_wm1_hi + Hw_hi
                lw_hi = t_sh if t_sh > rest_hi else rest_hi
            else:
                lw_hi = rest_hi

            cell_hi = g_best if g_best > lw_hi else lw_hi
            row_acc_hi += fmul_hi_v1(dc2_hi[j], cell_hi)
        int_max_hi += fmul_hi_v1(dv3_i_hi, row_acc_hi)
        Kv_hi[i] = k_row_max
        if is_inn:
            ks_val = k_row_max - ks_shift_lo
            Ks_hi[i] = ks_val if ks_val > 0 else 0
        else:
            Ks_hi[i] = k_row_max

    Phi_lo = E_lo + pack_lo - int_max_hi
    delta_hi = frac_to_hi_v1(delta_fr)
    delta_lo = frac_to_lo_v1(delta_fr)
    if Phi_lo < delta_hi:
        fail_v1("Row Phi_lo < delta at rp=" + str(rp))
    n_hi = delta_hi - pack_lo + int_low0_hi
    n_lo = delta_lo - pack_hi + int_low0_lo
    reserve_lo = Phi_lo - delta_hi
    if reserve_lo < 0:
        reserve_lo = 0
    return Phi_lo, n_lo, n_hi, reserve_lo, v_fr, Kv_hi, Ks_hi


def to_bins_v1(v_fr, vals):
    bins = [0] * 200
    for i, val in enumerate(vals):
        if val <= 0:
            continue
        a = v_fr[i]
        b = v_fr[i + 1]
        i0 = (100 * a.numerator) // a.denominator
        i1 = ceil_div_v1(100 * b.numerator, b.denominator)
        if i0 < 0:
            i0 = 0
        if i1 > 200:
            i1 = 200
        for idx in range(i0, i1):
            if val > bins[idx]:
                bins[idx] = val
    return bins


def build_spike_tier_v1(dims, tau_fr, dball_fr, z0_int):
    nt, na, nd, nx, nz = dims
    t0_fr = Fraction(584804, 1000000)
    if t0_fr ** 3 * z0_int < Fraction(1):
        fail_v1("Spike t0^3 * Z0 < 1")
    t1_fr = Fraction(19, 20)
    a0_fr = Fraction(1, 5)
    a1_fr = tau_fr
    t_fr = [t0_fr + (t1_fr - t0_fr) * Fraction(k, nt) for k in range(nt + 1)]
    a_fr = [a0_fr + (a1_fr - a0_fr) * Fraction(k, na) for k in range(na + 1)]
    D_fr = dball_fr ** 3

    def prim_tA(x):
        return -Fraction(1, 4) * Fraction(1, 1) * Fraction(D_fr.denominator, D_fr.numerator) * Fraction(x.denominator ** 4, x.numerator ** 4)

    def prim_aA(x):
        return x ** 4 * Fraction(1, 8) - x ** 8 * Fraction(1, 16)

    def prim_tB(x):
        return -Fraction(1, 7) * Fraction(D_fr.denominator, D_fr.numerator) * Fraction(x.denominator ** 7, x.numerator ** 7)

    def prim_aB(x):
        return x * Fraction(1, 2) - x ** 5 * Fraction(1, 10)

    tA = [prim_tA(t_fr[k + 1]) - prim_tA(t_fr[k]) for k in range(nt)]
    aA = [prim_aA(a_fr[k + 1]) - prim_aA(a_fr[k]) for k in range(na)]
    tB = [prim_tB(t_fr[k + 1]) - prim_tB(t_fr[k]) for k in range(nt)]
    aB = [prim_aB(a_fr[k + 1]) - prim_aB(a_fr[k]) for k in range(na)]

    A_lo = [[frac_to_lo_v1(tA[it] * aA[ia]) for ia in range(na)] for it in range(nt)]
    B_hi = [[frac_to_hi_v1(tB[it] * aB[ia]) for ia in range(na)] for it in range(nt)]

    dmax_fr = 2 * t1_fr * a1_fr
    d_fr = [dmax_fr * Fraction(k, nd) for k in range(nd + 1)]
    d_lo = [frac_to_lo_v1(x) for x in d_fr]
    d_hi = [frac_to_hi_v1(x) for x in d_fr]
    t2_hi = [frac_to_hi_v1(x) for x in t_fr[1:]]
    a2_hi = [frac_to_hi_v1(x) for x in a_fr[1:]]
    # ov_hi[it][ia][id] for id = 0..nd in pure fixed-point (zero Fraction GCDs!)
    ov_hi = []
    two_fp = 2 * ONE_V1
    four_fp = 4 * ONE_V1
    for it in range(nt):
        t2h = t2_hi[it]
        row_t = []
        for ia in range(na):
            R_hi = fmul_hi_v1(t2h, a2_hi[ia])
            row_a = []
            for id_i in range(nd + 1):
                q_lo = fdiv_lo_v1(d_lo[id_i], R_hi)
                if q_lo >= two_fp:
                    row_a.append(0)
                else:
                    dmq = two_fp - q_lo
                    # (2 - q)^2 * (4 + q) / 16 rounded UP (note q_lo <= q, and (2-q)^2*(4+q) is strictly DECREASING in q on [0, 2]!)
                    ov_v = ceil_div_v1(fmul_hi_v1(fmul_hi_v1(dmq, dmq), four_fp + q_lo), 16)
                    row_a.append(ov_v)
            row_t.append(row_a)
        ov_hi.append(row_t)

    z_fr = [Fraction(1) + Fraction(z0_int - 1) * Fraction(k * (k + nz), 2 * nz * nz) for k in range(nz + 1)]
    z_lo = [frac_to_lo_v1(z) for z in z_fr]
    z_m1_hi = [frac_to_hi_v1(z - Fraction(1)) for z in z_fr]
    f_hi = []
    for it in range(nt):
        t2_3 = t_fr[it + 1] ** 3
        row_f = []
        for iz in range(nz):
            val = t2_3 * z_fr[iz + 1]
            row_f.append(ONE_V1 if val >= Fraction(1) else frac_to_hi_v1(val))
        f_hi.append(row_f)

    x_fr = [Fraction(-1) + Fraction(2 * k, nx) for k in range(nx + 1)]
    x_lo = [frac_to_lo_v1(x) for x in x_fr]
    x_hi = [frac_to_hi_v1(x) for x in x_fr]
    w1_hi = []
    w2_hi = []
    for id_i in range(nd):
        b = d_fr[id_i]
        h = d_fr[id_i + 1] - b
        p1 = Fraction(3, 2) * b * b + b * h + Fraction(1, 4) * h * h
        p2 = Fraction(3, 2) * b * b + 2 * b * h + Fraction(3, 4) * h * h
        row1 = []
        row2 = []
        for ix in range(nx):
            area = h * (x_fr[ix + 1] - x_fr[ix]) * Fraction(1, 2)
            row1.append(frac_to_hi_v1(area * p1))
            row2.append(frac_to_hi_v1(area * p2))
        w1_hi.append(row1)
        w2_hi.append(row2)

    a2_3_hi = [frac_to_hi_v1(a_fr[ia + 1] ** 3) for ia in range(na)]
    return {
        "dims": dims, "t1_fr": t_fr[:-1], "a2_fr": a_fr[1:], "a2_3_hi": a2_3_hi,
        "A_lo": A_lo, "B_hi": B_hi, "ov_hi": ov_hi, "z_lo": z_lo, "z_m1_hi": z_m1_hi,
        "f_hi": f_hi, "d_lo": d_lo, "d_hi": d_hi, "x_lo": x_lo, "x_hi": x_hi,
        "w1_hi": w1_hi, "w2_hi": w2_hi,
    }


def verify_spike_box_v1(box, sp, n_lo, n_hi, reserve_lo, Kb, Ksb, rho_fr, vc_fr, coef_fr, dball_fr):
    i_bin = box["i"]
    j_bin = box["j"]
    if not (isinstance(i_bin, int) and isinstance(j_bin, int) and 0 <= i_bin < j_bin <= 200):
        fail_v1("Invalid spike box indices")
    k_max = 0
    for b in range(i_bin, j_bin):
        if Ksb[b] > k_max:
            k_max = Ksb[b]
    if k_max == 0:
        return
    num_P = (n_lo if n_lo > 0 else 0) + reserve_lo
    P_lo = fdiv_lo_v1(num_P, k_max)

    nt, na, nd, nx, nz = sp["dims"]
    va = Fraction(i_bin, 100)
    vb = Fraction(j_bin, 100)
    va_lo = frac_to_lo_v1(va)
    va_hi = frac_to_hi_v1(va)
    vb_lo = frac_to_lo_v1(vb)
    vb_hi = frac_to_hi_v1(vb)
    d_lo = sp["d_lo"]
    d_hi = sp["d_hi"]
    x_lo = sp["x_lo"]
    x_hi = sp["x_hi"]

    # Build admissible q[it][ia] <= p_lo[it][ia]
    s_int = box["s"]
    if not (isinstance(s_int, int) and s_int > 0):
        fail_v1("Spike witness s must be positive integer")
    s_lo = frac_to_lo_v1(Fraction(s_int, 1000))
    s_hi = frac_to_hi_v1(Fraction(s_int, 1000))
    mode = box["m"]

    t1_fr = sp["t1_fr"]
    a2_fr = sp["a2_fr"]
    a2_3_hi = sp["a2_3_hi"]
    A_lo = sp["A_lo"]
    B_hi = sp["B_hi"]
    ov_hi = sp["ov_hi"]
    f_hi = sp["f_hi"]

    if mode == "c":
        c_int = box["c"]
        if not (isinstance(c_int, int) and c_int >= 0):
            fail_v1("Invalid spike constant c")
        c_cap = frac_to_lo_v1(Fraction(c_int, 10000))
    elif mode == "r1":
        qt = box["qt"]
        qa = box["qa"]
        if len(qt) != nt or len(qa) != na:
            fail_v1("Invalid rank-1 witness length")
    elif mode == "f":
        qf = box["q"]
        if len(qf) != nt:
            fail_v1("Invalid full witness rows")
    else:
        fail_v1("Unknown spike witness mode: " + str(mode))

    # Build q_val and simultaneously compute paid_lo and td_hi[it][id]!
    paid_lo = 0
    td_hi = [[0] * (nd + 1) for _ in range(nt)]
    for it in range(nt):
        t1_val = t1_fr[it]
        vb_over_t1 = vb * Fraction(t1_val.denominator, t1_val.numerator)
        A_row = A_lo[it]
        B_row = B_hi[it]
        ov_t = ov_hi[it]
        td_row = td_hi[it]
        for ia in range(na):
            if vb_over_t1 + a2_fr[ia] > dball_fr:
                continue
            p_lim = fdiv_lo_v1(P_lo, a2_3_hi[ia])
            if p_lim > ONE_V1:
                p_lim = ONE_V1
            if p_lim <= 0:
                continue
            if mode == "c":
                qv = c_cap
            elif mode == "r1":
                if qt[it] < 0 or qa[ia] < 0:
                    fail_v1("Negative rank-1 witness entry")
                qv = (qt[it] * qa[ia] * ONE_V1) // (10 ** 8)
            else:
                q_entry = qf[it][ia]
                if q_entry < 0:
                    fail_v1("Negative full witness entry")
                qv = (q_entry * ONE_V1) // 10000
            if qv > p_lim:
                qv = p_lim
            if qv <= 0:
                continue
            # paid_lo += A_lo * q * (2 - q)
            paid_lo += fmul_lo_v1(A_row[ia], fmul_lo_v1(qv, 2 * ONE_V1 - qv))
            w_ta = 2 * fmul_hi_v1(qv, B_row[ia])
            ov_ta = ov_t[ia]
            for id_i in range(nd + 1):
                ov_v = ov_ta[id_i]
                if ov_v > 0:
                    td_row[id_i] += fmul_hi_v1(w_ta, ov_v)

    # F_hi[id][iz] = sum_t td_hi[it][id] * f_hi[it][iz]
    F_hi = [[0] * nz for _ in range(nd + 1)]
    for id_i in range(nd + 1):
        F_row = F_hi[id_i]
        for it in range(nt):
            v_td = td_hi[it][id_i]
            if v_td == 0:
                continue
            f_row = f_hi[it]
            for iz in range(nz):
                F_row[iz] += fmul_hi_v1(v_td, f_row[iz])

    # Precompute fixed-point rho, vc, coef for fast inner cell loop
    rho_lo = [frac_to_lo_v1(r) for r in rho_fr]
    vc_hi = [frac_to_hi_v1(v) for v in vc_fr]
    coef_lo = [[frac_to_lo_v1(c) for c in row] for row in coef_fr]
    n_rho = len(rho_fr)
    n_vc = len(vc_fr)
    z_lo = sp["z_lo"]
    z_m1_hi = sp["z_m1_hi"]
    w1_hi = sp["w1_hi"]
    w2_hi = sp["w2_hi"]

    def dist2_lo_fp(r_l, r_h, d_l, d_h, x_l):
        cross = fmul_lo_v1(fmul_lo_v1(r_l, d_l), x_l) if x_l >= 0 else fmul_lo_v1(fmul_hi_v1(r_h, d_h), x_l)
        val = fmul_lo_v1(r_l, r_l) + fmul_lo_v1(d_l, d_l) + 2 * cross
        return val if val > 0 else 0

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
            # Rigorous lower bound on min_{r in [va,vb], d in [d1,d2]} (r^2 + d^2 + 2*r*d*x1):
            # Minimum meets lower face r = va (at d = clip(-va*x1, d1, d2)) or d = d1 (at r = clip(-d1*x1, va, vb)).
            if x1_l >= 0:
                # Increasing in both r and d -> minimum at (va, d1)!
                min2_lo = dist2_lo_fp(va_lo, va_hi, d1_l, d1_h, x1_l)
            else:
                # r = va face: min_d (va^2 + d^2 + 2*va*d*x1)
                # Using exact completion of square: (d + va*x1)^2 + va^2*(1 - x1^2)!
                # If -va*x1 in [d1, d2], exact min >= va^2*(1 - x1^2); else attained at d1 or d2!
                om_x1_sq_lo = ONE_V1 - fmul_hi_v1(-x1_l, -x1_l)
                if om_x1_sq_lo < 0:
                    om_x1_sq_lo = 0
                c_d_lo = fmul_lo_v1(va_lo, -x1_l)
                c_d_hi = fmul_hi_v1(va_hi, -x1_l)
                if c_d_hi <= d1_l:
                    m1 = dist2_lo_fp(va_lo, va_hi, d1_l, d1_h, x1_l)
                elif c_d_lo >= d2_h:
                    m1 = dist2_lo_fp(va_lo, va_hi, d2_l, d2_h, x1_l)
                else:
                    m1 = fmul_lo_v1(fmul_lo_v1(va_lo, va_lo), om_x1_sq_lo)
                c_r_lo = fmul_lo_v1(d1_l, -x1_l)
                c_r_hi = fmul_hi_v1(d1_h, -x1_l)
                if c_r_hi <= va_lo:
                    m2 = dist2_lo_fp(va_lo, va_hi, d1_l, d1_h, x1_l)
                elif c_r_lo >= vb_hi:
                    m2 = dist2_lo_fp(vb_lo, vb_hi, d1_l, d1_h, x1_l)
                else:
                    m2 = fmul_lo_v1(fmul_lo_v1(d1_l, d1_l), om_x1_sq_lo)
                min2_lo = m1 if m1 < m2 else m2
            # Rigorous upper bound on max2 over 4 corners (va, vb) x (d1, d2) at x = x2_h:
            max2_hi = 0
            for r_l_c, r_h_c in ((va_lo, va_hi), (vb_lo, vb_hi)):
                for d_l_c, d_h_c in ((d1_l, d1_h), (d2_l, d2_h)):
                    cr = fmul_hi_v1(fmul_hi_v1(r_h_c, d_h_c), x2_h) if x2_h >= 0 else fmul_hi_v1(fmul_lo_v1(r_l_c, d_l_c), x2_h)
                    dv = fmul_hi_v1(r_h_c, r_h_c) + fmul_hi_v1(d_h_c, d_h_c) + 2 * cr
                    if dv > max2_hi:
                        max2_hi = dv
            lo_dist = fsqrt_lo_v1(min2_lo)
            hi_dist = fsqrt_hi_v1(max2_hi)

            # Active pair coefficients co_lo[ri]
            active_r = []
            if hi_dist > 0:
                for ri in range(n_rho):
                    if rho_lo[ri] < hi_dist:
                        continue
                    c_sum = 0
                    c_row = coef_lo[ri]
                    for ti_c in range(n_vc):
                        if vc_hi[ti_c] <= lo_dist:
                            c_sum += c_row[ti_c]
                    if c_sum > 0:
                        co_val = fdiv_lo_v1(c_sum, hi_dist)
                        r_rat = fdiv_lo_v1(rho_lo[ri], hi_dist)
                        cap_val = fmul_lo_v1(fmul_lo_v1(r_rat, r_rat), r_rat)
                        active_r.append((co_val, cap_val))

            # Max Kbin on [floor(100*lo_dist), floor(100*hi_dist)]
            b0 = (100 * lo_dist) >> BITS_V1
            b1 = (100 * hi_dist) >> BITS_V1
            if b0 < 0:
                b0 = 0
            km_hi = 0
            if b0 < 200:
                lim = b1 if b1 < 199 else 199
                for bb in range(b0, lim + 1):
                    kv = Kb[bb]
                    if kv > km_hi:
                        km_hi = kv

            # Max over iz of H1_hi and H2_hi
            max_h1 = None
            max_h2 = None
            for iz in range(nz):
                zl = z_lo[iz]
                T_lo = 0
                for co_val, cap_val in active_r:
                    zc = zl if zl < cap_val else cap_val
                    if zc > ONE_V1:
                        y_lo = zc - ONE_V1
                        T_lo += fmul_lo_v1(co_val, fmul_lo_v1(y_lo, y_lo))
                km_term = fmul_hi_v1(km_hi, z_m1_hi[iz + 1])
                tex_lo = T_lo - km_term if T_lo > km_term else 0
                debit_lo = fmul_lo_v1(s_lo, T_lo) + tex_lo
                h1 = F1[iz] - debit_lo
                h2 = F2[iz] - debit_lo
                if max_h1 is None or h1 > max_h1:
                    max_h1 = h1
                if max_h2 is None or h2 > max_h2:
                    max_h2 = h2
            loss_hi += fmul_hi_v1(w1_r[ix], max_h1) + fmul_hi_v1(w2_r[ix], max_h2)

    rhs_hi = loss_hi + fmul_hi_v1(ONE_V1 + s_hi, n_hi)
    if paid_lo < rhs_hi:
        fail_v1("Spike box [" + str(i_bin) + "," + str(j_bin) + ") failed: paid_lo < rhs_hi")


def verify_upper_bound_v1(delta_fr, ub_fr, pi_hi):
    """Verify (9/10 - delta)^3 * (4 * pi_hi / 3) < UB^3 in exact integer arithmetic."""
    c_fr = Fraction(9, 10) - delta_fr
    if c_fr <= 0 or ub_fr <= 0:
        fail_v1("Invalid delta or upper bound")
    # LHS = (c_num / c_den)^3 * (4 * pi_hi) / (3 * HI_ONE_V1) < (ub_num / ub_den)^3
    lhs_num = (c_fr.numerator ** 3) * 4 * pi_hi * (ub_fr.denominator ** 3)
    rhs_num = (ub_fr.numerator ** 3) * 3 * HI_ONE_V1 * (c_fr.denominator ** 3)
    if not (lhs_num < rhs_num):
        fail_v1("Final upper bound UB^3 inequality failed")


_CTX_V1 = {}


def init_worker_v1(ctx):
    _CTX_V1.clear()
    _CTX_V1.update(ctx)


def run_row_task_v1(task):
    idx, row_cfg = task
    c = _CTX_V1
    Phi_lo, n_lo, n_hi, reserve_lo, v_fr, Kv_hi, Ks_hi = verify_row_v1(
        row_cfg, c["row_tiers"], c["rho_fr"], c["vc_fr"], c["coef_fr"],
        c["mu_fr"], c["kappa_fr"], c["rs_fr"], c["z0_int"], c["r_cut_fr"],
        c["delta_fr"], c["neg_cos_hi"], c["neg_cos_lo"], c["mesh_n"], c["cap_cache"]
    )
    n_boxes = 0
    if n_hi > 0:
        Kb = to_bins_v1(v_fr, Kv_hi)
        Ksb = to_bins_v1(v_fr, Ks_hi)
        covered = [False] * 200
        spike_models = c["spike_models"]
        for box in row_cfg["spikes"]:
            st = box["st"]
            if not (isinstance(st, int) and 0 <= st < len(spike_models)):
                fail_v1("Invalid spike tier")
            verify_spike_box_v1(box, spike_models[st], n_lo, n_hi, reserve_lo,
                                Kb, Ksb, c["rho_fr"], c["vc_fr"], c["coef_fr"], c["dball_fr"])
            for b in range(box["i"], box["j"]):
                covered[b] = True
            n_boxes += 1
        for b in range(200):
            if Ksb[b] > 0 and not covered[b]:
                fail_v1("Uncovered nonzero spike bin " + str(b) + " at row " + str(idx))
    return idx, Phi_lo, n_boxes


def main():
    t_start = time.time()
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    serial_mode = "--serial" in sys.argv[1:]
    cert_path = Path(args[0]) if args else Path(__file__).resolve().parent.joinpath("c116a_certificate.json")
    raw = cert_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"), parse_float=reject_json_float_v1, parse_constant=reject_json_const_v1)

    if data.get("schema") != "c116a_lieb_oxford_exact_cert_v1":
        fail_v1("Unexpected certificate schema")

    delta_fr = parse_frac_v1(data["delta"])
    ub_fr = parse_frac_v1(data["upper_bound"])
    mu_fr = parse_frac_v1(data["mu"])
    kappa_fr = parse_frac_v1(data["kappa"])
    rs_fr = parse_frac_v1(data["rs"])
    z0_int = data["z0"]
    dball_fr = parse_frac_v1(data["dball"])
    r_cut_fr = parse_frac_v1(data["r_cut"])
    tau_fr = parse_frac_v1(data["tau"])

    if not (isinstance(z0_int, int) and z0_int == 5):
        fail_v1("Unsupported z0 (expected 5)")
    if mu_fr != Fraction(4, 100000) or dball_fr != Fraction(7, 2) or r_cut_fr != Fraction(27, 25):
        fail_v1("Unsupported core parameters mu/dball/r_cut")
    if not (2 * rs_fr.numerator * rs_fr.numerator > 3 * rs_fr.denominator * rs_fr.denominator):
        fail_v1("rs^2 must strictly exceed 3/2")
    if not (170997 ** 3 < 5 * (100000 ** 3)):
        fail_v1("170997/100000 cube check failed")

    # Stage 1: Machin pi & first-principles Rogers kappa
    pi_lo, pi_hi = machin_pi_bounds_v1()
    verify_rogers_kappa_v1(kappa_fr, pi_hi)
    print("[V1] Stage 1 PASS: Machin pi & Rogers kappa <", kappa_fr, flush=True)

    # Stage 2: Exact rational Lemma 1 variance verification
    n_uniq = verify_variance_v1(data["variance"], tau_fr)
    print("[V1] Stage 2 PASS: Lemma 1 exact variance N=" + str(data["variance"]["N"]) +
          " tau=" + str(tau_fr) + " (" + str(n_uniq) + " unique pairs) in " +
          str(int(time.time() - t_start)) + "s", flush=True)

    # Stage 3: Exact rational Lemma 3 pair budget
    rho_fr = [parse_frac_v1(x) for x in data["rho"]]
    vc_fr = [parse_frac_v1(x) for x in data["vc"]]
    share = data["share"]
    coef_fr = verify_budget_v1(rho_fr, vc_fr, share, tau_fr)
    print("[V1] Stage 3 PASS: Lemma 3 exact pair budget", flush=True)

    # Stage 4: Validate global coverage & precompute cosine table, cap deficits, spike tiers
    rows = data["rows"]
    row_tiers = data["row_tiers"]
    if len(rows) < 2:
        fail_v1("Too few rows")
    prev_rp = Fraction(0)
    cap_cache = {}
    for idx, row_cfg in enumerate(rows):
        rp_i = parse_frac_v1(row_cfg["rp"])
        bp_i = parse_frac_v1(row_cfg["bp"])
        m_in_i = parse_frac_v1(row_cfg["m_in"])
        m_out_i = parse_frac_v1(row_cfg["m_out"])
        if idx == 0:
            if bp_i != Fraction(0) or not (Fraction(0) < rp_i < Fraction(1)):
                fail_v1("Row 0 must have bp=0 and 0 < rp < 1")
        else:
            if bp_i != prev_rp or not (Fraction(0) <= rp_i < bp_i):
                fail_v1("Row coverage gap/overlap at row " + str(idx))
        prev_rp = rp_i
        if rp_i > 0 and rs_fr * rp_i > r_cut_fr and m_in_i > m_out_i:
            t_int = (1000 * r_cut_fr.numerator * rp_i.denominator) // (r_cut_fr.denominator * rp_i.numerator)
            radial_cap_deficit_v1(t_int, 1000, 256, cap_cache)
    if prev_rp != Fraction(0):
        fail_v1("Last row must end at rp = 0")

    # Stage 7 check early (fast rejection on tampered UB/delta) AND confirmed after rows
    verify_upper_bound_v1(delta_fr, ub_fr, pi_hi)

    neg_cos_hi, neg_cos_lo, mesh_n = build_cos_table_v1(pi_lo, pi_hi, 16384)
    spike_models = [build_spike_tier_v1(dims, tau_fr, dball_fr, z0_int) for dims in data["spike_tiers"]]
    ctx = {
        "row_tiers": row_tiers, "rho_fr": rho_fr, "vc_fr": vc_fr, "coef_fr": coef_fr,
        "mu_fr": mu_fr, "kappa_fr": kappa_fr, "rs_fr": rs_fr, "z0_int": z0_int,
        "r_cut_fr": r_cut_fr, "delta_fr": delta_fr, "dball_fr": dball_fr,
        "neg_cos_hi": neg_cos_hi, "neg_cos_lo": neg_cos_lo, "mesh_n": mesh_n,
        "cap_cache": cap_cache, "spike_models": spike_models,
    }

    # Stage 5 & 6: Verify all rows & spikes (natural order in --serial, heaviest tiers first in parallel)
    n_workers = 1 if serial_mode or len(rows) <= 4 else min(16, os.cpu_count() or 1)
    tasks = list(enumerate(rows)) if n_workers == 1 else sorted(enumerate(rows), key=lambda kv: (-kv[1]["tier"], kv[0]))
    total_boxes = 0
    min_phi_lo = None
    if n_workers == 1:
        init_worker_v1(ctx)
        for task in tasks:
            _, Phi_lo, nb = run_row_task_v1(task)
            total_boxes += nb
            if min_phi_lo is None or Phi_lo < min_phi_lo:
                min_phi_lo = Phi_lo
    else:
        with ProcessPoolExecutor(max_workers=n_workers, initializer=init_worker_v1, initargs=(ctx,)) as pool:
            for _, Phi_lo, nb in pool.map(run_row_task_v1, tasks):
                total_boxes += nb
                if min_phi_lo is None or Phi_lo < min_phi_lo:
                    min_phi_lo = Phi_lo

    # Stage 7: Final upper bound cube-root enclosure
    verify_upper_bound_v1(delta_fr, ub_fr, pi_hi)

    elapsed = int(time.time() - t_start)
    print("[V1] ALL 7 STAGES PASS (" + str(elapsed) + "s): cert=" + cert_path.name +
          " sha256=" + sha[:16] + "... rows=" + str(len(rows)) +
          " boxes=" + str(total_boxes) + " delta=" + str(delta_fr) +
          " C_LO<" + str(ub_fr), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.stderr.write(str(exc) + "\n")
        sys.exit(1)
