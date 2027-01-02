#!/usr/bin/env python3
"""
Standalone Zero-Float Pure-Stdlib Verifier V1 for C_70a v2 (Guo2027-70a-v2):
  Milman's Reverse Brunn-Minkowski Constant C_70 < 347/200 = 1.735
  Companion Symmetric Slicing Constant L_sym < 296857/1000000 = 0.296857.

Engine V1 design (algorithmically orthogonal to V2):
  - Exact fractions.Fraction + Python int for certificate parsing, symbolic
    1D-collapsibility (exact integer Bernstein dyadic subdivision on every
    univariate y-slice), quadratic envelope, and Machin 2-term pi + Taylor exp.
  - Exact outward-rounded binary fixed-point (S = 2^256) Dual-Interval Centered-Form
    (Mean Value Theorem) dyadic subdivision certifying all four global inequalities
    (op_L, op_R, env_L, env_R) on (0, inf) with O(h^2) convergence near extrema.

Zero float literals, zero ast.Div, zero assert statements, pure stdlib only.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction

LIVE_SOTA_C70 = Fraction(216899, 125000)  # Guo2027-70a (PR #1783, 1.735192*)
BIN_BITS = 256
BIN_SCALE = 1 << BIN_BITS


def require_cond(ok, message):
    if not ok:
        raise ValueError(f"VERIFICATION FAILED: {message}")


def _reject_float(token):
    raise ValueError(f"Float literal forbidden in certificate: {token}")


def _reject_const(token):
    raise ValueError(f"Non-finite constant forbidden in certificate: {token}")


def _reject_dups(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k}")
        out[k] = v
    return out


def load_strict_cert(path):
    with open(path, "rb") as fh:
        raw = fh.read()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=_reject_float,
        parse_constant=_reject_const,
        object_pairs_hook=_reject_dups,
    )
    return data, digest


def parse_exact_rat(pair, label):
    require_cond(isinstance(pair, list) and len(pair) == 2, f"{label}: expected [num, den]")
    num, den = pair[0], pair[1]
    require_cond(
        isinstance(num, int) and not isinstance(num, bool)
        and isinstance(den, int) and not isinstance(den, bool),
        f"{label}: non-integer rational pair",
    )
    require_cond(den > 0, f"{label}: non-positive denominator")
    return Fraction(num, den)


# --- Exact outward-rounded binary fixed-point (S = 2^256) & Dual Intervals ---

def fl_div(a, b):
    require_cond(b > 0, "fl_div requires b > 0")
    return a // b


def cl_div(a, b):
    require_cond(b > 0, "cl_div requires b > 0")
    return -((-a) // b)


def fr_to_iv(fr):
    n = fr.numerator << BIN_BITS
    d = fr.denominator
    return fl_div(n, d), cl_div(n, d)


def iv_add(x, y):
    return x[0] + y[0], x[1] + y[1]


def iv_sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def iv_mul(x, y):
    p0 = x[0] * y[0]
    p1 = x[0] * y[1]
    p2 = x[1] * y[0]
    p3 = x[1] * y[1]
    return min(p0, p1, p2, p3) >> BIN_BITS, cl_div(max(p0, p1, p2, p3), BIN_SCALE)


def iv_scale_int(x, k):
    if k >= 0:
        return x[0] * k, x[1] * k
    return x[1] * k, x[0] * k


def iv_div_pos(x, y):
    require_cond(y[0] > 0, "iv_div_pos requires positive denominator")
    if x[0] >= 0:
        return fl_div(x[0] << BIN_BITS, y[1]), cl_div(x[1] << BIN_BITS, y[0])
    if x[1] <= 0:
        return fl_div(x[0] << BIN_BITS, y[0]), cl_div(x[1] << BIN_BITS, y[1])
    return fl_div(x[0] << BIN_BITS, y[0]), cl_div(x[1] << BIN_BITS, y[0])


def iv_pow_nonneg(x, n):
    if n == 0:
        return BIN_SCALE, BIN_SCALE
    res_lo, res_hi = BIN_SCALE, BIN_SCALE
    b_lo, b_hi = x[0], x[1]
    e = n
    while e > 0:
        if e & 1:
            res_lo = (res_lo * b_lo) >> BIN_BITS
            res_hi = cl_div(res_hi * b_hi, BIN_SCALE)
        e >>= 1
        if e:
            b_lo = (b_lo * b_lo) >> BIN_BITS
            b_hi = cl_div(b_hi * b_hi, BIN_SCALE)
    return res_lo, res_hi


# Dual interval: (val_iv, der_iv) where val_iv = (lo, hi), der_iv = (dlo, dhi)

def d_const(iv):
    return iv, (0, 0)


def d_add(u, v):
    return iv_add(u[0], v[0]), iv_add(u[1], v[1])


def d_sub(u, v):
    return iv_sub(u[0], v[0]), iv_sub(u[1], v[1])


def d_mul(u, v):
    val = iv_mul(u[0], v[0])
    der = iv_add(iv_mul(u[1], v[0]), iv_mul(u[0], v[1]))
    return val, der


def d_div_pos(u, v):
    val = iv_div_pos(u[0], v[0])
    num = iv_sub(iv_mul(u[1], v[0]), iv_mul(u[0], v[1]))
    den = iv_mul(v[0], v[0])
    der = iv_div_pos(num, den)
    return val, der


def d_pow_nonneg(u, n):
    if n == 0:
        return (BIN_SCALE, BIN_SCALE), (0, 0)
    if n == 1:
        return u
    un_1 = iv_pow_nonneg(u[0], n - 1)
    val = iv_mul(un_1, u[0])
    der = iv_mul(iv_scale_int(un_1, n), u[1])
    return val, der


def d_poly_eval(p_ivs, x_d):
    """Horner evaluation of polynomial p_ivs on dual interval x_d."""
    val = p_ivs[-1]
    der = (0, 0)
    for i in range(len(p_ivs) - 2, -1, -1):
        # (val, der) = (val, der) * x_d + p_ivs[i]
        val, der = d_mul((val, der), x_d)
        val = iv_add(val, p_ivs[i])
    return val, der


# --- Exact integer univariate polynomial helpers (for Bernstein 1D-collapsibility) ---

def ip_trim(p):
    q = list(p)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def ip_add(a, b, sgn=1):
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += sgn * b[i]
    return ip_trim(out)


def ip_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return ip_trim(out)


def ip_eval_rat(p, num, den):
    d = len(p) - 1
    acc = 0
    dp = 1
    npows = [1] * (d + 1)
    for i in range(1, d + 1):
        npows[i] = npows[i - 1] * num
    for i in range(d, -1, -1):
        acc += p[i] * npows[i] * dp
        dp *= den
    return acc


def bernstein_coeffs_scaled(p, lo, hi, den):
    d = len(p) - 1
    w = hi - lo
    q = [0] * (d + 1)
    dp = 1
    for i in range(d, -1, -1):
        q[i] = p[i] * dp
        dp *= den
    for j in range(d):
        for i in range(d - 1, j - 1, -1):
            q[i] += q[i + 1] * lo
    c = [0] * (d + 1)
    wp = 1
    for k in range(d + 1):
        c[k] = q[k] * wp
        wp *= w
    B = [0] * (d + 1)
    for k in range(d + 1):
        ck = c[k]
        if ck == 0:
            continue
        rem = d - k
        binom = 1
        for m in range(rem + 1):
            B[k + m] += binom * ck
            binom = (binom * (rem - m)) // (m + 1)
    return B


def certify_int_poly_nonneg_01(p_in, label, max_leaves=512):
    p = ip_trim(p_in)
    while len(p) > 1 and p[0] == 0:
        p.pop(0)
    require_cond(p[0] >= 0, f"{label}: negative at x=0")
    while len(p) > 1 and sum(p) == 0:
        q = [0] * (len(p) - 1)
        q[0] = p[0]
        for i in range(1, len(q)):
            q[i] = p[i] + q[i - 1]
        p = ip_trim(q)
    require_cond(sum(p) >= 0, f"{label}: negative at x=1")
    stack = [(0, 1, 1)]
    leaves = 0
    while stack:
        lo, hi, den = stack.pop()
        B = bernstein_coeffs_scaled(p, lo, hi, den)
        if min(B) >= 0:
            leaves += 1
            continue
        mid = lo + hi
        den2 = den * 2
        require_cond(ip_eval_rat(p, mid, den2) >= 0, f"{label}: negative at {mid}/{den2}")
        require_cond(leaves + len(stack) < max_leaves, f"{label}: exceeded Bernstein leaf cap")
        stack.append((mid, hi * 2, den2))
        stack.append((lo * 2, mid, den2))
    return leaves


# --- Exact symbolic 1D-collapsibility proof ---

def exact_comb(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def family_params(kind):
    if kind == "const":
        return 0, 0
    if kind == "lin1":
        return 2, 2
    if kind == "lin2":
        return 4, 2
    if kind == "h5_15":
        return 3, 5
    if kind == "h7_2":
        return 4, 7
    raise ValueError(f"Unknown basis family kind: {kind}")


def prove_family_1d_collapsible(kind, k):
    if kind == "const":
        require_cond(k == 0, "const must have k == 0")
        return 0
    require_cond(isinstance(k, int) and not isinstance(k, bool) and 1 <= k <= 32, f"Invalid k={k} for {kind}")
    p2, q2 = family_params(kind)
    m2 = q2 * k + p2
    A2 = p2 * (p2 + 2)
    A0 = m2 * (m2 + 2)
    A1 = (m2 + 2) * (p2 + m2) + q2 * p2 - q2 * (k + 1) * m2
    require_cond(A2 > 0 and A0 > 0 and A1 >= 0, f"Condition (2) failed for {kind}(k={k})")

    S_tab = {0: [2], 1: [2, 1]}
    U_tab = {0: [0], 1: [1]}
    max_n = max(m2, q2)
    for n in range(2, max_n + 1):
        S_tab[n] = ip_add(ip_mul([2, 1], S_tab[n - 1]), S_tab[n - 2], -1)
        U_tab[n] = ip_add(ip_mul([2, 1], U_tab[n - 1]), U_tab[n - 2], -1)

    LHS = {}
    for j in range(k + 1):
        cj = 2 * exact_comb(k, j)
        up = U_tab[m2 - q2 * j]
        py_j = [cj * c for c in up]
        for i in range(k + 2):
            ci = exact_comb(k + 1, i)
            term = [ci * c for c in py_j]
            LHS[j + i] = ip_add(LHS.get(j + i, [0]), term)

    base = {0: [1], 1: S_tab[q2], 2: [1]}
    Q = {0: [1]}
    for _ in range(k):
        Qnew = {}
        for d1, p1 in Q.items():
            for d2, p2p in base.items():
                Qnew[d1 + d2] = ip_add(Qnew.get(d1 + d2, [0]), ip_mul(p1, p2p))
        Q = Qnew
    RHS = {}
    for d1, p1 in Q.items():
        p1_2y = ip_mul(p1, [2, 1])
        RHS[d1] = ip_add(RHS.get(d1, [0]), [m2 * c for c in p1_2y])
        RHS[d1 + 1] = ip_add(RHS.get(d1 + 1, [0]), [p2 * c for c in p1_2y])

    max_dX = max(max(LHS.keys()), max(RHS.keys()))
    max_dy = max(max(len(v) for v in LHS.values()), max(len(v) for v in RHS.values())) - 1

    tot_leaves = 0
    for dy in range(max_dy + 1):
        sl = []
        for dX in range(max_dX + 1):
            lv = LHS.get(dX, [0])
            rv = RHS.get(dX, [0])
            sl.append((lv[dy] if dy < len(lv) else 0) - (rv[dy] if dy < len(rv) else 0))
        sl = ip_trim(sl)
        if all(c >= 0 for c in sl):
            continue
        tot_leaves += certify_int_poly_nonneg_01(sl, f"1D_{kind}_k{k}_y{dy}_01")
        tot_leaves += certify_int_poly_nonneg_01(list(reversed(sl)), f"1D_{kind}_k{k}_y{dy}_inf")
    return tot_leaves


# --- Exact Fraction polynomial helpers for reduced R surrogates ---

def fp_trim(p):
    q = list(p)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def fp_add(a, b, sgn=1):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += sgn * b[i]
    return fp_trim(out)


def fp_mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return fp_trim(out)


def fp_pow(a, n):
    res = [Fraction(1)]
    base = list(a)
    e = n
    while e > 0:
        if e & 1:
            res = fp_mul(res, base)
        e >>= 1
        if e:
            base = fp_mul(base, base)
    return res


def fp_div_exact(a, b):
    a = list(fp_trim(a))
    b = fp_trim(b)
    db = len(b) - 1
    lead = b[-1]
    require_cond(lead != 0, "Zero divisor")
    if len(a) - 1 < db:
        require_cond(all(c == 0 for c in a), "Inexact polynomial division")
        return [Fraction(0)]
    q = [Fraction(0)] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        coef = a[i] * Fraction(lead.denominator, lead.numerator)
        q[i - db] = coef
        for j in range(db + 1):
            a[i - db + j] -= coef * b[j]
    require_cond(all(c == 0 for c in a), "Nonzero remainder in exact division")
    return fp_trim(q)


def build_reduced_R_surrogates(M):
    """Build exact well-conditioned Fraction polynomials in w=(1-t)/(1+t) and u=(1-v)/(1+v):
      R_L(t)       = P_RL(w)                  (pure polynomial in w in [0, 1], coeffs in [-1, 1]!)
      v^2 R_R(1/v) = P_RR(u) / (1 + u)^2      (numerator in u in [0, 1], coeffs in [-1, 1]!)
    """
    require_cond(isinstance(M, int) and not isinstance(M, bool) and 1 <= M <= 12, f"Invalid M={M}")
    S = [Fraction(0)] * (2 * M)
    for j in range(M):
        S[2 * j] = Fraction(1, 2 * j + 1)
    # R_L(w) = (1+w)^2/4 * (1 - (1-w)^2 * S(w)) / w
    q_l = fp_mul([Fraction(1), Fraction(-2), Fraction(1)], S)
    diff_l = [Fraction(1) - q_l[0]] + [-c for c in q_l[1:]]
    require_cond(diff_l[0] == 0, "R_L(w) w-cancellation failed")
    P_RL = fp_mul([Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)], diff_l[1:])

    # v^2 R_R(1/v) = (1-u)^3 / (4 (1+u)^2) * [ (1-u) * ((1+u)^2 S(u) - 1)/u + (1+u) u^{2M-1}/(2M+1) ]
    q_r = fp_mul([Fraction(1), Fraction(2), Fraction(1)], S)
    diff_r = [q_r[0] - Fraction(1)] + list(q_r[1:])
    require_cond(diff_r[0] == 0, "R_R(u) u-cancellation failed")
    brack1 = fp_mul([Fraction(1), Fraction(-1)], diff_r[1:])
    tail_r = [Fraction(0)] * (2 * M - 1) + [Fraction(1, 2 * M + 1), Fraction(1, 2 * M + 1)]
    brack = fp_add(brack1, tail_r)
    P_RR = fp_mul([Fraction(1, 4), Fraction(-3, 4), Fraction(3, 4), Fraction(-1, 4)], brack)
    return P_RL, P_RR


# --- Dual-interval centered-form evaluators (zero-cancellation monotone-factor form) ---

def d_y_t(t_d, q2, d_iv):
    """Exact zero-cancellation dual interval for y(t) = t^{q2} / (t^{q2} + d) on t in [a, b] >= 0.
    y(t) is strictly increasing => val in [y(a), y(b)] subset [0, 1];
    y'(t) = q2 * d * t^{q2 - 1} / (t^{q2} + d)^2 >= 0 (all positive terms!).
    """
    a, b = t_d[0]
    aq_lo, aq_hi = iv_pow_nonneg((a, a), q2)
    bq_lo, bq_hi = iv_pow_nonneg((b, b), q2)
    y_lo = fl_div(aq_lo << BIN_BITS, aq_hi + d_iv[1])
    y_hi = cl_div(bq_hi << BIN_BITS, bq_lo + d_iv[0])
    if y_hi > BIN_SCALE:
        y_hi = BIN_SCALE
    # Derivative y'(t) = q2 * d * t^{q2-1} / (t^{q2} + d)^2
    tm1_iv = iv_pow_nonneg((a, b), q2 - 1)
    num_iv = iv_scale_int(iv_mul(d_iv, tm1_iv), q2)
    den_lo_base = aq_lo + d_iv[0]
    den_hi_base = bq_hi + d_iv[1]
    den_iv = ((den_lo_base * den_lo_base) >> BIN_BITS, cl_div(den_hi_base * den_hi_base, BIN_SCALE))
    yp_iv = iv_div_pos(num_iv, den_iv)
    return (y_lo, y_hi), yp_iv


def d_z_v(v_d, q2, d_iv):
    """Exact zero-cancellation dual interval for z(v) = 1 / (1 + d * v^{q2}) on v in [a, b] >= 0.
    z(v) is strictly decreasing => val in [z(b), z(a)] subset (0, 1];
    z'(v) = -q2 * d * v^{q2 - 1} / (1 + d * v^{q2})^2 <= 0 (no subtraction!).
    """
    a, b = v_d[0]
    aq_lo, aq_hi = iv_pow_nonneg((a, a), q2)
    bq_lo, bq_hi = iv_pow_nonneg((b, b), q2)
    den_a_lo = BIN_SCALE + ((d_iv[0] * aq_lo) >> BIN_BITS)
    den_b_hi = BIN_SCALE + cl_div(d_iv[1] * bq_hi, BIN_SCALE)
    z_lo = fl_div(BIN_SCALE << BIN_BITS, den_b_hi)
    z_hi = cl_div(BIN_SCALE << BIN_BITS, den_a_lo)
    if z_hi > BIN_SCALE:
        z_hi = BIN_SCALE
    vm1_iv = iv_pow_nonneg((a, b), q2 - 1)
    mag_num = iv_scale_int(iv_mul(d_iv, vm1_iv), q2)
    den_iv = ((den_a_lo * den_a_lo) >> BIN_BITS, cl_div(den_b_hi * den_b_hi, BIN_SCALE))
    mag_iv = iv_div_pos(mag_num, den_iv)
    return (z_lo, z_hi), (-mag_iv[1], -mag_iv[0])


def d_eval_f0_t(terms_bin, t_d):
    """Zero-cancellation dual interval of f0(t^2) = sum w_i * t^{p2} * y(t)^k."""
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_bin:
        if kind == "const":
            acc = d_add(acc, d_const(w_iv))
        else:
            y_d = d_y_t(t_d, q2, d_iv)
            rk = d_pow_nonneg(y_d, k)
            tp = d_pow_nonneg(t_d, p2)
            acc = d_add(acc, d_mul(d_const(w_iv), d_mul(tp, rk)))
    return acc


def d_eval_r2g_t(terms_bin, t_d):
    """Zero-cancellation dual interval of r^2 g(t^2) = sum w_i * t^{p2} * y(t)^k * (((p2+2)/2)*y(t) + ((m+2)/2)*(1 - y(t))).
    Notice: ((p2+2)/2 * t^{q2} + (m+2)/2 * d)/(t^{q2}+d) = (m+2)/2 - (m - p2)/2 * y(t) = (m+2)/2 - (q2*k/2) * y(t)!
    """
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_bin:
        if kind == "const":
            acc = d_add(acc, d_const(w_iv))
        else:
            y_d = d_y_t(t_d, q2, d_iv)
            rk = d_pow_nonneg(y_d, k)
            tp = d_pow_nonneg(t_d, p2)
            # fac = (m+2)/2 - (q2*k/2) * y(t)
            c_m = d_const(fr_to_iv(Fraction(m + 2, 2)))
            c_q = d_const(fr_to_iv(Fraction(q2 * k, 2)))
            fac = d_sub(c_m, d_mul(c_q, y_d))
            acc = d_add(acc, d_mul(d_const(w_iv), d_mul(d_mul(tp, rk), fac)))
    return acc


def d_eval_v4_f0_v(terms_bin, v_d):
    """Zero-cancellation dual interval of v^4 f0(1/v^2) = sum w_i * v^{4 - p2} * z(v)^k."""
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_bin:
        if kind == "const":
            acc = d_add(acc, d_mul(d_const(w_iv), d_pow_nonneg(v_d, 4)))
        else:
            z_d = d_z_v(v_d, q2, d_iv)
            zk = d_pow_nonneg(z_d, k)
            vp = d_pow_nonneg(v_d, 4 - p2)
            acc = d_add(acc, d_mul(d_const(w_iv), d_mul(vp, zk)))
    return acc


def d_eval_v4_r2g_v(terms_bin, v_d):
    """Zero-cancellation dual interval of v^4 r^2 g(1/v^2) = sum w_i * v^{4 - p2} * z(v)^k * ((m+2)/2 - (q2*k/2)*z(v))."""
    acc = ((0, 0), (0, 0))
    for kind, k, p2, q2, m, d_iv, w_iv in terms_bin:
        if kind == "const":
            acc = d_add(acc, d_mul(d_const(w_iv), d_pow_nonneg(v_d, 4)))
        else:
            z_d = d_z_v(v_d, q2, d_iv)
            zk = d_pow_nonneg(z_d, k)
            vp = d_pow_nonneg(v_d, 4 - p2)
            c_m = d_const(fr_to_iv(Fraction(m + 2, 2)))
            c_q = d_const(fr_to_iv(Fraction(q2 * k, 2)))
            fac = d_sub(c_m, d_mul(c_q, z_d))
            acc = d_add(acc, d_mul(d_const(w_iv), d_mul(d_mul(vp, zk), fac)))
    return acc


def certify_centered_01(dual_gap_fn, label, max_leaves=10000):
    """Dyadic centered-form + monotonicity (Mean Value Theorem) subdivision on [0, BIN_SCALE]."""
    stack = [(0, BIN_SCALE)]
    leaves = 0
    while stack:
        a, b = stack.pop()
        x_iv = ((a, b), (BIN_SCALE, BIN_SCALE))
        val_iv, der_iv = dual_gap_fn(x_iv)
        if val_iv[0] >= 0:
            leaves += 1
            continue
        # Monotonicity shortcut: if F' >= 0 on [a,b], min is at a; if F' <= 0 on [a,b], min is at b!
        if der_iv[0] >= 0:
            fa_iv, _ = dual_gap_fn(((a, a), (BIN_SCALE, BIN_SCALE)))
            if fa_iv[0] >= 0:
                leaves += 1
                continue
        elif der_iv[1] <= 0:
            fb_iv, _ = dual_gap_fn(((b, b), (BIN_SCALE, BIN_SCALE)))
            if fb_iv[0] >= 0:
                leaves += 1
                continue
        mid = (a + b) >> 1
        m_iv = ((mid, mid), (BIN_SCALE, BIN_SCALE))
        fm_iv, _ = dual_gap_fn(m_iv)
        require_cond(fm_iv[0] >= 0, f"{label}: negative midpoint at {mid}/{BIN_SCALE}")
        # Mean Value Theorem: F(x) >= fm_lo - h * max(|d_lo|, |d_hi|) where h = max(mid-a, b-mid)
        h = max(mid - a, b - mid)
        dmax = max(abs(der_iv[0]), abs(der_iv[1]))
        mvt_lo = fm_iv[0] - cl_div(h * dmax, BIN_SCALE)
        if mvt_lo >= 0:
            leaves += 1
            continue
        require_cond(b - a > 1, f"{label}: interval collapsed at {a}")
        require_cond(leaves + len(stack) < max_leaves, f"{label}: exceeded {max_leaves} leaves")
        stack.append((mid, b))
        stack.append((a, mid))
    return leaves


# --- Exact Fraction Machin pi and Taylor exp ---

def atan_inv_iv(k, n_terms):
    s = Fraction(0)
    k2 = k * k
    den = k
    for j in range(n_terms):
        term = Fraction(1, (2 * j + 1) * den)
        if j & 1:
            s -= term
        else:
            s += term
        den *= k2
    nxt = Fraction(1, (2 * n_terms + 1) * den)
    if n_terms & 1:
        return s - nxt, s
    return s, s + nxt


def exact_pi_iv():
    a_lo, a_hi = atan_inv_iv(5, 36)
    b_lo, b_hi = atan_inv_iv(239, 14)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def exact_exp_iv(x_fr, n_terms=48):
    require_cond(Fraction(-1) <= x_fr <= Fraction(1), "exp domain |x| <= 1")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n_terms):
        s += term
        term = term * x_fr * Fraction(1, k + 1)
    rem = abs(term) * Fraction(3, 1)
    return s - rem, s + rem


def verify_certificate(cert_path, quiet=False):
    cert, sha = load_strict_cert(cert_path)
    require_cond(cert.get("schema") == "c70a_halfint_v2", "Unexpected schema")
    M = cert["surrogate_order_M"]
    c_fr = parse_exact_rat(cert["h_param_c"], "h_param_c")
    require_cond(c_fr > 0, "h_param_c must be positive")

    tb = cert["target_bounds"]
    c70_ub = parse_exact_rat(tb["C_70_upper"], "C_70_upper")
    lsym_ub = parse_exact_rat(tb["L_sym_upper"], "L_sym_upper")
    require_cond(c70_ub < LIVE_SOTA_C70, f"C_70_upper {c70_ub} does not beat SOTA {LIVE_SOTA_C70}")

    # 1. Verify all basis terms and symbolically prove 1D-collapsibility
    basis = cert["basis_terms"]
    require_cond(isinstance(basis, list) and len(basis) >= 1, "Empty basis_terms")
    checked = {}
    terms_bin = []
    for idx, item in enumerate(basis):
        kind = item["kind"]
        k = item["k"]
        pole = parse_exact_rat(item["pole"], f"basis[{idx}].pole")
        weight = parse_exact_rat(item["weight"], f"basis[{idx}].weight")
        require_cond(weight > 0, f"basis[{idx}]: non-positive weight")
        if kind != "const":
            require_cond(pole > 0, f"basis[{idx}]: non-positive pole")
        if (kind, k) not in checked:
            checked[(kind, k)] = prove_family_1d_collapsible(kind, k)
        p2, q2 = family_params(kind)
        m = q2 * k + p2
        terms_bin.append((kind, k, p2, q2, m, fr_to_iv(pole), fr_to_iv(weight)))

    # 2. Build exact well-conditioned R surrogates in w=(1-t)/(1+t) and u=(1-v)/(1+v)
    P_RL, P_RR = build_reduced_R_surrogates(M)
    p_rl_iv = [fr_to_iv(c) for c in P_RL]
    p_rr_iv = [fr_to_iv(c) for c in P_RR]
    c_d = d_const(fr_to_iv(c_fr))
    one_d = d_const((BIN_SCALE, BIN_SCALE))

    # 3. Certify op_L on t in [0, 1]
    def op_l_dual(t_d):
        lhs = d_eval_r2g_t(terms_bin, t_d)
        w_d = d_div_pos(d_sub(one_d, t_d), d_add(one_d, t_d))
        r_d = d_poly_eval(p_rl_iv, w_d)
        rhs_b = d_add(r_d, d_mul(c_d, d_pow_nonneg(t_d, 2)))
        return d_sub(lhs, d_mul(rhs_b, rhs_b))

    require_cond(op_l_dual(((0, 0), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "op_L failed at t=0")
    require_cond(op_l_dual(((BIN_SCALE, BIN_SCALE), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "op_L failed at t=1")
    op_l_leaves = certify_centered_01(op_l_dual, "op_left_[0,1]")

    # 4. Certify op_R on v in [0, 1]
    def op_r_dual(v_d):
        lhs = d_eval_v4_r2g_v(terms_bin, v_d)
        u_d = d_div_pos(d_sub(one_d, v_d), d_add(one_d, v_d))
        r_d = d_div_pos(d_poly_eval(p_rr_iv, u_d), d_pow_nonneg(d_add(one_d, u_d), 2))
        rhs_b = d_add(r_d, c_d)
        return d_sub(lhs, d_mul(rhs_b, rhs_b))

    require_cond(op_r_dual(((0, 0), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "op_R failed at v=0")
    require_cond(op_r_dual(((BIN_SCALE, BIN_SCALE), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "op_R failed at v=1")
    op_r_leaves = certify_centered_01(op_r_dual, "op_right_[1,inf)")

    # 5. Certify Upper Envelope on (0, inf)
    ue = cert["upper_envelope"]
    C0 = parse_exact_rat(ue["C0"], "C0")
    C1 = parse_exact_rat(ue["C1"], "C1")
    C2 = parse_exact_rat(ue["C2"], "C2")
    C3 = parse_exact_rat(ue["C3"], "C3")
    require_cond(C0 > 0 and C2 > 0 and C3 >= 0, "Invalid envelope constants")
    C3_d = d_const(fr_to_iv(C3))
    ql_iv = [fr_to_iv(C0 - C1 + C2), (0, 0), fr_to_iv(C1 - 2 * C2), (0, 0), fr_to_iv(C2)]
    qr_iv = [fr_to_iv(C2), (0, 0), fr_to_iv(C1 - 2 * C2), (0, 0), fr_to_iv(C0 - C1 + C2)]
    inv_odd_d = [d_const(fr_to_iv(Fraction(4, 2 * j + 1))) for j in range(M)]
    inv_tail_d = d_const(fr_to_iv(Fraction(1, 2 * M + 1)))

    def env_l_dual(t_d):
        q_d = d_poly_eval(ql_iv, t_d)
        w_d = d_div_pos(d_sub(one_d, t_d), d_add(one_d, t_d))
        w2_d = d_mul(w_d, w_d)
        s_d = ((0, 0), (0, 0))
        wp = w_d
        for j in range(M):
            s_d = d_add(s_d, d_mul(inv_odd_d[j], wp))
            if j + 1 < M:
                wp = d_mul(wp, w2_d)
        e_d = d_add(d_sub(d_pow_nonneg(t_d, 2), one_d), s_d)
        f_d = d_eval_f0_t(terms_bin, t_d)
        return d_sub(d_add(q_d, d_mul(C3_d, e_d)), f_d)

    require_cond(env_l_dual(((0, 0), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "env_L failed at t=0")
    require_cond(env_l_dual(((BIN_SCALE, BIN_SCALE), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "env_L failed at t=1")
    env_l_leaves = certify_centered_01(env_l_dual, "env_left_[0,1]")

    def env_r_dual(v_d):
        q_d = d_poly_eval(qr_iv, v_d)
        u_d = d_div_pos(d_sub(one_d, v_d), d_add(one_d, v_d))
        u2_d = d_mul(u_d, u_d)
        s_d = ((0, 0), (0, 0))
        up = u_d
        for j in range(M):
            s_d = d_add(s_d, d_mul(inv_odd_d[j], up))
            up = d_mul(up, u2_d)
        # up is now u^{2M+1}
        v2 = d_pow_nonneg(v_d, 2)
        v3 = d_mul(v2, v_d)
        v4 = d_mul(v2, v2)
        vp1_2 = d_pow_nonneg(d_add(one_d, v_d), 2)
        tail = d_mul(inv_tail_d, d_mul(v3, d_mul(vp1_2, up)))
        e_d = d_sub(d_sub(d_sub(v2, v4), d_mul(v4, s_d)), tail)
        f_d = d_eval_v4_f0_v(terms_bin, v_d)
        return d_sub(d_add(q_d, d_mul(C3_d, e_d)), f_d)

    require_cond(env_r_dual(((0, 0), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "env_R failed at v=0")
    require_cond(env_r_dual(((BIN_SCALE, BIN_SCALE), (BIN_SCALE, BIN_SCALE)))[0][0] >= 0, "env_R failed at v=1")
    env_r_leaves = certify_centered_01(env_r_dual, "env_right_[1,inf)")

    # 6. Certify Self-Referential Entropy-Feedback Quadratic Envelope
    eqe = cert["entropy_quadratic_envelope"]
    v0 = parse_exact_rat(eqe["v0"], "v0")
    j0 = parse_exact_rat(eqe["j0"], "j0")
    require_cond(v0 > 0 and j0 > 0, "v0 and j0 must be positive")
    B = 2 * c_fr - C3 * Fraction(1, 2)
    Q2 = 2 * C2 - 2 * c_fr * C3 + C3 * C3 * Fraction(1, 4)
    D = B - Fraction(v0.denominator, 3 * v0.denominator + v0.numerator)
    disc_j = 4 * Q2 * j0 * j0 - 4 * D * C0 * j0 + C0 * C0
    require_cond(B > 0 and Q2 > 0 and D > 0, "Quadratic envelope positivity failed")
    require_cond(D * D > Q2, "D^2 <= Q2 in quadratic envelope")
    require_cond(disc_j < 0, f"Quadratic envelope discriminant >= 0: {disc_j}")

    # 7. Final Transcendental Bounds
    pref_sq = 2 * (Fraction(1) + v0 * Fraction(1, 3))
    shift = v0 * Fraction(1, 2) * Fraction(v0.denominator, 3 * v0.denominator + v0.numerator)
    exp_arg = j0 - shift
    _, exp_hi = exact_exp_iv(exp_arg, 48)
    c70_sq_hi = pref_sq * exp_hi * exp_hi
    require_cond(c70_sq_hi < c70_ub * c70_ub, "Certified C_70 bound exceeds C_70_upper")

    pi_lo, _ = exact_pi_iv()
    e_lo, _ = exact_exp_iv(Fraction(1, 1), 48)
    lsym_sq_hi = c70_sq_hi * Fraction(1, 4) * Fraction(pi_lo.denominator, pi_lo.numerator) * Fraction(e_lo.denominator, e_lo.numerator)
    require_cond(lsym_sq_hi < lsym_ub * lsym_ub, "Certified L_sym bound exceeds L_sym_upper")

    if not quiet:
        print("=== C_70a v2 ZERO-FLOAT VERIFICATION V1 PASSED ===")
        print(f"  Certificate SHA-256: {sha}")
        print(f"  Basis terms:         {len(terms_bin)} ({len(checked)} families symbolically 1D-collapsible, {sum(checked.values())} Bernstein y-slice leaves)")
        print(f"  Surrogate order M:   {M}")
        print(f"  MVT interval leaves: op_L={op_l_leaves}, op_R={op_r_leaves}, env_L={env_l_leaves}, env_R={env_r_leaves}")
        print(f"  Target C_70 upper:   {c70_ub} (< SOTA {LIVE_SOTA_C70})")
        print(f"  Target L_sym upper:  {lsym_ub}")
    return {
        "sha256": sha,
        "leaves": (op_l_leaves, op_r_leaves, env_l_leaves, env_r_leaves),
        "c70_ub": c70_ub,
        "lsym_ub": lsym_ub,
    }


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "certificates", "c70a_v2_record.json")
    verify_certificate(path)


if __name__ == "__main__":
    main()
