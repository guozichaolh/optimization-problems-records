#!/usr/bin/env python3
"""
Standalone Pure-Python-3-Stdlib Zero-Float Exact Rational Verifier
for Constant C_10b (Complex Grothendieck Constant K_G^C Upper Bound).

Unconditionally certifies from first principles:
  1. Built-in AST zero-float / zero-ast.Div / zero-assert self-audit.
  2. Exact rational weights w_i > 0, sum(w_i) == 1.
  3. RealRho branches: exact ||P||_1 <= 1, exact rational Laguerre-Mehler
     convolution, and rigorous adaptive-bisection Cauchy circle tail bound
     on |s| = R_rad > 1 via dist(1, [0, s P(s)^2]) >= d_seg > 0.
  4. DMono branches: exact 0 < a < 1, exact sparse series, geometric tail.
  5. SmoothZeroQuad (SZQ) branches: exact Re(c_F0 * conj(c_G0)) == 0,
     exact monotone tail disk proof for u^2 >= T_cut, exact 2nd-order
     complex-convexity tangent-chord bisection disk proof |F(u)|, |G(u)| <= 1
     on [0, U_cut], exact Laguerre-Mehler series, and exact Eulerian tail.
  6. Exact integer certification M_lo * claimed_ub > 1 => K_G^C < claimed_ub.

Run under hardened Python:
  py -3.12 -B -O -I -S verify_c10b.py certificates/c10b_record.json
"""
import ast
import json
import pathlib
import sys
from fractions import Fraction

BITS = 112
SCALE = 1 << BITS

FORBIDDEN_IMPORTS = frozenset({
    "math", "cmath", "decimal", "numpy", "scipy", "mpmath", "sympy", "statistics",
})
FORBIDDEN_CALLS = frozenset({"float", "round", "complex"})


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def audit_self_zero_float(src_path=None):
    """AST self-audit: zero float literals, zero ast.Div (/), zero assert, zero float/math calls."""
    path = pathlib.Path(__file__) if src_path is None else pathlib.Path(src_path)
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    violations = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"line {node.lineno}: float/complex literal {node.value!r}")
        elif isinstance(node, ast.Div):
            violations.append(f"line {getattr(node, 'lineno', '?')}: true-division operator /")
        elif isinstance(node, ast.Assert):
            violations.append(f"line {node.lineno}: assert statement forbidden")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    violations.append(f"line {node.lineno}: forbidden import {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root in FORBIDDEN_IMPORTS:
                violations.append(f"line {node.lineno}: forbidden import from {node.module}")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in FORBIDDEN_CALLS:
                violations.append(f"line {node.lineno}: forbidden call {node.func.id}()")
    check(not violations, "AST zero-float self-audit FAILED:\n" + "\n".join(violations))


# ---------------------------------------------------------------------------
# Exact integer & fixed-point (SCALE = 2^112) interval arithmetic primitives
# ---------------------------------------------------------------------------

def div_floor(a, b):
    check(b > 0, "div_floor requires positive denominator")
    return a // b


def div_ceil(a, b):
    check(b > 0, "div_ceil requires positive denominator")
    return -((-a) // b)


def isqrt_floor(n):
    check(n >= 0, "isqrt_floor requires non-negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def isqrt_ceil(n):
    r = isqrt_floor(n)
    return r if r * r == n else r + 1


def fp_sqrt_lo(x_fp):
    check(x_fp >= 0, "fp_sqrt_lo requires x_fp >= 0")
    return isqrt_floor(x_fp << BITS)


def fp_sqrt_hi(x_fp):
    check(x_fp >= 0, "fp_sqrt_hi requires x_fp >= 0")
    return isqrt_ceil(x_fp << BITS)


def frac_div(a, b):
    check(b.numerator != 0, "Division by zero Fraction")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def frac_to_fp_bounds(fr):
    """Return (lo, hi) integers such that lo / SCALE <= fr <= hi / SCALE."""
    num = fr.numerator << BITS
    den = fr.denominator
    lo = num // den
    hi = lo if (num % den == 0) else (lo + 1)
    return lo, hi


def parse_exact_fraction(val):
    """Strict rational parser: accepts int or exact integer/rational string (no decimal float)."""
    if isinstance(val, bool):
        raise ValueError(f"Boolean not allowed as rational: {val!r}")
    if isinstance(val, int):
        return Fraction(val, 1)
    check(isinstance(val, str), f"Expected exact rational string or int, got {type(val).__name__}")
    s = val.strip()
    check("." not in s and "e" not in s and "E" not in s, f"Decimal/scientific literal rejected: {s!r}")
    if "/" in s:
        parts = s.split("/")
        check(len(parts) == 2, f"Invalid fraction string: {s!r}")
        p = int(parts[0].strip())
        q = int(parts[1].strip())
        check(q > 0, f"Non-positive denominator in {s!r}")
        return Fraction(p, q)
    return Fraction(int(s), 1)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4) >> BITS
    hi = div_ceil(max(p1, p2, p3, p4), SCALE)
    return (lo, hi)


def iv_mul_nonneg(a_lo, a_hi, b_lo, b_hi):
    return ((a_lo * b_lo) >> BITS, div_ceil(a_hi * b_hi, SCALE))


def iv_abs_hi(a):
    return max(-a[0], a[1])


def iv_sqr(a):
    if a[0] >= 0:
        return ((a[0] * a[0]) >> BITS, div_ceil(a[1] * a[1], SCALE))
    if a[1] <= 0:
        return ((a[1] * a[1]) >> BITS, div_ceil(a[0] * a[0], SCALE))
    m = max(-a[0], a[1])
    return (0, div_ceil(m * m, SCALE))


def fp_div_lo(a_fp, b_fp):
    check(b_fp > 0, "fp_div_lo requires b_fp > 0")
    return (a_fp << BITS) // b_fp


def fp_div_hi(a_fp, b_fp):
    check(b_fp > 0, "fp_div_hi requires b_fp > 0")
    return div_ceil(a_fp << BITS, b_fp)


# ---------------------------------------------------------------------------
# Transcendental enclosures: pi (Machin), exp(-y), sin/cos
# ---------------------------------------------------------------------------

def atan_inv_bounds(m, guard_bits=24):
    """Rigorous (lo, hi) fixed-point enclosure for arctan(1/m), m >= 5."""
    G = BITS + guard_bits
    S = 1 << G
    m2 = m * m
    # Compute term_0 = floor(S / m) with exact upper/lower tracking
    lo_sum = 0
    hi_sum = 0
    # Use exact integer power m^(2k+1) via Fraction-free division
    denom_pow = m
    k = 0
    while True:
        denom = (2 * k + 1) * denom_pow
        t_lo = S // denom
        t_hi = t_lo + 1
        if k & 1 == 0:
            lo_sum += t_lo
            hi_sum += t_hi
        else:
            lo_sum -= t_hi
            hi_sum -= t_lo
        if t_hi <= 1:
            # Alternating series remainder: if last term added (k even), true value <= partial;
            # if last term subtracted (k odd), true value >= partial.
            if k & 1 == 0:
                lo_sum -= t_hi
            else:
                hi_sum += t_hi
            break
        denom_pow *= m2
        k += 1
    return (lo_sum >> guard_bits, div_ceil(hi_sum, 1 << guard_bits))


def compute_pi_bounds():
    """Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    a5_lo, a5_hi = atan_inv_bounds(5)
    a239_lo, a239_hi = atan_inv_bounds(239)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    check(pi_lo < pi_hi, "Invalid pi enclosure")
    return pi_lo, pi_hi


def exp_neg_small_bounds(z_num, z_den):
    """Rigorous (lo, hi) for exp(-z) with 0 <= z = z_num/z_den <= 1/2."""
    check(0 <= z_num and z_den > 0 and 2 * z_num <= z_den, "z out of [0, 1/2]")
    if z_num == 0:
        return (SCALE, SCALE)
    G = BITS + 24
    S = 1 << G
    lo_sum = S
    hi_sum = S
    p_num = 1
    p_den = 1
    k = 1
    while True:
        p_num *= z_num
        p_den *= z_den * k
        t_lo = (S * p_num) // p_den
        t_hi = t_lo + 1
        if k & 1 == 1:
            lo_sum -= t_hi
            hi_sum -= t_lo
        else:
            lo_sum += t_lo
            hi_sum += t_hi
        if t_hi <= 1:
            if k & 1 == 1:
                hi_sum += t_hi
            else:
                lo_sum -= t_hi
            break
        k += 1
    lo_fp = max(0, lo_sum >> 24)
    hi_fp = min(SCALE, div_ceil(hi_sum, 1 << 24))
    return (lo_fp, hi_fp)


def exp_neg_bounds(y_num, y_den):
    """Rigorous (lo, hi) fixed-point enclosure for exp(-y_num / y_den), y >= 0."""
    check(y_num >= 0 and y_den > 0, "exp_neg_bounds requires y >= 0")
    if y_num == 0:
        return (SCALE, SCALE)
    # Choose k >= 0 such that y / 2^k <= 1/4
    k = 0
    den_s = y_den
    while 4 * y_num > den_s:
        den_s <<= 1
        k += 1
    # Use extra guard precision during squaring so rounding never drifts
    # Wait: at 112 bits, k <= 12 loses at most ~14 bits -> 98 bits accurate (29+ decimal digits)
    lo, hi = exp_neg_small_bounds(y_num, den_s)
    for _ in range(k):
        lo = (lo * lo) >> BITS
        hi = div_ceil(hi * hi, SCALE)
        if hi > SCALE:
            hi = SCALE
    return (lo, hi)


def sincos_bounds(theta_fp):
    """Rigorous (sin_lo, sin_hi), (cos_lo, cos_hi) for 0 <= theta_fp <= pi_hi."""
    check(theta_fp >= 0, "theta_fp must be >= 0")
    # Alternating Taylor series around 0; since theta <= 3.15, terms shrink fast after k >= 4
    G = BITS + 28
    # Scale theta_fp from BITS to G bits
    x = theta_fp << 28
    S = 1 << G
    # cos(x) = sum_{k>=0} (-1)^k x^{2k} / (2k)!
    # sin(x) = sum_{k>=0} (-1)^k x^{2k+1} / (2k+1)!
    # Maintain exact enclosure of x^m / m!
    # Start m=0: [S, S]
    cos_lo, cos_hi = S, S
    sin_lo, sin_hi = 0, 0
    t_lo, t_hi = S, S
    m = 0
    while True:
        m += 1
        # Multiply by x / m (with x >= 0)
        t_lo = (t_lo * x) // (S * m)
        t_hi = div_ceil(t_hi * x, S * m)
        rem_idx = m & 3
        if rem_idx == 1:
            sin_lo += t_lo
            sin_hi += t_hi
        elif rem_idx == 2:
            cos_lo -= t_hi
            cos_hi -= t_lo
        elif rem_idx == 3:
            sin_lo -= t_hi
            sin_hi -= t_lo
        else:
            cos_lo += t_lo
            cos_hi += t_hi
        if m >= 12 and t_hi <= 2:
            # Remaining tail for both sin and cos is bounded by 2 * t_hi since x / (m+1) < 1/3
            err = 2 * t_hi
            sin_lo -= err
            sin_hi += err
            cos_lo -= err
            cos_hi += err
            break
    s_lo = max(-SCALE, sin_lo >> 28)
    s_hi = min(SCALE, div_ceil(sin_hi, 1 << 28))
    c_lo = max(-SCALE, cos_lo >> 28)
    c_hi = min(SCALE, div_ceil(cos_hi, 1 << 28))
    return (s_lo, s_hi), (c_lo, c_hi)


# ---------------------------------------------------------------------------
# Alpha_m / (pi/4) exact rational table
# ---------------------------------------------------------------------------

def build_alpha_tilde(max_m):
    """Exact rational table alpha_tilde[m] = alpha_m / (pi/4)."""
    res = [Fraction(1, 1)]
    for m in range(1, max_m + 1):
        res.append(res[-1] * Fraction((2 * m - 1) * (2 * m - 1), 4 * m * (m + 1)))
    return res


# ---------------------------------------------------------------------------
# Family 1: RealRho verification (exact convolution + Cauchy circle cover)
# ---------------------------------------------------------------------------

def poly_mul_iv(a_lo, a_hi, b_lo, b_hi, max_len):
    """Rigorous fixed-point interval polynomial convolution up to length max_len."""
    la = len(a_lo)
    lb = len(b_lo)
    out_len = min(max_len, la + lb - 1)
    o_lo = [0] * out_len
    o_hi = [0] * out_len
    for i in range(la):
        al = a_lo[i]
        ah = a_hi[i]
        if al == 0 and ah == 0:
            continue
        lim = min(lb, out_len - i)
        for j in range(lim):
            bl = b_lo[j]
            bh = b_hi[j]
            if bl == 0 and bh == 0:
                continue
            p1 = al * bl
            p2 = al * bh
            p3 = ah * bl
            p4 = ah * bh
            lo_p = p1 if p1 < p2 else p2
            if p3 < lo_p:
                lo_p = p3
            if p4 < lo_p:
                lo_p = p4
            hi_p = p1 if p1 > p2 else p2
            if p3 > hi_p:
                hi_p = p3
            if p4 > hi_p:
                hi_p = p4
            o_lo[i + j] += lo_p >> BITS
            o_hi[i + j] += div_ceil(hi_p, SCALE)
    return o_lo, o_hi


def poly_mul_exact(a, b, max_len):
    la = len(a)
    lb = len(b)
    out_len = min(max_len, la + lb - 1)
    out = [Fraction(0, 1)] * out_len
    for i in range(la):
        ai = a[i]
        if ai == 0:
            continue
        lim = min(lb, out_len - i)
        for j in range(lim):
            bj = b[j]
            if bj != 0:
                out[i + j] += ai * bj
    return out


def dist_1_to_seg_0_u_lo(u_re_iv, u_im_iv):
    """
    Rigorous fixed-point lower bound on dist(1, [0, u]) for u in box u_re_iv x u_im_iv.
    Let u_0 be midpoint of box and r_box be half-diagonal radius.
    Then dist(1, [0, u]) >= dist(1, [0, u_0]) - r_box (Wait: segment [0, u] moves by <= |u - u_0| <= r_box!).
    Proof: for any t in [0, 1], |(1 - t*u) - (1 - t*u_0)| = t*|u - u_0| <= r_box.
    """
    re0 = (u_re_iv[0] + u_re_iv[1]) >> 1
    im0 = (u_im_iv[0] + u_im_iv[1]) >> 1
    dr = div_ceil(u_re_iv[1] - u_re_iv[0], 2) + 1
    di = div_ceil(u_im_iv[1] - u_im_iv[0], 2) + 1
    r_box = isqrt_ceil(dr * dr + di * di)

    # Exact lower bound on dist(1, [0, u_0]) where u_0 = (re0, im0) / SCALE
    # Parameter t* = clamp(re0 / (re0^2 + im0^2), 0, 1)
    u2 = re0 * re0 + im0 * im0  # scaled by SCALE^2
    if re0 <= 0 or u2 == 0:
        # Closest point on [0, u_0] to (1, 0) is (0, 0), distance = 1
        d0_lo = SCALE
    elif re0 * SCALE >= u2:
        # Closest point is u_0 = (re0, im0) / SCALE
        dx = SCALE - re0
        d0_lo = isqrt_floor(dx * dx + im0 * im0)
    else:
        # Closest point is interior: distance = |im0| / |u_0|
        # d0^2 = (im0^2 * SCALE^2) / u2  (in SCALE^2 units)
        d0_sq = (im0 * im0 * SCALE * SCALE) // u2
        d0_lo = isqrt_floor(d0_sq)

    return d0_lo - r_box


def verify_realrho_branch(br, R_global, alpha_tilde, pi_lo, pi_hi):
    """Verify RealRho branch: ||P||_1 <= 1, exact q_tilde[0..R_b-1], and Cauchy tail."""
    P_raw = br["P"]
    check(isinstance(P_raw, dict) and len(P_raw) > 0, f"Empty P in {br.get('name')}")
    P_map = {}
    max_k = 0
    l1_norm = Fraction(0, 1)
    for k_str, v_str in P_raw.items():
        k = int(k_str)
        check(k >= 0, f"Negative degree {k} in {br.get('name')}")
        c = parse_exact_fraction(v_str)
        P_map[k] = c
        l1_norm += abs(c)
        if k > max_k:
            max_k = k
    check(l1_norm <= Fraction(1, 1), f"RealRho {br.get('name')} violates ||P||_1 <= 1: {l1_norm}")

    R_b = int(br.get("R_branch", R_global))
    check(60 <= R_b <= R_global, f"Invalid R_branch={R_b} in {br.get('name')}")
    R_rad = parse_exact_fraction(br["cauchy_R"])
    check(R_rad > Fraction(1, 1), f"cauchy_R must be > 1 in {br.get('name')}")

    # Dense exact rational vector P[0..max_k] and fixed-point interval convolution for q_tilde[0..R_b-1]
    P = [P_map.get(k, Fraction(0, 1)) for k in range(max_k + 1)]
    P2_full = poly_mul_exact(P, P, 2 * max_k + 1)

    # Convert P and P2_full[:R_b] to tight fixed-point intervals
    P_lo = []
    P_hi = []
    for c in P:
        lo, hi = frac_to_fp_bounds(c)
        P_lo.append(lo)
        P_hi.append(hi)

    p2_len = min(len(P2_full), R_b)
    while p2_len > 0 and P2_full[p2_len - 1] == 0:
        p2_len -= 1
    P2_lo = []
    P2_hi = []
    for c in P2_full[:p2_len]:
        lo, hi = frac_to_fp_bounds(c)
        P2_lo.append(lo)
        P2_hi.append(hi)

    q_lo = [0] * R_b
    q_hi = [0] * R_b
    cur_lo = [0] * R_b
    cur_hi = [0] * R_b
    for k in range(min(len(P), R_b)):
        cur_lo[k] = P_lo[k]
        cur_hi[k] = P_hi[k]
        q_lo[k] = P_lo[k]
        q_hi[k] = P_hi[k]

    if p2_len > 0:
        for m in range(1, R_b):
            sub_lo = cur_lo[m - 1:R_b - 1]
            sub_hi = cur_hi[m - 1:R_b - 1]
            s_len = len(sub_lo)
            while s_len > 0 and sub_lo[s_len - 1] == 0 and sub_hi[s_len - 1] == 0:
                s_len -= 1
            if s_len == 0:
                break
            c_lo, c_hi = poly_mul_iv(sub_lo[:s_len], sub_hi[:s_len], P2_lo, P2_hi, R_b - m)
            cur_lo = [0] * R_b
            cur_hi = [0] * R_b
            am_lo, am_hi = frac_to_fp_bounds(alpha_tilde[m])
            max_abs = 0
            for idx in range(len(c_lo)):
                cl = c_lo[idx]
                ch = c_hi[idx]
                cur_lo[m + idx] = cl
                cur_hi[m + idx] = ch
                if cl != 0 or ch != 0:
                    t_lo, t_hi = iv_mul((am_lo, am_hi), (cl, ch))
                    q_lo[m + idx] += t_lo
                    q_hi[m + idx] += t_hi
                    a_m = max(-cl, ch)
                    if a_m > max_abs:
                        max_abs = a_m
            if max_abs == 0:
                break

    # Exact Cauchy circle cover on |s| = R_rad, theta in [0, pi_hi]
    # f(s) = s * P(s)^2 = sum_{j=0}^{2*max_k} d_j s^{j+1}
    # Precompute |d_j| * R_rad^{j+1} and Lipschitz L_f = sum (j+1) |d_j| R_rad^{j+1}
    M_P = Fraction(0, 1)
    r_pow = Fraction(1, 1)
    for k in range(max_k + 1):
        if P[k] != 0:
            M_P += abs(P[k]) * r_pow
        r_pow *= R_rad

    f_terms = []  # (deg, coeff_times_r_pow_fp_iv)
    L_f_frac = Fraction(0, 1)
    r_pow = R_rad
    for j, dj in enumerate(P2_full):
        deg = j + 1
        if dj != 0:
            val_r = dj * r_pow
            L_f_frac += abs(val_r) * deg
            f_terms.append((deg, frac_to_fp_bounds(val_r)))
        r_pow *= R_rad
    _, L_f_hi = frac_to_fp_bounds(L_f_frac)

    # Adaptive bisection on theta in [0, pi_hi] to maximize d_seg lower bound
    # First get a quick target from 64 uniform boxes, then bisect any box below 0.8 * min_mid
    def eval_f_mid(theta_fp):
        re_acc = (0, 0)
        im_acc = (0, 0)
        # Compute cos(deg * theta), sin(deg * theta) via Chebyshev / angle addition from (c1, s1)
        s1, c1 = sincos_bounds(theta_fp)
        max_deg = f_terms[-1][0] if f_terms else 0
        cos_k = [None] * (max_deg + 1)
        sin_k = [None] * (max_deg + 1)
        cos_k[0] = (SCALE, SCALE)
        sin_k[0] = (0, 0)
        if max_deg >= 1:
            cos_k[1] = c1
            sin_k[1] = s1
        for k in range(2, max_deg + 1):
            # cos(k*t) = cos((k-1)t)cos(t) - sin((k-1)t)sin(t)
            ck = iv_sub(iv_mul(cos_k[k - 1], c1), iv_mul(sin_k[k - 1], s1))
            sk = iv_add(iv_mul(sin_k[k - 1], c1), iv_mul(cos_k[k - 1], s1))
            cos_k[k] = (max(-SCALE, ck[0]), min(SCALE, ck[1]))
            sin_k[k] = (max(-SCALE, sk[0]), min(SCALE, sk[1]))
        for deg, c_iv in f_terms:
            re_acc = iv_add(re_acc, iv_mul(c_iv, cos_k[deg]))
            im_acc = iv_add(im_acc, iv_mul(c_iv, sin_k[deg]))
        return re_acc, im_acc

    # Build initial 64 boxes
    N_init = 64
    stack = []
    for i in range(N_init):
        th_l = (pi_hi * i) // N_init
        th_r = div_ceil(pi_hi * (i + 1), N_init)
        stack.append((th_l, th_r, 0))

    d_seg_lo = SCALE * 10
    boxes_checked = 0
    while stack:
        th_l, th_r, depth = stack.pop()
        th_m = (th_l + th_r) >> 1
        h = div_ceil(th_r - th_l, 2) + 1
        re_iv, im_iv = eval_f_mid(th_m)
        d_mid = dist_1_to_seg_0_u_lo(re_iv, im_iv)
        pad = div_ceil(L_f_hi * h, SCALE)
        d_box = d_mid - pad
        # Refine if d_box <= 0 or if pad is more than 20% of d_mid (keeps d_seg tight!)
        if (d_box <= 0 or (pad * 5 > d_mid and d_mid < d_seg_lo)) and depth < 16:
            stack.append((th_l, th_m, depth + 1))
            stack.append((th_m, th_r, depth + 1))
        else:
            check(d_box > 0, f"Cauchy circle cover failed for {br.get('name')}: d_box={d_box}")
            if d_box < d_seg_lo:
                d_seg_lo = d_box
            boxes_checked += 1

    # Tail upper bound: pi_hi * M_P / (4 * sqrt(d_seg_lo) * R_rad^{R_b - 1} * (R_rad - 1))
    sqrt_d_lo = fp_sqrt_lo(d_seg_lo)
    check(sqrt_d_lo > 0, f"sqrt(d_seg_lo) == 0 in {br.get('name')}")
    # Exact rational factor: M_P / (4 * R_rad^{R_b - 1} * (R_rad - 1))
    denom_rat = Fraction(4, 1) * (R_rad ** (R_b - 1)) * (R_rad - Fraction(1, 1))
    rat_factor = frac_div(M_P, denom_rat)
    # Upper bound on (pi_hi / SCALE) * rat_factor / (sqrt_d_lo / SCALE) = pi_hi * rat_factor / sqrt_d_lo
    # In fixed-point (scaled by SCALE): ceil(pi_hi * rat_factor.numerator * SCALE / (rat_factor.denominator * sqrt_d_lo))
    tail_hi = div_ceil(pi_hi * rat_factor.numerator * SCALE, rat_factor.denominator * sqrt_d_lo)
    return q_lo, q_hi, R_b, tail_hi, boxes_checked


# ---------------------------------------------------------------------------
# Family 2: DMono verification
# ---------------------------------------------------------------------------

def verify_dmono_branch(br, R_global, alpha_tilde, pi_hi):
    k = int(br["k"])
    sgn = int(br["sign"])
    check(k >= 1, f"DMono k must be >= 1: {k}")
    check(sgn in (-1, 1), f"DMono sign must be +-1: {sgn}")
    a = parse_exact_fraction(br["a"])
    check(Fraction(0, 1) < a < Fraction(1, 1), f"DMono a must be in (0, 1): {a}")

    q_tilde = [Fraction(0, 1)] * R_global
    m = 0
    a_pow = a
    a2 = a * a
    step = 2 * k + 1
    while True:
        idx = k + step * m
        if idx >= R_global:
            break
        q_tilde[idx] = alpha_tilde[m] * a_pow * sgn
        a_pow *= a2
        m += 1
    # Exact geometric tail: (pi_hi / 4) * alpha_tilde[m] * a^{2m+1} / (1 - a^2)
    tail_rat = frac_div(alpha_tilde[m] * a_pow, Fraction(4, 1) * (Fraction(1, 1) - a2))
    tail_hi = div_ceil(pi_hi * tail_rat.numerator, tail_rat.denominator)
    return q_tilde, tail_hi


# ---------------------------------------------------------------------------
# Family 3: SmoothZeroQuad (SZQ) verification
# ---------------------------------------------------------------------------

def psi_p_poly_exact(lam_fr, p):
    """Exact rational coefficients [c_0, ..., c_p] of P_{lam, p}(n) where psi_n = P(n) * r^n."""
    cur = [([Fraction(1, 1)], 2, 0)]
    for _ in range(p):
        nxt = {}
        for poly, dk, dj in cur:
            # Term 1: (n + dk) * poly -> (dk + 1, dj)
            p1 = [Fraction(0, 1)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                p1[i + 1] += c
                p1[i] += c * dk
            k1 = (dk + 1, dj)
            if k1 in nxt:
                ex = nxt[k1]
                L = max(len(ex), len(p1))
                merged = [Fraction(0, 1)] * L
                for i, c in enumerate(ex):
                    merged[i] += c
                for i, c in enumerate(p1):
                    merged[i] += c
                nxt[k1] = merged
            else:
                nxt[k1] = p1
            # Term 2: -(n + dj) * poly -> (dk, dj - 1)
            p2 = [Fraction(0, 1)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                p2[i + 1] -= c
                p2[i] -= c * dj
            k2 = (dk, dj - 1)
            if k2 in nxt:
                ex = nxt[k2]
                L = max(len(ex), len(p2))
                merged = [Fraction(0, 1)] * L
                for i, c in enumerate(ex):
                    merged[i] += c
                for i, c in enumerate(p2):
                    merged[i] += c
                nxt[k2] = merged
            else:
                nxt[k2] = p2
        cur = [(v, k[0], k[1]) for k, v in nxt.items()]
    tot = [Fraction(0, 1)] * (p + 1)
    one_plus = Fraction(1, 1) + lam_fr
    for poly, dk, dj in cur:
        factor = (one_plus ** (-dk)) * (lam_fr ** dj)
        for i, c in enumerate(poly):
            tot[i] += c * factor
    return tot


def binom_int(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    res = 1
    for i in range(1, k + 1):
        res = (res * (n - k + i)) // i
    return res


def eulerian_tail_exact(r_fr, d, R_start):
    """Exact Fraction for sum_{n=R_start}^{inf} n^d * r^n."""
    S = [Fraction(0, 1)] * (d + 1)
    rR = r_fr ** R_start
    inv = frac_div(Fraction(1, 1), Fraction(1, 1) - r_fr)
    S[0] = rR * inv
    for k in range(1, d + 1):
        acc = (R_start ** k) * rR
        for j in range(k):
            acc += r_fr * binom_int(k, j) * S[j]
        S[k] = acc * inv
    return S[d]


def verify_szq_disk(name, label, lams_fr, powers, c_re_fr, c_im_fr, t_cut_fr):
    """
    Unconditionally prove |H(u)| <= 1 for ALL u in [0, inf) where
      H(u) = c_0 + sum_{lam, p} c_{lam,p} * u^{2p+1} * exp(-lam * u^2).
    """
    min_lam = min(lams_fr)
    max_p = max(powers)
    # 1) Monotone tail condition: t_cut > (max_p + 1/2) / min_lam
    check(t_cut_fr * min_lam > Fraction(2 * max_p + 1, 2),
          f"SZQ {name} ({label}): t_cut={t_cut_fr} not in monotone tail")

    # Precompute |c_j| upper bounds in fixed-point
    K = len(c_re_fr)
    c_re_iv = [frac_to_fp_bounds(c) for c in c_re_fr]
    c_im_iv = [frac_to_fp_bounds(c) for c in c_im_fr]
    c_abs_hi = []
    for i in range(K):
        # |c_i| <= ceil(sqrt(c_re^2 + c_im^2))
        sq_fr = c_re_fr[i] * c_re_fr[i] + c_im_fr[i] * c_im_fr[i]
        _, sq_hi = frac_to_fp_bounds(sq_fr)
        c_abs_hi.append(fp_sqrt_hi(sq_hi))

    # 2) Tail proof for t = u^2 >= t_cut: |c_0| + sum |c_{lam,p}| t_cut^{p+1/2} exp(-lam * t_cut) <= 1
    _, sqrt_t_hi = frac_to_fp_bounds(t_cut_fr)
    sqrt_t_hi = fp_sqrt_hi(sqrt_t_hi)
    _, t_cut_hi = frac_to_fp_bounds(t_cut_fr)
    tail_disk_hi = c_abs_hi[0]
    idx = 1
    for lam_fr in lams_fr:
        lt = lam_fr * t_cut_fr
        _, e_hi = exp_neg_bounds(lt.numerator, lt.denominator)
        t_p_hi = sqrt_t_hi  # t^{0 + 1/2}
        for p in powers:
            if p > 0:
                t_p_hi = div_ceil(t_p_hi * t_cut_hi, SCALE)
            term_hi = div_ceil(c_abs_hi[idx] * t_p_hi, SCALE)
            term_hi = div_ceil(term_hi * e_hi, SCALE)
            tail_disk_hi += term_hi
            idx += 1
    check(tail_disk_hi <= SCALE,
          f"SZQ {name} ({label}): tail disk bound failed ({tail_disk_hi} > {SCALE})")

    # 3) Compact interval [0, U_cut] with U_cut = ceil(sqrt(t_cut))
    U_cut = isqrt_ceil(div_ceil(t_cut_fr.numerator, t_cut_fr.denominator))
    check(Fraction(U_cut * U_cut, 1) >= t_cut_fr, "U_cut^2 < t_cut")

    # Precompute integer lam_fp_iv for derivative arithmetic
    lam_iv = [frac_to_fp_bounds(lam_fr) for lam_fr in lams_fr]
    n_lam = len(lams_fr)
    n_pow = len(powers)
    max_k_deg = 2 * max_p + 3

    def eval_H_and_dH(u_num, u_den):
        """Evaluate H(u) and H'(u) at exact rational u = u_num / u_den."""
        u_fr = Fraction(u_num, u_den)
        u_iv = frac_to_fp_bounds(u_fr)
        # Powers of u: u^0 .. u^{2*max_p + 2}
        u_pows = [(SCALE, SCALE)]
        for _ in range(max_k_deg):
            u_pows.append(iv_mul(u_pows[-1], u_iv))

        u2_fr = u_fr * u_fr
        h_re, h_im = c_re_iv[0], c_im_iv[0]
        dh_re, dh_im = (0, 0), (0, 0)

        idx = 1
        for a, lam_fr in enumerate(lams_fr):
            lu2 = lam_fr * u2_fr
            e_iv = exp_neg_bounds(lu2.numerator, lu2.denominator)
            two_lam = (2 * lam_iv[a][0], 2 * lam_iv[a][1])
            for p in powers:
                k = 2 * p + 1
                # g(u) = u^k * e
                g_iv = iv_mul(u_pows[k], e_iv)
                # g'(u) = (k * u^{k-1} - 2*lam * u^{k+1}) * e
                t1 = (k * u_pows[k - 1][0], k * u_pows[k - 1][1])
                t2 = iv_mul(two_lam, u_pows[k + 1])
                dg_iv = iv_mul(iv_sub(t1, t2), e_iv)

                h_re = iv_add(h_re, iv_mul(c_re_iv[idx], g_iv))
                h_im = iv_add(h_im, iv_mul(c_im_iv[idx], g_iv))
                dh_re = iv_add(dh_re, iv_mul(c_re_iv[idx], dg_iv))
                dh_im = iv_add(dh_im, iv_mul(c_im_iv[idx], dg_iv))
                idx += 1
        return h_re, h_im, dh_re, dh_im

    def bound_M2(uL_num, uR_num, den):
        """Rigorous upper bound on sup_{v in [uL, uR]} |H''(v)| in fixed-point."""
        uL_fr = Fraction(uL_num, den)
        uR_fr = Fraction(uR_num, den)
        _, uR_hi = frac_to_fp_bounds(uR_fr)
        uR_pows = [SCALE]
        for _ in range(max_k_deg):
            uR_pows.append(div_ceil(uR_pows[-1] * uR_hi, SCALE))
        uL2_fr = uL_fr * uL_fr

        M2_hi = 0
        idx = 1
        for a, lam_fr in enumerate(lams_fr):
            luL2 = lam_fr * uL2_fr
            _, e_hi = exp_neg_bounds(luL2.numerator, luL2.denominator)
            l_hi = lam_iv[a][1]
            l2_hi = div_ceil(l_hi * l_hi, SCALE)
            for p in powers:
                k = 2 * p + 1
                # |g''(v)| <= (k(k-1) uR^{k-2} + 2*lam*(2k+1) uR^k + 4*lam^2 uR^{k+2}) * exp(-lam uL^2)
                s_hi = 0
                if k >= 2:
                    s_hi += k * (k - 1) * uR_pows[k - 2]
                s_hi += 2 * (2 * k + 1) * div_ceil(l_hi * uR_pows[k], SCALE)
                s_hi += 4 * div_ceil(l2_hi * uR_pows[k + 2], SCALE)
                g2_hi = div_ceil(s_hi * e_hi, SCALE)
                M2_hi += div_ceil(c_abs_hi[idx] * g2_hi, SCALE)
                idx += 1
        return M2_hi

    # Bisect [0, U_cut] using exact dyadic intervals (uL_num, uR_num, den)
    # Initial partition: 64 boxes on [0, U_cut]
    stack = []
    init_N = 64
    for i in range(init_N):
        stack.append((i * U_cut, (i + 1) * U_cut, init_N, 0))

    boxes = 0
    while stack:
        uL, uR, den, depth = stack.pop()
        # Midpoint u0 = (uL + uR) / (2 * den), half-width h = (uR - uL) / (2 * den)
        u0_num = uL + uR
        u0_den = den << 1
        h_fr = Fraction(uR - uL, u0_den)
        h_iv = frac_to_fp_bounds(h_fr)
        h2_half_fr = frac_div(h_fr * h_fr, Fraction(2, 1))
        _, h2_half_hi = frac_to_fp_bounds(h2_half_fr)

        h_re, h_im, dh_re, dh_im = eval_H_and_dH(u0_num, u0_den)
        # Endpoints: H(u0) +- h * H'(u0)
        step_re = iv_mul(h_iv, dh_re)
        step_im = iv_mul(h_iv, dh_im)

        p_re = iv_add(h_re, step_re)
        p_im = iv_add(h_im, step_im)
        m_re = iv_sub(h_re, step_re)
        m_im = iv_sub(h_im, step_im)

        # Upper bound on max(|H(u0)+h H'(u0)|, |H(u0)-h H'(u0)|)
        _, p_sq_hi = iv_add(iv_sqr(p_re), iv_sqr(p_im))
        _, m_sq_hi = iv_add(iv_sqr(m_re), iv_sqr(m_im))
        end_hi = fp_sqrt_hi(max(p_sq_hi, m_sq_hi))

        M2_hi = bound_M2(uL, uR, den)
        rem_hi = div_ceil(h2_half_hi * M2_hi, SCALE)
        tot_hi = end_hi + rem_hi

        if tot_hi <= SCALE:
            boxes += 1
        else:
            check(depth < 24, f"SZQ {name} ({label}) disk proof failed on [{uL}/{den}, {uR}/{den}]: tot_hi={tot_hi} > {SCALE}")
            stack.append((uL << 1, u0_num, u0_den, depth + 1))
            stack.append((u0_num, uR << 1, u0_den, depth + 1))

    return boxes


def verify_szq_branch(br, R_global, alpha_tilde, pi_lo, pi_hi):
    """Verify SmoothZeroQuad branch: orthogonality, disk bounds, exact psi_n, Eulerian tail."""
    name = br.get("name", "SZQ")
    lams_fr = [parse_exact_fraction(x) for x in br["lams"]]
    powers = [int(p) for p in br["powers"]]
    check(len(lams_fr) > 0 and all(x > 0 for x in lams_fr), f"Invalid lams in {name}")
    check(len(powers) > 0 and all(p >= 0 for p in powers), f"Invalid powers in {name}")
    K = 1 + len(lams_fr) * len(powers)

    cf_re = [parse_exact_fraction(x) for x in br["cf_re"]]
    cf_im = [parse_exact_fraction(x) for x in br["cf_im"]]
    cg_re = [parse_exact_fraction(x) for x in br["cg_re"]]
    cg_im = [parse_exact_fraction(x) for x in br["cg_im"]]
    check(len(cf_re) == K and len(cf_im) == K and len(cg_re) == K and len(cg_im) == K,
          f"SZQ {name} coefficient length mismatch (expected {K})")

    # Exact orthogonality at infinity: Re(c_F0 * conj(c_G0)) == 0
    check(cf_re[0] * cg_re[0] + cf_im[0] * cg_im[0] == Fraction(0, 1),
          f"SZQ {name} violates exact orthogonality Re(c_F0*conj(c_G0)) == 0")

    t_cut_fr = parse_exact_fraction(br["t_cut"])
    boxes_F = verify_szq_disk(name, "F", lams_fr, powers, cf_re, cf_im, t_cut_fr)
    boxes_G = verify_szq_disk(name, "G", lams_fr, powers, cg_re, cg_im, t_cut_fr)

    # Precompute exact rational polynomials P_{lam, p}(n)
    polys = []  # indexed by 1..K-1 -> (r_fr, poly_list)
    for lam_fr in lams_fr:
        r_fr = frac_div(lam_fr, Fraction(1, 1) + lam_fr)
        for p in powers:
            polys.append((r_fr, psi_p_poly_exact(lam_fr, p)))

    # Convert c_j to fixed-point intervals for fast exact accumulation of psi_n
    cf_re_iv = [frac_to_fp_bounds(c) for c in cf_re]
    cf_im_iv = [frac_to_fp_bounds(c) for c in cf_im]
    cg_re_iv = [frac_to_fp_bounds(c) for c in cg_re]
    cg_im_iv = [frac_to_fp_bounds(c) for c in cg_im]

    # Precompute r_fr powers iteratively in fixed-point intervals!
    r_ivs = []
    poly_ivs = []
    for lam_fr in lams_fr:
        r_fr = frac_div(lam_fr, Fraction(1, 1) + lam_fr)
        r_ivs.append(frac_to_fp_bounds(r_fr))
    for _, poly in polys:
        poly_ivs.append([frac_to_fp_bounds(c) for c in poly])

    # Compute q_iv[n] = (n+1) * (pFr[n]*pGr[n] + pFi[n]*pGi[n]) for 0 <= n < R_global
    q_iv = []
    rn_cur = [(SCALE, SCALE) for _ in lams_fr]
    n_pow = len(powers)
    for n in range(R_global):
        # psi_0(n) = sqrt( (pi/4) * alpha_tilde[n] / (n+1) )
        at = frac_div(alpha_tilde[n], Fraction(4 * (n + 1), 1))
        val_lo = (pi_lo * at.numerator) // at.denominator
        val_hi = div_ceil(pi_hi * at.numerator, at.denominator)
        psi0_iv = (fp_sqrt_lo(val_lo), fp_sqrt_hi(val_hi))

        pFr = iv_mul(cf_re_iv[0], psi0_iv)
        pFi = iv_mul(cf_im_iv[0], psi0_iv)
        pGr = iv_mul(cg_re_iv[0], psi0_iv)
        pGi = iv_mul(cg_im_iv[0], psi0_iv)

        idx = 1
        for a in range(len(lams_fr)):
            rn_a = rn_cur[a]
            for p_i in range(n_pow):
                piv = poly_ivs[idx - 1]
                # Horner evaluation of P(n) in fixed-point intervals
                acc = piv[-1]
                for d in range(len(piv) - 2, -1, -1):
                    acc = (acc[0] * n + piv[d][0], acc[1] * n + piv[d][1])
                psi_j = iv_mul(acc, rn_a)
                pFr = iv_add(pFr, iv_mul(cf_re_iv[idx], psi_j))
                pFi = iv_add(pFi, iv_mul(cf_im_iv[idx], psi_j))
                pGr = iv_add(pGr, iv_mul(cg_re_iv[idx], psi_j))
                pGi = iv_add(pGi, iv_mul(cg_im_iv[idx], psi_j))
                idx += 1
            # Advance r_a^{n+1}
            rn_cur[a] = iv_mul(rn_a, r_ivs[a])

        prod = iv_add(iv_mul(pFr, pGr), iv_mul(pFi, pGi))
        q_iv.append(((n + 1) * prod[0], (n + 1) * prod[1]))

    # Exact Eulerian infinite tail bound for n >= R_global
    # c1_bound >= sqrt((R+1) * alpha_R)
    at_R = alpha_tilde[R_global] * Fraction(R_global + 1, 4)
    c1_sq_hi = div_ceil(pi_hi * at_R.numerator, at_R.denominator)
    c1_hi_fr = Fraction(fp_sqrt_hi(c1_sq_hi), SCALE)

    # Upper bounds on |c_F|, |c_G| as exact Fractions (from fixed-point ceil)
    def abs_fr_hi(re_fr, im_fr):
        sq_fr = re_fr * re_fr + im_fr * im_fr
        _, sq_hi = frac_to_fp_bounds(sq_fr)
        return Fraction(fp_sqrt_hi(sq_hi), SCALE)

    aF0 = abs_fr_hi(cf_re[0], cf_im[0])
    aG0 = abs_fr_hi(cg_re[0], cg_im[0])
    n_lam = len(lams_fr)
    max_p = max(powers)
    AF = [[Fraction(0, 1)] * (max_p + 1) for _ in range(n_lam)]
    AG = [[Fraction(0, 1)] * (max_p + 1) for _ in range(n_lam)]
    rs = [frac_div(lam_fr, Fraction(1, 1) + lam_fr) for lam_fr in lams_fr]

    tail_hi = 0
    idx = 1
    for a, lam_fr in enumerate(lams_fr):
        r_fr = rs[a]
        for p in powers:
            _, poly = polys[idx - 1]
            poly_abs = [abs(c) for c in poly]
            aF = abs_fr_hi(cf_re[idx], cf_im[idx])
            aG = abs_fr_hi(cg_re[idx], cg_im[idx])
            w_cross = aF0 * aG + aG0 * aF
            if w_cross > 0:
                s_eul = Fraction(0, 1)
                for d, cd in enumerate(poly_abs):
                    if cd > 0:
                        s_eul += cd * eulerian_tail_exact(r_fr, d, R_global)
                tail_hi += frac_to_fp_bounds(w_cross * c1_hi_fr * s_eul)[1]
            for d, cd in enumerate(poly_abs):
                AF[a][d] += aF * cd
                AG[a][d] += aG * cd
            idx += 1

    for a in range(n_lam):
        if all(x == 0 for x in AF[a]):
            continue
        for b in range(n_lam):
            if all(x == 0 for x in AG[b]):
                continue
            rab = rs[a] * rs[b]
            prod_p = poly_mul_exact(AF[a], AG[b], 2 * max_p + 1)
            ab_sum = Fraction(0, 1)
            for d, cd in enumerate(prod_p):
                if cd > 0:
                    ab_sum += cd * (eulerian_tail_exact(rab, d + 1, R_global) + eulerian_tail_exact(rab, d, R_global))
            if ab_sum > 0:
                tail_hi += frac_to_fp_bounds(ab_sum)[1]

    return q_iv, tail_hi, boxes_F + boxes_G


# ---------------------------------------------------------------------------
# Top-level verification driver
# ---------------------------------------------------------------------------

def fp_to_dec_str(val_fp, digits=15):
    sign = "-" if val_fp < 0 else ""
    v = -val_fp if val_fp < 0 else val_fp
    ip = v >> BITS
    rem = v - (ip << BITS)
    scaled = (rem * (10 ** digits)) >> BITS
    return f"{sign}{ip}.{scaled:0{digits}d}"


def verify_certificate(cert_data, verbose=True):
    audit_self_zero_float()

    R_global = int(cert_data["R"])
    check(R_global >= 64, f"R too small: {R_global}")
    claimed_ub = parse_exact_fraction(cert_data["claimed_ub"])
    check(claimed_ub > Fraction(1, 1), f"Invalid claimed_ub: {claimed_ub}")
    w_den = int(cert_data["weight_den"])
    check(w_den > 0, f"weight_den must be positive: {w_den}")

    branches = cert_data["branches"]
    check(isinstance(branches, list) and len(branches) > 0, "No branches in certificate")

    # Exact weight sum check
    w_sum = 0
    for br in branches:
        wn = int(br["weight_num"])
        check(wn > 0, f"Non-positive weight_num {wn} in {br.get('name')}")
        w_sum += wn
    check(w_sum == w_den, f"Weight sum mismatch: {w_sum} != {w_den}")

    pi_lo, pi_hi = compute_pi_bounds()
    alpha_tilde = build_alpha_tilde(R_global + 4)

    # Accumulate fixed-point intervals for RealRho + DMono (before pi/4) and SZQ (already scaled)
    Q_tilde_iv = [(0, 0)] * R_global
    Q_szq_iv = [(0, 0)] * R_global
    tail_tot_hi = 0

    counts = {"RealRho": 0, "DMono": 0, "SmoothZeroQuad": 0}
    total_cauchy_boxes = 0
    total_szq_boxes = 0

    for br in branches:
        kind = br["kind"]
        w_num = int(br["weight_num"])
        w_fr = Fraction(w_num, w_den)
        w_iv = frac_to_fp_bounds(w_fr)

        if kind == "RealRho":
            counts["RealRho"] += 1
            q_lo, q_hi, R_b, t_hi, n_box = verify_realrho_branch(br, R_global, alpha_tilde, pi_lo, pi_hi)
            total_cauchy_boxes += n_box
            for n in range(R_b):
                if q_lo[n] != 0 or q_hi[n] != 0:
                    Q_tilde_iv[n] = iv_add(Q_tilde_iv[n], iv_mul(w_iv, (q_lo[n], q_hi[n])))
            tail_tot_hi += div_ceil(w_num * t_hi, w_den)
        elif kind == "DMono":
            counts["DMono"] += 1
            q_t, t_hi = verify_dmono_branch(br, R_global, alpha_tilde, pi_hi)
            for n in range(R_global):
                if q_t[n] != 0:
                    qt_iv = frac_to_fp_bounds(q_t[n])
                    Q_tilde_iv[n] = iv_add(Q_tilde_iv[n], iv_mul(w_iv, qt_iv))
            tail_tot_hi += div_ceil(w_num * t_hi, w_den)
        elif kind == "SmoothZeroQuad":
            counts["SmoothZeroQuad"] += 1
            q_iv, t_hi, n_box = verify_szq_branch(br, R_global, alpha_tilde, pi_lo, pi_hi)
            total_szq_boxes += n_box
            for n in range(R_global):
                Q_szq_iv[n] = iv_add(Q_szq_iv[n], iv_mul(w_iv, q_iv[n]))
            tail_tot_hi += div_ceil(w_num * t_hi, w_den)
        else:
            raise ValueError(f"Unsupported branch kind: {kind!r}")

    # Combine (pi/4) * Q_tilde_iv[n] + Q_szq_iv[n]
    pi4_iv = (pi_lo >> 2, div_ceil(pi_hi, 4))
    Q_lo = [0] * R_global
    Q_hi = [0] * R_global
    for n in range(R_global):
        term = iv_add(iv_mul(pi4_iv, Q_tilde_iv[n]), Q_szq_iv[n])
        Q_lo[n] = term[0]
        Q_hi[n] = term[1]

    Q0_lo = Q_lo[0]
    rem_hi = 0
    for n in range(1, R_global):
        rem_hi += max(-Q_lo[n], Q_hi[n])

    M_lo = Q0_lo - rem_hi - tail_tot_hi
    check(M_lo > 0, f"Certified M_lo <= 0: {M_lo}")

    # Certify K_G^C <= 1 / M_lo < claimed_ub  <=>  M_lo * claimed_ub.numerator > SCALE * claimed_ub.denominator
    lhs = M_lo * claimed_ub.numerator
    rhs = SCALE * claimed_ub.denominator
    check(lhs > rhs,
          f"Claimed upper bound {claimed_ub} NOT certified: M_lo*ub = {lhs} <= {rhs}")

    # Certified upper bound 1 / M_lo in fixed-point
    inv_M_hi = fp_div_hi(SCALE, M_lo)

    summary = {
        "status": "CERTIFIED",
        "R": R_global,
        "branches": counts,
        "cauchy_boxes": total_cauchy_boxes,
        "szq_boxes": total_szq_boxes,
        "Q0_lo": fp_to_dec_str(Q0_lo, 15),
        "rem_hi": fp_to_dec_str(rem_hi, 15),
        "tail_hi": fp_to_dec_str(tail_tot_hi, 15),
        "M_lo": fp_to_dec_str(M_lo, 15),
        "inv_M_hi": fp_to_dec_str(inv_M_hi, 15),
        "claimed_ub": f"{claimed_ub.numerator}/{claimed_ub.denominator}",
    }
    if verbose:
        print("AST zero-float self-audit: PASS (0 violations)")
        print(f"Branches: {counts} (Cauchy boxes={total_cauchy_boxes}, SZQ disk boxes={total_szq_boxes})")
        print(f"Q0_lo    = {summary['Q0_lo']}")
        print(f"rem_hi   = {summary['rem_hi']}")
        print(f"tail_hi  = {summary['tail_hi']}")
        print(f"M_lo     = {summary['M_lo']}")
        print(f"1/M_lo  <= {summary['inv_M_hi']}")
        print(f"CERTIFIED: K_G^C < {summary['claimed_ub']} (strict margin verified in exact integer arithmetic)")
    return summary


def main():
    if len(sys.argv) < 2:
        cert_path = pathlib.Path(__file__).resolve().parent.joinpath("certificates", "c10b_record.json")
    else:
        cert_path = pathlib.Path(sys.argv[1])
    cert_data = json.loads(cert_path.read_text(encoding="utf-8"))
    verify_certificate(cert_data, verbose=True)


if __name__ == "__main__":
    main()
