#!/usr/bin/env python3
"""
Standalone Pure-Python-3-Stdlib ZERO-FLOAT, ZERO-ASSERT Verifier V1 for Constant 70a
(Milman's Reverse Brunn-Minkowski Constant C_70 and Companion Symmetric Slicing L_sym).

Algorithmic stack (V1):
  - Exact `fractions.Fraction` + arbitrary-precision integers (0 floats, 0 `/`, 0 `assert`).
  - Symbolic 1D-collapse verification in symmetric variables (u, y) with r+s = u(2+y), rs = u^2:
      * lin1, lin2, quad2: all-nonnegative integer polynomial identity.
      * cub2 (r^{3k+2}/(r^3+d)^k): exact single-negative-monomial integer discriminant 4AC >= B^2.
  - Symbolic derivation of order-M atanh rational surrogates R_{L,M}, R_{R,M}, E_{L,M}, E_{R,M}
    with exact zero-remainder division by (1 - t)^2.
  - Exact integer Bernstein-basis adaptive dyadic bisection on [0, 1] for all 4 global
    operator and envelope inequalities (with reciprocal inversion v = 1/t, v = 1/r on [1, inf)).
  - Exact Fraction quadratic-envelope discriminant + Machin pi + Fraction Taylor exp.
"""
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys


LIVE_SOTA_C70 = Fraction(1735731, 1000000)


class CertError(Exception):
    pass


def must(cond, msg):
    if not cond:
        raise CertError(msg)


def _ban_float(s):
    raise CertError(f"Float literal rejected in JSON: {s}")


def _ban_const(s):
    raise CertError(f"Non-finite constant rejected in JSON: {s}")


def _ban_dups(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise CertError(f"Duplicate JSON key: {k}")
        d[k] = v
    return d


def parse_strict_json(path):
    raw = Path(path).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(
        raw.decode("utf-8"),
        parse_float=_ban_float,
        parse_constant=_ban_const,
        object_pairs_hook=_ban_dups,
    )
    return obj, sha


def parse_frac(pair, name):
    must(isinstance(pair, list) and len(pair) == 2, f"{name}: expected [num, den]")
    n, d = pair
    must(isinstance(n, int) and not isinstance(n, bool), f"{name}: num not int")
    must(isinstance(d, int) and not isinstance(d, bool) and d > 0, f"{name}: den not pos int")
    return Fraction(n, d)


def gcd_int(a, b):
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a


def lcm_int(a, b):
    if a == 0 or b == 0:
        return 0
    return abs(a) // gcd_int(a, b) * abs(b)


def comb_exact(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


# --- Bivariate integer polynomial arithmetic in (u, y) ---

def biv_mul(A, B):
    C = defaultdict(int)
    for (i1, j1), v1 in A.items():
        if v1 == 0:
            continue
        for (i2, j2), v2 in B.items():
            if v2 != 0:
                C[(i1 + i2, j1 + j2)] += v1 * v2
    return {k: v for k, v in C.items() if v != 0}


def biv_add(A, B, sign=1):
    C = defaultdict(int, A)
    for k, v in B.items():
        C[k] += sign * v
    return {k: v for k, v in C.items() if v != 0}


def biv_pow(A, n):
    res = {(0, 0): 1}
    base = dict(A)
    while n > 0:
        if n & 1:
            res = biv_mul(res, base)
        n >>= 1
        if n > 0:
            base = biv_mul(base, base)
    return res


def sym_S(n):
    """(r^n - s^n)/(r - s) in (u, y) with r+s = u(2+y), rs = u^2."""
    if n == 0:
        return {}
    if n == 1:
        return {(0, 0): 1}
    e1 = {(1, 0): 2, (1, 1): 1}
    e2 = {(2, 0): 1}
    s0, s1 = {}, {(0, 0): 1}
    for _ in range(2, n + 1):
        s2 = biv_add(biv_mul(e1, s1), biv_mul(e2, s0), -1)
        s0, s1 = s1, s2
    return s1


def sym_P(n):
    """r^n + s^n in (u, y) with r+s = u(2+y), rs = u^2."""
    if n == 0:
        return {(0, 0): 2}
    e1 = {(1, 0): 2, (1, 1): 1}
    if n == 1:
        return dict(e1)
    e2 = {(2, 0): 1}
    p0, p1 = {(0, 0): 2}, dict(e1)
    for _ in range(2, n + 1):
        p2 = biv_add(biv_mul(e1, p1), biv_mul(e2, p0), -1)
        p0, p1 = p1, p2
    return p1


def verify_basis_1d_collapsible(kind, k):
    """Symbolically prove Cond (1) f[r,s] >= f'(sqrt(rs)) and Cond (2) (a^2 f'(a))' >= 0."""
    if kind == "const":
        must(k == 0, "const requires k=0")
        return
    must(isinstance(k, int) and not isinstance(k, bool) and 1 <= k <= 8, f"invalid k={k}")
    if kind == "lin1":
        m, q = k + 1, 1
    elif kind == "lin2":
        m, q = k + 2, 1
    elif kind == "quad2":
        m, q = 2 * k + 2, 2
    elif kind == "cub2":
        m, q = 3 * k + 2, 3
    else:
        raise CertError(f"Unsupported basis kind: {kind}")

    # Cond (2): a^2 f'(a) = a^{m+1} ((m - k*q) a^q + m) / (a^q + 1)^{k+1}
    # Since m >= k*q + 1, write e = m - k*q >= 1:
    # a^2 f'(a) = e * a^{e+1} * (a^q/(a^q+1))^{k+1} + m * a^{e-q+1} ... wait: check derivative directly!
    # d/da [a^{m+1} ((m-kq) a^q + m) / (a^q+1)^{k+1}] has numerator:
    #   a^m * [ (m+1+q)(m-kq) a^{2q} + ((m+1)m + (m+1+q)(m-kq) - (k+1)q(m-kq) ... ) ]
    # Compute exact univariate polynomial in z = a^q:
    # N(z) = (m+1)(m-kq) z^2 + [(m+1)m + (m+1)(m-kq) + q(m-kq) - (k+1)q(m-kq)] z + (m+1)m ...
    # Even cleaner: exact product rule on P(a) = a^{m+1}((m-kq)a^q + m), Q(a) = (a^q + 1)^{k+1}:
    # P'(a)*Q(a) - P(a)*Q'(a) = a^m (a^q+1)^k * [ ((m+1+q)(m-kq) a^q + (m+1)m)(a^q+1) - (k+1)q a^q ((m-kq) a^q + m) ]
    e = m - k * q
    c2 = (m + 1 + q) * e - (k + 1) * q * e
    c1 = (m + 1 + q) * e + (m + 1) * m - (k + 1) * q * m
    c0 = (m + 1) * m
    must(c2 >= 0 and c1 >= 0 and c0 > 0, f"Cond (2) failed for {kind}(k={k}): ({c2}, {c1}, {c0})")

    # Cond (1): exact numerator of f[r,s] - f'(u) in (u, y)
    f_dd_num = {}
    for j in range(k + 1):
        c = comb_exact(k, j)
        a, b = m, q * j
        if a > b:
            f_dd_num = biv_add(f_dd_num, biv_mul({(2 * b, 0): c}, sym_S(a - b)), +1)
        elif a < b:
            f_dd_num = biv_add(f_dd_num, biv_mul({(2 * a, 0): c}, sym_S(b - a)), -1)
    prod_D = biv_add(biv_add({(2 * q, 0): 1}, sym_P(q)), {(0, 0): 1})
    prod_Dk = biv_pow(prod_D, k)
    Du = {(q, 0): 1, (0, 0): 1}
    Duk1 = biv_pow(Du, k + 1)
    fpu_num = {(m - 1 + q, 0): e, (m - 1, 0): m}
    diff = biv_add(biv_mul(f_dd_num, Duk1), biv_mul(fpu_num, prod_Dk), -1)

    negs = [(mon, v) for mon, v in diff.items() if v < 0]
    if len(negs) == 0:
        return
    # Allow exact single-negative-monomial quadratic discriminant 4AC >= B^2 (used by cub2 k=1..7)
    must(len(negs) == 1, f"Cond (1) for {kind}(k={k}) has {len(negs)} negative terms")
    (i0, j0), v0 = negs[0]
    A = diff.get((i0 - q, j0), 0)
    B = -v0
    C = diff.get((i0 + q, j0), 0)
    must(A > 0 and C > 0 and 4 * A * C >= B * B, f"Cond (1) AM-GM failed for {kind}(k={k})")


# --- Univariate exact Fraction polynomial arithmetic (list of coeffs low->high) ---

def up_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def up_add(a, b, sign=1):
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i in range(len(a)):
        out[i] += a[i]
    for i in range(len(b)):
        out[i] += sign * b[i]
    return up_trim(out)


def up_mul(a, b):
    if not a or not b:
        return [Fraction(0)]
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            if vb != 0:
                out[i + j] += va * vb
    return up_trim(out)


def up_pow(a, n):
    res = [Fraction(1)]
    base = list(a)
    while n > 0:
        if n & 1:
            res = up_mul(res, base)
        n >>= 1
        if n > 0:
            base = up_mul(base, base)
    return res


def up_scale(a, s):
    return up_trim([v * s for v in a])


def up_div_exact(a, b):
    """Exact polynomial division a / b, raising CertError if remainder != 0."""
    a = list(up_trim(a))
    b = up_trim(b)
    db = len(b) - 1
    lb = b[-1]
    must(lb != 0, "Zero divisor polynomial")
    if len(a) < len(b):
        must(all(v == 0 for v in a), "Nonzero remainder in exact division")
        return [Fraction(0)]
    q = [Fraction(0)] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        coef = a[i] * Fraction(lb.denominator, lb.numerator)
        q[i - db] = coef
        if coef != 0:
            for j in range(db + 1):
                a[i - db + j] -= coef * b[j]
    must(all(v == 0 for v in a), "Nonzero remainder in exact polynomial division")
    return up_trim(q)


def up_subst_sq(p):
    """Return p(t^2) from p(r)."""
    out = [Fraction(0)] * (2 * (len(p) - 1) + 1)
    for i, v in enumerate(p):
        out[2 * i] = v
    return up_trim(out)


def up_recip(p, deg):
    """Return v^deg * p(1/v)."""
    must(deg >= len(p) - 1, "up_recip degree too small")
    out = [Fraction(0)] * (deg + 1)
    for i, v in enumerate(p):
        out[deg - i] = v
    return up_trim(out)


def derive_atanh_surrogates(M):
    """Symbolically derive exact rational surrogates (num, den) for order M:
      R_LM(t) >= t^2 h*'(t^2) on t in (0, 1]
      R_RM(t) >= t^2 h*'(t^2) on t in [1, inf)
      E_LM(r) <= r - 1 - log r on r in (0, 1]
      E_RM(r) <= r - 1 - log r on r in [1, inf)
    """
    must(isinstance(M, int) and not isinstance(M, bool) and 1 <= M <= 8, f"Invalid surrogate M={M}")
    one_m_t = [Fraction(1), Fraction(-1)]
    one_p_t = [Fraction(1), Fraction(1)]
    t_m_1 = [Fraction(-1), Fraction(1)]

    # 1) Left: -log(t) >= 2 sum_{m=0}^M ((1-t)/(1+t))^{2m+1} / (2m+1)
    # Put over common denominator (1+t)^{2M+1}:
    nl_num = [Fraction(0)]
    for m in range(M + 1):
        term = up_mul(up_pow(one_m_t, 2 * m + 1), up_pow(one_p_t, 2 * (M - m)))
        nl_num = up_add(nl_num, up_scale(term, Fraction(2, 2 * m + 1)))
    # E_LM(r) = (r - 1) + nl_num(r) / (1+r)^{2M+1}
    e_l_den = up_pow(one_p_t, 2 * M + 1)
    e_l_num = up_add(up_mul(t_m_1, e_l_den), nl_num)

    # R_LM(t) = (1 - t^2 - 2 t^2 * nl_num(t) / (1+t)^{2M+1}) / (1 - t^2)^2
    # Multiply num and den by (1+t)^{2M+1}:
    # Num_raw = (1 - t^2)(1+t)^{2M+1} - 2 t^2 nl_num(t), must be divisible by (1-t)^2!
    one_m_t2 = [Fraction(1), Fraction(0), Fraction(-1)]
    r_l_raw = up_add(up_mul(one_m_t2, e_l_den), up_mul([Fraction(0), Fraction(0), Fraction(2)], nl_num), -1)
    r_l_num = up_div_exact(r_l_raw, up_pow(one_m_t, 2))
    r_l_den = up_pow(one_p_t, 2 * M + 3)

    # 2) Right: log(t) <= 2 (sum_{m=0}^{M-1} y^{2m+1}/(2m+1) + y^{2M+1}/((2M+1)(1-y^2))), y=(t-1)/(t+1)
    # Note 1 - y^2 = 4t / (t+1)^2, so y^{2M+1}/(1-y^2) = (t-1)^{2M+1} / (4 t (t+1)^{2M-1})!
    # Common denominator for log_ub(t): 4 t (t+1)^{2M-1}
    lu_num = [Fraction(0)]
    for m in range(M):
        term = up_mul(
            up_mul([Fraction(0), Fraction(4)], up_pow(t_m_1, 2 * m + 1)),
            up_pow(one_p_t, 2 * (M - 1 - m)),
        )
        lu_num = up_add(lu_num, up_scale(term, Fraction(2, 2 * m + 1)))
    tail_term = up_scale(up_pow(t_m_1, 2 * M + 1), Fraction(2, 2 * M + 1))
    lu_num = up_add(lu_num, tail_term)
    lu_den = up_mul([Fraction(0), Fraction(4)], up_pow(one_p_t, 2 * M - 1))

    # E_RM(r) = (r - 1) - lu_num(r) / lu_den(r)
    e_r_num = up_add(up_mul(t_m_1, lu_den), lu_num, -1)
    e_r_den = lu_den

    # R_RM(t) = (1 - t^2 + 2 t^2 * lu_num(t) / lu_den(t)) / (t^2 - 1)^2
    # Multiply by lu_den = 4 t (t+1)^{2M-1}; note 2 t^2 / (4 t) = t / 2, so factor out 2t!
    # Num_raw = 2 (1 - t^2) (t+1)^{2M-1} + t * lu_num(t) ... wait: keep exact lu_den directly!
    r_r_raw = up_add(up_mul(one_m_t2, lu_den), up_mul([Fraction(0), Fraction(0), Fraction(2)], lu_num))
    # Divisible by 4*t*(t-1)^2! Wait: let's divide by t*(t-1)^2 and scale den by 1/t!
    r_r_num = up_div_exact(r_r_raw, up_mul([Fraction(0), Fraction(4)], up_pow(t_m_1, 2)))
    r_r_den = up_pow(one_p_t, 2 * M + 1)

    return (r_l_num, r_l_den), (r_r_num, r_r_den), (e_l_num, e_l_den), (e_r_num, e_r_den)


# --- Exact integer Bernstein positivity on [0, 1] ---

def frac_poly_to_int(p):
    """Scale rational polynomial to primitive-ish positive integer denominator."""
    L = 1
    for v in p:
        L = lcm_int(L, v.denominator)
    return [v.numerator * (L // v.denominator) for v in p]


def eval_int_poly(p, num, den):
    """Evaluate sum p[i] * (num/den)^i * den^d as exact integer."""
    d = len(p) - 1
    acc = 0
    den_pow = 1
    num_pows = [1] * (d + 1)
    for i in range(1, d + 1):
        num_pows[i] = num_pows[i - 1] * num
    for i in range(d, -1, -1):
        acc += p[i] * num_pows[i] * den_pow
        den_pow *= den
    return acc


def poly_shift_scale_bernstein(p, lo_num, hi_num, den):
    """Compute exact integer scaled Bernstein coefficients of p(x) on x in [lo_num/den, hi_num/den].
    For x = (lo + w*t)/den with t in [0, 1], w = hi - lo:
      den^d * p((lo + w*t)/den) = sum_{k=0}^d c_k t^k
    Then Bernstein coeff b_j * C(d, j) = sum_{k=0}^j C(j, k) ... wait:
    Standard conversion: c_k = sum_{j=0}^d ... easier:
      b_j = sum_{k=0}^j [C(j, k) / C(d, k)] c_k
    Multiply by C(d, j) * ... even simpler: multiply by d! or use exact identity:
      C(d, j) * b_j = sum_{k=0}^j C(d - k, j - k) * c_k!
    CHECK: sum_{j=k}^d C(d-k, j-k) t^j (1-t)^{d-j} = t^k (t + 1 - t)^{d-k} = t^k!
    YES!! B_j := C(d, j) * b_j = sum_{k=0}^j C(d - k, j - k) * c_k is an EXACT INTEGER
    with the EXACT SAME SIGN as b_j (since C(d, j) > 0)!!
    """
    d = len(p) - 1
    w = hi_num - lo_num
    # First compute q[i] = p[i] * den^{d - i}
    q = [0] * (d + 1)
    dp = 1
    for i in range(d, -1, -1):
        q[i] = p[i] * dp
        dp *= den
    # Shift by lo_num using synthetic shift: q[k] becomes coeff of (w*t)^k
    for j in range(d):
        for i in range(d - 1, j - 1, -1):
            q[i] += q[i + 1] * lo_num
    # Scale by w^k: c[k] = q[k] * w^k
    c = [0] * (d + 1)
    wp = 1
    for k in range(d + 1):
        c[k] = q[k] * wp
        wp *= w
    # Exact scaled Bernstein coefficients B[j] = sum_{k=0}^j C(d-k, j-k) * c[k]
    # Precompute Pascal triangle rows needed or compute via recurrence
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


def certify_poly_nonneg_01(p_frac, label, max_leaves=2048):
    """Certify p(x) >= 0 for all x in [0, 1] by exact integer Bernstein dyadic subdivision."""
    p = frac_poly_to_int(up_trim(p_frac))
    # Strip exact zero roots at x = 0 (p[0] == 0)
    z0 = 0
    while len(p) > 1 and p[0] == 0:
        p.pop(0)
        z0 += 1
    must(p[0] >= 0, f"{label}: negative value at x=0 (after stripping x^{z0})")
    # Strip exact zero roots at x = 1
    z1 = 0
    while len(p) > 1 and sum(p) == 0:
        # Synthetic division by (1 - x) or (x - 1): p(x) = (1 - x) q(x) => q[0] = p[0], q[i] = p[i] + q[i-1]
        q = [0] * (len(p) - 1)
        q[0] = p[0]
        for i in range(1, len(q)):
            q[i] = p[i] + q[i - 1]
        p = q
        z1 += 1
    must(sum(p) >= 0, f"{label}: negative value at x=1 (after stripping (1-x)^{z1})")

    stack = [(0, 1, 1)]  # (lo_num, hi_num, den)
    leaves = 0
    while stack:
        lo, hi, den = stack.pop()
        B = poly_shift_scale_bernstein(p, lo, hi, den)
        if min(B) >= 0:
            leaves += 1
            continue
        # Fail fast if endpoints or midpoint negative
        mid = lo + hi
        den2 = den * 2
        val_mid = eval_int_poly(p, mid, den2)
        must(val_mid >= 0, f"{label}: polynomial negative at x={mid}/{den2}")
        must(leaves + len(stack) < max_leaves, f"{label}: exceeded {max_leaves} Bernstein leaves")
        stack.append((mid, hi * 2, den2))
        stack.append((lo * 2, mid, den2))
    return leaves, len(p) - 1, z0, z1


# --- Exact Fraction Machin pi and Taylor exp ---

def atan_inv_bounds(k, n_terms):
    """Exact (lo, hi) Fraction bounds for arctan(1/k) via alternating series."""
    s = Fraction(0)
    k2 = k * k
    num = 1
    den = k
    for j in range(n_terms):
        term = Fraction(1, (2 * j + 1) * den)
        if j & 1:
            s -= term
        else:
            s += term
        den *= k2
    next_term = Fraction(1, (2 * n_terms + 1) * den)
    if n_terms & 1:
        return s - next_term, s
    return s, s + next_term


def pi_bounds():
    a_lo, a_hi = atan_inv_bounds(5, 36)
    b_lo, b_hi = atan_inv_bounds(239, 14)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def exp_bounds(x_fr, n_terms=45):
    """Exact (lo, hi) Fraction bounds for exp(x_fr) for |x_fr| <= 1."""
    must(Fraction(-1) <= x_fr <= Fraction(1), "exp_bounds domain |x| <= 1")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(n_terms):
        s += term
        term = term * x_fr * Fraction(1, k + 1)
    # Remainder bound <= 3 * |term| for |x| <= 1, n_terms >= 20
    rem = abs(term) * Fraction(3, 1)
    return s - rem, s + rem


def verify_certificate(cert_path, quiet=False):
    cert, sha = parse_strict_json(cert_path)
    must(cert.get("schema") == "c70a_cub2_v1", "Unexpected schema")
    M_surr = cert["surrogate_order_M"]
    c_fr = parse_frac(cert["h_param_c"], "h_param_c")
    must(c_fr > 0, "h_param_c must be positive")

    tb = cert["target_bounds"]
    c70_ub = parse_frac(tb["C_70_upper"], "C_70_upper")
    lsym_ub = parse_frac(tb["L_sym_upper"], "L_sym_upper")
    must(c70_ub < LIVE_SOTA_C70, f"C_70_upper {c70_ub} does not strictly beat SOTA {LIVE_SOTA_C70}")

    # 1. Verify all basis terms and prove 1D-collapsibility symbolically
    basis = cert["basis_terms"]
    must(isinstance(basis, list) and len(basis) >= 1, "Empty basis_terms")
    checked_fams = set()
    terms = []
    for idx, item in enumerate(basis):
        kind = item["kind"]
        k = item["k"]
        pole = parse_frac(item["pole"], f"basis[{idx}].pole")
        weight = parse_frac(item["weight"], f"basis[{idx}].weight")
        must(weight > 0, f"basis[{idx}]: nonpositive weight")
        if kind != "const":
            must(pole > 0, f"basis[{idx}]: nonpositive pole")
        if (kind, k) not in checked_fams:
            verify_basis_1d_collapsible(kind, k)
            checked_fams.add((kind, k))
        terms.append((kind, k, pole, weight))

    # 2. Build exact rational f0(r) = P_f(r)/Q_f(r) and r^2 g(r) = r^2 (r f0(r))'/r^2 = P_g(r)/Q_g(r)
    # Using exact rational function addition over distinct denominator factors!
    def poly_gcd_clear(terms_list):
        # Collect distinct base factors (r^q + d) with max multiplicity
        factors_f = {}
        factors_g = {}
        for kind, k, d, w in terms_list:
            if kind == "const":
                continue
            q = 1 if kind in ("lin1", "lin2") else (2 if kind == "quad2" else 3)
            key = (q, d)
            factors_f[key] = max(factors_f.get(key, 0), k)
            factors_g[key] = max(factors_g.get(key, 0), k + 1)

        def build_prod(fmap, skip_key=None, sub_mult=0):
            p = [Fraction(1)]
            for (q, d), mult in sorted(fmap.items()):
                m_eff = mult - sub_mult if (q, d) == skip_key else mult
                if m_eff > 0:
                    base = [d] + [Fraction(0)] * (q - 1) + [Fraction(1)]
                    p = up_mul(p, up_pow(base, m_eff))
            return p

        Q_f = build_prod(factors_f)
        Q_g = build_prod(factors_g)
        P_f = [Fraction(0)]
        P_g = [Fraction(0)]  # represents r^2 * g(r) * Q_g(r)
        for kind, k, d, w in terms_list:
            if kind == "const":
                P_f = up_add(P_f, up_scale(Q_f, w))
                P_g = up_add(P_g, up_scale(Q_g, w))
            else:
                q = 1 if kind in ("lin1", "lin2") else (2 if kind == "quad2" else 3)
                m = (k + 1) if kind == "lin1" else ((k + 2) if kind == "lin2" else ((2 * k + 2) if kind == "quad2" else (3 * k + 2)))
                cof_f = build_prod(factors_f, (q, d), k)
                rm = [Fraction(0)] * m + [w]
                P_f = up_add(P_f, up_mul(rm, cof_f))
                # r^2 g(r) = r^m * ((m + 1 - k*q) r^q + (m + 1) d) / (r^q + d)^{k+1}
                cof_g = build_prod(factors_g, (q, d), k + 1)
                lin_g = [(m + 1) * d] + [Fraction(0)] * (q - 1) + [Fraction(m + 1 - k * q)]
                P_g = up_add(P_g, up_mul(up_mul(rm, lin_g), cof_g))
        return P_f, Q_f, P_g, Q_g

    P_f, Q_f, P_g, Q_g = poly_gcd_clear(terms)

    # 3. Symbolically derive exact order-M atanh surrogates
    (r_l_num, r_l_den), (r_r_num, r_r_den), (e_l_num, e_l_den), (e_r_num, e_r_den) = derive_atanh_surrogates(M_surr)

    # 4. Certify Operator Inequality: r^2 g(r) >= (R(sqrt(r)) + c r)^2 on (0, 1] and [1, inf)
    # Substitute r = t^2: P_g(t^2)/Q_g(t^2) - (R_num(t)/R_den(t) + c t^2)^2 >= 0
    Pg_t = up_subst_sq(P_g)
    Qg_t = up_subst_sq(Q_g)
    ct2 = [Fraction(0), Fraction(0), c_fr]

    # Left: t in [0, 1]
    rhs_l_num = up_add(r_l_num, up_mul(ct2, r_l_den))
    op_l_poly = up_add(up_mul(Pg_t, up_pow(r_l_den, 2)), up_mul(Qg_t, up_pow(rhs_l_num, 2)), -1)
    op_l_info = certify_poly_nonneg_01(op_l_poly, "op_left_[0,1]")

    # Right: t in [1, inf) -> v = 1/t in [0, 1]
    rhs_r_num = up_add(r_r_num, up_mul(ct2, r_r_den))
    op_r_raw = up_add(up_mul(Pg_t, up_pow(r_r_den, 2)), up_mul(Qg_t, up_pow(rhs_r_num, 2)), -1)
    deg_op_r = max(len(Pg_t) - 1 + 2 * (len(r_r_den) - 1), len(Qg_t) - 1 + 2 * (len(rhs_r_num) - 1))
    op_r_poly = up_recip(op_r_raw, deg_op_r)
    op_r_info = certify_poly_nonneg_01(op_r_poly, "op_right_[1,inf)")

    # 5. Certify Upper Envelope: C0 + C1(r-1) + C2(r-1)^2 + C3*E(r) - f0(r) >= 0 on (0, 1] and [1, inf)
    ue = cert["upper_envelope"]
    C0 = parse_frac(ue["C0"], "C0")
    C1 = parse_frac(ue["C1"], "C1")
    C2 = parse_frac(ue["C2"], "C2")
    C3 = parse_frac(ue["C3"], "C3")
    must(C0 > 0 and C2 > 0 and C3 >= 0, "Invalid envelope constants")
    # Base quadratic Q_base(r) = (C0 - C1 + C2) + (C1 - 2*C2) r + C2 r^2
    q_base = [C0 - C1 + C2, C1 - 2 * C2, C2]

    # Envelope Left: r in [0, 1]
    env_l_num = up_add(up_mul(q_base, e_l_den), up_scale(e_l_num, C3))
    env_l_poly = up_add(up_mul(env_l_num, Q_f), up_mul(P_f, e_l_den), -1)
    env_l_info = certify_poly_nonneg_01(env_l_poly, "env_left_[0,1]")

    # Envelope Right: r in [1, inf) -> v = 1/r in [0, 1]
    env_r_num = up_add(up_mul(q_base, e_r_den), up_scale(e_r_num, C3))
    env_r_raw = up_add(up_mul(env_r_num, Q_f), up_mul(P_f, e_r_den), -1)
    deg_env_r = max(len(env_r_num) - 1 + len(Q_f) - 1, len(P_f) - 1 + len(e_r_den) - 1)
    env_r_poly = up_recip(env_r_raw, deg_env_r)
    env_r_info = certify_poly_nonneg_01(env_r_poly, "env_right_[1,inf)")

    # 6. Certify Self-Referential Entropy-Feedback Quadratic Envelope
    eqe = cert["entropy_quadratic_envelope"]
    v0 = parse_frac(eqe["v0"], "v0")
    j0 = parse_frac(eqe["j0"], "j0")
    must(v0 > 0 and j0 > 0, "v0 and j0 must be positive")
    B = 2 * c_fr - C3 * Fraction(1, 2)
    Q2 = 2 * C2 - 2 * c_fr * C3 + C3 * C3 * Fraction(1, 4)
    D = B - Fraction(1, 1) * Fraction(v0.denominator, 3 * v0.denominator + v0.numerator)
    disc_j = 4 * Q2 * j0 * j0 - 4 * D * C0 * j0 + C0 * C0
    must(B > 0 and Q2 > 0 and D > 0, "Quadratic envelope positivity failed")
    must(D * D > Q2, "D^2 <= Q2 in quadratic envelope")
    must(disc_j < 0, f"Quadratic envelope discriminant >= 0: {disc_j}")

    # 7. Final Transcendental Bounds:
    # C_70 <= sqrt(2 * (1 + v0/3)) * exp(j0 - v0 / (2*(3 + v0)))
    # L_sym <= C_70 / sqrt(4 * pi * e)
    pref_sq = 2 * (Fraction(1) + v0 * Fraction(1, 3))
    shift = v0 * Fraction(1, 2) * Fraction(v0.denominator, 3 * v0.denominator + v0.numerator)
    exp_arg = j0 - shift
    _, exp_hi = exp_bounds(exp_arg, 45)
    c70_sq_hi = pref_sq * exp_hi * exp_hi
    must(c70_sq_hi < c70_ub * c70_ub, "Certified C_70 bound exceeds target C_70_upper")

    pi_lo, _ = pi_bounds()
    e_lo, _ = exp_bounds(Fraction(1, 1), 45)
    lsym_sq_hi = c70_sq_hi * Fraction(1, 4) * Fraction(pi_lo.denominator, pi_lo.numerator) * Fraction(e_lo.denominator, e_lo.numerator)
    must(lsym_sq_hi < lsym_ub * lsym_ub, "Certified L_sym bound exceeds target L_sym_upper")

    if not quiet:
        print("=== C_70a ZERO-FLOAT VERIFICATION V1 PASSED ===")
        print(f"  Certificate SHA-256: {sha}")
        print(f"  Basis terms:         {len(terms)} ({len(checked_fams)} families symbolically proven 1D-collapsible)")
        print(f"  Surrogate order M:   {M_surr}")
        print(f"  Bernstein leaves:    op_L={op_l_info[0]} (deg {op_l_info[1]}), op_R={op_r_info[0]} (deg {op_r_info[1]}), env_L={env_l_info[0]} (deg {env_l_info[1]}), env_R={env_r_info[0]} (deg {env_r_info[1]})")
        print(f"  Target C_70 upper:   {c70_ub} < SOTA {LIVE_SOTA_C70}")
        print(f"  Target L_sym upper:  {lsym_ub}")
    return {
        "sha256": sha,
        "leaves": (op_l_info[0], op_r_info[0], env_l_info[0], env_r_info[0]),
        "c70_ub": c70_ub,
        "lsym_ub": lsym_ub,
    }


def main():
    cert_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("certificates", "c70a_record.json")
    verify_certificate(cert_path, quiet=False)


if __name__ == "__main__":
    main()
