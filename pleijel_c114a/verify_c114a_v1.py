"""
Independent zero-float verifier V1 for C_{114} = Pl(Q) (Pleijel constant of the square).

Method: Exact rational arithmetic (fractions.Fraction) + exact integer 1D/2D Bernstein
basis transformation with division-free integer de Casteljau dyadic subdivision.
Zero float literals, zero float() calls, zero ast.Div (/), zero assert statements.
"""

import json
import sys
import time
from fractions import Fraction


def v1_fail(msg):
    sys.stderr.write("VERIFY_V1_FAIL: " + msg + "\n")
    sys.exit(1)


def v1_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def v1_lcm(a, b):
    if a == 0 or b == 0:
        return 0
    return (a // v1_gcd(a, b)) * b


def v1_frac(pair, label):
    if not isinstance(pair, list) or len(pair) != 2:
        v1_fail("invalid rational pair for " + label)
    n, d = pair[0], pair[1]
    if not isinstance(n, int) or isinstance(n, bool) or not isinstance(d, int) or isinstance(d, bool):
        v1_fail("non-integer rational entry for " + label)
    if d <= 0:
        v1_fail("non-positive denominator for " + label)
    return Fraction(n, d)


def v1_inv(f):
    if f == 0:
        v1_fail("division by zero in exact rational inverse")
    if f.numerator < 0:
        return Fraction(-f.denominator, -f.numerator)
    return Fraction(f.denominator, f.numerator)


def v1_qdiv(a, b):
    return a * v1_inv(b)


def v1_parse_p1(lst, label):
    if not isinstance(lst, list) or len(lst) == 0:
        v1_fail("empty 1D polynomial for " + label)
    res = [v1_frac(pair, label) for pair in lst]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def v1_parse_p2(lst, label):
    if not isinstance(lst, list):
        v1_fail("invalid 2D polynomial for " + label)
    res = {}
    for row in lst:
        if not isinstance(row, list) or len(row) != 4:
            v1_fail("invalid 2D term for " + label)
        i, j, n, d = row[0], row[1], row[2], row[3]
        if (
            not isinstance(i, int) or isinstance(i, bool) or i < 0
            or not isinstance(j, int) or isinstance(j, bool) or j < 0
            or not isinstance(n, int) or isinstance(n, bool)
            or not isinstance(d, int) or isinstance(d, bool) or d <= 0
        ):
            v1_fail("bad 2D term types for " + label)
        v = Fraction(n, d)
        if v != 0:
            res[(i, j)] = res.get((i, j), Fraction(0)) + v
            if res[(i, j)] == 0:
                del res[(i, j)]
    return res


# ============================================================
# 1D & 2D exact rational polynomial operations
# ============================================================
def v1_p1_trim(a):
    r = list(a)
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def v1_p1_add(a, b):
    n = len(a) if len(a) >= len(b) else len(b)
    r = [Fraction(0)] * n
    for i, v in enumerate(a):
        r[i] += v
    for i, v in enumerate(b):
        r[i] += v
    return v1_p1_trim(r)


def v1_p1_sub(a, b):
    return v1_p1_add(a, [-v for v in b])


def v1_p1_mul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            if vb == 0:
                continue
            r[i + j] += va * vb
    return v1_p1_trim(r)


def v1_p1_scale(a, c):
    if c == 0:
        return [Fraction(0)]
    return v1_p1_trim([v * c for v in a])


def v1_p1_eval(a, x):
    s = Fraction(0)
    for v in reversed(a):
        s = s * x + v
    return s


def v1_p1_div_r_pow(a, k, label):
    for idx in range(k):
        if idx < len(a) and a[idx] != 0:
            v1_fail(label + " not divisible by r^" + str(k))
    return v1_p1_trim(a[k:]) if len(a) > k else [Fraction(0)]


def v1_p1_div_1mr(a, label):
    if v1_p1_eval(a, Fraction(1)) != 0:
        v1_fail(label + " does not vanish at r=1")
    q = []
    s = Fraction(0)
    for v in a[:-1]:
        s += v
        q.append(s)
    if s + a[-1] != 0:
        v1_fail(label + " exact (1-r) quotient check failed")
    return v1_p1_trim(q if q else [Fraction(0)])


def v1_p2_add(A, B):
    r = dict(A)
    for k, v in B.items():
        nv = r.get(k, Fraction(0)) + v
        if nv == 0:
            r.pop(k, None)
        else:
            r[k] = nv
    return r


def v1_p2_sub(A, B):
    return v1_p2_add(A, {k: -v for k, v in B.items()})


def v1_p2_mul(A, B):
    r = {}
    for (i1, j1), v1 in A.items():
        for (i2, j2), v2 in B.items():
            k = (i1 + i2, j1 + j2)
            r[k] = r.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def v1_p2_scale(A, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in A.items()}


def v1_p2_from_1d_r(p):
    return {(i, 0): v for i, v in enumerate(p) if v != 0}


def v1_p2_div_monom(A, pr, py, label):
    r = {}
    for (i, j), v in A.items():
        if i < pr or j < py:
            v1_fail(label + " not divisible by r^" + str(pr) + " y^" + str(py))
        r[(i - pr, j - py)] = v
    return r


def v1_p2_int_y_0_1(A):
    max_i = 0
    for (i, j) in A:
        if i > max_i:
            max_i = i
    r = [Fraction(0)] * (max_i + 1)
    for (i, j), v in A.items():
        r[i] += v * Fraction(1, j + 1)
    return v1_p1_trim(r)


def v1_p2_int_y_to_1(A):
    r = {}
    for (i, j), v in A.items():
        c = v * Fraction(1, j + 1)
        r[(i, 0)] = r.get((i, 0), Fraction(0)) + c
        r[(i, j + 1)] = r.get((i, j + 1), Fraction(0)) - c
    return {k: v for k, v in r.items() if v != 0}


def v1_p2_diff_y(A):
    r = {}
    for (i, j), v in A.items():
        if j >= 1:
            r[(i, j - 1)] = r.get((i, j - 1), Fraction(0)) + v * j
    return {k: v for k, v in r.items() if v != 0}


def v1_p2_eval_y1(A):
    max_i = 0
    for (i, j) in A:
        if i > max_i:
            max_i = i
    r = [Fraction(0)] * (max_i + 1)
    for (i, j), v in A.items():
        r[i] += v
    return v1_p1_trim(r)


# ============================================================
# Exact integer Bernstein basis & de Casteljau subdivision
# ============================================================
_V1_COMB_CACHE = {}


def v1_comb(n, k):
    if k < 0 or k > n:
        return 0
    if k == 0 or k == n:
        return 1
    if k > n - k:
        k = n - k
    key = (n, k)
    val = _V1_COMB_CACHE.get(key)
    if val is not None:
        return val
    res = 1
    for t in range(1, k + 1):
        res = (res * (n - k + t)) // t
    _V1_COMB_CACHE[key] = res
    return res


def v1_to_bern1_int(poly):
    # Convert 1D Fraction polynomial sum_{j=0}^n a_j x^j to scaled integer Bernstein coefficients
    # B_k = S * sum_{j=0}^k a_j * C(k, j) / C(n, j)  for k=0..n, where S > 0 is a common integer scale!
    n = len(poly) - 1
    # Rational Bernstein coeffs b_k = sum_{j=0}^k a_j * C(k, j) / C(n, j)
    den_lcm = 1
    for v in poly:
        den_lcm = v1_lcm(den_lcm, v.denominator)
    cn_lcm = 1
    for j in range(n + 1):
        cn_lcm = v1_lcm(cn_lcm, v1_comb(n, j))
    scaled_a = [v.numerator * (den_lcm // v.denominator) for v in poly]
    mult_j = [cn_lcm // v1_comb(n, j) for j in range(n + 1)]
    B = []
    for k in range(n + 1):
        s = 0
        for j in range(k + 1):
            s += scaled_a[j] * v1_comb(k, j) * mult_j[j]
        B.append(s)
    # Reduce by overall gcd to keep integers compact
    g = 0
    for v in B:
        if v != 0:
            g = v1_gcd(g, v)
    if g > 1:
        B = [v // g for v in B]
    return B


def v1_de_casteljau_split_1d(B):
    # Exact division-free bisection of degree-n Bernstein vector B on [0,1] into left & right halves
    # Multiplies both halves by 2^n (positive constant, preserves sign identically!)
    n = len(B) - 1
    work = list(B)
    left = [work[0] << n]
    right_rev = [work[n] << n]
    for step in range(1, n + 1):
        nxt = [work[i] + work[i + 1] for i in range(n - step + 1)]
        shift = n - step
        left.append(nxt[0] << shift)
        right_rev.append(nxt[-1] << shift)
        work = nxt
    right_rev.reverse()
    # Reduce power-of-2 common trailing zeros if huge
    return left, right_rev


def v1_cert_1d_nonneg(poly, label, max_depth=14, strict=False):
    B0 = v1_to_bern1_int(poly)
    stack = [(B0, 0)]
    leaves = 0
    while stack:
        B, depth = stack.pop()
        mn = min(B)
        if (strict and mn > 0) or (not strict and mn >= 0):
            leaves += 1
            continue
        # Early endpoint rejection check
        if (strict and (B[0] <= 0 or B[-1] <= 0)) or (not strict and (B[0] < 0 or B[-1] < 0)):
            v1_fail(label + " failed endpoint sign check at depth " + str(depth))
        if depth >= max_depth:
            v1_fail(label + " exceeded max_depth=" + str(max_depth))
        L, R = v1_de_casteljau_split_1d(B)
        stack.append((R, depth + 1))
        stack.append((L, depth + 1))
    return leaves


def v1_cert_1d_either_nonneg(poly_a, poly_b, label, max_depth=16):
    # Certify that at every r in [0, 1], either poly_a(r) >= 0 or poly_b(r) >= 0!
    Ba0 = v1_to_bern1_int(poly_a)
    Bb0 = v1_to_bern1_int(poly_b)
    stack = [(Ba0, Bb0, 0)]
    leaves = 0
    while stack:
        Ba, Bb, depth = stack.pop()
        if min(Ba) >= 0 or min(Bb) >= 0:
            leaves += 1
            continue
        if (Ba[0] < 0 and Bb[0] < 0) or (Ba[-1] < 0 and Bb[-1] < 0):
            v1_fail(label + " both clauses negative at endpoint")
        if depth >= max_depth:
            v1_fail(label + " exceeded max_depth=" + str(max_depth))
        La, Ra = v1_de_casteljau_split_1d(Ba)
        Lb, Rb = v1_de_casteljau_split_1d(Bb)
        stack.append((Ra, Rb, depth + 1))
        stack.append((La, Lb, depth + 1))
    return leaves


def v1_to_bern2_int(poly2):
    # Convert 2D Fraction polynomial dict {(i,j): Fraction} to integer 2D Bernstein matrix B[k][l]
    if not poly2:
        return [[0]]
    nx = 0
    ny = 0
    den_lcm = 1
    for (i, j), v in poly2.items():
        if i > nx:
            nx = i
        if j > ny:
            ny = j
        den_lcm = v1_lcm(den_lcm, v.denominator)
    cx_lcm = 1
    for i in range(nx + 1):
        cx_lcm = v1_lcm(cx_lcm, v1_comb(nx, i))
    cy_lcm = 1
    for j in range(ny + 1):
        cy_lcm = v1_lcm(cy_lcm, v1_comb(ny, j))
    mx = [cx_lcm // v1_comb(nx, i) for i in range(nx + 1)]
    my = [cy_lcm // v1_comb(ny, j) for j in range(ny + 1)]
    # Dense monomial integer array A[i][j] = scaled * mx[i] * my[j]
    A = [[0] * (ny + 1) for _ in range(nx + 1)]
    for (i, j), v in poly2.items():
        A[i][j] = (v.numerator * (den_lcm // v.denominator)) * mx[i] * my[j]
    # Transform along x: T[k][j] = sum_{i=0}^k A[i][j] * C(k, i)
    T = [[0] * (ny + 1) for _ in range(nx + 1)]
    for k in range(nx + 1):
        row = T[k]
        for i in range(k + 1):
            c_ki = v1_comb(k, i)
            ai = A[i]
            for j in range(ny + 1):
                if ai[j] != 0:
                    row[j] += ai[j] * c_ki
    # Transform along y: B[k][l] = sum_{j=0}^l T[k][j] * C(l, j)
    B = [[0] * (ny + 1) for _ in range(nx + 1)]
    for k in range(nx + 1):
        tk = T[k]
        bk = B[k]
        for l in range(ny + 1):
            s = 0
            for j in range(l + 1):
                if tk[j] != 0:
                    s += tk[j] * v1_comb(l, j)
            bk[l] = s
    # Reduce by overall gcd
    g = 0
    for row in B:
        for v in row:
            if v != 0:
                g = v1_gcd(g, v)
    if g > 1:
        B = [[v // g for v in row] for row in B]
    return B


def v1_bern2_min(B):
    mn = B[0][0]
    for row in B:
        rm = min(row)
        if rm < mn:
            mn = rm
    return mn


def v1_bern2_split_x(B):
    nx = len(B) - 1
    ny = len(B[0]) - 1
    L = [[0] * (ny + 1) for _ in range(nx + 1)]
    R = [[0] * (ny + 1) for _ in range(nx + 1)]
    for j in range(ny + 1):
        col = [B[i][j] for i in range(nx + 1)]
        cl, cr = v1_de_casteljau_split_1d(col)
        for i in range(nx + 1):
            L[i][j] = cl[i]
            R[i][j] = cr[i]
    return L, R


def v1_bern2_split_y(B):
    L = []
    R = []
    for row in B:
        rl, rr = v1_de_casteljau_split_1d(row)
        L.append(rl)
        R.append(rr)
    return L, R


def v1_cert_2d_nonneg(poly2, label, max_depth=16, strict=False):
    B0 = v1_to_bern2_int(poly2)
    stack = [(B0, 0)]
    leaves = 0
    while stack:
        B, depth = stack.pop()
        mn = v1_bern2_min(B)
        if (strict and mn > 0) or (not strict and mn >= 0):
            leaves += 1
            continue
        # Check 4 corners
        corners = (B[0][0], B[0][-1], B[-1][0], B[-1][-1])
        for c in corners:
            if (strict and c <= 0) or (not strict and c < 0):
                v1_fail(label + " failed corner check at depth " + str(depth))
        if depth >= max_depth:
            v1_fail(label + " exceeded max_depth=" + str(max_depth))
        if (depth & 1) == 0:
            c1, c2 = v1_bern2_split_x(B)
        else:
            c1, c2 = v1_bern2_split_y(B)
        stack.append((c2, depth + 1))
        stack.append((c1, depth + 1))
    return leaves


def v1_cert_2d_r2_regime(A_m_pX, Q_end_div, Q_int, label, max_depth=20):
    # Certify on [0,1]^2: either (A - p*X_bar >= 0 AND Q_end_div >= 0) OR (Q_int = 4*p*A - R2_lo >= 0)!
    Ba0 = v1_to_bern2_int(A_m_pX)
    Be0 = v1_to_bern2_int(Q_end_div)
    Bi0 = v1_to_bern2_int(Q_int)
    stack = [(Ba0, Be0, Bi0, 0)]
    leaves = 0
    while stack:
        Ba, Be, Bi, depth = stack.pop()
        if (v1_bern2_min(Ba) >= 0 and v1_bern2_min(Be) >= 0) or v1_bern2_min(Bi) >= 0:
            leaves += 1
            continue
        # Corner feasibility check
        for ix in (0, -1):
            for iy in (0, -1):
                ok_c1 = Ba[ix][iy] >= 0 and Be[ix][iy] >= 0
                ok_c2 = Bi[ix][iy] >= 0
                if not (ok_c1 or ok_c2):
                    v1_fail(label + " failed both R^2 clauses at corner")
        if depth >= max_depth:
            v1_fail(label + " exceeded max_depth=" + str(max_depth))
        if (depth & 1) == 0:
            Ba1, Ba2 = v1_bern2_split_x(Ba)
            Be1, Be2 = v1_bern2_split_x(Be)
            Bi1, Bi2 = v1_bern2_split_x(Bi)
        else:
            Ba1, Ba2 = v1_bern2_split_y(Ba)
            Be1, Be2 = v1_bern2_split_y(Be)
            Bi1, Bi2 = v1_bern2_split_y(Bi)
        stack.append((Ba2, Be2, Bi2, depth + 1))
        stack.append((Ba1, Be1, Bi1, depth + 1))
    return leaves


# ============================================================
# Exact Bessel J_0 alternating series check
# ============================================================
def v1_j0_partial_sum(x, N):
    # sum_{n=0}^N (-1)^n * (x/2)^(2n) / (n!)^2
    x2_4 = x * x * Fraction(1, 4)
    total = Fraction(1)
    term = Fraction(1)
    for n in range(1, N + 1):
        term = -term * x2_4 * Fraction(1, n * n)
        total += term
    return total


def v1_reject_float(tok):
    v1_fail("float token in JSON: " + str(tok))


def main():
    t0_ns = time.monotonic_ns()
    if len(sys.argv) < 2:
        v1_fail("usage: verify_c114a_v1.py <certificate.json>")
    cert_path = sys.argv[1]
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh, parse_float=v1_reject_float)

    if cert.get("schema_version") != "c114a-pleijel-v1":
        v1_fail("unexpected schema_version")

    th = cert["theorem"]
    par = cert["parameters"]
    polys = cert["level_set_polynomials"]
    caps = cert["rational_caps"]
    scales = cert["amgm_scales"]

    e_def = v1_frac(th["e_deficit"], "e_deficit")
    nodal_fac = v1_frac(th["nodal_count_factor"], "nodal_count_factor")
    pl_cert = v1_frac(th["pl_upper_certified"], "pl_upper_certified")
    j_lo = v1_frac(th["j_lo"], "j_lo")
    j_hi = v1_frac(th["j_hi"], "j_hi")
    n_lo = th["j0_series_terms_lo"]
    n_hi = th["j0_series_terms_hi"]

    if not isinstance(n_lo, int) or isinstance(n_lo, bool) or (n_lo & 1) != 1 or n_lo < 1:
        v1_fail("j0_series_terms_lo must be positive odd int")
    if not isinstance(n_hi, int) or isinstance(n_hi, bool) or (n_hi & 1) != 0 or n_hi < 2:
        v1_fail("j0_series_terms_hi must be positive even int")
    if e_def <= 0 or e_def >= 1:
        v1_fail("e_deficit out of (0,1)")
    if nodal_fac != Fraction(1) - e_def:
        v1_fail("nodal_count_factor != 1 - e_deficit")

    # 1. Certify Bessel zero bracket j_lo < j < j_hi
    if not (Fraction(0) < j_lo < j_hi and j_hi * j_hi < Fraction(8)):
        v1_fail("j bracket must satisfy 0 < j_lo < j_hi < sqrt(8)")
    if v1_j0_partial_sum(j_lo, n_lo) <= 0:
        v1_fail("J_0 lower partial sum at j_lo is not positive")
    if v1_j0_partial_sum(j_hi, n_hi) >= 0:
        v1_fail("J_0 upper partial sum at j_hi is not negative")
    c_lo = j_lo * j_lo * Fraction(1, 4)
    c_hi = j_hi * j_hi * Fraction(1, 4)

    # Check final certified constant: (1 - e) * 4 / j_lo^2 < pl_cert
    if nodal_fac * Fraction(4) >= pl_cert * j_lo * j_lo:
        v1_fail("certified Pl(Q) upper bound does not exceed (1-e)*4/j_lo^2")

    # 2. Parameters & weight polynomials f(r), h(r)
    delta = v1_frac(par["delta"], "delta")
    theta = v1_frac(par["theta"], "theta")
    mu_star = v1_frac(par["mu_star"], "mu_star")
    M_star = v1_frac(par["M_star_hausdorff"], "M_star_hausdorff")
    if delta <= 0 or theta <= 0 or theta >= 1:
        v1_fail("delta or theta out of range")
    gamma = Fraction(1) - theta * theta
    beta = v1_inv(Fraction(1) + theta)

    f_poly = v1_parse_p1(par["f_poly_r"], "f_poly_r")
    h_poly = v1_parse_p1(par["h_poly_r"], "h_poly_r")
    if v1_p1_eval(f_poly, Fraction(1)) != 1 or v1_p1_eval(h_poly, Fraction(1)) != 1:
        v1_fail("f(1) and h(1) must equal 1")

    # Require h(r) = r^2 * h_red(r) with h_red(r) > 0 on [0,1], and f(r) divisible by r^5
    h_over_r = v1_p1_div_r_pow(h_poly, 1, "h(r)")
    h_over_r2 = v1_p1_div_r_pow(h_poly, 2, "h(r)")
    f_over_r = v1_p1_div_r_pow(f_poly, 1, "f(r)")
    f_over_r2 = v1_p1_div_r_pow(f_poly, 2, "f(r)")
    f_over_r3 = v1_p1_div_r_pow(f_poly, 3, "f(r)")
    f_over_r5 = v1_p1_div_r_pow(f_poly, 5, "f(r)")

    lv = {}
    lv["h_red_pos"] = v1_cert_1d_nonneg(h_over_r2, "h(r)/r^2 > 0", strict=True)
    lv["h_le_1"] = v1_cert_1d_nonneg(v1_p1_div_1mr(v1_p1_sub([Fraction(1)], h_poly), "1-h"), "(1-h)/(1-r) >= 0")
    lv["f_pos"] = v1_cert_1d_nonneg(f_over_r5, "f(r)/r^5 >= 0")
    h_m_f_div = v1_p1_div_1mr(v1_p1_div_r_pow(v1_p1_sub(h_poly, f_poly), 2, "h-f"), "(h-f)/r^2")
    lv["f_le_h"] = v1_cert_1d_nonneg(h_m_f_div, "(h-f)/(r^2(1-r)) >= 0")

    # 3. Cutoff validity T_i < max v (non-circular via elementary exp(-b) <= 1 - b + b^2/2)
    k_lo = v1_qdiv(Fraction(2) * delta, j_hi)
    z_lo = j_lo * delta * Fraction(1, 2)
    z_hi = j_hi * delta * Fraction(1, 2)

    b_y1 = v1_p1_scale(h_poly, k_lo)
    p_hi_y1 = v1_p1_scale(h_over_r, z_hi)
    phi_exp_y1 = v1_p1_add(v1_p1_sub([Fraction(1)], v1_p1_scale(b_y1, Fraction(1, 2))), v1_p1_scale(v1_p1_mul(b_y1, b_y1), Fraction(1, 6)))
    cutoff_margin = v1_p1_sub([Fraction(1)], v1_p1_mul(p_hi_y1, phi_exp_y1))
    lv["cutoff_valid"] = v1_cert_1d_nonneg(cutoff_margin, "cutoff T_i < max v", strict=True)

    # 4. Level-set polynomials X_bar, X_lo, L, R2_lo, F
    X_bar = v1_parse_p2(polys["X_bar_ry"], "X_bar_ry")
    X_lo = v1_parse_p2(polys["X_lo_ry"], "X_lo_ry")
    L_p = v1_parse_p2(polys["L_ry"], "L_ry")
    R2_lo = v1_parse_p2(polys["R2_lo_ry"], "R2_lo_ry")
    F_p = v1_parse_p2(polys["F_ry"], "F_ry")

    y_p = {(0, 1): Fraction(1)}
    B_lo = v1_p2_mul(v1_p2_from_1d_r(v1_p1_scale(h_poly, k_lo)), y_p)
    P_lo = v1_p2_mul(v1_p2_from_1d_r(v1_p1_scale(h_over_r, z_lo)), y_p)
    P_hi = v1_p2_mul(v1_p2_from_1d_r(v1_p1_scale(h_over_r, z_hi)), y_p)

    # 0 < X_lo <= X_bar <= 1
    lv["X_lo_pos"] = v1_cert_2d_nonneg(X_lo, "X_lo > 0", strict=True)
    lv["X_bar_ge_X_lo"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub(X_bar, X_lo), 4, 2, "X_bar - X_lo"), "(X_bar-X_lo)/(r^4 y^2) >= 0")
    lv["X_bar_le_1"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub({(0, 0): Fraction(1)}, X_bar), 2, 1, "1 - X_bar"), "(1-X_bar)/(r^2 y) >= 0")

    # 0 <= L <= 1 (ensures 1 - L/2 + L^2/12 > 0) and L <= B_lo * S_3(B_lo * P_lo * X_lo)
    lv["L_nonneg"] = v1_cert_2d_nonneg(v1_p2_div_monom(L_p, 2, 1, "L"), "L/(r^2 y) >= 0")
    lv["L_le_1"] = v1_cert_2d_nonneg(v1_p2_sub({(0, 0): Fraction(1)}, L_p), "1 - L > 0", strict=True)

    lam_lo = v1_p2_mul(v1_p2_mul(B_lo, P_lo), X_lo)
    lam2 = v1_p2_mul(lam_lo, lam_lo)
    lam3 = v1_p2_mul(lam2, lam_lo)
    S3_lam = v1_p2_add(
        {(0, 0): Fraction(1)},
        v1_p2_add(
            v1_p2_scale(lam_lo, Fraction(1, 6)),
            v1_p2_add(v1_p2_scale(lam2, Fraction(3, 40)), v1_p2_scale(lam3, Fraction(5, 112))),
        ),
    )
    W_rhs = v1_p2_mul(B_lo, S3_lam)
    lv["L_le_BS3"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub(W_rhs, L_p), 5, 3, "B*S3 - L"), "(B*S3 - L)/(r^5 y^3) >= 0")

    # Pade R_{2,2}(L) certificate: X_bar*(1 + L/2 + L^2/12) - (1 - L/2 + L^2/12) >= 0
    L_sq = v1_p2_mul(L_p, L_p)
    pade_num = v1_p2_add({(0, 0): Fraction(1)}, v1_p2_add(v1_p2_scale(L_p, Fraction(1, 2)), v1_p2_scale(L_sq, Fraction(1, 12))))
    pade_den = v1_p2_add({(0, 0): Fraction(1)}, v1_p2_add(v1_p2_scale(L_p, Fraction(-1, 2)), v1_p2_scale(L_sq, Fraction(1, 12))))
    Q_pade = v1_p2_sub(v1_p2_mul(X_bar, pade_num), pade_den)
    lv["pade_cert"] = v1_cert_2d_nonneg(v1_p2_div_monom(Q_pade, 4, 2, "Q_pade"), "Q_pade/(r^4 y^2) >= 0")

    # 5. R^2/(r C^2) >= R2_lo >= 1 and F * R2_lo >= 1, 0 < F <= 1, F >= gamma*r/c_hi
    phi_bar = {(i, j): v * Fraction(1, j + 1) for (i, j), v in X_bar.items()}
    A_bar = v1_p2_sub({(0, 0): Fraction(1)}, v1_p2_mul(P_hi, phi_bar))
    lv["A_bar_pos"] = v1_cert_2d_nonneg(A_bar, "A_bar > 0", strict=True)
    lv["R2_ge_1"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub(R2_lo, {(0, 0): Fraction(1)}), 2, 1, "R2_lo - 1"), "(R2_lo-1)/(r^2 y) >= 0")

    pX_hi = v1_p2_mul(P_hi, X_bar)
    A_m_pX = v1_p2_sub(A_bar, pX_hi)
    A_p_pX = v1_p2_add(A_bar, pX_hi)
    Q_end = v1_p2_sub(v1_p2_mul(A_p_pX, A_p_pX), v1_p2_mul(X_bar, R2_lo))
    Q_end_div = v1_p2_div_monom(Q_end, 2, 1, "Q_end")
    Q_int = v1_p2_sub(v1_p2_scale(v1_p2_mul(P_hi, A_bar), Fraction(4)), R2_lo)
    lv["R2_regime"] = v1_cert_2d_r2_regime(A_m_pX, Q_end_div, Q_int, "R^2/(r C^2) >= R2_lo")

    lv["F_pos"] = v1_cert_2d_nonneg(F_p, "F > 0", strict=True)
    lv["F_le_1"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub({(0, 0): Fraction(1)}, F_p), 2, 1, "1 - F"), "(1-F)/(r^2 y) >= 0")
    lv["FR2_ge_1"] = v1_cert_2d_nonneg(v1_p2_div_monom(v1_p2_sub(v1_p2_mul(F_p, R2_lo), {(0, 0): Fraction(1)}), 2, 1, "F*R2-1"), "(F*R2-1)/(r^2 y) >= 0")
    lv["F_ge_grc"] = v1_cert_2d_nonneg(v1_p2_sub(F_p, {(1, 0): v1_qdiv(gamma, c_hi)}), "F - gamma*r/c_hi >= 0")

    # 6. Exact closed-form integrals & 1D/2D caps
    W_p = {(0, 0): Fraction(1), (0, 1): Fraction(-1)}
    int_R2 = v1_p2_int_y_0_1(R2_lo)
    two_WF = v1_p2_scale(v1_p2_mul(W_p, F_p), Fraction(2))
    two_yWF = v1_p2_mul(y_p, two_WF)
    pr_poly = v1_p2_int_y_0_1(two_WF)
    br_poly = v1_p2_int_y_0_1(two_yWF)
    Dr_p = v1_p2_int_y_to_1(two_yWF)
    Pr_p = v1_p2_int_y_to_1(two_WF)
    xi_tilde = v1_p2_sub(Dr_p, v1_p2_mul(y_p, Pr_p))

    e1_integrand = v1_p2_mul(v1_p2_mul({(0, 2): Fraction(1)}, W_p), v1_p2_sub(F_p, {(1, 0): v1_qdiv(gamma, c_hi)}))
    e1_int_poly = v1_p2_int_y_0_1(e1_integrand)

    phi_y1 = v1_p2_eval_y1(phi_bar)
    one_m_zphi = v1_p1_sub([Fraction(1)], v1_p1_mul(v1_p1_scale(h_over_r, z_hi), phi_y1))
    lv["one_m_zphi"] = v1_cert_1d_nonneg(one_m_zphi, "1 - z_hi*(h/r)*phi(r,1) >= 0")

    off_rel = v1_p1_scale(
        v1_p1_mul(v1_p1_mul([Fraction(0), Fraction(1)], int_R2), v1_p1_mul(h_poly, one_m_zphi)),
        v1_qdiv(Fraction(4) * k_lo, j_hi * j_hi),
    )
    half_m_off = v1_p1_sub([Fraction(1, 2)], off_rel)
    lv["half_m_off"] = v1_cert_1d_nonneg(half_m_off, "1/2 - off_rel(r) >= 0")

    m_poly = v1_p1_scale(v1_p1_mul([Fraction(0), Fraction(1)], v1_p1_mul(f_poly, int_R2)), v1_qdiv(Fraction(2), j_hi * j_hi))
    m1 = v1_p1_eval(m_poly, Fraction(1))

    fh_over_r = v1_p1_mul(f_over_r, h_poly)
    fh2_over_r = v1_p1_mul(fh_over_r, h_poly)
    b1 = v1_p1_eval(br_poly, Fraction(1))
    p1 = v1_p1_eval(pr_poly, Fraction(1))
    one_mr = [Fraction(1), Fraction(-1)]

    # Check H_r^* <= H_1^* everywhere: b1 - (f h^2 / r) * b_r >= 0
    b_drop = v1_p1_sub([b1], v1_p1_mul(fh2_over_r, br_poly))
    lv["H_star_mono"] = v1_cert_1d_nonneg(v1_p1_div_1mr(b_drop, "b1 - fh2/r * br"), "(b1 - fh2/r*br)/(1-r) >= 0")

    # Parse rational caps
    P1_cap = v1_frac(caps["P1_cap"], "P1_cap")
    P2_cap = v1_frac(caps["P2_cap"], "P2_cap")
    q1_cap = v1_frac(caps["q1_cap"], "q1_cap")
    L1_cap = v1_frac(caps["L1_cap"], "L1_cap")
    L2v_cap = v1_frac(caps["L2v_cap"], "L2v_cap")
    L2h_cap = v1_frac(caps["L2h_cap"], "L2h_cap")
    E1_cap = v1_frac(caps["E1_cap"], "E1_cap")
    drop_cap = v1_frac(caps["drop_cap"], "drop_cap")
    Y_cap = v1_frac(caps["Y_cap"], "Y_cap")
    tau_cap = v1_frac(caps["tau_cap"], "tau_cap")
    Vs_cap = v1_frac(caps["Vs_cap"], "Vs_cap")
    V_cap = v1_frac(caps["V_cap"], "V_cap")

    if (
        P1_cap < 0 or P2_cap < 0 or q1_cap <= 0
        or L1_cap < 0 or L2h_cap < 0 or L2v_cap < L2h_cap
        or E1_cap < 0 or drop_cap < 0
        or Y_cap <= 0 or tau_cap <= 0 or Vs_cap < 0 or V_cap <= 0
    ):
        v1_fail("invalid cap signs or ordering")

    # P(r) caps
    P_poly = v1_p1_sub([m1], m_poly)
    P_poly = v1_p1_sub(P_poly, v1_p1_scale(v1_p1_sub([Fraction(1)], f_poly), Fraction(1, 2)))
    P_poly = v1_p1_add(P_poly, v1_p1_mul(half_m_off, v1_p1_mul(f_over_r, one_mr)))
    P_poly = v1_p1_add(P_poly, v1_p1_scale(b_drop, v1_qdiv(delta * delta, Fraction(4) * gamma)))
    P_div = v1_p1_div_1mr(P_poly, "P(r)")
    lv["P1_cap"] = v1_cert_1d_nonneg(v1_p1_sub([P1_cap], P_div), "P1_cap - P/(1-r) >= 0")
    P_div_sq_1mr = v1_p1_mul(one_mr, v1_p1_mul(P_div, P_div))
    lv["P2_cap"] = v1_cert_1d_either_nonneg(v1_p1_scale(P_div, Fraction(-1)), v1_p1_sub([P2_cap], P_div_sq_1mr), "P2_cap either")
    if q1_cap * q1_cap < Fraction(2) * P2_cap * e_def:
        v1_fail("q1_cap^2 < 2 * P2_cap * e_def")

    # L1, L2v, L2h caps
    one_mf = v1_p1_sub([Fraction(1)], f_poly)
    one_mf_div = v1_p1_div_1mr(one_mf, "1 - f")
    L1_poly = v1_p1_add(v1_p1_scale(one_mf_div, Fraction(1, 2)), v1_p1_scale(f_over_r, beta))
    lv["L1_cap"] = v1_cert_1d_nonneg(v1_p1_sub([L1_cap], L1_poly), "L1_cap - L1 >= 0")

    one_mf_sq_div = v1_p1_mul(one_mf_div, one_mf)
    L2v_poly = v1_p1_add(
        v1_p1_scale(one_mf_sq_div, Fraction(1, 4)),
        v1_p1_mul(v1_p1_add(v1_p1_scale(one_mf, beta), v1_p1_scale(f_poly, beta * beta)), f_over_r),
    )
    L2h_poly = v1_p1_add(
        v1_p1_scale(one_mf_sq_div, Fraction(1, 4)),
        v1_p1_mul(v1_p1_scale(one_mf, beta * Fraction(1, 2)), f_over_r),
    )
    lv["L2v_cap"] = v1_cert_1d_nonneg(v1_p1_sub([L2v_cap], L2v_poly), "L2v_cap - L2v >= 0")
    lv["L2h_cap"] = v1_cert_1d_nonneg(v1_p1_sub([L2h_cap], L2h_poly), "L2h_cap - L2h >= 0")

    # E1 & drop caps
    h2 = v1_p1_mul(h_poly, h_poly)
    h3 = v1_p1_mul(h2, h_poly)
    h4 = v1_p1_mul(h2, h2)
    E1_poly = v1_p1_scale(v1_p1_mul(v1_p1_mul(f_over_r2, h3), e1_int_poly), v1_qdiv(j_hi * delta * delta * delta, Fraction(4) * gamma))
    lv["E1_cap"] = v1_cert_1d_nonneg(v1_p1_sub([E1_cap], E1_poly), "E1_cap - E1 >= 0")

    drop_2d = v1_p2_scale(
        v1_p2_mul(v1_p2_from_1d_r(v1_p1_mul(f_over_r3, h4)), v1_p2_mul({(0, 2): Fraction(1)}, Dr_p)),
        v1_qdiv(delta * delta * delta * delta * c_hi, Fraction(4) * gamma),
    )
    lv["drop_cap"] = v1_cert_2d_nonneg(v1_p2_sub({(0, 0): drop_cap}, drop_2d), "drop_cap - drop >= 0")

    # Hole loss Y_cap: (f/h)^2 * (1-r) / r^5 = r * (f/r^5)^2 * (1-r) / (h/r^2)^2 <= c_lo * Y_cap / 3
    h_red_sq = v1_p1_mul(h_over_r2, h_over_r2)
    f5_sq = v1_p1_mul(f_over_r5, f_over_r5)
    Y_check = v1_p1_sub(v1_p1_scale(h_red_sq, c_lo * Y_cap), v1_p1_scale(v1_p1_mul([Fraction(0), Fraction(1)], v1_p1_mul(f5_sq, one_mr)), Fraction(3)))
    lv["Y_cap"] = v1_cert_1d_nonneg(Y_check, "Y_cap hole loss >= 0")

    # Traceless tau_cap: 3 * tau(z0)^2 * (1-r) / r^3 <= tau_cap, with z0 = N0 / D0 where N0 = r^6 * f_over_r5^2, D0 = h_over_r2^2!
    # K_tau = tau_cap / 3.
    # Let H_num = 8 D0^2 - 9 N0 D0 + 2 N0^2 (= D0^2 * H_tau).
    # T = 16*(1-r)*N0^2 / (K_tau * r^3 * D0^2). Since N0 = r^6 * f5_sq, N0^2 / r^3 = r^9 * f5_sq^2 (PURE POLYNOMIAL!).
    # Let T_num = 16*(1-r)*(N0^2 / r^3)  (= K_tau * D0^2 * T).
    # Clause A: H_tau - T >= 0 <=> K_tau * H_num - T_num >= 0 !
    # Clause B: 16*(1-r)*(2*H_tau - T) - K_tau*r^3 >= 0
    #           <=> 16*(1-r)*(2*K_tau*H_num - T_num) - K_tau^2 * r^3 * D0^2 >= 0 !
    K_tau = tau_cap * Fraction(1, 3)
    D0 = h_red_sq
    D0_sq = v1_p1_mul(D0, D0)
    N0 = [Fraction(0)] * 6 + f5_sq
    N0_sq_div_r3 = [Fraction(0)] * 9 + v1_p1_mul(f5_sq, f5_sq)
    H_num = v1_p1_add(
        v1_p1_sub(v1_p1_scale(D0_sq, Fraction(8)), v1_p1_scale(v1_p1_mul(N0, D0), Fraction(9))),
        v1_p1_scale(v1_p1_mul(N0, N0), Fraction(2)),
    )
    T_num = v1_p1_scale(v1_p1_mul(one_mr, N0_sq_div_r3), Fraction(16))
    tau_clause_A = v1_p1_sub(v1_p1_scale(H_num, K_tau), T_num)
    tau_clause_B = v1_p1_sub(
        v1_p1_scale(v1_p1_mul(one_mr, v1_p1_sub(v1_p1_scale(H_num, Fraction(2) * K_tau), T_num)), Fraction(16)),
        v1_p1_scale([Fraction(0), Fraction(0), Fraction(0)] + D0_sq, K_tau * K_tau),
    )
    lv["tau_cap"] = v1_cert_1d_either_nonneg(tau_clause_A, tau_clause_B, "tau_cap traceless")

    # 7. Variance V(r) certificate using exact reciprocal midpoint (1/j_lo + 1/j_hi) = (2/j_lo + 2/j_hi)/2
    inv_j_sum = v1_inv(j_lo) + v1_inv(j_hi)
    mu_mid = v1_p1_sub(
        v1_p1_scale(v1_p1_mul(v1_p1_mul(f_poly, h_poly), pr_poly), inv_j_sum),
        v1_p1_scale(v1_p1_mul(fh2_over_r, br_poly), delta),
    )
    diff_mu = v1_p1_sub(mu_mid, [mu_star])
    # Certify |mu_mid - mu_star| <= 1 and 0 <= f*h*p_r <= 1 (so j-bracket error <= delta_mu = 1/j_lo - 1/j_hi)
    lv["mu_mid_hi"] = v1_cert_1d_nonneg(v1_p1_sub([Fraction(1)], diff_mu), "1 - (mu_mid - mu_star) >= 0")
    lv["mu_mid_lo"] = v1_cert_1d_nonneg(v1_p1_add([Fraction(1)], diff_mu), "1 + (mu_mid - mu_star) >= 0")
    fhp = v1_p1_mul(v1_p1_mul(f_poly, h_poly), pr_poly)
    lv["fhp_lo"] = v1_cert_1d_nonneg(fhp, "f*h*p_r >= 0")
    lv["fhp_hi"] = v1_cert_1d_nonneg(v1_p1_sub([Fraction(1)], fhp), "1 - f*h*p_r >= 0")

    v0_poly = v1_p1_mul(
        v1_p1_mul(v1_p1_mul(fh_over_r, fh_over_r), [Fraction(0), Fraction(1)]),
        v1_p1_mul(v1_p1_mul(pr_poly, pr_poly), [Fraction(1), -v1_qdiv(Fraction(4), j_hi * j_hi)]),
    )
    fh2_2d = v1_p2_from_1d_r(fh2_over_r)
    xi_act = v1_p2_scale(v1_p2_mul(fh2_2d, xi_tilde), delta)
    two_g0_xi = v1_p2_scale(
        v1_p2_mul(
            fh2_2d,
            v1_p2_add(
                v1_p2_sub(v1_p2_scale(v1_p2_mul(v1_p2_from_1d_r(pr_poly), y_p), Fraction(2)), v1_p2_scale(v1_p2_from_1d_r(br_poly), Fraction(2))),
                xi_tilde,
            ),
        ),
        delta,
    )
    gap_H = v1_p2_sub({(0, 0): Fraction(2) * mu_star}, two_g0_xi)
    lv["gap_H_pos"] = v1_cert_2d_nonneg(gap_H, "2*mu_star - 2*g0 - xi >= 0", strict=True)
    # Note: xi_tilde >= 0 and d/dy(xi_tilde) = -Pr <= 0 and d/dy(2*p_r*y - 2*b_r + xi_tilde) = 2*p_r - Pr >= p_r > 0
    # Certify directly that -dH/dy >= 0 on [0,1]^2!
    H_2d = v1_p2_mul(xi_act, gap_H)
    neg_dH = v1_p2_scale(v1_p2_diff_y(H_2d), Fraction(-1))
    # Verify H(r, 1) == 0 identically!
    if any(v != 0 for v in v1_p2_eval_y1(H_2d)):
        v1_fail("H(r, 1) does not vanish identically")
    lv["neg_dH_nonneg"] = v1_cert_2d_nonneg(neg_dH, "-dH/dy >= 0")

    one_m_X = v1_p2_sub({(0, 0): Fraction(1)}, X_bar)
    rec_poly = v1_p2_int_y_0_1(v1_p2_mul(neg_dH, one_m_X))
    V_poly = v1_p1_sub(v1_p1_add(v0_poly, v1_p1_mul(diff_mu, diff_mu)), rec_poly)
    V1 = v1_p1_eval(V_poly, Fraction(1))
    V_div = v1_p1_div_1mr(v1_p1_sub(V_poly, [V1]), "V(r) - V(1)")
    lv["Vs_cap"] = v1_cert_1d_nonneg(v1_p1_sub([Vs_cap], V_div), "Vs_cap - (V-V1)/(1-r) >= 0")

    # Exact reciprocal midpoint: |2/j - (1/j_lo + 1/j_hi)| <= 1/j_lo - 1/j_hi for ALL j in [j_lo, j_hi]!
    delta_mu = v1_inv(j_lo) - v1_inv(j_hi)
    if V_cap < V1 + Vs_cap * e_def + Fraction(2) * delta_mu + delta_mu * delta_mu:
        v1_fail("V_cap too small for V1 + Vs*e + j-bracket drift")

    # 8. Exact Hausdorff Angular Moment Theorem: rho + sigma - 5*mu <= M_star on [0,1]^2!
    # Variables: u = m1 in [0, 1], v in [0, 1], m2 = u^2 + (1 - u^2)*v
    u_2d = {(1, 0): Fraction(1)}
    v_2d = {(0, 1): Fraction(1)}
    u2_2d = {(2, 0): Fraction(1)}
    one_2d = {(0, 0): Fraction(1)}
    m2_2d = v1_p2_add(u2_2d, v1_p2_mul(v1_p2_sub(one_2d, u2_2d), v_2d))
    c1_2d = u_2d
    c2_2d = v1_p2_sub(v1_p2_scale(m2_2d, Fraction(2)), one_2d)

    # m3_lo = (1 + u)*(u + (1 - u)*v)^2 - m2
    t_lo = v1_p2_add(u_2d, v1_p2_mul(v1_p2_sub(one_2d, u_2d), v_2d))
    m3_lo = v1_p2_sub(v1_p2_mul(v1_p2_add(one_2d, u_2d), v1_p2_mul(t_lo, t_lo)), m2_2d)
    c3_lo = v1_p2_sub(v1_p2_scale(m3_lo, Fraction(4)), v1_p2_scale(u_2d, Fraction(3)))

    # m3_hi = m2 - (1 - u)*(u - (1 + u)*v)^2
    t_hi = v1_p2_sub(u_2d, v1_p2_mul(v1_p2_add(one_2d, u_2d), v_2d))
    m3_hi = v1_p2_sub(m2_2d, v1_p2_mul(v1_p2_sub(one_2d, u_2d), v1_p2_mul(t_hi, t_hi)))
    c3_hi = v1_p2_sub(v1_p2_scale(m3_hi, Fraction(4)), v1_p2_scale(u_2d, Fraction(3)))

    c1_sq = v1_p2_mul(c1_2d, c1_2d)
    c2_sq = v1_p2_mul(c2_2d, c2_2d)
    haus_lo = v1_p2_sub({(0, 0): M_star}, v1_p2_sub(v1_p2_add(c2_sq, v1_p2_mul(c3_lo, c3_lo)), v1_p2_scale(c1_sq, Fraction(5))))
    haus_hi = v1_p2_sub({(0, 0): M_star}, v1_p2_sub(v1_p2_add(c2_sq, v1_p2_mul(c3_hi, c3_hi)), v1_p2_scale(c1_sq, Fraction(5))))
    lv["hausdorff_lo"] = v1_cert_2d_nonneg(haus_lo, "Hausdorff M_star - (rho + c3_lo^2 - 5*mu) >= 0", max_depth=20)
    lv["hausdorff_hi"] = v1_cert_2d_nonneg(haus_hi, "Hausdorff M_star - (rho + c3_hi^2 - 5*mu) >= 0", max_depth=20)

    # 9. Exact AM-GM linearization & final contradiction
    s1 = v1_frac(scales["s1"], "s1")
    s2 = v1_frac(scales["s2"], "s2")
    s3 = v1_frac(scales["s3"], "s3")
    s4 = v1_frac(scales["s4"], "s4")
    s5 = v1_frac(scales["s5"], "s5")
    if s1 <= 0 or s2 <= 0 or s3 <= 0 or s4 <= 0 or s5 <= 0:
        v1_fail("AM-GM scales must be strictly positive")

    lam_rho = s1 * Fraction(1, 2) + v1_qdiv(s3 * s4, Fraction(8) * delta)
    lam_B = v1_qdiv(delta * s2, Fraction(8) * gamma)
    if lam_rho > Fraction(2) * lam_B:
        v1_fail("lam_rho exceeds 2 * lam_B (k_rho > 1)")

    ev_coeff = v1_qdiv(L2v_cap - L2h_cap, Fraction(2) * s1) + v1_inv(Fraction(4) * delta * s4) - v1_inv(Fraction(8) * delta * s5)
    if ev_coeff < 0:
        v1_fail("e_v coefficient is negative")

    C_const = (
        v1_qdiv(L2h_cap * e_def, Fraction(2) * s1)
        + s1 * Fraction(1, 2)
        + v1_qdiv(delta * V_cap, Fraction(8) * gamma * s2)
        + v1_qdiv(s4, Fraction(4) * delta) * (Fraction(4) + v1_qdiv(tau_cap, Fraction(2) * s3) + s3)
        + v1_qdiv(e_def, Fraction(8) * delta * s5)
        + v1_qdiv(s5 * Y_cap, Fraction(8) * delta)
        + ev_coeff * e_def
    )
    T35_cap = C_const + (Fraction(5) + M_star) * lam_B
    rhs_total = P1_cap * e_def + q1_cap + L1_cap * e_def + E1_cap + drop_cap + T35_cap
    if rhs_total >= m1:
        v1_fail("final contradiction failed: rhs_total >= m(1)")

    margin = m1 - rhs_total
    dt_ms = (time.monotonic_ns() - t0_ns) // 1000000
    total_leaves = sum(lv.values())
    print("VERIFY_V1_PASS")
    print("  certified_deficit   = " + str(e_def.numerator) + "/" + str(e_def.denominator))
    print("  certified_pl_upper  < " + str(pl_cert.numerator) + "/" + str(pl_cert.denominator))
    print("  margin_exact_gt_0   = " + str(margin.numerator * 1000000 // margin.denominator) + "e-6")
    print("  total_bernstein_box = " + str(total_leaves) + " across " + str(len(lv)) + " polynomial checks")
    print("  elapsed_ms          = " + str(dt_ms))


if __name__ == "__main__":
    main()
