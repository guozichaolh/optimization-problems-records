"""
Independent zero-float verifier V2 for C_{114} = Pl(Q) (Pleijel constant of the square).

Method: Pure arbitrary-precision integer (num, den) arithmetic (fractions module BANNED)
+ 100% orthogonal verification algorithm: exact integer local Taylor-model enclosures
(centered synthetic-division shift to [-1, 1] and [-1, 1]^2 over adaptive dyadic boxes;
zero Bernstein basis, zero binomial coefficients, zero de Casteljau).
Zero float literals, zero float() calls, zero ast.Div (/), zero assert statements.
Zero shared non-main top-level function definitions with verify_c114a_v1.py.
"""

import json
import sys
import time


def abort_v2(msg):
    sys.stderr.write("VERIFY_V2_FAIL: " + msg + "\n")
    sys.exit(1)


def igcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def ilcm(a, b):
    if a == 0 or b == 0:
        return 0
    return (a // igcd(a, b)) * b


# Pure integer rational pair (num, den) with den > 0 and gcd(|num|, den) == 1
def qmake(n, d=1):
    if d == 0:
        abort_v2("zero denominator in qmake")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return (0, 1)
    g = igcd(n, d)
    return (n // g, d // g)


def qparse(pair, tag):
    if not isinstance(pair, list) or len(pair) != 2:
        abort_v2("bad rational pair for " + tag)
    n, d = pair[0], pair[1]
    if not isinstance(n, int) or isinstance(n, bool) or not isinstance(d, int) or isinstance(d, bool):
        abort_v2("non-int rational for " + tag)
    if d <= 0:
        abort_v2("non-positive denominator for " + tag)
    return qmake(n, d)


def qadd(a, b):
    return qmake(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def qsub(a, b):
    return qmake(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def qmul(a, b):
    return qmake(a[0] * b[0], a[1] * b[1])


def qneg(a):
    return (-a[0], a[1])


def qdiv(a, b):
    if b[0] == 0:
        abort_v2("division by zero in qdiv")
    return qmake(a[0] * b[1], a[1] * b[0])


def qcmp(a, b):
    lhs = a[0] * b[1]
    rhs = b[0] * a[1]
    if lhs < rhs:
        return -1
    if lhs > rhs:
        return 1
    return 0


def qparse_u1(lst, tag):
    if not isinstance(lst, list) or len(lst) == 0:
        abort_v2("empty 1D poly " + tag)
    out = [qparse(p, tag) for p in lst]
    while len(out) > 1 and out[-1][0] == 0:
        out.pop()
    return out


def qparse_u2(lst, tag):
    if not isinstance(lst, list):
        abort_v2("bad 2D poly " + tag)
    out = {}
    for row in lst:
        if not isinstance(row, list) or len(row) != 4:
            abort_v2("bad 2D term " + tag)
        i, j, n, d = row[0], row[1], row[2], row[3]
        if (
            not isinstance(i, int) or isinstance(i, bool) or i < 0
            or not isinstance(j, int) or isinstance(j, bool) or j < 0
            or not isinstance(n, int) or isinstance(n, bool)
            or not isinstance(d, int) or isinstance(d, bool) or d <= 0
        ):
            abort_v2("invalid 2D term fields " + tag)
        v = qmake(n, d)
        if v[0] != 0:
            cur = out.get((i, j), (0, 1))
            nv = qadd(cur, v)
            if nv[0] == 0:
                out.pop((i, j), None)
            else:
                out[(i, j)] = nv
    return out


# ============================================================
# Pure-int rational 1D & 2D polynomial algebra
# ============================================================
def u1_clean(a):
    r = list(a)
    while len(r) > 1 and r[-1][0] == 0:
        r.pop()
    return r


def u1_plus(a, b):
    n = len(a) if len(a) >= len(b) else len(b)
    r = [(0, 1)] * n
    for i, v in enumerate(a):
        r[i] = qadd(r[i], v)
    for i, v in enumerate(b):
        r[i] = qadd(r[i], v)
    return u1_clean(r)


def u1_minus(a, b):
    return u1_plus(a, [qneg(v) for v in b])


def u1_times(a, b):
    r = [(0, 1)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va[0] == 0:
            continue
        for j, vb in enumerate(b):
            if vb[0] == 0:
                continue
            r[i + j] = qadd(r[i + j], qmul(va, vb))
    return u1_clean(r)


def u1_smul(a, c):
    if c[0] == 0:
        return [(0, 1)]
    return u1_clean([qmul(v, c) for v in a])


def u1_at(a, x):
    s = (0, 1)
    for v in reversed(a):
        s = qadd(qmul(s, x), v)
    return s


def u1_strip_r(a, k, tag):
    for idx in range(k):
        if idx < len(a) and a[idx][0] != 0:
            abort_v2(tag + " missing factor r^" + str(k))
    return u1_clean(a[k:]) if len(a) > k else [(0, 1)]


def u1_strip_1mr(a, tag):
    if u1_at(a, (1, 1))[0] != 0:
        abort_v2(tag + " nonzero at r=1")
    q = []
    s = (0, 1)
    for v in a[:-1]:
        s = qadd(s, v)
        q.append(s)
    if qadd(s, a[-1])[0] != 0:
        abort_v2(tag + " remainder nonzero on (1-r) division")
    return u1_clean(q if q else [(0, 1)])


def u2_plus(A, B):
    r = dict(A)
    for k, v in B.items():
        nv = qadd(r.get(k, (0, 1)), v)
        if nv[0] == 0:
            r.pop(k, None)
        else:
            r[k] = nv
    return r


def u2_minus(A, B):
    return u2_plus(A, {k: qneg(v) for k, v in B.items()})


def u2_times(A, B):
    r = {}
    for (i1, j1), v1 in A.items():
        for (i2, j2), v2 in B.items():
            k = (i1 + i2, j1 + j2)
            r[k] = qadd(r.get(k, (0, 1)), qmul(v1, v2))
    return {k: v for k, v in r.items() if v[0] != 0}


def u2_smul(A, c):
    if c[0] == 0:
        return {}
    return {k: qmul(v, c) for k, v in A.items()}


def u2_lift_r(p):
    return {(i, 0): v for i, v in enumerate(p) if v[0] != 0}


def u2_strip_ry(A, pr, py, tag):
    r = {}
    for (i, j), v in A.items():
        if i < pr or j < py:
            abort_v2(tag + " missing factor r^" + str(pr) + " y^" + str(py))
        r[(i - pr, j - py)] = v
    return r


def u2_inty_01(A):
    mx = 0
    for (i, j) in A:
        if i > mx:
            mx = i
    r = [(0, 1)] * (mx + 1)
    for (i, j), v in A.items():
        r[i] = qadd(r[i], qmul(v, (1, j + 1)))
    return u1_clean(r)


def u2_inty_y1(A):
    r = {}
    for (i, j), v in A.items():
        c = qmul(v, (1, j + 1))
        r[(i, 0)] = qadd(r.get((i, 0), (0, 1)), c)
        r[(i, j + 1)] = qsub(r.get((i, j + 1), (0, 1)), c)
    return {k: v for k, v in r.items() if v[0] != 0}


def u2_dy(A):
    r = {}
    for (i, j), v in A.items():
        if j >= 1:
            r[(i, j - 1)] = qadd(r.get((i, j - 1), (0, 1)), qmul(v, (j, 1)))
    return {k: v for k, v in r.items() if v[0] != 0}


def u2_at_y1(A):
    mx = 0
    for (i, j) in A:
        if i > mx:
            mx = i
    r = [(0, 1)] * (mx + 1)
    for (i, j), v in A.items():
        r[i] = qadd(r[i], v)
    return u1_clean(r)


# ============================================================
# Orthogonal certification engine: exact integer centered
# Taylor-model arithmetic via Horner synthetic-division shift
# to t in [-1, 1] and (tx, ty) in [-1, 1]^2 on dyadic boxes!
# ============================================================
def pack_int_1d(poly):
    lcm_d = 1
    for _, d in poly:
        lcm_d = ilcm(lcm_d, d)
    C = [n * (lcm_d // d) for n, d in poly]
    g = 0
    for v in C:
        if v != 0:
            g = igcd(g, v)
    if g > 1:
        C = [v // g for v in C]
    return C


def taylor_shift_1d(C, idx, dep):
    # Compute exact scaled Taylor coeffs w[k] such that
    #   2^(deg * (dep+1)) * P((m + t) / 2^(dep+1)) = sum_{k=0}^deg w[k] * t^k,   t in [-1, 1]
    # where m = 2*idx + 1.
    deg = len(C) - 1
    sh = dep + 1
    m = (idx << 1) + 1
    w = [C[k] << ((deg - k) * sh) for k in range(deg + 1)]
    for k in range(deg):
        for i in range(deg - 1, k - 1, -1):
            w[i] = w[i] + w[i + 1] * m
    return w


def taylor_lower_1d(w):
    # Exact lower bound of sum w[k] t^k on t in [-1, 1]:
    # 1) Check exact monotonicity via derivative bound: |P'(t) - w[1]| <= sum_{k>=2} k*|w[k]|
    deg = len(w) - 1
    if deg == 0:
        return w[0]
    d_rem = 0
    for k in range(2, deg + 1):
        ak = -w[k] if w[k] < 0 else w[k]
        d_rem += k * ak
    if w[1] >= d_rem:
        # Non-decreasing on [-1, 1]: exact min at t = -1!
        s = 0
        for k, v in enumerate(w):
            s += -v if (k & 1) else v
        return s
    if w[1] <= -d_rem:
        # Non-increasing on [-1, 1]: exact min at t = +1!
        return sum(w)
    # 2) Direct Taylor remainder bound (even positive terms >= 0!)
    lb = w[0]
    for k in range(1, deg + 1):
        v = w[k]
        if (k & 1) == 0:
            if v < 0:
                lb += v
        else:
            lb -= (-v if v < 0 else v)
    return lb


def strip_nonneg_factors_1d(C):
    # Strip exact x >= 0 and (1 - x) >= 0 factors on [0, 1] (preserves nonnegativity on [0, 1]!)
    cur = list(C)
    while len(cur) > 1 and cur[0] == 0:
        cur = cur[1:]
    while len(cur) > 1 and sum(cur) == 0:
        q = []
        s = 0
        for v in cur[:-1]:
            s += v
            q.append(s)
        cur = q
    while len(cur) > 1 and cur[-1] == 0:
        cur.pop()
    return cur


def strip_nonneg_factors_2d(M):
    # Strip exact x >= 0, y >= 0, (1-x) >= 0, (1-y) >= 0 factors on [0, 1]^2!
    cur = [list(row) for row in M]
    # Strip x factors (leading all-zero rows)
    while len(cur) > 1 and all(v == 0 for v in cur[0]):
        cur = cur[1:]
    # Strip y factors (leading all-zero cols)
    while len(cur[0]) > 1 and all(row[0] == 0 for row in cur):
        cur = [row[1:] for row in cur]
    # Strip (1 - x) factors (when every column sums to 0)
    while len(cur) > 1 and all(sum(cur[i][j] for i in range(len(cur))) == 0 for j in range(len(cur[0]))):
        nx = len(cur) - 1
        ny = len(cur[0]) - 1
        nxt = [[0] * (ny + 1) for _ in range(nx)]
        for j in range(ny + 1):
            s = 0
            for i in range(nx):
                s += cur[i][j]
                nxt[i][j] = s
        cur = nxt
    # Strip (1 - y) factors (when every row sums to 0)
    while len(cur[0]) > 1 and all(sum(row) == 0 for row in cur):
        nxt = []
        for row in cur:
            q = []
            s = 0
            for v in row[:-1]:
                s += v
                q.append(s)
            nxt.append(q)
        cur = nxt
    # Trim trailing zero rows/cols
    while len(cur) > 1 and all(v == 0 for v in cur[-1]):
        cur.pop()
    while len(cur[0]) > 1 and all(row[-1] == 0 for row in cur):
        cur = [row[:-1] for row in cur]
    return cur


def prove_1d_iv(poly, tag, max_dep=18, strict=False):
    C = pack_int_1d(poly)
    if not strict:
        C = strip_nonneg_factors_1d(C)
    stack = [(0, 0)]
    boxes = 0
    while stack:
        idx, dep = stack.pop()
        w = taylor_shift_1d(C, idx, dep)
        lb = taylor_lower_1d(w)
        if (strict and lb > 0) or (not strict and lb >= 0):
            boxes += 1
            continue
        # Midpoint falsification (t = 0 -> w[0])
        if (strict and w[0] <= 0) or (not strict and w[0] < 0):
            abort_v2(tag + " negative at midpoint idx=" + str(idx) + " dep=" + str(dep))
        if dep >= max_dep:
            abort_v2(tag + " exceeded max_dep=" + str(max_dep))
        stack.append(((idx << 1) + 1, dep + 1))
        stack.append((idx << 1, dep + 1))
    return boxes


def prove_1d_either_iv(poly_a, poly_b, tag, max_dep=18):
    Ca = pack_int_1d(poly_a)
    Cb = pack_int_1d(poly_b)
    stack = [(0, 0)]
    boxes = 0
    while stack:
        idx, dep = stack.pop()
        wa = taylor_shift_1d(Ca, idx, dep)
        if taylor_lower_1d(wa) >= 0:
            boxes += 1
            continue
        wb = taylor_shift_1d(Cb, idx, dep)
        if taylor_lower_1d(wb) >= 0:
            boxes += 1
            continue
        if wa[0] < 0 and wb[0] < 0:
            abort_v2(tag + " both clauses negative at midpoint")
        if dep >= max_dep:
            abort_v2(tag + " exceeded max_dep=" + str(max_dep))
        stack.append(((idx << 1) + 1, dep + 1))
        stack.append((idx << 1, dep + 1))
    return boxes


def pack_int_2d(poly2):
    if not poly2:
        return [[0]], 0, 0
    nx = 0
    ny = 0
    lcm_d = 1
    for (i, j), (n, d) in poly2.items():
        if i > nx:
            nx = i
        if j > ny:
            ny = j
        lcm_d = ilcm(lcm_d, d)
    M = [[0] * (ny + 1) for _ in range(nx + 1)]
    g = 0
    for (i, j), (n, d) in poly2.items():
        v = n * (lcm_d // d)
        M[i][j] = v
        if v != 0:
            g = igcd(g, v)
    if g > 1:
        M = [[v // g for v in row] for row in M]
    return M, nx, ny


def taylor_shift_2d(packed, ix, dx, iy, dy):
    # Compute exact scaled 2D Taylor coefficients W[a][b] for (tx, ty) in [-1, 1]^2:
    #   2^(nx*(dx+1) + ny*(dy+1)) * P((mx+tx)/2^(dx+1), (my+ty)/2^(dy+1)) = sum W[a][b] tx^a ty^b
    M, nx, ny = packed
    shx = dx + 1
    shy = dy + 1
    mx = (ix << 1) + 1
    my = (iy << 1) + 1
    # Step 1: scale and shift each row along y by my
    W = [[0] * (ny + 1) for _ in range(nx + 1)]
    for i in range(nx + 1):
        row_m = M[i]
        row_w = W[i]
        sh_i = (nx - i) * shx
        for j in range(ny + 1):
            v = row_m[j]
            if v != 0:
                row_w[j] = v << (sh_i + (ny - j) * shy)
        for k in range(ny):
            for j in range(ny - 1, k - 1, -1):
                row_w[j] = row_w[j] + row_w[j + 1] * my
    # Step 2: shift each column along x by mx
    for j in range(ny + 1):
        for k in range(nx):
            for i in range(nx - 1, k - 1, -1):
                W[i][j] = W[i][j] + W[i + 1][j] * mx
    return W


def taylor_lower_2d(W):
    # Exact lower bound of sum W[a][b] tx^a ty^b on (tx, ty) in [-1, 1]^2!
    # Also checks partial-derivative monotonicity in tx or ty to eliminate linear terms at boundaries!
    nx = len(W) - 1
    ny = len(W[0]) - 1
    # Check x-monotonicity: |Px - W[1][0]| <= sum_{(a,b)!=(1,0), a>=1} a*|W[a][b]|
    px_rem = 0
    for a in range(1, nx + 1):
        row = W[a]
        for b in range(ny + 1):
            if a == 1 and b == 0:
                continue
            v = row[b]
            px_rem += a * (-v if v < 0 else v)
    w10 = W[1][0] if nx >= 1 else 0
    if nx >= 1 and (w10 >= px_rem or w10 <= -px_rem):
        # Monotone in tx: restrict exactly to tx = -1 (if w10 >= px_rem) or tx = +1!
        sgn = -1 if w10 >= px_rem else 1
        col_1d = [0] * (ny + 1)
        for a in range(nx + 1):
            row = W[a]
            neg = (sgn == -1) and ((a & 1) == 1)
            for b in range(ny + 1):
                col_1d[b] += -row[b] if neg else row[b]
        return taylor_lower_1d(col_1d)

    # Check y-monotonicity
    py_rem = 0
    for a in range(nx + 1):
        row = W[a]
        for b in range(1, ny + 1):
            if a == 0 and b == 1:
                continue
            v = row[b]
            py_rem += b * (-v if v < 0 else v)
    w01 = W[0][1] if ny >= 1 else 0
    if ny >= 1 and (w01 >= py_rem or w01 <= -py_rem):
        sgn = -1 if w01 >= py_rem else 1
        row_1d = [0] * (nx + 1)
        for a in range(nx + 1):
            row = W[a]
            s = 0
            for b in range(ny + 1):
                neg = (sgn == -1) and ((b & 1) == 1)
                s += -row[b] if neg else row[b]
            row_1d[a] = s
        return taylor_lower_1d(row_1d)

    # Direct Taylor bound on [-1, 1]^2 (even-even positive terms >= 0!)
    lb = W[0][0]
    for a in range(nx + 1):
        row = W[a]
        a_even = (a & 1) == 0
        for b in range(ny + 1):
            if a == 0 and b == 0:
                continue
            v = row[b]
            if v == 0:
                continue
            if a_even and ((b & 1) == 0):
                if v < 0:
                    lb += v
            else:
                lb -= (-v if v < 0 else v)
    return lb


def prove_2d_iv(poly2, tag, max_tot_dep=24, strict=False):
    M, nx, ny = pack_int_2d(poly2)
    if not strict:
        M = strip_nonneg_factors_2d(M)
        nx = len(M) - 1
        ny = len(M[0]) - 1
    pk = (M, nx, ny)
    stack = [(0, 0, 0, 0)]
    boxes = 0
    while stack:
        ix, dx, iy, dy = stack.pop()
        W = taylor_shift_2d(pk, ix, dx, iy, dy)
        lb = taylor_lower_2d(W)
        if (strict and lb > 0) or (not strict and lb >= 0):
            boxes += 1
            continue
        if (strict and W[0][0] <= 0) or (not strict and W[0][0] < 0):
            abort_v2(tag + " negative at box midpoint")
        if dx + dy >= max_tot_dep:
            abort_v2(tag + " exceeded max_tot_dep=" + str(max_tot_dep))
        if dx <= dy:
            stack.append(((ix << 1) + 1, dx + 1, iy, dy))
            stack.append((ix << 1, dx + 1, iy, dy))
        else:
            stack.append((ix, dx, (iy << 1) + 1, dy + 1))
            stack.append((ix, dx, iy << 1, dy + 1))
    return boxes


def prove_2d_r2_iv(A_m_pX, Q_end_div, Q_int, tag, max_tot_dep=24):
    pk_a = pack_int_2d(A_m_pX)
    pk_e = pack_int_2d(Q_end_div)
    pk_i = pack_int_2d(Q_int)
    stack = [(0, 0, 0, 0)]
    boxes = 0
    while stack:
        ix, dx, iy, dy = stack.pop()
        Wi = taylor_shift_2d(pk_i, ix, dx, iy, dy)
        if taylor_lower_2d(Wi) >= 0:
            boxes += 1
            continue
        Wa = taylor_shift_2d(pk_a, ix, dx, iy, dy)
        We = taylor_shift_2d(pk_e, ix, dx, iy, dy)
        if taylor_lower_2d(Wa) >= 0 and taylor_lower_2d(We) >= 0:
            boxes += 1
            continue
        if not ((Wa[0][0] >= 0 and We[0][0] >= 0) or Wi[0][0] >= 0):
            abort_v2(tag + " both R^2 regimes failed at midpoint")
        if dx + dy >= max_tot_dep:
            abort_v2(tag + " exceeded max_tot_dep=" + str(max_tot_dep))
        if dx <= dy:
            stack.append(((ix << 1) + 1, dx + 1, iy, dy))
            stack.append((ix << 1, dx + 1, iy, dy))
        else:
            stack.append((ix, dx, (iy << 1) + 1, dy + 1))
            stack.append((ix, dx, iy << 1, dy + 1))
    return boxes


def bessel_j0_sum(x, N):
    x2_4 = qmul(qmul(x, x), (1, 4))
    tot = (1, 1)
    term = (1, 1)
    for n in range(1, N + 1):
        term = qneg(qmul(qmul(term, x2_4), (1, n * n)))
        tot = qadd(tot, term)
    return tot


def reject_json_float_v2(tok):
    abort_v2("float token in JSON: " + str(tok))


def main():
    t0_ns = time.monotonic_ns()
    if len(sys.argv) < 2:
        abort_v2("usage: verify_c114a_v2.py <certificate.json>")
    with open(sys.argv[1], "r", encoding="utf-8") as fh:
        cert = json.load(fh, parse_float=reject_json_float_v2)

    if cert.get("schema_version") != "c114a-pleijel-v1":
        abort_v2("unexpected schema_version")

    th = cert["theorem"]
    par = cert["parameters"]
    polys = cert["level_set_polynomials"]
    caps = cert["rational_caps"]
    scales = cert["amgm_scales"]

    e_def = qparse(th["e_deficit"], "e_deficit")
    nodal_fac = qparse(th["nodal_count_factor"], "nodal_count_factor")
    pl_cert = qparse(th["pl_upper_certified"], "pl_upper_certified")
    j_lo = qparse(th["j_lo"], "j_lo")
    j_hi = qparse(th["j_hi"], "j_hi")
    n_lo = th["j0_series_terms_lo"]
    n_hi = th["j0_series_terms_hi"]

    if not isinstance(n_lo, int) or isinstance(n_lo, bool) or (n_lo & 1) != 1 or n_lo < 1:
        abort_v2("bad j0_series_terms_lo")
    if not isinstance(n_hi, int) or isinstance(n_hi, bool) or (n_hi & 1) != 0 or n_hi < 2:
        abort_v2("bad j0_series_terms_hi")
    if qcmp(e_def, (0, 1)) <= 0 or qcmp(e_def, (1, 1)) >= 0:
        abort_v2("e_deficit out of range")
    if nodal_fac != qsub((1, 1), e_def):
        abort_v2("nodal_count_factor mismatch")

    # 1. Bessel zero bracket
    if qcmp(j_lo, (0, 1)) <= 0 or qcmp(j_lo, j_hi) >= 0 or qcmp(qmul(j_hi, j_hi), (8, 1)) >= 0:
        abort_v2("invalid j bracket")
    if bessel_j0_sum(j_lo, n_lo)[0] <= 0:
        abort_v2("J0(j_lo) lower bound not positive")
    if bessel_j0_sum(j_hi, n_hi)[0] >= 0:
        abort_v2("J0(j_hi) upper bound not negative")
    c_lo = qmul(qmul(j_lo, j_lo), (1, 4))
    c_hi = qmul(qmul(j_hi, j_hi), (1, 4))

    if qcmp(qmul(nodal_fac, (4, 1)), qmul(pl_cert, qmul(j_lo, j_lo))) >= 0:
        abort_v2("certified Pl(Q) upper bound too small")

    # 2. Parameters & weights
    delta = qparse(par["delta"], "delta")
    theta = qparse(par["theta"], "theta")
    mu_star = qparse(par["mu_star"], "mu_star")
    M_star = qparse(par["M_star_hausdorff"], "M_star_hausdorff")
    if qcmp(delta, (0, 1)) <= 0 or qcmp(theta, (0, 1)) <= 0 or qcmp(theta, (1, 1)) >= 0:
        abort_v2("delta or theta out of range")
    gamma = qsub((1, 1), qmul(theta, theta))
    beta = qdiv((1, 1), qadd((1, 1), theta))

    f_poly = qparse_u1(par["f_poly_r"], "f_poly_r")
    h_poly = qparse_u1(par["h_poly_r"], "h_poly_r")
    if u1_at(f_poly, (1, 1)) != (1, 1) or u1_at(h_poly, (1, 1)) != (1, 1):
        abort_v2("f(1) and h(1) must be 1")

    h_over_r = u1_strip_r(h_poly, 1, "h")
    h_over_r2 = u1_strip_r(h_poly, 2, "h")
    f_over_r = u1_strip_r(f_poly, 1, "f")
    f_over_r2 = u1_strip_r(f_poly, 2, "f")
    f_over_r3 = u1_strip_r(f_poly, 3, "f")
    f_over_r5 = u1_strip_r(f_poly, 5, "f")

    bx = {}
    bx["h_red_pos"] = prove_1d_iv(h_over_r2, "h/r^2 > 0", strict=True)
    bx["h_le_1"] = prove_1d_iv(u1_strip_1mr(u1_minus([(1, 1)], h_poly), "1-h"), "(1-h)/(1-r) >= 0")
    bx["f_pos"] = prove_1d_iv(f_over_r5, "f/r^5 >= 0")
    bx["f_le_h"] = prove_1d_iv(u1_strip_1mr(u1_strip_r(u1_minus(h_poly, f_poly), 2, "h-f"), "(h-f)/r^2"), "(h-f)/(r^2(1-r)) >= 0")

    # 3. Cutoff validity T_i < max v
    k_lo = qdiv(qmul((2, 1), delta), j_hi)
    z_lo = qmul(qmul(j_lo, delta), (1, 2))
    z_hi = qmul(qmul(j_hi, delta), (1, 2))

    b_y1 = u1_smul(h_poly, k_lo)
    p_hi_y1 = u1_smul(h_over_r, z_hi)
    phi_exp_y1 = u1_plus(u1_minus([(1, 1)], u1_smul(b_y1, (1, 2))), u1_smul(u1_times(b_y1, b_y1), (1, 6)))
    bx["cutoff_valid"] = prove_1d_iv(u1_minus([(1, 1)], u1_times(p_hi_y1, phi_exp_y1)), "cutoff T_i < max v", strict=True)

    # 4. Level-set polynomials
    X_bar = qparse_u2(polys["X_bar_ry"], "X_bar_ry")
    X_lo = qparse_u2(polys["X_lo_ry"], "X_lo_ry")
    L_p = qparse_u2(polys["L_ry"], "L_ry")
    R2_lo = qparse_u2(polys["R2_lo_ry"], "R2_lo_ry")
    F_p = qparse_u2(polys["F_ry"], "F_ry")

    y_p = {(0, 1): (1, 1)}
    B_lo = u2_times(u2_lift_r(u1_smul(h_poly, k_lo)), y_p)
    P_lo = u2_times(u2_lift_r(u1_smul(h_over_r, z_lo)), y_p)
    P_hi = u2_times(u2_lift_r(u1_smul(h_over_r, z_hi)), y_p)

    bx["X_lo_pos"] = prove_2d_iv(X_lo, "X_lo > 0", strict=True)
    bx["X_bar_ge_X_lo"] = prove_2d_iv(u2_strip_ry(u2_minus(X_bar, X_lo), 4, 2, "X_bar-X_lo"), "(X_bar-X_lo)/(r^4 y^2) >= 0")
    bx["X_bar_le_1"] = prove_2d_iv(u2_strip_ry(u2_minus({(0, 0): (1, 1)}, X_bar), 2, 1, "1-X_bar"), "(1-X_bar)/(r^2 y) >= 0")

    bx["L_nonneg"] = prove_2d_iv(u2_strip_ry(L_p, 2, 1, "L"), "L/(r^2 y) >= 0")
    bx["L_le_1"] = prove_2d_iv(u2_minus({(0, 0): (1, 1)}, L_p), "1 - L > 0", strict=True)

    lam_lo = u2_times(u2_times(B_lo, P_lo), X_lo)
    lam2 = u2_times(lam_lo, lam_lo)
    lam3 = u2_times(lam2, lam_lo)
    S3_lam = u2_plus(
        {(0, 0): (1, 1)},
        u2_plus(u2_smul(lam_lo, (1, 6)), u2_plus(u2_smul(lam2, (3, 40)), u2_smul(lam3, (5, 112)))),
    )
    W_rhs = u2_times(B_lo, S3_lam)
    bx["L_le_BS3"] = prove_2d_iv(u2_strip_ry(u2_minus(W_rhs, L_p), 5, 3, "B*S3-L"), "(B*S3-L)/(r^5 y^3) >= 0")

    L_sq = u2_times(L_p, L_p)
    pade_num = u2_plus({(0, 0): (1, 1)}, u2_plus(u2_smul(L_p, (1, 2)), u2_smul(L_sq, (1, 12))))
    pade_den = u2_plus({(0, 0): (1, 1)}, u2_plus(u2_smul(L_p, (-1, 2)), u2_smul(L_sq, (1, 12))))
    Q_pade = u2_minus(u2_times(X_bar, pade_num), pade_den)
    bx["pade_cert"] = prove_2d_iv(u2_strip_ry(Q_pade, 4, 2, "Q_pade"), "Q_pade/(r^4 y^2) >= 0")

    # 5. R^2/(r C^2) >= R2_lo >= 1 and F bounds
    phi_bar = {(i, j): qmul(v, (1, j + 1)) for (i, j), v in X_bar.items()}
    A_bar = u2_minus({(0, 0): (1, 1)}, u2_times(P_hi, phi_bar))
    bx["A_bar_pos"] = prove_2d_iv(A_bar, "A_bar > 0", strict=True)
    bx["R2_ge_1"] = prove_2d_iv(u2_strip_ry(u2_minus(R2_lo, {(0, 0): (1, 1)}), 2, 1, "R2_lo-1"), "(R2_lo-1)/(r^2 y) >= 0")

    pX_hi = u2_times(P_hi, X_bar)
    A_m_pX = u2_minus(A_bar, pX_hi)
    A_p_pX = u2_plus(A_bar, pX_hi)
    Q_end_div = u2_strip_ry(u2_minus(u2_times(A_p_pX, A_p_pX), u2_times(X_bar, R2_lo)), 2, 1, "Q_end")
    Q_int = u2_minus(u2_smul(u2_times(P_hi, A_bar), (4, 1)), R2_lo)
    bx["R2_regime"] = prove_2d_r2_iv(A_m_pX, Q_end_div, Q_int, "R^2 >= R2_lo")

    bx["F_pos"] = prove_2d_iv(F_p, "F > 0", strict=True)
    bx["F_le_1"] = prove_2d_iv(u2_strip_ry(u2_minus({(0, 0): (1, 1)}, F_p), 2, 1, "1-F"), "(1-F)/(r^2 y) >= 0")
    bx["FR2_ge_1"] = prove_2d_iv(u2_strip_ry(u2_minus(u2_times(F_p, R2_lo), {(0, 0): (1, 1)}), 2, 1, "F*R2-1"), "(F*R2-1)/(r^2 y) >= 0")
    bx["F_ge_grc"] = prove_2d_iv(u2_minus(F_p, {(1, 0): qdiv(gamma, c_hi)}), "F - gamma*r/c_hi >= 0")

    # 6. Closed-form integrals & 1D/2D caps
    W_p = {(0, 0): (1, 1), (0, 1): (-1, 1)}
    int_R2 = u2_inty_01(R2_lo)
    two_WF = u2_smul(u2_times(W_p, F_p), (2, 1))
    two_yWF = u2_times(y_p, two_WF)
    pr_poly = u2_inty_01(two_WF)
    br_poly = u2_inty_01(two_yWF)
    Dr_p = u2_inty_y1(two_yWF)
    Pr_p = u2_inty_y1(two_WF)
    xi_tilde = u2_minus(Dr_p, u2_times(y_p, Pr_p))

    e1_integrand = u2_times(u2_times({(0, 2): (1, 1)}, W_p), u2_minus(F_p, {(1, 0): qdiv(gamma, c_hi)}))
    e1_int_poly = u2_inty_01(e1_integrand)

    phi_y1 = u2_at_y1(phi_bar)
    one_m_zphi = u1_minus([(1, 1)], u1_times(u1_smul(h_over_r, z_hi), phi_y1))
    bx["one_m_zphi"] = prove_1d_iv(one_m_zphi, "1 - z_hi*(h/r)*phi(r,1) >= 0")

    off_rel = u1_smul(
        u1_times(u1_times([(0, 1), (1, 1)], int_R2), u1_times(h_poly, one_m_zphi)),
        qdiv(qmul((4, 1), k_lo), qmul(j_hi, j_hi)),
    )
    half_m_off = u1_minus([(1, 2)], off_rel)
    bx["half_m_off"] = prove_1d_iv(half_m_off, "1/2 - off_rel >= 0")

    m_poly = u1_smul(u1_times([(0, 1), (1, 1)], u1_times(f_poly, int_R2)), qdiv((2, 1), qmul(j_hi, j_hi)))
    m1 = u1_at(m_poly, (1, 1))

    fh_over_r = u1_times(f_over_r, h_poly)
    fh2_over_r = u1_times(fh_over_r, h_poly)
    b1 = u1_at(br_poly, (1, 1))
    one_mr = [(1, 1), (-1, 1)]

    b_drop = u1_minus([b1], u1_times(fh2_over_r, br_poly))
    bx["H_star_mono"] = prove_1d_iv(u1_strip_1mr(b_drop, "b_drop"), "(b1 - fh2/r*br)/(1-r) >= 0")

    P1_cap = qparse(caps["P1_cap"], "P1_cap")
    P2_cap = qparse(caps["P2_cap"], "P2_cap")
    q1_cap = qparse(caps["q1_cap"], "q1_cap")
    L1_cap = qparse(caps["L1_cap"], "L1_cap")
    L2v_cap = qparse(caps["L2v_cap"], "L2v_cap")
    L2h_cap = qparse(caps["L2h_cap"], "L2h_cap")
    E1_cap = qparse(caps["E1_cap"], "E1_cap")
    drop_cap = qparse(caps["drop_cap"], "drop_cap")
    Y_cap = qparse(caps["Y_cap"], "Y_cap")
    tau_cap = qparse(caps["tau_cap"], "tau_cap")
    Vs_cap = qparse(caps["Vs_cap"], "Vs_cap")
    V_cap = qparse(caps["V_cap"], "V_cap")

    if (
        qcmp(P1_cap, (0, 1)) < 0 or qcmp(P2_cap, (0, 1)) < 0 or qcmp(q1_cap, (0, 1)) <= 0
        or qcmp(L1_cap, (0, 1)) < 0 or qcmp(L2h_cap, (0, 1)) < 0 or qcmp(L2v_cap, L2h_cap) < 0
        or qcmp(E1_cap, (0, 1)) < 0 or qcmp(drop_cap, (0, 1)) < 0
        or qcmp(Y_cap, (0, 1)) <= 0 or qcmp(tau_cap, (0, 1)) <= 0
        or qcmp(Vs_cap, (0, 1)) < 0 or qcmp(V_cap, (0, 1)) <= 0
    ):
        abort_v2("invalid cap sign/order")

    P_poly = u1_minus([m1], m_poly)
    P_poly = u1_minus(P_poly, u1_smul(u1_minus([(1, 1)], f_poly), (1, 2)))
    P_poly = u1_plus(P_poly, u1_times(half_m_off, u1_times(f_over_r, one_mr)))
    P_poly = u1_plus(P_poly, u1_smul(b_drop, qdiv(qmul(delta, delta), qmul((4, 1), gamma))))
    P_div = u1_strip_1mr(P_poly, "P(r)")
    bx["P1_cap"] = prove_1d_iv(u1_minus([P1_cap], P_div), "P1_cap - P/(1-r) >= 0")
    P_div_sq_1mr = u1_times(one_mr, u1_times(P_div, P_div))
    bx["P2_cap"] = prove_1d_either_iv(u1_smul(P_div, (-1, 1)), u1_minus([P2_cap], P_div_sq_1mr), "P2_cap either")
    if qcmp(qmul(q1_cap, q1_cap), qmul(qmul((2, 1), P2_cap), e_def)) < 0:
        abort_v2("q1_cap^2 < 2*P2_cap*e")

    one_mf = u1_minus([(1, 1)], f_poly)
    one_mf_div = u1_strip_1mr(one_mf, "1-f")
    L1_poly = u1_plus(u1_smul(one_mf_div, (1, 2)), u1_smul(f_over_r, beta))
    bx["L1_cap"] = prove_1d_iv(u1_minus([L1_cap], L1_poly), "L1_cap - L1 >= 0")

    one_mf_sq_div = u1_times(one_mf_div, one_mf)
    L2v_poly = u1_plus(
        u1_smul(one_mf_sq_div, (1, 4)),
        u1_times(u1_plus(u1_smul(one_mf, beta), u1_smul(f_poly, qmul(beta, beta))), f_over_r),
    )
    L2h_poly = u1_plus(
        u1_smul(one_mf_sq_div, (1, 4)),
        u1_times(u1_smul(one_mf, qmul(beta, (1, 2))), f_over_r),
    )
    bx["L2v_cap"] = prove_1d_iv(u1_minus([L2v_cap], L2v_poly), "L2v_cap - L2v >= 0")
    bx["L2h_cap"] = prove_1d_iv(u1_minus([L2h_cap], L2h_poly), "L2h_cap - L2h >= 0")

    h2 = u1_times(h_poly, h_poly)
    h3 = u1_times(h2, h_poly)
    h4 = u1_times(h2, h2)
    d3 = qmul(qmul(delta, delta), delta)
    d4 = qmul(d3, delta)
    E1_poly = u1_smul(u1_times(u1_times(f_over_r2, h3), e1_int_poly), qdiv(qmul(j_hi, d3), qmul((4, 1), gamma)))
    bx["E1_cap"] = prove_1d_iv(u1_minus([E1_cap], E1_poly), "E1_cap - E1 >= 0")

    drop_2d = u2_smul(
        u2_times(u2_lift_r(u1_times(f_over_r3, h4)), u2_times({(0, 2): (1, 1)}, Dr_p)),
        qdiv(qmul(d4, c_hi), qmul((4, 1), gamma)),
    )
    bx["drop_cap"] = prove_2d_iv(u2_minus({(0, 0): drop_cap}, drop_2d), "drop_cap - drop >= 0")

    h_red_sq = u1_times(h_over_r2, h_over_r2)
    f5_sq = u1_times(f_over_r5, f_over_r5)
    Y_check = u1_minus(u1_smul(h_red_sq, qmul(c_lo, Y_cap)), u1_smul(u1_times([(0, 1), (1, 1)], u1_times(f5_sq, one_mr)), (3, 1)))
    bx["Y_cap"] = prove_1d_iv(Y_check, "Y_cap hole loss >= 0")

    K_tau = qmul(tau_cap, (1, 3))
    D0 = h_red_sq
    D0_sq = u1_times(D0, D0)
    N0 = [(0, 1)] * 6 + f5_sq
    N0_sq_div_r3 = [(0, 1)] * 9 + u1_times(f5_sq, f5_sq)
    H_num = u1_plus(
        u1_minus(u1_smul(D0_sq, (8, 1)), u1_smul(u1_times(N0, D0), (9, 1))),
        u1_smul(u1_times(N0, N0), (2, 1)),
    )
    T_num = u1_smul(u1_times(one_mr, N0_sq_div_r3), (16, 1))
    tau_cA = u1_minus(u1_smul(H_num, K_tau), T_num)
    tau_cB = u1_minus(
        u1_smul(u1_times(one_mr, u1_minus(u1_smul(H_num, qmul((2, 1), K_tau)), T_num)), (16, 1)),
        u1_smul([(0, 1), (0, 1), (0, 1)] + D0_sq, qmul(K_tau, K_tau)),
    )
    bx["tau_cap"] = prove_1d_either_iv(tau_cA, tau_cB, "tau_cap traceless")

    # 7. Variance V(r) using exact reciprocal midpoint (1/j_lo + 1/j_hi) = (2/j_lo + 2/j_hi)/2
    inv_j_sum = qadd(qdiv((1, 1), j_lo), qdiv((1, 1), j_hi))
    mu_mid = u1_minus(
        u1_smul(u1_times(u1_times(f_poly, h_poly), pr_poly), inv_j_sum),
        u1_smul(u1_times(fh2_over_r, br_poly), delta),
    )
    diff_mu = u1_minus(mu_mid, [mu_star])
    bx["mu_mid_hi"] = prove_1d_iv(u1_minus([(1, 1)], diff_mu), "1 - (mu_mid - mu_star) >= 0")
    bx["mu_mid_lo"] = prove_1d_iv(u1_plus([(1, 1)], diff_mu), "1 + (mu_mid - mu_star) >= 0")
    fhp = u1_times(u1_times(f_poly, h_poly), pr_poly)
    bx["fhp_lo"] = prove_1d_iv(fhp, "f*h*p_r >= 0")
    bx["fhp_hi"] = prove_1d_iv(u1_minus([(1, 1)], fhp), "1 - f*h*p_r >= 0")

    v0_poly = u1_times(
        u1_times(u1_times(fh_over_r, fh_over_r), [(0, 1), (1, 1)]),
        u1_times(u1_times(pr_poly, pr_poly), [(1, 1), qneg(qdiv((4, 1), qmul(j_hi, j_hi)))]),
    )
    fh2_2d = u2_lift_r(fh2_over_r)
    xi_act = u2_smul(u2_times(fh2_2d, xi_tilde), delta)
    two_g0_xi = u2_smul(
        u2_times(
            fh2_2d,
            u2_plus(
                u2_minus(u2_smul(u2_times(u2_lift_r(pr_poly), y_p), (2, 1)), u2_smul(u2_lift_r(br_poly), (2, 1))),
                xi_tilde,
            ),
        ),
        delta,
    )
    gap_H = u2_minus({(0, 0): qmul((2, 1), mu_star)}, two_g0_xi)
    bx["gap_H_pos"] = prove_2d_iv(gap_H, "2*mu_star - 2*g0 - xi > 0", strict=True)
    H_2d = u2_times(xi_act, gap_H)
    if any(v[0] != 0 for v in u2_at_y1(H_2d)):
        abort_v2("H(r, 1) nonzero")
    neg_dH = u2_smul(u2_dy(H_2d), (-1, 1))
    bx["neg_dH_nonneg"] = prove_2d_iv(neg_dH, "-dH/dy >= 0")

    one_m_X = u2_minus({(0, 0): (1, 1)}, X_bar)
    rec_poly = u2_inty_01(u2_times(neg_dH, one_m_X))
    V_poly = u1_minus(u1_plus(v0_poly, u1_times(diff_mu, diff_mu)), rec_poly)
    V1 = u1_at(V_poly, (1, 1))
    V_div = u1_strip_1mr(u1_minus(V_poly, [V1]), "V - V1")
    bx["Vs_cap"] = prove_1d_iv(u1_minus([Vs_cap], V_div), "Vs_cap - (V-V1)/(1-r) >= 0")

    delta_mu = qsub(qdiv((1, 1), j_lo), qdiv((1, 1), j_hi))
    v_req = qadd(qadd(V1, qmul(Vs_cap, e_def)), qadd(qmul((2, 1), delta_mu), qmul(delta_mu, delta_mu)))
    if qcmp(V_cap, v_req) < 0:
        abort_v2("V_cap insufficient")

    # 8. Hausdorff Angular Moment Theorem on [0,1]^2
    u_2d = {(1, 0): (1, 1)}
    v_2d = {(0, 1): (1, 1)}
    u2_2d = {(2, 0): (1, 1)}
    one_2d = {(0, 0): (1, 1)}
    m2_2d = u2_plus(u2_2d, u2_times(u2_minus(one_2d, u2_2d), v_2d))
    c2_2d = u2_minus(u2_smul(m2_2d, (2, 1)), one_2d)

    t_lo = u2_plus(u_2d, u2_times(u2_minus(one_2d, u_2d), v_2d))
    m3_lo = u2_minus(u2_times(u2_plus(one_2d, u_2d), u2_times(t_lo, t_lo)), m2_2d)
    c3_lo = u2_minus(u2_smul(m3_lo, (4, 1)), u2_smul(u_2d, (3, 1)))

    t_hi = u2_minus(u_2d, u2_times(u2_plus(one_2d, u_2d), v_2d))
    m3_hi = u2_minus(m2_2d, u2_times(u2_minus(one_2d, u_2d), u2_times(t_hi, t_hi)))
    c3_hi = u2_minus(u2_smul(m3_hi, (4, 1)), u2_smul(u_2d, (3, 1)))

    c1_sq = u2_times(u_2d, u_2d)
    c2_sq = u2_times(c2_2d, c2_2d)
    haus_lo = u2_minus({(0, 0): M_star}, u2_minus(u2_plus(c2_sq, u2_times(c3_lo, c3_lo)), u2_smul(c1_sq, (5, 1))))
    haus_hi = u2_minus({(0, 0): M_star}, u2_minus(u2_plus(c2_sq, u2_times(c3_hi, c3_hi)), u2_smul(c1_sq, (5, 1))))
    bx["hausdorff_lo"] = prove_2d_iv(haus_lo, "Hausdorff lo >= 0", max_tot_dep=24)
    bx["hausdorff_hi"] = prove_2d_iv(haus_hi, "Hausdorff hi >= 0", max_tot_dep=24)

    # 9. Exact AM-GM linearization & final contradiction
    s1 = qparse(scales["s1"], "s1")
    s2 = qparse(scales["s2"], "s2")
    s3 = qparse(scales["s3"], "s3")
    s4 = qparse(scales["s4"], "s4")
    s5 = qparse(scales["s5"], "s5")
    for sv in (s1, s2, s3, s4, s5):
        if qcmp(sv, (0, 1)) <= 0:
            abort_v2("non-positive AM-GM scale")

    lam_rho = qadd(qmul(s1, (1, 2)), qdiv(qmul(s3, s4), qmul((8, 1), delta)))
    lam_B = qdiv(qmul(delta, s2), qmul((8, 1), gamma))
    if qcmp(lam_rho, qmul((2, 1), lam_B)) > 0:
        abort_v2("lam_rho > 2*lam_B")

    ev_coeff = qsub(
        qadd(qdiv(qsub(L2v_cap, L2h_cap), qmul((2, 1), s1)), qdiv((1, 1), qmul(qmul((4, 1), delta), s4))),
        qdiv((1, 1), qmul(qmul((8, 1), delta), s5)),
    )
    if qcmp(ev_coeff, (0, 1)) < 0:
        abort_v2("ev_coeff < 0")

    t_tau = qadd((4, 1), qadd(qdiv(tau_cap, qmul((2, 1), s3)), s3))
    C_const = qadd(qdiv(qmul(L2h_cap, e_def), qmul((2, 1), s1)), qmul(s1, (1, 2)))
    C_const = qadd(C_const, qdiv(qmul(delta, V_cap), qmul(qmul((8, 1), gamma), s2)))
    C_const = qadd(C_const, qmul(qdiv(s4, qmul((4, 1), delta)), t_tau))
    C_const = qadd(C_const, qdiv(e_def, qmul(qmul((8, 1), delta), s5)))
    C_const = qadd(C_const, qdiv(qmul(s5, Y_cap), qmul((8, 1), delta)))
    C_const = qadd(C_const, qmul(ev_coeff, e_def))

    T35_cap = qadd(C_const, qmul(qadd((5, 1), M_star), lam_B))
    rhs_total = qadd(qadd(qmul(P1_cap, e_def), q1_cap), qadd(qmul(L1_cap, e_def), qadd(E1_cap, qadd(drop_cap, T35_cap))))
    if qcmp(rhs_total, m1) >= 0:
        abort_v2("final contradiction failed: rhs_total >= m(1)")

    margin = qsub(m1, rhs_total)
    dt_ms = (time.monotonic_ns() - t0_ns) // 1000000
    total_boxes = sum(bx.values())
    print("VERIFY_V2_PASS")
    print("  certified_deficit   = " + str(e_def[0]) + "/" + str(e_def[1]))
    print("  certified_pl_upper  < " + str(pl_cert[0]) + "/" + str(pl_cert[1]))
    print("  margin_exact_gt_0   = " + str((margin[0] * 1000000) // margin[1]) + "e-6")
    print("  total_taylor_boxes  = " + str(total_boxes) + " across " + str(len(bx)) + " polynomial checks")
    print("  elapsed_ms          = " + str(dt_ms))


if __name__ == "__main__":
    main()
