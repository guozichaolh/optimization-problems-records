#!/usr/bin/env python3
"""
Independent, Algorithmically Orthogonal Pure-Python-3-Stdlib ZERO-FLOAT, ZERO-FRACTIONS,
ZERO-ASSERT Verifier V2 for Constant 70a (Reverse Brunn-Minkowski C_70 & Slicing L_sym).

Algorithmic stack (V2 — 0 shared non-main definitions with V1, `fractions` & `math` banned):
  - Raw integer pairs (num, den) + decimal 10^40 fixed-point arithmetic.
  - Symbolic 1D-collapse verification:
      * lin1, lin2, quad2: bivariate (u, w) substitution r = u(1+w), s = u/(1+w) all-nonneg.
      * cub2: elementary symmetric (u, y) SOS/discriminant 4*A*C - B^2 >= 0.
  - Independent symbolic construction of order-M atanh rational bounds.
  - Mobius-Descartes adaptive interval positivity on [0, 1]: maps [lo/den, hi/den] to z >= 0
    via x = (lo*z + hi)/(den*(z + 1)) and checks all transformed integer coefficients >= 0.
  - Stormer-Gauss 3-term pi + decimal 10^40 fixed-point binary-squaring exp.
"""
import hashlib
import json
from pathlib import Path
import sys


SOTA_C70_NUM = 1735731
SOTA_C70_DEN = 1000000
DEC_SCALE = 10 ** 40


class V2Failure(Exception):
    pass


def ensure(flag, detail):
    if not flag:
        raise V2Failure(detail)


def _reject_flt(txt):
    raise V2Failure(f"Float rejected: {txt}")


def _reject_nan(txt):
    raise V2Failure(f"Constant rejected: {txt}")


def _reject_dup(items):
    mp = {}
    for k, v in items:
        if k in mp:
            raise V2Failure(f"Duplicate key: {k}")
        mp[k] = v
    return mp


def read_json_exact(filepath):
    blob = Path(filepath).read_bytes()
    digest = hashlib.sha256(blob).hexdigest()
    data = json.loads(
        blob.decode("utf-8"),
        parse_float=_reject_flt,
        parse_constant=_reject_nan,
        object_pairs_hook=_reject_dup,
    )
    return data, digest


def igcd(x, y):
    x = abs(x)
    y = abs(y)
    while y:
        x, y = y, x % y
    return x


def ilcm(x, y):
    if x == 0 or y == 0:
        return 0
    return (abs(x) // igcd(x, y)) * abs(y)


# --- Raw integer-pair rational arithmetic (n, d) with d > 0 ---

def r_norm(n, d):
    ensure(d != 0, "Zero denominator")
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return (0, 1)
    g = igcd(n, d)
    return (n // g, d // g)


def r_parse(pair, tag):
    ensure(isinstance(pair, list) and len(pair) == 2, f"{tag}: need [n, d]")
    n, d = pair
    ensure(isinstance(n, int) and not isinstance(n, bool), f"{tag}: bad num")
    ensure(isinstance(d, int) and not isinstance(d, bool) and d > 0, f"{tag}: bad den")
    return r_norm(n, d)


def r_add(a, b):
    return r_norm(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def r_sub(a, b):
    return r_norm(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def r_mul(a, b):
    return r_norm(a[0] * b[0], a[1] * b[1])


def r_div(a, b):
    ensure(b[0] != 0, "Rational division by zero")
    return r_norm(a[0] * b[1], a[1] * b[0])


def r_lt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def r_gt(a, b):
    return a[0] * b[1] > b[0] * a[1]


def binom_int(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    acc = 1
    for i in range(1, k + 1):
        acc = (acc * (n - k + i)) // i
    return acc


# --- Bivariate integer polynomials ---

def b2_mul(p, q):
    out = {}
    for (a1, b1), v1 in p.items():
        if v1 == 0:
            continue
        for (a2, b2), v2 in q.items():
            if v2 != 0:
                key = (a1 + a2, b1 + b2)
                out[key] = out.get(key, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def b2_add(p, q, mult=1):
    out = dict(p)
    for k, v in q.items():
        nv = out.get(k, 0) + mult * v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def b2_pow(p, e):
    acc = {(0, 0): 1}
    cur = dict(p)
    while e > 0:
        if e & 1:
            acc = b2_mul(acc, cur)
        e >>= 1
        if e > 0:
            cur = b2_mul(cur, cur)
    return acc


def verify_family_orthogonal(kind, k):
    """Verify Cond (2) and Cond (1) orthogonally:
      - lin1/lin2/quad2 via (u, w) substitution r = u(1+w), s = u/(1+w)
      - cub2 via elementary symmetric (u, y) SOS discriminant 4AC >= B^2
    """
    if kind == "const":
        ensure(k == 0, "const k must be 0")
        return
    ensure(isinstance(k, int) and not isinstance(k, bool) and 1 <= k <= 8, f"bad k={k}")
    if kind == "lin1":
        m, q = k + 1, 1
    elif kind == "lin2":
        m, q = k + 2, 1
    elif kind == "quad2":
        m, q = 2 * k + 2, 2
    elif kind == "cub2":
        m, q = 3 * k + 2, 3
    else:
        raise V2Failure(f"Unknown kind: {kind}")

    # Cond (2): (a^2 f'(a))' >= 0
    e = m - k * q
    z2 = (m + 1 + q - (k + 1) * q) * e
    z1 = (m + 1 + q) * e + (m + 1 - (k + 1) * q) * m
    z0 = (m + 1) * m
    ensure(z2 >= 0 and z1 >= 0 and z0 > 0, f"Cond (2) failed for {kind}({k})")

    if kind in ("lin1", "lin2", "quad2"):
        # Direct (u, w) substitution r = u(1+w), s = u/(1+w)
        t = {(0, 0): 1, (0, 1): 1}
        uq = {(q, 0): 1}
        tq = b2_pow(t, q)
        Dr = b2_add(b2_mul(uq, tq), {(0, 0): 1})
        Ds = b2_add(uq, tq)
        Du = b2_add(uq, {(0, 0): 1})
        Drk = b2_pow(Dr, k)
        Dsk = b2_pow(Ds, k)
        Duk1 = b2_pow(Du, k + 1)
        lhs = b2_mul(b2_add(b2_mul(b2_pow(t, m + e), Dsk), Drk, -1), Duk1)
        ww2 = {(0, 1): 2, (0, 2): 1}
        fpu = {(q, 0): e, (0, 0): m}
        rhs = b2_mul(b2_mul(b2_mul(b2_pow(t, e - 1), ww2), fpu), b2_mul(Drk, Dsk))
        diff = b2_add(lhs, rhs, -1)
        for v in diff.values():
            ensure(v >= 0, f"(u,w) negative coeff {v} in {kind}({k})")
        return

    # cub2: symmetric variables (u, y) with r+s = u(2+y), rs = u^2
    e1 = {(1, 0): 2, (1, 1): 1}
    e2 = {(2, 0): 1}

    def get_sn(n):
        if n == 0:
            return {}
        if n == 1:
            return {(0, 0): 1}
        a, b = {}, {(0, 0): 1}
        for _ in range(2, n + 1):
            a, b = b, b2_add(b2_mul(e1, b), b2_mul(e2, a), -1)
        return b

    def get_pn(n):
        if n == 0:
            return {(0, 0): 2}
        if n == 1:
            return dict(e1)
        a, b = {(0, 0): 2}, dict(e1)
        for _ in range(2, n + 1):
            a, b = b, b2_add(b2_mul(e1, b), b2_mul(e2, a), -1)
        return b

    dd_num = {}
    for j in range(k + 1):
        cj = binom_int(k, j)
        a, b = m, q * j
        if a > b:
            dd_num = b2_add(dd_num, b2_mul({(2 * b, 0): cj}, get_sn(a - b)), 1)
        elif a < b:
            dd_num = b2_add(dd_num, b2_mul({(2 * a, 0): cj}, get_sn(b - a)), -1)
    pD = b2_add(b2_add({(2 * q, 0): 1}, get_pn(q)), {(0, 0): 1})
    pDk = b2_pow(pD, k)
    Duk1 = b2_pow({(q, 0): 1, (0, 0): 1}, k + 1)
    fpu = {(m - 1 + q, 0): e, (m - 1, 0): m}
    diff = b2_add(b2_mul(dd_num, Duk1), b2_mul(fpu, pDk), -1)
    negs = [(mon, v) for mon, v in diff.items() if v < 0]
    ensure(len(negs) == 1, f"cub2({k}) expected 1 negative monomial, got {len(negs)}")
    (i0, j0), v0 = negs[0]
    A = diff.get((i0 - q, j0), 0)
    B = -v0
    C = diff.get((i0 + q, j0), 0)
    ensure(A > 0 and C > 0 and 4 * A * C >= B * B, f"cub2({k}) SOS discriminant failed")


# --- Univariate integer-pair rational polynomials ---

def rp_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1][0] == 0:
        out.pop()
    return out


def rp_add(a, b, sign=1):
    n = max(len(a), len(b))
    out = [(0, 1)] * n
    for i in range(len(a)):
        out[i] = r_add(out[i], a[i])
    for i in range(len(b)):
        bv = (sign * b[i][0], b[i][1])
        out[i] = r_add(out[i], bv)
    return rp_trim(out)


def rp_mul(a, b):
    out = [(0, 1)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va[0] == 0:
            continue
        for j, vb in enumerate(b):
            if vb[0] != 0:
                out[i + j] = r_add(out[i + j], r_mul(va, vb))
    return rp_trim(out)


def rp_pow(a, e):
    acc = [(1, 1)]
    cur = list(a)
    while e > 0:
        if e & 1:
            acc = rp_mul(acc, cur)
        e >>= 1
        if e > 0:
            cur = rp_mul(cur, cur)
    return acc


def rp_scale(a, s):
    return rp_trim([r_mul(v, s) for v in a])


def rp_exact_div(a, b):
    a = list(rp_trim(a))
    b = rp_trim(b)
    db = len(b) - 1
    lb = b[-1]
    ensure(lb[0] != 0, "Zero poly divisor")
    if len(a) < len(b):
        ensure(all(v[0] == 0 for v in a), "Nonzero poly remainder")
        return [(0, 1)]
    q = [(0, 1)] * (len(a) - db)
    for i in range(len(a) - 1, db - 1, -1):
        coef = r_div(a[i], lb)
        q[i - db] = coef
        if coef[0] != 0:
            for j in range(db + 1):
                a[i - db + j] = r_sub(a[i - db + j], r_mul(coef, b[j]))
    ensure(all(v[0] == 0 for v in a), "Nonzero poly remainder")
    return rp_trim(q)


def rp_sq_var(p):
    out = [(0, 1)] * (2 * (len(p) - 1) + 1)
    for i, v in enumerate(p):
        out[2 * i] = v
    return rp_trim(out)


def rp_reverse(p, deg):
    ensure(deg >= len(p) - 1, "rp_reverse deg too small")
    out = [(0, 1)] * (deg + 1)
    for i, v in enumerate(p):
        out[deg - i] = v
    return rp_trim(out)


def rp_to_ints(p):
    L = 1
    for _, d in p:
        L = ilcm(L, d)
    return [n * (L // d) for n, d in p]


def build_surrogates_v2(M):
    ensure(isinstance(M, int) and not isinstance(M, bool) and 1 <= M <= 8, f"Bad M={M}")
    omt = [(1, 1), (-1, 1)]
    opt = [(1, 1), (1, 1)]
    tm1 = [(-1, 1), (1, 1)]
    omt2 = [(1, 1), (0, 1), (-1, 1)]

    nl_num = [(0, 1)]
    for m in range(M + 1):
        term = rp_mul(rp_pow(omt, 2 * m + 1), rp_pow(opt, 2 * (M - m)))
        nl_num = rp_add(nl_num, rp_scale(term, (2, 2 * m + 1)))
    el_den = rp_pow(opt, 2 * M + 1)
    el_num = rp_add(rp_mul(tm1, el_den), nl_num)
    rl_raw = rp_add(rp_mul(omt2, el_den), rp_mul([(0, 1), (0, 1), (2, 1)], nl_num), -1)
    rl_num = rp_exact_div(rl_raw, rp_pow(omt, 2))
    rl_den = rp_pow(opt, 2 * M + 3)

    lu_num = [(0, 1)]
    for m in range(M):
        term = rp_mul(rp_mul([(0, 1), (4, 1)], rp_pow(tm1, 2 * m + 1)), rp_pow(opt, 2 * (M - 1 - m)))
        lu_num = rp_add(lu_num, rp_scale(term, (2, 2 * m + 1)))
    lu_num = rp_add(lu_num, rp_scale(rp_pow(tm1, 2 * M + 1), (2, 2 * M + 1)))
    lu_den = rp_mul([(0, 1), (4, 1)], rp_pow(opt, 2 * M - 1))
    er_num = rp_add(rp_mul(tm1, lu_den), lu_num, -1)
    er_den = lu_den
    rr_raw = rp_add(rp_mul(omt2, lu_den), rp_mul([(0, 1), (0, 1), (2, 1)], lu_num))
    rr_num = rp_exact_div(rr_raw, rp_mul([(0, 1), (4, 1)], rp_pow(tm1, 2)))
    rr_den = rp_pow(opt, 2 * M + 1)
    return (rl_num, rl_den), (rr_num, rr_den), (el_num, el_den), (er_num, er_den)


# --- Mobius-Descartes Positivity Certification on [0, 1] (ZERO Bernstein code) ---

def mobius_descartes_coeffs(p, lo, hi, den):
    """Compute exact integer coefficients of M(z) = (den*(z+1))^d * p((lo*z + hi)/(den*(z+1))).
    As z ranges over [0, inf), x = (lo*z + hi)/(den*(z+1)) covers (lo/den, hi/den].
    If all coefficients of M(z) are >= 0, then p(x) >= 0 on [lo/den, hi/den] by Descartes!
    """
    d = len(p) - 1
    # Step 1: q(y) = den^d * p((hi + (lo - hi)*y) / den) where y = z/(z+1) in [0, 1)
    # Wait: even simpler! Direct homogeneous expansion:
    # M(z) = sum_{k=0}^d p[k] * (lo*z + hi)^k * (den*z + den)^{d-k}
    # Use shift + reverse trick:
    # First substitute x = (lo + w*t)/den with w = hi - lo, t = 1/(z+1) -> t in (0, 1]:
    #   c[k] = coeff of t^k in den^d * p((lo + w*t)/den)
    # Then M(z) = (z+1)^d * sum_{k=0}^d c[k] / (z+1)^k = sum_{k=0}^d c[k] * (z+1)^{d-k}!
    # Expand (z+1)^{d-k} via Horner/Taylor shift by +1 in z!
    w = hi - lo
    q = [0] * (d + 1)
    dp = 1
    for i in range(d, -1, -1):
        q[i] = p[i] * dp
        dp *= den
    for j in range(d):
        for i in range(d - 1, j - 1, -1):
            q[i] += q[i + 1] * lo
    # c[k] = q[k] * w^k
    c = [0] * (d + 1)
    wp = 1
    for k in range(d + 1):
        c[k] = q[k] * wp
        wp *= w
    # Reverse c so r[m] = c[d - m] is coeff of (z+1)^m
    r = [c[d - m] for m in range(d + 1)]
    # Synthetic shift r(z + 1) -> coefficients of z^m in M(z)!
    for j in range(d):
        for i in range(d - 1, j - 1, -1):
            r[i] += r[i + 1]
    return r


def horner_int_eval(p, num, den):
    d = len(p) - 1
    acc = p[d]
    dp = 1
    for i in range(d - 1, -1, -1):
        dp *= den
        acc = acc * num + p[i] * dp
    return acc


def prove_nonneg_mobius(rp_poly, tag, limit_nodes=2048):
    p = rp_to_ints(rp_trim(rp_poly))
    while len(p) > 1 and p[0] == 0:
        p.pop(0)
    ensure(p[0] >= 0, f"{tag}: negative at 0")
    while len(p) > 1 and sum(p) == 0:
        q = [0] * (len(p) - 1)
        q[0] = p[0]
        for i in range(1, len(q)):
            q[i] = p[i] + q[i - 1]
        p = q
    ensure(sum(p) >= 0, f"{tag}: negative at 1")

    stack = [(0, 1, 1)]
    nodes = 0
    while stack:
        lo, hi, den = stack.pop()
        mc = mobius_descartes_coeffs(p, lo, hi, den)
        if min(mc) >= 0:
            nodes += 1
            continue
        mid = lo + hi
        den2 = den * 2
        ensure(horner_int_eval(p, mid, den2) >= 0, f"{tag}: negative at {mid}/{den2}")
        ensure(nodes + len(stack) < limit_nodes, f"{tag}: Mobius-Descartes limit exceeded")
        stack.append((mid, hi * 2, den2))
        stack.append((lo * 2, mid, den2))
    return nodes, len(p) - 1


# --- Stormer-Gauss 3-term pi and 10^40 binary-squaring exp ---

def atan_dec(k, terms):
    """Return (lo, hi) integers scaled by DEC_SCALE = 10^40 for arctan(1/k)."""
    k2 = k * k
    cur = DEC_SCALE // k
    acc = 0
    for j in range(terms):
        t = cur // (2 * j + 1)
        if j & 1:
            acc -= t
        else:
            acc += t
        cur //= k2
    err = terms + cur + 10
    return acc - err, acc + err


def stormer_pi_dec():
    # pi = 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239)
    a_lo, a_hi = atan_dec(18, 24)
    b_lo, b_hi = atan_dec(57, 18)
    c_lo, c_hi = atan_dec(239, 14)
    return 48 * a_lo + 32 * b_lo - 20 * c_hi, 48 * a_hi + 32 * b_hi - 20 * c_lo


def exp_dec_bounds(num, den):
    """Return (lo, hi) integers scaled by DEC_SCALE = 10^40 for exp(num/den), |num/den| <= 1,
    via scaling by 2^-8 and 8 binary squarings."""
    ensure(abs(num) <= den, "exp_dec_bounds requires |x| <= 1")
    # x_small = num / (256 * den)
    den_s = den * 256
    # Taylor sum of exp(x_small) through k=24
    lo = DEC_SCALE
    hi = DEC_SCALE
    t_lo = DEC_SCALE
    t_hi = DEC_SCALE
    for k in range(1, 25):
        if num >= 0:
            t_lo = (t_lo * num) // (den_s * k)
            t_hi = (t_hi * num + den_s * k - 1) // (den_s * k)
            lo += t_lo
            hi += t_hi
        else:
            # Handle negative arg via abs and alternating
            an = -num
            t_lo_n = (t_lo * an) // (den_s * k)
            t_hi_n = (t_hi * an + den_s * k - 1) // (den_s * k)
            if k & 1:
                lo -= t_hi_n
                hi -= t_lo_n
            else:
                lo += t_lo_n
                hi += t_hi_n
            t_lo, t_hi = t_lo_n, t_hi_n
    # Remainder bound < 10^4 units of 10^-40 for |x_small| <= 1/256, k=24
    lo -= 10000
    hi += 10000
    ensure(lo > 0, "exp_dec_bounds nonpositive intermediate")
    for _ in range(8):
        lo = (lo * lo) // DEC_SCALE
        hi = (hi * hi + DEC_SCALE - 1) // DEC_SCALE
    return lo, hi


def verify_v2(filepath, quiet=False):
    cert, sha = read_json_exact(filepath)
    ensure(cert.get("schema") == "c70a_cub2_v1", "Bad schema")
    M_ord = cert["surrogate_order_M"]
    c_r = r_parse(cert["h_param_c"], "h_param_c")
    ensure(c_r[0] > 0, "c <= 0")

    tb = cert["target_bounds"]
    c70_r = r_parse(tb["C_70_upper"], "C_70_upper")
    lsym_r = r_parse(tb["L_sym_upper"], "L_sym_upper")
    ensure(r_lt(c70_r, (SOTA_C70_NUM, SOTA_C70_DEN)), "Does not beat SOTA C_70")

    basis = cert["basis_terms"]
    ensure(isinstance(basis, list) and len(basis) >= 1, "Empty basis")
    seen_fams = set()
    terms = []
    for idx, it in enumerate(basis):
        kd = it["kind"]
        kk = it["k"]
        pl = r_parse(it["pole"], f"pole[{idx}]")
        wt = r_parse(it["weight"], f"weight[{idx}]")
        ensure(wt[0] > 0, f"weight[{idx}] <= 0")
        if kd != "const":
            ensure(pl[0] > 0, f"pole[{idx}] <= 0")
        if (kd, kk) not in seen_fams:
            verify_family_orthogonal(kd, kk)
            seen_fams.add((kd, kk))
        terms.append((kd, kk, pl, wt))

    # Build P_f/Q_f and P_g/Q_g
    fac_f = {}
    fac_g = {}
    for kd, kk, pl, wt in terms:
        if kd == "const":
            continue
        q = 1 if kd in ("lin1", "lin2") else (2 if kd == "quad2" else 3)
        fac_f[(q, pl)] = max(fac_f.get((q, pl), 0), kk)
        fac_g[(q, pl)] = max(fac_g.get((q, pl), 0), kk + 1)

    def make_prod(fmap, skip=None, dec=0):
        res = [(1, 1)]
        for (q, pl), mult in sorted(fmap.items()):
            me = mult - dec if (q, pl) == skip else mult
            if me > 0:
                base = [pl] + [(0, 1)] * (q - 1) + [(1, 1)]
                res = rp_mul(res, rp_pow(base, me))
        return res

    Q_f = make_prod(fac_f)
    Q_g = make_prod(fac_g)
    P_f = [(0, 1)]
    P_g = [(0, 1)]
    for kd, kk, pl, wt in terms:
        if kd == "const":
            P_f = rp_add(P_f, rp_scale(Q_f, wt))
            P_g = rp_add(P_g, rp_scale(Q_g, wt))
        else:
            q = 1 if kd in ("lin1", "lin2") else (2 if kd == "quad2" else 3)
            m = (kk + 1) if kd == "lin1" else ((kk + 2) if kd == "lin2" else ((2 * kk + 2) if kd == "quad2" else (3 * kk + 2)))
            cf = make_prod(fac_f, (q, pl), kk)
            rm = [(0, 1)] * m + [wt]
            P_f = rp_add(P_f, rp_mul(rm, cf))
            cg = make_prod(fac_g, (q, pl), kk + 1)
            lg = [r_mul((m + 1, 1), pl)] + [(0, 1)] * (q - 1) + [(m + 1 - kk * q, 1)]
            P_g = rp_add(P_g, rp_mul(rp_mul(rm, lg), cg))

    (rl_n, rl_d), (rr_n, rr_d), (el_n, el_d), (er_n, er_d) = build_surrogates_v2(M_ord)

    Pg_t = rp_sq_var(P_g)
    Qg_t = rp_sq_var(Q_g)
    ct2 = [(0, 1), (0, 1), c_r]

    rhs_l = rp_add(rl_n, rp_mul(ct2, rl_d))
    op_l = rp_add(rp_mul(Pg_t, rp_pow(rl_d, 2)), rp_mul(Qg_t, rp_pow(rhs_l, 2)), -1)
    n_ol = prove_nonneg_mobius(op_l, "op_L")

    rhs_r = rp_add(rr_n, rp_mul(ct2, rr_d))
    op_r_raw = rp_add(rp_mul(Pg_t, rp_pow(rr_d, 2)), rp_mul(Qg_t, rp_pow(rhs_r, 2)), -1)
    deg_or = max(len(Pg_t) - 1 + 2 * (len(rr_d) - 1), len(Qg_t) - 1 + 2 * (len(rhs_r) - 1))
    n_or = prove_nonneg_mobius(rp_reverse(op_r_raw, deg_or), "op_R")

    ue = cert["upper_envelope"]
    C0 = r_parse(ue["C0"], "C0")
    C1 = r_parse(ue["C1"], "C1")
    C2 = r_parse(ue["C2"], "C2")
    C3 = r_parse(ue["C3"], "C3")
    ensure(C0[0] > 0 and C2[0] > 0 and C3[0] >= 0, "Bad envelope coeffs")
    qb = [r_add(r_sub(C0, C1), C2), r_sub(C1, r_mul((2, 1), C2)), C2]

    env_l = rp_add(rp_mul(rp_add(rp_mul(qb, el_d), rp_scale(el_n, C3)), Q_f), rp_mul(P_f, el_d), -1)
    n_el = prove_nonneg_mobius(env_l, "env_L")

    env_r_num = rp_add(rp_mul(qb, er_d), rp_scale(er_n, C3))
    env_r_raw = rp_add(rp_mul(env_r_num, Q_f), rp_mul(P_f, er_d), -1)
    deg_er = max(len(env_r_num) - 1 + len(Q_f) - 1, len(P_f) - 1 + len(er_d) - 1)
    n_er = prove_nonneg_mobius(rp_reverse(env_r_raw, deg_er), "env_R")

    eqe = cert["entropy_quadratic_envelope"]
    v0 = r_parse(eqe["v0"], "v0")
    j0 = r_parse(eqe["j0"], "j0")
    ensure(v0[0] > 0 and j0[0] > 0, "v0/j0 <= 0")
    B = r_sub(r_mul((2, 1), c_r), r_mul(C3, (1, 2)))
    Q2 = r_add(r_sub(r_mul((2, 1), C2), r_mul(r_mul((2, 1), c_r), C3)), r_mul(r_mul(C3, C3), (1, 4)))
    inv_3pv0 = r_div((1, 1), r_add((3, 1), v0))
    D = r_sub(B, inv_3pv0)
    disc = r_add(r_sub(r_mul(r_mul((4, 1), Q2), r_mul(j0, j0)), r_mul(r_mul((4, 1), D), r_mul(C0, j0))), r_mul(C0, C0))
    ensure(B[0] > 0 and Q2[0] > 0 and D[0] > 0, "B/Q2/D <= 0")
    ensure(r_gt(r_mul(D, D), Q2), "D^2 <= Q2")
    ensure(disc[0] < 0, "discriminant >= 0")

    pref_sq = r_mul((2, 1), r_add((1, 1), r_mul(v0, (1, 3))))
    shift = r_mul(r_mul(v0, (1, 2)), inv_3pv0)
    exp_arg = r_sub(j0, shift)
    _, exp_hi = exp_dec_bounds(exp_arg[0], exp_arg[1])
    # Check pref_sq * (exp_hi / DEC_SCALE)^2 < (c70_r)^2
    c70_sq = r_mul(c70_r, c70_r)
    lhs_c70 = pref_sq[0] * exp_hi * exp_hi * c70_sq[1]
    rhs_c70 = pref_sq[1] * DEC_SCALE * DEC_SCALE * c70_sq[0]
    ensure(lhs_c70 < rhs_c70, "C_70 target failed in V2")

    pi_lo, _ = stormer_pi_dec()
    e_lo, _ = exp_dec_bounds(1, 1)
    lsym_sq = r_mul(lsym_r, lsym_r)
    # Check pref_sq * (exp_hi/DEC)^2 / (4 * (pi_lo/DEC) * (e_lo/DEC)) < lsym_sq
    # <=> pref_sq[0] * exp_hi^2 * lsym_sq[1] < 4 * pref_sq[1] * pi_lo * e_lo * lsym_sq[0]
    lhs_lsym = pref_sq[0] * exp_hi * exp_hi * lsym_sq[1]
    rhs_lsym = 4 * pref_sq[1] * pi_lo * e_lo * lsym_sq[0]
    ensure(lhs_lsym < rhs_lsym, "L_sym target failed in V2")

    if not quiet:
        print("=== C_70a ZERO-FLOAT ZERO-FRACTIONS VERIFICATION V2 PASSED ===")
        print(f"  Certificate SHA-256:     {sha}")
        print(f"  Basis terms:             {len(terms)} ({len(seen_fams)} families orthogonally proven)")
        print(f"  Mobius-Descartes nodes:  op_L={n_ol[0]} (deg {n_ol[1]}), op_R={n_or[0]} (deg {n_or[1]}), env_L={n_el[0]} (deg {n_el[1]}), env_R={n_er[0]} (deg {n_er[1]})")
        print(f"  Target C_70 upper:       {c70_r[0]}/{c70_r[1]} < SOTA {SOTA_C70_NUM}/{SOTA_C70_DEN}")
        print(f"  Target L_sym upper:      {lsym_r[0]}/{lsym_r[1]}")
    return {
        "sha256": sha,
        "nodes": (n_ol[0], n_or[0], n_el[0], n_er[0]),
        "c70_r": c70_r,
        "lsym_r": lsym_r,
    }


def main():
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("certificates", "c70a_record.json")
    verify_v2(p, quiet=False)


if __name__ == "__main__":
    main()
