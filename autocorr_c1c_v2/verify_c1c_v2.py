#!/usr/bin/env python3
"""
Independent Algorithmically Orthogonal Pure-Python-3-Stdlib ZERO-FLOAT, ZERO-ASSERT,
ZERO-FRACTIONS Verifier V2 for Constant 1c (Barnard-Steinerberger Autocorrelation Upper Bound).

Bans: `fractions`, `math`, `cmath`, `decimal`, `numpy`, `scipy`, `mpmath`, float literals,
`/` (`ast.Div`), `assert`, `round()`, `float()`, `complex()`.

Algorithmic signature (V2 — orthogonal to V1):
  - Raw integer pairs `(num, den)` with `den > 0` (zero `fractions` import)
  - Stormer-Gauss 4-term arctan formula for pi
  - Angle-halving (x / 256) + 8 complex squarings for rigorous sin/cos intervals
  - Mobius-Descartes monomial sign-variation positivity on x = tan(theta/2)
  - Alternate-order box subdivision & ternary ell-splitting
"""
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys


SOTA_C1C_Q = (410739, 1000000)
KNOT_DEN = 10 ** 12
COEFF_SCALE = 10 ** 10
TRIG_SCALE = 10 ** 22
OUT_SCALE = 10 ** 18
PI_LO_Q = (3141592653589793238462643383279, 10 ** 30)
PI_HI_Q = (3141592653589793238462643383280, 10 ** 30)
CAP_BARRIER_Q = (105163, 100000)


class AuditV2Failure(Exception):
    pass


def req_v2(cond, reason):
    if not cond:
        raise AuditV2Failure(reason)


def ban_float_v2(tok):
    raise AuditV2Failure(f"Float disallowed: {tok}")


def ban_const_v2(tok):
    raise AuditV2Failure(f"Non-finite disallowed: {tok}")


def ban_dup_keys_v2(pairs):
    res = {}
    for k, v in pairs:
        if k in res:
            raise AuditV2Failure(f"Duplicate key: {k}")
        res[k] = v
    return res


def read_strict_json_v2(fpath):
    raw = Path(fpath).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=ban_float_v2,
        parse_constant=ban_const_v2,
        object_pairs_hook=ban_dup_keys_v2,
    )
    return data, digest


def igcd_v2(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def ilcm_v2(a, b):
    return 0 if (a == 0 or b == 0) else (abs(a) // igcd_v2(a, b)) * abs(b)


def isqrt_floor_v2(n):
    req_v2(n >= 0, "negative isqrt")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def q_norm(n, d):
    req_v2(d != 0, "zero denominator")
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return (0, 1)
    g = igcd_v2(n, d)
    return (n // g, d // g)


def q_parse(arr, tag):
    req_v2(isinstance(arr, list) and len(arr) == 2, f"{tag}: bad pair")
    a, b = arr
    req_v2(isinstance(a, int) and not isinstance(a, bool), f"{tag}: bad num")
    req_v2(isinstance(b, int) and not isinstance(b, bool) and b > 0, f"{tag}: bad den")
    return q_norm(a, b)


def q_add(x, y):
    return q_norm(x[0] * y[1] + y[0] * x[1], x[1] * y[1])


def q_sub(x, y):
    return q_norm(x[0] * y[1] - y[0] * x[1], x[1] * y[1])


def q_neg(x):
    return (-x[0], x[1])


def q_mul(x, y):
    return q_norm(x[0] * y[0], x[1] * y[1])


def q_div(x, y):
    req_v2(y[0] != 0, "q_div by zero")
    return q_norm(x[0] * y[1], x[1] * y[0])


def q_lt(x, y):
    return x[0] * y[1] < y[0] * x[1]


def q_le(x, y):
    return x[0] * y[1] <= y[0] * x[1]


def q_min(x, y):
    return x if q_le(x, y) else y


def q_max(x, y):
    return x if q_le(y, x) else y


def q_floor_int(x):
    return x[0] // x[1]


def q_ceil_int(x):
    return -((-x[0]) // x[1])


def q_floor_sc(x, sc=OUT_SCALE):
    return q_norm((x[0] * sc) // x[1], sc)


def q_ceil_sc(x, sc=OUT_SCALE):
    return q_norm(-((-x[0] * sc) // x[1]), sc)


def q_sqrt_up(x):
    req_v2(x[0] >= 0, "q_sqrt_up negative")
    m = (x[0] * OUT_SCALE * OUT_SCALE) // x[1]
    return q_norm(1 + isqrt_floor_v2(m), OUT_SCALE)


def binom_v2(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def stormer_pi_check_v2(w_q):
    # pi/4 = 44*atan(1/57) + 7*atan(1/239) - 12*atan(1/682) + 24*atan(1/12943)
    def atan_bounds(inv_x, pairs):
        # alternating series: even terms positive, odd terms negative
        # 2*pairs terms -> lower bound; 2*pairs+1 terms -> upper bound
        lo = (0, 1)
        xp = inv_x
        x2 = inv_x * inv_x
        for j in range(2 * pairs):
            t = (1, (2 * j + 1) * xp)
            lo = q_sub(lo, t) if (j & 1) else q_add(lo, t)
            xp *= x2
        hi = q_add(lo, (1, (4 * pairs + 1) * xp))
        return lo, hi

    a57_lo, a57_hi = atan_bounds(57, 10)
    a239_lo, a239_hi = atan_bounds(239, 8)
    a682_lo, a682_hi = atan_bounds(682, 7)
    a12943_lo, a12943_hi = atan_bounds(12943, 5)
    # 4 * (44*a57 + 7*a239 - 12*a682 + 24*a12943)
    pi_calc_lo = q_mul((4, 1), q_add(
        q_sub(q_add(q_mul((44, 1), a57_lo), q_mul((7, 1), a239_lo)), q_mul((12, 1), a682_hi)),
        q_mul((24, 1), a12943_lo),
    ))
    pi_calc_hi = q_mul((4, 1), q_add(
        q_sub(q_add(q_mul((44, 1), a57_hi), q_mul((7, 1), a239_hi)), q_mul((12, 1), a682_lo)),
        q_mul((24, 1), a12943_hi),
    ))
    req_v2(q_lt(PI_LO_Q, pi_calc_lo) and q_lt(pi_calc_hi, PI_HI_Q), "Stormer-Gauss pi check failed")
    L_lo = q_div(q_mul((2, 1), PI_LO_Q), w_q)
    L_hi = q_div(q_mul((2, 1), PI_HI_Q), w_q)
    req_v2(q_lt((139831, 100000), L_lo) and q_lt(L_hi, (139832, 100000)), "L outside (1.39831, 1.39832)")
    return L_lo, L_hi


@lru_cache(None)
def trig_squaring_v2(x_q):
    # Returns ((cos_lo, cos_hi), (sin_lo, sin_hi)) using angle halving x/256 + 8 complex squarings
    two_pi_lo = q_mul((2, 1), PI_LO_Q)
    q = q_div(x_q, two_pi_lo)
    k = q_floor_int(q_add(q, (1, 2)))
    y_q = q_sub(x_q, q_mul((k, 1), two_pi_lo))
    # Reduce by 256
    y0 = q_div(y_q, (256, 1))
    # Compute cos(y0), sin(y0) to degree 18/19 with exact remainder
    c_acc = (0, 1)
    s_acc = (0, 1)
    fact = 1
    yp = (1, 1)
    for j in range(20):
        if j > 0:
            fact *= j
            yp = q_mul(yp, y0)
        term = q_div(yp, (fact, 1))
        if (j & 1) == 0:
            c_acc = q_sub(c_acc, term) if ((j >> 1) & 1) else q_add(c_acc, term)
        else:
            s_acc = q_sub(s_acc, term) if ((j >> 1) & 1) else q_add(s_acc, term)
    # Remainder <= |y0|^20 / 20! (for |y0| < 0.02, |y0|^20/20! < 1e-52)
    fact20 = fact * 20
    yp20 = q_mul(yp, y0)
    rem0 = q_div((abs(yp20[0]), yp20[1]), (fact20, 1))
    # Scale to TRIG_SCALE integers
    c_i = q_floor_int(q_mul(c_acc, (TRIG_SCALE, 1)))
    s_i = q_floor_int(q_mul(s_acc, (TRIG_SCALE, 1)))
    err_i = 2 + q_ceil_int(q_mul(rem0, (TRIG_SCALE, 1)))
    # 8 squarings: (c + i s)^2 = (c^2 - s^2) + i (2 c s)
    # For |c|, |s| <= 1, |(c+dc)^2 - (s+ds)^2 - (c^2-s^2)| <= 2(|c|+|s|)e + 2 e^2 <= 3 e (since |c|+|s|<=sqrt(2))
    # Conservatively use e -> 3*e + 4 at each squaring (still < 3^8 * 10 ~ 65610 << 10^22)
    for _ in range(8):
        nc = (c_i * c_i - s_i * s_i) // TRIG_SCALE
        ns = (2 * c_i * s_i) // TRIG_SCALE
        err_i = 3 * err_i + 4
        c_i, s_i = nc, ns
    # Add k-reduction pi error: 2 * |k| * (PI_HI - PI_LO)
    pi_gap = q_sub(PI_HI_Q, PI_LO_Q)
    tot_err = q_add((err_i, TRIG_SCALE), q_mul((2 * abs(k), 1), pi_gap))
    c_q = (c_i, TRIG_SCALE)
    s_q = (s_i, TRIG_SCALE)
    c_iv = (q_floor_sc(q_sub(c_q, tot_err)), q_ceil_sc(q_add(c_q, tot_err)))
    s_iv = (q_floor_sc(q_sub(s_q, tot_err)), q_ceil_sc(q_add(s_q, tot_err)))
    return c_iv, s_iv


def mobius_transform_v2(poly, a_num, b_num, den):
    # Transform P(x) on [a_num/den, b_num/den] (or [a_num/den, inf) if b_num is None)
    # via x = (a_num + b_num*u) / (den*(1+u)) [finite] or x = a_num/den + u [infinite]
    # Multiply by den^n * (1+u)^n [finite] or den^n [infinite], returning monomial coeffs in u >= 0.
    n = len(poly) - 1
    if b_num is None:
        # P(a/den + u) * den^n = sum_{k=0}^n poly[k] * den^(n-k) * (a + den*u)^k
        out = [0] * (n + 1)
        den_p = [1] * (n + 1)
        for j in range(1, n + 1):
            den_p[j] = den_p[j - 1] * den
        a_p = [1] * (n + 1)
        for j in range(1, n + 1):
            a_p[j] = a_p[j - 1] * a_num
        for k, ck in enumerate(poly):
            if ck == 0:
                continue
            scale = ck * den_p[n - k]
            for j in range(k + 1):
                out[j] += scale * binom_v2(k, j) * a_p[k - j] * den_p[j]
        return out
    # Finite [a_num/den, b_num/den]: Horner in (a + b*u) and (den + den*u)
    out = [poly[-1]]
    for j in range(n - 1, -1, -1):
        m0 = len(out)
        # Multiply out by (a + b*u)
        nxt = [0] * (m0 + 1)
        for idx, v in enumerate(out):
            nxt[idx] += v * a_num
            nxt[idx + 1] += v * b_num
        if poly[j]:
            # Add poly[j] * den^m0 * (1 + u)^m0
            dm = poly[j] * (den ** m0)
            for idx in range(m0 + 1):
                nxt[idx] += dm * binom_v2(m0, idx)
        out = nxt
    return out


def descartes_certify_v2(poly, left_num, right_num, den, depth=0):
    coeffs = mobius_transform_v2(poly, left_num, right_num, den)
    if min(coeffs) >= 0:
        return 1
    req_v2(coeffs[0] >= 0 and coeffs[-1] >= 0 and depth < 36, f"Descartes failed at depth {depth}")
    if right_num is None:
        split = left_num + den
        return (
            descartes_certify_v2(poly, left_num, split, den, depth + 1)
            + descartes_certify_v2(poly, split, None, den, depth + 1)
        )
    mid = left_num + right_num
    return (
        descartes_certify_v2(poly, left_num * 2, mid, den * 2, depth + 1)
        + descartes_certify_v2(poly, mid, right_num * 2, den * 2, depth + 1)
    )


def trig_monomial_v2(C_int, S_int, sgn, negate=True):
    n = len(C_int) - 1
    out = [0] * (2 * n + 1)
    mult = -1 if negate else 1
    for j, co in enumerate(C_int):
        si = sgn * S_int[j - 1] if j else 0
        for h in range(2 * j + 1):
            v = mult * (co if (h & 1) == 0 else si) * (-1 if ((h >> 1) & 1) else 1) * binom_v2(2 * j, h)
            for i in range(n - j + 1):
                out[h + 2 * i] += v * binom_v2(n - j, i)
    return out


def run_audit_v2(cert_path, quiet=False):
    cert, sha = read_strict_json_v2(cert_path)
    req_v2(cert.get("schema") == "c1c_fejer28_v3", "Unexpected schema")

    m_q = q_parse(cert["m"], "m")
    w_q = q_parse(cert["w"], "w")
    u_q = q_parse(cert["u"], "u")
    delta_q = q_parse(cert["delta"], "delta")
    C_q = q_parse(cert["C"], "C")
    U_q = q_parse(cert["U"], "U")
    z_near = q_parse(cert["z_near"], "z_near")
    p_near = q_parse(cert["p_near"], "p_near")
    z_mid = q_parse(cert["z_mid"], "z_mid")
    p_mid = q_parse(cert["p_mid"], "p_mid")
    B_int = cert["B"]
    req_v2(isinstance(B_int, int) and not isinstance(B_int, bool) and 1 <= B_int <= 60, "bad B")
    req_v2(q_lt(m_q, SOTA_C1C_Q), f"m={m_q} fails to beat SOTA {SOTA_C1C_Q}")
    req_v2(q_lt(q_mul((16, 25), (216, 125)), q_mul(CAP_BARRIER_Q, CAP_BARRIER_Q)), "barrier cap check")
    L_lo, L_hi = stormer_pi_check_v2(w_q)

    @lru_cache(None)
    def mom_ub(j):
        wj = q_mul(w_q, (j, 1))
        _, (_, s_hi) = trig_squaring_v2(wj)
        two_m = q_mul((2, 1), m_q)
        val = q_add(q_sub((1, 1), two_m), q_div(q_mul(two_m, s_hi), wj))
        return q_ceil_sc(val)

    # 1. Kernel P checks
    k_den = cert["kernel_den"]
    k_num = cert["kernel_num"]
    req_v2(isinstance(k_den, int) and not isinstance(k_den, bool) and k_den > 0, "bad kernel_den")
    req_v2(isinstance(k_num, list) and 2 <= len(k_num) <= 45, "bad kernel_num")
    for v in k_num:
        req_v2(isinstance(v, int) and not isinstance(v, bool) and v >= 0, "bad kernel coeff")
    req_v2(sum(k_num) == k_den, "kernel sum != kernel_den")
    P_q = [q_norm(v, k_den) for v in k_num]
    p1_q = P_q[1]
    deg_P = len(k_num) - 1
    B_act = (0, 1)
    for j in range(1, deg_P + 1):
        jw = q_mul((j, 1), w_q)
        B_act = q_add(B_act, q_mul(P_q[j], q_mul(q_mul(jw, jw), (1, 2))))
    req_v2(q_le(B_act, (B_int, 1)), "Kernel B > B_int")
    req_v2(q_lt(mom_ub(1), delta_q) and q_lt(delta_q, q_mul(C_q, C_q)), "moment(1) < delta < C^2")
    req_v2(q_lt(q_add(u_q, q_mul(p1_q, C_q)), U_q), "u + p1*C < U")
    u_acc = P_q[0]
    for j in range(2, deg_P + 1):
        u_acc = q_add(u_acc, q_mul(P_q[j], q_sqrt_up(mom_ub(j))))
    req_v2(q_le(u_acc, u_q), "u bound failed")

    poly_P = trig_monomial_v2(k_num, [0] * deg_P, 1, negate=False)
    k_nodes = descartes_certify_v2(poly_P, 0, None, KNOT_DEN)
    for z_q, lo_q in [(z_near, p_near), (z_mid, p_mid)]:
        req_v2(q_lt((0, 1), z_q) and q_lt(z_q, q_mul(L_lo, (1, 2))) and q_lt((0, 1), lo_q), "bad window")
        ang_h = q_mul(q_mul(w_q, z_q), (1, 2))
        (c_lo, _), (_, s_hi) = trig_squaring_v2(ang_h)
        req_v2(q_lt((0, 1), c_lo), "cos(wz/2) <= 0")
        tan_hi = q_div(s_hi, c_lo)
        x_hi = q_ceil_int(q_mul(tan_hi, (KNOT_DEN, 1)))
        k_sh = [k_num[0] * lo_q[1] - lo_q[0] * k_den] + [v * lo_q[1] for v in k_num[1:]]
        k_nodes += descartes_certify_v2(trig_monomial_v2(k_sh, [0] * deg_P, 1, negate=False), 0, x_hi, KNOT_DEN)

    # 2. Global dispersion checks
    cap_q = (16, 100)
    tol_q = (1, 10 ** 6)
    req_v2(q_lt(q_div(q_mul(cap_q, U_q), q_mul((2, 1), m_q)), (8, 100)), "cap*U/(2m) >= 0.08")
    w08 = q_mul(w_q, (8, 100))
    req_v2(q_lt(q_mul(q_mul(w08, w08), (1, 20)), (1, 100)), "sin err >= 0.01")

    # 3. Minorants via Mobius-Descartes
    rec_map = {}
    d_map = {}
    m_nodes = 0
    for idx, row in enumerate(cert["minorants"]):
        C_int, S_int, h_int = row["cos"], row["sin"], row["h"]
        kind = row["kind"]
        r_4k = row["r_4k"]
        is_arc = kind == "arc"
        n = len(C_int) - 1
        req_v2(isinstance(r_4k, int) and not isinstance(r_4k, bool) and 40 <= r_4k <= 140 and kind in ("arc", "ann"), f"row[{idx}] bad r/kind")
        if not is_arc:
            req_v2(S_int == [], f"row[{idx}] ann sin non-empty")
        req_v2(1 <= n <= 56 and len(S_int) == (n if is_arc else 0) and isinstance(h_int, int) and not isinstance(h_int, bool) and h_int >= 0, f"row[{idx}] bad shape")
        req_v2(all(isinstance(t, int) and not isinstance(t, bool) for t in C_int + S_int + row["knots"]), f"row[{idx}] non-int")
        S_use = S_int if is_arc else [0] * n
        r_q = q_norm(r_4k, 4000)
        wr_q = q_mul(w_q, r_q)
        k_q = q_mul(q_mul(wr_q, wr_q), (1, 2))
        if is_arc:
            d_4k = row["d_4k"]
            req_v2(isinstance(d_4k, int) and not isinstance(d_4k, bool) and 1200 <= d_4k <= 1440, f"row[{idx}] bad d_4k")
            if r_4k in d_map:
                req_v2(d_map[r_4k] == d_4k, f"row[{idx}] inconsistent d_4k")
            else:
                d_map[r_4k] = d_4k
            _, cut = row["knots"]
            ang_d = q_mul(q_mul(w_q, q_norm(d_4k, 4000)), (1, 2))
            (cd_lo, _), (_, sd_hi) = trig_squaring_v2(ang_d)
            req_v2(cut > 0 and q_le(sd_hi, q_mul((cut, KNOT_DEN), cd_lo)), f"row[{idx}] arc cut")
            segs = [(1, 0, cut, 0), (1, cut, None, 1), (-1, 0, None, 0)]
        else:
            _, lo_k, hi_k = row["knots"]
            z_an = q_mul(q_mul(w_q, q_sub((3983, 10000), r_q)), (1, 2))
            (_, ca_hi), (sa_lo, _) = trig_squaring_v2(z_an)
            req_v2(0 < lo_k < hi_k and q_le(q_mul((hi_k, KNOT_DEN), ca_hi), sa_lo), f"row[{idx}] ann knots")
            req_v2(q_lt((1, 1), q_sub(L_lo, (3983, 10000))), "L - 0.3983 <= 1")
            segs = [(1, 0, lo_k, 0), (1, lo_k, hi_k, 2), (1, hi_k, None, 0)]
        (cr_lo, _), (_, sr_hi) = trig_squaring_v2(wr_q)
        for sgn, lf, rt, mode in segs:
            base = trig_monomial_v2(C_int, S_use, sgn, negate=True)
            for tent in (0, 1):
                t0 = (-tent * h_int, 1)
                t1 = (0, 1)
                t2 = q_mul((tent * h_int, 1), q_sub(q_div((2, 1), k_q), (1, 1)))
                if mode == 1:
                    t0 = q_add(t0, (COEFF_SCALE, 1))
                    t2 = q_add(t2, (COEFF_SCALE, 1))
                if mode == 2:
                    t1 = q_sub(t1, q_mul((2 * COEFF_SCALE, 1), sr_hi))
                    t2 = q_add(t2, q_mul((2 * COEFF_SCALE, 1), cr_lo))
                mul = ilcm_v2(ilcm_v2(t0[1], t1[1]), t2[1])
                poly = [v * mul for v in base]
                ts = [t0[0] * (mul // t0[1]), t1[0] * (mul // t1[1]), t2[0] * (mul // t2[1])]
                for i in range(n):
                    ci = binom_v2(n - 1, i)
                    for jt in range(3):
                        poly[2 * i + jt] += ts[jt] * ci
                m_nodes += descartes_certify_v2(poly, lf, rt, KNOT_DEN)
        norms = [q_sqrt_up(q_norm(x * x + y * y, COEFF_SCALE * COEFF_SCALE)) for x, y in zip(C_int[1:], S_use)]
        alpha_m = q_norm(C_int[0], COEFF_SCALE)
        for j in range(2, n + 1):
            alpha_m = q_sub(alpha_m, q_mul(norms[j - 1], q_sqrt_up(mom_ub(j))))
        rec_map.setdefault((kind, r_4k), []).append((q_floor_sc(alpha_m), q_norm(h_int, COEFF_SCALE), norms[0]))

    # 4. Contradiction box coverage (alternate order + ternary ell split)
    def bar_q(x):
        t = q_add((1, 1), q_mul(x, (1, 2)))
        return t if q_lt(t, CAP_BARRIER_Q) else CAP_BARRIER_Q

    def setup_v2(r_4k, glo, ghi, lam, h_q, s_q, dbl):
        r_q = q_norm(r_4k, 4000)
        wr_q = q_mul(w_q, r_q)
        k_q = q_mul(q_mul(wr_q, wr_q), (1, 2))
        b_q = q_sub(k_q, q_mul(q_mul(k_q, k_q), (1, 6)))
        (cr_lo, cr_hi), _ = trig_squaring_v2(wr_q)
        req_v2(q_lt((0, 1), b_q) and q_le(b_q, q_sub((1, 1), cr_hi)), f"b check r_4k={r_4k}")
        E_q = q_mul(q_mul((4, 3), m_q), r_q)
        j_q = q_sub(q_add(q_sub((1, 1), q_mul((2, 1), m_q)), E_q), q_div(delta_q, b_q))
        req_v2(q_lt((12, 100), j_q), f"j <= 0.12 r_4k={r_4k}")
        a0 = q_sub(u_q, ghi)
        r2 = q_mul(r_q, r_q)
        Br2 = q_mul((B_int, 1), r2)
        req_v2(q_lt((0, 1), a0) and q_le((0, 1), glo) and q_lt(glo, ghi) and q_lt(Br2, (1, 1)), "setup range")
        req_v2(q_lt(q_mul(p1_q, p1_q), q_div((1, 1), b_q)), "1/b <= p1^2")
        beta = q_div((B_int, 1), lam)
        req_v2(q_lt((0, 1), lam) and q_le(lam, (1, 1)) and q_le(beta, q_div((1, 1), q_mul((4, 1), r2))), "lam/beta")
        rh = q_add(r_q, q_mul(h_q, (1, 2)))
        near_lhs = q_mul((2, 1), q_mul(q_sub((1, 1), q_mul(beta, q_mul(h_q, h_q))), q_sub((1, 1), q_mul((B_int, 1), q_mul(rh, rh)))))
        req_v2(q_le((1, 1), near_lhs), "near failed")
        four_Br2 = q_mul((4, 1), Br2)
        if q_lt(h_q, q_mul((2, 1), r_q)):
            c_mid = q_sub((2, 1), q_div(q_mul(h_q, h_q), q_mul((2, 1), r2)))
            req_v2(q_le((1, 1), q_mul(c_mid, q_sub((1, 1), four_Br2))), "mid 1-term")
            req_v2(q_le(q_mul(q_mul(c_mid, (1, 2)), U_q), q_mul(q_add(a0, q_mul(lam, glo)), q_sub((1, 1), four_Br2))), "mid")
        if q_lt(h_q, s_q):
            Bs2 = q_mul((B_int, 1), q_mul(s_q, s_q))
            rs = q_add(r_q, q_mul(s_q, (1, 2)))
            rhs_d = q_mul(
                q_add(q_mul(a0, q_sub((2, 1), Bs2)), q_mul(q_mul(lam, glo), q_sub((1, 1), Bs2))),
                q_sub((1, 1), q_mul((B_int, 1), q_mul(rs, rs))),
            )
            req_v2(q_le(U_q, rhs_d), "disjoint")
        R_sh = q_sqrt_up(q_mul(r2, q_add((1, 1), q_div(ghi, q_mul(a0, q_sub((1, 1), Br2))))))
        far_d = q_sub(q_sub(L_lo, (1, 1)), q_mul((2, 1), R_sh))
        req_v2(q_lt(R_sh, s_q) and q_lt((0, 1), far_d) and q_le(far_d, q_mul(L_lo, (1, 2))), "R_sh")
        (_, cs_hi), _ = trig_squaring_v2(q_mul(w_q, q_sub(s_q, R_sh)))
        phi_s = q_sub((1, 1), cs_hi)
        req_v2(q_lt((0, 1), phi_s), "phi_s <= 0")
        (_, cf_hi), _ = trig_squaring_v2(q_mul(w_q, far_d))
        phi_fd = q_sub((1, 1), cf_hi)
        req_v2(q_le((1, 2), phi_fd), "far doubling")
        inv_fd = q_ceil_sc(q_div((1, 1), phi_fd))
        req_v2(q_lt(q_add(q_mul(q_mul((2, 1), E_q), CAP_BARRIER_Q), q_mul(delta_q, inv_fd)), q_mul(a0, a0)), "D0 >= a0")
        if dbl:
            req_v2(r_4k in d_map and ("ann", r_4k) in rec_map, "missing minorants")
            d_q = q_norm(d_map[r_4k], 4000)
            z_cut = q_add(d_q, r_q)
            R_dbl = q_sqrt_up(q_mul((2, 1), r2))
            req_v2(q_lt(q_sub(q_add(q_mul(L_hi, (1, 2)), r_q), d_q), q_sub(L_lo, (1, 1))), "rect 2L-dist")
            req_v2(q_lt(q_mul((3, 1), r_q), d_q), "d <= 3r")
            req_v2(q_lt(q_add(z_cut, R_sh), q_sub(L_lo, (1, 1))), "z_cut + R_sh")
            req_v2(q_lt(R_sh, z_near) and q_lt(R_sh, z_mid) and q_lt(R_dbl, d_q), "window rad")
            (_, cn_hi), _ = trig_squaring_v2(q_mul(w_q, q_sub(z_near, R_sh)))
            (_, cm_hi), _ = trig_squaring_v2(q_mul(w_q, q_sub(z_mid, R_sh)))
            (_, cfar_hi), _ = trig_squaring_v2(q_mul(w_q, q_sub(d_q, R_dbl)))
            phi_n = q_sub((1, 1), cn_hi)
            phi_m = q_sub((1, 1), cm_hi)
            phi_f = q_sub((1, 1), cfar_hi)
            req_v2(q_lt((0, 1), phi_n) and q_lt((0, 1), phi_m) and q_lt((0, 1), phi_f), "phi <= 0")
            a02 = q_mul(a0, a0)
            Ebar = q_mul(E_q, CAP_BARRIER_Q)
            req_v2(q_le(q_add(Ebar, q_div(delta_q, phi_s)), q_mul(a02, p_near)), "s_large 1")
            req_v2(q_le(q_add(Ebar, q_div(delta_q, phi_n)), q_mul(a02, p_mid)), "s_large 2")
            req_v2(q_le(q_add(Ebar, q_div(delta_q, phi_m)), q_add(q_mul((2, 1), Ebar), q_mul(delta_q, inv_fd))), "DI > D0")
            (cd_lo, _), _ = trig_squaring_v2(q_mul(w_q, d_q))
            req_v2(q_lt((0, 1), cd_lo) and q_lt(cd_lo, cr_lo), "cos_d / cos_r")
            w2 = q_mul(w_q, w_q)
            tm2 = q_mul(q_mul((2, 1), m_q), q_mul((2, 1), m_q))
            A_var = q_div(q_mul(cr_lo, w2), q_mul((6, 1), tm2))
            b0_var = q_div(q_mul(q_mul((3, 1), delta_q), w2), q_mul((2, 1), tm2))
            alpha_r = q_mul(A_var, (99, 100))
            eps_r = q_div(q_mul(b0_var, b0_var), q_mul((4, 100), A_var))
            return (k_q, b_q, E_q, j_q, lam, q_ceil_sc(q_div((1, 1), phi_m)), q_ceil_sc(q_div((1, 1), phi_f)), cr_lo, cd_lo, alpha_r, eps_r, inv_fd)
        else:
            req_v2(q_le(q_div(delta_q, phi_s), q_add(E_q, q_mul(delta_q, inv_fd))), "tail excess")
            return (k_q, b_q, E_q, j_q, lam, (0, 1), (0, 1), (0, 1), (0, 1), (0, 1), (0, 1), inv_fd)

    def eval_m_v2(rows, g1, c0, c1):
        best = (0, 1)
        ug1 = q_sub(u_q, g1)
        for am, hm, vm in rows:
            coef = q_sub(q_mul(p1_q, hm), vm)
            c_term = q_min(q_mul(coef, c0), q_mul(coef, c1))
            val = q_add(q_add(am, q_mul(hm, ug1)), c_term)
            if q_lt(best, val):
                best = val
        return best

    def rect_err_v2(k_q, b_q, alpha_r, eps_r, V, Q, S):
        shift = q_add(eps_r, q_div(q_mul(k_q, V), q_add(Q, V)))
        cQ = q_mul(cap_q, Q)
        if q_lt(q_sub(q_mul(alpha_r, q_mul(cQ, cQ)), shift), b_q):
            return None
        one_mb = q_sub((1, 1), b_q)
        H = q_add((1, 1), q_div(q_mul(q_mul((2, 1), one_mb), shift), b_q))
        rate = q_div(q_mul(q_mul(one_mb, alpha_r), q_mul(Q, Q)), b_q)
        t = q_max(q_div(H, q_mul((4, 1), rate)), q_mul(q_mul(S, S), (1, 4)))
        val = q_mul(t, q_sub(H, q_mul(q_mul((2, 1), rate), t)))
        return val if q_lt((0, 1), val) else (0, 1)

    def box_v2(r_4k, consts, g0, g1, c0, c1, dbl, depth=0):
        k_q, b_q, E_q, j_q, lam, ip_mid, ip_far, cr_lo, cd_lo, alpha_r, eps_r, inv_fd = consts
        r_q = q_norm(r_4k, 4000)
        zeta = q_sub(q_div((1, 1), b_q), q_mul(p1_q, p1_q))
        x = q_min(c1, q_max(c0, q_div(q_mul(u_q, p1_q), zeta)))
        base = q_add(
            q_sub(q_add(q_sub(j_q, q_mul(u_q, u_q)), q_mul(zeta, q_mul(x, x))), q_mul(q_mul((2, 1), q_mul(u_q, p1_q)), x)),
            q_mul(q_mul(q_sub((1, 1), lam), q_add(u_q, q_mul(p1_q, c0))), g0),
        )
        a = q_sub(q_add(u_q, q_mul(p1_q, c0)), g1)
        V = q_div(g1, q_sub((1, 1), q_mul((B_int, 1), q_mul(r_q, r_q))))
        G = q_div(bar_q(q_div(V, a)), a)
        omL = q_sub(q_sub((1, 1), u_q), q_mul(p1_q, c0))
        plain = q_sub(base, q_mul(omL, q_add(q_mul(q_mul((2, 1), E_q), G), q_div(q_mul(delta_q, inv_fd), a))))
        if q_lt(tol_q, plain):
            return plain, 1
        if dbl:
            ann = eval_m_v2(rec_map[("ann", r_4k)], g1, c0, c1)
            arc = eval_m_v2(rec_map[("arc", r_4k)], g1, c0, c1)
            big = q_div(q_sub(q_add(cd_lo, q_mul(q_sub(cr_lo, cd_lo), a)), c1), q_mul((2, 1), q_add((1, 1), cd_lo)))
            DI = q_add(q_mul(E_q, G), q_div(q_mul(delta_q, ip_mid), a))
            lmax = q_mul(q_add(U_q, V), (1, 2))
            if q_lt((0, 1), ann):
                lmax = q_min(lmax, q_div(q_sub(delta_q, q_mul(c0, c0)), q_mul((2, 1), ann)))
            if q_lt(lmax, (0, 1)):
                lmax = (0, 1)

            def split_ell_3(l0, l1, lev):
                gain = q_div(q_mul(q_mul((2, 1), l0), ann), b_q)
                pg = q_add(plain, gain)
                if q_lt(tol_q, pg):
                    return pg, 1
                Q = q_sub(a, l1)
                if q_lt((0, 1), Q):
                    D2 = q_add(q_mul(E_q, q_div(bar_q(q_div(V, Q)), Q)), q_div(q_mul(delta_q, ip_far), Q))
                    Dv = q_max(DI, D2)
                    if q_lt(Dv, a):
                        sm = rect_err_v2(k_q, b_q, alpha_r, eps_r, V, Q, arc)
                        lg = rect_err_v2(k_q, b_q, alpha_r, eps_r, V, Q, q_max(arc, big))
                        if sm is not None and lg is not None:
                            gap = q_sub(q_sub(q_add(base, gain), q_mul(omL, Dv)), q_mul((2, 1), q_add(sm, lg)))
                            if q_lt(tol_q, gap):
                                return gap, 1
                if lev == 0 or l0 == l1:
                    return None, 0
                d3 = q_mul(q_sub(l1, l0), (1, 3))
                m1 = q_add(l0, d3)
                m2 = q_add(m1, d3)
                r1, n1 = split_ell_3(l0, m1, lev - 1)
                if r1 is None:
                    return None, 0
                r2, n2 = split_ell_3(m1, m2, lev - 1)
                if r2 is None:
                    return None, 0
                r3, n3 = split_ell_3(m2, l1, lev - 1)
                if r3 is None:
                    return None, 0
                return q_min(r1, q_min(r2, r3)), n1 + n2 + n3

            mg, cnt = split_ell_3((0, 1), lmax, 5)
            if mg is not None:
                return mg, cnt
        req_v2(depth < 13, f"V2 box failed r_4k={r_4k}")
        if q_lt(q_sub(g1, g0), q_sub(c1, c0)):
            mid = q_mul(q_add(c0, c1), (1, 2))
            subs = [(g0, g1, c0, mid), (g0, g1, mid, c1)]
        else:
            mid = q_mul(q_add(g0, g1), (1, 2))
            subs = [(g0, mid, c0, c1), (mid, g1, c0, c1)]
        out = [box_v2(r_4k, consts, *bx, dbl, depth + 1) for bx in subs]
        return q_min(out[0][0], out[1][0]), out[0][1] + out[1][1]

    prev = 0
    last_r = 140
    tot_boxes = 0
    min_mg = (1, 1)
    last_j = (0, 1)
    for entry in cert["plan"]:
        req_v2(isinstance(entry, list) and len(entry) == 7, "bad PLAN row")
        req_v2(all(isinstance(x, int) and not isinstance(x, bool) for x in entry), "non-int PLAN")
        r_4k, lo, hi, lam_10k, h_4k, s_4k, dbl = entry
        req_v2(40 <= r_4k <= last_r <= 140 and prev == lo < hi and dbl in (0, 1), "bad PLAN order")
        prev = hi
        last_r = r_4k
        consts = setup_v2(r_4k, q_norm(lo, 1000), q_norm(hi, 1000), q_norm(lam_10k, 10000), q_norm(h_4k, 4000), q_norm(s_4k, 4000), bool(dbl))
        last_j = consts[3]
        row_min = (1, 1)
        for jg in range(lo, hi):
            mg, cnt = box_v2(r_4k, consts, q_norm(jg, 1000), q_norm(jg + 1, 1000), (0, 1), C_q, bool(dbl))
            if q_lt(mg, row_min):
                row_min = mg
            tot_boxes += cnt
        if q_lt(row_min, min_mg):
            min_mg = row_min
        if not quiet:
            print(f"  r={r_4k:3d}/4000 g=[{lo:3d},{hi:3d}] dbl={dbl} margin*1e9 >= {q_floor_int(q_mul(row_min, (10 ** 9, 1)))}")
    req_v2(q_lt(q_sub(U_q, last_j), q_norm(prev, 1000)), "Final g_hi < U - J(r_last)")
    req_v2(q_lt(tol_q, min_mg), "Final margin failed")
    if not quiet:
        print("=== C_1c ZERO-FLOAT VERIFICATION V2 (NO FRACTIONS) PASSED ===")
        print(f"  Certificate SHA-256: {sha}")
        print(f"  Kernel deg={deg_P}, Descartes nodes={k_nodes}, B <= {B_int}")
        print(f"  Minorants={len(cert['minorants'])}, Descartes nodes={m_nodes}, Subboxes={tot_boxes}")
        print(f"  Min certified margin*1e9 >= {q_floor_int(q_mul(min_mg, (10 ** 9, 1)))}")
        print(f"  Certified C_1c <= {m_q[0]}/{m_q[1]} < SOTA {SOTA_C1C_Q[0]}/{SOTA_C1C_Q[1]}")
    return {"sha256": sha, "m": m_q, "min_margin": min_mg, "subboxes": tot_boxes, "descartes_nodes": k_nodes + m_nodes}


def main():
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("certificates", "c1c_record_v2.json")
    run_audit_v2(p, quiet=False)


if __name__ == "__main__":
    main()
