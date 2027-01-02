#!/usr/bin/env python3
"""
Standalone Pure-Python-3-Stdlib ZERO-FLOAT, ZERO-ASSERT Verifier V1 for Constant 1c
(Barnard-Steinerberger Autocorrelation Constant Upper Bound).

Verifies an exact rational certificate (`c1c_record.json`) from first principles using ONLY
Python standard library exact integers and `fractions.Fraction` (0 float literals, 0 `/`,
0 `assert`, 0 `math`/`numpy`/`scipy` imports).

Algorithmic signature (V1):
  - `fractions.Fraction` exact arithmetic
  - Machin pi enclosure + Maclaurin trigonometric intervals
  - Exact integer Bernstein subdivision on x = tan(theta/2)
  - Binary branch-and-bound box coverage on (g, c, ell)
"""
from fractions import Fraction as F
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys


LIVE_SOTA_C1C = F(410739, 1000000)
D_KNOT = 10 ** 12
SCALE_C = 10 ** 10
T_PREC = 10 ** 18
PI0 = F(3141592653589793238462643383279, 10 ** 30)
PI_ERR = F(1, 10 ** 30)
BARRIER_CAP = F(105163, 100000)


class VerifyC1cV1Error(Exception):
    pass


def check_v1(ok, msg):
    if not ok:
        raise VerifyC1cV1Error(msg)


def reject_float_v1(s):
    raise VerifyC1cV1Error(f"Float literal forbidden: {s}")


def reject_const_v1(s):
    raise VerifyC1cV1Error(f"Constant forbidden: {s}")


def reject_dup_v1(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise VerifyC1cV1Error(f"Duplicate JSON key: {k}")
        out[k] = v
    return out


def load_json_v1(path):
    raw = Path(path).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    obj = json.loads(
        raw.decode("utf-8"),
        parse_float=reject_float_v1,
        parse_constant=reject_const_v1,
        object_pairs_hook=reject_dup_v1,
    )
    return obj, sha


def parse_rat_v1(pair, label):
    check_v1(isinstance(pair, list) and len(pair) == 2, f"{label}: need [num, den]")
    n, d = pair
    check_v1(isinstance(n, int) and not isinstance(n, bool), f"{label}: num not int")
    check_v1(isinstance(d, int) and not isinstance(d, bool) and d > 0, f"{label}: den not pos int")
    return F(n, d)


def gcd_v1(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def lcm_v1(a, b):
    return 0 if (a == 0 or b == 0) else (abs(a) // gcd_v1(a, b)) * abs(b)


def isqrt_v1(n):
    check_v1(n >= 0, "isqrt negative")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def comb_v1(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def fact_v1(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def inv_v1(x):
    check_v1(x != 0, "Division by zero")
    return F(x.denominator, x.numerator)


def div_v1(a, b):
    return a * inv_v1(b)


def floor_v1(x, sc=T_PREC):
    return F((x * sc).__floor__(), sc)


def ceil_v1(x, sc=T_PREC):
    return -floor_v1(-x, sc)


def sqrtup_v1(x):
    check_v1(x >= 0, "sqrtup negative")
    return F(1 + isqrt_v1((x * T_PREC * T_PREC).__floor__()), T_PREC)


def verify_pi_machin_v1(w_fr):
    def atan_inv(x, n):
        acc = F(0)
        xp = x
        x2 = x * x
        for j in range(n):
            term = F(1, (2 * j + 1) * xp)
            acc = (acc - term) if (j & 1) else (acc + term)
            xp *= x2
        return acc
    check_v1(PI0 < 16 * atan_inv(5, 26) - 4 * atan_inv(239, 27), "Machin pi lower bound failed")
    check_v1(PI0 + PI_ERR > 16 * atan_inv(5, 27) - 4 * atan_inv(239, 26), "Machin pi upper bound failed")
    L_lo = div_v1(2 * PI0, w_fr)
    L_hi = div_v1(2 * (PI0 + PI_ERR), w_fr)
    check_v1(F(139831, 100000) < L_lo < L_hi < F(139832, 100000), "L=2*pi/w outside (1.39831, 1.39832)")
    return L_lo, L_hi


@lru_cache(None)
def trig_maclaurin_v1(x, is_sin=False):
    q = div_v1(x, 2 * PI0)
    k = (q + F(1, 2)).__floor__()
    y = x - 2 * PI0 * k
    acc = F(0)
    for j in range(1 if is_sin else 0, 49, 2):
        term = (y ** j) * F(1, fact_v1(j))
        acc = (acc - term) if ((j >> 1) & 1) else (acc + term)
    err = (abs(y) ** 49) * F(1, fact_v1(49)) + 2 * abs(k) * PI_ERR
    return floor_v1(acc - err), ceil_v1(acc + err)


def homogenize_v1(f, left, right):
    n = len(f) - 1
    a, b = left, (right if right is not None else D_KNOT)
    c, d = D_KNOT, (D_KNOT if right is not None else 0)
    out = [f[-1]]
    for j in range(n - 1, -1, -1):
        m0 = len(out)
        out = [a * v + b * t for v, t in zip(out + [0], [0] + out)]
        if f[j]:
            for i in range(m0 + 1):
                out[i] += f[j] * comb_v1(m0, i) * (c ** (m0 - i)) * (d ** i)
    return out


def bernstein_v1(f, depth=0):
    if min(f) >= 0:
        return 1
    check_v1(f[0] >= 0 and f[-1] >= 0 and depth < 35, f"Bernstein failed at depth {depth}")
    n = len(f) - 1
    if depth == 0:
        f = [val * fact_v1(i) * fact_v1(n - i) for i, val in enumerate(f)]
    a, b = [], []
    for j in range(n, -1, -1):
        a.append(f[0] << j)
        b.append(f[-1] << j)
        f = [x + y for x, y in zip(f, f[1:])]
    return bernstein_v1(a, depth + 1) + bernstein_v1(b[::-1], depth + 1)


def trig_poly_v1(C_int, S_int, sign, negate=True):
    n = len(C_int) - 1
    out = [0] * (2 * n + 1)
    sgn_m = -1 if negate else 1
    for j, co in enumerate(C_int):
        si = sign * S_int[j - 1] if j else 0
        for h in range(2 * j + 1):
            v = sgn_m * (co if (h & 1) == 0 else si) * (-1 if ((h >> 1) & 1) else 1) * comb_v1(2 * j, h)
            for i in range(n - j + 1):
                out[h + 2 * i] += v * comb_v1(n - j, i)
    return out


def verify_certificate_v1(cert_path, quiet=False):
    cert, sha = load_json_v1(cert_path)
    check_v1(cert.get("schema") == "c1c_fejer28_v3", "Unexpected schema")

    m_fr = parse_rat_v1(cert["m"], "m")
    w_fr = parse_rat_v1(cert["w"], "w")
    u_fr = parse_rat_v1(cert["u"], "u")
    delta_fr = parse_rat_v1(cert["delta"], "delta")
    C_fr = parse_rat_v1(cert["C"], "C")
    U_fr = parse_rat_v1(cert["U"], "U")
    z_near = parse_rat_v1(cert["z_near"], "z_near")
    p_near = parse_rat_v1(cert["p_near"], "p_near")
    z_mid = parse_rat_v1(cert["z_mid"], "z_mid")
    p_mid = parse_rat_v1(cert["p_mid"], "p_mid")
    B_int = cert["B"]
    check_v1(isinstance(B_int, int) and not isinstance(B_int, bool) and 1 <= B_int <= 60, "bad B")
    check_v1(m_fr < LIVE_SOTA_C1C, f"m={m_fr} does not strictly beat SOTA {LIVE_SOTA_C1C}")
    check_v1((F(4, 5) ** 2) * (F(6, 5) ** 3) < BARRIER_CAP * BARRIER_CAP, "barrier cap check")
    L_lo, L_hi = verify_pi_machin_v1(w_fr)

    @lru_cache(None)
    def moment_ub(j):
        return ceil_v1(1 - 2 * m_fr + div_v1(2 * m_fr * trig_maclaurin_v1(w_fr * j, True)[1], w_fr * j))

    # 1. Verify positive-Fourier nonnegative cosine kernel P
    k_den = cert["kernel_den"]
    k_num = cert["kernel_num"]
    check_v1(isinstance(k_den, int) and not isinstance(k_den, bool) and k_den > 0, "bad kernel_den")
    check_v1(isinstance(k_num, list) and 2 <= len(k_num) <= 45, "bad kernel_num")
    for v in k_num:
        check_v1(isinstance(v, int) and not isinstance(v, bool) and v >= 0, "negative/non-int kernel coeff")
    check_v1(sum(k_num) == k_den, "kernel coeffs do not sum to kernel_den")
    P_fr = [F(v, k_den) for v in k_num]
    p_fr = P_fr[1]
    deg_P = len(k_num) - 1
    B_actual = sum(P_fr[j] * ((j * w_fr) ** 2) * F(1, 2) for j in range(1, deg_P + 1))
    check_v1(B_actual <= F(B_int, 1), f"Kernel B={B_actual} > {B_int}")
    check_v1(moment_ub(1) < delta_fr < C_fr * C_fr, "moment(1) < delta < C^2 failed")
    check_v1(u_fr + p_fr * C_fr < U_fr, "u + p*C < U failed")
    u_calc = P_fr[0] + sum(P_fr[j] * sqrtup_v1(moment_ub(j)) for j in range(2, deg_P + 1))
    check_v1(u_calc <= u_fr, "u bound failed")

    poly_P_pos = trig_poly_v1(k_num, [0] * deg_P, 1, negate=False)
    k_leaves = bernstein_v1(homogenize_v1(poly_P_pos, 0, None))
    for z_fr, low_fr in [(z_near, p_near), (z_mid, p_mid)]:
        check_v1(0 < z_fr < L_lo * F(1, 2) and low_fr > 0, "bad kernel window")
        ang_half = w_fr * z_fr * F(1, 2)
        c_lo, _ = trig_maclaurin_v1(ang_half, False)
        _, s_hi = trig_maclaurin_v1(ang_half, True)
        check_v1(c_lo > 0, "cos(w*z/2) <= 0")
        tan_hi = div_v1(s_hi, c_lo)
        x_hi = (tan_hi * D_KNOT).__ceil__()
        k_shifted = [k_num[0] * low_fr.denominator - low_fr.numerator * k_den] + [v * low_fr.denominator for v in k_num[1:]]
        poly_z = trig_poly_v1(k_shifted, [0] * deg_P, 1, negate=False)
        k_leaves += bernstein_v1(homogenize_v1(poly_z, 0, x_hi))

    # 2. Global phase-dispersion cap checks
    cap_fr = F(16, 100)
    target = F(1, 10 ** 6)
    check_v1(div_v1(cap_fr * U_fr, 2 * m_fr) < F(8, 100), "cap*U/(2m) >= 0.08")
    check_v1(((w_fr * F(8, 100)) ** 2) * F(1, 20) < F(1, 100), "sin-series error >= 0.01")

    # 3. Verify all trigonometric minorants
    records = {}
    arc_d_map = {}
    m_leaves = 0
    for idx, row in enumerate(cert["minorants"]):
        C_int, S_int, h_int = row["cos"], row["sin"], row["h"]
        kind = row["kind"]
        r_4k = row["r_4k"]
        arc = kind == "arc"
        n = len(C_int) - 1
        check_v1(isinstance(r_4k, int) and not isinstance(r_4k, bool) and 40 <= r_4k <= 140 and kind in ("arc", "ann"), f"row[{idx}] bad r_4k/kind")
        if not arc:
            check_v1(S_int == [], f"row[{idx}] ann must have empty sin")
        check_v1(1 <= n <= 56 and len(S_int) == (n if arc else 0) and isinstance(h_int, int) and not isinstance(h_int, bool) and h_int >= 0, f"row[{idx}] bad shape")
        check_v1(all(isinstance(t, int) and not isinstance(t, bool) for t in C_int + S_int + row["knots"]), f"row[{idx}] non-int")
        S_use = S_int if arc else [0] * n
        r_fr = F(r_4k, 4000)
        k_fr = ((w_fr * r_fr) ** 2) * F(1, 2)
        if arc:
            d_4k = row["d_4k"]
            check_v1(isinstance(d_4k, int) and not isinstance(d_4k, bool) and 1200 <= d_4k <= 1440, f"row[{idx}] bad d_4k")
            d_fr = F(d_4k, 4000)
            if r_4k in arc_d_map:
                check_v1(arc_d_map[r_4k] == d_4k, f"row[{idx}] inconsistent d_4k for r_4k={r_4k}")
            else:
                arc_d_map[r_4k] = d_4k
            _, cut = row["knots"]
            ang_d = w_fr * d_fr * F(1, 2)
            check_v1(cut > 0 and F(cut, D_KNOT) * trig_maclaurin_v1(ang_d)[0] >= trig_maclaurin_v1(ang_d, True)[1], f"row[{idx}] arc cut")
            intervals = [(1, 0, cut, 0), (1, cut, None, 1), (-1, 0, None, 0)]
        else:
            _, lo, hi = row["knots"]
            z_an = w_fr * (F(3983, 10000) - r_fr) * F(1, 2)
            check_v1(0 < lo < hi and F(hi, D_KNOT) * trig_maclaurin_v1(z_an)[1] <= trig_maclaurin_v1(z_an, True)[0], f"row[{idx}] ann knots")
            check_v1(L_lo - F(3983, 10000) > F(1, 1), "L - 0.3983 <= 1")
            intervals = [(1, 0, lo, 0), (1, lo, hi, 2), (1, hi, None, 0)]
        for sign, left, right, mode in intervals:
            base = trig_poly_v1(C_int, S_use, sign, negate=True)
            for tent in (0, 1):
                t0 = F(-tent * h_int)
                t1 = F(0)
                t2 = tent * h_int * (div_v1(F(2), k_fr) - 1)
                if mode == 1:
                    t0 += SCALE_C
                    t2 += SCALE_C
                if mode == 2:
                    t1 -= 2 * SCALE_C * trig_maclaurin_v1(w_fr * r_fr, True)[1]
                    t2 += 2 * SCALE_C * trig_maclaurin_v1(w_fr * r_fr)[0]
                mul = lcm_v1(lcm_v1(t0.denominator, t1.denominator), t2.denominator)
                poly = [v * mul for v in base]
                ts_int = [(t0 * mul).numerator, (t1 * mul).numerator, (t2 * mul).numerator]
                for i in range(n):
                    ci = comb_v1(n - 1, i)
                    for j_t in range(3):
                        poly[2 * i + j_t] += ts_int[j_t] * ci
                m_leaves += bernstein_v1(homogenize_v1(poly, left, right))
        norm = [sqrtup_v1(F(x * x + y * y, SCALE_C * SCALE_C)) for x, y in zip(C_int[1:], S_use)]
        alpha_m = F(C_int[0], SCALE_C) - sum(norm[j - 1] * sqrtup_v1(moment_ub(j)) for j in range(2, n + 1))
        records.setdefault((kind, r_4k), []).append((floor_v1(alpha_m), F(h_int, SCALE_C), norm[0]))

    # 4. Contradiction box coverage over PLAN
    def barrier(x):
        return (1 + x * F(1, 2)) if (1 + x * F(1, 2)) < BARRIER_CAP else BARRIER_CAP

    def setup_row(r_4k, glo, ghi, lam, h_fr, s_fr, doubled):
        r_fr = F(r_4k, 4000)
        k_fr = ((w_fr * r_fr) ** 2) * F(1, 2)
        b_fr = k_fr - k_fr * k_fr * F(1, 6)
        cos_r_lo, cos_r_hi = trig_maclaurin_v1(w_fr * r_fr)
        check_v1(0 < b_fr <= 1 - cos_r_hi, f"b > 1-cos(wr) at r_4k={r_4k}")
        E_fr = 4 * m_fr * r_fr * F(1, 3)
        j_fr = 1 - 2 * m_fr + E_fr - div_v1(delta_fr, b_fr)
        check_v1(j_fr > F(12, 100), f"j <= 0.12 at r_4k={r_4k}")
        a0 = u_fr - ghi
        check_v1(a0 > 0 and 0 <= glo < ghi and B_int * r_fr * r_fr < 1, "bad setup range")
        check_v1(inv_v1(b_fr) > p_fr * p_fr, "1/b <= p1^2")
        # Local envelope |z| <= s_fr
        beta = div_v1(F(B_int), lam)
        check_v1(0 < lam <= 1 and beta <= inv_v1(4 * r_fr * r_fr), "bad lam/beta")
        check_v1(2 * (1 - beta * h_fr * h_fr) * (1 - B_int * ((r_fr + h_fr * F(1, 2)) ** 2)) >= 1, "near failed")
        if h_fr < 2 * r_fr:
            c_mid = 2 - div_v1(h_fr * h_fr, 2 * r_fr * r_fr)
            check_v1(c_mid * (1 - 4 * B_int * r_fr * r_fr) >= 1, "mid single-term failed")
            check_v1(c_mid * F(1, 2) * U_fr <= (a0 + lam * glo) * (1 - 4 * B_int * r_fr * r_fr), "mid failed")
        if h_fr < s_fr:
            check_v1(U_fr <= (a0 * (2 - B_int * s_fr * s_fr) + lam * glo * (1 - B_int * s_fr * s_fr)) * (1 - B_int * ((r_fr + s_fr * F(1, 2)) ** 2)), "disjoint failed")
        # Short-circle transfer radius R_short
        R_short = sqrtup_v1(r_fr * r_fr * (1 + div_v1(ghi, a0 * (1 - B_int * r_fr * r_fr))))
        far_dist = L_lo - 1 - 2 * R_short
        check_v1(s_fr > R_short and 0 < far_dist <= L_lo * F(1, 2), "R_short range failed")
        phi_s_lo = 1 - trig_maclaurin_v1(w_fr * (s_fr - R_short))[1]
        check_v1(phi_s_lo > 0, "phi_s_lo <= 0")
        phi_far_dbl_lo = 1 - trig_maclaurin_v1(w_fr * far_dist)[1]
        check_v1(phi_far_dbl_lo >= F(1, 2), "far doubling excess check failed")
        inv_far_dbl = ceil_v1(inv_v1(phi_far_dbl_lo))
        check_v1(2 * E_fr * BARRIER_CAP + delta_fr * inv_far_dbl < a0 * a0, "D0 >= a0 failed")
        if doubled:
            check_v1(r_4k in arc_d_map and ("ann", r_4k) in records, f"missing minorants for r_4k={r_4k}")
            d_fr = F(arc_d_map[r_4k], 4000)
            z_cut = d_fr + r_fr
            R_dbl = sqrtup_v1(2 * r_fr * r_fr)
            check_v1(L_hi * F(1, 2) + r_fr - d_fr < L_lo - 1, "rectangle 2L-dist <= 1")
            check_v1(d_fr > 3 * r_fr, "unwrapped phase diff >= L/2")
            check_v1(z_cut + R_short < L_lo - 1, "z_cut + R_short >= L - 1")
            check_v1(z_near > R_short and z_mid > R_short and d_fr > R_dbl, "window radius check failed")
            phi_near_lo = 1 - trig_maclaurin_v1(w_fr * (z_near - R_short))[1]
            phi_mid_lo = 1 - trig_maclaurin_v1(w_fr * (z_mid - R_short))[1]
            phi_far_lo = 1 - trig_maclaurin_v1(w_fr * (d_fr - R_dbl))[1]
            check_v1(phi_near_lo > 0 and phi_mid_lo > 0 and phi_far_lo > 0, "phi window <= 0")
            check_v1(E_fr * BARRIER_CAP + div_v1(delta_fr, phi_s_lo) <= a0 * a0 * p_near, "s_large 1 failed")
            check_v1(E_fr * BARRIER_CAP + div_v1(delta_fr, phi_near_lo) <= a0 * a0 * p_mid, "s_large 2 failed")
            check_v1(E_fr * BARRIER_CAP + div_v1(delta_fr, phi_mid_lo) <= 2 * E_fr * BARRIER_CAP + delta_fr * inv_far_dbl, "DI > D0")
            cos_d_lo = trig_maclaurin_v1(w_fr * d_fr)[0]
            check_v1(cos_d_lo > 0 and cos_r_lo > cos_d_lo, "cos(wd) / cos(wr) check failed")
            A_var = div_v1(cos_r_lo * w_fr * w_fr, 6 * ((2 * m_fr) ** 2))
            b0_var = div_v1(3 * delta_fr * w_fr * w_fr, 2 * ((2 * m_fr) ** 2))
            alpha_r = A_var * F(99, 100)
            eps_r = div_v1(b0_var * b0_var, F(4, 100) * A_var)
            inv_phi_mid = ceil_v1(inv_v1(phi_mid_lo))
            inv_phi_far = ceil_v1(inv_v1(phi_far_lo))
            return (k_fr, b_fr, E_fr, j_fr, lam, inv_phi_mid, inv_phi_far, cos_r_lo, cos_d_lo, alpha_r, eps_r, inv_far_dbl)
        else:
            check_v1(div_v1(delta_fr, phi_s_lo) <= E_fr + delta_fr * inv_far_dbl, "tail excess check failed")
            return (k_fr, b_fr, E_fr, j_fr, lam, F(0), F(0), F(0), F(0), F(0), F(0), inv_far_dbl)

    def eval_min(rows, g1, c0, c1):
        best = F(0)
        for a_m, h_m, v_m in rows:
            val = a_m + h_m * (u_fr - g1) + min((p_fr * h_m - v_m) * c0, (p_fr * h_m - v_m) * c1)
            if val > best:
                best = val
        return best

    def arc_err(k_fr, b_fr, alpha_r, eps_r, V, Q, S):
        shift = eps_r + div_v1(k_fr * V, Q + V)
        if alpha_r * ((cap_fr * Q) ** 2) - shift < b_fr:
            return None
        H = 1 + div_v1(2 * (1 - b_fr) * shift, b_fr)
        rate = div_v1((1 - b_fr) * alpha_r * Q * Q, b_fr)
        t = max(div_v1(H, 4 * rate), S * S * F(1, 4))
        val = t * (H - 2 * rate * t)
        return val if val > 0 else F(0)

    def run_box(r_4k, consts, g0, g1, c0, c1, doubled, depth=0):
        k_fr, b_fr, E_fr, j_fr, lam, inv_phi_mid, inv_phi_far, cos_r_lo, cos_d_lo, alpha_r, eps_r, inv_far_dbl = consts
        r_fr = F(r_4k, 4000)
        zeta = inv_v1(b_fr) - p_fr * p_fr
        x = min(c1, max(c0, div_v1(u_fr * p_fr, zeta)))
        base = j_fr - u_fr * u_fr + zeta * x * x - 2 * u_fr * p_fr * x + (1 - lam) * (u_fr + p_fr * c0) * g0
        a = u_fr + p_fr * c0 - g1
        V = div_v1(g1, 1 - B_int * r_fr * r_fr)
        G = div_v1(barrier(div_v1(V, a)), a)
        one_minus_L = 1 - u_fr - p_fr * c0
        plain = base - one_minus_L * (2 * E_fr * G + div_v1(delta_fr * inv_far_dbl, a))
        if plain > target:
            return plain, 1
        if doubled:
            ann = eval_min(records[("ann", r_4k)], g1, c0, c1)
            arc = eval_min(records[("arc", r_4k)], g1, c0, c1)
            big = div_v1(cos_d_lo + (cos_r_lo - cos_d_lo) * a - c1, 2 * (1 + cos_d_lo))
            DI = E_fr * G + div_v1(delta_fr * inv_phi_mid, a)
            lmax = (U_fr + V) * F(1, 2)
            if ann > 0:
                lmax = min(lmax, div_v1(delta_fr - c0 * c0, 2 * ann))
            if lmax < 0:
                lmax = F(0)

            def split_l(l0, l1, lev):
                gain = div_v1(2 * l0 * ann, b_fr)
                if plain + gain > target:
                    return plain + gain, 1
                Q = a - l1
                if Q > 0:
                    D_val = max(DI, E_fr * div_v1(barrier(div_v1(V, Q)), Q) + div_v1(delta_fr * inv_phi_far, Q))
                    if D_val < a:
                        sm = arc_err(k_fr, b_fr, alpha_r, eps_r, V, Q, arc)
                        lg = arc_err(k_fr, b_fr, alpha_r, eps_r, V, Q, max(arc, big))
                        if sm is not None and lg is not None:
                            gap = base + gain - one_minus_L * D_val - 2 * (sm + lg)
                            if gap > target:
                                return gap, 1
                if lev == 0 or l1 == l0:
                    return None, 0
                mid = (l0 + l1) * F(1, 2)
                lx, ln = split_l(l0, mid, lev - 1)
                if lx is None:
                    return None, 0
                ry, rn = split_l(mid, l1, lev - 1)
                if ry is None:
                    return None, 0
                return min(lx, ry), ln + rn

            mg, cnt = split_l(F(0), lmax, 7)
            if mg is not None:
                return mg, cnt
        check_v1(depth < 13, f"Box not certified r_4k={r_4k} g=[{g0},{g1}] c=[{c0},{c1}]")
        if g1 - g0 >= (c1 - c0) * F(1, 2):
            t = (g1 + g0) * F(1, 2)
            subs = [(g0, t, c0, c1), (t, g1, c0, c1)]
        else:
            t = (c1 + c0) * F(1, 2)
            subs = [(g0, g1, c0, t), (g0, g1, t, c1)]
        res = [run_box(r_4k, consts, *bx, doubled, depth + 1) for bx in subs]
        return min(z[0] for z in res), sum(z[1] for z in res)

    prev = 0
    last_r = 140
    tot_boxes = 0
    min_margin = F(1)
    last_j = F(0)
    for entry in cert["plan"]:
        check_v1(isinstance(entry, list) and len(entry) == 7, "bad PLAN row length")
        check_v1(all(isinstance(x, int) and not isinstance(x, bool) for x in entry), "non-int PLAN row")
        r_4k, lo, hi, lam_10k, h_4k, s_4k, dbl = entry
        check_v1(40 <= r_4k <= last_r <= 140 and prev == lo < hi and dbl in (0, 1), "bad PLAN monotonicity")
        prev = hi
        last_r = r_4k
        consts = setup_row(r_4k, F(lo, 1000), F(hi, 1000), F(lam_10k, 10000), F(h_4k, 4000), F(s_4k, 4000), bool(dbl))
        last_j = consts[3]
        row_min = F(1)
        for j_g in range(lo, hi):
            mg, cnt = run_box(r_4k, consts, F(j_g, 1000), F(j_g + 1, 1000), F(0), C_fr, bool(dbl))
            if mg < row_min:
                row_min = mg
            tot_boxes += cnt
        if row_min < min_margin:
            min_margin = row_min
        if not quiet:
            print(f"  r={r_4k:3d}/4000 g=[{lo:3d},{hi:3d}] dbl={dbl} margin*1e9 >= {(row_min * (10 ** 9)).__floor__()}")
    check_v1(U_fr - last_j < F(prev, 1000), f"Final g_hi={prev}/1000 does not cover U - J(r_last)={U_fr - last_j}")
    check_v1(min_margin > target, "Final margin check failed")
    if not quiet:
        print("=== C_1c ZERO-FLOAT VERIFICATION V1 PASSED ===")
        print(f"  Certificate SHA-256: {sha}")
        print(f"  Kernel deg={deg_P}, Bernstein leaves={k_leaves}, B <= {B_int}")
        print(f"  Minorants={len(cert['minorants'])}, Bernstein pieces={m_leaves}, Subboxes={tot_boxes}")
        print(f"  Min certified margin*1e9 >= {(min_margin * (10 ** 9)).__floor__()}")
        print(f"  Certified C_1c <= {m_fr} < SOTA {LIVE_SOTA_C1C}")
    return {"sha256": sha, "m": m_fr, "min_margin": min_margin, "subboxes": tot_boxes, "bernstein_leaves": k_leaves + m_leaves}


def main():
    p = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.joinpath("certificates", "c1c_record_v2.json")
    verify_certificate_v1(p, quiet=False)


if __name__ == "__main__":
    main()
