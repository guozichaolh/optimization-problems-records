#!/usr/bin/env python3
"""
Standalone pure-Python 3 stdlib zero-float verifier (V1, binary scale SC = 2^40)
for Turan's pure power sum constant C_42a (Erdos problem #519) uniform lower bound:

    R_n >= 1261/2500 = 5044/10000 = 0.5044   for all n >= 1,
    hence  C_42 >= 1261/2500 = 0.5044.

Strictly zero-float, zero-math, zero-fractions, zero-true-division, zero-assert:
uses only exact Python arbitrary-precision `int` directed interval arithmetic.
"""

import gzip
import hashlib
import json
import lzma
import multiprocessing
import os
import sys
import time

SH = 40
SC = 1 << SH
SC_M1 = SC - 1


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def isqrt_floor(n: int) -> int:
    if n <= 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def isqrt_ceil(n: int) -> int:
    if n <= 0:
        return 0
    f = isqrt_floor(n)
    return f if f * f == n else f + 1


def ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def iv_const(num: int, den: int):
    return ((num << SH) // den, -((-(num << SH)) // den))


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_clamp_nn(a):
    return (0 if a[0] < 0 else a[0], 0 if a[1] < 0 else a[1])


def iv_mul(a, b):
    alo, ahi = a
    blo, bhi = b
    if alo >= 0 and blo >= 0:
        return ((alo * blo) >> SH, (ahi * bhi + SC_M1) >> SH)
    p1 = alo * blo
    p2 = alo * bhi
    p3 = ahi * blo
    p4 = ahi * bhi
    mn = p1
    if p2 < mn:
        mn = p2
    if p3 < mn:
        mn = p3
    if p4 < mn:
        mn = p4
    mx = p1
    if p2 > mx:
        mx = p2
    if p3 > mx:
        mx = p3
    if p4 > mx:
        mx = p4
    return (mn >> SH, (mx + SC_M1) >> SH)


def iv_sq(a):
    alo, ahi = a
    if alo >= 0:
        return ((alo * alo) >> SH, (ahi * ahi + SC_M1) >> SH)
    if ahi <= 0:
        return ((ahi * ahi) >> SH, (alo * alo + SC_M1) >> SH)
    p1 = alo * alo
    p2 = ahi * ahi
    mx = p1 if p1 > p2 else p2
    return (0, (mx + SC_M1) >> SH)


def iv_div_pos(a, b):
    alo, ahi = a
    blo, bhi = b
    if blo <= 0:
        raise ValueError("iv_div_pos requires strictly positive denominator")
    lo = (alo << SH) // bhi if alo >= 0 else (alo << SH) // blo
    hi = -((-(ahi << SH)) // blo) if ahi >= 0 else -((-(ahi << SH)) // bhi)
    return (lo, hi)


def iv_sqrt_nn(a):
    alo = 0 if a[0] < 0 else a[0]
    ahi = 0 if a[1] < 0 else a[1]
    return (isqrt_floor(alo << SH), isqrt_ceil(ahi << SH))


def iv_sqrt_hi(a) -> int:
    if a[1] <= 0:
        return 0
    return isqrt_ceil(a[1] << SH)


# Global constants for q = 5044/10000 = 1261/2500 = 0.5044
Q_NUM = 5044
Q_DEN = 10000
XI_NUM = 4 * Q_NUM * Q_NUM - Q_DEN * Q_DEN
XI_DEN = 4 * Q_DEN * Q_DEN
C_NUM = 96525
C_DEN = 100000
T_MAX_NUM = 6223  # in units of 10^-6 (since 0.0044*sqrt(2) = 0.006222539... < 6223/10^6)

Q_IV = iv_const(Q_NUM, Q_DEN)
Q2_IV = iv_const(Q_NUM * Q_NUM, Q_DEN * Q_DEN)
R_IV = iv_sqrt_nn(iv_const(1, 2))
XI_IV = iv_const(XI_NUM, XI_DEN)
C_IV = iv_const(C_NUM, C_DEN)
ONE_IV = (SC, SC)
TWO_IV = (2 * SC, 2 * SC)
HALF_IV = (SC >> 1, SC >> 1)
QUARTER_IV = (SC >> 2, SC >> 2)
ONE_PLUS_R_IV = iv_add(ONE_IV, R_IV)
ONE_MINUS_R_IV = iv_sub(ONE_IV, R_IV)
TWO_R_IV = iv_mul(TWO_IV, R_IV)
TWO_DIV_R_IV = iv_div_pos(TWO_IV, R_IV)
R_PLUS_INV_R_IV = iv_add(R_IV, iv_div_pos(ONE_IV, R_IV))

INV108_IV = iv_const(1, 108)
F25_324_IV = iv_const(25, 324)
INV48_IV = iv_const(1, 48)
INV16_IV = iv_const(1, 16)
K29_1000_IV = iv_const(29, 1000)
C37_100_IV = iv_const(37, 100)
NINETEEN_100_IV = iv_const(19, 100)

_c0_t1 = iv_div_pos(iv_add(R_IV, iv_const(41, 500)), iv_const(5, 8))
_c0_t2a = iv_div_pos(ONE_IV, ONE_MINUS_R_IV)
_c0_t2b = iv_const(2000, 533)
C0_HI = _c0_t1[1] + (_c0_t2a[1] if _c0_t2a[1] > _c0_t2b[1] else _c0_t2b[1])

M2A_C_IV = (
    iv_const(1, 4),
    iv_const(1, 2),
    iv_const(3, 4),
    iv_const(1, 1),
)
M2A_V_IV = (
    iv_const(7, 48),
    iv_const(1, 12),
    iv_const(7, 48),
    iv_const(1, 3),
)

HB_NUMS = (24, 36, 44, 56, 68)
M2B_NUMS = (48, 58, 68)
_q2_div_c = iv_div_pos(Q2_IV, C_IV)


def _make_sos_pair(b_num: int):
    b0 = iv_const(b_num, 100)
    poly = iv_sub(iv_mul(TWO_IV, b0), iv_mul(QUARTER_IV, iv_sq(b0)))
    a_iv = iv_mul(QUARTER_IV, iv_sub(_q2_div_c, iv_mul(poly, C_IV)))
    b4_iv = iv_mul(QUARTER_IV, b0)
    return a_iv, iv_neg(a_iv), b4_iv


HB_PARAMS = tuple(_make_sos_pair(n) for n in HB_NUMS)
M2B_PARAMS = tuple(_make_sos_pair(n) for n in M2B_NUMS)


def _poly_add(p, q):
    res = dict(p)
    for k, v in q.items():
        nv = res.get(k, 0) + v
        if nv == 0:
            if k in res:
                del res[k]
        else:
            res[k] = nv
    return res


def _poly_sub(p, q):
    return _poly_add(p, {k: -v for k, v in q.items()})


def _poly_mul(p, q):
    res = {}
    for (i1, j1), v1 in p.items():
        for (i2, j2), v2 in q.items():
            key = (i1 + i2, j1 + j2)
            nv = res.get(key, 0) + v1 * v2
            if nv == 0:
                if key in res:
                    del res[key]
            else:
                res[key] = nv
    return res


def _poly_scale(p, s: int):
    if s == 0:
        return {}
    return {k: v * s for k, v in p.items()}


def _poly_shift(p, dm: int, dr: int):
    m_lin = {(1, 0): 1, (0, 0): dm}
    r_lin = {(0, 1): 1, (0, 0): dr}
    res = {}
    for (i, j), v in p.items():
        pm = {(0, 0): 1}
        for _ in range(i):
            pm = _poly_mul(pm, m_lin)
        pr = {(0, 0): 1}
        for _ in range(j):
            pr = _poly_mul(pr, r_lin)
        res = _poly_add(res, _poly_scale(_poly_mul(pm, pr), v))
    return res


def _verify_coupled_family_exact(
    c_num: int,
    c_den: int,
    lam_num: int,
    lam_den: int,
    kvar_num: int,
    kvar_den: int,
    mult_m_num: int,
    mult_m_den: int,
    sos1_a: int,
    sos1_b: int,
    sos2_a: int,
    sos2_b: int,
    g2a_scale: int,
    label: str,
) -> None:
    """Exact integer SOS + Positivstellensatz proof for all m >= 1, r >= 1 (k = m + r):
        sum_{j=m}^{k-1} ((j/k - c) + lam * (H_{j,k-1} - 1))^2 < K_var * r.
    """
    # Scale everything to exact integers using common denominator D = 6 * c_den^2 * lam_den^2 * kvar_den
    D = 6 * (c_den * c_den) * (lam_den * lam_den) * kvar_den
    d_num = c_num * lam_den + lam_num * c_den
    d_den = c_den * lam_den

    M = {(1, 0): 1}
    R = {(0, 1): 1}
    ONE = {(0, 0): 1}
    K = _poly_add(M, R)
    K2 = _poly_mul(K, K)
    M2 = _poly_mul(M, M)
    M_1 = _poly_sub(M, ONE)

    # 6 * sum_{j=m}^{k-1} j^2 = r * (6*m^2 + 6*m*r + 2*r^2 - 6*m - 3*r + 1)
    s2_6 = _poly_mul(R, {(2, 0): 6, (1, 1): 6, (0, 2): 2, (1, 0): -6, (0, 1): -3, (0, 0): 1})
    # 2 * sum_{j=m}^{k-1} j = r * (2*m + r - 1)
    s1_2 = _poly_mul(R, {(1, 0): 2, (0, 1): 1, (0, 0): -1})

    # D * k^2 * sum (j/k - d)^2
    c_s2 = D // 6
    c_s1 = (D * d_num) // d_den
    c_d2 = (D * d_num * d_num) // (d_den * d_den)
    term1 = _poly_add(
        _poly_sub(_poly_scale(s2_6, c_s2), _poly_scale(_poly_mul(K, s1_2), c_s1)),
        _poly_scale(_poly_mul(K2, R), c_d2),
    )

    # D * term2_const = D * [ (lam/2)*k*r*(2m+r+1) - 2*lam*d*k^2*r ]
    c_t2a = (D * lam_num) // (2 * lam_den)
    c_t2b = (2 * D * lam_num * d_num) // (lam_den * d_den)
    term2_const = _poly_sub(
        _poly_scale(_poly_mul(K, _poly_mul(R, {(1, 0): 2, (0, 1): 1, (0, 0): 1})), c_t2a),
        _poly_scale(_poly_mul(K2, R), c_t2b),
    )

    # D * term3_const = D * 2 * lam^2 * k^2 * r
    c_t3 = (2 * D * lam_num * lam_num) // (lam_den * lam_den)
    term3_const = _poly_scale(_poly_mul(K2, R), c_t3)

    # D * C_const = D * K_var * k^2 * r - (term1 + term2_const + term3_const)
    c_kv = (D * kvar_num) // kvar_den
    C_D = _poly_sub(_poly_scale(_poly_mul(K2, R), c_kv), _poly_add(_poly_add(term1, term2_const), term3_const))

    # D_B = c_den * lam_den^2, B_scaled = D_B * B_k
    # B_k = lam*m*(m-1) - 2*lam*d*k*(m-1) + lam^2*k*(2m-1)
    D_B = c_den * lam_den * lam_den
    cb1 = (D_B * lam_num) // lam_den
    cb2 = (2 * D_B * lam_num * d_num) // (lam_den * d_den)
    cb3 = (D_B * lam_num * lam_num) // (lam_den * lam_den)
    B_DB = _poly_add(
        _poly_sub(_poly_scale(_poly_mul(M, M_1), cb1), _poly_scale(_poly_mul(K, M_1), cb2)),
        _poly_scale(_poly_mul(K, {(1, 0): 2, (0, 0): -1}), cb3),
    )

    # --- Case m = 1 ---
    # k^2 * Delta(1, r, H) = (B_k(1,r)*k)*H + C_const(1,r)
    # First check B_DB(1, r) > 0 for all r >= 1 (by shifting r -> 1 + y)
    B1_r = {}
    for (a, b), v in B_DB.items():
        B1_r[(0, b)] = B1_r.get((0, b), 0) + v
    B1_sh = _poly_shift(B1_r, 0, 1)
    require(
        all(v >= 0 for v in B1_sh.values()) and B1_sh.get((0, 0), 0) > 0,
        f"{label} m=1 B1(1+y) positivity failed",
    )

    # Exact integer check for m = 1, r = 1, 2, 3, 4 (with H_{1,r} = h_num / h_den)
    C1_r = {}
    for (a, b), v in C_D.items():
        C1_r[(0, b)] = C1_r.get((0, b), 0) + v
    h_num, h_den = 0, 1
    for rv in range(1, 5):
        h_num = h_num * rv + h_den
        h_den *= rv
        b_val = sum(v * (rv**b) for (_, b), v in B1_r.items())
        c_val = sum(v * (rv**b) for (_, b), v in C1_r.items())
        # Want (b_val / D_B) * (rv + 1) * (h_num / h_den) + (c_val / D) > 0
        lhs_m1 = b_val * (rv + 1) * h_num * D + c_val * D_B * h_den
        require(lhs_m1 > 0, f"{label} m=1 exact check failed at r={rv}")

    # For m = 1, r >= 5: H_{1,r} >= H_{1,5} = 137/60 > 2, so use H >= 2:
    # q1(r) = 2 * D * (r + 1) * B1_r(r) + D_B * C1_r(r), shift r -> 5 + y
    q1_poly = _poly_add(
        _poly_scale(_poly_mul({(0, 1): 1, (0, 0): 1}, B1_r), 2 * D),
        _poly_scale(C1_r, D_B),
    )
    q1_sh = _poly_shift(q1_poly, 0, 5)
    require(
        all(v >= 0 for v in q1_sh.values()) and q1_sh.get((0, 0), 0) > 0,
        f"{label} m=1 r>=5 shifted positivity failed",
    )

    # --- Case m >= 2, Subcase 2a (H* >= r/m => evaluate at H = r/m) ---
    # G2a_full = k^2 * m^2 * Delta(r/m) = lam^2 * k^2 * (m-1) * r^2 + k * m * r * B_k + m^2 * C_const
    # Scale by D:
    c_l2 = (D * lam_num * lam_num) // (lam_den * lam_den)
    c_b_to_D = D // D_B
    require(c_b_to_D * D_B == D, f"{label} D_B does not divide D")
    G2a_full_D = _poly_add(
        _poly_add(
            _poly_scale(_poly_mul(K2, _poly_mul(M_1, _poly_mul(R, R))), c_l2),
            _poly_scale(_poly_mul(K, _poly_mul(M, _poly_mul(R, B_DB))), c_b_to_D),
        ),
        _poly_mul(M2, C_D),
    )
    require(all(j >= 1 for (_, j) in G2a_full_D), f"{label} G2a_full not divisible by r")
    G2a_D = {(i, j - 1): v for (i, j), v in G2a_full_D.items()}
    G2a_sh_D = _poly_shift(G2a_D, 2, 1)
    # Divide G2a_sh_D by (D // g2a_scale) so SOS matches g2a_scale * G2a_sh
    div_s = D // g2a_scale
    require(div_s * g2a_scale == D, f"{label} g2a_scale does not divide D")
    require(all(v % div_s == 0 for v in G2a_sh_D.values()), f"{label} G2a_sh not divisible by div_s")
    G2a_sh = {k: v // div_s for k, v in G2a_sh_D.items()}

    lin1 = _poly_sub(_poly_scale(M, sos1_a), _poly_scale(R, sos1_b))
    sos1 = _poly_mul(_poly_mul(M, R), _poly_mul(lin1, lin1))
    lin2 = _poly_sub(_poly_scale(M, sos2_a), _poly_scale(R, sos2_b))
    sos2 = _poly_mul(R, _poly_mul(lin2, lin2))
    rem_2a = _poly_sub(G2a_sh, _poly_add(sos1, sos2))
    require(
        all(v >= 0 for v in rem_2a.values()) and rem_2a.get((0, 0), 0) > 0,
        f"{label} G2a SOS proof failed",
    )

    # --- Case m >= 2, Subcase 2b (D(m,r) > 0 => Positivstellensatz) ---
    # G2b = 4 * lam^2 * (m-1) * C_const - B_k^2
    # D_poly = 2 * lam^2 * k * (m-1) * r + m * B_k
    # Multiply through by D_2b = D * lam_den^2 * D_B * mult_m_den (exact integers):
    # Wait: scale G2b by S2b = D * D_B^2 * lam_den^2 * mult_m_den:
    #   4*lam^2*(m-1)*C_const * S2b = 4 * lam_num^2 * D_B^2 * mult_m_den * (m-1) * C_D
    #   B_k^2 * S2b                 = D * lam_den^2 * mult_m_den * B_DB^2
    #   (mult_m_num/mult_m_den) * m * D_poly * S2b
    #     = mult_m_num * m * ( 2*lam_num^2 * D * D_B^2 * k*(m-1)*r + D * D_B * lam_den^2 * m * B_DB )
    G2b_scaled = _poly_sub(
        _poly_scale(_poly_mul(M_1, C_D), 4 * lam_num * lam_num * D_B * D_B * mult_m_den),
        _poly_scale(_poly_mul(B_DB, B_DB), D * lam_den * lam_den * mult_m_den),
    )
    D_scaled = _poly_add(
        _poly_scale(_poly_mul(K, _poly_mul(M_1, R)), 2 * lam_num * lam_num * D * D_B * D_B),
        _poly_scale(_poly_mul(M, B_DB), D * D_B * lam_den * lam_den),
    )
    rem_2b = _poly_shift(_poly_sub(G2b_scaled, _poly_scale(_poly_mul(M, D_scaled), mult_m_num)), 2, 1)
    require(
        all(v >= 0 for v in rem_2b.values()) and rem_2b.get((0, 0), 0) > 0,
        f"{label} G2b Positivstellensatz proof failed",
    )


def verify_global_identities() -> None:
    """Exact integer verification of all analytic constants & algebraic identities."""
    # 1. q^2 < 4 * c^2 * (1 - c^2)  (for h >= c induction)
    require(
        Q_NUM * Q_NUM * (C_DEN**4) < 4 * (C_NUM**2) * (C_DEN**2 - C_NUM**2) * (Q_DEN**2),
        "h >= c induction inequality failed",
    )

    # 2. t_max = (q - 1/2)/r < T_MAX_NUM/10^6
    require(
        2 * ((2 * Q_NUM - Q_DEN) ** 2) * (10**12) < (T_MAX_NUM**2) * ((2 * Q_DEN) ** 2),
        "t_max upper bound failed",
    )

    # 3. Harmonic exponent alpha = 5/8, lambda = 41/500: (41/500)*r + sqrt(xi) <= 1/8
    lhs = iv_add(iv_mul(iv_const(41, 500), R_IV), iv_sqrt_nn(XI_IV))
    require(lhs[1] <= iv_const(1, 8)[0], f"alpha=5/8 condition failed: {lhs}")

    # 4. Verify (1/(2*lam))/(1 + 5/8) = 2000/533 > 1/(1 - r)
    require(_c0_t2b[0] > _c0_t2a[1], "2000/533 > 1/(1-r) check failed")

    # 5. Polynomial identities for cHarm(m) = prod_{j=1}^m (1 + 5/(8*j)) and exact check at m = 100
    def comb(n: int, k: int) -> int:
        res = 1
        for i in range(k):
            res = res * (n - i) // (i + 1)
        return res

    p1 = [comb(5, a) for a in range(6)]
    rhs = [comb(8, a) * (8**a) * (5 ** (8 - a)) for a in range(9)]
    lhs_mono = [0] * 9
    for a in range(6):
        lhs_mono[a + 3] = (8**8) * p1[a]
    for a in range(9):
        require(rhs[a] - lhs_mono[a] >= 0, f"cHarm mono poly failed at {a}")

    p2 = [0] * 8
    for a in range(6):
        p2[a] += p1[a]
        p2[a + 2] += p1[a]
    lhs_step = [0] * 9
    for a in range(8):
        lhs_step[a + 1] = (8**8) * p2[a]
    diff = [lhs_step[a] - rhs[a] for a in range(9)]
    shift = [0] * 9
    for a in range(9):
        for b in range(a + 1):
            shift[b] += diff[a] * comb(a, b)
    for idx_c, c_val in enumerate(shift):
        require(c_val >= 0, f"cHarm step poly failed at {idx_c}")

    num, den = 1, 1
    for j in range(1, 101):
        num *= 8 * j + 5
        den *= 8 * j
    require(40 * (num**8) <= 97 * (den**8) * (101**4) * 99, "cHarm(100) bound failed")

    # 6. Shifted monotone variance SOS polynomial identity at c = 5/9
    for m in range(1, 5):
        for r in range(1, 5):
            k = m + r
            lhs_sos = 3 * (k**3) + 25 * (k**2) * r - 4 * sum((9 * j - 5 * k) ** 2 for j in range(m, k))
            rhs_sos = 3 * ((m - 1) * ((m - 5 * r) ** 2) + m * m + 38 * m * r + 19 * r * (r - 1) + r)
            require(lhs_sos == rhs_sos and rhs_sos > 0, f"c=5/9 SOS failed at m={m}, r={r}")

    # 7. All 3-term SOS B0 parameters lie in (0, 8)
    for b_num in HB_NUMS + M2B_NUMS:
        require(0 < b_num < 800, f"B0={b_num}/100 outside (0, 8)")

    # 8. Free-Gauge Coupled (h, M_2) Variance Lemma — Family 1 & Family 2 (K_var = 29/1000)
    _verify_coupled_family_exact(
        c_num=57, c_den=100, lam_num=3, lam_den=10, kvar_num=29, kvar_den=1000,
        mult_m_num=3, mult_m_den=50, sos1_a=53, sos1_b=51, sos2_a=50, sos2_b=50,
        g2a_scale=30000, label="Family 1 (57/100, 3/10, 29/1000)",
    )
    _verify_coupled_family_exact(
        c_num=29, c_den=50, lam_num=7, lam_den=25, kvar_num=29, kvar_den=1000,
        mult_m_num=2, mult_m_den=25, sos1_a=38, sos1_b=34, sos2_a=50, sos2_b=34,
        g2a_scale=15000, label="Family 2 (29/50, 7/25, 29/1000)",
    )


def check_iHi(tHiNum: int, iHi: int) -> bool:
    if iHi < 0:
        return False
    if iHi >= (SC >> 1):
        return True
    lhs = 40 * (iHi**5) * (SC**3) * (10**48)
    rhs = 97 * ((C0_HI * tHiNum) ** 8)
    return lhs >= rhs


def check_v_bounds(tHiNum: int, iHi: int, vLo: int, vHi: int) -> bool:
    if vLo <= 0 or vLo > vHi:
        return False
    tHiIv = iv_const(tHiNum, 1000000)
    vh = iv_add(R_IV, tHiIv)[1]
    for _ in range(25):
        vhIv = (vh, vh)
        dv = iv_sqrt_nn(iv_mul(vhIv, iv_add(iv_mul(TWO_IV, iv_mul(XI_IV, vhIv)), iv_mul(TWO_IV, tHiIv))))
        num = iv_add(
            ONE_IV,
            iv_add(
                dv,
                iv_add(
                    iv_div_pos(tHiIv, R_IV),
                    iv_mul(R_IV, iv_mul(iv_add(R_IV, tHiIv), (iHi, iHi))),
                ),
            ),
        )
        nxt = iv_div_pos(num, R_PLUS_INV_R_IV)[1]
        if nxt < vh:
            vh = nxt
        else:
            break
    if vh > vHi:
        return False
    vhIv = (vHi, vHi)
    dv = iv_sqrt_nn(iv_mul(vhIv, iv_add(iv_mul(TWO_IV, iv_mul(XI_IV, vhIv)), iv_mul(TWO_IV, tHiIv))))
    vLo_calc = iv_div_pos(iv_sub(ONE_IV, dv), R_PLUS_INV_R_IV)[0]
    return vLo <= vLo_calc


def check_outer_arc(tLoNum: int, tHiNum: int, iHi: int, vLo: int, vHi: int) -> bool:
    if vLo <= 0:
        return False
    tIv = ((tLoNum << SH) // 1000000, -((-(tHiNum << SH)) // 1000000))
    sIv = iv_add(R_IV, tIv)
    rV = iv_div_pos(sIv, (vLo, vHi))
    baseSqLo = iv_mul(NINETEEN_100_IV, iv_sq(rV))[0]
    baseLo = isqrt_floor(baseSqLo << SH) if baseSqLo > 0 else 0
    shiftHi = iv_div_pos(iv_mul((iHi, iHi), iv_add(sIv, Q_IV)), (vLo, vLo))[1]
    return baseLo - shiftHi > Q_IV[1]


def select_m2(mode: int, s, v, vM, mNorm, gamM, invK, tIv, h, q0Hi: int, remNumHi: int, wSubLo: int, tTermHi: int) -> int:
    if mode == 0:
        return mNorm[1]
    if mode == 1:
        rg = iv_mul(R_IV, gamM)
        if rg[0] <= 0:
            return mNorm[1]
        cg = iv_div_pos(TWO_IV, rg)
        varFac = iv_add(iv_mul(s, INV108_IV), iv_mul(vM, F25_324_IV))
        rn = 0 if remNumHi < 0 else remNumHi
        sq = iv_sqrt_hi(iv_mul(varFac, (rn, rn)))
        base = SC - wSubLo + tTermHi
        num = (base + ((cg[0] * sq) >> SH), base + ((cg[1] * sq + SC_M1) >> SH))
        den = (SC + cg[0], SC + cg[1])
        return iv_div_pos(num, den)[1]
    if mode == 7:
        rg = iv_mul(R_IV, gamM)
        if rg[0] <= 0:
            return mNorm[1]
        cg = iv_div_pos(TWO_IV, rg)
        varFac = iv_add(iv_mul(s, INV48_IV), iv_mul(vM, INV16_IV))
        rn = 0 if remNumHi < 0 else remNumHi
        sq = iv_sqrt_hi(iv_mul(varFac, (rn, rn)))
        base = SC - wSubLo + tTermHi
        num = (base + ((cg[0] * sq) >> SH), base + ((cg[1] * sq + SC_M1) >> SH))
        den = (SC + cg[0], SC + cg[1])
        return iv_div_pos(num, den)[1]
    if 8 <= mode <= 13:
        fam2 = mode >= 11
        bi = mode - 11 if fam2 else mode - 8
        a_iv, neg_a_iv, b4_iv = M2B_PARAMS[bi]
        rg = iv_mul(R_IV, gamM)
        if rg[0] <= 0:
            return mNorm[1]
        denom = (SC + rg[0], SC + rg[1])
        cRD = iv_div_pos(neg_a_iv, denom)
        if cRD[0] <= 0:
            return mNorm[1]
        cV = iv_add(iv_div_pos(a_iv, denom), b4_iv)
        cV_pos_hi = cV[1] if cV[1] > 0 else 0
        t_div_v = iv_div_pos(tIv, v)
        d_fac = (C37_100_IV[0] + invK[0], C37_100_IV[1] + invK[1])
        term_D_hi = iv_mul(cRD, iv_mul(d_fac, t_div_v))[1]
        one_minus_h_lo = SC - h[1]
        num_lin_hi = cV_pos_hi + term_D_hi - one_minus_h_lo
        cRD_r = iv_mul(cRD, R_IV)
        if cRD_r[0] <= 0:
            return mNorm[1]
        lin_scale = iv_div_pos(v, cRD_r)
        if num_lin_hi >= 0:
            lin_hi = (num_lin_hi * lin_scale[1] + SC_M1) >> SH
        else:
            lin_hi = ceil_div(num_lin_hi * lin_scale[0], SC)
        rn = 0 if remNumHi < 0 else remNumHi
        sq = iv_sqrt_hi(iv_mul(K29_1000_IV, iv_mul(vM, (rn, rn))))
        lam_term = ceil_div(7 * lin_hi, 25) if fam2 else ceil_div(3 * lin_hi, 10)
        b2_hi = sq + lam_term
        cg = iv_div_pos(TWO_IV, rg)
        cg_b2 = iv_mul(cg, (b2_hi, b2_hi))
        base = SC - wSubLo + tTermHi
        num = (base + cg_b2[0], base + cg_b2[1])
        den = (SC + cg[0], SC + cg[1])
        return iv_div_pos(num, den)[1]
    if mode == 2:
        varFac = iv_add(iv_mul(s, INV48_IV), iv_mul(vM, INV16_IV))
        q0p = 0 if q0Hi < 0 else q0Hi
        sq = iv_sqrt_hi(iv_mul(varFac, (q0p, q0p)))
        lin = iv_mul(HALF_IV, iv_mul(iv_sub(gamM, R_IV), vM))
        b2r_hi = lin[1] + sq
        num_hi = SC - wSubLo + tTermHi + 4 * b2r_hi
        return -((-num_hi) // 5)
    if 3 <= mode <= 6:
        k = mode - 3
        q0p = 0 if q0Hi < 0 else q0Hi
        sq = iv_sqrt_hi(iv_mul(iv_mul(s, M2A_V_IV[k]), (q0p, q0p)))
        lin = iv_mul(M2A_C_IV[k], iv_mul(iv_sub(gamM, R_IV), vM))
        b2r_hi = lin[1] + sq
        num_hi = SC - wSubLo + tTermHi + 4 * b2r_hi
        return -((-num_hi) // 5)
    raise ValueError(f"Invalid m2Mode: {mode}")


def map_dyadic(rng, idx: int, sh: int):
    w = rng[1] - rng[0]
    lo = rng[0] + ((w * idx) >> sh)
    hi = rng[0] + ((w * (idx + 1) + ((1 << sh) - 1)) >> sh)
    return (lo, hi)


def verify_leaf(ranges, idx, sh, rule: int, h_mode: int, m2_mode: int, ex: int, ey: int, m0x: int, m0y: int) -> bool:
    v = map_dyadic(ranges[0], idx[0], sh[0])
    invK = map_dyadic(ranges[1], idx[1], sh[1])
    th = map_dyadic(ranges[2], idx[2], sh[2])
    z = map_dyadic(ranges[3], idx[3], sh[3])
    uRe = map_dyadic(ranges[4], idx[4], sh[4])
    h = map_dyadic(ranges[5], idx[5], sh[5])
    yIm = map_dyadic(ranges[6], idx[6], sh[6])
    tIv = map_dyadic(ranges[7], idx[7], sh[7])

    s = (R_IV[0] + tIv[0], R_IV[1] + tIv[1])

    cEta = iv_mul(ONE_MINUS_R_IV, iv_add(s, Q_IV))
    thLb2 = (tIv[0] << SH) // (2 * (cEta[1] + tIv[1]))
    thMinLo = invK[0] if invK[0] > thLb2 else thLb2
    if th[1] < thMinLo:
        return rule == 0
    if th[0] < thMinLo:
        th = (thMinLo, th[1])

    sInvK = iv_mul(s, invK)
    vM = (v[0] - sInvK[1], v[1] - sInvK[0])
    if vM[1] <= 0:
        return rule == 0
    if vM[0] <= 0:
        return False

    v_div_r = iv_div_pos(v, R_IV)
    th_t_div_r = iv_div_pos(iv_mul(th, tIv), R_IV)
    mNorm = (SC - v_div_r[1] + th_t_div_r[0], SC - v_div_r[0] + th_t_div_r[1])
    if mNorm[1] <= 0:
        return rule == 0
    if mNorm[0] <= 0:
        return False

    gamM = iv_div_pos(mNorm, vM)
    if gamM[0] <= 0:
        return False

    oneMinusTh = (SC - th[1], SC - th[0])
    thMinusInvK = iv_clamp_nn((th[0] - invK[1], th[1] - invK[0]))
    q0_t1 = iv_mul(TWO_IV, iv_mul(XI_IV, vM))
    q0_t2 = iv_mul(TWO_IV, iv_mul(oneMinusTh, tIv))
    q0_t3 = iv_mul(TWO_IV, iv_mul(Q2_IV, iv_mul(ONE_PLUS_R_IV, iv_mul(thMinusInvK, tIv))))
    Q0 = (q0_t1[0] + q0_t2[0] - q0_t3[1], q0_t1[1] + q0_t2[1] - q0_t3[0])

    rpv = iv_mul(R_PLUS_INV_R_IV, v)
    rsinv = iv_mul(R_IV, sInvK)
    diffM = (SC - rpv[1] + th_t_div_r[0] + rsinv[0], SC - rpv[0] + th_t_div_r[1] + rsinv[1])
    remSub = iv_div_pos(iv_sq(diffM), vM)
    remNum = (Q0[0] - remSub[1], Q0[1] - remSub[0])
    if remNum[1] < 0:
        return rule == 0

    if h_mode != -1:
        if h_mode < 0 or h_mode >= len(HB_PARAMS):
            return False
        a_iv, neg_a_iv, b4_iv = HB_PARAMS[h_mode]
        rg = iv_mul(R_IV, gamM)
        denom = (SC + rg[0], SC + rg[1])
        cV = iv_add(iv_div_pos(a_iv, denom), b4_iv)
        cV_pos_hi = cV[1] if cV[1] > 0 else 0
        cRD = iv_div_pos(neg_a_iv, denom)
        abs_lo = -cRD[0] if cRD[0] < 0 else cRD[0]
        abs_hi = -cRD[1] if cRD[1] < 0 else cRD[1]
        cRD_abs_hi = abs_lo if abs_lo > abs_hi else abs_hi
        cRD_pos_hi = cRD[1] if cRD[1] > 0 else 0
        rn = 0 if remNum[1] < 0 else remNum[1]
        sq_vm_rn = iv_sqrt_hi(iv_mul(vM, (rn, rn)))
        r_sq_div_v_hi = iv_div_pos(iv_mul(R_IV, (sq_vm_rn, sq_vm_rn)), v)[1]
        t_div_v = iv_div_pos(tIv, v)
        d_t_div_v_hi = iv_mul((C37_100_IV[0] + invK[0], C37_100_IV[1] + invK[1]), t_div_v)[1]
        term_R_hi = (cRD_abs_hi * r_sq_div_v_hi + SC_M1) >> SH
        term_D_hi = (cRD_pos_hi * d_t_div_v_hi + SC_M1) >> SH
        h_lb = SC - (cV_pos_hi + term_R_hi + term_D_hi)
        if h[1] < h_lb:
            return rule == 0
        if h_lb > h[0]:
            h = (h_lb, h[1])

    half_s2 = iv_mul(HALF_IV, iv_sq(s))
    PVal = (Q2_IV[0] - half_s2[1], Q2_IV[1] - half_s2[0])
    if PVal[1] <= 0:
        return rule == 0
    if rule == 0:
        return False

    PValNN = (0 if PVal[0] < 0 else PVal[0], PVal[1])
    twoZP = iv_mul(TWO_IV, iv_mul(z, PValNN))
    sq2zP = iv_sqrt_nn(twoZP)
    uSq2 = iv_mul(uRe, sq2zP)
    reMu = iv_div_pos((s[0] + uSq2[0], s[1] + uSq2[1]), TWO_R_IV)
    uReSq = iv_sq(uRe)
    imMuSq = iv_add(
        iv_mul(HALF_IV, iv_sq((s[0] - uSq2[1], s[1] - uSq2[0]))),
        iv_mul((SC - uReSq[1], SC - uReSq[0]), twoZP),
    )
    imMu = iv_sqrt_nn(imMuSq)

    yImSq = iv_sq(yIm)
    yRe = iv_sqrt_nn((SC - yImSq[1], SC - yImSq[0]))
    rV = iv_div_pos(s, v)
    tauK = iv_div_pos(invK, v)

    r_reMu = iv_mul(R_IV, reMu)
    r_imMu = iv_mul(R_IV, imMu)
    smuRe = (s[0] - r_reMu[1], s[1] - r_reMu[0])
    smuIm = (-r_imMu[1], -r_imMu[0])
    ysmuRe = iv_sub(iv_mul(yRe, smuRe), iv_mul(yIm, smuIm))
    ysmuIm = iv_add(iv_mul(yRe, smuIm), iv_mul(yIm, smuRe))
    rVyRe = iv_mul(rV, yRe)
    rVyIm = iv_mul(rV, yIm)
    tk_re = iv_mul(tauK, ysmuRe)
    tk_im = iv_mul(tauK, ysmuIm)
    w0Re = (2 * h[0] - rVyRe[1] - tk_re[1], 2 * h[1] - rVyRe[0] - tk_re[0])
    w0Im = (-rVyIm[1] - tk_im[1], -rVyIm[0] - tk_im[0])
    w0Sq = iv_add(iv_sq(w0Re), iv_sq(w0Im))
    if rule == 1:
        return w0Sq[0] > Q2_IV[1]

    th_t = iv_mul(th, tIv)
    wSubBase = iv_div_pos((v[0] - th_t[1], v[1] - th_t[0]), R_IV)[0]
    if wSubBase < 0:
        wSubBase = 0
    wSubLo = (wSubBase * invK[0]) >> SH
    svDiff = iv_clamp_nn((s[0] - v[1], s[1] - v[0]))
    v1SubLo = iv_mul(TWO_DIV_R_IV, iv_mul(svDiff, invK))[0]
    if v1SubLo > 0:
        wSubLo += v1SubLo

    minHtHi = th[1] if th[1] < (SC >> 1) else (SC >> 1)
    tTermHi = iv_div_pos(iv_mul(TWO_IV, iv_mul((minHtHi, minHtHi), (tIv[1], tIv[1]))), R_IV)[1]

    m2Hi = select_m2(m2_mode, s, v, vM, mNorm, gamM, invK, tIv, h, Q0[1], remNum[1], wSubLo, tTermHi)

    hyRe = iv_mul(h, yRe)
    hyIm = iv_mul(h, yIm)
    rhyRe = (rV[0] - hyRe[1], rV[1] - hyRe[0])
    rhyIm = (-hyIm[1], -hyIm[0])

    vhIv = iv_mul(v, h)
    vhyRe = iv_mul(vhIv, yRe)
    vhyIm = iv_mul(vhIv, yIm)
    vrhyRe = (s[0] - vhyRe[1], s[1] - vhyRe[0])
    vrhyIm = (-vhyIm[1], -vhyIm[0])
    vdSqLo = iv_add(iv_sq(vrhyRe), iv_sq(vrhyIm))[0]
    if vdSqLo < 0:
        vdSqLo = 0
    sig2Hi = iv_mul((SC - z[1], SC - z[0]), PValNN)[1]
    if sig2Hi < 0:
        sig2Hi = 0
    radArgHi = m2Hi - vdSqLo
    if radArgHi < 0:
        radArgHi = 0

    remVar = iv_div_pos(iv_clamp_nn(remNum), v)
    s_tauK = iv_mul(s, tauK)
    scaleV = (0 if SC - s_tauK[1] < 0 else SC - s_tauK[1], SC - s_tauK[0])
    bUHi = iv_mul(tauK, iv_mul(s, Q_IV))[1]
    sr_hi = iv_sqrt_hi(((sig2Hi * radArgHi) >> SH, (sig2Hi * radArgHi + SC_M1) >> SH))
    bHi = iv_div_pos(((scaleV[0] * sr_hi) >> SH, (scaleV[1] * sr_hi + SC_M1) >> SH), mNorm)[1] + bUHi
    vM_div_mNorm = iv_div_pos(vM, mNorm)
    rv_hi = iv_sqrt_hi(remVar)
    kHi = (vM_div_mNorm[1] * rv_hi + SC_M1) >> SH
    if kHi < 0:
        kHi = 0

    fac1 = iv_mul(vM_div_mNorm, R_IV)
    c1Re = iv_mul(fac1, iv_sub(iv_mul(reMu, rhyRe), iv_mul(imMu, rhyIm)))
    c1Im = iv_mul(fac1, iv_add(iv_mul(reMu, rhyIm), iv_mul(imMu, rhyRe)))
    c2Re = iv_mul(h, w0Re)
    c2Im = iv_mul(h, w0Im)
    hSq = iv_sq(h)
    r2Hi = iv_sqrt_hi(iv_clamp_nn(iv_mul((SC - hSq[1], SC - hSq[0]), (Q2_IV[0] - w0Sq[1], Q2_IV[1] - w0Sq[0]))))

    if rule == 2:
        dRe = (c1Re[0] - c2Re[1], c1Re[1] - c2Re[0])
        dIm = (c1Im[0] - c2Im[1], c1Im[1] - c2Im[0])
        dist = iv_sqrt_nn(iv_add(iv_sq(dRe), iv_sq(dIm)))
        c2Norm = iv_sqrt_nn(iv_add(iv_sq(c2Re), iv_sq(c2Im)))
        mMin = c2Norm[0] - r2Hi
        if mMin < 0:
            mMin = 0
        mMinSq = iv_sq((mMin, mMin))
        sqTerm = iv_sqrt_hi(iv_clamp_nn((Q2_IV[0] - mMinSq[1], Q2_IV[1] - mMinSq[0])))
        kTerm = (kHi * sqTerm + SC_M1) >> SH
        return dist[0] - r2Hi - bHi - kTerm > 0

    if rule == 3:
        if ex == 0 and ey == 0:
            return False
        eNorm = iv_sqrt_nn(iv_const(ex * ex + ey * ey, 100000000))
        if eNorm[0] <= 0:
            return False
        eRe = iv_div_pos(iv_const(ex, 10000), eNorm)
        eIm = iv_div_pos(iv_const(ey, 10000), eNorm)
        m0Re = iv_const(m0x, 10000)
        m0Im = iv_const(m0y, 10000)
        m0Sq = iv_add(iv_sq(m0Re), iv_sq(m0Im))
        s0Sq = (Q2_IV[0] - m0Sq[1], Q2_IV[1] - m0Sq[0])
        if s0Sq[0] <= 0:
            return False
        s0 = iv_sqrt_nn(s0Sq)
        if s0[0] <= 0:
            return False
        ks = iv_div_pos((kHi, kHi), s0)
        kmx = iv_mul(ks, m0Re)
        kmy = iv_mul(ks, m0Im)
        wRe = (eRe[0] - kmx[1], eRe[1] - kmx[0])
        wIm = (eIm[0] - kmy[1], eIm[1] - kmy[0])
        wNorm = iv_sqrt_nn(iv_add(iv_sq(wRe), iv_sq(wIm)))
        term1 = iv_add(iv_mul(c1Re, eRe), iv_mul(c1Im, eIm))
        term2 = iv_add(iv_mul(c2Re, wRe), iv_mul(c2Im, wIm))
        term3 = iv_mul(ks, Q2_IV)
        term4_hi = (r2Hi * wNorm[1] + SC_M1) >> SH
        return term1[0] - term2[1] - term3[1] - term4_hi - bHi > 0

    return False


def verify_slab_stream(s_idx: int, header_line: str, line_iter):
    parts = header_line.split()
    require(len(parts) == 6 and parts[0] == "SLAB", f"Slab {s_idx}: bad header")
    tLoNum = int(parts[1])
    tHiNum = int(parts[2])
    iHi = int(parts[3])
    vLo = int(parts[4])
    vHi = int(parts[5])
    require(tLoNum < tHiNum, f"Slab {s_idx}: non-increasing t range")
    require(check_iHi(tHiNum, iHi), f"Slab {s_idx}: iHi check failed")
    require(check_v_bounds(tHiNum, iHi, vLo, vHi), f"Slab {s_idx}: v bounds check failed")
    require(check_outer_arc(tLoNum, tHiNum, iHi, vLo, vHi), f"Slab {s_idx}: outer-arc check failed")

    tIv = ((tLoNum << SH) // 1000000, -((-(tHiNum << SH)) // 1000000))
    y_lim = (44 * SC) // 100
    ranges = (
        (vLo, vHi),
        (0, iHi),
        (0, SC),
        (0, SC),
        (-SC, SC),
        (C_IV[0], SC),
        (-y_lim, y_lim),
        tIv,
    )

    stack = [([0] * 8, [0] * 8, 0)]
    leaves = 0
    rc = [0, 0, 0, 0]
    m2_counts = [0] * 14
    max_depth = 0
    line_idx = 0

    for raw in line_iter:
        line = raw.strip()
        if not line:
            continue
        require(bool(stack), f"Slab {s_idx}: trailing token after complete tree")
        tok = line.split()
        line_idx += 1
        idx, sh, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        if tok[0] == "S":
            require(len(tok) == 2, f"Slab {s_idx}: bad S token")
            d = int(tok[1])
            require(0 <= d < 8, f"Slab {s_idx}: bad split dim {d}")
            r_idx = list(idx)
            r_sh = list(sh)
            r_sh[d] += 1
            r_idx[d] = (idx[d] << 1) | 1
            l_idx = list(idx)
            l_sh = list(sh)
            l_sh[d] += 1
            l_idx[d] = idx[d] << 1
            stack.append((r_idx, r_sh, depth + 1))
            stack.append((l_idx, l_sh, depth + 1))
        elif tok[0] == "L":
            rule = int(tok[1])
            if rule == 0 or rule == 1:
                require(len(tok) == 3, f"Slab {s_idx}: bad L {rule} token")
                h_mode = int(tok[2])
                m2_mode = 0
                ex = ey = m0x = m0y = 0
            elif rule == 2:
                require(len(tok) == 4, f"Slab {s_idx}: bad L 2 token")
                h_mode = int(tok[2])
                m2_mode = int(tok[3])
                ex = ey = m0x = m0y = 0
            elif rule == 3:
                require(len(tok) == 8, f"Slab {s_idx}: bad L 3 token")
                h_mode = int(tok[2])
                m2_mode = int(tok[3])
                ex = int(tok[4])
                ey = int(tok[5])
                m0x = int(tok[6])
                m0y = int(tok[7])
            else:
                raise ValueError(f"Slab {s_idx}: unknown rule {rule}")
            ok = verify_leaf(ranges, idx, sh, rule, h_mode, m2_mode, ex, ey, m0x, m0y)
            require(ok, f"Slab {s_idx}: leaf failed at line {line_idx}, rule={rule}, h={h_mode}, m2={m2_mode}")
            leaves += 1
            rc[rule] += 1
            if rule >= 2:
                m2_counts[m2_mode] += 1
        else:
            raise ValueError(f"Slab {s_idx}: unknown token {tok[0]}")

    require(not stack, f"Slab {s_idx}: truncated tree ({len(stack)} open boxes)")
    return (s_idx, tLoNum, tHiNum, leaves, rc, m2_counts, max_depth)


def verify_slab_lines(args):
    s_idx, header_line, lines = args
    return verify_slab_stream(s_idx, header_line, lines)


def verify_slab_file(args):
    s_idx, slab_path, expected_sha = args
    h_obj = hashlib.sha256()
    with open(slab_path, "rb") as fb:
        while True:
            chunk = fb.read(1 << 20)
            if not chunk:
                break
            h_obj.update(chunk)
    actual_sha = h_obj.hexdigest()
    if expected_sha:
        require(actual_sha == expected_sha, f"Slab {s_idx}: sha256 mismatch")
    opener = lzma.open if slab_path.endswith(".xz") else (gzip.open if slab_path.endswith(".gz") else open)
    with opener(slab_path, "rt", encoding="ascii") as f:
        header_line = f.readline().strip()
        return verify_slab_stream(s_idx, header_line, f)


def verify_certificate(cert_path: str, workers: int = 0) -> dict:
    t0 = time.monotonic_ns()
    verify_global_identities()

    raw_hash = hashlib.sha256()
    with open(cert_path, "rb") as fb:
        while True:
            chunk = fb.read(1 << 20)
            if not chunk:
                break
            raw_hash.update(chunk)
    sha256_hex = raw_hash.hexdigest()

    if cert_path.endswith(".json"):
        with open(cert_path, "r", encoding="utf-8") as mf:
            meta = json.load(mf)
        require(meta.get("format") == "C42A_LB_CERT_SLABS_V1", "Bad manifest format")
        require(meta.get("q_num") == Q_NUM and meta.get("q_den") == Q_DEN, "Manifest q mismatch")
        base_dir = os.path.dirname(os.path.abspath(cert_path))
        entries = meta.get("slabs", [])
        require(len(entries) == meta.get("num_slabs"), "Manifest slab count mismatch")
        jobs = [
            (int(e["index"]), os.path.join(base_dir, e["file"]), str(e.get("sha256", "")))
            for e in entries
        ]
        if workers <= 0:
            workers = min(len(jobs), os.cpu_count() or 1)
        if workers > 1 and len(jobs) > 1:
            with multiprocessing.Pool(processes=workers) as pool:
                results = pool.map(verify_slab_file, jobs)
        else:
            results = [verify_slab_file(j) for j in jobs]
        num_slabs = len(jobs)
    else:
        opener = lzma.open if cert_path.endswith(".xz") else (gzip.open if cert_path.endswith(".gz") else open)
        slabs = []
        with opener(cert_path, "rt", encoding="ascii") as f:
            hdr = f.readline().strip().split()
            require(len(hdr) == 4 and hdr[0] == "C42A_LB_CERT", "Bad cert header")
            q_num = int(hdr[1])
            q_den = int(hdr[2])
            num_slabs = int(hdr[3])
            require(q_num == Q_NUM and q_den == Q_DEN, f"q mismatch: {q_num}/{q_den}")
            cur_hdr = None
            cur_lines = []
            for raw in f:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith("SLAB "):
                    if cur_hdr is not None:
                        slabs.append((len(slabs), cur_hdr, cur_lines))
                    cur_hdr = line
                    cur_lines = []
                else:
                    cur_lines.append(line)
            if cur_hdr is not None:
                slabs.append((len(slabs), cur_hdr, cur_lines))
        require(len(slabs) == num_slabs, f"Slab count mismatch: {len(slabs)} != {num_slabs}")
        if workers <= 0:
            workers = min(len(slabs), os.cpu_count() or 1)
        if workers > 1 and len(slabs) > 1:
            with multiprocessing.Pool(processes=workers) as pool:
                results = pool.map(verify_slab_lines, slabs)
        else:
            results = [verify_slab_lines(s) for s in slabs]

    results.sort(key=lambda x: x[0])
    cur_t = 0
    total_leaves = 0
    total_rc = [0, 0, 0, 0]
    total_m2 = [0] * 14
    max_depth = 0
    for s_idx, tLoNum, tHiNum, leaves, rc, m2c, md in results:
        require(tLoNum == cur_t, f"Gap/overlap before slab {s_idx}: expected {cur_t}, got {tLoNum}")
        cur_t = tHiNum
        total_leaves += leaves
        for i in range(4):
            total_rc[i] += rc[i]
        for i in range(14):
            total_m2[i] += m2c[i]
        if md > max_depth:
            max_depth = md
    require(cur_t >= T_MAX_NUM, f"Incomplete t coverage: {cur_t} < {T_MAX_NUM}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    return {
        "q_num": Q_NUM,
        "q_den": Q_DEN,
        "slabs": num_slabs,
        "leaves": total_leaves,
        "rule_counts": total_rc,
        "m2_counts": total_m2,
        "max_depth": max_depth,
        "sha256": sha256_hex,
        "elapsed_ms": elapsed_ms,
    }


def main() -> None:
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates", "manifest.json")
    cert_path = sys.argv[1] if len(sys.argv) > 1 else default_cert
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    info = verify_certificate(cert_path, workers=workers)
    print(f"V1 PASS (SC=2^{SH}): R_n >= {info['q_num']}/{info['q_den']} (1261/2500 = 0.5044) CERTIFIED")
    print(f"  Slabs: {info['slabs']}, Leaves: {info['leaves']}, MaxDepth: {info['max_depth']}")
    print(f"  Rules: R0={info['rule_counts'][0]}, R1={info['rule_counts'][1]}, R2={info['rule_counts'][2]}, R3={info['rule_counts'][3]}")
    print(f"  M2 modes (8..10 Fam1, 11..13 Fam2): {info['m2_counts']}")
    print(f"  SHA256: {info['sha256']}")
    print(f"  Elapsed: {info['elapsed_ms']} ms")


if __name__ == "__main__":
    main()
