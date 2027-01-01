#!/usr/bin/env python3
"""
Algorithmically orthogonal pure-Python 3 stdlib zero-float verifier (V2, decimal
fixed-point scale BASE = 10^15) for Turan's pure power sum constant C_42a uniform
lower bound:

    R_n >= 1261/2500 = 5044/10000 = 0.5044   for all n >= 1,
    hence  C_42 >= 1261/2500 = 0.5044.

Orthogonal design relative to V1:
  - Decimal fixed-point arithmetic at scale 10^15 (vs V1's binary 2^40),
    converting certificate 2^40 slab parameters outward into 10^-15 enclosures.
  - Independent class-based interval engine (`DecIv`), independent integer
    square root (binary-search / Newton), independent global identity checker.
  - Zero floats, zero `/`, zero `assert`, zero `math`, zero `fractions`,
    zero `decimal`, and zero shared non-`main` top-level definitions with V1.
"""

import gzip
import hashlib
import json
import lzma
import multiprocessing
import os
import sys
import time

DEC_SCALE = 10**15
CERT_BIN_SCALE = 1 << 40

TARGET_NUM = 5044
TARGET_DEN = 10000
COEFF_C_NUM = 96525
COEFF_C_DEN = 100000
T_UPPER_MICRO = 6223


def enforce(predicate: bool, detail: str) -> None:
    if not predicate:
        raise RuntimeError(detail)


def div_dn(num: int, den: int) -> int:
    return num // den


def div_up(num: int, den: int) -> int:
    return -((-num) // den)


def int_sqrt_dn(val: int) -> int:
    if val <= 0:
        return 0
    lo = 1 << ((val.bit_length() - 1) >> 1)
    hi = lo << 1
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid <= val:
            lo = mid
        else:
            hi = mid
    return lo


def int_sqrt_up(val: int) -> int:
    if val <= 0:
        return 0
    r = int_sqrt_dn(val)
    return r if r * r == val else r + 1


class DecIv:
    """Directed-rounding decimal interval [lo / 10^15, hi / 10^15]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        self.lo = lo
        self.hi = hi

    @staticmethod
    def rat(num: int, den: int) -> "DecIv":
        s = num * DEC_SCALE
        return DecIv(div_dn(s, den), div_up(s, den))

    @staticmethod
    def pt(val: int) -> "DecIv":
        return DecIv(val, val)

    @staticmethod
    def from_cert_u40(val_u40: int) -> "DecIv":
        s = val_u40 * DEC_SCALE
        return DecIv(div_dn(s, CERT_BIN_SCALE), div_up(s, CERT_BIN_SCALE))

    def plus(self, other: "DecIv") -> "DecIv":
        return DecIv(self.lo + other.lo, self.hi + other.hi)

    def minus(self, other: "DecIv") -> "DecIv":
        return DecIv(self.lo - other.hi, self.hi - other.lo)

    def neg(self) -> "DecIv":
        return DecIv(-self.hi, -self.lo)

    def nonneg(self) -> "DecIv":
        return DecIv(0 if self.lo < 0 else self.lo, 0 if self.hi < 0 else self.hi)

    def times(self, other: "DecIv") -> "DecIv":
        a0, a1 = self.lo, self.hi
        b0, b1 = other.lo, other.hi
        if a0 >= 0 and b0 >= 0:
            return DecIv(div_dn(a0 * b0, DEC_SCALE), div_up(a1 * b1, DEC_SCALE))
        prods = (a0 * b0, a0 * b1, a1 * b0, a1 * b1)
        return DecIv(div_dn(min(prods), DEC_SCALE), div_up(max(prods), DEC_SCALE))

    def square(self) -> "DecIv":
        a0, a1 = self.lo, self.hi
        if a0 >= 0:
            return DecIv(div_dn(a0 * a0, DEC_SCALE), div_up(a1 * a1, DEC_SCALE))
        if a1 <= 0:
            return DecIv(div_dn(a1 * a1, DEC_SCALE), div_up(a0 * a0, DEC_SCALE))
        p0 = a0 * a0
        p1 = a1 * a1
        return DecIv(0, div_up(p0 if p0 > p1 else p1, DEC_SCALE))

    def over_pos(self, denom: "DecIv") -> "DecIv":
        if denom.lo <= 0:
            raise RuntimeError("DecIv.over_pos requires strictly positive denominator")
        a0, a1 = self.lo, self.hi
        b0, b1 = denom.lo, denom.hi
        lo = div_dn(a0 * DEC_SCALE, b1) if a0 >= 0 else div_dn(a0 * DEC_SCALE, b0)
        hi = div_up(a1 * DEC_SCALE, b0) if a1 >= 0 else div_up(a1 * DEC_SCALE, b1)
        return DecIv(lo, hi)

    def sqrt_nn(self) -> "DecIv":
        a0 = 0 if self.lo < 0 else self.lo
        a1 = 0 if self.hi < 0 else self.hi
        return DecIv(int_sqrt_dn(a0 * DEC_SCALE), int_sqrt_up(a1 * DEC_SCALE))

    def sqrt_upper(self) -> int:
        if self.hi <= 0:
            return 0
        return int_sqrt_up(self.hi * DEC_SCALE)


class ConstEnv:
    """Precomputed decimal-scale constants for q = 5044/10000 = 1261/2500."""

    def __init__(self) -> None:
        self.q = DecIv.rat(TARGET_NUM, TARGET_DEN)
        self.q2 = DecIv.rat(TARGET_NUM * TARGET_NUM, TARGET_DEN * TARGET_DEN)
        self.r = DecIv.rat(1, 2).sqrt_nn()
        xi_n = 4 * TARGET_NUM * TARGET_NUM - TARGET_DEN * TARGET_DEN
        xi_d = 4 * TARGET_DEN * TARGET_DEN
        self.xi = DecIv.rat(xi_n, xi_d)
        self.c = DecIv.rat(COEFF_C_NUM, COEFF_C_DEN)
        self.one = DecIv.pt(DEC_SCALE)
        self.two = DecIv.pt(2 * DEC_SCALE)
        self.half = DecIv.pt(DEC_SCALE // 2)
        self.quarter = DecIv.pt(DEC_SCALE // 4)
        self.one_p_r = self.one.plus(self.r)
        self.one_m_r = self.one.minus(self.r)
        self.two_r = self.two.times(self.r)
        self.two_div_r = self.two.over_pos(self.r)
        self.r_plus_inv_r = self.r.plus(self.one.over_pos(self.r))

        self.inv108 = DecIv.rat(1, 108)
        self.f25_324 = DecIv.rat(25, 324)
        self.inv48 = DecIv.rat(1, 48)
        self.inv16 = DecIv.rat(1, 16)
        self.k29_1000 = DecIv.rat(29, 1000)
        self.c37_100 = DecIv.rat(37, 100)
        self.f19_100 = DecIv.rat(19, 100)

        t1 = self.r.plus(DecIv.rat(41, 500)).over_pos(DecIv.rat(5, 8))
        t2a = self.one.over_pos(self.one_m_r)
        t2b = DecIv.rat(2000, 533)
        self.c0_t2a = t2a
        self.c0_t2b = t2b
        self.c0_hi = t1.hi + (t2a.hi if t2a.hi > t2b.hi else t2b.hi)

        self.m2a_c = (DecIv.rat(1, 4), DecIv.rat(1, 2), DecIv.rat(3, 4), DecIv.rat(1, 1))
        self.m2a_v = (DecIv.rat(7, 48), DecIv.rat(1, 12), DecIv.rat(7, 48), DecIv.rat(1, 3))

        self.hb_nums = (24, 36, 44, 56, 68)
        self.m2b_nums = (48, 58, 68)
        q2_div_c = self.q2.over_pos(self.c)

        def build_sos(b_num: int):
            b0 = DecIv.rat(b_num, 100)
            poly = self.two.times(b0).minus(self.quarter.times(b0.square()))
            a_iv = self.quarter.times(q2_div_c.minus(poly.times(self.c)))
            return (a_iv, a_iv.neg(), self.quarter.times(b0))

        self.hb_params = tuple(build_sos(n) for n in self.hb_nums)
        self.m2b_params = tuple(build_sos(n) for n in self.m2b_nums)


ENV = ConstEnv()


def biv_add(p: dict, q: dict) -> dict:
    out = dict(p)
    for key, val in q.items():
        nv = out.get(key, 0) + val
        if nv == 0:
            out.pop(key, None)
        else:
            out[key] = nv
    return out


def biv_mul(p: dict, q: dict) -> dict:
    out = {}
    for (a1, b1), v1 in p.items():
        for (a2, b2), v2 in q.items():
            key = (a1 + a2, b1 + b2)
            nv = out.get(key, 0) + v1 * v2
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def biv_scale(p: dict, s: int) -> dict:
    return {} if s == 0 else {k: v * s for k, v in p.items()}


def biv_translate(p: dict, x0: int, y0: int) -> dict:
    # Binomial expansion using Pascal triangle (independent of V1's iterative poly multiply)
    max_d = 0
    for a, b in p:
        if a > max_d:
            max_d = a
        if b > max_d:
            max_d = b
    pascal = [[1]]
    for n in range(1, max_d + 1):
        row = [1]
        for k in range(1, n):
            row.append(pascal[n - 1][k - 1] + pascal[n - 1][k])
        row.append(1)
        pascal.append(row)
    out = {}
    for (a, b), coeff in p.items():
        for i in range(a + 1):
            ca = pascal[a][i] * (x0 ** (a - i))
            for j in range(b + 1):
                cb = pascal[b][j] * (y0 ** (b - j))
                key = (i, j)
                nv = out.get(key, 0) + coeff * ca * cb
                if nv == 0:
                    out.pop(key, None)
                else:
                    out[key] = nv
    return out


def check_coupled_theorem(
    cn: int, cd: int, ln: int, ld: int, kn: int, kd: int,
    mm_n: int, mm_d: int, s1a: int, s1b: int, s2a: int, s2b: int,
    g2a_div: int, tag: str
) -> None:
    D = 6 * cd * cd * ld * ld * kd
    dn = cn * ld + ln * cd
    dd = cd * ld

    M = {(1, 0): 1}
    R = {(0, 1): 1}
    K = {(1, 0): 1, (0, 1): 1}
    K2 = biv_mul(K, K)
    M2 = {(2, 0): 1}
    M_1 = {(1, 0): 1, (0, 0): -1}

    s2_6 = biv_mul(R, {(2, 0): 6, (1, 1): 6, (0, 2): 2, (1, 0): -6, (0, 1): -3, (0, 0): 1})
    s1_2 = biv_mul(R, {(1, 0): 2, (0, 1): 1, (0, 0): -1})

    t1 = biv_add(
        biv_add(biv_scale(s2_6, D // 6), biv_scale(biv_mul(K, s1_2), -((D * dn) // dd))),
        biv_scale(biv_mul(K2, R), (D * dn * dn) // (dd * dd)),
    )
    t2 = biv_add(
        biv_scale(biv_mul(K, biv_mul(R, {(1, 0): 2, (0, 1): 1, (0, 0): 1})), (D * ln) // (2 * ld)),
        biv_scale(biv_mul(K2, R), -((2 * D * ln * dn) // (ld * dd))),
    )
    t3 = biv_scale(biv_mul(K2, R), (2 * D * ln * ln) // (ld * ld))
    C_D = biv_add(biv_scale(biv_mul(K2, R), (D * kn) // kd), biv_scale(biv_add(biv_add(t1, t2), t3), -1))

    D_B = cd * ld * ld
    B_DB = biv_add(
        biv_add(
            biv_scale(biv_mul(M, M_1), (D_B * ln) // ld),
            biv_scale(biv_mul(K, M_1), -((2 * D_B * ln * dn) // (ld * dd))),
        ),
        biv_scale(biv_mul(K, {(1, 0): 2, (0, 0): -1}), (D_B * ln * ln) // (ld * ld)),
    )

    # m = 1
    B1 = {}
    for (_, b), v in B_DB.items():
        B1[(0, b)] = B1.get((0, b), 0) + v
    B1_sh = biv_translate(B1, 0, 1)
    enforce(all(v >= 0 for v in B1_sh.values()) and B1_sh.get((0, 0), 0) > 0, f"{tag}: m=1 B1 failed")

    C1 = {}
    for (_, b), v in C_D.items():
        C1[(0, b)] = C1.get((0, b), 0) + v
    hn, hd = 0, 1
    for rv in range(1, 5):
        hn = hn * rv + hd
        hd *= rv
        bv = sum(v * (rv**b) for (_, b), v in B1.items())
        cv = sum(v * (rv**b) for (_, b), v in C1.items())
        enforce(bv * (rv + 1) * hn * D + cv * D_B * hd > 0, f"{tag}: m=1 r={rv} failed")

    q1 = biv_add(biv_scale(biv_mul({(0, 1): 1, (0, 0): 1}, B1), 2 * D), biv_scale(C1, D_B))
    q1_sh = biv_translate(q1, 0, 5)
    enforce(all(v >= 0 for v in q1_sh.values()) and q1_sh.get((0, 0), 0) > 0, f"{tag}: m=1 r>=5 failed")

    # m >= 2, Case 2a (SOS)
    G2a_full = biv_add(
        biv_add(
            biv_scale(biv_mul(K2, biv_mul(M_1, biv_mul(R, R))), (D * ln * ln) // (ld * ld)),
            biv_scale(biv_mul(K, biv_mul(M, biv_mul(R, B_DB))), D // D_B),
        ),
        biv_mul(M2, C_D),
    )
    enforce(all(j >= 1 for (_, j) in G2a_full), f"{tag}: G2a not div by r")
    G2a_sh_D = biv_translate({(i, j - 1): v for (i, j), v in G2a_full.items()}, 2, 1)
    q_div = D // g2a_div
    enforce(q_div * g2a_div == D and all(v % q_div == 0 for v in G2a_sh_D.values()), f"{tag}: G2a div mismatch")
    G2a_sh = {k: v // q_div for k, v in G2a_sh_D.items()}

    l1 = {(1, 0): s1a, (0, 1): -s1b}
    l2 = {(1, 0): s2a, (0, 1): -s2b}
    sos = biv_add(biv_mul(biv_mul(M, R), biv_mul(l1, l1)), biv_mul(R, biv_mul(l2, l2)))
    rem2a = biv_add(G2a_sh, biv_scale(sos, -1))
    enforce(all(v >= 0 for v in rem2a.values()) and rem2a.get((0, 0), 0) > 0, f"{tag}: G2a SOS failed")

    # m >= 2, Case 2b (Positivstellensatz)
    G2b_s = biv_add(
        biv_scale(biv_mul(M_1, C_D), 4 * ln * ln * D_B * D_B * mm_d),
        biv_scale(biv_mul(B_DB, B_DB), -(D * ld * ld * mm_d)),
    )
    D_s = biv_add(
        biv_scale(biv_mul(K, biv_mul(M_1, R)), 2 * ln * ln * D * D_B * D_B),
        biv_scale(biv_mul(M, B_DB), D * D_B * ld * ld),
    )
    rem2b = biv_translate(biv_add(G2b_s, biv_scale(biv_mul(M, D_s), -mm_n)), 2, 1)
    enforce(all(v >= 0 for v in rem2b.values()) and rem2b.get((0, 0), 0) > 0, f"{tag}: G2b Positivstellensatz failed")


def audit_global_theorems() -> None:
    # 1. h >= c induction inequality
    enforce(
        TARGET_NUM * TARGET_NUM * (COEFF_C_DEN**4)
        < 4 * (COEFF_C_NUM**2) * (COEFF_C_DEN**2 - COEFF_C_NUM**2) * (TARGET_DEN**2),
        "Global induction inequality failed",
    )
    # 2. t_max < 6223 / 10^6
    enforce(
        2 * ((2 * TARGET_NUM - TARGET_DEN) ** 2) * (10**12)
        < (T_UPPER_MICRO**2) * ((2 * TARGET_DEN) ** 2),
        "Global t_max bound failed",
    )
    # 3. alpha = 5/8, lam = 41/500 condition
    lhs = DecIv.rat(41, 500).times(ENV.r).plus(ENV.xi.sqrt_nn())
    enforce(lhs.hi <= DecIv.rat(1, 8).lo, "Global alpha=5/8 check failed")
    # 4. 2000/533 > 1/(1 - r)
    enforce(ENV.c0_t2b.lo > ENV.c0_t2a.hi, "Global 2000/533 check failed")
    # 5. cHarm(100) exact big-int check + polynomial monotonicity/step check
    def binom(n: int, k: int) -> int:
        v = 1
        for i in range(k):
            v = v * (n - i) // (i + 1)
        return v

    p1 = [binom(5, a) for a in range(6)]
    rhs = [binom(8, a) * (8**a) * (5 ** (8 - a)) for a in range(9)]
    for a in range(9):
        lhs_m = (8**8) * p1[a - 3] if a >= 3 else 0
        enforce(rhs[a] - lhs_m >= 0, f"cHarm mono failed at {a}")
    p2 = [0] * 8
    for a in range(6):
        p2[a] += p1[a]
        p2[a + 2] += p1[a]
    diff = [((8**8) * p2[a - 1] if a >= 1 else 0) - rhs[a] for a in range(9)]
    for b in range(9):
        sb = sum(diff[a] * binom(a, b) for a in range(b, 9))
        enforce(sb >= 0, f"cHarm step failed at {b}")

    n_acc, d_acc = 1, 1
    for j in range(1, 101):
        n_acc *= 8 * j + 5
        d_acc *= 8 * j
    enforce(40 * (n_acc**8) <= 97 * (d_acc**8) * (101**4) * 99, "cHarm(100) failed")

    # 6. c = 5/9 SOS identity
    for m in range(1, 5):
        for r in range(1, 5):
            k = m + r
            lhs_s = 3 * (k**3) + 25 * (k**2) * r - 4 * sum((9 * j - 5 * k) ** 2 for j in range(m, k))
            rhs_s = 3 * ((m - 1) * ((m - 5 * r) ** 2) + m * m + 38 * m * r + 19 * r * (r - 1) + r)
            enforce(lhs_s == rhs_s and rhs_s > 0, "c=5/9 SOS failed")

    # 7. B0 in (0, 8)
    for b_num in ENV.hb_nums + ENV.m2b_nums:
        enforce(0 < b_num < 800, "B0 out of range")

    # 8. Both new Free-Gauge Coupled (h, M_2) variance theorems (K_var = 29/1000)
    check_coupled_theorem(57, 100, 3, 10, 29, 1000, 3, 50, 53, 51, 50, 50, 30000, "Fam1")
    check_coupled_theorem(29, 50, 7, 25, 29, 1000, 2, 25, 38, 34, 50, 34, 15000, "Fam2")


def validate_slab_meta(t_lo_u: int, t_hi_u: int, i_hi_u40: int, v_lo_u40: int, v_hi_u40: int) -> None:
    enforce(t_lo_u < t_hi_u, "Slab t_lo >= t_hi")
    enforce(i_hi_u40 >= 0, "Negative iHi")
    # Exact big-int check on iHi_dec = i_hi_u40 / 2^40:
    # (i_hi_u40 / 2^40)^5 >= (97/40) * ((ENV.c0_hi / 10^15) * (t_hi_u / 10^6))^8
    if i_hi_u40 < (CERT_BIN_SCALE >> 1):
        lhs = 40 * (i_hi_u40**5) * (DEC_SCALE**8) * (10**48)
        rhs = 97 * (CERT_BIN_SCALE**5) * ((ENV.c0_hi * t_hi_u) ** 8)
        enforce(lhs >= rhs, "Decimal iHi exact check failed")

    # v bounds check in 10^15
    enforce(0 < v_lo_u40 <= v_hi_u40, "Invalid vLo/vHi")
    i_hi_dec = DecIv.from_cert_u40(i_hi_u40)
    v_lo_dec = DecIv.from_cert_u40(v_lo_u40)
    v_hi_dec = DecIv.from_cert_u40(v_hi_u40)
    t_hi_iv = DecIv.rat(t_hi_u, 1000000)

    vh = ENV.r.plus(t_hi_iv).hi
    for _ in range(25):
        vh_iv = DecIv.pt(vh)
        dv = vh_iv.times(ENV.two.times(ENV.xi.times(vh_iv)).plus(ENV.two.times(t_hi_iv))).sqrt_nn()
        num = ENV.one.plus(dv).plus(t_hi_iv.over_pos(ENV.r)).plus(
            ENV.r.times(ENV.r.plus(t_hi_iv).times(DecIv.pt(i_hi_dec.hi)))
        )
        nxt = num.over_pos(ENV.r_plus_inv_r).hi
        if nxt < vh:
            vh = nxt
        else:
            break
    enforce(vh <= v_hi_dec.lo, "Decimal vHi fixed-point check failed")

    vh_iv = DecIv.pt(v_hi_dec.hi)
    dv_lo = vh_iv.times(ENV.two.times(ENV.xi.times(vh_iv)).plus(ENV.two.times(t_hi_iv))).sqrt_nn()
    v_lo_calc = ENV.one.minus(dv_lo).over_pos(ENV.r_plus_inv_r).lo
    enforce(v_lo_dec.hi <= v_lo_calc, "Decimal vLo check failed")

    # Outer-arc exclusion in 10^15
    t_iv = DecIv(div_dn(t_lo_u * DEC_SCALE, 1000000), div_up(t_hi_u * DEC_SCALE, 1000000))
    s_iv = ENV.r.plus(t_iv)
    r_v = s_iv.over_pos(DecIv(v_lo_dec.lo, v_hi_dec.hi))
    base_sq_lo = ENV.f19_100.times(r_v.square()).lo
    base_lo = int_sqrt_dn(base_sq_lo * DEC_SCALE) if base_sq_lo > 0 else 0
    shift_hi = DecIv.pt(i_hi_dec.hi).times(s_iv.plus(ENV.q)).over_pos(DecIv.pt(v_lo_dec.lo)).hi
    enforce(base_lo - shift_hi > ENV.q.hi, "Decimal outer-arc exclusion failed")


def eval_m2_bound(mode: int, s: DecIv, v: DecIv, v_m: DecIv, m_norm: DecIv, gam_m: DecIv,
                  inv_k: DecIv, t_iv: DecIv, h: DecIv, q0_hi: int, rem_hi: int, w_sub_lo: int, t_term_hi: int) -> int:
    if mode == 0:
        return m_norm.hi
    if mode == 1 or mode == 7:
        rg = ENV.r.times(gam_m)
        if rg.lo <= 0:
            return m_norm.hi
        cg = ENV.two.over_pos(rg)
        vf = (s.times(ENV.inv108).plus(v_m.times(ENV.f25_324))
              if mode == 1 else s.times(ENV.inv48).plus(v_m.times(ENV.inv16)))
        rn = 0 if rem_hi < 0 else rem_hi
        sq = vf.times(DecIv.pt(rn)).sqrt_upper()
        base = DEC_SCALE - w_sub_lo + t_term_hi
        num = DecIv(base + div_dn(cg.lo * sq, DEC_SCALE), base + div_up(cg.hi * sq, DEC_SCALE))
        den = DecIv(DEC_SCALE + cg.lo, DEC_SCALE + cg.hi)
        return num.over_pos(den).hi
    if 8 <= mode <= 13:
        is_f2 = mode >= 11
        bi = mode - 11 if is_f2 else mode - 8
        a_iv, neg_a_iv, b4_iv = ENV.m2b_params[bi]
        rg = ENV.r.times(gam_m)
        if rg.lo <= 0:
            return m_norm.hi
        denom = DecIv(DEC_SCALE + rg.lo, DEC_SCALE + rg.hi)
        c_rd = neg_a_iv.over_pos(denom)
        if c_rd.lo <= 0:
            return m_norm.hi
        c_v = a_iv.over_pos(denom).plus(b4_iv)
        cv_pos = c_v.hi if c_v.hi > 0 else 0
        t_div_v = t_iv.over_pos(v)
        d_fac = DecIv(ENV.c37_100.lo + inv_k.lo, ENV.c37_100.hi + inv_k.hi)
        term_d = c_rd.times(d_fac.times(t_div_v)).hi
        one_m_h_lo = DEC_SCALE - h.hi
        num_lin = cv_pos + term_d - one_m_h_lo
        crd_r = c_rd.times(ENV.r)
        if crd_r.lo <= 0:
            return m_norm.hi
        lin_sc = v.over_pos(crd_r)
        if num_lin >= 0:
            lin_hi = div_up(num_lin * lin_sc.hi, DEC_SCALE)
        else:
            lin_hi = div_up(num_lin * lin_sc.lo, DEC_SCALE)
        rn = 0 if rem_hi < 0 else rem_hi
        sq = ENV.k29_1000.times(v_m.times(DecIv.pt(rn))).sqrt_upper()
        lam_t = div_up(7 * lin_hi, 25) if is_f2 else div_up(3 * lin_hi, 10)
        b2_hi = sq + lam_t
        cg = ENV.two.over_pos(rg)
        cg_b2 = cg.times(DecIv.pt(b2_hi))
        base = DEC_SCALE - w_sub_lo + t_term_hi
        num = DecIv(base + cg_b2.lo, base + cg_b2.hi)
        den = DecIv(DEC_SCALE + cg.lo, DEC_SCALE + cg.hi)
        return num.over_pos(den).hi
    if mode == 2:
        vf = s.times(ENV.inv48).plus(v_m.times(ENV.inv16))
        q0p = 0 if q0_hi < 0 else q0_hi
        sq = vf.times(DecIv.pt(q0p)).sqrt_upper()
        lin = ENV.half.times(gam_m.minus(ENV.r).times(v_m))
        return div_up(DEC_SCALE - w_sub_lo + t_term_hi + 4 * (lin.hi + sq), 5)
    if 3 <= mode <= 6:
        k = mode - 3
        q0p = 0 if q0_hi < 0 else q0_hi
        sq = s.times(ENV.m2a_v[k]).times(DecIv.pt(q0p)).sqrt_upper()
        lin = ENV.m2a_c[k].times(gam_m.minus(ENV.r).times(v_m))
        return div_up(DEC_SCALE - w_sub_lo + t_term_hi + 4 * (lin.hi + sq), 5)
    raise RuntimeError(f"Unknown m2 mode {mode}")


def slice_dyadic(rng: DecIv, idx: int, sh: int) -> DecIv:
    w = rng.hi - rng.lo
    lo = rng.lo + ((w * idx) >> sh)
    hi = rng.lo + ((w * (idx + 1) + ((1 << sh) - 1)) >> sh)
    return DecIv(lo, hi)


def check_box_dec(ranges, idx, sh, rule: int, h_mode: int, m2_mode: int,
                  ex: int, ey: int, m0x: int, m0y: int) -> bool:
    v = slice_dyadic(ranges[0], idx[0], sh[0])
    inv_k = slice_dyadic(ranges[1], idx[1], sh[1])
    th = slice_dyadic(ranges[2], idx[2], sh[2])
    z = slice_dyadic(ranges[3], idx[3], sh[3])
    u_re = slice_dyadic(ranges[4], idx[4], sh[4])
    h = slice_dyadic(ranges[5], idx[5], sh[5])
    y_im = slice_dyadic(ranges[6], idx[6], sh[6])
    t_iv = slice_dyadic(ranges[7], idx[7], sh[7])

    s = ENV.r.plus(t_iv)

    c_eta = ENV.one_m_r.times(s.plus(ENV.q))
    th_lb2 = div_dn(t_iv.lo * DEC_SCALE, 2 * (c_eta.hi + t_iv.hi))
    th_min = inv_k.lo if inv_k.lo > th_lb2 else th_lb2
    if th.hi < th_min:
        return rule == 0
    if th.lo < th_min:
        th = DecIv(th_min, th.hi)

    s_inv_k = s.times(inv_k)
    v_m = v.minus(s_inv_k)
    if v_m.hi <= 0:
        return rule == 0
    if v_m.lo <= 0:
        return False

    v_div_r = v.over_pos(ENV.r)
    th_t_div_r = th.times(t_iv).over_pos(ENV.r)
    m_norm = DecIv(DEC_SCALE - v_div_r.hi + th_t_div_r.lo, DEC_SCALE - v_div_r.lo + th_t_div_r.hi)
    if m_norm.hi <= 0:
        return rule == 0
    if m_norm.lo <= 0:
        return False

    gam_m = m_norm.over_pos(v_m)
    if gam_m.lo <= 0:
        return False

    one_m_th = DecIv(DEC_SCALE - th.hi, DEC_SCALE - th.lo)
    th_m_ik = th.minus(inv_k).nonneg()
    q0_t1 = ENV.two.times(ENV.xi.times(v_m))
    q0_t2 = ENV.two.times(one_m_th.times(t_iv))
    q0_t3 = ENV.two.times(ENV.q2.times(ENV.one_p_r.times(th_m_ik.times(t_iv))))
    q0 = q0_t1.plus(q0_t2).minus(q0_t3)

    rpv = ENV.r_plus_inv_r.times(v)
    rsinv = ENV.r.times(s_inv_k)
    diff_m = DecIv(
        DEC_SCALE - rpv.hi + th_t_div_r.lo + rsinv.lo,
        DEC_SCALE - rpv.lo + th_t_div_r.hi + rsinv.hi,
    )
    rem_num = q0.minus(diff_m.square().over_pos(v_m))
    if rem_num.hi < 0:
        return rule == 0

    if h_mode != -1:
        if h_mode < 0 or h_mode >= len(ENV.hb_params):
            return False
        a_iv, neg_a_iv, b4_iv = ENV.hb_params[h_mode]
        rg = ENV.r.times(gam_m)
        denom = DecIv(DEC_SCALE + rg.lo, DEC_SCALE + rg.hi)
        c_v = a_iv.over_pos(denom).plus(b4_iv)
        cv_pos = c_v.hi if c_v.hi > 0 else 0
        c_rd = neg_a_iv.over_pos(denom)
        a_lo = -c_rd.lo if c_rd.lo < 0 else c_rd.lo
        a_hi = -c_rd.hi if c_rd.hi < 0 else c_rd.hi
        crd_abs = a_lo if a_lo > a_hi else a_hi
        crd_pos = c_rd.hi if c_rd.hi > 0 else 0
        rn = 0 if rem_num.hi < 0 else rem_num.hi
        sq_vm_rn = v_m.times(DecIv.pt(rn)).sqrt_upper()
        r_sq_v = ENV.r.times(DecIv.pt(sq_vm_rn)).over_pos(v).hi
        d_tv = DecIv(ENV.c37_100.lo + inv_k.lo, ENV.c37_100.hi + inv_k.hi).times(t_iv.over_pos(v)).hi
        h_lb = DEC_SCALE - (cv_pos + div_up(crd_abs * r_sq_v, DEC_SCALE) + div_up(crd_pos * d_tv, DEC_SCALE))
        if h.hi < h_lb:
            return rule == 0
        if h_lb > h.lo:
            h = DecIv(h_lb, h.hi)

    p_val = ENV.q2.minus(ENV.half.times(s.square()))
    if p_val.hi <= 0:
        return rule == 0
    if rule == 0:
        return False

    p_nn = DecIv(0 if p_val.lo < 0 else p_val.lo, p_val.hi)
    two_zp = ENV.two.times(z.times(p_nn))
    u_sq2 = u_re.times(two_zp.sqrt_nn())
    re_mu = s.plus(u_sq2).over_pos(ENV.two_r)
    u_sq = u_re.square()
    im_mu = ENV.half.times(s.minus(u_sq2).square()).plus(
        DecIv(DEC_SCALE - u_sq.hi, DEC_SCALE - u_sq.lo).times(two_zp)
    ).sqrt_nn()

    y_im_sq = y_im.square()
    y_re = DecIv(DEC_SCALE - y_im_sq.hi, DEC_SCALE - y_im_sq.lo).sqrt_nn()
    r_v = s.over_pos(v)
    tau_k = inv_k.over_pos(v)

    smu_re = s.minus(ENV.r.times(re_mu))
    smu_im = ENV.r.times(im_mu).neg()
    ysmu_re = y_re.times(smu_re).minus(y_im.times(smu_im))
    ysmu_im = y_re.times(smu_im).plus(y_im.times(smu_re))
    rvy_re = r_v.times(y_re)
    rvy_im = r_v.times(y_im)
    tk_re = tau_k.times(ysmu_re)
    tk_im = tau_k.times(ysmu_im)
    w0_re = DecIv(2 * h.lo - rvy_re.hi - tk_re.hi, 2 * h.hi - rvy_re.lo - tk_re.lo)
    w0_im = DecIv(-rvy_im.hi - tk_im.hi, -rvy_im.lo - tk_im.lo)
    w0_sq = w0_re.square().plus(w0_im.square())
    if rule == 1:
        return w0_sq.lo > ENV.q2.hi

    th_t = th.times(t_iv)
    w_base = v.minus(th_t).over_pos(ENV.r).lo
    if w_base < 0:
        w_base = 0
    w_sub_lo = div_dn(w_base * inv_k.lo, DEC_SCALE)
    v1_sub = ENV.two_div_r.times(s.minus(v).nonneg().times(inv_k)).lo
    if v1_sub > 0:
        w_sub_lo += v1_sub

    min_ht = th.hi if th.hi < (DEC_SCALE // 2) else (DEC_SCALE // 2)
    t_term_hi = ENV.two.times(DecIv.pt(min_ht).times(DecIv.pt(t_iv.hi))).over_pos(ENV.r).hi

    m2_hi = eval_m2_bound(m2_mode, s, v, v_m, m_norm, gam_m, inv_k, t_iv, h, q0.hi, rem_num.hi, w_sub_lo, t_term_hi)

    rhy_re = r_v.minus(h.times(y_re))
    rhy_im = h.times(y_im).neg()
    vh_iv = v.times(h)
    vrhy_re = s.minus(vh_iv.times(y_re))
    vrhy_im = vh_iv.times(y_im).neg()
    vd_sq_lo = vrhy_re.square().plus(vrhy_im.square()).lo
    if vd_sq_lo < 0:
        vd_sq_lo = 0
    sig2_hi = DecIv(DEC_SCALE - z.hi, DEC_SCALE - z.lo).times(p_nn).hi
    if sig2_hi < 0:
        sig2_hi = 0
    rad_hi = m2_hi - vd_sq_lo
    if rad_hi < 0:
        rad_hi = 0

    rem_var = rem_num.nonneg().over_pos(v)
    s_tk = s.times(tau_k)
    sc_v = DecIv(0 if DEC_SCALE - s_tk.hi < 0 else DEC_SCALE - s_tk.hi, DEC_SCALE - s_tk.lo)
    bu_hi = tau_k.times(s.times(ENV.q)).hi
    sr_hi = DecIv(div_dn(sig2_hi * rad_hi, DEC_SCALE), div_up(sig2_hi * rad_hi, DEC_SCALE)).sqrt_upper()
    b_hi = DecIv(div_dn(sc_v.lo * sr_hi, DEC_SCALE), div_up(sc_v.hi * sr_hi, DEC_SCALE)).over_pos(m_norm).hi + bu_hi
    vm_mn = v_m.over_pos(m_norm)
    k_hi = div_up(vm_mn.hi * rem_var.sqrt_upper(), DEC_SCALE)
    if k_hi < 0:
        k_hi = 0

    fac1 = vm_mn.times(ENV.r)
    c1_re = fac1.times(re_mu.times(rhy_re).minus(im_mu.times(rhy_im)))
    c1_im = fac1.times(re_mu.times(rhy_im).plus(im_mu.times(rhy_re)))
    c2_re = h.times(w0_re)
    c2_im = h.times(w0_im)
    h_sq = h.square()
    r2_hi = DecIv(DEC_SCALE - h_sq.hi, DEC_SCALE - h_sq.lo).times(ENV.q2.minus(w0_sq)).nonneg().sqrt_upper()

    if rule == 2:
        dist = c1_re.minus(c2_re).square().plus(c1_im.minus(c2_im).square()).sqrt_nn()
        c2_norm = c2_re.square().plus(c2_im.square()).sqrt_nn()
        m_min = c2_norm.lo - r2_hi
        if m_min < 0:
            m_min = 0
        sq_t = ENV.q2.minus(DecIv.pt(m_min).square()).nonneg().sqrt_upper()
        k_term = div_up(k_hi * sq_t, DEC_SCALE)
        return dist.lo - r2_hi - b_hi - k_term > 0

    if rule == 3:
        if ex == 0 and ey == 0:
            return False
        e_norm = DecIv.rat(ex * ex + ey * ey, 100000000).sqrt_nn()
        if e_norm.lo <= 0:
            return False
        e_re = DecIv.rat(ex, 10000).over_pos(e_norm)
        e_im = DecIv.rat(ey, 10000).over_pos(e_norm)
        m0_re = DecIv.rat(m0x, 10000)
        m0_im = DecIv.rat(m0y, 10000)
        s0_sq = ENV.q2.minus(m0_re.square().plus(m0_im.square()))
        if s0_sq.lo <= 0:
            return False
        s0 = s0_sq.sqrt_nn()
        if s0.lo <= 0:
            return False
        ks = DecIv.pt(k_hi).over_pos(s0)
        w_re = e_re.minus(ks.times(m0_re))
        w_im = e_im.minus(ks.times(m0_im))
        w_norm = w_re.square().plus(w_im.square()).sqrt_nn()
        term1 = c1_re.times(e_re).plus(c1_im.times(e_im))
        term2 = c2_re.times(w_re).plus(c2_im.times(w_im))
        term3 = ks.times(ENV.q2)
        term4_hi = div_up(r2_hi * w_norm.hi, DEC_SCALE)
        return term1.lo - term2.hi - term3.hi - term4_hi - b_hi > 0

    return False


def stream_slab_dec(s_idx: int, hdr: str, line_iter):
    parts = hdr.split()
    enforce(len(parts) == 6 and parts[0] == "SLAB", f"Slab {s_idx}: invalid header")
    t_lo_u = int(parts[1])
    t_hi_u = int(parts[2])
    i_hi_u40 = int(parts[3])
    v_lo_u40 = int(parts[4])
    v_hi_u40 = int(parts[5])
    validate_slab_meta(t_lo_u, t_hi_u, i_hi_u40, v_lo_u40, v_hi_u40)

    v_lo_d = DecIv.from_cert_u40(v_lo_u40).lo
    v_hi_d = DecIv.from_cert_u40(v_hi_u40).hi
    i_hi_d = DecIv.from_cert_u40(i_hi_u40).hi
    t_iv = DecIv(div_dn(t_lo_u * DEC_SCALE, 1000000), div_up(t_hi_u * DEC_SCALE, 1000000))
    y_lim = (44 * DEC_SCALE) // 100
    ranges = (
        DecIv(v_lo_d, v_hi_d),
        DecIv(0, i_hi_d),
        DecIv(0, DEC_SCALE),
        DecIv(0, DEC_SCALE),
        DecIv(-DEC_SCALE, DEC_SCALE),
        DecIv(ENV.c.lo, DEC_SCALE),
        DecIv(-y_lim, y_lim),
        t_iv,
    )

    stack = [([0] * 8, [0] * 8, 0)]
    leaves = 0
    rc = [0, 0, 0, 0]
    max_d = 0
    pos = 0

    for raw in line_iter:
        s = raw.strip()
        if not s:
            continue
        enforce(bool(stack), f"Slab {s_idx}: trailing lines after complete tree")
        tok = s.split()
        pos += 1
        idx, sh, depth = stack.pop()
        if depth > max_d:
            max_d = depth
        if tok[0] == "S":
            enforce(len(tok) == 2, f"Slab {s_idx}: bad S token")
            dim = int(tok[1])
            enforce(0 <= dim < 8, f"Slab {s_idx}: dim out of range")
            r_idx = list(idx)
            r_sh = list(sh)
            r_sh[dim] += 1
            r_idx[dim] = (idx[dim] << 1) | 1
            l_idx = list(idx)
            l_sh = list(sh)
            l_sh[dim] += 1
            l_idx[dim] = idx[dim] << 1
            stack.append((r_idx, r_sh, depth + 1))
            stack.append((l_idx, l_sh, depth + 1))
        elif tok[0] == "L":
            rule = int(tok[1])
            if rule == 0 or rule == 1:
                enforce(len(tok) == 3, f"Slab {s_idx}: bad L0/1")
                hm = int(tok[2])
                m2m = 0
                ex = ey = m0x = m0y = 0
            elif rule == 2:
                enforce(len(tok) == 4, f"Slab {s_idx}: bad L2")
                hm = int(tok[2])
                m2m = int(tok[3])
                ex = ey = m0x = m0y = 0
            elif rule == 3:
                enforce(len(tok) == 8, f"Slab {s_idx}: bad L3")
                hm = int(tok[2])
                m2m = int(tok[3])
                ex = int(tok[4])
                ey = int(tok[5])
                m0x = int(tok[6])
                m0y = int(tok[7])
            else:
                raise RuntimeError(f"Slab {s_idx}: unknown rule {rule}")
            ok = check_box_dec(ranges, idx, sh, rule, hm, m2m, ex, ey, m0x, m0y)
            enforce(ok, f"Slab {s_idx}: leaf rejected at line {pos}, rule={rule}, h={hm}, m2={m2m}")
            leaves += 1
            rc[rule] += 1
        else:
            raise RuntimeError(f"Slab {s_idx}: unknown token {tok[0]}")

    enforce(not stack, f"Slab {s_idx}: unexpected EOF ({len(stack)} open boxes)")
    return (s_idx, t_lo_u, t_hi_u, leaves, rc, max_d)


def run_slab_worker(payload):
    s_idx, hdr, lines = payload
    return stream_slab_dec(s_idx, hdr, lines)


def run_slab_file_dec(payload):
    s_idx, path, expected_sha = payload
    h_obj = hashlib.sha256()
    with open(path, "rb") as fb:
        while True:
            buf = fb.read(1 << 20)
            if not buf:
                break
            h_obj.update(buf)
    if expected_sha:
        enforce(h_obj.hexdigest() == expected_sha, f"Slab {s_idx}: sha256 mismatch")
    opener = lzma.open if path.endswith(".xz") else (gzip.open if path.endswith(".gz") else open)
    with opener(path, "rt", encoding="ascii") as f:
        hdr = f.readline().strip()
        return stream_slab_dec(s_idx, hdr, f)


def check_certificate_dec(cert_path: str, procs: int = 0) -> dict:
    t0 = time.monotonic_ns()
    audit_global_theorems()

    h_obj = hashlib.sha256()
    with open(cert_path, "rb") as fb:
        while True:
            buf = fb.read(1 << 20)
            if not buf:
                break
            h_obj.update(buf)
    digest = h_obj.hexdigest()

    if cert_path.endswith(".json"):
        with open(cert_path, "r", encoding="utf-8") as mf:
            meta = json.load(mf)
        enforce(meta.get("format") == "C42A_LB_CERT_SLABS_V1", "Bad manifest format")
        enforce(meta.get("q_num") == TARGET_NUM and meta.get("q_den") == TARGET_DEN, "Manifest q mismatch")
        base_dir = os.path.dirname(os.path.abspath(cert_path))
        entries = meta.get("slabs", [])
        enforce(len(entries) == meta.get("num_slabs"), "Manifest slab count mismatch")
        jobs = [
            (int(e["index"]), os.path.join(base_dir, e["file"]), str(e.get("sha256", "")))
            for e in entries
        ]
        if procs <= 0:
            procs = min(len(jobs), os.cpu_count() or 1)
        if procs > 1 and len(jobs) > 1:
            with multiprocessing.Pool(processes=procs) as pool:
                res = pool.map(run_slab_file_dec, jobs)
        else:
            res = [run_slab_file_dec(j) for j in jobs]
        num_slabs = len(jobs)
    else:
        opener = lzma.open if cert_path.endswith(".xz") else (gzip.open if cert_path.endswith(".gz") else open)
        slabs = []
        with opener(cert_path, "rt", encoding="ascii") as f:
            hdr = f.readline().strip().split()
            enforce(len(hdr) == 4 and hdr[0] == "C42A_LB_CERT", "Bad top header")
            enforce(int(hdr[1]) == TARGET_NUM and int(hdr[2]) == TARGET_DEN, "Target q mismatch")
            expected_slabs = int(hdr[3])
            cur_hdr = None
            cur_lines = []
            for raw in f:
                s = raw.strip()
                if not s:
                    continue
                if s.startswith("SLAB "):
                    if cur_hdr is not None:
                        slabs.append((len(slabs), cur_hdr, cur_lines))
                    cur_hdr = s
                    cur_lines = []
                else:
                    cur_lines.append(s)
            if cur_hdr is not None:
                slabs.append((len(slabs), cur_hdr, cur_lines))
        enforce(len(slabs) == expected_slabs, "Slab count mismatch")
        if procs <= 0:
            procs = min(len(slabs), os.cpu_count() or 1)
        if procs > 1 and len(slabs) > 1:
            with multiprocessing.Pool(processes=procs) as pool:
                res = pool.map(run_slab_worker, slabs)
        else:
            res = [run_slab_worker(s) for s in slabs]
        num_slabs = len(slabs)

    res.sort(key=lambda x: x[0])
    cursor = 0
    tot_leaves = 0
    tot_rc = [0, 0, 0, 0]
    max_d = 0
    for s_idx, t_lo_u, t_hi_u, leaves, rc, md in res:
        enforce(t_lo_u == cursor, f"Non-contiguous slab {s_idx}: {t_lo_u} != {cursor}")
        cursor = t_hi_u
        tot_leaves += leaves
        for i in range(4):
            tot_rc[i] += rc[i]
        if md > max_d:
            max_d = md
    enforce(cursor >= T_UPPER_MICRO, f"Coverage short: {cursor} < {T_UPPER_MICRO}")

    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    return {
        "q_num": TARGET_NUM,
        "q_den": TARGET_DEN,
        "slabs": num_slabs,
        "leaves": tot_leaves,
        "rule_counts": tot_rc,
        "max_depth": max_d,
        "sha256": digest,
        "elapsed_ms": elapsed_ms,
    }


def main() -> None:
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates", "manifest.json")
    cert_path = sys.argv[1] if len(sys.argv) > 1 else default_cert
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    info = check_certificate_dec(cert_path, procs=procs)
    print(f"V2 PASS (decimal scale 10^15): R_n >= {info['q_num']}/{info['q_den']} (1261/2500 = 0.5044) CERTIFIED")
    print(f"  Slabs: {info['slabs']}, Leaves: {info['leaves']}, MaxDepth: {info['max_depth']}")
    print(f"  Rules: R0={info['rule_counts'][0]}, R1={info['rule_counts'][1]}, R2={info['rule_counts'][2]}, R3={info['rule_counts'][3]}")
    print(f"  SHA256: {info['sha256']}")
    print(f"  Elapsed: {info['elapsed_ms']} ms")


if __name__ == "__main__":
    main()
