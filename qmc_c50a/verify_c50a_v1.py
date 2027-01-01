#!/usr/bin/env python3
"""
Standalone pure-Python 3 stdlib zero-float verifier (V1, binary scale 2^96,
Stormer-Gauss pi, left-to-right adaptive rational DFS) for Quantum Max Cut
approximation ratio lower bound C_50a:

    C_50a >= claimed_lb   (e.g., 625827/1000000 = 0.625827)

Zero floats, zero `/` (ast.Div), zero `assert`, zero `math`/`decimal`/external libs.
Verifies:
  1. Exact 8x8 Z[i] Pauli triangle positivity identity D = D^* and D^2 = 6D.
  2. Exact 4x4 Z[i] Bell-basis rank-1 equal-norm partial-singlet identities.
  3. Exact Pythagorean tangent frames and Bloch triples, strict JSON (no floats/NaN).
  4. Gap-free left-to-right adaptive rational coverage of s in [-1, 1/3] with
     Parseval-bounded Mehler-Hermite series for exp_unif and hyb_ps_unif.
"""

from fractions import Fraction
from functools import lru_cache
import hashlib
import json
import os
import sys
import time

BIN_SH = 96
BIN_SC = 1 << BIN_SH
BIN_COEFF_SH = 104
BIN_COEFF = 1 << BIN_COEFF_SH


def must(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def forbid_float(tok: str) -> None:
    raise ValueError(f"Float literal forbidden in exact JSON: {tok!r}")


def forbid_const(tok: str) -> None:
    raise ValueError(f"Non-finite constant forbidden in exact JSON: {tok!r}")


def load_exact_json(path: str):
    with open(path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    obj = json.loads(raw.decode("utf-8"), parse_float=forbid_float, parse_constant=forbid_const)
    return obj, digest


def q_div(a: Fraction, b: Fraction) -> Fraction:
    must(b != 0, "Zero denominator in q_div")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def to_dn(fr: Fraction, sc: int = BIN_SC) -> int:
    return (fr.numerator * sc) // fr.denominator


def to_up(fr: Fraction, sc: int = BIN_SC) -> int:
    return -((-(fr.numerator * sc)) // fr.denominator)


def mul_dn(a: int, b: int) -> int:
    return (a * b) >> BIN_SH


def mul_up(a: int, b: int) -> int:
    return (a * b + BIN_SC - 1) >> BIN_SH


def newton_isqrt(n: int) -> int:
    must(n >= 0, "newton_isqrt of negative int")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def sqrt_iv_bin(val: int):
    """Exact directed interval for sqrt(val / 2^96) in units of 2^96."""
    if val <= 0:
        return 0, 0
    scaled = val << BIN_SH
    r = newton_isqrt(scaled)
    return r, (r if r * r == scaled else r + 1)


def atan_inv_bin(m: int, terms: int = 38):
    """Exact alternating series enclosure for arctan(1/m) in units of 2^104."""
    m2 = m * m
    pow_m = m
    lo = 0
    hi = 0
    for k in range(terms):
        den = (2 * k + 1) * pow_m
        t_dn = BIN_COEFF // den
        t_up = -((-BIN_COEFF) // den)
        if k & 1 == 0:
            lo += t_dn
            hi += t_up
        else:
            lo -= t_up
            hi -= t_dn
        pow_m *= m2
    # Next term has sign (-1)^terms
    den_n = (2 * terms + 1) * pow_m
    rem_up = -((-BIN_COEFF) // den_n)
    if terms & 1 == 0:
        hi += rem_up
    else:
        lo -= rem_up
    return Fraction(lo, BIN_COEFF), Fraction(hi, BIN_COEFF)


@lru_cache(None)
def pi_stormer_iv():
    """Stormer-Gauss 3-term Machin-like formula: pi/4 = 12*atan(1/18) + 8*atan(1/57) - 5*atan(1/239)."""
    a1_lo, a1_hi = atan_inv_bin(18, 34)
    a2_lo, a2_hi = atan_inv_bin(57, 24)
    a3_lo, a3_hi = atan_inv_bin(239, 18)
    lo = 48 * a1_lo + 32 * a2_lo - 20 * a3_hi
    hi = 48 * a1_hi + 32 * a2_hi - 20 * a3_lo
    return lo, hi


def exp_neg_bin(x: Fraction):
    """Exact directed interval for exp(-x) for x >= 0 via alternating Taylor series."""
    must(x >= 0, "exp_neg_bin requires x >= 0")
    if x == 0:
        return BIN_SC, BIN_SC
    # For x in [0, 1], 36 terms gives < 10^-41 remainder (way below 2^-96 ~ 1.26e-29)
    s_lo = Fraction(0)
    s_hi = Fraction(0)
    term = Fraction(1)
    for k in range(38):
        if k > 0:
            term = q_div(term * x, Fraction(k))
        if k & 1 == 0:
            s_lo += term
            s_hi += term
        else:
            s_lo -= term
            s_hi -= term
    # Remainder after k=37 (odd) is positive and bounded by next term (k=38)
    nxt = q_div(term * x, Fraction(38))
    s_hi += nxt
    return to_dn(s_lo), to_up(s_hi)


def check_pauli_8x8(corrupt: bool = False) -> None:
    """Verify D = 3I + T12 + T13 + T23 satisfies D = D^* and D^2 = 6D in exact 8x8 Z[i]."""
    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def kron(A, B):
        na, nb = len(A), len(B)
        out = [[(0, 0)] * (na * nb) for _ in range(na * nb)]
        for i in range(na):
            for j in range(na):
                for k in range(nb):
                    for l in range(nb):
                        out[i * nb + k][j * nb + l] = cmul(A[i][j], B[k][l])
        return out

    def m_add(A, B):
        n = len(A)
        return [[cadd(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]

    def m_mul(A, B):
        n = len(A)
        out = [[(0, 0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                s = (0, 0)
                for k in range(n):
                    s = cadd(s, cmul(A[i][k], B[k][j]))
                out[i][j] = s
        return out

    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, 1)], [(0, 1), (0, 0)]] if corrupt else [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]

    T12 = m_add(m_add(kron(kron(X2, X2), I2), kron(kron(Y2, Y2), I2)), kron(kron(Z2, Z2), I2))
    T13 = m_add(m_add(kron(kron(X2, I2), X2), kron(kron(Y2, I2), Y2)), kron(kron(Z2, I2), Z2))
    T23 = m_add(m_add(kron(kron(I2, X2), X2), kron(kron(I2, Y2), Y2)), kron(kron(I2, Z2), Z2))
    I8 = kron(kron(I2, I2), I2)
    I8_3 = [[(3 * I8[i][j][0], 3 * I8[i][j][1]) for j in range(8)] for i in range(8)]
    D = m_add(m_add(I8_3, T12), m_add(T13, T23))

    for i in range(8):
        for j in range(8):
            must(D[i][j][0] == D[j][i][0] and D[i][j][1] == -D[j][i][1], "8x8 Pauli D not Hermitian")
    D2 = m_mul(D, D)
    for i in range(8):
        for j in range(8):
            must(D2[i][j] == (6 * D[i][j][0], 6 * D[i][j][1]), "8x8 Pauli D^2 != 6D")


def check_bell_4x4(corrupt: bool = False) -> None:
    """Verify exact 4x4 Z[i] Bell-basis algebra for equal-norm rank-1 partial singlets."""
    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def kron2(A, B):
        out = [[(0, 0)] * 4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                for k in range(2):
                    for l in range(2):
                        out[2 * i + k][2 * j + l] = cmul(A[i][j], B[k][l])
        return out

    def m_mul(A, B):
        out = [[(0, 0)] * 4 for _ in range(4)]
        for i in range(4):
            for j in range(4):
                s = (0, 0)
                for k in range(4):
                    s = cadd(s, cmul(A[i][k], B[k][j]))
                out[i][j] = s
        return out

    def m_add(A, B):
        return [[cadd(A[i][j], B[i][j]) for j in range(4)] for i in range(4)]

    def m_sub(A, B):
        return [[csub(A[i][j], B[i][j]) for j in range(4)] for i in range(4)]

    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (-1, 0)], [(1, 0), (0, 0)]] if corrupt else [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]

    U = [
        [(0, 0), (1, 0), (-1, 0), (0, 0)],
        [(1, 0), (0, 0), (0, 0), (1, 0)],
        [(1, 0), (0, 0), (0, 0), (-1, 0)],
        [(0, 0), (1, 0), (1, 0), (0, 0)],
    ]
    Ud = [[(U[j][i][0], -U[j][i][1]) for j in range(4)] for i in range(4)]
    UUd = m_mul(U, Ud)
    for i in range(4):
        for j in range(4):
            must(UUd[i][j] == ((2, 0) if i == j else (0, 0)), "Bell orthogonality failed")

    I4 = kron2(I2, I2)
    twoH = m_sub(m_sub(m_sub(I4, kron2(X2, X2)), kron2(Y2, Y2)), kron2(Z2, Z2))
    twoH_b = m_mul(m_mul(U, twoH), Ud)
    for i in range(4):
        for j in range(4):
            must(twoH_b[i][j] == ((8, 0) if i == 0 and j == 0 else (0, 0)), "Bell H_12 failed")

    Zp_b = m_mul(m_mul(U, m_add(kron2(Z2, I2), kron2(I2, Z2))), Ud)
    Xm_b = m_mul(m_mul(U, m_sub(kron2(X2, I2), kron2(I2, X2))), Ud)
    Zm_b = m_mul(m_mul(U, m_sub(kron2(Z2, I2), kron2(I2, Z2))), Ud)
    Xp_b = m_mul(m_mul(U, m_add(kron2(X2, I2), kron2(I2, X2))), Ud)
    Y1_b = m_mul(m_mul(U, kron2(Y2, I2)), Ud)
    Y2_b = m_mul(m_mul(U, kron2(I2, Y2)), Ud)
    for i in range(4):
        for j in range(4):
            must(Zp_b[i][j] == ((4, 0) if (i, j) in ((1, 2), (2, 1)) else (0, 0)), "Bell Z1+Z2 failed")
            must(Xm_b[i][j] == ((-4, 0) if (i, j) in ((0, 2), (2, 0)) else (0, 0)), "Bell X1-X2 failed")
    for i in range(3):
        for j in range(3):
            must(Zm_b[i][j] == (0, 0) and Xp_b[i][j] == (0, 0), "Bell orthogonal Pauli leak")
            must(Y1_b[i][j][0] == 0 and Y2_b[i][j][0] == 0, "Bell Y real-part leak")


@lru_cache(None)
def fact_int(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


@lru_cache(None)
def dfact_int(n: int) -> int:
    if n <= 0:
        return 1
    r = 1
    for k in range(n, 0, -2):
        r *= k
    return r


@lru_cache(None)
def binom_int(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


@lru_cache(None)
def hermite_poly_coeffs(n: int):
    """Probabilists' Hermite polynomial He_n(x) coefficients [c_0, ..., c_n]."""
    if n == 0:
        return (1,)
    if n == 1:
        return (0, 1)
    p0 = [1]
    p1 = [0, 1]
    for m in range(2, n + 1):
        p2 = [0] * (m + 1)
        for j in range(len(p1)):
            p2[j + 1] += p1[j]
        for j in range(len(p0)):
            p2[j] -= (m - 1) * p0[j]
        p0, p1 = p1, p2
    return tuple(p1)


def trim_fr_iv(lo: Fraction, hi: Fraction, denom: int = BIN_COEFF):
    return Fraction(to_dn(lo, denom), denom), Fraction(to_up(hi, denom), denom)


def iv_add_fr(a, b):
    return a[0] + b[0], a[1] + b[1]


def iv_mul_fr(a, b):
    ps = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(ps), max(ps)


@lru_cache(None)
def mh_series_bin(kappa: Fraction, k_max: int, r_wallis: int):
    """Exact Mehler-Hermite series coefficients (c0, cth, cph) in 2^96 integer enclosures."""
    pi_iv = pi_stormer_iv()
    d_fr = Fraction(1) - kappa * kappa
    must(Fraction(0) <= d_fr < Fraction(1), "kappa out of (0, 1]")

    # Beta / Wallis integrals: I(a, b) = int_0^{pi/2} sin^a(t) cos^b(t) dt
    @lru_cache(None)
    def wallis_iv(a: int, b: int):
        if a & 1 == 0 and b & 1 == 0:
            num = dfact_int(a - 1) * dfact_int(b - 1)
            den = dfact_int(a + b) * 2
            r = Fraction(num, den)
            return r * pi_iv[0], r * pi_iv[1]
        if a & 1 == 1 and b & 1 == 1:
            r = Fraction(fact_int((a - 1) >> 1) * fact_int((b - 1) >> 1), 2 * fact_int((a + b) >> 1))
            return r, r
        num = dfact_int(a - 1) * dfact_int(b - 1)
        den = dfact_int(a + b)
        r = Fraction(num, den)
        return r, r

    @lru_cache(None)
    def ang_series_iv(a_sin: int, b_cos: int):
        """Exact enclosure of int_0^{pi/2} sin^{a_sin}(t) cos^{b_cos}(t) (1 - d cos^2 t)^(-1/2) dt."""
        acc_lo = Fraction(0)
        acc_hi = Fraction(0)
        c_r = Fraction(1)
        d_pow = Fraction(1)
        for r in range(r_wallis):
            w_lo, w_hi = wallis_iv(a_sin, b_cos + 2 * r)
            fac = c_r * d_pow
            acc_lo += fac * w_lo
            acc_hi += fac * w_hi
            c_r = q_div(c_r * Fraction(2 * r + 1), Fraction(2 * r + 2))
            d_pow *= d_fr
        if d_fr > 0:
            _, w_tail_hi = wallis_iv(a_sin, b_cos + 2 * r_wallis)
            acc_hi += q_div(c_r * d_pow, Fraction(1) - d_fr) * w_tail_hi
        return trim_fr_iv(acc_lo, acc_hi)

    def rad_coeff(d_deg: int) -> Fraction:
        if d_deg & 1 == 0:
            return Fraction(dfact_int(d_deg + 1))
        m_half = (d_deg + 1) >> 1
        return Fraction((1 << m_half) * fact_int(m_half))

    @lru_cache(None)
    def laguerre_coeffs(p: int, q: int):
        """Generalized Laguerre L_p^(q)(u) coefficients for u^j."""
        out = []
        for j in range(p + 1):
            c = Fraction(binom_int(p + q, p - j), fact_int(j))
            if j & 1 == 1:
                c = -c
            out.append(c)
        return tuple(out)

    inv_pi_iv = (q_div(Fraction(2), pi_iv[1]), q_div(Fraction(2), pi_iv[0]))

    def proj_sq(p: int, q: int, nz: int, e_r: int, e_z: int, mult: Fraction):
        lc = laguerre_coeffs(p, q)
        hc = hermite_poly_coeffs(nz)
        k_deg = 2 * p + q + nz
        s_lo = Fraction(0)
        s_hi = Fraction(0)
        for j, cj in enumerate(lc):
            if cj == 0:
                continue
            cj_scaled = q_div(cj, Fraction(1 << j))
            for l, hl in enumerate(hc):
                if hl == 0:
                    continue
                rc = rad_coeff(2 * j + q + l)
                a_lo, a_hi = ang_series_iv(2 * j + q + e_r + 1, l + e_z)
                coeff = mult * cj_scaled * Fraction(hl) * rc
                if coeff >= 0:
                    s_lo += coeff * a_lo
                    s_hi += coeff * a_hi
                else:
                    s_lo += coeff * a_hi
                    s_hi += coeff * a_lo
        s_lo, s_hi = trim_fr_iv(s_lo, s_hi)
        if s_lo >= 0:
            sq = (s_lo * s_lo, s_hi * s_hi)
        elif s_hi <= 0:
            sq = (s_hi * s_hi, s_lo * s_lo)
        else:
            mx = -s_lo if -s_lo > s_hi else s_hi
            sq = (Fraction(0), mx * mx)
        norm_den = fact_int(nz) if q == 0 else 2 * (p + 1) * fact_int(nz)
        sq = (q_div(sq[0], Fraction(norm_den)), q_div(sq[1], Fraction(norm_den)))
        if k_deg & 1 == 1:
            sq = iv_mul_fr(sq, inv_pi_iv)
        return trim_fr_iv(sq[0], sq[1])

    c0 = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    cth = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    for k in range(k_max + 1):
        for p in range(k // 2 + 1):
            nz = k - 2 * p
            if nz & 1 == 1:
                c0[k] = iv_add_fr(c0[k], proj_sq(p, 0, nz, 0, 1, kappa))
            else:
                cth[k] = iv_add_fr(cth[k], proj_sq(p, 0, nz, 1, 0, Fraction(-1)))
        if k >= 1:
            for p in range((k - 1) // 2 + 1):
                nz = k - 1 - 2 * p
                if nz & 1 == 0:
                    c0[k] = iv_add_fr(c0[k], proj_sq(p, 1, nz, 1, 0, Fraction(1)))
                else:
                    cth[k] = iv_add_fr(cth[k], proj_sq(p, 1, nz, 0, 1, kappa))

    cph = [(Fraction(0), Fraction(0)) for _ in range(k_max + 1)]
    poch = Fraction(1)
    for m in range(k_max // 2 + 1):
        k = 2 * m + 1
        if k > k_max:
            break
        if m > 0:
            poch *= Fraction(2 * m - 1, 2)
        rat = q_div(poch * poch, Fraction(4 * fact_int(m) * fact_int(m + 1)))
        cph[k] = trim_fr_iv(rat * pi_iv[0], rat * pi_iv[1])

    return (
        tuple((to_dn(lo), to_up(hi)) for lo, hi in c0),
        tuple((to_dn(lo), to_up(hi)) for lo, hi in cth),
        tuple((to_dn(lo), to_up(hi)) for lo, hi in cph),
    )


def parse_q(pair, label: str) -> Fraction:
    must(isinstance(pair, list) and len(pair) == 2, f"{label}: expected [num, den]")
    must(not isinstance(pair[0], bool) and not isinstance(pair[1], bool), f"{label}: bool forbidden")
    must(isinstance(pair[0], int) and isinstance(pair[1], int) and pair[1] > 0, f"{label}: invalid int pair")
    return Fraction(pair[0], pair[1])


def check_pyth(triple, label: str):
    must(isinstance(triple, list) and len(triple) == 3, f"{label}: expected [a,b,c]")
    for x in triple:
        must(not isinstance(x, bool) and isinstance(x, int) and x > 0, f"{label}: non-positive int")
    pa, pb, pc = triple[0], triple[1], triple[2]
    must(pa * pa + pb * pb == pc * pc, f"{label}: Pythagorean check failed")
    return pa, pb, pc


def cdf_q(t: Fraction, a: Fraction, b: Fraction) -> Fraction:
    if t <= a:
        return Fraction(0)
    if t >= b:
        return Fraction(1)
    return q_div(t - a, b - a)


def verify_c50a_cert(cert: dict, corrupt_pauli: bool = False, corrupt_bell: bool = False) -> dict:
    t0 = time.monotonic_ns()
    check_pauli_8x8(corrupt=corrupt_pauli)
    check_bell_4x4(corrupt=corrupt_bell)

    must(isinstance(cert, dict), "Root must be dict")
    claimed = parse_q(cert["claimed_lb"], "claimed_lb")
    must(Fraction(0) < claimed < Fraction(1), "claimed_lb out of (0,1)")
    w_den = cert["weight_den"]
    k_max = cert["k_max"]
    r_wallis = cert["r_wallis"]
    for nm, val in (("weight_den", w_den), ("k_max", k_max), ("r_wallis", r_wallis)):
        must(not isinstance(val, bool) and isinstance(val, int), f"{nm} must be int")
    must(w_den > 0 and k_max >= 12 and r_wallis >= 24, "Invalid global parameters")

    raw_comps = cert.get("components")
    must(isinstance(raw_comps, list) and len(raw_comps) > 0, "Empty components")

    comps = []
    w_sum = 0
    kappas = set()
    bps = {Fraction(-1), Fraction(-2, 3), Fraction(-1, 3), Fraction(0), Fraction(1, 3)}

    for idx, rc in enumerate(raw_comps):
        must(isinstance(rc, dict) and "kind" in rc, f"comp {idx}: malformed")
        kind = rc["kind"]
        wn = rc["weight_num"]
        must(not isinstance(wn, bool) and isinstance(wn, int) and wn > 0, f"comp {idx}: bad weight_num")
        w_sum += wn
        w_fr = Fraction(wn, w_den)
        w_dn = to_dn(w_fr)

        if kind == "d2_unif":
            ta = parse_q(rc["tau_a"], f"comp {idx} tau_a")
            tb = parse_q(rc["tau_b"], f"comp {idx} tau_b")
            must(Fraction(1, 3) <= ta < tb <= Fraction(1, 2), f"comp {idx}: invalid d2_unif tau")
            must(-Fraction(1) - 2 * ta < Fraction(-1), f"comp {idx}: triangle exclusion failed")
            comps.append({"kind": kind, "tau_a": ta, "tau_b": tb, "w_dn": w_dn})
            for t in (ta, tb, Fraction(1) - ta, Fraction(1) - tb):
                sp = -(Fraction(1) + 2 * t) * Fraction(1, 3)
                if Fraction(-1) <= sp <= Fraction(1, 3):
                    bps.add(sp)
        elif kind in ("exp_unif", "hyb_ps_unif", "hyb_d2_ps"):
            kp = parse_q(rc["kappa"], f"comp {idx} kappa")
            must(Fraction(0) < kp <= Fraction(1), f"comp {idx}: kappa out of (0,1]")
            kappas.add(kp)
            pa, pb, pc = check_pyth(rc["frame"], f"comp {idx} frame")
            lam = parse_q(rc["lam"], f"comp {idx} lam")
            a = parse_q(rc["a"], f"comp {idx} a")
            b = parse_q(rc["b"], f"comp {idx} b")
            must(Fraction(0) < lam <= Fraction(1, 2), f"comp {idx}: lam out of (0,1/2]")
            must(Fraction(0) < a < b <= Fraction(1, 2), f"comp {idx}: invalid [a,b]")
            entry = {
                "kind": kind, "kappa": kp, "lam": lam, "a": a, "b": b, "w_dn": w_dn,
                "s2p_dn": to_dn(Fraction(2 * pa * pb, pc * pc)),
                "sp2_up": to_up(Fraction(pa * pa, pc * pc)),
                "cp2_dn": to_dn(Fraction(pb * pb, pc * pc)),
                "cp2_up": to_up(Fraction(pb * pb, pc * pc)),
            }
            for t in (a, b):
                for sp in (
                    -(Fraction(1) + 2 * t) * Fraction(1, 3),
                    -(Fraction(1) + 2 * (Fraction(1) - t)) * Fraction(1, 3),
                    (4 * t - Fraction(1)) * Fraction(1, 3),
                ):
                    if Fraction(-1) <= sp <= Fraction(1, 3):
                        bps.add(sp)
            if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                ta = parse_q(rc["tau_a"], f"comp {idx} tau_a")
                tb = parse_q(rc["tau_b"], f"comp {idx} tau_b")
                if kind == "hyb_ps_unif":
                    must(Fraction(1, 2) <= ta < tb < Fraction(1), f"comp {idx}: invalid hyb_ps_unif tau")
                else:
                    must(Fraction(1, 3) <= ta < tb <= Fraction(1, 2), f"comp {idx}: invalid hyb_d2_ps tau")
                    must(-Fraction(1) - 2 * ta < Fraction(-1), f"comp {idx}: triangle exclusion failed")
                cn, sn, cd = check_pyth(rc["bloch_triple"], f"comp {idx} bloch_triple")
                c_fr = Fraction(cn, cd)
                sc_fr = Fraction(sn, cd)
                entry["tau_a"] = ta
                entry["tau_b"] = tb
                entry["c_dn"] = to_dn(c_fr)
                entry["c2_dn"] = to_dn(c_fr * c_fr)
                entry["one_plus_sc_dn"] = to_dn(Fraction(1) + sc_fr)
                for t in (ta, tb, Fraction(1) - ta, Fraction(1) - tb):
                    sp = -(Fraction(1) + 2 * t) * Fraction(1, 3)
                    if Fraction(-1) <= sp <= Fraction(1, 3):
                        bps.add(sp)
            comps.append(entry)
        else:
            raise ValueError(f"comp {idx}: unsupported kind {kind!r}")

    must(w_sum == w_den, f"Weight sum {w_sum} != {w_den}")

    mh_bin = {kp: mh_series_bin(kp, k_max, r_wallis) for kp in sorted(kappas)}

    def eval_series_bin(coeffs, x_lo: Fraction, x_hi: Fraction, is_even: bool):
        xl = to_dn(x_lo)
        xh = to_up(x_hi)
        s_lo_c = 0
        f_lo = 0
        f_hi = 0
        start = 0 if is_even else 1
        pl = BIN_SC if is_even else xl
        ph = BIN_SC if is_even else xh
        xl2 = mul_dn(xl, xl)
        xh2 = mul_up(xh, xh)
        for k in range(start, k_max + 1, 2):
            cl, ch = coeffs[k]
            s_lo_c += cl
            f_lo += mul_dn(cl, pl)
            f_hi += mul_up(ch, ph)
            pl = mul_dn(pl, xl2)
            ph = mul_up(ph, xh2)
        rem = BIN_SC - s_lo_c
        if rem > 0:
            f_hi += mul_up(rem, ph)
        return f_lo, f_hi

    exp1_lam = {}
    exp2_lam = {}
    for c in comps:
        if "lam" in c and c["lam"] not in exp2_lam:
            exp1_lam[c["lam"]] = exp_neg_bin(c["lam"])[0]
            exp2_lam[c["lam"]] = exp_neg_bin(2 * c["lam"])[0]

    claimed_up = to_up(claimed)

    def eval_comm_r1(c, f0_lo: int, fsum_lo: int, z_lo: Fraction, omz_hi: Fraction, ecache: dict):
        lam = c["lam"]
        if lam not in ecache:
            e1_dn = exp_neg_bin(lam * omz_hi)[0]
            e2_dn = mul_dn(e1_dn, e1_dn)
            e2z_up = exp_neg_bin(2 * lam * z_lo)[1]
            rad = BIN_SC - e2z_up
            sin_dn = 0 if rad <= 0 else sqrt_iv_bin(rad)[0]
            ecache[lam] = (e1_dn, e2_dn, sin_dn)
        e1_dn, e2_dn, sin_dn = ecache[lam]
        a, b = c["a"], c["b"]
        p_act = cdf_q(z_lo, a, b)
        p_lt = cdf_q(omz_hi, a, b)
        p_free = Fraction(1) - p_lt
        p_both = p_act - p_lt if p_act > p_lt else Fraction(0)
        p_only = p_act - p_both
        pf_dn = to_dn(p_free)
        pb_dn = to_dn(p_both)
        po_dn = to_dn(p_only)
        e_c2 = e2_dn + mul_dn(pf_dn, BIN_SC - e2_dn)
        e_ac = pb_dn + mul_dn(po_dn, e1_dn)
        yx = mul_dn(mul_dn(mul_dn(e_ac, sin_dn), c["s2p_dn"]), fsum_lo)
        e_comm = (BIN_SC + mul_dn(e_c2, f0_lo) + yx) >> 1
        return e_comm, e1_dn, pf_dn

    def margin_r1(s_lo: Fraction, s_hi: Fraction) -> int:
        x_lo = -s_hi
        z_lo = (-Fraction(1) - 3 * s_hi) * Fraction(1, 2)
        z_hi = (-Fraction(1) - 3 * s_lo) * Fraction(1, 2)
        omz_hi = Fraction(1) - z_lo

        fv = {}
        for kp, (c0, cth, cph) in mh_bin.items():
            f0_lo, _ = eval_series_bin(c0, x_lo, x_lo, False)
            fth_lo, _ = eval_series_bin(cth, x_lo, x_lo, True)
            fph_lo, _ = eval_series_bin(cph, x_lo, x_lo, False)
            fv[kp] = (f0_lo, fth_lo + fph_lo)

        ecache = {}
        eng_dn = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                fz = cdf_q(z_lo, c["tau_a"], c["tau_b"])
                f1mz = cdf_q(omz_hi, c["tau_a"], c["tau_b"])
                e_fr = Fraction(1, 2) + Fraction(3, 5) * fz + Fraction(9, 10) * (Fraction(1) - f1mz)
                eng_dn += mul_dn(c["w_dn"], to_dn(e_fr))
            elif kind == "exp_unif":
                f0_lo, fsum_lo = fv[c["kappa"]]
                e_comm, _, _ = eval_comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                eng_dn += mul_dn(c["w_dn"], e_comm)
            elif kind == "hyb_ps_unif":
                f0_lo, fsum_lo = fv[c["kappa"]]
                e_comm, e1_dn, pf_dn = eval_comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                e_in = mul_dn((BIN_SC + f0_lo) >> 1, c["one_plus_sc_dn"])
                ec1 = e1_dn + mul_dn(pf_dn, BIN_SC - e1_dn)
                e_3b = (BIN_SC + mul_dn(mul_dn(c["c_dn"], ec1), f0_lo)) >> 1
                e_3c = (BIN_SC + mul_dn(c["c2_dn"], f0_lo)) >> 1
                e_out = e_comm
                if e_3b < e_out:
                    e_out = e_3b
                if e_3c < e_out:
                    e_out = e_3c
                # Exact linear combination over tau ~ Unif[tau_a, tau_b]:
                # E >= e_comm + p1*(e_in - e_comm) - p3*(e_comm - e_out)
                p1_lo = to_dn(cdf_q(z_lo, c["tau_a"], c["tau_b"]))
                p1_hi = to_up(cdf_q(z_hi, c["tau_a"], c["tau_b"]))
                p3_hi = to_up(cdf_q(omz_hi, c["tau_a"], c["tau_b"]))
                if e_in >= e_comm:
                    t1 = mul_dn(p1_lo, e_in - e_comm)
                else:
                    t1 = -mul_up(p1_hi, e_comm - e_in)
                t3 = mul_up(p3_hi, e_comm - e_out)
                e_m = e_comm + t1 - t3
                eng_dn += mul_dn(c["w_dn"], e_m)
            elif kind == "hyb_d2_ps":
                f0_lo, fsum_lo = fv[c["kappa"]]
                e_comm, e1_dn, pf_dn = eval_comm_r1(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                e_in = mul_dn((BIN_SC + f0_lo) >> 1, c["one_plus_sc_dn"])
                ec1 = e1_dn + mul_dn(pf_dn, BIN_SC - e1_dn)
                e_3b = (BIN_SC + mul_dn(mul_dn(c["c_dn"], ec1), f0_lo)) >> 1
                e_3c = (BIN_SC + mul_dn(c["c2_dn"], f0_lo)) >> 1
                e_out = e_comm
                if e_3b < e_out:
                    e_out = e_3b
                if e_3c < e_out:
                    e_out = e_3c
                if e_in >= e_out:
                    p_in_fr = Fraction(2, 5) * cdf_q(z_lo, c["tau_a"], c["tau_b"]) + Fraction(3, 5) * (Fraction(1) - cdf_q(omz_hi, c["tau_a"], c["tau_b"]))
                    e_m = e_out + mul_dn(to_dn(p_in_fr), e_in - e_out)
                else:
                    e_m = e_in
                eng_dn += mul_dn(c["w_dn"], e_m)

        sdp_up = to_up((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng_dn - mul_up(claimed_up, sdp_up)

    def margin_r2(s_lo: Fraction, s_hi: Fraction) -> int:
        x_lo = -s_hi
        x_hi = -s_lo
        yy_hi = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)

        fv = {}
        for kp, (c0, cth, cph) in mh_bin.items():
            f0_lo, _ = eval_series_bin(c0, x_lo, x_lo, False)
            _, fth_hi = eval_series_bin(cth, x_hi, x_hi, True)
            fph_lo, _ = eval_series_bin(cph, x_lo, x_lo, False)
            fv[kp] = (f0_lo, fth_hi, fph_lo)

        eng_dn = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                eng_dn += mul_dn(c["w_dn"], BIN_SC >> 1)
            else:
                f0_lo, fth_hi, fph_lo = fv[c["kappa"]]
                e2_dn = exp2_lam[c["lam"]]
                nyy_lo = mul_dn(c["cp2_dn"], fph_lo) - mul_up(c["sp2_up"], fth_hi)
                if nyy_lo < 0:
                    p_yy_up = to_up(cdf_q(yy_hi, c["a"], c["b"]))
                    yy_lo = -mul_up(mul_up(p_yy_up, BIN_SC - e2_dn), -nyy_lo)
                else:
                    yy_lo = 0
                e_comm = (BIN_SC + mul_dn(e2_dn, f0_lo) + yy_lo) >> 1
                if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                    e1_dn = exp1_lam[c["lam"]]
                    e_3b = (BIN_SC + mul_dn(mul_dn(c["c_dn"], e1_dn), f0_lo)) >> 1
                    e_3c = (BIN_SC + mul_dn(c["c2_dn"], f0_lo)) >> 1
                    e_m = e_comm
                    if e_3b < e_m:
                        e_m = e_3b
                    if e_3c < e_m:
                        e_m = e_3c
                else:
                    e_m = e_comm
                eng_dn += mul_dn(c["w_dn"], e_m)

        sdp_up = to_up((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng_dn - mul_up(claimed_up, sdp_up)

    def margin_r3(s_lo: Fraction, s_hi: Fraction) -> int:
        x_hi = s_hi
        yy_hi = (Fraction(1) + 3 * s_hi) * Fraction(1, 4)

        fv = {}
        for kp, (c0, cth, cph) in mh_bin.items():
            _, f0_hi = eval_series_bin(c0, x_hi, x_hi, False)
            _, fth_hi = eval_series_bin(cth, x_hi, x_hi, True)
            _, fph_hi = eval_series_bin(cph, x_hi, x_hi, False)
            fv[kp] = (f0_hi, fth_hi, fph_hi)

        eng_dn = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                eng_dn += mul_dn(c["w_dn"], BIN_SC >> 1)
            else:
                f0_hi, fth_hi, fph_hi = fv[c["kappa"]]
                e2_dn = exp2_lam[c["lam"]]
                nyy_lo = -mul_up(c["sp2_up"], fth_hi) - mul_up(c["cp2_up"], fph_hi)
                p_yy_up = to_up(cdf_q(yy_hi, c["a"], c["b"]))
                yy_lo = -mul_up(mul_up(p_yy_up, BIN_SC - e2_dn), -nyy_lo) if nyy_lo < 0 else 0
                e_comm = (BIN_SC - f0_hi + yy_lo) >> 1
                if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                    e_prod = (BIN_SC - f0_hi) >> 1
                    e_m = e_comm if e_comm < e_prod else e_prod
                else:
                    e_m = e_comm
                eng_dn += mul_dn(c["w_dn"], e_m)

        sdp_up = to_up((Fraction(1) - 3 * s_lo) * Fraction(1, 2))
        return eng_dn - mul_up(claimed_up, sdp_up)

    pts = sorted(bps)
    must(pts[0] == Fraction(-1) and pts[-1] == Fraction(1, 3), "Breakpoints must cover [-1, 1/3]")

    leaves = [0, 0, 0]
    min_m = None
    max_depth = 0
    cursor = Fraction(-1)

    for i in range(len(pts) - 1):
        a0, b0 = pts[i], pts[i + 1]
        must(a0 == cursor, "Gap in breakpoint sequence")
        if b0 <= Fraction(-1, 3):
            reg = 0
            fn = margin_r1
        elif b0 <= Fraction(0):
            reg = 1
            fn = margin_r2
        else:
            reg = 2
            fn = margin_r3

        # Left-to-right DFS stack
        stack = [(a0, b0, 0)]
        while stack:
            lo, hi, dep = stack.pop()
            m = fn(lo, hi)
            if m > 0:
                must(lo == cursor, "Gap in DFS coverage")
                cursor = hi
                leaves[reg] += 1
                if dep > max_depth:
                    max_depth = dep
                if min_m is None or m < min_m:
                    min_m = m
            else:
                must(dep < 44, f"Depth limit hit on [{lo}, {hi}], margin={m}")
                mid = (lo + hi) * Fraction(1, 2)
                stack.append((mid, hi, dep + 1))
                stack.append((lo, mid, dep + 1))

    must(cursor == Fraction(1, 3), f"Incomplete coverage: ended at {cursor}")
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    # Express min_m in units of 10^-12 (pure integer)
    min_m_p12 = (min_m * (10**12)) >> BIN_SH
    return {
        "claimed_num": claimed.numerator,
        "claimed_den": claimed.denominator,
        "components": len(comps),
        "breakpoints": len(pts),
        "leaves_total": sum(leaves),
        "leaves_by_region": leaves,
        "max_depth": max_depth,
        "min_margin_1e12": min_m_p12,
        "elapsed_ms": elapsed_ms,
    }


def main() -> None:
    default_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates", "cert_c50a_record.json")
    path = sys.argv[1] if len(sys.argv) > 1 else default_p
    cert, digest = load_exact_json(path)
    res = verify_c50a_cert(cert)
    print(f"V1 PASS (binary 2^{BIN_SH}, Stormer-Gauss pi): C_50a >= {res['claimed_num']}/{res['claimed_den']}")
    print(f"  Components: {res['components']}, Breakpoints: {res['breakpoints']}, Leaves: {res['leaves_total']} (R1={res['leaves_by_region'][0]}, R2={res['leaves_by_region'][1]}, R3={res['leaves_by_region'][2]}), MaxDepth: {res['max_depth']}")
    print(f"  Min certified margin >= {res['min_margin_1e12']}e-12, Elapsed: {res['elapsed_ms']} ms")
    print(f"  SHA256: {digest}")


if __name__ == "__main__":
    main()
