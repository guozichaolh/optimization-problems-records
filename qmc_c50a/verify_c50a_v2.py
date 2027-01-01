#!/usr/bin/env python3
"""
Algorithmically orthogonal pure-Python 3 stdlib zero-float verifier (V2)
for Quantum Max Cut approximation ratio lower bound C_50a:

    C_50a >= claimed_lb

Orthogonality vs V1 (0 shared non-`main` defs):
  - `fractions` BANNED: all exact rationals are raw reduced `(num, den)` int pairs.
  - Decimal fixed-point scale `DEC_B = 10^28` (vs V1's binary `2^96`).
  - Machin 2-term pi (`16*atan(1/5) - 4*atan(1/239)`) vs V1's Stormer-Gauss 3-term pi.
  - 4-step range-reduced squaring exp(-x) = (exp(-x/16))^16 in pure integer arithmetic.
  - Binary-search integer square root (vs V1's Newton iteration).
  - Bit-operator 8x8 Pauli and 4x4 Bell algebra checks.
  - Reverse Horner series evaluation.
  - Gap-free RIGHT-TO-LEFT adaptive rational coverage from +1/3 down to -1.
"""

from functools import lru_cache
import hashlib
import json
import os
import sys
import time

DEC_B = 10**28
DEC_C = 10**32


def assert_true(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(msg)


def deny_float(s: str) -> None:
    raise RuntimeError(f"Float literal rejected: {s!r}")


def deny_const(s: str) -> None:
    raise RuntimeError(f"Non-finite constant rejected: {s!r}")


def read_strict_json(path: str):
    with open(path, "rb") as f:
        raw = f.read()
    sha = hashlib.sha256(raw).hexdigest()
    return json.loads(raw.decode("utf-8"), parse_float=deny_float, parse_constant=deny_const), sha


# ---- Raw integer-pair rational arithmetic (NO `fractions` module!) ----
def igcd(a: int, b: int) -> int:
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b:
        a, b = b, a % b
    return a


def rat(n: int, d: int = 1):
    assert_true(d != 0, "Zero denominator")
    if d < 0:
        n, d = -n, -d
    if n == 0:
        return (0, 1)
    g = igcd(n, d)
    return (n // g, d // g)


def r_add(a, b):
    return rat(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def r_sub(a, b):
    return rat(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def r_neg(a):
    return (-a[0], a[1])


def r_mul(a, b):
    return rat(a[0] * b[0], a[1] * b[1])


def r_div(a, b):
    assert_true(b[0] != 0, "Division by zero")
    return rat(a[0] * b[1], a[1] * b[0])


def r_lt(a, b) -> bool:
    return a[0] * b[1] < b[0] * a[1]


def r_le(a, b) -> bool:
    return a[0] * b[1] <= b[0] * a[1]


def r_eq(a, b) -> bool:
    return a[0] * b[1] == b[0] * a[1]


def r_dn(a, sc: int = DEC_B) -> int:
    return (a[0] * sc) // a[1]


def r_up(a, sc: int = DEC_B) -> int:
    return -((-(a[0] * sc)) // a[1])


def dmul_dn(a: int, b: int, sc: int = DEC_B) -> int:
    return (a * b) // sc


def dmul_up(a: int, b: int, sc: int = DEC_B) -> int:
    return -((-(a * b)) // sc)


def bsearch_isqrt(n: int) -> int:
    assert_true(n >= 0, "Negative sqrt")
    if n < 2:
        return n
    lo = 1 << ((n.bit_length() - 1) >> 1)
    hi = lo << 1
    while lo + 1 < hi:
        mid = (lo + hi) >> 1
        if mid * mid <= n:
            lo = mid
        else:
            hi = mid
    assert_true(lo * lo <= n < (lo + 1) * (lo + 1), "isqrt postcondition")
    return lo


def dec_sqrt_dn(val: int) -> int:
    if val <= 0:
        return 0
    return bsearch_isqrt(val * DEC_B)


def atan_machin_term(m: int, terms: int):
    m2 = m * m
    pm = m
    lo = 0
    hi = 0
    for k in range(terms):
        den = (2 * k + 1) * pm
        dn = DEC_C // den
        up = -((-DEC_C) // den)
        if k & 1 == 0:
            lo += dn
            hi += up
        else:
            lo -= up
            hi -= dn
        pm *= m2
    rem = -((-DEC_C) // ((2 * terms + 1) * pm))
    if terms & 1 == 0:
        hi += rem
    else:
        lo -= rem
    return (lo, DEC_C), (hi, DEC_C)


@lru_cache(None)
def pi_machin_iv():
    """Machin formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    a_lo, a_hi = atan_machin_term(5, 28)
    b_lo, b_hi = atan_machin_term(239, 14)
    lo = r_sub(r_mul((16, 1), a_lo), r_mul((4, 1), b_hi))
    hi = r_sub(r_mul((16, 1), a_hi), r_mul((4, 1), b_lo))
    return lo, hi


def exp_neg_sq4_dec(x_r):
    """Exact directed enclosure of exp(-x) via 4-step range reduction: exp(-x) = (exp(-x/16))^16."""
    assert_true(x_r[0] >= 0, "exp_neg_sq4_dec requires x >= 0")
    if x_r[0] == 0:
        return DEC_B, DEC_B
    u_lo = r_dn(r_mul(x_r, (1, 16)), DEC_C)
    u_hi = r_up(r_mul(x_r, (1, 16)), DEC_C)
    # Alternating series for exp(-u) where u in [u_lo, u_hi] <= 1/16:
    # Even terms +u^{2m}/(2m)! use u_lo for lower, u_hi for upper;
    # Odd terms -u^{2m+1}/(2m+1)! use u_hi for lower, u_lo for upper.
    s_lo = DEC_C
    s_hi = DEC_C
    p_lo = DEC_C
    p_hi = DEC_C
    fact = 1
    for k in range(1, 24):
        fact *= k
        p_lo = (p_lo * u_lo) // DEC_C
        p_hi = -((-(p_hi * u_hi)) // DEC_C)
        t_dn = p_lo // fact
        t_up = -((-p_hi) // fact)
        if k & 1 == 1:
            s_lo -= t_up
            s_hi -= t_dn
        else:
            s_lo += t_dn
            s_hi += t_up
    # k=23 was odd; remainder is positive and <= u_hi^24 / 24!
    p_hi_24 = -((-(p_hi * u_hi)) // DEC_C)
    s_hi += -((-p_hi_24) // (fact * 24))
    if s_lo < 0:
        s_lo = 0
    # Square 4 times: (exp(-x/16))^16 = exp(-x)
    for _ in range(4):
        s_lo = (s_lo * s_lo) // DEC_C
        s_hi = -((-(s_hi * s_hi)) // DEC_C)
    ratio = DEC_C // DEC_B
    return s_lo // ratio, -((-s_hi) // ratio)


def verify_pauli_bitops(corrupt: bool = False) -> None:
    """Independent bit-operator 8x8 Z[i] verification of D = 3I + T12 + T13 + T23, D^2 = 6D."""
    # Action of X_a X_b + Y_a Y_b + Z_a Z_b on basis state |s> (3-bit int s in 0..7):
    # Z_a Z_b |s> = (+1 if bit_a == bit_b else -1) |s>
    # (X_a X_b + Y_a Y_b) |s> = (2 if bit_a != bit_b else 0) |s ^ (1<<a) ^ (1<<b)>
    D = [[0] * 8 for _ in range(8)]
    for s in range(8):
        D[s][s] += 3
        for a, b in ((0, 1), (0, 2), (1, 2)):
            ba = (s >> a) & 1
            bb = (s >> b) & 1
            if ba == bb:
                D[s][s] += 1
            else:
                D[s][s] -= 1
                t = s ^ (1 << a) ^ (1 << b)
                D[t][s] += (-2 if corrupt and (a, b) == (0, 1) else 2)
    for i in range(8):
        for j in range(8):
            assert_true(D[i][j] == D[j][i], "8x8 Pauli D not symmetric")
            prod = sum(D[i][k] * D[k][j] for k in range(8))
            assert_true(prod == 6 * D[i][j], "8x8 Pauli D^2 != 6D")


def verify_bell_bitops(corrupt: bool = False) -> None:
    """Independent 4x4 Bell-basis rank-1 algebra check using direct integer matrices."""
    # Bell basis columns (scaled by sqrt(2)):
    # e0=|Psi->=(0,1,-1,0), e1=|Phi+>=(1,0,0,1), e2=|Phi->=(1,0,0,-1), e3=|Psi+>=(0,1,1,0)
    B = [
        [0, 1, 1, 0],
        [1, 0, 0, 1],
        [-1, 0, 0, 1],
        [0, 1, -1, 0],
    ]
    # Verify B^T B = 2 I_4
    for i in range(4):
        for j in range(4):
            dot = sum(B[k][i] * B[k][j] for k in range(4))
            assert_true(dot == (2 if i == j else 0), "Bell basis norm failed")

    # 2*H = I - XX - YY - ZZ on 2-qubit basis {00, 01, 10, 11}:
    twoH = [[0] * 4 for _ in range(4)]
    for s in range(4):
        twoH[s][s] = 1 - (1 if ((s >> 1) & 1) == (s & 1) else -1)
        if ((s >> 1) & 1) != (s & 1):
            twoH[s ^ 3][s] = -2 if not corrupt else 2
    for i in range(4):
        for j in range(4):
            val = sum(B[r][i] * twoH[r][c] * B[c][j] for r in range(4) for c in range(4))
            assert_true(val == (8 if i == 0 and j == 0 else 0), "Bell 2H failed")

    # Z1+Z2 = diag(2, 0, 0, -2), Z1-Z2 = diag(0, 2, -2, 0)
    z1p2 = [2, 0, 0, -2]
    z1m2 = [0, 2, -2, 0]
    for i in range(4):
        for j in range(4):
            vp = sum(B[k][i] * z1p2[k] * B[k][j] for k in range(4))
            assert_true(vp == (4 if (i, j) in ((1, 2), (2, 1)) else 0), "Bell Z1+Z2 failed")
            if i < 3 and j < 3:
                vm = sum(B[k][i] * z1m2[k] * B[k][j] for k in range(4))
                assert_true(vm == 0, "Bell Z1-Z2 leak")

    # X1 - X2 and X1 + X2 via bit flips (bit 1 = q1, bit 0 = q2)
    for i in range(4):
        for j in range(4):
            xm = sum(B[k][i] * (B[k ^ 2][j] - B[k ^ 1][j]) for k in range(4))
            assert_true(xm == (-4 if (i, j) in ((0, 2), (2, 0)) else 0), "Bell X1-X2 failed")
            if i < 3 and j < 3:
                xp = sum(B[k][i] * (B[k ^ 2][j] + B[k ^ 1][j]) for k in range(4))
                assert_true(xp == 0, "Bell X1+X2 leak")


@lru_cache(None)
def fac(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


@lru_cache(None)
def dfac(n: int) -> int:
    if n <= 0:
        return 1
    r = 1
    for k in range(n, 0, -2):
        r *= k
    return r


@lru_cache(None)
def ncr(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = r * (n - k + i) // i
    return r


@lru_cache(None)
def mh_series_dec(kp_num: int, kp_den: int, k_max: int, r_wallis: int):
    """Independent raw-integer-pair Mehler-Hermite series in decimal scale DEC_B = 10^28."""
    pi_lo, pi_hi = pi_machin_iv()
    kp = rat(kp_num, kp_den)
    eta2 = r_sub((1, 1), r_mul(kp, kp))
    assert_true(r_le((0, 1), eta2) and r_lt(eta2, (1, 1)), "kappa out of (0,1]")

    def trim_r(lo_r, hi_r, sc: int = DEC_C):
        return (r_dn(lo_r, sc), sc), (r_up(hi_r, sc), sc)

    @lru_cache(None)
    def wallis_r(a: int, b: int):
        if a & 1 == 0 and b & 1 == 0:
            c = rat(dfac(a - 1) * dfac(b - 1), 2 * dfac(a + b))
            return r_mul(c, pi_lo), r_mul(c, pi_hi)
        if a & 1 == 1 and b & 1 == 1:
            c = rat(fac((a - 1) >> 1) * fac((b - 1) >> 1), 2 * fac((a + b) >> 1))
            return c, c
        c = rat(dfac(a - 1) * dfac(b - 1), dfac(a + b))
        return c, c

    @lru_cache(None)
    def ang_r(a: int, b: int):
        lo_acc = (0, 1)
        hi_acc = (0, 1)
        cr = (1, 1)
        ep = (1, 1)
        for r in range(r_wallis):
            wl, wh = wallis_r(a, b + 2 * r)
            f = r_mul(cr, ep)
            lo_acc = r_add(lo_acc, r_mul(f, wl))
            hi_acc = r_add(hi_acc, r_mul(f, wh))
            cr = r_mul(cr, rat(2 * r + 1, 2 * r + 2))
            ep = r_mul(ep, eta2)
        if eta2[0] > 0:
            _, wt = wallis_r(a, b + 2 * r_wallis)
            hi_acc = r_add(hi_acc, r_mul(r_div(r_mul(cr, ep), r_sub((1, 1), eta2)), wt))
        return trim_r(lo_acc, hi_acc)

    def rad_r(d: int):
        if d & 1 == 0:
            return (dfac(d + 1), 1)
        m = (d + 1) >> 1
        return ((1 << m) * fac(m), 1)

    @lru_cache(None)
    def he_dict(n: int):
        out = {}
        for k in range(n // 2 + 1):
            deg = n - 2 * k
            num = fac(n) * (-1 if k & 1 else 1)
            den = (1 << k) * fac(k) * fac(deg)
            out[deg] = rat(num, den)
        return out

    @lru_cache(None)
    def lag_dict(p: int, al: int):
        return {j: rat(ncr(p + al, p - j) * (-1 if j & 1 else 1), fac(j)) for j in range(p + 1)}

    two_div_pi_lo = r_div((2, 1), pi_hi)
    two_div_pi_hi = r_div((2, 1), pi_lo)

    def proj(p: int, q: int, nz: int, er: int, ez: int, mult_r):
        lp = lag_dict(p, q)
        hp = he_dict(nz)
        k_deg = 2 * p + q + nz
        sl = (0, 1)
        sh = (0, 1)
        for j, cj in lp.items():
            cjs = r_mul(cj, (1, 1 << j))
            for dz, cz in hp.items():
                rc = rad_r(2 * j + q + dz)
                al, ah = ang_r(2 * j + q + er + 1, dz + ez)
                co = r_mul(r_mul(mult_r, cjs), r_mul(cz, rc))
                if co[0] >= 0:
                    sl = r_add(sl, r_mul(co, al))
                    sh = r_add(sh, r_mul(co, ah))
                else:
                    sl = r_add(sl, r_mul(co, ah))
                    sh = r_add(sh, r_mul(co, al))
        sl, sh = trim_r(sl, sh)
        if sl[0] >= 0:
            ql, qh = r_mul(sl, sl), r_mul(sh, sh)
        elif sh[0] <= 0:
            ql, qh = r_mul(sh, sh), r_mul(sl, sl)
        else:
            nsl = r_neg(sl)
            mx = sh if r_le(nsl, sh) else nsl
            ql, qh = (0, 1), r_mul(mx, mx)
        nd = fac(nz) if q == 0 else 2 * (p + 1) * fac(nz)
        ql = r_div(ql, (nd, 1))
        qh = r_div(qh, (nd, 1))
        if k_deg & 1 == 1:
            ql = r_mul(ql, two_div_pi_lo)
            qh = r_mul(qh, two_div_pi_hi)
        return trim_r(ql, qh)

    c0 = [((0, 1), (0, 1)) for _ in range(k_max + 1)]
    cth = [((0, 1), (0, 1)) for _ in range(k_max + 1)]
    for k in range(k_max + 1):
        for p in range(k // 2 + 1):
            nz = k - 2 * p
            if nz & 1 == 1:
                pl, ph = proj(p, 0, nz, 0, 1, kp)
                c0[k] = (r_add(c0[k][0], pl), r_add(c0[k][1], ph))
            else:
                pl, ph = proj(p, 0, nz, 1, 0, (-1, 1))
                cth[k] = (r_add(cth[k][0], pl), r_add(cth[k][1], ph))
        if k >= 1:
            for p in range((k - 1) // 2 + 1):
                nz = k - 1 - 2 * p
                if nz & 1 == 0:
                    pl, ph = proj(p, 1, nz, 1, 0, (1, 1))
                    c0[k] = (r_add(c0[k][0], pl), r_add(c0[k][1], ph))
                else:
                    pl, ph = proj(p, 1, nz, 0, 1, kp)
                    cth[k] = (r_add(cth[k][0], pl), r_add(cth[k][1], ph))

    cph = [((0, 1), (0, 1)) for _ in range(k_max + 1)]
    poch = (1, 1)
    for m in range(k_max // 2 + 1):
        k = 2 * m + 1
        if k > k_max:
            break
        if m > 0:
            poch = r_mul(poch, rat(2 * m - 1, 2))
        rt = r_div(r_mul(poch, poch), (4 * fac(m) * fac(m + 1), 1))
        cph[k] = trim_r(r_mul(rt, pi_lo), r_mul(rt, pi_hi))

    return (
        tuple((r_dn(lo), r_up(hi)) for lo, hi in c0),
        tuple((r_dn(lo), r_up(hi)) for lo, hi in cth),
        tuple((r_dn(lo), r_up(hi)) for lo, hi in cph),
    )


def parse_pair(pair, tag: str):
    assert_true(isinstance(pair, list) and len(pair) == 2, f"{tag}: bad pair")
    assert_true(not isinstance(pair[0], bool) and not isinstance(pair[1], bool), f"{tag}: bool")
    assert_true(isinstance(pair[0], int) and isinstance(pair[1], int) and pair[1] > 0, f"{tag}: int")
    return rat(pair[0], pair[1])


def check_triple_int(tr, tag: str):
    assert_true(isinstance(tr, list) and len(tr) == 3, f"{tag}: bad triple")
    for x in tr:
        assert_true(not isinstance(x, bool) and isinstance(x, int) and x > 0, f"{tag}: bad int")
    a, b, c = tr[0], tr[1], tr[2]
    assert_true(a * a + b * b == c * c, f"{tag}: not Pythagorean")
    return a, b, c


def cdf_rat(t, a, b):
    if r_le(t, a):
        return (0, 1)
    if r_le(b, t):
        return (1, 1)
    return r_div(r_sub(t, a), r_sub(b, a))


def horner_series_dec(coeffs, x_lo, x_hi, is_even: bool, k_max: int):
    """Reverse Horner evaluation with Parseval tail bound in decimal scale DEC_B."""
    xl = r_dn(x_lo)
    xh = r_up(x_hi)
    xl2 = dmul_dn(xl, xl)
    xh2 = dmul_up(xh, xh)
    start = 0 if is_even else 1
    top = k_max if (k_max & 1) == start else k_max - 1
    sum_lo = 0
    for k in range(start, top + 1, 2):
        sum_lo += coeffs[k][0]
    rem = DEC_B - sum_lo
    # Reverse Horner: start from tail term rem * x^2 added to top coeff
    acc_lo = 0
    acc_hi = rem if rem > 0 else 0
    for k in range(top, start - 1, -2):
        cl, ch = coeffs[k]
        acc_lo = cl + dmul_dn(acc_lo, xl2)
        acc_hi = ch + dmul_up(acc_hi, xh2)
    if not is_even:
        acc_lo = dmul_dn(acc_lo, xl)
        acc_hi = dmul_up(acc_hi, xh)
    return acc_lo, acc_hi


def run_v2_verification(cert: dict, corrupt_pauli: bool = False, corrupt_bell: bool = False) -> dict:
    t0 = time.monotonic_ns()
    verify_pauli_bitops(corrupt=corrupt_pauli)
    verify_bell_bitops(corrupt=corrupt_bell)

    assert_true(isinstance(cert, dict), "Root must be object")
    claimed = parse_pair(cert["claimed_lb"], "claimed_lb")
    assert_true(r_lt((0, 1), claimed) and r_lt(claimed, (1, 1)), "claimed_lb out of (0,1)")
    w_den = cert["weight_den"]
    k_max = cert["k_max"]
    r_wallis = cert["r_wallis"]
    for nm, val in (("weight_den", w_den), ("k_max", k_max), ("r_wallis", r_wallis)):
        assert_true(not isinstance(val, bool) and isinstance(val, int), f"{nm}: not int")
    assert_true(w_den > 0 and k_max >= 12 and r_wallis >= 24, "Invalid globals")

    raw_comps = cert.get("components")
    assert_true(isinstance(raw_comps, list) and len(raw_comps) > 0, "Empty components")

    comps = []
    w_sum = 0
    kappas = set()
    bps = {(-1, 1), (-2, 3), (-1, 3), (0, 1), (1, 3)}

    for idx, rc in enumerate(raw_comps):
        assert_true(isinstance(rc, dict) and "kind" in rc, f"comp {idx}: malformed")
        kind = rc["kind"]
        wn = rc["weight_num"]
        assert_true(not isinstance(wn, bool) and isinstance(wn, int) and wn > 0, f"comp {idx}: bad weight")
        w_sum += wn
        w_dn = r_dn(rat(wn, w_den))

        if kind == "d2_unif":
            ta = parse_pair(rc["tau_a"], f"comp {idx} tau_a")
            tb = parse_pair(rc["tau_b"], f"comp {idx} tau_b")
            assert_true(r_le((1, 3), ta) and r_lt(ta, tb) and r_le(tb, (1, 2)), f"comp {idx}: bad d2 tau")
            comps.append({"kind": kind, "tau_a": ta, "tau_b": tb, "w_dn": w_dn})
            for t in (ta, tb, r_sub((1, 1), ta), r_sub((1, 1), tb)):
                sp = r_mul(r_neg(r_add((1, 1), r_mul((2, 1), t))), (1, 3))
                if r_le((-1, 1), sp) and r_le(sp, (1, 3)):
                    bps.add(sp)
        elif kind in ("exp_unif", "hyb_ps_unif", "hyb_d2_ps"):
            kp = parse_pair(rc["kappa"], f"comp {idx} kappa")
            assert_true(r_lt((0, 1), kp) and r_le(kp, (1, 1)), f"comp {idx}: bad kappa")
            kappas.add(kp)
            pa, pb, pc = check_triple_int(rc["frame"], f"comp {idx} frame")
            lam = parse_pair(rc["lam"], f"comp {idx} lam")
            a = parse_pair(rc["a"], f"comp {idx} a")
            b = parse_pair(rc["b"], f"comp {idx} b")
            assert_true(r_lt((0, 1), lam) and r_le(lam, (1, 2)), f"comp {idx}: bad lam")
            assert_true(r_lt((0, 1), a) and r_lt(a, b) and r_le(b, (1, 2)), f"comp {idx}: bad [a,b]")
            entry = {
                "kind": kind, "kappa": kp, "lam": lam, "a": a, "b": b, "w_dn": w_dn,
                "s2p_dn": r_dn(rat(2 * pa * pb, pc * pc)),
                "sp2_up": r_up(rat(pa * pa, pc * pc)),
                "cp2_dn": r_dn(rat(pb * pb, pc * pc)),
                "cp2_up": r_up(rat(pb * pb, pc * pc)),
            }
            for t in (a, b):
                for sp in (
                    r_mul(r_neg(r_add((1, 1), r_mul((2, 1), t))), (1, 3)),
                    r_mul(r_neg(r_add((1, 1), r_mul((2, 1), r_sub((1, 1), t)))), (1, 3)),
                    r_mul(r_sub(r_mul((4, 1), t), (1, 1)), (1, 3)),
                ):
                    if r_le((-1, 1), sp) and r_le(sp, (1, 3)):
                        bps.add(sp)
            if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                ta = parse_pair(rc["tau_a"], f"comp {idx} tau_a")
                tb = parse_pair(rc["tau_b"], f"comp {idx} tau_b")
                if kind == "hyb_ps_unif":
                    assert_true(r_le((1, 2), ta) and r_lt(ta, tb) and r_lt(tb, (1, 1)), f"comp {idx}: bad hyb_ps_unif tau")
                else:
                    assert_true(r_le((1, 3), ta) and r_lt(ta, tb) and r_le(tb, (1, 2)), f"comp {idx}: bad hyb_d2_ps tau")
                cn, sn, cd = check_triple_int(rc["bloch_triple"], f"comp {idx} bloch_triple")
                c_r = rat(cn, cd)
                sc_r = rat(sn, cd)
                entry["tau_a"] = ta
                entry["tau_b"] = tb
                entry["c_dn"] = r_dn(c_r)
                entry["c2_dn"] = r_dn(r_mul(c_r, c_r))
                entry["one_plus_sc_dn"] = r_dn(r_add((1, 1), sc_r))
                for t in (ta, tb, r_sub((1, 1), ta), r_sub((1, 1), tb)):
                    sp = r_mul(r_neg(r_add((1, 1), r_mul((2, 1), t))), (1, 3))
                    if r_le((-1, 1), sp) and r_le(sp, (1, 3)):
                        bps.add(sp)
            comps.append(entry)
        else:
            raise RuntimeError(f"comp {idx}: unknown kind {kind!r}")

    assert_true(w_sum == w_den, f"Weight sum {w_sum} != {w_den}")

    mh_dec = {kp: mh_series_dec(kp[0], kp[1], k_max, r_wallis) for kp in sorted(kappas)}
    e1_lam = {}
    e2_lam = {}
    for c in comps:
        if "lam" in c and c["lam"] not in e2_lam:
            e1_lam[c["lam"]] = exp_neg_sq4_dec(c["lam"])[0]
            e2_lam[c["lam"]] = exp_neg_sq4_dec(r_mul((2, 1), c["lam"]))[0]

    claimed_up = r_up(claimed)

    def comm_r1_dec(c, f0_lo: int, fsum_lo: int, z_lo, omz_hi, ecache: dict):
        lam = c["lam"]
        if lam not in ecache:
            e1_dn = exp_neg_sq4_dec(r_mul(lam, omz_hi))[0]
            e2_dn = dmul_dn(e1_dn, e1_dn)
            e2z_up = exp_neg_sq4_dec(r_mul(r_mul((2, 1), lam), z_lo))[1]
            rad = DEC_B - e2z_up
            sin_dn = 0 if rad <= 0 else dec_sqrt_dn(rad)
            ecache[lam] = (e1_dn, e2_dn, sin_dn)
        e1_dn, e2_dn, sin_dn = ecache[lam]
        a, b = c["a"], c["b"]
        p_act = cdf_rat(z_lo, a, b)
        p_lt = cdf_rat(omz_hi, a, b)
        p_free = r_sub((1, 1), p_lt)
        p_both = r_sub(p_act, p_lt) if r_lt(p_lt, p_act) else (0, 1)
        p_only = r_sub(p_act, p_both)
        pf_dn = r_dn(p_free)
        pb_dn = r_dn(p_both)
        po_dn = r_dn(p_only)
        e_c2 = e2_dn + dmul_dn(pf_dn, DEC_B - e2_dn)
        e_ac = pb_dn + dmul_dn(po_dn, e1_dn)
        yx = dmul_dn(dmul_dn(dmul_dn(e_ac, sin_dn), c["s2p_dn"]), fsum_lo)
        return (DEC_B + dmul_dn(e_c2, f0_lo) + yx) // 2, e1_dn, pf_dn

    def gap_r1(s_lo, s_hi) -> int:
        x_lo = r_neg(s_hi)
        z_lo = r_mul(r_sub((-1, 1), r_mul((3, 1), s_hi)), (1, 2))
        z_hi = r_mul(r_sub((-1, 1), r_mul((3, 1), s_lo)), (1, 2))
        omz_hi = r_sub((1, 1), z_lo)

        fv = {}
        for kp, (c0, cth, cph) in mh_dec.items():
            f0_lo, _ = horner_series_dec(c0, x_lo, x_lo, False, k_max)
            fth_lo, _ = horner_series_dec(cth, x_lo, x_lo, True, k_max)
            fph_lo, _ = horner_series_dec(cph, x_lo, x_lo, False, k_max)
            fv[kp] = (f0_lo, fth_lo + fph_lo)

        ecache = {}
        eng = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                fz = cdf_rat(z_lo, c["tau_a"], c["tau_b"])
                f1mz = cdf_rat(omz_hi, c["tau_a"], c["tau_b"])
                ef = r_add(r_add((1, 2), r_mul((3, 5), fz)), r_mul((9, 10), r_sub((1, 1), f1mz)))
                eng += dmul_dn(c["w_dn"], r_dn(ef))
            elif kind == "exp_unif":
                f0_lo, fsum_lo = fv[c["kappa"]]
                ec, _, _ = comm_r1_dec(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                eng += dmul_dn(c["w_dn"], ec)
            elif kind == "hyb_ps_unif":
                f0_lo, fsum_lo = fv[c["kappa"]]
                ec, e1_dn, pf_dn = comm_r1_dec(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                e_in = dmul_dn((DEC_B + f0_lo) // 2, c["one_plus_sc_dn"])
                ec1 = e1_dn + dmul_dn(pf_dn, DEC_B - e1_dn)
                e_3b = (DEC_B + dmul_dn(dmul_dn(c["c_dn"], ec1), f0_lo)) // 2
                e_3c = (DEC_B + dmul_dn(c["c2_dn"], f0_lo)) // 2
                e_out = min(ec, e_3b, e_3c)
                p1_lo = r_dn(cdf_rat(z_lo, c["tau_a"], c["tau_b"]))
                p1_hi = r_up(cdf_rat(z_hi, c["tau_a"], c["tau_b"]))
                p3_hi = r_up(cdf_rat(omz_hi, c["tau_a"], c["tau_b"]))
                t1 = dmul_dn(p1_lo, e_in - ec) if e_in >= ec else -dmul_up(p1_hi, ec - e_in)
                t3 = dmul_up(p3_hi, ec - e_out)
                eng += dmul_dn(c["w_dn"], ec + t1 - t3)
            elif kind == "hyb_d2_ps":
                f0_lo, fsum_lo = fv[c["kappa"]]
                ec, e1_dn, pf_dn = comm_r1_dec(c, f0_lo, fsum_lo, z_lo, omz_hi, ecache)
                e_in = dmul_dn((DEC_B + f0_lo) // 2, c["one_plus_sc_dn"])
                ec1 = e1_dn + dmul_dn(pf_dn, DEC_B - e1_dn)
                e_3b = (DEC_B + dmul_dn(dmul_dn(c["c_dn"], ec1), f0_lo)) // 2
                e_3c = (DEC_B + dmul_dn(c["c2_dn"], f0_lo)) // 2
                e_out = min(ec, e_3b, e_3c)
                if e_in >= e_out:
                    pin = r_add(
                        r_mul((2, 5), cdf_rat(z_lo, c["tau_a"], c["tau_b"])),
                        r_mul((3, 5), r_sub((1, 1), cdf_rat(omz_hi, c["tau_a"], c["tau_b"]))),
                    )
                    em = e_out + dmul_dn(r_dn(pin), e_in - e_out)
                else:
                    em = e_in
                eng += dmul_dn(c["w_dn"], em)

        sdp_up = r_up(r_mul(r_sub((1, 1), r_mul((3, 1), s_lo)), (1, 2)))
        return eng - dmul_up(claimed_up, sdp_up)

    def gap_r2(s_lo, s_hi) -> int:
        x_lo = r_neg(s_hi)
        x_hi = r_neg(s_lo)
        yy_hi = r_mul(r_add((1, 1), r_mul((3, 1), s_hi)), (1, 4))

        fv = {}
        for kp, (c0, cth, cph) in mh_dec.items():
            f0_lo, _ = horner_series_dec(c0, x_lo, x_lo, False, k_max)
            _, fth_hi = horner_series_dec(cth, x_hi, x_hi, True, k_max)
            fph_lo, _ = horner_series_dec(cph, x_lo, x_lo, False, k_max)
            fv[kp] = (f0_lo, fth_hi, fph_lo)

        eng = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                eng += dmul_dn(c["w_dn"], DEC_B // 2)
            else:
                f0_lo, fth_hi, fph_lo = fv[c["kappa"]]
                e2_dn = e2_lam[c["lam"]]
                nyy_lo = dmul_dn(c["cp2_dn"], fph_lo) - dmul_up(c["sp2_up"], fth_hi)
                if nyy_lo < 0:
                    p_yy_up = r_up(cdf_rat(yy_hi, c["a"], c["b"]))
                    yy_lo = -dmul_up(dmul_up(p_yy_up, DEC_B - e2_dn), -nyy_lo)
                else:
                    yy_lo = 0
                ec = (DEC_B + dmul_dn(e2_dn, f0_lo) + yy_lo) // 2
                if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                    e1_dn = e1_lam[c["lam"]]
                    e_3b = (DEC_B + dmul_dn(dmul_dn(c["c_dn"], e1_dn), f0_lo)) // 2
                    e_3c = (DEC_B + dmul_dn(c["c2_dn"], f0_lo)) // 2
                    em = min(ec, e_3b, e_3c)
                else:
                    em = ec
                eng += dmul_dn(c["w_dn"], em)

        sdp_up = r_up(r_mul(r_sub((1, 1), r_mul((3, 1), s_lo)), (1, 2)))
        return eng - dmul_up(claimed_up, sdp_up)

    def gap_r3(s_lo, s_hi) -> int:
        x_hi = s_hi
        yy_hi = r_mul(r_add((1, 1), r_mul((3, 1), s_hi)), (1, 4))

        fv = {}
        for kp, (c0, cth, cph) in mh_dec.items():
            _, f0_hi = horner_series_dec(c0, x_hi, x_hi, False, k_max)
            _, fth_hi = horner_series_dec(cth, x_hi, x_hi, True, k_max)
            _, fph_hi = horner_series_dec(cph, x_hi, x_hi, False, k_max)
            fv[kp] = (f0_hi, fth_hi, fph_hi)

        eng = 0
        for c in comps:
            kind = c["kind"]
            if kind == "d2_unif":
                eng += dmul_dn(c["w_dn"], DEC_B // 2)
            else:
                f0_hi, fth_hi, fph_hi = fv[c["kappa"]]
                e2_dn = e2_lam[c["lam"]]
                nyy_lo = -dmul_up(c["sp2_up"], fth_hi) - dmul_up(c["cp2_up"], fph_hi)
                p_yy_up = r_up(cdf_rat(yy_hi, c["a"], c["b"]))
                yy_lo = -dmul_up(dmul_up(p_yy_up, DEC_B - e2_dn), -nyy_lo) if nyy_lo < 0 else 0
                ec = (DEC_B - f0_hi + yy_lo) // 2
                if kind in ("hyb_ps_unif", "hyb_d2_ps"):
                    ep = (DEC_B - f0_hi) // 2
                    em = ec if ec < ep else ep
                else:
                    em = ec
                eng += dmul_dn(c["w_dn"], em)

        sdp_up = r_up(r_mul(r_sub((1, 1), r_mul((3, 1), s_lo)), (1, 2)))
        return eng - dmul_up(claimed_up, sdp_up)

    # Sort breakpoints using raw integer cross-multiplication key (no floats!)
    from functools import cmp_to_key
    pts = sorted(bps, key=cmp_to_key(lambda a, b: -1 if r_lt(a, b) else (1 if r_lt(b, a) else 0)))
    assert_true(r_eq(pts[0], (-1, 1)) and r_eq(pts[-1], (1, 3)), "Breakpoints do not span [-1, 1/3]")

    # RIGHT-TO-LEFT gap-free coverage from +1/3 down to -1!
    leaves = [0, 0, 0]
    min_g = None
    max_d = 0
    cursor = (1, 3)

    for i in range(len(pts) - 2, -1, -1):
        a0, b0 = pts[i], pts[i + 1]
        assert_true(r_eq(b0, cursor), "Right-to-left breakpoint gap")
        if r_le(b0, (-1, 3)):
            reg, fn = 0, gap_r1
        elif r_le(b0, (0, 1)):
            reg, fn = 1, gap_r2
        else:
            reg, fn = 2, gap_r3

        stack = [(a0, b0, 0)]
        while stack:
            lo, hi, dep = stack.pop()
            g = fn(lo, hi)
            if g > 0:
                assert_true(r_eq(hi, cursor), "Right-to-left DFS gap")
                cursor = lo
                leaves[reg] += 1
                if dep > max_d:
                    max_d = dep
                if min_g is None or g < min_g:
                    min_g = g
            else:
                assert_true(dep < 44, f"V2 depth limit hit on [{lo}, {hi}], gap={g}")
                mid = r_mul(r_add(lo, hi), (1, 2))
                stack.append((lo, mid, dep + 1))
                stack.append((mid, hi, dep + 1))

    assert_true(r_eq(cursor, (-1, 1)), f"Incomplete right-to-left coverage: {cursor}")
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    min_g_p12 = (min_g * (10**12)) // DEC_B
    return {
        "claimed_num": claimed[0],
        "claimed_den": claimed[1],
        "components": len(comps),
        "breakpoints": len(pts),
        "leaves_total": sum(leaves),
        "leaves_by_region": leaves,
        "max_depth": max_d,
        "min_margin_1e12": min_g_p12,
        "elapsed_ms": elapsed_ms,
    }


def main() -> None:
    default_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates", "cert_c50a_record.json")
    path = sys.argv[1] if len(sys.argv) > 1 else default_p
    cert, sha = read_strict_json(path)
    res = run_v2_verification(cert)
    print(f"V2 PASS (decimal 10^28, Machin pi, no fractions, R-to-L): C_50a >= {res['claimed_num']}/{res['claimed_den']}")
    print(f"  Components: {res['components']}, Breakpoints: {res['breakpoints']}, Leaves: {res['leaves_total']} (R1={res['leaves_by_region'][0]}, R2={res['leaves_by_region'][1]}, R3={res['leaves_by_region'][2]}), MaxDepth: {res['max_depth']}")
    print(f"  Min certified margin >= {res['min_margin_1e12']}e-12, Elapsed: {res['elapsed_ms']} ms")
    print(f"  SHA256: {sha}")


if __name__ == "__main__":
    main()
