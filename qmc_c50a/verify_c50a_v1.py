"""
Standalone zero-float, zero-division, zero-assert Verifier V1 for Problem 50a (Quantum Max Cut).
Certifies C_50a >= 313021/500000 = 0.626042* for Conical-Collar multi-shell axisymmetric 3D Gaussian
maps with multi-frame commuting circuits (exp_unif) and continuous-threshold hybrid partial singlets
(hyb_cont).

Orthogonal V1 design choices:
- Exact fractions.Fraction for rational algebra + binary dyadic fixed-point (2^96 eval, 2^160 coeff)
- Stormer-Gauss 3-term pi enclosure
- Base-2 halving/squaring exp(-x) enclosure
- Newton integer square root (v1_isqrt)
- Chebyshev Q_m(-1) > 0 sign check + exact rational Chebyshev residual L1 <= delta_m <= 1/4
- Exact Wallis b-first table + 3-term Chebyshev k-recurrence for J_raw(a, b, k)
- Explicit Kronecker matrix products in Z[i] for D^2=6D, 4x4 Bell algebra, 3-qubit circuit at (4,3,5) & (12,5,13)
- Forward Horner series evaluation + left-to-right recursive DFS over [-1, 1/3]
"""

import json
import sys
import time
from fractions import Fraction

V1_SHIFT = 96
V1_ONE = 1 << V1_SHIFT
V1_CSHIFT = 160
V1_CONE = 1 << V1_CSHIFT
V1_DSHIFT = V1_CSHIFT - V1_SHIFT


def v1_fail(msg):
    raise ValueError("V1_FAIL: " + msg)


def v1_check(cond, msg):
    if not cond:
        v1_fail(msg)


def v1_reject_float(s):
    v1_fail("Floating-point literal banned in certificate JSON: " + s)


def v1_reject_const(s):
    v1_fail("Non-finite JSON constant banned: " + s)


def v1_reject_dup_keys(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            v1_fail("Duplicate JSON key: " + str(k))
        out[k] = v
    return out


def v1_load_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    return json.loads(
        raw,
        parse_float=v1_reject_float,
        parse_constant=v1_reject_const,
        object_pairs_hook=v1_reject_dup_keys,
    )


def v1_parse_int(x, label):
    v1_check(type(x) is int, label + " must be int")
    return x


def v1_parse_frac(obj, label):
    v1_check(isinstance(obj, list) and len(obj) == 2, label + " must be [num, den]")
    n = v1_parse_int(obj[0], label + ".num")
    d = v1_parse_int(obj[1], label + ".den")
    v1_check(d > 0, label + ".den must be > 0")
    return Fraction(n, d)


def v1_isqrt(n):
    v1_check(n >= 0, "isqrt negative")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def v1_q_lo(q, sh=V1_SHIFT):
    n = q.numerator
    d = q.denominator
    if n >= 0:
        return (n << sh) // d
    return -(((-n << sh) + d - 1) // d)


def v1_q_hi(q, sh=V1_SHIFT):
    n = q.numerator
    d = q.denominator
    if n >= 0:
        return ((n << sh) + d - 1) // d
    return -((-n << sh) // d)


def v1_q_iv(q, sh=V1_SHIFT):
    return (v1_q_lo(q, sh), v1_q_hi(q, sh))


def v1_mul_lo(a, b, sh=V1_SHIFT):
    p = a * b
    if p >= 0:
        return p >> sh
    return -((-p + (1 << sh) - 1) >> sh)


def v1_mul_hi(a, b, sh=V1_SHIFT):
    p = a * b
    if p >= 0:
        return (p + (1 << sh) - 1) >> sh
    return -((-p) >> sh)


def v1_iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v1_iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def v1_iv_mul_nn(a, b, sh=V1_SHIFT):
    return ((a[0] * b[0]) >> sh, (a[1] * b[1] + (1 << sh) - 1) >> sh)


def v1_iv_mul(a, b, sh=V1_SHIFT):
    c0 = a[0] * b[0]
    c1 = a[0] * b[1]
    c2 = a[1] * b[0]
    c3 = a[1] * b[1]
    lo = c0
    if c1 < lo:
        lo = c1
    if c2 < lo:
        lo = c2
    if c3 < lo:
        lo = c3
    hi = c0
    if c1 > hi:
        hi = c1
    if c2 > hi:
        hi = c2
    if c3 > hi:
        hi = c3
    lo_s = (lo >> sh) if lo >= 0 else -((-lo + (1 << sh) - 1) >> sh)
    hi_s = ((hi + (1 << sh) - 1) >> sh) if hi >= 0 else -((-hi) >> sh)
    return (lo_s, hi_s)


def v1_iv_scale_q(iv, q):
    n = q.numerator
    d = q.denominator
    if n == 0:
        return (0, 0)
    if n > 0:
        lo = (iv[0] * n) // d if iv[0] >= 0 else -(((-iv[0]) * n + d - 1) // d)
        hi = (iv[1] * n + d - 1) // d if iv[1] >= 0 else -(((-iv[1]) * n) // d)
        return (lo, hi)
    m = -n
    lo = -((iv[1] * m + d - 1) // d) if iv[1] >= 0 else ((-iv[1]) * m) // d
    hi = -((iv[0] * m) // d) if iv[0] >= 0 else ((-iv[0]) * m + d - 1) // d
    return (lo, hi)


def v1_iv_div_int(iv, d):
    v1_check(d > 0, "div_int non-positive")
    lo = iv[0] // d if iv[0] >= 0 else -(((-iv[0]) + d - 1) // d)
    hi = (iv[1] + d - 1) // d if iv[1] >= 0 else -((-iv[1]) // d)
    return (lo, hi)


def v1_iv_sq(iv, sh=V1_SHIFT):
    if iv[0] >= 0:
        return ((iv[0] * iv[0]) >> sh, (iv[1] * iv[1] + (1 << sh) - 1) >> sh)
    if iv[1] <= 0:
        return ((iv[1] * iv[1]) >> sh, (iv[0] * iv[0] + (1 << sh) - 1) >> sh)
    m = -iv[0] if -iv[0] > iv[1] else iv[1]
    return (0, (m * m + (1 << sh) - 1) >> sh)


def v1_iv_sqrt(iv, sh=V1_SHIFT):
    v1_check(iv[0] >= 0, "sqrt negative")
    lo = v1_isqrt(iv[0] << sh)
    hi_arg = iv[1] << sh
    hi = v1_isqrt(hi_arg)
    if hi * hi < hi_arg:
        hi += 1
    return (lo, hi)


def v1_iv_recip(iv, sh=V1_SHIFT):
    v1_check(iv[0] > 0, "recip non-positive")
    num = 1 << (2 * sh)
    return (num // iv[1], (num + iv[0] - 1) // iv[0])


def v1_atan_recip_iv(q_int, terms, sh):
    # atan(1/q) alternating series with exact truncation bracket
    lo = 0
    hi = 0
    p_pow = q_int
    q2 = q_int * q_int
    k = 0
    while k < terms:
        den = (2 * k + 1) * p_pow
        t_lo = (1 << sh) // den
        t_hi = ((1 << sh) + den - 1) // den
        if (k & 1) == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        p_pow *= q2
        k += 1
    rem_den = (2 * terms + 1) * p_pow
    rem_hi = ((1 << sh) + rem_den - 1) // rem_den
    if (terms & 1) == 0:
        hi += rem_hi
    else:
        lo -= rem_hi
    return (lo, hi)


def v1_pi_stormer_iv(sh=V1_CSHIFT):
    # pi = 4 * (6*atan(1/8) + 2*atan(1/57) + atan(1/239))
    a1 = v1_atan_recip_iv(8, 36, sh)
    a2 = v1_atan_recip_iv(57, 22, sh)
    a3 = v1_atan_recip_iv(239, 16, sh)
    lo = 4 * (6 * a1[0] + 2 * a2[0] + a3[0])
    hi = 4 * (6 * a1[1] + 2 * a2[1] + a3[1])
    return (lo, hi)


def v1_exp_neg_scalar(x_int, sh=V1_SHIFT):
    # x_int >= 0 fixed-point at shift sh; returns (lo, hi) for exp(-x) via base-2 halving/squaring
    v1_check(x_int >= 0, "exp_neg negative arg")
    one = 1 << sh
    if x_int == 0:
        return (one, one)
    halves = 0
    y = x_int
    thresh = one >> 4
    while y > thresh:
        y = (y + 1) >> 1
        halves += 1
    # Note: y_lo <= x / 2^halves <= y_hi
    # Compute exact bracket for x / 2^halves:
    y_lo = x_int >> halves
    y_hi = (x_int + (1 << halves) - 1) >> halves
    # exp(-t) is decreasing: exp(-y_hi) <= exp(-x/2^h) <= exp(-y_lo)
    # Alternating Taylor sum for exp(-u) where 0 <= u <= 1/16:
    def taylor_exp_neg(u):
        # 24 terms -> remainder < (1/16)^24 / 24! << 2^-170
        s_lo = one
        s_hi = one
        term_lo = one
        term_hi = one
        k = 1
        while k <= 24:
            term_lo = (term_lo * u) >> sh
            term_lo = term_lo // k
            term_hi = ((term_hi * u + (1 << sh) - 1) >> sh)
            term_hi = (term_hi + k - 1) // k
            if (k & 1) == 1:
                s_lo -= term_hi
                s_hi -= term_lo
            else:
                s_lo += term_lo
                s_hi += term_hi
            k += 1
        # k=25 is odd -> subtracted; k=24 was added -> true value <= s_hi, >= s_lo - rem
        rem = ((term_hi * u + (1 << sh) - 1) >> sh)
        rem = (rem + 24) // 25
        s_lo -= rem
        if s_lo < 0:
            s_lo = 0
        if s_hi > one:
            s_hi = one
        return (s_lo, s_hi)

    e_lo = taylor_exp_neg(y_hi)[0]
    e_hi = taylor_exp_neg(y_lo)[1]
    res = (e_lo, e_hi)
    i = 0
    while i < halves:
        res = v1_iv_mul_nn(res, res, sh)
        i += 1
    return res


def v1_exp_neg_iv(x_iv, sh=V1_SHIFT):
    v1_check(x_iv[0] >= 0, "exp_neg_iv negative")
    return (v1_exp_neg_scalar(x_iv[1], sh)[0], v1_exp_neg_scalar(x_iv[0], sh)[1])


# --- Exact Z[i] Kronecker algebra checks ---

def v1_zi_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v1_zi_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def v1_kron(A, B):
    ra = len(A)
    ca = len(A[0])
    rb = len(B)
    cb = len(B[0])
    out = [[(0, 0)] * (ca * cb) for _ in range(ra * rb)]
    i = 0
    while i < ra:
        j = 0
        while j < ca:
            aij = A[i][j]
            if aij != (0, 0):
                p = 0
                while p < rb:
                    q = 0
                    while q < cb:
                        out[i * rb + p][j * cb + q] = v1_zi_mul(aij, B[p][q])
                        q += 1
                    p += 1
            j += 1
        i += 1
    return out


def v1_mat_add(A, B):
    n = len(A)
    return [[v1_zi_add(A[i][j], B[i][j]) for j in range(n)] for i in range(n)]


def v1_mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    klen = len(B)
    out = [[(0, 0)] * m for _ in range(n)]
    i = 0
    while i < n:
        j = 0
        while j < m:
            acc = (0, 0)
            k = 0
            while k < klen:
                if A[i][k] != (0, 0) and B[k][j] != (0, 0):
                    acc = v1_zi_add(acc, v1_zi_mul(A[i][k], B[k][j]))
                k += 1
            out[i][j] = acc
            j += 1
        i += 1
    return out


def v1_verify_algebra():
    I2 = [[(1, 0), (0, 0)], [(0, 0), (1, 0)]]
    X2 = [[(0, 0), (1, 0)], [(1, 0), (0, 0)]]
    Y2 = [[(0, 0), (0, -1)], [(0, 1), (0, 0)]]
    Z2 = [[(1, 0), (0, 0)], [(0, 0), (-1, 0)]]

    # 1. Triangle positivity operator D = 3 I_8 + sum_{i<j} (XX + YY + ZZ) satisfies D^H = D, D^2 = 6D, tr(D) = 24
    I8 = v1_kron(v1_kron(I2, I2), I2)
    D = [[(3 * I8[i][j][0], 0) for j in range(8)] for i in range(8)]
    for P in (X2, Y2, Z2):
        D = v1_mat_add(D, v1_kron(v1_kron(P, P), I2))
        D = v1_mat_add(D, v1_kron(v1_kron(P, I2), P))
        D = v1_mat_add(D, v1_kron(v1_kron(I2, P), P))
    D2 = v1_mat_mul(D, D)
    tr = (0, 0)
    for i in range(8):
        tr = v1_zi_add(tr, D[i][i])
        for j in range(8):
            v1_check(D[i][j] == (D[j][i][0], -D[j][i][1]), "D not Hermitian")
            v1_check(D2[i][j] == (6 * D[i][j][0], 6 * D[i][j][1]), "D^2 != 6D")
    v1_check(tr == (24, 0), "tr(D) != 24")

    # 2. 4x4 Bell-basis rank-1 partial singlet check at Pythagorean triple (35, 12, 37)
    # |psi> = (1/sqrt(2)) (sqrt(1+S)|Psi^-> + sqrt(1-S)|Phi^->) wait:
    # Let p = 7, q = 5 (p^2+q^2 = 74, (p^2-q^2)/(p^2+q^2) = 24/74 = 12/37 = S, 2pq/(p^2+q^2) = 70/74 = 35/37 = c)
    # State in computational basis {|00>, |01>, |10>, |11>}:
    # |psi_unnorm> = p (|01> - |10>) + q (|00> - |11>) = [q, p, -p, -q]
    # Wait: check <Z1> = 0, <Z2> = 0; for rotated Z-marginals c*v_u, c*v_v:
    # Use |psi_z> = p (|01> - |10>) + q (|00> + |11>) ? No, let's check |psi> = [q, p, -p, -q] vs [p+q, 0, 0, p-q]:
    # In Bell basis: |Psi^-> = [0,1,-1,0]/sqrt(2), |Phi^+> = [1,0,0,1]/sqrt(2), |Phi^-> = [1,0,0,-1]/sqrt(2)
    # Take |psi(delta=pi)> = a|Psi^-> + b|Phi^-> -> [b, a, -a, -b]; <X1X2> = -(a^2+b^2), <Y1Y2> = b^2-a^2, <Z1Z2> = b^2-a^2
    # Wait: we need reduced Bloch vectors (0,0,c) and (0,0,-c) for anti-aligned v_u=-v_v (delta=pi):
    # |psi> = a |01> - b |10> with a^2+b^2 = 1 => <Z1> = a^2-b^2 = c, <Z2> = b^2-a^2 = -c,
    # <X1X2> = -2ab = -S, <Y1Y2> = -2ab = -S, <Z1Z2> = -1 => H_e = (1 + 1 + 2S)/2 = 1 + S!
    # Check for exact (a, b) with a^2+b^2 = 37*2 = 74? Even better: take (a, b) = (7, 1) -> c = (49-1)/50 = 24/25, S = 14/50 = 7/25!
    # More generally for any (a, b) in Z^2: N = a^2+b^2, c = (a^2-b^2)/N, S = 2ab/N => c^2 + S^2 = 1!
    # Verify on |psi> = [0, a, -b, 0] (anti-aligned) and |psi'> = [a, 0, 0, -b] (wait: for general angle delta,
    # |psi(delta)> = p sin(d/2) |Psi^-> + p cos(d/2) |Phi^+> + q |Phi^-> where p^2=(1+S)/2, q^2=(1-S)/2)!
    # Check exact identity at delta = pi (anti-aligned) and delta = 0 (aligned) using (p, q) = (7, 5):
    # At delta = pi: v_pi = [q, p, -p, -q] = [5, 7, -7, -5], norm^2 = 2*(49+25) = 148
    # At delta = 0:  v_0  = [p+q, 0, 0, p-q] = [12, 0, 0, 2], norm^2 = 148
    # Wait: check <Z1> on v_0: (144 - 4)/148 = 140/148 = 35/37 = c! <Z2> on v_0: (144 - 4)/148 = 35/37 = c!
    # <X1X2> on v_0 = 2*12*2 / 148 = 48/148 = 12/37 = S; <Y1Y2> on v_0 = -48/148 = -S; <Z1Z2> = 1!
    # So <H_e> on v_0 = (1 - S + S - 1)/2 = 0 = (1 - 1)/2 * (1 + S)!
    # Check on v_pi = [0, p+q, -(p-q), 0] = [0, 12, -2, 0] (which is (I x X) v_0 up to sign):
    # <Z1> = (144-4)/148 = 35/37 = c, <Z2> = -35/37 = -c, <X1X2> = -48/148 = -S, <Y1Y2> = -48/148 = -S, <Z1Z2> = -1!
    # So <H_e> on v_pi = (1 + S + S + 1)/2 = 1 + S = (1 + 1)/2 * (1 + S)!
    XX = v1_kron(X2, X2)
    YY = v1_kron(Y2, Y2)
    ZZ = v1_kron(Z2, Z2)
    ZI = v1_kron(Z2, I2)
    IZ = v1_kron(I2, Z2)

    def exp_val(vec, M):
        acc = (0, 0)
        for i in range(len(vec)):
            for j in range(len(vec)):
                t = v1_zi_mul((vec[i][0], -vec[i][1]), v1_zi_mul(M[i][j], vec[j]))
                acc = v1_zi_add(acc, t)
        return acc

    # Aligned state (delta=0): [12, 0, 0, 2], norm^2 = 148, c = 35/37, S = 12/37
    v0 = [(12, 0), (0, 0), (0, 0), (2, 0)]
    v1_check(exp_val(v0, ZI) == (140, 0), "Bell v0 Z1")
    v1_check(exp_val(v0, IZ) == (140, 0), "Bell v0 Z2")
    v1_check(exp_val(v0, XX) == (48, 0), "Bell v0 XX")
    v1_check(exp_val(v0, YY) == (-48, 0), "Bell v0 YY")
    v1_check(exp_val(v0, ZZ) == (148, 0), "Bell v0 ZZ")
    # Anti-aligned state (delta=pi): [0, 12, -2, 0], norm^2 = 148
    vpi = [(0, 0), (12, 0), (-2, 0), (0, 0)]
    v1_check(exp_val(vpi, ZI) == (140, 0), "Bell vpi Z1")
    v1_check(exp_val(vpi, IZ) == (-140, 0), "Bell vpi Z2")
    v1_check(exp_val(vpi, XX) == (-48, 0), "Bell vpi XX")
    v1_check(exp_val(vpi, YY) == (-48, 0), "Bell vpi YY")
    v1_check(exp_val(vpi, ZZ) == (-148, 0), "Bell vpi ZZ")

    # 3. 3-qubit commuting circuit check G_12(a) G_23(b) |000> at Pythagorean angles (4,3,5) and (12,5,13)
    # exp(i theta/2 Y_u Y_v) = cos(theta/2) I + i sin(theta/2) Y_u Y_v
    # Use half-angles: cos(a/2)=4/5, sin(a/2)=3/5 => cos(a)=7/25, sin(a)=24/25
    #                  cos(b/2)=12/13, sin(b/2)=5/13 => cos(b)=119/169, sin(b)=120/169
    YYI = v1_kron(v1_kron(Y2, Y2), I2)
    IYY = v1_kron(v1_kron(I2, Y2), Y2)
    G1 = [[v1_zi_add((4 * I8[i][j][0], 0), v1_zi_mul((0, 3), YYI[i][j])) for j in range(8)] for i in range(8)]
    G2 = [[v1_zi_add((12 * I8[i][j][0], 0), v1_zi_mul((0, 5), IYY[i][j])) for j in range(8)] for i in range(8)]
    # Check commutativity G1 G2 == G2 G1
    G12 = v1_mat_mul(G1, G2)
    G21 = v1_mat_mul(G2, G1)
    v1_check(G12 == G21, "3-qubit circuit gates do not commute")
    psi = [G12[i][0] for i in range(8)]  # G1 G2 |000>, norm^2 = 5^2 * 13^2 = 4225
    norm2 = 4225
    ZZI = v1_kron(v1_kron(Z2, Z2), I2)
    XYI = v1_kron(v1_kron(X2, Y2), I2)
    YXI = v1_kron(v1_kron(Y2, X2), I2)
    ZIZ = v1_kron(v1_kron(Z2, I2), Z2)
    XIX = v1_kron(v1_kron(X2, I2), X2)
    # Exact correlators on edge (1,2): <Z1Z2> = cos(b) = 119/169; <X1Y2> = <Y1X2> = -sin(a)*cos(b)? Wait: check sign!
    # exp(+i a/2 Y1Y2) |00> = cos(a/2)|00> - i sin(a/2)|11> => <X1Y2> = +sin(a), <Y1X2> = +sin(a)!
    YIY = v1_kron(v1_kron(Y2, I2), Y2)
    v1_check(exp_val(psi, ZZI) == (119 * 25, 0), "3q Z1Z2 mismatch")
    v1_check(exp_val(psi, XYI) == (-24 * 169, 0), "3q X1Y2 mismatch")
    v1_check(exp_val(psi, YXI) == (-24 * 119, 0), "3q Y1X2 mismatch")
    v1_check(exp_val(psi, ZIZ) == (7 * 119, 0), "3q Z1Z3 mismatch")
    v1_check(exp_val(psi, XIX) == (24 * 120, 0), "3q X1X3 mismatch")
    v1_check(exp_val(psi, YIY) == (0, 0), "3q Y1Y3 mismatch")


# --- Exact Chebyshev Q_m enclosure for Conical-Collar shell ---

def v1_cheb_mul_q(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj == 0:
                continue
            p = ai * bj
            out[i + j] += p * Fraction(1, 2)
            out[abs(i - j)] += p * Fraction(1, 2)
    return out


def v1_certify_collar_shell(a_q, beta_q, Q_q, delta_q, label):
    v1_check(a_q > 0, label + " a <= 0")
    v1_check(beta_q > 0, label + " beta <= 0")
    v1_check(delta_q > 0 and delta_q <= Fraction(1, 4), label + " delta out of (0, 1/4]")
    v1_check(len(Q_q) >= 1, label + " empty Q_cheb")
    # V1 checks Q_m(-1) > 0: T_k(-1) = (-1)^k
    q_at_m1 = Fraction(0)
    for k, qk in enumerate(Q_q):
        q_at_m1 += qk if (k & 1) == 0 else -qk
    v1_check(q_at_m1 > 0, label + " Q(-1) <= 0")
    # D(s) = (a^2 + beta^2) + 2*beta*s + (1 - a^2)*s^2, s = (y+1)/2
    c0 = a_q * a_q + beta_q * beta_q
    c1 = 2 * beta_q
    c2 = 1 - a_q * a_q
    D_ch = [
        c0 + c1 * Fraction(1, 2) + c2 * Fraction(3, 8),
        c1 * Fraction(1, 2) + c2 * Fraction(1, 2),
        c2 * Fraction(1, 8),
    ]
    R = v1_cheb_mul_q(v1_cheb_mul_q(Q_q, Q_q), D_ch)
    R[0] -= 1
    l1 = Fraction(0)
    for r in R:
        l1 += -r if r < 0 else r
    v1_check(l1 <= delta_q, label + " Chebyshev L1 residual exceeds delta")


# --- All-positive Kummer radial moments ---

def v1_kummer_cdf_iv(d, R_q, sqrt_2_over_pi_iv, sh=V1_CSHIFT):
    # mu_d(R) = sqrt(2/pi) int_0^R r^{d+2} exp(-r^2/2) dr
    if R_q is None:
        # int_0^inf r^{d+2} exp(-r^2/2) dr:
        # d even: (d+1)!! * sqrt(pi/2) => mu_d(inf) = (d+1)!!
        # d odd (d = 2q-1): 2^q * q! => mu_d(inf) = sqrt(2/pi) * 2^q * q!
        if (d & 1) == 0:
            df = 1
            k = 1
            while k <= d + 1:
                df *= k
                k += 2
            v = df << sh
            return (v, v)
        q = (d + 1) >> 1
        fac = 1
        k = 2
        while k <= q:
            fac *= k
            k += 1
        scale = (1 << q) * fac
        return (sqrt_2_over_pi_iv[0] * scale, sqrt_2_over_pi_iv[1] * scale)

    xi_q = R_q * R_q * Fraction(1, 2)
    xi_iv = v1_q_iv(xi_q, sh)
    exp_neg_xi = v1_exp_neg_iv(xi_iv, sh)
    if (d & 1) == 0:
        # sqrt(2/pi) * exp(-xi) * R^{d+3} * sum_{n>=0} R^{2n} / ((d+3)(d+5)...(d+2n+3))
        R2_q = R_q * R_q
        r_pow_q = R_q ** (d + 3)
        pref = v1_iv_mul_nn(v1_iv_mul_nn(sqrt_2_over_pi_iv, exp_neg_xi, sh), v1_q_iv(r_pow_q, sh), sh)
        s_lo = 0
        s_hi = 0
        term = v1_q_iv(Fraction(1, d + 3), sh)
        n = 0
        while True:
            s_lo += term[0]
            s_hi += term[1]
            den_next = d + 2 * n + 5
            ratio_q = R2_q * Fraction(1, den_next)
            if ratio_q < Fraction(1, 2) and term[1] <= 4:
                # Geometric tail bound: term * ratio / (1 - ratio)
                omr = 1 - ratio_q
                tail_q = ratio_q * Fraction(omr.denominator, omr.numerator)
                tail_iv = v1_iv_scale_q(term, tail_q)
                s_hi += tail_iv[1]
                break
            term = v1_iv_scale_q(term, ratio_q)
            n += 1
            v1_check(n < 400, "Kummer even did not converge")
        return v1_iv_mul_nn(pref, (s_lo, s_hi), sh)
    else:
        q = (d + 1) >> 1
        pref_q = Fraction(1 << q, 1) * (xi_q ** (q + 1))
        pref = v1_iv_mul_nn(v1_iv_mul_nn(sqrt_2_over_pi_iv, exp_neg_xi, sh), v1_q_iv(pref_q, sh), sh)
        s_lo = 0
        s_hi = 0
        term = v1_q_iv(Fraction(1, q + 1), sh)
        n = 0
        while True:
            s_lo += term[0]
            s_hi += term[1]
            den_next = q + n + 2
            ratio_q = xi_q * Fraction(1, den_next)
            if ratio_q < Fraction(1, 2) and term[1] <= 4:
                omr = 1 - ratio_q
                tail_q = ratio_q * Fraction(omr.denominator, omr.numerator)
                tail_iv = v1_iv_scale_q(term, tail_q)
                s_hi += tail_iv[1]
                break
            term = v1_iv_scale_q(term, ratio_q)
            n += 1
            v1_check(n < 400, "Kummer odd did not converge")
        return v1_iv_mul_nn(pref, (s_lo, s_hi), sh)


# --- Exact Wallis b-first table + Chebyshev k-recurrence for J_raw(a, b, k) ---

def v1_build_jraw_table(max_a, max_b, max_k, pi_iv, sh=V1_CSHIFT):
    # W(a, b) = int_0^{pi/2} sin^a(th) cos^b(th) dth
    # Need a up to max_a + max_k, b up to max_b
    A_lim = max_a + max_k
    W = [[(0, 0)] * (max_b + 1) for _ in range(A_lim + 1)]
    half_pi = (pi_iv[0] >> 1, (pi_iv[1] + 1) >> 1)
    one_iv = (1 << sh, 1 << sh)
    half_iv = (1 << (sh - 1), 1 << (sh - 1))
    W[0][0] = half_pi
    if A_lim >= 1:
        W[1][0] = one_iv
    if max_b >= 1:
        W[0][1] = one_iv
    if A_lim >= 1 and max_b >= 1:
        W[1][1] = half_iv
    # Step a for b=0, 1
    for a in range(2, A_lim + 1):
        W[a][0] = v1_iv_scale_q(W[a - 2][0], Fraction(a - 1, a))
        if max_b >= 1:
            W[a][1] = v1_iv_scale_q(W[a - 2][1], Fraction(a - 1, a + 1))
    # V1 steps b first (for each a, step b >= 2)
    for a in range(0, A_lim + 1):
        for b in range(2, max_b + 1):
            W[a][b] = v1_iv_scale_q(W[a][b - 2], Fraction(b - 1, a + b))

    # Build J_raw(a, b, k) for k = 0..max_k using 3-term Chebyshev recurrence in s = sin(th):
    # T_0 = 1, T_1 = 2s - 1, T_k = 2(2s - 1) T_{k-1} - T_{k-2}
    # For each fixed b, step k from 0 to max_k
    J = {}
    for b in range(0, max_b + 1):
        prev2 = [W[a][b] for a in range(A_lim + 1)]
        for a in range(0, max_a + 1):
            J[(a, b, 0)] = prev2[a]
        if max_k >= 1:
            prev1 = [None] * A_lim
            for a in range(A_lim):
                # 2*W(a+1, b) - W(a, b)
                p = (2 * prev2[a + 1][0] - prev2[a][1], 2 * prev2[a + 1][1] - prev2[a][0])
                prev1[a] = p
            for a in range(0, max_a + 1):
                J[(a, b, 1)] = prev1[a]
            for k in range(2, max_k + 1):
                cur_len = A_lim + 1 - k
                cur = [None] * cur_len
                for a in range(cur_len):
                    # 4 * prev1[a+1] - 2 * prev1[a] - prev2[a]
                    lo = 4 * prev1[a + 1][0] - 2 * prev1[a][1] - prev2[a][1]
                    hi = 4 * prev1[a + 1][1] - 2 * prev1[a][0] - prev2[a][0]
                    cur[a] = (lo, hi)
                for a in range(0, max_a + 1):
                    J[(a, b, k)] = cur[a]
                prev2 = prev1
                prev1 = cur
    return J


def v1_hermite(n):
    if n == 0:
        return {0: 1}
    if n == 1:
        return {1: 1}
    h0 = {0: 1}
    h1 = {1: 1}
    k = 2
    while k <= n:
        h2 = {}
        for p, c in h1.items():
            h2[p + 1] = h2.get(p + 1, 0) + c
        for p, c in h0.items():
            h2[p] = h2.get(p, 0) - (k - 1) * c
        h0, h1 = h1, {p: c for p, c in h2.items() if c != 0}
        k += 1
    return h1


def v1_laguerre(p, alpha):
    # L_p^(alpha)(x) = sum_{j=0}^p (-1)^j C(p+alpha, p-j) x^j / j!
    out = {}
    fac = 1
    for j in range(p + 1):
        if j > 0:
            fac *= j
        # comb(p+alpha, p-j)
        num = 1
        den = 1
        r = p - j
        for t in range(r):
            num *= (p + alpha - t)
            den *= (t + 1)
        comb_v = num // den
        cf = Fraction(-comb_v if (j & 1) == 1 else comb_v, fac)
        if cf != 0:
            out[j] = cf
    return out


def v1_compute_map_mh(radii_qs, shells_q, k_max, sqrt_2_over_pi_iv, J_tbl, sh=V1_CSHIFT):
    M = len(shells_q)
    v1_check(len(radii_qs) == M - 1, "radii count mismatch")
    for i in range(len(radii_qs)):
        v1_check(radii_qs[i] > 0, "non-positive radius")
        if i > 0:
            v1_check(radii_qs[i] > radii_qs[i - 1], "radii not strictly increasing")

    rad_cdf = [[v1_kummer_cdf_iv(d, rq, sqrt_2_over_pi_iv, sh) for d in range(k_max + 1)] for rq in radii_qs]
    cdf_inf = [v1_kummer_cdf_iv(d, None, sqrt_2_over_pi_iv, sh) for d in range(k_max + 1)]
    rad_sh = []
    for m in range(M):
        row = []
        for d in range(k_max + 1):
            hi_c = cdf_inf[d] if m == M - 1 else rad_cdf[m][d]
            lo_c = (0, 0) if m == 0 else rad_cdf[m - 1][d]
            df = v1_iv_sub(hi_c, lo_c)
            if df[0] < 0:
                df = (0, df[1])
            v1_check(df[1] >= 0, "negative shell radial moment")
            row.append(df)
        rad_sh.append(row)

    ang_cos_c = {}
    ang_sin_c = {}

    def get_ang_cos(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in ang_cos_c:
            return ang_cos_c[key]
        a_q, _, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        for k, qk in enumerate(Q_q):
            if qk != 0:
                acc = v1_iv_add(acc, v1_iv_scale_q(J_tbl[(a_pw, b_pw, k)], qk))
        acc = v1_iv_scale_q(acc, a_q)
        v1_check(acc[0] >= 0, "negative ang_cos")
        lo_q = 1 - del_q
        hi_q = 1 + del_q
        res = (v1_iv_scale_q(acc, lo_q)[0], v1_iv_scale_q(acc, hi_q)[1])
        ang_cos_c[key] = res
        return res

    def get_ang_sin(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in ang_sin_c:
            return ang_sin_c[key]
        _, beta_q, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        for k, qk in enumerate(Q_q):
            if qk != 0:
                term = v1_iv_add(v1_iv_scale_q(J_tbl[(a_pw, b_pw, k)], beta_q), J_tbl[(a_pw + 1, b_pw, k)])
                acc = v1_iv_add(acc, v1_iv_scale_q(term, qk))
        v1_check(acc[0] >= 0, "negative ang_sin")
        lo_q = 1 - del_q
        hi_q = 1 + del_q
        res = (v1_iv_scale_q(acc, lo_q)[0], v1_iv_scale_q(acc, hi_q)[1])
        ang_sin_c[key] = res
        return res

    He = [v1_hermite(n) for n in range(k_max + 1)]
    L0 = [v1_laguerre(p, 0) for p in range((k_max >> 1) + 1)]
    L1 = [v1_laguerre(p, 1) for p in range((k_max >> 1) + 1)]
    facts = [1]
    for n in range(1, k_max + 2):
        facts.append(facts[-1] * n)

    def proj_mode(nz, p, mu, use_cos):
        Lp = L0[p] if mu == 0 else L1[p]
        Hp = He[nz]
        tot = (0, 0)
        for h_pw, h_cf in Hp.items():
            for l_pw, l_cf in Lp.items():
                cf = Fraction(h_cf, 1) * l_cf * Fraction(1, 1 << l_pw)
                if cf == 0:
                    continue
                r_pw = h_pw + 2 * l_pw + mu
                a_pw = 2 * l_pw + 1 + mu
                b_pw = h_pw + 1 if use_cos else h_pw
                sh_s = (0, 0)
                for m_idx in range(M):
                    ang = get_ang_cos(m_idx, a_pw, b_pw) if use_cos else get_ang_sin(m_idx, a_pw, b_pw)
                    sh_s = v1_iv_add(sh_s, v1_iv_mul_nn(rad_sh[m_idx][r_pw], ang, sh))
                tot = v1_iv_add(tot, v1_iv_scale_q(sh_s, cf))
        return tot

    c0 = [(0, 0)] * (k_max + 1)
    cTh = [(0, 0)] * (k_max + 1)
    for k in range(k_max + 1):
        if (k & 1) == 1:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if (nz & 1) == 1:
                    sq = v1_iv_sq(proj_mode(nz, p, 0, True), sh)
                    acc = v1_iv_add(acc, v1_iv_div_int(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 0:
                    sq = v1_iv_sq(proj_mode(nz, p, 1, False), sh)
                    acc = v1_iv_add(acc, v1_iv_div_int(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v1_check(acc[0] >= 0 and acc[1] >= acc[0], "invalid c0 coeff")
            c0[k] = acc
        else:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if (nz & 1) == 0:
                    sq = v1_iv_sq(proj_mode(nz, p, 0, False), sh)
                    acc = v1_iv_add(acc, v1_iv_div_int(sq, facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 1:
                    sq = v1_iv_sq(proj_mode(nz, p, 1, True), sh)
                    acc = v1_iv_add(acc, v1_iv_div_int(sq, 2 * (p + 1) * facts[nz]))
                p += 1
            v1_check(acc[0] >= 0 and acc[1] >= acc[0], "invalid cTh coeff")
            cTh[k] = acc

    one_c = 1 << sh
    v1_check(sum(x[0] for x in c0) <= one_c, "Parseval c0 violation")
    v1_check(sum(x[0] for x in cTh) <= one_c, "Parseval cTh violation")
    mask = (1 << V1_DSHIFT) - 1
    c0_d = [(x[0] >> V1_DSHIFT, (x[1] + mask) >> V1_DSHIFT) for x in c0]
    cTh_d = [(x[0] >> V1_DSHIFT, (x[1] + mask) >> V1_DSHIFT) for x in cTh]
    rem0 = V1_ONE - sum(x[0] for x in c0_d)
    remTh = V1_ONE - sum(x[0] for x in cTh_d)
    v1_check(rem0 >= 0 and remTh >= 0, "downscaled Parseval violation")
    return c0_d, cTh_d, rem0, remTh


def v1_cphi_series(k_max, pi_iv, sh=V1_CSHIFT):
    cPh = [(0, 0)] * (k_max + 1)
    rat = Fraction(1, 4)
    r = 0
    while 2 * r + 1 <= k_max:
        cPh[2 * r + 1] = v1_iv_scale_q(pi_iv, rat)
        rat = rat * Fraction((2 * r + 1) * (2 * r + 1), 4 * (r + 1) * (r + 2))
        r += 1
    mask = (1 << V1_DSHIFT) - 1
    out = [(x[0] >> V1_DSHIFT, (x[1] + mask) >> V1_DSHIFT) for x in cPh]
    rem = V1_ONE - sum(x[0] for x in out)
    v1_check(rem >= 0, "cPhi Parseval violation")
    return out, rem


def v1_check_anchors(pi_iv, sqrt_2_over_pi_iv, J_tbl, sh=V1_CSHIFT):
    # Check spherical anchors: mu_1(1) = sqrt(2/pi)*(2 - 3*exp(-1/2)) and c0[1] for a=1,beta=0 = 8/(3*pi)
    mu1_1 = v1_kummer_cdf_iv(1, Fraction(1, 1), sqrt_2_over_pi_iv, sh)
    eh = v1_exp_neg_iv(v1_q_iv(Fraction(1, 2), sh), sh)
    ref = v1_iv_mul_nn(sqrt_2_over_pi_iv, ((2 << sh) - 3 * eh[1], (2 << sh) - 3 * eh[0]), sh)
    v1_check(mu1_1[0] <= ref[1] and ref[0] <= mu1_1[1], "anchor mu_1(1) failed")
    # W(1, 2) = 1/3, W(2, 0) = pi/4
    w12 = J_tbl[(1, 2, 0)]
    q13 = v1_q_iv(Fraction(1, 3), sh)
    v1_check(w12[0] <= q13[1] and q13[0] <= w12[1], "anchor W(1,2) failed")


def v1_eval_series_horner(coeffs, rem_hi, parity, x_iv):
    # Forward Horner in x^2
    x2_iv = v1_iv_mul_nn(x_iv, x_iv, V1_SHIFT)
    k_max = len(coeffs) - 1
    last_k = k_max if (k_max & 1) == parity else k_max - 1
    acc = coeffs[last_k]
    k = last_k - 2
    while k >= parity:
        acc = v1_iv_add(coeffs[k], v1_iv_mul_nn(acc, x2_iv, V1_SHIFT))
        k -= 2
    if parity == 1:
        acc = v1_iv_mul_nn(acc, x_iv, V1_SHIFT)
    # Add Parseval tail rem_hi * x^{last_k + 2} to upper bound
    k_next = last_k + 2
    xp_hi = V1_ONE
    base = x_iv[1]
    e = k_next
    while e > 0:
        if (e & 1) == 1:
            xp_hi = v1_mul_hi(xp_hi, base, V1_SHIFT)
        base = v1_mul_hi(base, base, V1_SHIFT)
        e >>= 1
    tail_hi = v1_mul_hi(rem_hi, xp_hi, V1_SHIFT)
    hi = acc[1] + tail_hi
    if hi > V1_ONE:
        hi = V1_ONE
    return (acc[0], hi)


def v1_cdf_unif_iv(t_iv, a_q, b_q):
    span = b_q - a_q
    inv_span = Fraction(span.denominator, span.numerator)
    a_iv = v1_q_iv(a_q, V1_SHIFT)
    lo = v1_iv_scale_q((t_iv[0] - a_iv[1], t_iv[0] - a_iv[0]), inv_span)[0]
    hi = v1_iv_scale_q((t_iv[1] - a_iv[1], t_iv[1] - a_iv[0]), inv_span)[1]
    if lo < 0:
        lo = 0
    if lo > V1_ONE:
        lo = V1_ONE
    if hi < 0:
        hi = 0
    if hi > V1_ONE:
        hi = V1_ONE
    if lo > hi:
        lo = hi
    return (lo, hi)


def v1_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    lam = comp["lam"]
    a_q = comp["a"]
    b_q = comp["b"]
    sa2_q = comp["sa2"]
    ca2_q = comp["ca2"]
    sin2a_q = comp["sin2a"]

    if reg in ("R1a", "R1b"):
        z_lo_q = (-1 - 3 * s_hi_q) * Fraction(1, 2)
        z_hi_q = (-1 - 3 * s_lo_q) * Fraction(1, 2)
        z_iv = (v1_q_lo(z_lo_q), v1_q_hi(z_hi_q))
        omz_iv = (max(0, V1_ONE - z_iv[1]), V1_ONE - z_iv[0])
        e1_iv = v1_exp_neg_iv(v1_iv_scale_q(omz_iv, lam), V1_SHIFT)
        e2_iv = v1_iv_mul_nn(e1_iv, e1_iv, V1_SHIFT)

        f_1mz_hi = v1_cdf_unif_iv((V1_ONE - z_iv[0], V1_ONE - z_iv[0]), a_q, b_q)[1]
        p_free_lo = V1_ONE - f_1mz_hi
        zz_lo = e2_iv[0] + v1_mul_lo(p_free_lo, V1_ONE - e2_iv[0], V1_SHIFT)

        p_act_lo = v1_cdf_unif_iv((z_iv[0], z_iv[0]), a_q, b_q)[0]
        p_both_lo = max(0, p_act_lo - f_1mz_hi)
        xy_wt_lo = v1_mul_lo(p_act_lo, e1_iv[0], V1_SHIFT) + v1_mul_lo(p_both_lo, V1_ONE - e1_iv[0], V1_SHIFT)

        em2lz_hi = v1_exp_neg_iv(v1_iv_scale_q((z_iv[0], z_iv[0]), 2 * lam), V1_SHIFT)[1]
        arg_lo = max(0, V1_ONE - em2lz_hi)
        sin_th_lo = v1_isqrt(arg_lo << V1_SHIFT)

        f_sum_lo = fTh_iv[0] + fPh_iv[0]
        v1_check(f0_iv[0] >= 0 and f_sum_lo >= 0, "negative corr in R1")
        xy_t = v1_mul_lo(v1_mul_lo(xy_wt_lo, sin_th_lo, V1_SHIFT), f_sum_lo, V1_SHIFT)
        xy_lo = (xy_t * sin2a_q.numerator) // sin2a_q.denominator
        zz_term = v1_mul_lo(zz_lo, f0_iv[0], V1_SHIFT)
        return (V1_ONE + zz_term + xy_lo) >> 1

    if reg == "R2":
        e2_lo = comp["e2_0"][0]
        t_hi_q = (1 + 3 * s_hi_q) * Fraction(1, 4)
        p_xx_hi = v1_cdf_unif_iv(v1_q_iv(t_hi_q), a_q, b_q)[1]
        n_xx_lo = (fPh_iv[0] * ca2_q.numerator) // ca2_q.denominator - (
            (fTh_iv[1] * sa2_q.numerator + sa2_q.denominator - 1) // sa2_q.denominator
        )
        if n_xx_lo >= 0:
            pen_lo = 0
        else:
            mag_hi = v1_mul_hi(v1_mul_hi(p_xx_hi, V1_ONE - e2_lo, V1_SHIFT), -n_xx_lo, V1_SHIFT)
            pen_lo = -mag_hi
        return (V1_ONE + v1_mul_lo(e2_lo, f0_iv[0], V1_SHIFT) + pen_lo) >> 1

    # R3
    e2_lo = comp["e2_0"][0]
    t_hi_q = (1 + 3 * s_hi_q) * Fraction(1, 4)
    p_xx_hi = v1_cdf_unif_iv(v1_q_iv(t_hi_q), a_q, b_q)[1]
    mag_n3_hi = (
        (fTh_iv[1] * sa2_q.numerator + sa2_q.denominator - 1) // sa2_q.denominator
        + (fPh_iv[1] * ca2_q.numerator + ca2_q.denominator - 1) // ca2_q.denominator
    )
    pen_hi = v1_mul_hi(v1_mul_hi(p_xx_hi, V1_ONE - e2_lo, V1_SHIFT), mag_n3_hi, V1_SHIFT)
    return (V1_ONE - f0_iv[1] - pen_hi) >> 1


def v1_eval_hyb_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    e_comm_lo = v1_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
    if reg == "R3":
        return e_comm_lo
    c_q = comp["c_bl"]
    c2_q = c_q * c_q
    one_p_S = 1 + comp["S_bl"]
    ta_q = comp["tau_a"]
    tb_q = comp["tau_b"]

    if reg == "R1a":
        z_lo_q = (-1 - 3 * s_hi_q) * Fraction(1, 2)
        z_hi_q = (-1 - 3 * s_lo_q) * Fraction(1, 2)
        p1_iv = v1_cdf_unif_iv((v1_q_lo(z_lo_q), v1_q_hi(z_hi_q)), ta_q, tb_q)
        e_in_lo = ((V1_ONE + f0_iv[0]) * one_p_S.numerator) // (2 * one_p_S.denominator)
        v0 = v1_mul_lo(p1_iv[0], e_in_lo, V1_SHIFT) + v1_mul_lo(V1_ONE - p1_iv[0], e_comm_lo, V1_SHIFT)
        v1 = v1_mul_lo(p1_iv[1], e_in_lo, V1_SHIFT) + v1_mul_lo(V1_ONE - p1_iv[1], e_comm_lo, V1_SHIFT)
        return v0 if v0 < v1 else v1

    if reg == "R1b":
        z_lo_q = (-1 - 3 * s_hi_q) * Fraction(1, 2)
        omz_hi_q = 1 - z_lo_q
        e1_lo = v1_exp_neg_iv(v1_q_iv(comp["lam"] * omz_hi_q), V1_SHIFT)[0]
        f_1mz_hi = v1_cdf_unif_iv(v1_q_iv(omz_hi_q), comp["a"], comp["b"])[1]
        p_free_lo = V1_ONE - f_1mz_hi
        ec1_lo = e1_lo + v1_mul_lo(p_free_lo, V1_ONE - e1_lo, V1_SHIFT)
        e3b_lo = (V1_ONE + (v1_mul_lo(ec1_lo, f0_iv[0], V1_SHIFT) * c_q.numerator) // c_q.denominator) >> 1
        e3c_lo = (V1_ONE + (f0_iv[0] * c2_q.numerator) // c2_q.denominator) >> 1
        ec3_lo = min(e_comm_lo, e3b_lo, e3c_lo)
        p2_lo = V1_ONE - v1_cdf_unif_iv(v1_q_iv(omz_hi_q), ta_q, tb_q)[1]
        return ec3_lo + v1_mul_lo(p2_lo, e_comm_lo - ec3_lo, V1_SHIFT)

    # R2
    e1_0_lo = comp["e1_0"][0]
    e3b_lo = (V1_ONE + (v1_mul_lo(e1_0_lo, f0_iv[0], V1_SHIFT) * c_q.numerator) // c_q.denominator) >> 1
    e3c_lo = (V1_ONE + (f0_iv[0] * c2_q.numerator) // c2_q.denominator) >> 1
    return min(e_comm_lo, e3b_lo, e3c_lo)


def v1_leaf_margin(reg, s_lo_q, s_hi_q, claimed_lb_q, maps_mh, cPh_data, comps):
    if reg in ("R1a", "R1b", "R2"):
        x_iv = (v1_q_lo(-s_hi_q), v1_q_hi(-s_lo_q))
    else:
        x_iv = (v1_q_lo(s_lo_q), v1_q_hi(s_hi_q))
    fPh_iv = v1_eval_series_horner(cPh_data[0], cPh_data[1], 1, x_iv)
    map_vals = {}
    for mname, (c0, cTh, rem0, remTh) in maps_mh.items():
        map_vals[mname] = (
            v1_eval_series_horner(c0, rem0, 1, x_iv),
            v1_eval_series_horner(cTh, remTh, 0, x_iv),
        )
    tot_e_lo = 0
    for comp in comps:
        f0_iv, fTh_iv = map_vals[comp["map"]]
        if comp["kind"] == "exp_unif":
            e_lo = v1_eval_exp_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        else:
            e_lo = v1_eval_hyb_lo(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        tot_e_lo += (e_lo * comp["w_num"]) // comp["w_den"]
    sdp_hi_q = (1 - 3 * s_lo_q) * Fraction(1, 2)
    rhs_hi = v1_q_hi(claimed_lb_q * sdp_hi_q, V1_SHIFT)
    return tot_e_lo - rhs_hi


def v1_verify(cert_path, min_lb_q=None):
    t0 = time.monotonic()
    v1_verify_algebra()
    data = v1_load_json(cert_path)
    v1_check(data.get("schema") == "c50a-conical-collar-20sh-hybcont-v2", "unexpected schema")
    claimed_lb_q = v1_parse_frac(data["claimed_lb"], "claimed_lb")
    if min_lb_q is not None:
        v1_check(claimed_lb_q >= min_lb_q, "claimed_lb below required floor")
    k_max = v1_parse_int(data["k_max"], "k_max")
    v1_check(k_max >= 20 and (k_max & 1) == 0, "k_max must be even >= 20")
    w_den = v1_parse_int(data["weight_den"], "weight_den")
    v1_check(w_den > 0, "weight_den <= 0")

    pi_iv = v1_pi_stormer_iv(V1_CSHIFT)
    two_over_pi = v1_iv_scale_q(v1_iv_recip(pi_iv, V1_CSHIFT), Fraction(2, 1))
    sqrt_2_over_pi = v1_iv_sqrt(two_over_pi, V1_CSHIFT)

    maps_raw = data["maps"]
    v1_check(isinstance(maps_raw, dict) and len(maps_raw) >= 1, "maps must be non-empty dict")
    max_q_deg = 0
    parsed_maps = {}
    for mname, mobj in maps_raw.items():
        radii_qs = [v1_parse_frac(r, mname + ".radius") for r in mobj["radii"]]
        shells_q = []
        for idx, sh_obj in enumerate(mobj["shells"]):
            a_q = v1_parse_frac(sh_obj["a"], mname + ".a")
            b_q = v1_parse_frac(sh_obj["beta"], mname + ".beta")
            Q_q = [v1_parse_frac(q, mname + ".Q") for q in sh_obj["Q_cheb"]]
            del_q = v1_parse_frac(sh_obj["delta"], mname + ".delta")
            v1_certify_collar_shell(a_q, b_q, Q_q, del_q, mname + ".sh" + str(idx))
            if len(Q_q) - 1 > max_q_deg:
                max_q_deg = len(Q_q) - 1
            shells_q.append((a_q, b_q, Q_q, del_q))
        parsed_maps[mname] = (radii_qs, shells_q)

    # Build J_raw table: max a_pw = k_max + 2 (plus +1 in get_ang_sin => k_max + 3), max b_pw = k_max + 1
    J_tbl = v1_build_jraw_table(k_max + 3, k_max + 1, max_q_deg, pi_iv, V1_CSHIFT)
    v1_check_anchors(pi_iv, sqrt_2_over_pi, J_tbl, V1_CSHIFT)

    maps_mh = {}
    for mname, (radii_qs, shells_q) in parsed_maps.items():
        maps_mh[mname] = v1_compute_map_mh(radii_qs, shells_q, k_max, sqrt_2_over_pi, J_tbl, V1_CSHIFT)
    cPh_data = v1_cphi_series(k_max, pi_iv, V1_CSHIFT)

    comps_raw = data["components"]
    v1_check(isinstance(comps_raw, list) and len(comps_raw) >= 1, "components empty")
    comps = []
    w_sum = 0
    bps = {Fraction(-1, 1), Fraction(-2, 3), Fraction(-1, 3), Fraction(0, 1), Fraction(1, 3)}
    for idx, cobj in enumerate(comps_raw):
        kind = cobj["kind"]
        v1_check(kind in ("exp_unif", "hyb_cont"), "unknown kind")
        mname = cobj["map"]
        v1_check(mname in maps_mh, "unknown map " + str(mname))
        lam_q = v1_parse_frac(cobj["lam"], "lam")
        a_q = v1_parse_frac(cobj["a"], "a")
        b_q = v1_parse_frac(cobj["b"], "b")
        v1_check(lam_q > 0, "lam <= 0")
        v1_check(a_q > 0 and b_q > a_q and b_q <= Fraction(1, 2), "invalid (a, b)")
        fr = cobj["frame"]
        v1_check(isinstance(fr, list) and len(fr) == 3, "invalid frame")
        pa = v1_parse_int(fr[0], "pa")
        pb = v1_parse_int(fr[1], "pb")
        pc = v1_parse_int(fr[2], "pc")
        v1_check(pa > 0 and pb > 0 and pc > 0 and pa * pa + pb * pb == pc * pc, "non-Pythagorean frame")
        w_num = v1_parse_int(cobj["weight_num"], "weight_num")
        v1_check(w_num > 0, "non-positive weight_num")
        w_sum += w_num

        # Breakpoints in s for z = (-1-3s)/2 in {a, b, 1-a, 1-b} and t = (1+3s)/4 in {a, b}
        for u_q in (a_q, b_q, 1 - a_q, 1 - b_q):
            s_bp = (-1 - 2 * u_q) * Fraction(1, 3)
            if Fraction(-1, 1) <= s_bp <= Fraction(1, 3):
                bps.add(s_bp)
        for u_q in (a_q, b_q):
            s_bp = (4 * u_q - 1) * Fraction(1, 3)
            if Fraction(-1, 1) <= s_bp <= Fraction(1, 3):
                bps.add(s_bp)

        comp = {
            "kind": kind,
            "map": mname,
            "lam": lam_q,
            "a": a_q,
            "b": b_q,
            "sa2": Fraction(pa * pa, pc * pc),
            "ca2": Fraction(pb * pb, pc * pc),
            "sin2a": Fraction(2 * pa * pb, pc * pc),
            "e1_0": v1_exp_neg_iv(v1_q_iv(lam_q), V1_SHIFT),
            "e2_0": v1_exp_neg_iv(v1_q_iv(2 * lam_q), V1_SHIFT),
            "w_num": w_num,
            "w_den": w_den,
        }
        if kind == "hyb_cont":
            bl = cobj["bloch"]
            v1_check(isinstance(bl, list) and len(bl) == 3, "invalid bloch")
            cn = v1_parse_int(bl[0], "cn")
            sn = v1_parse_int(bl[1], "sn")
            cd = v1_parse_int(bl[2], "cd")
            v1_check(cn > 0 and sn > 0 and cd > 0 and cn * cn + sn * sn == cd * cd, "non-Pythagorean bloch")
            ta_q = v1_parse_frac(cobj["tau_a"], "tau_a")
            tb_q = v1_parse_frac(cobj["tau_b"], "tau_b")
            v1_check(ta_q >= Fraction(1, 2) and tb_q > ta_q and tb_q <= Fraction(1, 1), "invalid tau")
            comp["c_bl"] = Fraction(cn, cd)
            comp["S_bl"] = Fraction(sn, cd)
            comp["tau_a"] = ta_q
            comp["tau_b"] = tb_q
            for u_q in (ta_q, tb_q, 1 - ta_q, 1 - tb_q):
                s_bp = (-1 - 2 * u_q) * Fraction(1, 3)
                if Fraction(-1, 1) <= s_bp <= Fraction(1, 3):
                    bps.add(s_bp)
        comps.append(comp)

    v1_check(w_sum == w_den, "weights do not sum to weight_den")

    sorted_bps = sorted(bps)
    v1_check(sorted_bps[0] == Fraction(-1, 1) and sorted_bps[-1] == Fraction(1, 3), "endpoint mismatch")

    counts = {"R1a": 0, "R1b": 0, "R2": 0, "R3": 0}
    min_margin = None
    max_depth = 0
    covered = Fraction(0, 1)

    def dfs(reg, s_lo, s_hi, depth):
        nonlocal min_margin, max_depth, covered
        if depth > max_depth:
            max_depth = depth
        m = v1_leaf_margin(reg, s_lo, s_hi, claimed_lb_q, maps_mh, cPh_data, comps)
        if m > 0:
            counts[reg] += 1
            covered += s_hi - s_lo
            if min_margin is None or m < min_margin:
                min_margin = m
            return
        v1_check(depth < 24, "max recursion depth exceeded at " + str(s_lo) + ".." + str(s_hi))
        mid = (s_lo + s_hi) * Fraction(1, 2)
        dfs(reg, s_lo, mid, depth + 1)
        dfs(reg, mid, s_hi, depth + 1)

    for i in range(len(sorted_bps) - 1):
        a_s = sorted_bps[i]
        b_s = sorted_bps[i + 1]
        if b_s <= Fraction(-2, 3):
            reg = "R1a"
        elif b_s <= Fraction(-1, 3):
            reg = "R1b"
        elif b_s <= Fraction(0, 1):
            reg = "R2"
        else:
            reg = "R3"
        dfs(reg, a_s, b_s, 0)

    v1_check(covered == Fraction(4, 3), "coverage gap detected")
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    margin_1e12 = (min_margin * 1000000000000) >> V1_SHIFT
    total_leaves = counts["R1a"] + counts["R1b"] + counts["R2"] + counts["R3"]
    return {
        "claimed_lb": str(claimed_lb_q.numerator) + "/" + str(claimed_lb_q.denominator),
        "components": len(comps),
        "breakpoints": len(sorted_bps),
        "leaves": total_leaves,
        "counts": counts,
        "max_depth": max_depth,
        "min_margin_1e12": margin_1e12,
        "elapsed_ms": elapsed_ms,
    }


def main():
    v1_check(len(sys.argv) >= 2, "Usage: verify_c50a_v1.py <cert.json>")
    res = v1_verify(sys.argv[1])
    print("V1_PASS:", res)


if __name__ == "__main__":
    main()
