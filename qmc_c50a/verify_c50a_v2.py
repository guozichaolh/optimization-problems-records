"""
Standalone zero-float, zero-division, zero-assert, zero-fractions Verifier V2 for Problem 50a
(Quantum Max Cut). Certifies C_50a >= 313021/500000 = 0.626042* for Conical-Collar multi-shell
axisymmetric 3D Gaussian maps with multi-frame commuting circuits (exp_unif) and continuous-threshold
hybrid partial singlets (hyb_cont).

Orthogonal V2 design choices (0 shared non-main definitions with V1):
- BANS fractions module: pure (num, den) integer pairs everywhere
- Decimal fixed-point arithmetic (10^28 eval, 10^48 coeff)
- Classic Machin 2-term pi enclosure
- Base-3 halving/cubing exp(-x) enclosure
- Binary-search integer square root (v2_isqrt_bin)
- Chebyshev Q_m(+1) > 0 sign check + exact integer-pair Chebyshev residual L1 <= delta_m <= 1/4
- Exact Wallis a-first table + direct integer monomial T_k(2s-1) expansion for J_raw(a, b, k)
- Bit-op Pauli action in Z[i] for D^2=6D, 4x4 Bell algebra, 3-qubit circuit at (8,15,17) & (20,21,29)
- Reverse Horner series evaluation + right-to-left iterative stack over [-1, 1/3]
"""

import json
import sys
import time

V2_S = 10000000000000000000000000000  # 10^28
V2_CS = 1000000000000000000000000000000000000000000000000  # 10^48
V2_RATIO = 100000000000000000000  # 10^20 = V2_CS // V2_S


def v2_halt(msg):
    raise ValueError("V2_FAIL: " + msg)


def v2_assert_ok(cond, msg):
    if not cond:
        v2_halt(msg)


def v2_no_float(s):
    v2_halt("Float banned in JSON: " + s)


def v2_no_const(s):
    v2_halt("Non-finite JSON constant banned: " + s)


def v2_no_dups(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            v2_halt("Duplicate JSON key: " + str(k))
        d[k] = v
    return d


def v2_read_cert(path):
    with open(path, "r", encoding="utf-8") as fh:
        txt = fh.read()
    return json.loads(
        txt,
        parse_float=v2_no_float,
        parse_constant=v2_no_const,
        object_pairs_hook=v2_no_dups,
    )


def v2_gcd(a, b):
    if a < 0:
        a = -a
    if b < 0:
        b = -b
    while b != 0:
        a, b = b, a % b
    return a


def v2_q(n, d):
    v2_assert_ok(d != 0, "zero denominator")
    if d < 0:
        n = -n
        d = -d
    if n == 0:
        return (0, 1)
    g = v2_gcd(n, d)
    return (n // g, d // g)


def v2_qadd(a, b):
    return v2_q(a[0] * b[1] + b[0] * a[1], a[1] * b[1])


def v2_qsub(a, b):
    return v2_q(a[0] * b[1] - b[0] * a[1], a[1] * b[1])


def v2_qmul(a, b):
    return v2_q(a[0] * b[0], a[1] * b[1])


def v2_qinv(a):
    v2_assert_ok(a[0] != 0, "zero rational inverse")
    return v2_q(a[1], a[0])


def v2_qabs(a):
    return (-a[0], a[1]) if a[0] < 0 else a


def v2_qlt(a, b):
    return a[0] * b[1] < b[0] * a[1]


def v2_qle(a, b):
    return a[0] * b[1] <= b[0] * a[1]


def v2_qgt(a, b):
    return a[0] * b[1] > b[0] * a[1]


def v2_qge(a, b):
    return a[0] * b[1] >= b[0] * a[1]


def v2_qeq(a, b):
    return a[0] * b[1] == b[0] * a[1]


def v2_get_int(x, lbl):
    v2_assert_ok(type(x) is int, lbl + " must be int")
    return x


def v2_get_q(obj, lbl):
    v2_assert_ok(isinstance(obj, list) and len(obj) == 2, lbl + " must be [n, d]")
    n = v2_get_int(obj[0], lbl + ".n")
    d = v2_get_int(obj[1], lbl + ".d")
    v2_assert_ok(d > 0, lbl + ".d must be > 0")
    return v2_q(n, d)


def v2_isqrt_bin(n):
    v2_assert_ok(n >= 0, "isqrt negative")
    if n < 2:
        return n
    lo = 1
    hi = 1 << ((n.bit_length() + 1) >> 1)
    while lo <= hi:
        mid = (lo + hi) >> 1
        sq = mid * mid
        if sq == n:
            return mid
        if sq < n:
            lo = mid + 1
        else:
            hi = mid - 1
    return hi


def v2_q_lo(q, sc=V2_S):
    n, d = q
    if n >= 0:
        return (n * sc) // d
    return -(((-n) * sc + d - 1) // d)


def v2_q_hi(q, sc=V2_S):
    n, d = q
    if n >= 0:
        return (n * sc + d - 1) // d
    return -(((-n) * sc) // d)


def v2_q_iv(q, sc=V2_S):
    return (v2_q_lo(q, sc), v2_q_hi(q, sc))


def v2_dmul_lo(a, b, sc=V2_S):
    p = a * b
    if p >= 0:
        return p // sc
    return -((-p + sc - 1) // sc)


def v2_dmul_hi(a, b, sc=V2_S):
    p = a * b
    if p >= 0:
        return (p + sc - 1) // sc
    return -((-p) // sc)


def v2_add_iv(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v2_sub_iv(a, b):
    return (a[0] - b[1], a[1] - b[0])


def v2_mul_nn(a, b, sc=V2_S):
    return ((a[0] * b[0]) // sc, (a[1] * b[1] + sc - 1) // sc)


def v2_scale_q(iv, q):
    n, d = q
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


def v2_div_int(iv, d):
    v2_assert_ok(d > 0, "div_int non-positive")
    lo = iv[0] // d if iv[0] >= 0 else -(((-iv[0]) + d - 1) // d)
    hi = (iv[1] + d - 1) // d if iv[1] >= 0 else -((-iv[1]) // d)
    return (lo, hi)


def v2_sq_iv(iv, sc=V2_S):
    if iv[0] >= 0:
        return ((iv[0] * iv[0]) // sc, (iv[1] * iv[1] + sc - 1) // sc)
    if iv[1] <= 0:
        return ((iv[1] * iv[1]) // sc, (iv[0] * iv[0] + sc - 1) // sc)
    m = -iv[0] if -iv[0] > iv[1] else iv[1]
    return (0, (m * m + sc - 1) // sc)


def v2_sqrt_iv(iv, sc=V2_S):
    v2_assert_ok(iv[0] >= 0, "sqrt negative")
    lo = v2_isqrt_bin(iv[0] * sc)
    hi_arg = iv[1] * sc
    hi = v2_isqrt_bin(hi_arg)
    if hi * hi < hi_arg:
        hi += 1
    return (lo, hi)


def v2_recip_iv(iv, sc=V2_S):
    v2_assert_ok(iv[0] > 0, "recip non-positive")
    num = sc * sc
    return (num // iv[1], (num + iv[0] - 1) // iv[0])


def v2_atan_inv(q_int, terms, sc):
    lo = 0
    hi = 0
    p = q_int
    q2 = q_int * q_int
    k = 0
    while k < terms:
        den = (2 * k + 1) * p
        t_lo = sc // den
        t_hi = (sc + den - 1) // den
        if (k & 1) == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        p *= q2
        k += 1
    rem_den = (2 * terms + 1) * p
    rem_hi = (sc + rem_den - 1) // rem_den
    if (terms & 1) == 0:
        hi += rem_hi
    else:
        lo -= rem_hi
    return (lo, hi)


def v2_pi_machin(sc=V2_CS):
    # pi = 16*atan(1/5) - 4*atan(1/239)
    a5 = v2_atan_inv(5, 42, sc)
    a239 = v2_atan_inv(239, 16, sc)
    return (16 * a5[0] - 4 * a239[1], 16 * a5[1] - 4 * a239[0])


def v2_exp_neg_base3(x_int, sc=V2_S):
    # Base-3 halving/cubing for exp(-x), x >= 0
    v2_assert_ok(x_int >= 0, "exp negative")
    if x_int == 0:
        return (sc, sc)
    steps = 0
    pow3 = 1
    thresh = sc // 16
    while x_int > thresh * pow3:
        pow3 *= 3
        steps += 1
    u_lo = x_int // pow3
    u_hi = (x_int + pow3 - 1) // pow3

    def taylor_neg(u):
        s_lo = sc
        s_hi = sc
        t_lo = sc
        t_hi = sc
        k = 1
        while k <= 26:
            t_lo = (t_lo * u) // (sc * k)
            t_hi = (t_hi * u + sc * k - 1) // (sc * k)
            if (k & 1) == 1:
                s_lo -= t_hi
                s_hi -= t_lo
            else:
                s_lo += t_lo
                s_hi += t_hi
            k += 1
        rem = (t_hi * u + sc * 27 - 1) // (sc * 27)
        s_lo -= rem
        if s_lo < 0:
            s_lo = 0
        if s_hi > sc:
            s_hi = sc
        return (s_lo, s_hi)

    res = (taylor_neg(u_hi)[0], taylor_neg(u_lo)[1])
    i = 0
    while i < steps:
        sq = v2_mul_nn(res, res, sc)
        res = v2_mul_nn(sq, res, sc)
        i += 1
    return res


def v2_exp_iv(x_iv, sc=V2_S):
    v2_assert_ok(x_iv[0] >= 0, "exp_iv negative")
    return (v2_exp_neg_base3(x_iv[1], sc)[0], v2_exp_neg_base3(x_iv[0], sc)[1])


# --- Bit-op Z[i] Pauli / Bell / 3-qubit checks ---

def v2_cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def v2_cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def v2_pauli_apply_ket(n_qubits, ops, ket):
    # ops is string of length n_qubits from 'I','X','Y','Z'; returns (out_ket, coeff_zi)
    out = ket
    ph = (1, 0)
    q = 0
    while q < n_qubits:
        ch = ops[q]
        bit = (ket >> (n_qubits - 1 - q)) & 1
        if ch == "X":
            out ^= (1 << (n_qubits - 1 - q))
        elif ch == "Y":
            out ^= (1 << (n_qubits - 1 - q))
            ph = v2_cmul(ph, (0, 1) if bit == 0 else (0, -1))
        elif ch == "Z":
            if bit == 1:
                ph = (-ph[0], -ph[1])
        q += 1
    return out, ph


def v2_pauli_mat(n_qubits, ops):
    dim = 1 << n_qubits
    M = [[(0, 0)] * dim for _ in range(dim)]
    ket = 0
    while ket < dim:
        row, ph = v2_pauli_apply_ket(n_qubits, ops, ket)
        M[row][ket] = ph
        ket += 1
    return M


def v2_verify_algebra_bitop():
    # 1. Triangle D^2 = 6D in exact Z[i]
    D = [[(3 if i == j else 0, 0) for j in range(8)] for i in range(8)]
    for pair in ("XXI", "XIX", "IXX", "YYI", "YIY", "IYY", "ZZI", "ZIZ", "IZZ"):
        P = v2_pauli_mat(3, pair)
        for i in range(8):
            for j in range(8):
                D[i][j] = v2_cadd(D[i][j], P[i][j])
    tr = (0, 0)
    for i in range(8):
        tr = v2_cadd(tr, D[i][i])
        for j in range(8):
            v2_assert_ok(D[i][j] == (D[j][i][0], -D[j][i][1]), "D Hermitian fail")
            acc = (0, 0)
            for k in range(8):
                acc = v2_cadd(acc, v2_cmul(D[i][k], D[k][j]))
            v2_assert_ok(acc == (6 * D[i][j][0], 6 * D[i][j][1]), "D^2=6D fail")
    v2_assert_ok(tr == (24, 0), "tr(D) fail")

    # 2. 4x4 Bell-basis rank-1 partial singlet at Pythagorean triple (112, 15, 113)
    # Use a=15, b=1 -> a^2+b^2=226, (a^2-b^2)/226 = 224/226 = 112/113 = c, 2ab/226 = 30/226 = 15/113 = S!
    def expect_op(n_q, ops, vec):
        acc = (0, 0)
        for ket in range(len(vec)):
            if vec[ket] == (0, 0):
                continue
            row, ph = v2_pauli_apply_ket(n_q, ops, ket)
            val = v2_cmul((vec[row][0], -vec[row][1]), v2_cmul(ph, vec[ket]))
            acc = v2_cadd(acc, val)
        return acc

    v_al = [(15, 0), (0, 0), (0, 0), (1, 0)]  # norm^2 = 226
    v2_assert_ok(expect_op(2, "ZI", v_al) == (224, 0), "Bell113 al Z1")
    v2_assert_ok(expect_op(2, "IZ", v_al) == (224, 0), "Bell113 al Z2")
    v2_assert_ok(expect_op(2, "XX", v_al) == (30, 0), "Bell113 al XX")
    v2_assert_ok(expect_op(2, "YY", v_al) == (-30, 0), "Bell113 al YY")
    v2_assert_ok(expect_op(2, "ZZ", v_al) == (226, 0), "Bell113 al ZZ")

    v_anti = [(0, 0), (15, 0), (-1, 0), (0, 0)]  # norm^2 = 226
    v2_assert_ok(expect_op(2, "ZI", v_anti) == (224, 0), "Bell113 anti Z1")
    v2_assert_ok(expect_op(2, "IZ", v_anti) == (-224, 0), "Bell113 anti Z2")
    v2_assert_ok(expect_op(2, "XX", v_anti) == (-30, 0), "Bell113 anti XX")
    v2_assert_ok(expect_op(2, "YY", v_anti) == (-30, 0), "Bell113 anti YY")
    v2_assert_ok(expect_op(2, "ZZ", v_anti) == (-226, 0), "Bell113 anti ZZ")

    # 3. 3-qubit commuting circuit at distinct Pythagorean angles (8,15,17) and (20,21,29)
    # cos(a/2)=15/17, sin(a/2)=8/17 => cos(a)=161/289, sin(a)=240/289
    # cos(b/2)=21/29, sin(b/2)=20/29 => cos(b)=41/841, sin(b)=840/841
    def apply_yy_gate(ops, c_half, s_half, vec):
        out = [(0, 0)] * 8
        for ket in range(8):
            if vec[ket] == (0, 0):
                continue
            out[ket] = v2_cadd(out[ket], (c_half * vec[ket][0], c_half * vec[ket][1]))
            row, ph = v2_pauli_apply_ket(3, ops, ket)
            term = v2_cmul((0, s_half), v2_cmul(ph, vec[ket]))
            out[row] = v2_cadd(out[row], term)
        return out

    ket000 = [(1, 0)] + [(0, 0)] * 7
    psi1 = apply_yy_gate("IYY", 21, 20, apply_yy_gate("YYI", 15, 8, ket000))
    psi2 = apply_yy_gate("YYI", 15, 8, apply_yy_gate("IYY", 21, 20, ket000))
    v2_assert_ok(psi1 == psi2, "3q bitop gates do not commute")
    # norm^2 = 289 * 841
    v2_assert_ok(expect_op(3, "ZZI", psi1) == (41 * 289, 0), "3q bitop Z1Z2")
    v2_assert_ok(expect_op(3, "XYI", psi1) == (-240 * 841, 0), "3q bitop X1Y2")
    v2_assert_ok(expect_op(3, "YXI", psi1) == (-240 * 41, 0), "3q bitop Y1X2")
    v2_assert_ok(expect_op(3, "ZIZ", psi1) == (161 * 41, 0), "3q bitop Z1Z3")
    v2_assert_ok(expect_op(3, "XIX", psi1) == (240 * 840, 0), "3q bitop X1X3")
    v2_assert_ok(expect_op(3, "YIY", psi1) == (0, 0), "3q bitop Y1Y3")


# --- Exact integer-pair Chebyshev check (Q(+1) > 0) ---

def v2_cheb_prod(a, b):
    out = [(0, 1)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai[0] == 0:
            continue
        for j, bj in enumerate(b):
            if bj[0] == 0:
                continue
            p = v2_qmul(ai, bj)
            hp = v2_qmul(p, (1, 2))
            out[i + j] = v2_qadd(out[i + j], hp)
            d = i - j if i >= j else j - i
            out[d] = v2_qadd(out[d], hp)
    return out


def v2_check_collar_shell(a_q, beta_q, Q_q, del_q, lbl):
    v2_assert_ok(v2_qgt(a_q, (0, 1)), lbl + " a <= 0")
    v2_assert_ok(v2_qgt(beta_q, (0, 1)), lbl + " beta <= 0")
    v2_assert_ok(v2_qgt(del_q, (0, 1)) and v2_qle(del_q, (1, 4)), lbl + " delta invalid")
    v2_assert_ok(len(Q_q) >= 1, lbl + " empty Q")
    # V2 checks Q_m(+1) > 0 (since T_k(+1) = 1 for all k)
    q_p1 = (0, 1)
    for qk in Q_q:
        q_p1 = v2_qadd(q_p1, qk)
    v2_assert_ok(v2_qgt(q_p1, (0, 1)), lbl + " Q(+1) <= 0")

    a2 = v2_qmul(a_q, a_q)
    b2 = v2_qmul(beta_q, beta_q)
    c0 = v2_qadd(a2, b2)
    c1 = v2_qmul((2, 1), beta_q)
    c2 = v2_qsub((1, 1), a2)
    D_ch = [
        v2_qadd(v2_qadd(c0, v2_qmul(c1, (1, 2))), v2_qmul(c2, (3, 8))),
        v2_qadd(v2_qmul(c1, (1, 2)), v2_qmul(c2, (1, 2))),
        v2_qmul(c2, (1, 8)),
    ]
    R = v2_cheb_prod(v2_cheb_prod(Q_q, Q_q), D_ch)
    R[0] = v2_qsub(R[0], (1, 1))
    l1 = (0, 1)
    for r in R:
        l1 = v2_qadd(l1, v2_qabs(r))
    v2_assert_ok(v2_qle(l1, del_q), lbl + " Chebyshev L1 exceeds delta")


# --- Kummer radial moments (decimal 10^48) ---

def v2_kummer_cdf(d, R_q, sqrt_2_over_pi, sc=V2_CS):
    if R_q is None:
        if (d & 1) == 0:
            df = 1
            k = 1
            while k <= d + 1:
                df *= k
                k += 2
            return (df * sc, df * sc)
        q = (d + 1) >> 1
        fac = 1
        k = 2
        while k <= q:
            fac *= k
            k += 1
        mul = (1 << q) * fac
        return (sqrt_2_over_pi[0] * mul, sqrt_2_over_pi[1] * mul)

    R2 = v2_qmul(R_q, R_q)
    xi = v2_qmul(R2, (1, 2))
    ex = v2_exp_iv(v2_q_iv(xi, sc), sc)
    if (d & 1) == 0:
        rp = (1, 1)
        for _ in range(d + 3):
            rp = v2_qmul(rp, R_q)
        pref = v2_mul_nn(v2_mul_nn(sqrt_2_over_pi, ex, sc), v2_q_iv(rp, sc), sc)
        s_lo = 0
        s_hi = 0
        term = v2_q_iv((1, d + 3), sc)
        n = 0
        while True:
            s_lo += term[0]
            s_hi += term[1]
            rat = v2_qmul(R2, (1, d + 2 * n + 5))
            if v2_qlt(rat, (1, 2)) and term[1] <= 10:
                tail_q = v2_qmul(rat, v2_qinv(v2_qsub((1, 1), rat)))
                s_hi += v2_scale_q(term, tail_q)[1]
                break
            term = v2_scale_q(term, rat)
            n += 1
            v2_assert_ok(n < 400, "Kummer even loop")
        return v2_mul_nn(pref, (s_lo, s_hi), sc)
    else:
        q = (d + 1) >> 1
        xp = (1 << q, 1)
        for _ in range(q + 1):
            xp = v2_qmul(xp, xi)
        pref = v2_mul_nn(v2_mul_nn(sqrt_2_over_pi, ex, sc), v2_q_iv(xp, sc), sc)
        s_lo = 0
        s_hi = 0
        term = v2_q_iv((1, q + 1), sc)
        n = 0
        while True:
            s_lo += term[0]
            s_hi += term[1]
            rat = v2_qmul(xi, (1, q + n + 2))
            if v2_qlt(rat, (1, 2)) and term[1] <= 10:
                tail_q = v2_qmul(rat, v2_qinv(v2_qsub((1, 1), rat)))
                s_hi += v2_scale_q(term, tail_q)[1]
                break
            term = v2_scale_q(term, rat)
            n += 1
            v2_assert_ok(n < 400, "Kummer odd loop")
        return v2_mul_nn(pref, (s_lo, s_hi), sc)


# --- Wallis a-first table + direct integer monomial T_k(2s-1) expansion ---

def v2_build_jraw_monomial(max_a, max_b, max_k, pi_iv, sc=V2_CS):
    A_lim = max_a + max_k
    W = [[(0, 0)] * (max_b + 1) for _ in range(A_lim + 1)]
    half_pi = (pi_iv[0] // 2, (pi_iv[1] + 1) // 2)
    W[0][0] = half_pi
    if A_lim >= 1:
        W[1][0] = (sc, sc)
    if max_b >= 1:
        W[0][1] = (sc, sc)
    if A_lim >= 1 and max_b >= 1:
        W[1][1] = (sc // 2, sc // 2)
    # V2 steps b for a=0,1 first, then steps a for every b!
    for b in range(2, max_b + 1):
        W[0][b] = v2_scale_q(W[0][b - 2], v2_q(b - 1, b))
        if A_lim >= 1:
            W[1][b] = v2_scale_q(W[1][b - 2], v2_q(b - 1, b + 1))
    for b in range(0, max_b + 1):
        for a in range(2, A_lim + 1):
            W[a][b] = v2_scale_q(W[a - 2][b], v2_q(a - 1, a + b))

    # Exact integer polynomial coefficients of T_k(2s - 1) = sum_{j=0}^k t[k][j] * s^j
    T_poly = [[1]]
    if max_k >= 1:
        T_poly.append([-1, 2])
    for k in range(2, max_k + 1):
        p1 = T_poly[k - 1]
        p2 = T_poly[k - 2]
        cur = [0] * (k + 1)
        for j, c in enumerate(p1):
            cur[j + 1] += 4 * c
            cur[j] -= 2 * c
        for j, c in enumerate(p2):
            cur[j] -= c
        T_poly.append(cur)

    J = {}
    for a in range(0, max_a + 1):
        for b in range(0, max_b + 1):
            for k in range(0, max_k + 1):
                lo = 0
                hi = 0
                for j, c in enumerate(T_poly[k]):
                    if c > 0:
                        lo += c * W[a + j][b][0]
                        hi += c * W[a + j][b][1]
                    elif c < 0:
                        m = -c
                        lo -= m * W[a + j][b][1]
                        hi -= m * W[a + j][b][0]
                J[(a, b, k)] = (lo, hi)
    return J


def v2_hermite_poly(n):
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


def v2_laguerre_poly(p, alpha):
    out = {}
    fac = 1
    for j in range(p + 1):
        if j > 0:
            fac *= j
        num = 1
        den = 1
        r = p - j
        for t in range(r):
            num *= (p + alpha - t)
            den *= (t + 1)
        cv = num // den
        cf = v2_q(-cv if (j & 1) == 1 else cv, fac)
        if cf[0] != 0:
            out[j] = cf
    return out


def v2_map_mh_decimal(radii_qs, shells_q, k_max, sqrt_2_over_pi, J_tbl, sc=V2_CS):
    M = len(shells_q)
    v2_assert_ok(len(radii_qs) == M - 1, "radii mismatch")
    for i in range(len(radii_qs)):
        v2_assert_ok(v2_qgt(radii_qs[i], (0, 1)), "non-pos radius")
        if i > 0:
            v2_assert_ok(v2_qgt(radii_qs[i], radii_qs[i - 1]), "radii order")

    rad_cdf = [[v2_kummer_cdf(d, rq, sqrt_2_over_pi, sc) for d in range(k_max + 1)] for rq in radii_qs]
    cdf_inf = [v2_kummer_cdf(d, None, sqrt_2_over_pi, sc) for d in range(k_max + 1)]
    rad_sh = []
    for m in range(M):
        row = []
        for d in range(k_max + 1):
            hi_c = cdf_inf[d] if m == M - 1 else rad_cdf[m][d]
            lo_c = (0, 0) if m == 0 else rad_cdf[m - 1][d]
            df = v2_sub_iv(hi_c, lo_c)
            if df[0] < 0:
                df = (0, df[1])
            v2_assert_ok(df[1] >= 0, "neg shell rad")
            row.append(df)
        rad_sh.append(row)

    c_cos = {}
    c_sin = {}

    def ang_cos(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in c_cos:
            return c_cos[key]
        a_q, _, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        for k, qk in enumerate(Q_q):
            if qk[0] != 0:
                acc = v2_add_iv(acc, v2_scale_q(J_tbl[(a_pw, b_pw, k)], qk))
        acc = v2_scale_q(acc, a_q)
        v2_assert_ok(acc[0] >= 0, "neg ang_cos")
        lo_q = v2_qsub((1, 1), del_q)
        hi_q = v2_qadd((1, 1), del_q)
        res = (v2_scale_q(acc, lo_q)[0], v2_scale_q(acc, hi_q)[1])
        c_cos[key] = res
        return res

    def ang_sin(m_idx, a_pw, b_pw):
        key = (m_idx, a_pw, b_pw)
        if key in c_sin:
            return c_sin[key]
        _, b_q, Q_q, del_q = shells_q[m_idx]
        acc = (0, 0)
        for k, qk in enumerate(Q_q):
            if qk[0] != 0:
                t = v2_add_iv(v2_scale_q(J_tbl[(a_pw, b_pw, k)], b_q), J_tbl[(a_pw + 1, b_pw, k)])
                acc = v2_add_iv(acc, v2_scale_q(t, qk))
        v2_assert_ok(acc[0] >= 0, "neg ang_sin")
        lo_q = v2_qsub((1, 1), del_q)
        hi_q = v2_qadd((1, 1), del_q)
        res = (v2_scale_q(acc, lo_q)[0], v2_scale_q(acc, hi_q)[1])
        c_sin[key] = res
        return res

    He = [v2_hermite_poly(n) for n in range(k_max + 1)]
    L0 = [v2_laguerre_poly(p, 0) for p in range((k_max >> 1) + 1)]
    L1 = [v2_laguerre_poly(p, 1) for p in range((k_max >> 1) + 1)]
    facts = [1]
    for n in range(1, k_max + 2):
        facts.append(facts[-1] * n)

    def proj(nz, p, mu, use_cos):
        Lp = L0[p] if mu == 0 else L1[p]
        Hp = He[nz]
        tot = (0, 0)
        for h_pw, h_cf in Hp.items():
            for l_pw, l_cf in Lp.items():
                cf = v2_qmul(v2_qmul((h_cf, 1), l_cf), (1, 1 << l_pw))
                if cf[0] == 0:
                    continue
                r_pw = h_pw + 2 * l_pw + mu
                a_pw = 2 * l_pw + 1 + mu
                b_pw = h_pw + 1 if use_cos else h_pw
                sh_s = (0, 0)
                for m_idx in range(M):
                    ang = ang_cos(m_idx, a_pw, b_pw) if use_cos else ang_sin(m_idx, a_pw, b_pw)
                    sh_s = v2_add_iv(sh_s, v2_mul_nn(rad_sh[m_idx][r_pw], ang, sc))
                tot = v2_add_iv(tot, v2_scale_q(sh_s, cf))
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
                    acc = v2_add_iv(acc, v2_div_int(v2_sq_iv(proj(nz, p, 0, True), sc), facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 0:
                    acc = v2_add_iv(acc, v2_div_int(v2_sq_iv(proj(nz, p, 1, False), sc), 2 * (p + 1) * facts[nz]))
                p += 1
            v2_assert_ok(acc[0] >= 0 and acc[1] >= acc[0], "c0 invalid")
            c0[k] = acc
        else:
            acc = (0, 0)
            p = 0
            while 2 * p <= k:
                nz = k - 2 * p
                if (nz & 1) == 0:
                    acc = v2_add_iv(acc, v2_div_int(v2_sq_iv(proj(nz, p, 0, False), sc), facts[nz]))
                p += 1
            p = 0
            while 2 * p + 1 <= k:
                nz = k - 1 - 2 * p
                if (nz & 1) == 1:
                    acc = v2_add_iv(acc, v2_div_int(v2_sq_iv(proj(nz, p, 1, True), sc), 2 * (p + 1) * facts[nz]))
                p += 1
            v2_assert_ok(acc[0] >= 0 and acc[1] >= acc[0], "cTh invalid")
            cTh[k] = acc

    v2_assert_ok(sum(x[0] for x in c0) <= sc, "Parseval c0")
    v2_assert_ok(sum(x[0] for x in cTh) <= sc, "Parseval cTh")
    c0_d = [(x[0] // V2_RATIO, (x[1] + V2_RATIO - 1) // V2_RATIO) for x in c0]
    cTh_d = [(x[0] // V2_RATIO, (x[1] + V2_RATIO - 1) // V2_RATIO) for x in cTh]
    rem0 = V2_S - sum(x[0] for x in c0_d)
    remTh = V2_S - sum(x[0] for x in cTh_d)
    v2_assert_ok(rem0 >= 0 and remTh >= 0, "downscaled Parseval")
    return c0_d, cTh_d, rem0, remTh


def v2_cphi_decimal(k_max, pi_iv, sc=V2_CS):
    cPh = [(0, 0)] * (k_max + 1)
    rat = (1, 4)
    r = 0
    while 2 * r + 1 <= k_max:
        cPh[2 * r + 1] = v2_scale_q(pi_iv, rat)
        rat = v2_qmul(rat, v2_q((2 * r + 1) * (2 * r + 1), 4 * (r + 1) * (r + 2)))
        r += 1
    out = [(x[0] // V2_RATIO, (x[1] + V2_RATIO - 1) // V2_RATIO) for x in cPh]
    rem = V2_S - sum(x[0] for x in out)
    v2_assert_ok(rem >= 0, "cPhi Parseval")
    return out, rem


def v2_eval_series_rev(coeffs, rem_hi, parity, x_iv):
    # Reverse (ascending power) evaluation
    x2_iv = v2_mul_nn(x_iv, x_iv, V2_S)
    k_max = len(coeffs) - 1
    xp = (V2_S, V2_S) if parity == 0 else x_iv
    s_lo = 0
    s_hi = 0
    k = parity
    while k <= k_max:
        t = v2_mul_nn(coeffs[k], xp, V2_S)
        s_lo += t[0]
        s_hi += t[1]
        xp = v2_mul_nn(xp, x2_iv, V2_S)
        k += 2
    tail_hi = v2_dmul_hi(rem_hi, xp[1], V2_S)
    s_hi += tail_hi
    if s_hi > V2_S:
        s_hi = V2_S
    return (s_lo, s_hi)


def v2_cdf_unif(t_iv, a_q, b_q):
    inv_span = v2_qinv(v2_qsub(b_q, a_q))
    a_iv = v2_q_iv(a_q, V2_S)
    lo = v2_scale_q((t_iv[0] - a_iv[1], t_iv[0] - a_iv[0]), inv_span)[0]
    hi = v2_scale_q((t_iv[1] - a_iv[1], t_iv[1] - a_iv[0]), inv_span)[1]
    if lo < 0:
        lo = 0
    if lo > V2_S:
        lo = V2_S
    if hi < 0:
        hi = 0
    if hi > V2_S:
        hi = V2_S
    if lo > hi:
        lo = hi
    return (lo, hi)


def v2_eval_exp(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    lam = comp["lam"]
    a_q = comp["a"]
    b_q = comp["b"]
    sa2_q = comp["sa2"]
    ca2_q = comp["ca2"]
    sin2a_q = comp["sin2a"]

    if reg in ("R1a", "R1b"):
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        z_hi_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
        z_iv = (v2_q_lo(z_lo_q), v2_q_hi(z_hi_q))
        omz_lo = V2_S - z_iv[1]
        if omz_lo < 0:
            omz_lo = 0
        omz_iv = (omz_lo, V2_S - z_iv[0])
        e1_iv = v2_exp_iv(v2_scale_q(omz_iv, lam), V2_S)
        e2_iv = v2_mul_nn(e1_iv, e1_iv, V2_S)

        f_1mz_hi = v2_cdf_unif((V2_S - z_iv[0], V2_S - z_iv[0]), a_q, b_q)[1]
        p_free_lo = V2_S - f_1mz_hi
        zz_lo = e2_iv[0] + v2_dmul_lo(p_free_lo, V2_S - e2_iv[0], V2_S)

        p_act_lo = v2_cdf_unif((z_iv[0], z_iv[0]), a_q, b_q)[0]
        p_both_lo = p_act_lo - f_1mz_hi
        if p_both_lo < 0:
            p_both_lo = 0
        xy_wt_lo = v2_dmul_lo(p_act_lo, e1_iv[0], V2_S) + v2_dmul_lo(p_both_lo, V2_S - e1_iv[0], V2_S)

        em2lz_hi = v2_exp_iv(v2_scale_q((z_iv[0], z_iv[0]), v2_qmul((2, 1), lam)), V2_S)[1]
        arg_lo = V2_S - em2lz_hi
        if arg_lo < 0:
            arg_lo = 0
        sin_th_lo = v2_isqrt_bin(arg_lo * V2_S)

        f_sum_lo = fTh_iv[0] + fPh_iv[0]
        v2_assert_ok(f0_iv[0] >= 0 and f_sum_lo >= 0, "neg corr R1")
        xy_t = v2_dmul_lo(v2_dmul_lo(xy_wt_lo, sin_th_lo, V2_S), f_sum_lo, V2_S)
        xy_lo = (xy_t * sin2a_q[0]) // sin2a_q[1]
        zz_term = v2_dmul_lo(zz_lo, f0_iv[0], V2_S)
        return (V2_S + zz_term + xy_lo) // 2

    if reg == "R2":
        e2_lo = comp["e2_0"][0]
        t_hi_q = v2_qmul(v2_qadd((1, 1), v2_qmul((3, 1), s_hi_q)), (1, 4))
        p_xx_hi = v2_cdf_unif(v2_q_iv(t_hi_q), a_q, b_q)[1]
        n_xx_lo = (fPh_iv[0] * ca2_q[0]) // ca2_q[1] - (fTh_iv[1] * sa2_q[0] + sa2_q[1] - 1) // sa2_q[1]
        if n_xx_lo >= 0:
            pen_lo = 0
        else:
            pen_lo = -v2_dmul_hi(v2_dmul_hi(p_xx_hi, V2_S - e2_lo, V2_S), -n_xx_lo, V2_S)
        return (V2_S + v2_dmul_lo(e2_lo, f0_iv[0], V2_S) + pen_lo) // 2

    e2_lo = comp["e2_0"][0]
    t_hi_q = v2_qmul(v2_qadd((1, 1), v2_qmul((3, 1), s_hi_q)), (1, 4))
    p_xx_hi = v2_cdf_unif(v2_q_iv(t_hi_q), a_q, b_q)[1]
    mag_hi = ((fTh_iv[1] * sa2_q[0] + sa2_q[1] - 1) // sa2_q[1]
              + (fPh_iv[1] * ca2_q[0] + ca2_q[1] - 1) // ca2_q[1])
    pen_hi = v2_dmul_hi(v2_dmul_hi(p_xx_hi, V2_S - e2_lo, V2_S), mag_hi, V2_S)
    return (V2_S - f0_iv[1] - pen_hi) // 2


def v2_eval_hyb(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv):
    e_comm_lo = v2_eval_exp(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
    if reg == "R3":
        return e_comm_lo
    c_q = comp["c_bl"]
    c2_q = v2_qmul(c_q, c_q)
    one_p_S = v2_qadd((1, 1), comp["S_bl"])
    ta_q = comp["tau_a"]
    tb_q = comp["tau_b"]

    if reg == "R1a":
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        z_hi_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
        p1_iv = v2_cdf_unif((v2_q_lo(z_lo_q), v2_q_hi(z_hi_q)), ta_q, tb_q)
        e_in_lo = ((V2_S + f0_iv[0]) * one_p_S[0]) // (2 * one_p_S[1])
        v0 = v2_dmul_lo(p1_iv[0], e_in_lo, V2_S) + v2_dmul_lo(V2_S - p1_iv[0], e_comm_lo, V2_S)
        v1 = v2_dmul_lo(p1_iv[1], e_in_lo, V2_S) + v2_dmul_lo(V2_S - p1_iv[1], e_comm_lo, V2_S)
        return v0 if v0 < v1 else v1

    if reg == "R1b":
        z_lo_q = v2_qmul(v2_qsub((-1, 1), v2_qmul((3, 1), s_hi_q)), (1, 2))
        omz_hi_q = v2_qsub((1, 1), z_lo_q)
        e1_lo = v2_exp_iv(v2_q_iv(v2_qmul(comp["lam"], omz_hi_q)), V2_S)[0]
        f_1mz_hi = v2_cdf_unif(v2_q_iv(omz_hi_q), comp["a"], comp["b"])[1]
        p_free_lo = V2_S - f_1mz_hi
        ec1_lo = e1_lo + v2_dmul_lo(p_free_lo, V2_S - e1_lo, V2_S)
        e3b_lo = (V2_S + (v2_dmul_lo(ec1_lo, f0_iv[0], V2_S) * c_q[0]) // c_q[1]) // 2
        e3c_lo = (V2_S + (f0_iv[0] * c2_q[0]) // c2_q[1]) // 2
        ec3 = e_comm_lo
        if e3b_lo < ec3:
            ec3 = e3b_lo
        if e3c_lo < ec3:
            ec3 = e3c_lo
        p2_lo = V2_S - v2_cdf_unif(v2_q_iv(omz_hi_q), ta_q, tb_q)[1]
        return ec3 + v2_dmul_lo(p2_lo, e_comm_lo - ec3, V2_S)

    e1_0_lo = comp["e1_0"][0]
    e3b_lo = (V2_S + (v2_dmul_lo(e1_0_lo, f0_iv[0], V2_S) * c_q[0]) // c_q[1]) // 2
    e3c_lo = (V2_S + (f0_iv[0] * c2_q[0]) // c2_q[1]) // 2
    out = e_comm_lo
    if e3b_lo < out:
        out = e3b_lo
    if e3c_lo < out:
        out = e3c_lo
    return out


def v2_leaf_margin(reg, s_lo_q, s_hi_q, claimed_lb_q, maps_mh, cPh_data, comps):
    if reg in ("R1a", "R1b", "R2"):
        x_iv = (v2_q_lo((-s_hi_q[0], s_hi_q[1])), v2_q_hi((-s_lo_q[0], s_lo_q[1])))
    else:
        x_iv = (v2_q_lo(s_lo_q), v2_q_hi(s_hi_q))
    fPh_iv = v2_eval_series_rev(cPh_data[0], cPh_data[1], 1, x_iv)
    mvals = {}
    for mname, (c0, cTh, rem0, remTh) in maps_mh.items():
        mvals[mname] = (
            v2_eval_series_rev(c0, rem0, 1, x_iv),
            v2_eval_series_rev(cTh, remTh, 0, x_iv),
        )
    tot_lo = 0
    for comp in comps:
        f0_iv, fTh_iv = mvals[comp["map"]]
        if comp["kind"] == "exp_unif":
            e_lo = v2_eval_exp(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        else:
            e_lo = v2_eval_hyb(comp, reg, s_lo_q, s_hi_q, f0_iv, fTh_iv, fPh_iv)
        tot_lo += (e_lo * comp["w_num"]) // comp["w_den"]
    sdp_hi_q = v2_qmul(v2_qsub((1, 1), v2_qmul((3, 1), s_lo_q)), (1, 2))
    rhs_hi = v2_q_hi(v2_qmul(claimed_lb_q, sdp_hi_q), V2_S)
    return tot_lo - rhs_hi


def v2_sort_unique_q(qs):
    # Insertion/merge sort using exact v2_qlt
    arr = list(qs)
    for i in range(1, len(arr)):
        key = arr[i]
        j = i - 1
        while j >= 0 and v2_qlt(key, arr[j]):
            arr[j + 1] = arr[j]
            j -= 1
        arr[j + 1] = key
    out = []
    for q in arr:
        if not out or not v2_qeq(q, out[-1]):
            out.append(q)
    return out


def v2_verify(cert_path, min_lb_q=None):
    t0 = time.monotonic()
    v2_verify_algebra_bitop()
    data = v2_read_cert(cert_path)
    v2_assert_ok(data.get("schema") == "c50a-conical-collar-20sh-hybcont-v2", "schema mismatch")
    claimed_lb_q = v2_get_q(data["claimed_lb"], "claimed_lb")
    if min_lb_q is not None:
        v2_assert_ok(v2_qge(claimed_lb_q, min_lb_q), "claimed_lb below floor")
    k_max = v2_get_int(data["k_max"], "k_max")
    v2_assert_ok(k_max >= 20 and (k_max & 1) == 0, "k_max invalid")
    w_den = v2_get_int(data["weight_den"], "weight_den")
    v2_assert_ok(w_den > 0, "weight_den <= 0")

    pi_iv = v2_pi_machin(V2_CS)
    sqrt_2_over_pi = v2_sqrt_iv(v2_scale_q(v2_recip_iv(pi_iv, V2_CS), (2, 1)), V2_CS)

    maps_raw = data["maps"]
    v2_assert_ok(isinstance(maps_raw, dict) and len(maps_raw) >= 1, "maps empty")
    max_q_deg = 0
    parsed_maps = {}
    for mname, mobj in maps_raw.items():
        radii_qs = [v2_get_q(r, mname + ".r") for r in mobj["radii"]]
        shells_q = []
        for idx, sh_obj in enumerate(mobj["shells"]):
            a_q = v2_get_q(sh_obj["a"], mname + ".a")
            b_q = v2_get_q(sh_obj["beta"], mname + ".beta")
            Q_q = [v2_get_q(q, mname + ".Q") for q in sh_obj["Q_cheb"]]
            del_q = v2_get_q(sh_obj["delta"], mname + ".delta")
            v2_check_collar_shell(a_q, b_q, Q_q, del_q, mname + ".sh" + str(idx))
            if len(Q_q) - 1 > max_q_deg:
                max_q_deg = len(Q_q) - 1
            shells_q.append((a_q, b_q, Q_q, del_q))
        parsed_maps[mname] = (radii_qs, shells_q)

    J_tbl = v2_build_jraw_monomial(k_max + 3, k_max + 1, max_q_deg, pi_iv, V2_CS)
    # Anchor check: mu_1(1) and W(1, 2) = 1/3
    mu1 = v2_kummer_cdf(1, (1, 1), sqrt_2_over_pi, V2_CS)
    eh = v2_exp_iv(v2_q_iv((1, 2), V2_CS), V2_CS)
    ref = v2_mul_nn(sqrt_2_over_pi, (2 * V2_CS - 3 * eh[1], 2 * V2_CS - 3 * eh[0]), V2_CS)
    v2_assert_ok(mu1[0] <= ref[1] and ref[0] <= mu1[1], "anchor mu_1(1)")
    w12 = J_tbl[(1, 2, 0)]
    q13 = v2_q_iv((1, 3), V2_CS)
    v2_assert_ok(w12[0] <= q13[1] and q13[0] <= w12[1], "anchor W(1,2)")

    maps_mh = {}
    for mname, (radii_qs, shells_q) in parsed_maps.items():
        maps_mh[mname] = v2_map_mh_decimal(radii_qs, shells_q, k_max, sqrt_2_over_pi, J_tbl, V2_CS)
    cPh_data = v2_cphi_decimal(k_max, pi_iv, V2_CS)

    comps_raw = data["components"]
    v2_assert_ok(isinstance(comps_raw, list) and len(comps_raw) >= 1, "comps empty")
    comps = []
    w_sum = 0
    bps = [(-1, 1), (-2, 3), (-1, 3), (0, 1), (1, 3)]
    for cobj in comps_raw:
        kind = cobj["kind"]
        v2_assert_ok(kind in ("exp_unif", "hyb_cont"), "unknown kind")
        mname = cobj["map"]
        v2_assert_ok(mname in maps_mh, "unknown map")
        lam_q = v2_get_q(cobj["lam"], "lam")
        a_q = v2_get_q(cobj["a"], "a")
        b_q = v2_get_q(cobj["b"], "b")
        v2_assert_ok(v2_qgt(lam_q, (0, 1)), "lam <= 0")
        v2_assert_ok(v2_qgt(a_q, (0, 1)) and v2_qgt(b_q, a_q) and v2_qle(b_q, (1, 2)), "invalid a,b")
        fr = cobj["frame"]
        v2_assert_ok(isinstance(fr, list) and len(fr) == 3, "frame len")
        pa = v2_get_int(fr[0], "pa")
        pb = v2_get_int(fr[1], "pb")
        pc = v2_get_int(fr[2], "pc")
        v2_assert_ok(pa > 0 and pb > 0 and pc > 0 and pa * pa + pb * pb == pc * pc, "frame Pyth")
        w_num = v2_get_int(cobj["weight_num"], "w_num")
        v2_assert_ok(w_num > 0, "w_num <= 0")
        w_sum += w_num

        for u_q in (a_q, b_q, v2_qsub((1, 1), a_q), v2_qsub((1, 1), b_q)):
            s_bp = v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), u_q)), (1, 3))
            if v2_qge(s_bp, (-1, 1)) and v2_qle(s_bp, (1, 3)):
                bps.append(s_bp)
        for u_q in (a_q, b_q):
            s_bp = v2_qmul(v2_qsub(v2_qmul((4, 1), u_q), (1, 1)), (1, 3))
            if v2_qge(s_bp, (-1, 1)) and v2_qle(s_bp, (1, 3)):
                bps.append(s_bp)

        comp = {
            "kind": kind,
            "map": mname,
            "lam": lam_q,
            "a": a_q,
            "b": b_q,
            "sa2": v2_q(pa * pa, pc * pc),
            "ca2": v2_q(pb * pb, pc * pc),
            "sin2a": v2_q(2 * pa * pb, pc * pc),
            "e1_0": v2_exp_iv(v2_q_iv(lam_q), V2_S),
            "e2_0": v2_exp_iv(v2_q_iv(v2_qmul((2, 1), lam_q)), V2_S),
            "w_num": w_num,
            "w_den": w_den,
        }
        if kind == "hyb_cont":
            bl = cobj["bloch"]
            v2_assert_ok(isinstance(bl, list) and len(bl) == 3, "bloch len")
            cn = v2_get_int(bl[0], "cn")
            sn = v2_get_int(bl[1], "sn")
            cd = v2_get_int(bl[2], "cd")
            v2_assert_ok(cn > 0 and sn > 0 and cd > 0 and cn * cn + sn * sn == cd * cd, "bloch Pyth")
            ta_q = v2_get_q(cobj["tau_a"], "tau_a")
            tb_q = v2_get_q(cobj["tau_b"], "tau_b")
            v2_assert_ok(v2_qge(ta_q, (1, 2)) and v2_qgt(tb_q, ta_q) and v2_qle(tb_q, (1, 1)), "tau invalid")
            comp["c_bl"] = v2_q(cn, cd)
            comp["S_bl"] = v2_q(sn, cd)
            comp["tau_a"] = ta_q
            comp["tau_b"] = tb_q
            for u_q in (ta_q, tb_q, v2_qsub((1, 1), ta_q), v2_qsub((1, 1), tb_q)):
                s_bp = v2_qmul(v2_qsub((-1, 1), v2_qmul((2, 1), u_q)), (1, 3))
                if v2_qge(s_bp, (-1, 1)) and v2_qle(s_bp, (1, 3)):
                    bps.append(s_bp)
        comps.append(comp)

    v2_assert_ok(w_sum == w_den, "weight sum mismatch")
    sorted_bps = v2_sort_unique_q(bps)
    v2_assert_ok(v2_qeq(sorted_bps[0], (-1, 1)) and v2_qeq(sorted_bps[-1], (1, 3)), "bp endpoints")

    counts = {"R1a": 0, "R1b": 0, "R2": 0, "R3": 0}
    min_margin = None
    max_depth = 0
    covered = (0, 1)

    # Right-to-left iterative stack
    stack = []
    for i in range(len(sorted_bps) - 1):
        a_s = sorted_bps[i]
        b_s = sorted_bps[i + 1]
        if v2_qle(b_s, (-2, 3)):
            reg = "R1a"
        elif v2_qle(b_s, (-1, 3)):
            reg = "R1b"
        elif v2_qle(b_s, (0, 1)):
            reg = "R2"
        else:
            reg = "R3"
        stack.append((reg, a_s, b_s, 0))

    while stack:
        reg, s_lo, s_hi, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        m = v2_leaf_margin(reg, s_lo, s_hi, claimed_lb_q, maps_mh, cPh_data, comps)
        if m > 0:
            counts[reg] += 1
            covered = v2_qadd(covered, v2_qsub(s_hi, s_lo))
            if min_margin is None or m < min_margin:
                min_margin = m
        else:
            v2_assert_ok(depth < 24, "max depth exceeded")
            mid = v2_qmul(v2_qadd(s_lo, s_hi), (1, 2))
            stack.append((reg, s_lo, mid, depth + 1))
            stack.append((reg, mid, s_hi, depth + 1))

    v2_assert_ok(v2_qeq(covered, (4, 3)), "coverage gap")
    elapsed_ms = int((time.monotonic() - t0) * 1000)
    margin_1e12 = (min_margin * 1000000000000) // V2_S
    total_leaves = counts["R1a"] + counts["R1b"] + counts["R2"] + counts["R3"]
    return {
        "claimed_lb": str(claimed_lb_q[0]) + "/" + str(claimed_lb_q[1]),
        "components": len(comps),
        "breakpoints": len(sorted_bps),
        "leaves": total_leaves,
        "counts": counts,
        "max_depth": max_depth,
        "min_margin_1e12": margin_1e12,
        "elapsed_ms": elapsed_ms,
    }


def main():
    v2_assert_ok(len(sys.argv) >= 2, "Usage: verify_c50a_v2.py <cert.json>")
    res = v2_verify(sys.argv[1])
    print("V2_PASS:", res)


if __name__ == "__main__":
    main()
