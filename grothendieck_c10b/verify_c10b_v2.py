#!/usr/bin/env python3
"""
Independent Algorithmically Orthogonal Zero-Float Verifier (V2)
for Constant C_10b (Complex Grothendieck Constant K_G^C Upper Bound).

Orthogonality relative to verify_c10b.py (V1):
  - Decimal fixed-point arithmetic (10^36), ZERO `fractions` module imported.
  - Stormer-Gauss 3-term pi enclosure (vs Machin 2-term in V1).
  - Reciprocal 1/exp(+y) via positive Taylor series (vs alternating exp(-y) in V1).
  - Octant-reduced sin/cos on [0, pi/4] for Cauchy circle cover.
  - 2nd-order scalar midpoint Taylor bisection on |F(u)|^2 <= 1 (vs complex tangent-chord in V1).
  - Vandermonde rising-binomial closed form for SZQ infinite tail (vs Eulerian recurrence in V1).
  - Zero shared non-main function/constant names with V1.

Run under hardened Python:
  py -3.12 -B -O -I -S verify_c10b_v2.py certificates/c10b_record.json
"""
import ast
import json
import pathlib
import sys

DEC_DIGITS = 36
DEC_SCALE = 10 ** DEC_DIGITS

BANNED_MODULES_V2 = frozenset({
    "math", "cmath", "decimal", "fractions", "numpy", "scipy", "mpmath", "sympy", "statistics",
})
BANNED_FUNCS_V2 = frozenset({"float", "round", "complex"})


def require_v2(flag, reason):
    if not flag:
        raise ValueError(reason)


def self_audit_v2(target_path=None):
    """AST self-audit: zero float/complex literals, zero ast.Div (/), zero assert, zero fractions/math."""
    p = pathlib.Path(__file__) if target_path is None else pathlib.Path(target_path)
    tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
    errs = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            errs.append(f"line {node.lineno}: float/complex constant {node.value!r}")
        elif isinstance(node, ast.Div):
            errs.append(f"line {getattr(node, 'lineno', '?')}: ast.Div (/) forbidden")
        elif isinstance(node, ast.Assert):
            errs.append(f"line {node.lineno}: assert forbidden")
        elif isinstance(node, ast.Import):
            for al in node.names:
                if al.name.split(".")[0] in BANNED_MODULES_V2:
                    errs.append(f"line {node.lineno}: banned import {al.name}")
        elif isinstance(node, ast.ImportFrom):
            if (node.module or "").split(".")[0] in BANNED_MODULES_V2:
                errs.append(f"line {node.lineno}: banned import from {node.module}")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            if node.func.id in BANNED_FUNCS_V2:
                errs.append(f"line {node.lineno}: banned call {node.func.id}()")
    require_v2(not errs, "V2 AST audit failed:\n" + "\n".join(errs))


# ---------------------------------------------------------------------------
# Pure-integer & decimal (10^36) interval primitives (zero fractions)
# ---------------------------------------------------------------------------

def gcd_v2(a, b):
    a = -a if a < 0 else a
    b = -b if b < 0 else b
    while b:
        a, b = b, a % b
    return a


def rat_norm_v2(p, q):
    require_v2(q != 0, "Zero denominator in rational pair")
    if q < 0:
        p, q = -p, -q
    if p == 0:
        return (0, 1)
    g = gcd_v2(p, q)
    return (p // g, q // g)


def rat_add_v2(r1, r2):
    return rat_norm_v2(r1[0] * r2[1] + r2[0] * r1[1], r1[1] * r2[1])


def rat_sub_v2(r1, r2):
    return rat_norm_v2(r1[0] * r2[1] - r2[0] * r1[1], r1[1] * r2[1])


def rat_mul_v2(r1, r2):
    return rat_norm_v2(r1[0] * r2[0], r1[1] * r2[1])


def rat_div_v2(r1, r2):
    require_v2(r2[0] != 0, "Division by zero rational pair")
    return rat_norm_v2(r1[0] * r2[1], r1[1] * r2[0])


def rat_abs_v2(r):
    return (-r[0] if r[0] < 0 else r[0], r[1])


def rat_pow_v2(r, e):
    if e == 0:
        return (1, 1)
    if e < 0:
        require_v2(r[0] != 0, "Negative power of zero")
        r = rat_norm_v2(r[1], r[0])
        e = -e
    bp, bq = r
    rp, rq = 1, 1
    while e > 0:
        if e & 1:
            rp *= bp
            rq *= bq
        bp *= bp
        bq *= bq
        e >>= 1
    return (rp, rq)


def parse_rat_pair_v2(val):
    if isinstance(val, bool):
        raise ValueError(f"Bool rejected: {val!r}")
    if isinstance(val, int):
        return (val, 1)
    require_v2(isinstance(val, str), f"Expected str or int, got {type(val).__name__}")
    s = val.strip()
    require_v2("." not in s and "e" not in s and "E" not in s, f"Decimal literal rejected: {s!r}")
    if "/" in s:
        parts = s.split("/")
        require_v2(len(parts) == 2, f"Bad rational: {s!r}")
        p = int(parts[0].strip())
        q = int(parts[1].strip())
        require_v2(q > 0, f"Denominator <= 0 in {s!r}")
        return rat_norm_v2(p, q)
    return (int(s), 1)


def cdiv_v2(a, b):
    require_v2(b > 0, "cdiv_v2 requires b > 0")
    return -((-a) // b)


def isqrt_lo_v2(n):
    require_v2(n >= 0, "isqrt_lo_v2 requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def isqrt_hi_v2(n):
    r = isqrt_lo_v2(n)
    return r if r * r == n else r + 1


def dec_sqrt_lo_v2(x):
    require_v2(x >= 0, "dec_sqrt_lo_v2 requires x >= 0")
    return isqrt_lo_v2(x * DEC_SCALE)


def dec_sqrt_hi_v2(x):
    require_v2(x >= 0, "dec_sqrt_hi_v2 requires x >= 0")
    return isqrt_hi_v2(x * DEC_SCALE)


def rat_to_dec_iv_v2(r):
    num = r[0] * DEC_SCALE
    den = r[1]
    lo = num // den
    hi = lo if (num % den == 0) else (lo + 1)
    return (lo, hi)


def d_add_v2(a, b):
    return (a[0] + b[0], a[1] + b[1])


def d_sub_v2(a, b):
    return (a[0] - b[1], a[1] - b[0])


def d_mul_v2(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = min(p1, p2, p3, p4) // DEC_SCALE
    hi = cdiv_v2(max(p1, p2, p3, p4), DEC_SCALE)
    return (lo, hi)


def d_sqr_v2(a):
    if a[0] >= 0:
        return ((a[0] * a[0]) // DEC_SCALE, cdiv_v2(a[1] * a[1], DEC_SCALE))
    if a[1] <= 0:
        return ((a[1] * a[1]) // DEC_SCALE, cdiv_v2(a[0] * a[0], DEC_SCALE))
    m = max(-a[0], a[1])
    return (0, cdiv_v2(m * m, DEC_SCALE))


# ---------------------------------------------------------------------------
# Orthogonal transcendentals: Stormer-Gauss pi, 1/exp(+y), octant sin/cos
# ---------------------------------------------------------------------------

def atan_inv_dec_v2(m):
    """Decimal (10^36) enclosure for arctan(1/m), m >= 18."""
    G = 10 ** 8
    S = DEC_SCALE * G
    m2 = m * m
    lo_s = 0
    hi_s = 0
    mp = m
    k = 0
    while True:
        den = (2 * k + 1) * mp
        tl = S // den
        th = tl + 1
        if (k & 1) == 0:
            lo_s += tl
            hi_s += th
        else:
            lo_s -= th
            hi_s -= tl
        if th <= 1:
            if (k & 1) == 0:
                lo_s -= th
            else:
                hi_s += th
            break
        mp *= m2
        k += 1
    return (lo_s // G, cdiv_v2(hi_s, G))


def stormer_gauss_pi_v2():
    """Stormer-Gauss 3-term formula: pi = 48*atan(1/18) + 32*atan(1/57) - 20*atan(1/239)."""
    a18 = atan_inv_dec_v2(18)
    a57 = atan_inv_dec_v2(57)
    a239 = atan_inv_dec_v2(239)
    pi_lo = 48 * a18[0] + 32 * a57[0] - 20 * a239[1]
    pi_hi = 48 * a18[1] + 32 * a57[1] - 20 * a239[0]
    require_v2(pi_lo < pi_hi, "Stormer-Gauss pi enclosure invalid")
    return (pi_lo, pi_hi)


def exp_pos_small_v2(z_num, z_den):
    """Positive-term Taylor enclosure for exp(+z), 0 <= z <= 1/4."""
    require_v2(0 <= z_num and z_den > 0 and 4 * z_num <= z_den, "z out of [0, 1/4]")
    if z_num == 0:
        return (DEC_SCALE, DEC_SCALE)
    G = 10 ** 8
    S = DEC_SCALE * G
    lo_s = S
    hi_s = S
    pn = 1
    pd = 1
    k = 1
    while True:
        pn *= z_num
        pd *= z_den * k
        tl = (S * pn) // pd
        th = tl + 1
        lo_s += tl
        hi_s += th
        if th <= 1:
            # Geometric remainder <= th * (z/(k+1)) / (1 - z/(k+1)) < th
            hi_s += th
            break
        k += 1
    return (lo_s // G, cdiv_v2(hi_s, G))


def exp_neg_recip_v2(y_num, y_den):
    """Orthogonal exp(-y) = 1 / exp(+y) via positive series + squaring + reciprocal."""
    require_v2(y_num >= 0 and y_den > 0, "exp_neg_recip_v2 requires y >= 0")
    if y_num == 0:
        return (DEC_SCALE, DEC_SCALE)
    # If y > 84 (exp(-84) < 3.3e-37 < 1/DEC_SCALE), return (0, 1) immediately!
    if y_num > 84 * y_den:
        return (0, 1)
    k = 0
    ds = y_den
    while 4 * y_num > ds:
        ds <<= 1
        k += 1
    ep_lo, ep_hi = exp_pos_small_v2(y_num, ds)
    for _ in range(k):
        ep_lo = (ep_lo * ep_lo) // DEC_SCALE
        ep_hi = cdiv_v2(ep_hi * ep_hi, DEC_SCALE)
    # Invert: 1 / ep_hi <= exp(-y) <= 1 / ep_lo
    inv_lo = (DEC_SCALE * DEC_SCALE) // ep_hi
    inv_hi = cdiv_v2(DEC_SCALE * DEC_SCALE, ep_lo)
    return (inv_lo, min(DEC_SCALE, inv_hi))


def sincos_octant_v2(theta_dec, pi_iv):
    """Octant-reduced sin/cos enclosure for 0 <= theta_dec <= pi_hi."""
    pi_half_lo = pi_iv[0] // 2
    pi_half_hi = cdiv_v2(pi_iv[1], 2)
    pi_qtr_lo = pi_iv[0] // 4

    def sc_small(x_lo, x_hi):
        # 0 <= x_lo <= x_hi <= pi/4 + eps < 0.8
        # Compute at x_lo and x_hi? Even simpler: evaluate at midpoint + MVT pad!
        xm = (x_lo + x_hi) // 2
        dx = cdiv_v2(x_hi - x_lo, 2) + 1
        G = 10 ** 8
        S = DEC_SCALE * G
        x = xm * G
        c_lo, c_hi = S, S
        s_lo, s_hi = 0, 0
        t_lo, t_hi = S, S
        m = 0
        while True:
            m += 1
            t_lo = (t_lo * x) // (S * m)
            t_hi = cdiv_v2(t_hi * x, S * m)
            r = m & 3
            if r == 1:
                s_lo += t_lo; s_hi += t_hi
            elif r == 2:
                c_lo -= t_hi; c_hi -= t_lo
            elif r == 3:
                s_lo -= t_hi; s_hi -= t_lo
            else:
                c_lo += t_lo; c_hi += t_hi
            if m >= 6 and t_hi <= 2:
                e = 2 * t_hi
                s_lo -= e; s_hi += e
                c_lo -= e; c_hi += e
                break
        sv = (max(-DEC_SCALE, (s_lo // G) - dx), min(DEC_SCALE, cdiv_v2(s_hi, G) + dx))
        cv = (max(-DEC_SCALE, (c_lo // G) - dx), min(DEC_SCALE, cdiv_v2(c_hi, G) + dx))
        return sv, cv

    if theta_dec <= pi_qtr_lo:
        return sc_small(theta_dec, theta_dec)
    if theta_dec <= pi_half_lo:
        # theta in (pi/4, pi/2]: sin(t) = cos(pi/2 - t), cos(t) = sin(pi/2 - t)
        sv, cv = sc_small(max(0, pi_half_lo - theta_dec), pi_half_hi - theta_dec)
        return cv, sv
    if theta_dec <= (pi_half_lo + pi_qtr_lo):
        # theta in (pi/2, 3pi/4]: sin(t) = cos(t - pi/2), cos(t) = -sin(t - pi/2)
        sv, cv = sc_small(max(0, theta_dec - pi_half_hi), theta_dec - pi_half_lo)
        return cv, (-sv[1], -sv[0])
    # theta in (3pi/4, pi]: sin(t) = sin(pi - t), cos(t) = -cos(pi - t)
    sv, cv = sc_small(max(0, pi_iv[0] - theta_dec), max(0, pi_iv[1] - theta_dec))
    return sv, (-cv[1], -cv[0])


# ---------------------------------------------------------------------------
# Alpha_tilde rational pairs (zero fractions)
# ---------------------------------------------------------------------------

def build_alpha_pairs_v2(max_m):
    arr = [(1, 1)]
    for m in range(1, max_m + 1):
        arr.append(rat_mul_v2(arr[-1], ((2 * m - 1) * (2 * m - 1), 4 * m * (m + 1))))
    return arr


# ---------------------------------------------------------------------------
# Family 1: RealRho (Decimal fixed-point convolution + octant Cauchy cover)
# ---------------------------------------------------------------------------

def poly_mul_dec_v2(al, ah, bl, bh, max_len):
    la = len(al)
    lb = len(bl)
    ol = min(max_len, la + lb - 1)
    rl = [0] * ol
    rh = [0] * ol
    for i in range(la):
        a0, a1 = al[i], ah[i]
        if a0 == 0 and a1 == 0:
            continue
        lim = min(lb, ol - i)
        for j in range(lim):
            b0, b1 = bl[j], bh[j]
            if b0 == 0 and b1 == 0:
                continue
            p1 = a0 * b0; p2 = a0 * b1; p3 = a1 * b0; p4 = a1 * b1
            lo = p1 if p1 < p2 else p2
            if p3 < lo: lo = p3
            if p4 < lo: lo = p4
            hi = p1 if p1 > p2 else p2
            if p3 > hi: hi = p3
            if p4 > hi: hi = p4
            rl[i + j] += lo // DEC_SCALE
            rh[i + j] += cdiv_v2(hi, DEC_SCALE)
    return rl, rh


def poly_mul_rat_v2(a, b, max_len):
    la = len(a)
    lb = len(b)
    ol = min(max_len, la + lb - 1)
    out = [(0, 1)] * ol
    for i in range(la):
        if a[i][0] == 0:
            continue
        lim = min(lb, ol - i)
        for j in range(lim):
            if b[j][0] != 0:
                out[i + j] = rat_add_v2(out[i + j], rat_mul_v2(a[i], b[j]))
    return out


def seg_dist_lo_v2(u_re, u_im):
    re0 = (u_re[0] + u_re[1]) // 2
    im0 = (u_im[0] + u_im[1]) // 2
    dr = cdiv_v2(u_re[1] - u_re[0], 2) + 1
    di = cdiv_v2(u_im[1] - u_im[0], 2) + 1
    rbox = isqrt_hi_v2(dr * dr + di * di)
    u2 = re0 * re0 + im0 * im0
    if re0 <= 0 or u2 == 0:
        d0 = DEC_SCALE
    elif re0 * DEC_SCALE >= u2:
        dx = DEC_SCALE - re0
        d0 = isqrt_lo_v2(dx * dx + im0 * im0)
    else:
        d0 = isqrt_lo_v2((im0 * im0 * DEC_SCALE * DEC_SCALE) // u2)
    return d0 - rbox


def check_realrho_v2(br, R_glob, alpha_pairs, pi_iv):
    P_raw = br["P"]
    require_v2(isinstance(P_raw, dict) and len(P_raw) > 0, f"Empty P in {br.get('name')}")
    pmap = {}
    max_k = 0
    l1 = (0, 1)
    for ks, vs in P_raw.items():
        k = int(ks)
        require_v2(k >= 0, "Negative degree")
        c = parse_rat_pair_v2(vs)
        pmap[k] = c
        l1 = rat_add_v2(l1, rat_abs_v2(c))
        if k > max_k:
            max_k = k
    require_v2(l1[0] <= l1[1], f"RealRho {br.get('name')} violates ||P||_1 <= 1")

    Rb = int(br.get("R_branch", R_glob))
    require_v2(60 <= Rb <= R_glob, f"Invalid R_branch={Rb}")
    Rrad = parse_rat_pair_v2(br["cauchy_R"])
    require_v2(Rrad[0] > Rrad[1], f"cauchy_R <= 1 in {br.get('name')}")

    P = [pmap.get(k, (0, 1)) for k in range(max_k + 1)]
    P2_full = poly_mul_rat_v2(P, P, 2 * max_k + 1)

    Pl, Ph = [], []
    for c in P:
        iv = rat_to_dec_iv_v2(c)
        Pl.append(iv[0]); Ph.append(iv[1])
    p2_len = min(len(P2_full), Rb)
    while p2_len > 0 and P2_full[p2_len - 1][0] == 0:
        p2_len -= 1
    P2l, P2h = [], []
    for c in P2_full[:p2_len]:
        iv = rat_to_dec_iv_v2(c)
        P2l.append(iv[0]); P2h.append(iv[1])

    ql = [0] * Rb
    qh = [0] * Rb
    cl = [0] * Rb
    ch = [0] * Rb
    for k in range(min(len(P), Rb)):
        cl[k] = ql[k] = Pl[k]
        ch[k] = qh[k] = Ph[k]

    if p2_len > 0:
        for m in range(1, Rb):
            sl = cl[m - 1:Rb - 1]
            sh = ch[m - 1:Rb - 1]
            slen = len(sl)
            while slen > 0 and sl[slen - 1] == 0 and sh[slen - 1] == 0:
                slen -= 1
            if slen == 0:
                break
            ml, mh = poly_mul_dec_v2(sl[:slen], sh[:slen], P2l, P2h, Rb - m)
            cl = [0] * Rb
            ch = [0] * Rb
            am_iv = rat_to_dec_iv_v2(alpha_pairs[m])
            mx = 0
            for idx in range(len(ml)):
                v0, v1 = ml[idx], mh[idx]
                cl[m + idx] = v0
                ch[m + idx] = v1
                if v0 != 0 or v1 != 0:
                    ti = d_mul_v2(am_iv, (v0, v1))
                    ql[m + idx] += ti[0]
                    qh[m + idx] += ti[1]
                    ab = max(-v0, v1)
                    if ab > mx:
                        mx = ab
            if mx == 0:
                break

    # Cauchy circle cover via octant-reduced sin/cos
    MP = (0, 1)
    rp = (1, 1)
    for k in range(max_k + 1):
        if P[k][0] != 0:
            MP = rat_add_v2(MP, rat_mul_v2(rat_abs_v2(P[k]), rp))
        rp = rat_mul_v2(rp, Rrad)

    f_terms = []
    Lf = (0, 1)
    rp = Rrad
    for j, dj in enumerate(P2_full):
        deg = j + 1
        if dj[0] != 0:
            vr = rat_mul_v2(dj, rp)
            Lf = rat_add_v2(Lf, rat_mul_v2(rat_abs_v2(vr), (deg, 1)))
            f_terms.append((deg, rat_to_dec_iv_v2(vr)))
        rp = rat_mul_v2(rp, Rrad)
    Lf_hi = rat_to_dec_iv_v2(Lf)[1]

    def eval_f_v2(th_dec):
        s1, c1 = sincos_octant_v2(th_dec, pi_iv)
        md = f_terms[-1][0] if f_terms else 0
        ck = [None] * (md + 1)
        sk = [None] * (md + 1)
        ck[0] = (DEC_SCALE, DEC_SCALE); sk[0] = (0, 0)
        if md >= 1:
            ck[1] = c1; sk[1] = s1
        for k in range(2, md + 1):
            c_v = d_sub_v2(d_mul_v2(ck[k - 1], c1), d_mul_v2(sk[k - 1], s1))
            s_v = d_add_v2(d_mul_v2(sk[k - 1], c1), d_mul_v2(ck[k - 1], s1))
            ck[k] = (max(-DEC_SCALE, c_v[0]), min(DEC_SCALE, c_v[1]))
            sk[k] = (max(-DEC_SCALE, s_v[0]), min(DEC_SCALE, s_v[1]))
        ra, ia = (0, 0), (0, 0)
        for deg, civ in f_terms:
            ra = d_add_v2(ra, d_mul_v2(civ, ck[deg]))
            ia = d_add_v2(ia, d_mul_v2(civ, sk[deg]))
        return ra, ia

    N0 = 64
    stk = []
    for i in range(N0):
        stk.append(((pi_iv[1] * i) // N0, cdiv_v2(pi_iv[1] * (i + 1), N0), 0))
    d_min = DEC_SCALE * 10
    boxes = 0
    while stk:
        tl, tr, dp = stk.pop()
        tm = (tl + tr) // 2
        h = cdiv_v2(tr - tl, 2) + 1
        riv, iiv = eval_f_v2(tm)
        dm = seg_dist_lo_v2(riv, iiv)
        pad = cdiv_v2(Lf_hi * h, DEC_SCALE)
        db = dm - pad
        if (db <= 0 or (pad * 5 > dm and dm < d_min)) and dp < 16:
            stk.append((tl, tm, dp + 1))
            stk.append((tm, tr, dp + 1))
        else:
            require_v2(db > 0, f"V2 Cauchy failed for {br.get('name')}")
            if db < d_min:
                d_min = db
            boxes += 1

    sq_d = dec_sqrt_lo_v2(d_min)
    require_v2(sq_d > 0, "sq_d == 0")
    den_r = rat_mul_v2((4, 1), rat_mul_v2(rat_pow_v2(Rrad, Rb - 1), rat_sub_v2(Rrad, (1, 1))))
    rf = rat_div_v2(MP, den_r)
    t_hi = cdiv_v2(pi_iv[1] * rf[0] * DEC_SCALE, rf[1] * sq_d)
    return ql, qh, Rb, t_hi, boxes


# ---------------------------------------------------------------------------
# Family 2: DMono
# ---------------------------------------------------------------------------

def check_dmono_v2(br, R_glob, alpha_pairs, pi_hi):
    k = int(br["k"])
    sgn = int(br["sign"])
    require_v2(k >= 1 and sgn in (-1, 1), "Invalid DMono k/sign")
    a = parse_rat_pair_v2(br["a"])
    require_v2(0 < a[0] < a[1], "DMono a not in (0, 1)")
    q_ivs = [(0, 0)] * R_glob
    m = 0
    ap = a
    a2 = rat_mul_v2(a, a)
    step = 2 * k + 1
    while True:
        idx = k + step * m
        if idx >= R_glob:
            break
        val = rat_mul_v2(alpha_pairs[m], ap)
        if sgn < 0:
            val = (-val[0], val[1])
        q_ivs[idx] = rat_to_dec_iv_v2(val)
        ap = rat_mul_v2(ap, a2)
        m += 1
    tr = rat_div_v2(rat_mul_v2(alpha_pairs[m], ap), rat_mul_v2((4, 1), rat_sub_v2((1, 1), a2)))
    t_hi = cdiv_v2(pi_hi * tr[0], tr[1])
    return q_ivs, t_hi


# ---------------------------------------------------------------------------
# Family 3: SmoothZeroQuad (Scalar |F|^2 <= 1 Taylor + Vandermonde tail)
# ---------------------------------------------------------------------------

def psi_poly_v2(lam_r, p):
    cur = [([(1, 1)], 2, 0)]
    for _ in range(p):
        nxt = {}
        for poly, dk, dj in cur:
            p1 = [(0, 1)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                p1[i + 1] = rat_add_v2(p1[i + 1], c)
                p1[i] = rat_add_v2(p1[i], rat_mul_v2(c, (dk, 1)))
            k1 = (dk + 1, dj)
            if k1 in nxt:
                ex = nxt[k1]
                L = max(len(ex), len(p1))
                mg = [(0, 1)] * L
                for i, c in enumerate(ex): mg[i] = rat_add_v2(mg[i], c)
                for i, c in enumerate(p1): mg[i] = rat_add_v2(mg[i], c)
                nxt[k1] = mg
            else:
                nxt[k1] = p1
            p2 = [(0, 1)] * (len(poly) + 1)
            for i, c in enumerate(poly):
                p2[i + 1] = rat_sub_v2(p2[i + 1], c)
                p2[i] = rat_sub_v2(p2[i], rat_mul_v2(c, (dj, 1)))
            k2 = (dk, dj - 1)
            if k2 in nxt:
                ex = nxt[k2]
                L = max(len(ex), len(p2))
                mg = [(0, 1)] * L
                for i, c in enumerate(ex): mg[i] = rat_add_v2(mg[i], c)
                for i, c in enumerate(p2): mg[i] = rat_add_v2(mg[i], c)
                nxt[k2] = mg
            else:
                nxt[k2] = p2
        cur = [(v, k[0], k[1]) for k, v in nxt.items()]
    tot = [(0, 1)] * (p + 1)
    op = rat_add_v2((1, 1), lam_r)
    for poly, dk, dj in cur:
        fac = rat_mul_v2(rat_pow_v2(op, -dk), rat_pow_v2(lam_r, dj))
        for i, c in enumerate(poly):
            tot[i] = rat_add_v2(tot[i], rat_mul_v2(c, fac))
    return tot


def ncr_v2(n, k):
    if k < 0 or k > n:
        return 0
    if k > n - k:
        k = n - k
    r = 1
    for i in range(1, k + 1):
        r = (r * (n - k + i)) // i
    return r


def fact_v2(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def dec_pow_hi_v2(x_hi, e):
    """Upper bound on (x_hi / DEC_SCALE)^e in DEC_SCALE units."""
    res = DEC_SCALE
    base = x_hi
    while e > 0:
        if e & 1:
            res = cdiv_v2(res * base, DEC_SCALE)
        base = cdiv_v2(base * base, DEC_SCALE)
        e >>= 1
    return res


def vandermonde_tail_dec_v2(r_pair, d, R_start, extra_n1=False):
    """
    Orthogonal Vandermonde rising-binomial closed-form upper bound (in DEC_SCALE units):
      extra_n1=False: sum_{n=R}^inf n^d r^n <= d! * r^R * sum_{j=0}^d C(R+d-1-j, d-j) * (1-r)^{-(j+1)}
      extra_n1=True:  sum_{n=R}^inf (n+1) n^d r^n <= (d+1)! * r^R * sum_{j=0}^{d+1} C(R+d-j, d+1-j) * (1-r)^{-(j+1)}
    """
    m = d + 1 if extra_n1 else d
    r_hi = rat_to_dec_iv_v2(r_pair)[1]
    rR_hi = dec_pow_hi_v2(r_hi, R_start)
    if rR_hi == 0:
        return 1
    inv_1mr_hi = rat_to_dec_iv_v2(rat_div_v2((1, 1), rat_sub_v2((1, 1), r_pair)))[1]
    acc = 0
    inv_p = inv_1mr_hi
    for j in range(m + 1):
        c_bin = ncr_v2(R_start + m - 1 - j, m - j)
        if c_bin > 0:
            acc += c_bin * inv_p
        inv_p = cdiv_v2(inv_p * inv_1mr_hi, DEC_SCALE)
    return cdiv_v2(fact_v2(m) * rR_hi * acc, DEC_SCALE)


def check_szq_disk_scalar_v2(name, tag, lams_r, powers, cr_r, ci_r, tcut_r):
    """
    Orthogonal 2nd-order scalar midpoint-Taylor centered-form proof of S(u) = |H(u)|^2 <= 1 on [0, inf).
    On [uL, uR] with midpoint u0 and half-width h:
      S(u) <= S(u0) + h |S'(u0)| + (h^2 / 2) * sup_{v in [uL, uR]} 2(|H'(v)|^2 + |H(v)||H''(v)|) <= 1.
    """
    min_l = min(lams_r, key=lambda x: rat_to_dec_iv_v2(x)[0])
    max_p = max(powers)
    # tcut * min_l > max_p + 1/2
    prod_t = rat_mul_v2(tcut_r, min_l)
    require_v2(prod_t[0] * 2 > (2 * max_p + 1) * prod_t[1], f"V2 SZQ {name} ({tag}): t_cut not monotone")

    K = len(cr_r)
    cr_iv = [rat_to_dec_iv_v2(c) for c in cr_r]
    ci_iv = [rat_to_dec_iv_v2(c) for c in ci_r]
    c_abs = []
    for i in range(K):
        sq = rat_add_v2(rat_mul_v2(cr_r[i], cr_r[i]), rat_mul_v2(ci_r[i], ci_r[i]))
        c_abs.append(dec_sqrt_hi_v2(rat_to_dec_iv_v2(sq)[1]))

    # 1) Tail region t >= tcut
    tcut_hi = rat_to_dec_iv_v2(tcut_r)[1]
    sq_tcut_hi = dec_sqrt_hi_v2(tcut_hi)
    td = c_abs[0]
    idx = 1
    for lr in lams_r:
        lt = rat_mul_v2(lr, tcut_r)
        eh = exp_neg_recip_v2(lt[0], lt[1])[1]
        tp = sq_tcut_hi
        for p in powers:
            if p > 0:
                tp = cdiv_v2(tp * tcut_hi, DEC_SCALE)
            tm = cdiv_v2(c_abs[idx] * tp, DEC_SCALE)
            td += cdiv_v2(tm * eh, DEC_SCALE)
            idx += 1
    require_v2(td <= DEC_SCALE, f"V2 SZQ {name} ({tag}): tail disk bound failed")

    # 2) Compact interval [0, Ucut] via 2nd-order scalar S(u) = |H(u)|^2 <= 1
    Ucut = isqrt_hi_v2(cdiv_v2(tcut_r[0], tcut_r[1]))
    lam_iv = [rat_to_dec_iv_v2(lr) for lr in lams_r]
    max_k = 2 * max_p + 3

    def eval_mid_v2(u_n, u_d):
        u_r = rat_norm_v2(u_n, u_d)
        u_iv = rat_to_dec_iv_v2(u_r)
        up = [(DEC_SCALE, DEC_SCALE)]
        for _ in range(max_k):
            up.append(d_mul_v2(up[-1], u_iv))
        u2 = rat_mul_v2(u_r, u_r)
        hr, hi_v = cr_iv[0], ci_iv[0]
        dhr, dhi = (0, 0), (0, 0)
        idx = 1
        for a, lr in enumerate(lams_r):
            lu2 = rat_mul_v2(lr, u2)
            ev = exp_neg_recip_v2(lu2[0], lu2[1])
            tl = (2 * lam_iv[a][0], 2 * lam_iv[a][1])
            for p in powers:
                k = 2 * p + 1
                gv = d_mul_v2(up[k], ev)
                t1 = (k * up[k - 1][0], k * up[k - 1][1])
                t2 = d_mul_v2(tl, up[k + 1])
                dgv = d_mul_v2(d_sub_v2(t1, t2), ev)
                hr = d_add_v2(hr, d_mul_v2(cr_iv[idx], gv))
                hi_v = d_add_v2(hi_v, d_mul_v2(ci_iv[idx], gv))
                dhr = d_add_v2(dhr, d_mul_v2(cr_iv[idx], dgv))
                dhi = d_add_v2(dhi, d_mul_v2(ci_iv[idx], dgv))
                idx += 1
        return hr, hi_v, dhr, dhi

    def bound_M0_M1_M2_v2(uL, uR, den):
        uLr = rat_norm_v2(uL, den)
        uRr = rat_norm_v2(uR, den)
        uRh = rat_to_dec_iv_v2(uRr)[1]
        uRp = [DEC_SCALE]
        for _ in range(max_k):
            uRp.append(cdiv_v2(uRp[-1] * uRh, DEC_SCALE))
        uL2 = rat_mul_v2(uLr, uLr)
        M0 = c_abs[0]
        M1 = 0
        M2 = 0
        idx = 1
        for a, lr in enumerate(lams_r):
            luL2 = rat_mul_v2(lr, uL2)
            eh = exp_neg_recip_v2(luL2[0], luL2[1])[1]
            lh = lam_iv[a][1]
            l2h = cdiv_v2(lh * lh, DEC_SCALE)
            for p in powers:
                k = 2 * p + 1
                g0 = cdiv_v2(uRp[k] * eh, DEC_SCALE)
                g1_s = k * uRp[k - 1] + 2 * cdiv_v2(lh * uRp[k + 1], DEC_SCALE)
                g1 = cdiv_v2(g1_s * eh, DEC_SCALE)
                g2_s = (k * (k - 1) * uRp[k - 2] if k >= 2 else 0) + 2 * (2 * k + 1) * cdiv_v2(lh * uRp[k], DEC_SCALE) + 4 * cdiv_v2(l2h * uRp[k + 2], DEC_SCALE)
                g2 = cdiv_v2(g2_s * eh, DEC_SCALE)
                ca = c_abs[idx]
                M0 += cdiv_v2(ca * g0, DEC_SCALE)
                M1 += cdiv_v2(ca * g1, DEC_SCALE)
                M2 += cdiv_v2(ca * g2, DEC_SCALE)
                idx += 1
        return M0, M1, M2

    stk = []
    N0 = 64
    for i in range(N0):
        stk.append((i * Ucut, (i + 1) * Ucut, N0, 0))

    boxes = 0
    while stk:
        uL, uR, den, dp = stk.pop()
        u0n = uL + uR
        u0d = den << 1
        hr_r = rat_norm_v2(uR - uL, u0d)
        h_hi = rat_to_dec_iv_v2(hr_r)[1]
        h2_hi = rat_to_dec_iv_v2(rat_mul_v2(hr_r, hr_r))[1]

        hr, hi_v, dhr, dhi = eval_mid_v2(u0n, u0d)
        # S(u0) = hr^2 + hi^2
        S0_hi = d_add_v2(d_sqr_v2(hr), d_sqr_v2(hi_v))[1]
        # S'(u0) = 2 * (hr * dhr + hi * dhi)
        Sp_iv = d_add_v2(d_mul_v2(hr, dhr), d_mul_v2(hi_v, dhi))
        Sp_abs = 2 * max(-Sp_iv[0], Sp_iv[1])

        # Local upper bounds on |H| and |H'| on box via Mean Value Theorem!
        M0, M1, M2 = bound_M0_M1_M2_v2(uL, uR, den)
        H0_hi = dec_sqrt_hi_v2(S0_hi)
        dH0_sq_hi = d_add_v2(d_sqr_v2(dhr), d_sqr_v2(dhi))[1]
        dH0_hi = dec_sqrt_hi_v2(dH0_sq_hi)
        M1_box = min(M1, dH0_hi + cdiv_v2(h_hi * M2, DEC_SCALE))
        H_box = min(M0, H0_hi + cdiv_v2(h_hi * M1_box, DEC_SCALE))
        # |S''(v)| <= 2 * (M1_box^2 + H_box * M2), so (h^2 / 2) * |S''| <= h^2 * (M1_box^2 + H_box * M2)
        S2_half = cdiv_v2(M1_box * M1_box, DEC_SCALE) + cdiv_v2(H_box * M2, DEC_SCALE)
        S_hi = S0_hi + cdiv_v2(h_hi * Sp_abs, DEC_SCALE) + cdiv_v2(h2_hi * S2_half, DEC_SCALE)

        if S_hi <= DEC_SCALE:
            boxes += 1
        else:
            require_v2(dp < 24, f"V2 SZQ {name} ({tag}) scalar |H|^2 <= 1 failed on [{uL}/{den}, {uR}/{den}]")
            stk.append((uL << 1, u0n, u0d, dp + 1))
            stk.append((u0n, uR << 1, u0d, dp + 1))
    return boxes


def check_szq_v2(br, R_glob, alpha_pairs, pi_iv):
    name = br.get("name", "SZQ")
    lams_r = [parse_rat_pair_v2(x) for x in br["lams"]]
    powers = [int(p) for p in br["powers"]]
    require_v2(len(lams_r) > 0 and all(x[0] > 0 for x in lams_r), f"Bad lams in {name}")
    require_v2(len(powers) > 0 and all(p >= 0 for p in powers), f"Bad powers in {name}")
    K = 1 + len(lams_r) * len(powers)

    cfr = [parse_rat_pair_v2(x) for x in br["cf_re"]]
    cfi = [parse_rat_pair_v2(x) for x in br["cf_im"]]
    cgr = [parse_rat_pair_v2(x) for x in br["cg_re"]]
    cgi = [parse_rat_pair_v2(x) for x in br["cg_im"]]
    require_v2(len(cfr) == K and len(cfi) == K and len(cgr) == K and len(cgi) == K, "SZQ length mismatch")

    # Exact orthogonality Re(c_F0 * conj(c_G0)) == 0
    orth = rat_add_v2(rat_mul_v2(cfr[0], cgr[0]), rat_mul_v2(cfi[0], cgi[0]))
    require_v2(orth[0] == 0, f"V2 SZQ {name}: orthogonality violated")

    tcut_r = parse_rat_pair_v2(br["t_cut"])
    bF = check_szq_disk_scalar_v2(name, "F", lams_r, powers, cfr, cfi, tcut_r)
    bG = check_szq_disk_scalar_v2(name, "G", lams_r, powers, cgr, cgi, tcut_r)

    polys = []
    rs = []
    for lr in lams_r:
        rr = rat_div_v2(lr, rat_add_v2((1, 1), lr))
        rs.append(rr)
        for p in powers:
            polys.append((rr, psi_poly_v2(lr, p)))

    cfr_iv = [rat_to_dec_iv_v2(c) for c in cfr]
    cfi_iv = [rat_to_dec_iv_v2(c) for c in cfi]
    cgr_iv = [rat_to_dec_iv_v2(c) for c in cgr]
    cgi_iv = [rat_to_dec_iv_v2(c) for c in cgi]
    r_ivs = [rat_to_dec_iv_v2(rr) for rr in rs]
    p_ivs = [[rat_to_dec_iv_v2(c) for c in poly] for _, poly in polys]

    q_iv = []
    rn_cur = [(DEC_SCALE, DEC_SCALE) for _ in lams_r]
    npow = len(powers)
    for n in range(R_glob):
        at = rat_div_v2(alpha_pairs[n], (4 * (n + 1), 1))
        vl = (pi_iv[0] * at[0]) // at[1]
        vh = cdiv_v2(pi_iv[1] * at[0], at[1])
        psi0 = (dec_sqrt_lo_v2(vl), dec_sqrt_hi_v2(vh))

        pFr = d_mul_v2(cfr_iv[0], psi0)
        pFi = d_mul_v2(cfi_iv[0], psi0)
        pGr = d_mul_v2(cgr_iv[0], psi0)
        pGi = d_mul_v2(cgi_iv[0], psi0)

        idx = 1
        for a in range(len(lams_r)):
            rna = rn_cur[a]
            for _ in range(npow):
                piv = p_ivs[idx - 1]
                acc = piv[-1]
                for d in range(len(piv) - 2, -1, -1):
                    acc = (acc[0] * n + piv[d][0], acc[1] * n + piv[d][1])
                pj = d_mul_v2(acc, rna)
                pFr = d_add_v2(pFr, d_mul_v2(cfr_iv[idx], pj))
                pFi = d_add_v2(pFi, d_mul_v2(cfi_iv[idx], pj))
                pGr = d_add_v2(pGr, d_mul_v2(cgr_iv[idx], pj))
                pGi = d_add_v2(pGi, d_mul_v2(cgi_iv[idx], pj))
                idx += 1
            rn_cur[a] = d_mul_v2(rna, r_ivs[a])

        pr = d_add_v2(d_mul_v2(pFr, pGr), d_mul_v2(pFi, pGi))
        q_iv.append(((n + 1) * pr[0], (n + 1) * pr[1]))

    # Vandermonde rising-binomial infinite tail (n >= R_glob) in DEC_SCALE units
    atR = rat_mul_v2(alpha_pairs[R_glob], (R_glob + 1, 4))
    c1_sq = cdiv_v2(pi_iv[1] * atR[0], atR[1])
    c1_hi = dec_sqrt_hi_v2(c1_sq)

    def abs_dec_hi(re_r, im_r):
        sq = rat_add_v2(rat_mul_v2(re_r, re_r), rat_mul_v2(im_r, im_r))
        return dec_sqrt_hi_v2(rat_to_dec_iv_v2(sq)[1])

    aF0 = abs_dec_hi(cfr[0], cfi[0])
    aG0 = abs_dec_hi(cgr[0], cgi[0])
    nlam = len(lams_r)
    max_p = max(powers)
    AF = [[0] * (max_p + 1) for _ in range(nlam)]
    AG = [[0] * (max_p + 1) for _ in range(nlam)]
    t_hi = 0

    idx = 1
    for a in range(nlam):
        ra = rs[a]
        for _ in powers:
            _, poly = polys[idx - 1]
            pabs = [rat_to_dec_iv_v2(rat_abs_v2(c))[1] for c in poly]
            aF = abs_dec_hi(cfr[idx], cfi[idx])
            aG = abs_dec_hi(cgr[idx], cgi[idx])
            wc = cdiv_v2(aF0 * aG + aG0 * aF, DEC_SCALE)
            if wc > 0:
                sv = 0
                for d, cd in enumerate(pabs):
                    if cd > 0:
                        sv += cdiv_v2(cd * vandermonde_tail_dec_v2(ra, d, R_glob, extra_n1=False), DEC_SCALE)
                t_hi += cdiv_v2(cdiv_v2(wc * c1_hi, DEC_SCALE) * sv, DEC_SCALE)
            for d, cd in enumerate(pabs):
                AF[a][d] += cdiv_v2(aF * cd, DEC_SCALE)
                AG[a][d] += cdiv_v2(aG * cd, DEC_SCALE)
            idx += 1

    for a in range(nlam):
        if all(x == 0 for x in AF[a]):
            continue
        for b in range(nlam):
            if all(x == 0 for x in AG[b]):
                continue
            rab = rat_mul_v2(rs[a], rs[b])
            # Convolve AF[a] and AG[b] in DEC_SCALE units
            plen = 2 * max_p + 1
            pp = [0] * plen
            for i in range(max_p + 1):
                if AF[a][i] == 0:
                    continue
                for j in range(max_p + 1):
                    if AG[b][j] != 0:
                        pp[i + j] += cdiv_v2(AF[a][i] * AG[b][j], DEC_SCALE)
            for d, cd in enumerate(pp):
                if cd > 0:
                    t_hi += cdiv_v2(cd * vandermonde_tail_dec_v2(rab, d, R_glob, extra_n1=True), DEC_SCALE)

    return q_iv, t_hi, bF + bG


def dec_str_v2(val, digs=15):
    s = "-" if val < 0 else ""
    v = -val if val < 0 else val
    ip = v // DEC_SCALE
    rem = v - ip * DEC_SCALE
    frac = rem // (10 ** (DEC_DIGITS - digs))
    return f"{s}{ip}.{frac:0{digs}d}"


def run_verify_v2(cert_data, verbose=True):
    self_audit_v2()

    R_glob = int(cert_data["R"])
    require_v2(R_glob >= 64, f"R too small: {R_glob}")
    ub_r = parse_rat_pair_v2(cert_data["claimed_ub"])
    require_v2(ub_r[0] > ub_r[1] and ub_r[1] > 0, "Invalid claimed_ub")
    w_den = int(cert_data["weight_den"])
    require_v2(w_den > 0, "weight_den <= 0")
    branches = cert_data["branches"]
    require_v2(isinstance(branches, list) and len(branches) > 0, "Empty branches")

    w_sum = 0
    for br in branches:
        wn = int(br["weight_num"])
        require_v2(wn > 0, "weight_num <= 0")
        w_sum += wn
    require_v2(w_sum == w_den, f"Weight sum {w_sum} != {w_den}")

    pi_iv = stormer_gauss_pi_v2()
    alpha_pairs = build_alpha_pairs_v2(R_glob + 4)

    Qt_iv = [(0, 0)] * R_glob
    Qs_iv = [(0, 0)] * R_glob
    tail_hi = 0
    cnt = {"RealRho": 0, "DMono": 0, "SmoothZeroQuad": 0}
    c_boxes = 0
    s_boxes = 0

    for br in branches:
        kind = br["kind"]
        wn = int(br["weight_num"])
        w_iv = rat_to_dec_iv_v2((wn, w_den))
        if kind == "RealRho":
            cnt["RealRho"] += 1
            ql, qh, Rb, th, nb = check_realrho_v2(br, R_glob, alpha_pairs, pi_iv)
            c_boxes += nb
            for n in range(Rb):
                if ql[n] != 0 or qh[n] != 0:
                    Qt_iv[n] = d_add_v2(Qt_iv[n], d_mul_v2(w_iv, (ql[n], qh[n])))
            tail_hi += cdiv_v2(wn * th, w_den)
        elif kind == "DMono":
            cnt["DMono"] += 1
            qivs, th = check_dmono_v2(br, R_glob, alpha_pairs, pi_iv[1])
            for n in range(R_glob):
                if qivs[n][0] != 0 or qivs[n][1] != 0:
                    Qt_iv[n] = d_add_v2(Qt_iv[n], d_mul_v2(w_iv, qivs[n]))
            tail_hi += cdiv_v2(wn * th, w_den)
        elif kind == "SmoothZeroQuad":
            cnt["SmoothZeroQuad"] += 1
            qivs, th, nb = check_szq_v2(br, R_glob, alpha_pairs, pi_iv)
            s_boxes += nb
            for n in range(R_glob):
                Qs_iv[n] = d_add_v2(Qs_iv[n], d_mul_v2(w_iv, qivs[n]))
            tail_hi += cdiv_v2(wn * th, w_den)
        else:
            raise ValueError(f"Unknown kind: {kind!r}")

    pi4 = (pi_iv[0] // 4, cdiv_v2(pi_iv[1], 4))
    Q_lo = [0] * R_glob
    Q_hi = [0] * R_glob
    for n in range(R_glob):
        tm = d_add_v2(d_mul_v2(pi4, Qt_iv[n]), Qs_iv[n])
        Q_lo[n] = tm[0]
        Q_hi[n] = tm[1]

    Q0_lo = Q_lo[0]
    rem_hi = 0
    for n in range(1, R_glob):
        rem_hi += max(-Q_lo[n], Q_hi[n])

    M_lo = Q0_lo - rem_hi - tail_hi
    require_v2(M_lo > 0, "M_lo <= 0")
    lhs = M_lo * ub_r[0]
    rhs = DEC_SCALE * ub_r[1]
    require_v2(lhs > rhs, f"V2 failed to certify {ub_r[0]}/{ub_r[1]}")

    inv_M_hi = cdiv_v2(DEC_SCALE * DEC_SCALE, M_lo)
    out = {
        "status": "CERTIFIED_V2",
        "R": R_glob,
        "branches": cnt,
        "cauchy_boxes": c_boxes,
        "szq_boxes": s_boxes,
        "Q0_lo": dec_str_v2(Q0_lo, 15),
        "rem_hi": dec_str_v2(rem_hi, 15),
        "tail_hi": dec_str_v2(tail_hi, 15),
        "M_lo": dec_str_v2(M_lo, 15),
        "inv_M_hi": dec_str_v2(inv_M_hi, 15),
        "claimed_ub": f"{ub_r[0]}/{ub_r[1]}",
    }
    if verbose:
        print("V2 AST zero-float & zero-fractions self-audit: PASS (0 violations)")
        print(f"Branches: {cnt} (Cauchy boxes={c_boxes}, SZQ scalar |H|^2 boxes={s_boxes})")
        print(f"Q0_lo    = {out['Q0_lo']}")
        print(f"rem_hi   = {out['rem_hi']}")
        print(f"tail_hi  = {out['tail_hi']}")
        print(f"M_lo     = {out['M_lo']}")
        print(f"1/M_lo  <= {out['inv_M_hi']}")
        print(f"CERTIFIED_V2: K_G^C < {out['claimed_ub']}")
    return out


def main():
    if len(sys.argv) < 2:
        p = pathlib.Path(__file__).resolve().parent.joinpath("certificates", "c10b_record.json")
    else:
        p = pathlib.Path(sys.argv[1])
    run_verify_v2(json.loads(p.read_text(encoding="utf-8")), verbose=True)


if __name__ == "__main__":
    main()
