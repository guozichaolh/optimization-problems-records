#!/usr/bin/env python3
"""
Verifier V2 for Problem 93a (1D Positive Sign Uncertainty Constant C_93 = A_+(1)^2).
Zero-float, zero-ast.Div, zero-assert, fractions/math/decimal/ast/re-BANNED pure Python 3 stdlib verifier.
Algorithmic family V2 (strictly orthogonal to V1):
  - Decimal fixed-point D = 10^40 arithmetic
  - Stormer-Gauss formula pi/4 = 12*atan(1/49) + 32*atan(1/57) - 5*atan(1/239) + 12*atan(1/110443)
  - Pure-integer Newton isqrt and Pascal-triangle binomials (math banned)
  - de Casteljau Bernstein evaluation (value, 1st & 2nd derivatives)
  - Octant-reduced trig + incremental rotation stepping across knots
  - Adaptive 3-way trisection with 3rd-order Taylor enclosures
"""

import concurrent.futures
import hashlib
import json
import os
import sys

D = 10 ** 40


def abort_v2(text):
    sys.stderr.write("[V2 FAIL] " + text + "\n")
    sys.exit(1)


def forbid_flt_v2(tok):
    raise ValueError("Forbidden JSON float: " + tok)


def forbid_cst_v2(tok):
    raise ValueError("Forbidden JSON constant: " + tok)


def isqrt_newton_v2(n):
    if n < 0:
        abort_v2("Negative sqrt input")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            return x
        x = y


def flr_v2(num, den):
    if den <= 0:
        abort_v2("Bad denominator in flr_v2")
    return num // den


def clg_v2(num, den):
    if den <= 0:
        abort_v2("Bad denominator in clg_v2")
    return -((-num) // den)


def prod_iv_v2(al, ah, bl, bh):
    v1 = al * bl
    v2 = al * bh
    v3 = ah * bl
    v4 = ah * bh
    lo = v1
    if v2 < lo:
        lo = v2
    if v3 < lo:
        lo = v3
    if v4 < lo:
        lo = v4
    hi = v1
    if v2 > hi:
        hi = v2
    if v3 > hi:
        hi = v3
    if v4 > hi:
        hi = v4
    return flr_v2(lo, D), clg_v2(hi, D)


def min_quad_v2(g1_abs, g2_lo, h_n, h_d):
    if g2_lo > 0 and g1_abs * h_d <= g2_lo * h_n:
        return -clg_v2(g1_abs * g1_abs, 2 * g2_lo)
    lin = clg_v2(g1_abs * h_n, h_d)
    if g2_lo >= 0:
        qt = flr_v2(g2_lo * h_n * h_n, 2 * h_d * h_d)
    else:
        qt = -clg_v2((-g2_lo) * h_n * h_n, 2 * h_d * h_d)
    return qt - lin


def parse_bundle_v2(filepath):
    with open(filepath, "rb") as fh:
        blob = fh.read()
    digest = hashlib.sha256(blob).hexdigest()
    try:
        obj = json.loads(
            blob.decode("utf-8"),
            parse_float=forbid_flt_v2,
            parse_constant=forbid_cst_v2,
        )
    except Exception as err:
        abort_v2("JSON rejected: " + str(err))
    if not isinstance(obj, dict):
        abort_v2("Top-level must be dict")
    fields = (
        "schema", "L_int", "degree", "gaps_num", "gaps_den",
        "lam_num", "lam_den", "ub_num", "ub_den", "W_tail", "scale_bits", "coef",
    )
    for key in fields:
        if key not in obj:
            abort_v2("Missing field: " + key)
    if obj["schema"] != "c93a_spline_v1":
        abort_v2("Bad schema")
    L_int = obj["L_int"]
    if not isinstance(L_int, int) or isinstance(L_int, bool) or L_int < 4:
        abort_v2("Bad L_int")
    if obj["degree"] != 7 or obj["gaps_den"] != 8:
        abort_v2("Bad degree or gaps_den")
    M = 4 * L_int
    if obj["gaps_num"] != [1, 3, 3, 1] * L_int:
        abort_v2("Bad gaps_num pattern")
    for key in ("lam_num", "lam_den", "ub_num", "ub_den", "W_tail", "scale_bits"):
        val = obj[key]
        if not isinstance(val, int) or isinstance(val, bool) or val <= 0:
            abort_v2("Bad positive int: " + key)
    cfs = obj["coef"]
    if not isinstance(cfs, list) or len(cfs) != 7 * M:
        abort_v2("Bad coef length")
    for c in cfs:
        if not isinstance(c, int) or isinstance(c, bool):
            abort_v2("Non-int coef")
    return obj, digest


def arctan_recip_v2(m, n_terms):
    lo = 0
    hi = 0
    m2 = m * m
    pw = m
    for idx in range(n_terms):
        den = (2 * idx + 1) * pw
        tl = flr_v2(D, den)
        th = clg_v2(D, den)
        if (idx & 1) == 0:
            lo += tl
            hi += th
        else:
            lo -= th
            hi -= tl
        pw *= m2
    rem = clg_v2(D, (2 * n_terms + 1) * pw)
    if (n_terms & 1) == 0:
        hi += rem
    else:
        lo -= rem
    return lo, hi


def stormer_pi_v2():
    a_l, a_h = arctan_recip_v2(49, 16)
    b_l, b_h = arctan_recip_v2(57, 16)
    c_l, c_h = arctan_recip_v2(239, 12)
    d_l, d_h = arctan_recip_v2(110443, 6)
    return (
        48 * a_l + 128 * b_l - 20 * c_h + 48 * d_l,
        48 * a_h + 128 * b_h - 20 * c_l + 48 * d_h,
    )


def trig_octant_v2(xl, xh, qpi_l, qpi_h):
    xm = (xl + xh) >> 1
    qmid = (qpi_l + qpi_h) >> 1
    oct_k = xm // qmid
    rl = xl - oct_k * qpi_h
    rh = xh - oct_k * qpi_l
    while rl < 0:
        oct_k -= 1
        rl = xl - oct_k * qpi_h
        rh = xh - oct_k * qpi_l
    while rl > qpi_h:
        oct_k += 1
        rl = xl - oct_k * qpi_h
        rh = xh - oct_k * qpi_l
    if (oct_k & 1) == 1:
        ul = qpi_l - rh
        uh = qpi_h - rl
        if ul < 0:
            ul = 0
        swap_cs = True
        quad = (oct_k >> 1) & 3
    else:
        ul = rl
        uh = rh
        swap_cs = False
        quad = (oct_k >> 1) & 3
    if uh > qpi_h + (D // 10):
        return -D, D, -D, D
    um = (ul + uh) >> 1
    rad = uh - um
    cl = ch = D
    sl = sh = um
    pl = ph = um
    for n in range(2, 36):
        pl = flr_v2(pl * um, D * n)
        ph = clg_v2(ph * um, D * n)
        r4 = n & 3
        if r4 == 2:
            cl -= ph
            ch -= pl
        elif r4 == 3:
            sl -= ph
            sh -= pl
        elif r4 == 0:
            cl += pl
            ch += ph
        else:
            sl += pl
            sh += ph
    err = ph + 2 + rad
    cl = -D if cl - err < -D else cl - err
    ch = D if ch + err > D else ch + err
    sl = -D if sl - err < -D else sl - err
    sh = D if sh + err > D else sh + err
    if swap_cs:
        cl, ch, sl, sh = sl, sh, cl, ch
    if quad == 0:
        return cl, ch, sl, sh
    if quad == 1:
        return -sh, -sl, cl, ch
    if quad == 2:
        return -ch, -cl, -sh, -sl
    return sl, sh, -ch, -cl


def pascal_table_v2(nmax):
    tbl = [[0] * (nmax + 1) for _ in range(nmax + 1)]
    for n in range(nmax + 1):
        tbl[n][0] = 1
        for k in range(1, n + 1):
            tbl[n][k] = tbl[n - 1][k - 1] + tbl[n - 1][k]
    return tbl


def knot_jumps_exact_v2(L_int, cfs):
    M = 4 * L_int
    gaps = [1, 3, 3, 1] * L_int
    C = cfs + [0]
    P = pascal_table_v2(8)
    D0 = [[0] * 8 for _ in range(8)]
    D1 = [[0] * 8 for _ in range(8)]
    for r in range(1, 8):
        ff = 1
        for t in range(r):
            ff *= (7 - t)
        for i in range(r + 1):
            s0 = -1 if ((r - i) & 1) else 1
            s1 = -1 if (i & 1) else 1
            D0[r][i] = ff * s0 * P[r][i]
            D1[r][7 - i] = ff * s1 * P[r][i]
    J = [[0] * (M + 1) for _ in range(8)]
    for k in range(M):
        gn = gaps[k]
        base = 7 * k
        for r in range(1, 8):
            mult = (24 // gn) ** r
            acc0 = acc1 = 0
            for j in range(8):
                cj = C[base + j]
                acc0 += D0[r][j] * cj
                acc1 += D1[r][j] * cj
            J[r][k] -= acc0 * mult
            J[r][k + 1] += acc1 * mult
    return J


def step_trig_knots_v2(w_d, knots_num, qpi_l, qpi_h):
    d1_l = flr_v2(w_d, 8)
    d1_h = clg_v2(w_d, 8)
    c1_l, c1_h, s1_l, s1_h = trig_octant_v2(d1_l, d1_h, qpi_l, qpi_h)
    d3_l = flr_v2(3 * w_d, 8)
    d3_h = clg_v2(3 * w_d, 8)
    c3_l, c3_h, s3_l, s3_h = trig_octant_v2(d3_l, d3_h, qpi_l, qpi_h)
    n_k = len(knots_num)
    cl = [0] * n_k
    ch = [0] * n_k
    sl = [0] * n_k
    sh = [0] * n_k
    cl[0] = ch[0] = D
    for m in range(1, n_k):
        if knots_num[m] - knots_num[m - 1] == 1:
            dc_l, dc_h, ds_l, ds_h = c1_l, c1_h, s1_l, s1_h
        else:
            dc_l, dc_h, ds_l, ds_h = c3_l, c3_h, s3_l, s3_h
        p1_l, p1_h = prod_iv_v2(cl[m - 1], ch[m - 1], dc_l, dc_h)
        p2_l, p2_h = prod_iv_v2(sl[m - 1], sh[m - 1], ds_l, ds_h)
        nc_l = p1_l - p2_h
        nc_h = p1_h - p2_l
        q1_l, q1_h = prod_iv_v2(sl[m - 1], sh[m - 1], dc_l, dc_h)
        q2_l, q2_h = prod_iv_v2(cl[m - 1], ch[m - 1], ds_l, ds_h)
        ns_l = q1_l + q2_l
        ns_h = q1_h + q2_h
        cl[m] = -D if nc_l < -D else nc_l
        ch[m] = D if nc_h > D else nc_h
        sl[m] = -D if ns_l < -D else ns_l
        sh[m] = D if ns_h > D else ns_h
    return cl, ch, sl, sh


def eval_T_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h):
    cl, ch, sl, sh = step_trig_knots_v2(w_d, knots_num, qpi_l, qpi_h)
    Tl = [0] * 8
    Th = [0] * 8
    Tpl = [0] * 8
    Tph = [0] * 8
    Tppl = [0] * 8
    Tpph = [0] * 8
    for r in range(1, 8):
        al = ah = dl = dh = ddl = ddh = 0
        is_odd = (r & 1) == 1
        for m, vl, vh in J_dec[r]:
            kn = knots_num[m]
            if is_odd:
                pl, ph = prod_iv_v2(vl, vh, cl[m], ch[m])
                al += pl
                ah += ph
                if kn > 0:
                    ql, qh = prod_iv_v2(vl, vh, -sh[m], -sl[m])
                    dl += flr_v2(ql * kn, 8)
                    dh += clg_v2(qh * kn, 8)
                    kn2 = kn * kn
                    ddl += flr_v2(-ph * kn2, 64)
                    ddh += clg_v2(-pl * kn2, 64)
            else:
                if kn > 0:
                    pl, ph = prod_iv_v2(vl, vh, sl[m], sh[m])
                    al += pl
                    ah += ph
                    ql, qh = prod_iv_v2(vl, vh, cl[m], ch[m])
                    dl += flr_v2(ql * kn, 8)
                    dh += clg_v2(qh * kn, 8)
                    kn2 = kn * kn
                    ddl += flr_v2(-ph * kn2, 64)
                    ddh += clg_v2(-pl * kn2, 64)
        Tl[r], Th[r] = al, ah
        Tpl[r], Tph[r] = dl, dh
        Tppl[r], Tpph[r] = ddl, ddh
    return Tl, Th, Tpl, Tph, Tppl, Tpph


def eval_H_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h):
    Tl, Th, Tpl, Tph, Tppl, Tpph = eval_T_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h)
    iw_l = flr_v2(D * D, w_d)
    iw_h = clg_v2(D * D, w_d)
    pw_l = [D]
    pw_h = [D]
    for _ in range(10):
        pl, ph = prod_iv_v2(pw_l[-1], pw_h[-1], iw_l, iw_h)
        pw_l.append(pl)
        pw_h.append(ph)
    Hl = Hh = Hpl = Hph = Hppl = Hpph = 0
    for r in range(1, 8):
        al, ah = prod_iv_v2(Tl[r], Th[r], pw_l[r + 1], pw_h[r + 1])
        Hl += al
        Hh += ah
        bl, bh = prod_iv_v2(Tpl[r], Tph[r], pw_l[r + 1], pw_h[r + 1])
        cl_, ch_ = prod_iv_v2(Tl[r], Th[r], pw_l[r + 2], pw_h[r + 2])
        Hpl += bl - (r + 1) * ch_
        Hph += bh - (r + 1) * cl_
        dl, dh = prod_iv_v2(Tppl[r], Tpph[r], pw_l[r + 1], pw_h[r + 1])
        el, eh = prod_iv_v2(Tpl[r], Tph[r], pw_l[r + 2], pw_h[r + 2])
        fl, fh = prod_iv_v2(Tl[r], Th[r], pw_l[r + 3], pw_h[r + 3])
        Hppl += dl - 2 * (r + 1) * eh + (r + 1) * (r + 2) * fl
        Hpph += dh - 2 * (r + 1) * el + (r + 1) * (r + 2) * fh
    return Hl, Hh, Hpl, Hph, Hppl, Hpph


def eval_W_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h):
    Tl, Th, Tpl, Tph, Tppl, Tpph = eval_T_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h)
    iw_l = flr_v2(D * D, w_d)
    iw_h = clg_v2(D * D, w_d)
    pw_l = [D]
    pw_h = [D]
    for _ in range(9):
        pl, ph = prod_iv_v2(pw_l[-1], pw_h[-1], iw_l, iw_h)
        pw_l.append(pl)
        pw_h.append(ph)
    Wl, Wh = Tl[1], Th[1]
    Wpl, Wph = Tpl[1], Tph[1]
    Wppl, Wpph = Tppl[1], Tpph[1]
    for r in range(2, 8):
        al, ah = prod_iv_v2(Tl[r], Th[r], pw_l[r - 1], pw_h[r - 1])
        Wl += al
        Wh += ah
        bl, bh = prod_iv_v2(Tpl[r], Tph[r], pw_l[r - 1], pw_h[r - 1])
        cl_, ch_ = prod_iv_v2(Tl[r], Th[r], pw_l[r], pw_h[r])
        Wpl += bl - (r - 1) * ch_
        Wph += bh - (r - 1) * cl_
        dl, dh = prod_iv_v2(Tppl[r], Tpph[r], pw_l[r - 1], pw_h[r - 1])
        el, eh = prod_iv_v2(Tpl[r], Tph[r], pw_l[r], pw_h[r])
        fl, fh = prod_iv_v2(Tl[r], Th[r], pw_l[r + 1], pw_h[r + 1])
        Wppl += dl - 2 * (r - 1) * eh + (r - 1) * r * fl
        Wpph += dh - 2 * (r - 1) * el + (r - 1) * r * fh
    return Wl, Wh, Wpl, Wph, Wppl, Wpph


def decasteljau_jet2_v2(ctrl, t_num, t_den):
    u_num = t_den - t_num
    deg = len(ctrl) - 1
    arr = list(ctrl)
    d2_num = 0
    d1_num = 0
    for lvl in range(deg):
        nxt = []
        for j in range(deg - lvl):
            nxt.append(u_num * arr[j] + t_num * arr[j + 1])
        if lvl == deg - 3:
            d2_num = deg * (deg - 1) * (nxt[2] - 2 * nxt[1] + nxt[0])
        elif lvl == deg - 2:
            d1_num = deg * (nxt[1] - nxt[0])
        arr = nxt
    return arr[0], d1_num, d2_num


def task_u_trisect_v2(pkg):
    (k, c_piece, scale_bits, gn, xk_num, knots_num, J_dec,
     lam_num, lam_den, r_l, r_h, qpi_l, qpi_h, M3_d) = pkg
    stack = [(i, i + 1, 9, 0) for i in range(8, -1, -1)]
    cnt = 0
    while stack:
        a, b, den, depth = stack.pop()
        if depth > 16:
            return (False, k, "Max trisect depth in u-piece")
        tm_num = a + b
        tm_den = 2 * den
        v0, v1, v2 = decasteljau_jet2_v2(c_piece, tm_num, tm_den)
        g_l = flr_v2(v0 * D, (tm_den ** 7) << scale_bits)
        gp_l = flr_v2(v1 * 8 * D, gn * (tm_den ** 6) * (1 << scale_bits))
        gp_h = clg_v2(v1 * 8 * D, gn * (tm_den ** 6) * (1 << scale_bits))
        gpp_l = flr_v2(v2 * 64 * D, gn * gn * (tm_den ** 5) * (1 << scale_bits))

        u_num = xk_num * tm_den + gn * tm_num
        u_den = 8 * tm_den
        w_d = flr_v2(lam_num * u_num * D, lam_den * u_den)
        Hl, Hh, Hpl, Hph, Hppl, Hpph = eval_H_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h)
        hp_a = abs(Hpl) if abs(Hpl) >= abs(Hph) else abs(Hph)
        hpp_a = abs(Hppl) if abs(Hppl) >= abs(Hpph) else abs(Hpph)
        Hl -= clg_v2(hp_a, D) + 2
        Hpl -= clg_v2(hpp_a, D) + 2
        Hph += clg_v2(hpp_a, D) + 2
        Hppl -= clg_v2(M3_d, D) + 2

        rHl, _ = prod_iv_v2(r_l, r_h, Hl, Hh)
        Fl = g_l + rHl
        rHpl, rHph = prod_iv_v2(r_l, r_h, Hpl, Hph)
        Fpl = gp_l + flr_v2(rHpl * lam_num, lam_den)
        Fph = gp_h + clg_v2(rHph * lam_num, lam_den)
        Fp_a = abs(Fpl) if abs(Fpl) >= abs(Fph) else abs(Fph)
        rHppl, _ = prod_iv_v2(r_l, r_h, Hppl, Hpph)
        Fppl = gpp_l + flr_v2(rHppl * lam_num * lam_num, lam_den * lam_den)

        h_n = (b - a) * gn
        h_d = 16 * den
        qmin = min_quad_v2(Fp_a, Fppl, h_n, h_d)
        cub = clg_v2(M3_d * (h_n ** 3), 6 * (h_d ** 3))
        if Fl + qmin - cub > 0:
            cnt += 1
        else:
            a3 = 3 * a
            b3 = 3 * b
            d3 = 3 * den
            s = b - a
            stack.append((a3 + 2 * s, b3, d3, depth + 1))
            stack.append((a3 + s, a3 + 2 * s, d3, depth + 1))
            stack.append((a3, a3 + s, d3, depth + 1))
    return (True, k, cnt)


def task_w_trisect_v2(pkg):
    (bid, a0, b0, den0, knots_num, J_dec, qpi_l, qpi_h, norms_d) = pkg
    stack = [(a0, b0, den0, 0)]
    cnt = 0
    while stack:
        a, b, den, depth = stack.pop()
        if depth > 16:
            return (False, bid, "Max trisect depth in w-block")
        mid_n = a + b
        mid_d = 2 * den
        w_d = flr_v2(mid_n * D, mid_d)
        Wl, Wh, Wpl, Wph, Wppl, Wpph = eval_W_jet2_v2(w_d, knots_num, J_dec, qpi_l, qpi_h)
        wmin = a // den
        M3 = norms_d[1][3]
        wp = wmin
        for r in range(2, 8):
            m0, m1, m2, m3 = norms_d[r]
            M3 += clg_v2(m3, wp)
            M3 += clg_v2(3 * (r - 1) * m2, wp * wmin)
            M3 += clg_v2(3 * (r - 1) * r * m1, wp * wmin * wmin)
            M3 += clg_v2((r - 1) * r * (r + 1) * m0, wp * wmin * wmin * wmin)
            wp *= wmin
        wp_a = abs(Wpl) if abs(Wpl) >= abs(Wph) else abs(Wph)
        wpp_a = abs(Wppl) if abs(Wppl) >= abs(Wpph) else abs(Wpph)
        Wl -= clg_v2(wp_a, D) + 2
        Wp_a = wp_a + clg_v2(wpp_a, D) + 2
        Wppl -= clg_v2(M3, D) + 2

        h_n = b - a
        h_d = 2 * den
        qmin = min_quad_v2(Wp_a, Wppl, h_n, h_d)
        cub = clg_v2(M3 * (h_n ** 3), 6 * (h_d ** 3))
        if Wl + qmin - cub > 0:
            cnt += 1
        else:
            a3 = 3 * a
            b3 = 3 * b
            d3 = 3 * den
            s = b - a
            stack.append((a3 + 2 * s, b3, d3, depth + 1))
            stack.append((a3 + s, a3 + 2 * s, d3, depth + 1))
            stack.append((a3, a3 + s, d3, depth + 1))
    return (True, bid, cnt)


def check_tail_period_v2(W_tail, knots_num, J_dec, qpi_l, qpi_h, norms_d, rem4_d):
    end_d = 64 * qpi_h + 16
    W2 = W_tail * W_tail
    M3_t = norms_d[1][3] + clg_v2(norms_d[2][3], W_tail) + clg_v2(norms_d[3][3], W2)
    n0 = 243
    stack = []
    for i in range(n0 - 1, -1, -1):
        al = (end_d * i) // n0
        bl = (end_d * (i + 1)) // n0 + 1
        stack.append((al, bl, 0))
    cnt = 0
    while stack:
        a, b, depth = stack.pop()
        if depth > 14:
            abort_v2("Max trisect depth in periodic tail")
        mid = (a + b) >> 1
        rad = b - mid
        Tl, Th, Tpl, Tph, Tppl, Tpph = eval_T_jet2_v2(mid, knots_num, J_dec, qpi_l, qpi_h)
        ok = True
        for s3 in (-1, 1):
            for s4 in (-1, 1):
                vl = Tl[1] + (flr_v2(Tl[2], W_tail) if s3 > 0 else flr_v2(-Th[2], W_tail)) + (flr_v2(Tl[3], W2) if s4 > 0 else flr_v2(-Th[3], W2))
                dpl = Tpl[1] + (flr_v2(Tpl[2], W_tail) if s3 > 0 else flr_v2(-Tph[2], W_tail)) + (flr_v2(Tpl[3], W2) if s4 > 0 else flr_v2(-Tph[3], W2))
                dph = Tph[1] + (clg_v2(Tph[2], W_tail) if s3 > 0 else clg_v2(-Tpl[2], W_tail)) + (clg_v2(Tph[3], W2) if s4 > 0 else clg_v2(-Tpl[3], W2))
                dppl = Tppl[1] + (flr_v2(Tppl[2], W_tail) if s3 > 0 else flr_v2(-Tpph[2], W_tail)) + (flr_v2(Tppl[3], W2) if s4 > 0 else flr_v2(-Tpph[3], W2))
                dp_a = abs(dpl) if abs(dpl) >= abs(dph) else abs(dph)
                qmin = min_quad_v2(dp_a, dppl, rad, D)
                cub = clg_v2(M3_t * (rad ** 3), 6 * (D ** 3))
                if vl + qmin - cub - rem4_d <= 0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            cnt += 1
        else:
            p1 = a + (b - a) // 3
            p2 = a + (2 * (b - a)) // 3
            stack.append((p2, b, depth + 1))
            stack.append((p1, p2 + 1, depth + 1))
            stack.append((a, p1 + 1, depth + 1))
    return cnt


def main():
    if len(sys.argv) < 2:
        abort_v2("Usage: python3 verify_c93a_v2.py <cert.json> [--serial]")
    cpath = sys.argv[1]
    serial = "--serial" in sys.argv[2:]
    obj, digest = parse_bundle_v2(cpath)

    L_int = obj["L_int"]
    M = 4 * L_int
    gaps = obj["gaps_num"]
    lam_num = obj["lam_num"]
    lam_den = obj["lam_den"]
    ub_num = obj["ub_num"]
    ub_den = obj["ub_den"]
    W_tail = obj["W_tail"]
    scale_bits = obj["scale_bits"]
    cfs = obj["coef"]

    knots_num = [0]
    for gn in gaps:
        knots_num.append(knots_num[-1] + gn)

    J_int = knot_jumps_exact_v2(L_int, cfs)
    for m in range(1, M):
        if (m & 3) != 0:
            if J_int[1][m] != 0 or J_int[2][m] != 0:
                abort_v2("Non-zero J1 or J2 at non-integer knot " + str(m))

    pi_l, pi_h = stormer_pi_v2()
    qpi_l = flr_v2(pi_l, 4)
    qpi_h = clg_v2(pi_h, 4)
    if not (lam_num * D * ub_den < 2 * pi_l * lam_den * ub_num):
        abort_v2("UB check failed")

    r2_l = flr_v2(lam_num * D * D * D, 2 * pi_h * lam_den)
    r2_h = clg_v2(lam_num * D * D * D, 2 * pi_l * lam_den)
    r_l = isqrt_newton_v2(r2_l)
    r_h = isqrt_newton_v2(r2_h) + 1

    C_full = cfs + [0]
    h0_num = 0
    for k in range(M):
        sp = 0
        for j in range(8):
            sp += C_full[7 * k + j]
        h0_num += gaps[k] * sp
    g0_h = clg_v2(cfs[0] * D, 1 << scale_bits)
    h0_l = flr_v2(h0_num * D, 32 << scale_bits)
    h0_h = clg_v2(h0_num * D, 32 << scale_bits)
    _, rH0_h = prod_iv_v2(r_l, r_h, h0_l, h0_h)
    if g0_h + rH0_h >= 0:
        abort_v2("Origin check failed: f(0) >= 0")

    J_dec = [[] for _ in range(8)]
    norms_d = [[0, 0, 0, 0] for _ in range(8)]
    for r in range(1, 8):
        sgn = (1 if (((r - 1) >> 1) & 1) == 0 else -1) if (r & 1) else (1 if ((r >> 1) & 1) == 0 else -1)
        den_r = (3 ** r) << scale_bits
        m0 = m1 = m2 = m3 = 0
        for m in range(M + 1):
            jv = J_int[r][m]
            if jv == 0 or ((r & 1) == 0 and m == 0):
                continue
            num_v = 2 * sgn * jv * D
            vl = flr_v2(num_v, den_r)
            vh = clg_v2(num_v, den_r)
            J_dec[r].append((m, vl, vh))
            va = abs(vl) if abs(vl) >= abs(vh) else abs(vh)
            kn = knots_num[m]
            m0 += va
            m1 += clg_v2(va * kn, 8)
            m2 += clg_v2(va * kn * kn, 64)
            m3 += clg_v2(va * kn * kn * kn, 512)
        norms_d[r] = [m0, m1, m2, m3]

    mh3_n = 0
    for k in range(M):
        mx = 0
        for j in range(8):
            av = abs(C_full[7 * k + j])
            if av > mx:
                mx = av
        xh = knots_num[k + 1]
        mh3_n += 2 * gaps[k] * xh * xh * xh * mx
    M_H3_d = clg_v2(mh3_n * D, 4096 << scale_bits)
    r_lam3_MH3_d = clg_v2(r_h * (lam_num ** 3) * M_H3_d, D * (lam_den ** 3))

    u_pkgs = []
    for k in range(4, M):
        cp = C_full[7 * k:7 * k + 8]
        mx3 = 0
        for j in range(5):
            d3 = abs(cp[j + 3] - 3 * cp[j + 2] + 3 * cp[j + 1] - cp[j])
            if d3 > mx3:
                mx3 = d3
        M_G3 = clg_v2(210 * 512 * mx3 * D, (gaps[k] ** 3) << scale_bits)
        u_pkgs.append((
            k, cp, scale_bits, gaps[k], knots_num[k], knots_num, J_dec,
            lam_num, lam_den, r_l, r_h, qpi_l, qpi_h, M_G3 + r_lam3_MH3_d,
        ))
    u_cnt = 0
    if serial:
        u_out = [task_u_trisect_v2(p) for p in u_pkgs]
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 1)) as ex:
            u_out = list(ex.map(task_u_trisect_v2, u_pkgs))
    for item in u_out:
        if not item[0]:
            abort_v2("Stage 3 fail piece " + str(item[1]) + ": " + str(item[2]))
        u_cnt += item[2]

    w_den = 100
    w_s = (lam_num * L_int * w_den) // lam_den
    w_e = W_tail * w_den
    n_blks = 64
    w_pkgs = []
    for b in range(n_blks):
        an = w_s + ((w_e - w_s) * b) // n_blks
        bn = w_s + ((w_e - w_s) * (b + 1)) // n_blks
        w_pkgs.append((b, an, bn, w_den, knots_num, J_dec, qpi_l, qpi_h, norms_d))
    w_cnt = 0
    if serial:
        w_out = [task_w_trisect_v2(p) for p in w_pkgs]
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 1)) as ex:
            w_out = list(ex.map(task_w_trisect_v2, w_pkgs))
    for item in w_out:
        if not item[0]:
            abort_v2("Stage 4 fail block " + str(item[1]) + ": " + str(item[2]))
        w_cnt += item[2]

    rem4_d = 0
    wp = W_tail ** 3
    for r in range(4, 8):
        rem4_d += clg_v2(norms_d[r][0], wp)
        wp *= W_tail
    t_cnt = check_tail_period_v2(W_tail, knots_num, J_dec, qpi_l, qpi_h, norms_d, rem4_d)

    print(
        "[V2] ALL 5 STAGES PASS: sha256=" + digest[:16]
        + "... L=" + str(L_int)
        + " u_panels=" + str(u_cnt)
        + " w_panels=" + str(w_cnt)
        + " tail_panels=" + str(t_cnt)
        + " C_93<" + str(ub_num) + "/" + str(ub_den)
    )


if __name__ == "__main__":
    main()
