"""
Certificate synthesis script for C_{114} = Pl(Q) (Pleijel constant of the square).

Produces a compact exact rational JSON certificate proving:
  nu(u) < (199/200) * pi * q / j^2,   Pl(Q) <= (199/200) * 4 / j^2 < 68820198 / 100000000 = 0.68820198
for every nonzero real Dirichlet eigenfunction u on Q = (0, 1)^2 with eigenvalue pi^2 q.

All numerical optimization happens here during synthesis; the emitted certificate contains
ONLY exact rational numbers (represented as integer [num, den] pairs) and is verified
independently from scratch by two zero-float pure-stdlib verifiers (v1 and v2).
"""

import json
import math
import os
import time
from fractions import Fraction
import numpy as np
import highspy
from scipy.optimize import minimize


# ============================================================
# Exact rational polynomial arithmetic (1D and 2D)
# ============================================================
def p1_trim(a):
    res = list(a)
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def p1_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i, v in enumerate(a):
        res[i] += v
    for i, v in enumerate(b):
        res[i] += v
    return p1_trim(res)


def p1_sub(a, b):
    return p1_add(a, [-v for v in b])


def p1_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        if va == 0:
            continue
        for j, vb in enumerate(b):
            if vb == 0:
                continue
            res[i + j] += va * vb
    return p1_trim(res)


def p1_scale(a, c):
    if c == 0:
        return [Fraction(0)]
    return p1_trim([v * c for v in a])


def p1_eval(a, x):
    s = Fraction(0)
    for v in reversed(a):
        s = s * x + v
    return s


def p1_div_1mr(a):
    if p1_eval(a, Fraction(1)) != 0:
        raise ValueError(f"p(1) = {p1_eval(a, Fraction(1))} != 0")
    q = []
    s = Fraction(0)
    for v in a[:-1]:
        s += v
        q.append(s)
    if s + a[-1] != 0:
        raise ValueError("Division by (1-r) remainder nonzero")
    return p1_trim(q if q else [Fraction(0)])


def p1_float(a, x):
    s = np.zeros_like(x, dtype=float)
    for v in reversed(a):
        s = s * x + float(v)
    return s


def p2_add(A, B):
    res = dict(A)
    for k, v in B.items():
        nv = res.get(k, Fraction(0)) + v
        if nv == 0:
            res.pop(k, None)
        else:
            res[k] = nv
    return res


def p2_sub(A, B):
    return p2_add(A, {k: -v for k, v in B.items()})


def p2_mul(A, B):
    res = {}
    for (i1, j1), v1 in A.items():
        for (i2, j2), v2 in B.items():
            k = (i1 + i2, j1 + j2)
            res[k] = res.get(k, Fraction(0)) + v1 * v2
    return {k: v for k, v in res.items() if v != 0}


def p2_scale(A, c):
    if c == 0:
        return {}
    return {k: v * c for k, v in A.items()}


def p2_from_1d_r(p):
    return {(i, 0): v for i, v in enumerate(p) if v != 0}


def p2_int_y_0_1(A):
    max_i = max((i for (i, j) in A), default=0)
    res = [Fraction(0)] * (max_i + 1)
    for (i, j), v in A.items():
        res[i] += v / (j + 1)
    return p1_trim(res)


def p2_int_y_to_1(A):
    res = {}
    for (i, j), v in A.items():
        c = v / (j + 1)
        res[(i, 0)] = res.get((i, 0), Fraction(0)) + c
        res[(i, j + 1)] = res.get((i, j + 1), Fraction(0)) - c
    return {k: v for k, v in res.items() if v != 0}


def p2_diff_y(A):
    res = {}
    for (i, j), v in A.items():
        if j >= 1:
            res[(i, j - 1)] = res.get((i, j - 1), Fraction(0)) + v * j
    return {k: v for k, v in res.items() if v != 0}


def p2_eval_float(A, R, Y):
    res = np.zeros_like(R, dtype=float)
    for (i, j), v in A.items():
        res = res + float(v) * (R**i) * (Y**j)
    return res


def frac_to_pair(f):
    f = Fraction(f)
    return [f.numerator, f.denominator]


def p2_to_list(A):
    return [[i, j, v.numerator, v.denominator] for (i, j), v in sorted(A.items()) if v != 0]


def p1_to_list(a):
    return [[v.numerator, v.denominator] for v in a]


def ceil_frac(val, den):
    return Fraction(int(math.ceil(val * den)), den)


def floor_frac(val, den):
    return Fraction(int(math.floor(val * den)), den)


def main():
    t0 = time.time()

    # ============================================================
    # 1. Exact rational parameters
    # ============================================================
    e_target = Fraction(1, 200)          # 1/200 = 0.0050 -> nu < (199/200)*pi*q/j^2
    j_lo = Fraction(240482555, 10**8)    # certified via J_0 alternating series (n=15)
    j_hi = Fraction(240482556, 10**8)    # certified via J_0 alternating series (n=16)
    c_lo = j_lo * j_lo / 4
    c_hi = j_hi * j_hi / 4

    delta = Fraction(59, 100)            # cutoff scale T_i = delta * h(r) * C_i
    theta = Fraction(1, 10)              # gamma = 99/100, beta = 10/11
    gamma = 1 - theta * theta
    beta = 1 / (1 + theta)

    k_lo = 2 * delta / j_hi
    k_hi = 2 * delta / j_lo
    z_lo = j_lo * delta / 2
    z_hi = j_hi * delta / 2

    # Smoothstep h(r) = r^2 * (3 - 2r) and decoupled weight f(r) = r^7 * (1 + (7/2)*(1-r) - (1-r)^2)
    # Wait: check f(r) = r^7 * (1 + 7/2*(1-r) - (1-r)^2) = r^7 * (7/2 - 3/2*r - r^2)
    # Let's check exact coefficients of f(r) in powers of r:
    # 1 + (7/2)(1-r) - (1-r)^2 = 1 + 7/2 - 7/2 r - (1 - 2r + r^2) = 7/2 - 3/2 r - r^2!
    # At r=1: 7/2 - 3/2 - 1 = 1. At r=0: 7/2 > 0.
    # Derivative of f at r=1: f'(1) = 7 - 7/2 = 7/2 = 3.5!
    h_poly = [Fraction(0), Fraction(0), Fraction(3), Fraction(-2)]
    h_over_r_poly = [Fraction(0), Fraction(3), Fraction(-2)]
    f_poly = [Fraction(0)] * 7 + [Fraction(7, 2), Fraction(-3, 2), Fraction(-1)]

    # Verify f(1) = h(1) = 1
    assert p1_eval(h_poly, Fraction(1)) == 1
    assert p1_eval(f_poly, Fraction(1)) == 1

    # ============================================================
    # 2. Synthesize compact low-degree 2D polynomials directly in (r, y):
    #    - X_bar(r, y): upper bound on x(T_i y) = a(T_i y)/A_i
    #    - X_lo(r, y):  simple low-degree lower bound <= X_bar(r, y) for S_N argument
    #    - L_poly(r, y): low-degree lower bound <= B_lo * S_3(B_lo * P_lo * X_lo)
    #    - R2_lo(r, y): lower bound on R(T_i y)^2 / (r C_i^2)
    #    - F_poly(r, y): upper bound on 1 / R2_lo(r, y) with F <= 1
    # ============================================================
    N_grid = 61
    r_1d = np.linspace(0.0, 1.0, N_grid)
    y_1d = np.linspace(0.0, 1.0, N_grid)
    RR, YY = np.meshgrid(r_1d, y_1d, indexing="ij")
    HR = (RR**2) * (3.0 - 2.0 * RR)
    HOV = RR * (3.0 - 2.0 * RR)
    B_lo = float(k_lo) * HR * YY
    P_lo = float(z_lo) * HOV * YY
    P_hi = float(z_hi) * HOV * YY

    def x_arc_exact(b, p):
        x = np.exp(-b)
        for _ in range(14):
            u2 = np.minimum(0.999999, b * p * x)
            u = np.sqrt(u2)
            ratio = np.where(u > 1e-7, np.arcsin(u) / np.where(u > 1e-7, u, 1.0), 1.0 + u2 / 6.0)
            x = np.exp(-b * ratio)
        return x

    X_ex = x_arc_exact(B_lo, P_lo)

    # Fit X_bar(r, y) = 1 - B_lo(r, y) + r^4 * y^2 * sum_{i=0..4, j=0..2} c_{i,j} r^i y^j
    # Wait: factoring out r^2 * y from (1 - X_bar) guarantees X_bar(r, 0) = X_bar(0, y) = 1!
    # Even better: X_bar(r, y) = 1 - B_lo(r, y) + r^4 * y^2 * Q_X(r, y) guarantees:
    #   - X_bar(r, 0) = 1, X_bar(0, y) = 1
    #   - d/dy X_bar(r, 0) = -k_lo * h(r), matching exp(-B_lo) through order y^1!
    #   - Therefore X_bar*(1 + L/2 + L^2/12) - (1 - L/2 + L^2/12) is EXACTLY divisible by r^4 * y^2!!
    # Let's check exact accuracy with Q_X(r, y) of degree (4, 2) (only 15 terms!)!
    # Wait: B_lo = k_lo * r^2 * (3-2r) * y, so B_lo^2 has factor r^4 * y^2,
    # AND B_lo^2 * P_lo has factor r^5 * y^3 (ALSO divisible by r^4 * y^2!!)!
    # So 1 - B_lo + r^4 * y^2 * Q_X(r, y) captures BOTH exp(-B) AND the arcsin term -B^2 P / 6!

    monos_X = [(i, j) for i in range(6) for j in range(4)]  # deg r<=9, y<=5 for X_bar
    r_fl = RR.ravel()
    y_fl = YY.ravel()
    b_fl = B_lo.ravel()
    p_fl = P_lo.ravel()
    x_fl = X_ex.ravel()

    # Exact target: we want X_bar >= X_ex + tiny margin, and as tight as possible!
    # Use HiGHS LP to minimize mean(X_bar - X_ex) s.t. X_bar >= X_ex + 3e-4 * r^4 * y^2 (for Pade safety!)
    lpX = highspy.Highs()
    lpX.setOptionValue("output_flag", False)
    nX = len(monos_X)
    for idx, (i, j) in enumerate(monos_X):
        lpX.addVar(-50.0, 50.0)
        # Minimize integral of X_bar over [0,1]^2 + extra weight on r=1
        lpX.changeColCost(idx, 1.0 / ((i + 5.0) * (j + 3.0)) + 2.0 / (j + 3.0))
    lpX.changeObjectiveSense(highspy.ObjSense.kMinimize)
    for m in range(len(r_fl)):
        rv, yv = r_fl[m], y_fl[m]
        if rv < 1e-9 or yv < 1e-9:
            lb = 0.5 * (float(k_lo)**2) * ((3.0 - 2.0 * rv)**2) + 6e-4
            ub = 50.0
        else:
            fac = (rv**4) * (yv**2)
            lb = (x_fl[m] - (1.0 - b_fl[m])) / fac + 6e-4
            ub = b_fl[m] / fac
            if lb > ub:
                lb = ub
        lpX.addRow(lb, ub, nX, list(range(nX)), [(rv**i) * (yv**j) for (i, j) in monos_X])
    lpX.run()
    cX = lpX.getSolution().col_value
    D_X = 10000
    cX_q = [Fraction(int(round(v * D_X)), D_X) for v in cX]

    B_lo_p = p2_mul(p2_from_1d_r(p1_scale(h_poly, k_lo)), {(0, 1): Fraction(1)})
    P_lo_p = p2_mul(p2_from_1d_r(p1_scale(h_over_r_poly, z_lo)), {(0, 1): Fraction(1)})
    P_hi_p = p2_mul(p2_from_1d_r(p1_scale(h_over_r_poly, z_hi)), {(0, 1): Fraction(1)})

    X_bar_p = p2_sub({(0, 0): Fraction(1)}, B_lo_p)
    for (i, j), cv in zip(monos_X, cX_q):
        if cv != 0:
            X_bar_p = p2_add(X_bar_p, {(i + 4, j + 2): cv})

    # Check X_bar on grid and bump (4, 2) coeff slightly if needed for Pade certification!
    X_bar_g = p2_eval_float(X_bar_p, RR, YY)

    # Fit simple degree-(4, 2) lower bound X_lo(r, y) <= X_bar(r, y) with X_lo(r, 0) = 1:
    # Actually X_lo = 1 - B_lo + c_lo * B_lo^2! Check how tight 1 - B_lo + (1/4)*B_lo^2 is!
    # Wait: X_bar = 1 - B_lo + (1/2) B_lo^2 - (1/6) B_lo^3 - (1/6) B_lo^2 P_lo + ...
    # On our domain, B_lo <= 0.491, P_lo <= 0.80, so (1/2 - 0.491/6 - 0.80/6) = 0.285 > 0.25!
    # Check min of (X_bar - (1 - B_lo + (1/4)*B_lo^2)) / B_lo^2!
    B_lo_sq_p = p2_mul(B_lo_p, B_lo_p)
    X_lo_p = p2_add(p2_sub({(0, 0): Fraction(1)}, B_lo_p), p2_scale(B_lo_sq_p, Fraction(1, 4)))
    X_lo_g = p2_eval_float(X_lo_p, RR, YY)
    mask_ry = (RR > 1e-6) & (YY > 1e-6)
    min_x_diff = float(np.min((X_bar_g[mask_ry] - X_lo_g[mask_ry]) / ((RR[mask_ry]**4) * (YY[mask_ry]**2))))
    print(f"X_lo = 1 - B_lo + (1/4)*B_lo^2: min((X_bar - X_lo)/(r^4 y^2)) = {min_x_diff:+.5f}")
    assert min_x_diff > 0

    # Fit L_poly(r, y) = B_lo(r, y) + r^5 * y^3 * sum c_{i,j} r^i y^j <= B_lo * S_3(B_lo * P_lo * X_lo)!
    # Note: S_3(t) = 1 + t/6 + 3 t^2 / 40 + 5 t^3 / 112 (all positive terms of arcsin(sqrt(t))/sqrt(t)!).
    lam_lo_g = B_lo * P_lo * X_lo_g
    W_exact_g = B_lo * (1.0 + lam_lo_g / 6.0 + 3.0 * (lam_lo_g**2) / 40.0 + 5.0 * (lam_lo_g**3) / 112.0)

    monos_L = [(i, j) for i in range(5) for j in range(3)]  # 15 terms
    lpL = highspy.Highs()
    lpL.setOptionValue("output_flag", False)
    nL = len(monos_L)
    for idx, (i, j) in enumerate(monos_L):
        lpL.addVar(-50.0, 50.0)
        lpL.changeColCost(idx, 1.0 / ((i + 6.0) * (j + 4.0)) + 2.0 / (j + 4.0))
    lpL.changeObjectiveSense(highspy.ObjSense.kMaximize)
    w_fl = W_exact_g.ravel()
    for m in range(len(r_fl)):
        rv, yv = r_fl[m], y_fl[m]
        if rv < 1e-9 or yv < 1e-9:
            ub = (1.0 / 6.0) * (float(k_lo)**2) * float(z_lo) * ((3.0 - 2.0 * rv)**3) - 6e-4
            lb = 0.0
        else:
            fac = (rv**5) * (yv**3)
            ub = (w_fl[m] - b_fl[m]) / fac - 6e-4
            lb = 0.0
        if ub < lb:
            ub = lb
        lpL.addRow(lb, ub, nL, list(range(nL)), [(rv**i) * (yv**j) for (i, j) in monos_L])
    lpL.run()
    cL = lpL.getSolution().col_value
    cL_q = [Fraction(int(round(v * D_X)), D_X) for v in cL]
    L_p = dict(B_lo_p)
    for (i, j), cv in zip(monos_L, cL_q):
        if cv != 0:
            L_p = p2_add(L_p, {(i + 5, j + 3): cv})
    L_g = p2_eval_float(L_p, RR, YY)
    min_WL = float(np.min((W_exact_g[mask_ry] - L_g[mask_ry]) / ((RR[mask_ry]**5) * (YY[mask_ry]**3))))
    if min_WL < 2e-4:
        shift_L = ceil_frac(3e-4 - min_WL, D_X)
        L_p = p2_sub(L_p, {(5, 3): shift_L})
        L_g = p2_eval_float(L_p, RR, YY)
        min_WL = float(np.min((W_exact_g[mask_ry] - L_g[mask_ry]) / ((RR[mask_ry]**5) * (YY[mask_ry]**3))))
    print(f"L_poly: min((B*S_3 - L)/(r^5 y^3)) = {min_WL:+.5f}, max(L) = {float(np.max(L_g)):.5f}")
    assert min_WL > 1e-4

    # Re-fit X_bar directly against Pade lower bound: X_bar >= (1 - L/2 + L^2/12) / (1 + L/2 + L^2/12) + margin!
    X_pade_target = (1.0 - 0.5 * L_g + (L_g**2) / 12.0) / (1.0 + 0.5 * L_g + (L_g**2) / 12.0)
    lpX2 = highspy.Highs()
    lpX2.setOptionValue("output_flag", False)
    for idx, (i, j) in enumerate(monos_X):
        lpX2.addVar(-50.0, 50.0)
        lpX2.changeColCost(idx, 1.0 / ((i + 5.0) * (j + 3.0)) + 2.0 / (j + 3.0))
    lpX2.changeObjectiveSense(highspy.ObjSense.kMinimize)
    xp_fl = X_pade_target.ravel()
    for m in range(len(r_fl)):
        rv, yv = r_fl[m], y_fl[m]
        if rv < 1e-9 or yv < 1e-9:
            lb = 0.5 * (float(k_lo)**2) * ((3.0 - 2.0 * rv)**2) + 5e-4
            ub = 50.0
        else:
            fac = (rv**4) * (yv**2)
            lb = (xp_fl[m] - (1.0 - b_fl[m])) / fac + 4e-4
            ub = b_fl[m] / fac
            if lb > ub:
                lb = ub
        lpX2.addRow(lb, ub, nX, list(range(nX)), [(rv**i) * (yv**j) for (i, j) in monos_X])
    lpX2.run()
    cX2 = lpX2.getSolution().col_value
    cX2_q = [Fraction(int(round(v * D_X)), D_X) for v in cX2]
    X_bar_p = p2_sub({(0, 0): Fraction(1)}, B_lo_p)
    for (i, j), cv in zip(monos_X, cX2_q):
        if cv != 0:
            X_bar_p = p2_add(X_bar_p, {(i + 4, j + 2): cv})
    X_bar_g = p2_eval_float(X_bar_p, RR, YY)
    # Re-verify X_bar >= X_lo!
    min_x_diff2 = float(np.min((X_bar_g[mask_ry] - X_lo_g[mask_ry]) / ((RR[mask_ry]**4) * (YY[mask_ry]**2))))
    assert min_x_diff2 > 0.01

    # Check Pade certificate: Q_pade = X_bar * (1 + L/2 + L^2/12) - (1 - L/2 + L^2/12) >= 0!
    Q_pade_g = X_bar_g * (1.0 + 0.5 * L_g + (L_g**2) / 12.0) - (1.0 - 0.5 * L_g + (L_g**2) / 12.0)
    min_Qp = float(np.min(Q_pade_g[mask_ry] / ((RR[mask_ry]**4) * (YY[mask_ry]**2))))
    print(f"Pade cert: min(Q_pade / (r^4 y^2)) = {min_Qp:+.6f}")
    if min_Qp < 2e-4:
        need = 3e-4 - min_Qp
        bump_x = ceil_frac(need, D_X)
        X_bar_p = p2_add(X_bar_p, {(4, 2): bump_x})
        X_bar_g = p2_eval_float(X_bar_p, RR, YY)
        Q_pade_g = X_bar_g * (1.0 + 0.5 * L_g + (L_g**2) / 12.0) - (1.0 - 0.5 * L_g + (L_g**2) / 12.0)
        min_Qp = float(np.min(Q_pade_g[mask_ry] / ((RR[mask_ry]**4) * (YY[mask_ry]**2))))
        print(f"Pade cert after bump +{bump_x}: min(Q_pade / (r^4 y^2)) = {min_Qp:+.6f}")
    assert min_Qp > 1e-4

    # Exact phi_bar(r, y) = (1/y) int_0^y X_bar(r, s) ds
    phi_bar_p = {(i, j): v / (j + 1) for (i, j), v in X_bar_p.items()}
    A_bar_p = p2_sub({(0, 0): Fraction(1)}, p2_mul(P_hi_p, phi_bar_p))
    A_bar_g = p2_eval_float(A_bar_p, RR, YY)

    r2_end_g = (A_bar_g + P_hi * X_bar_g)**2 / X_bar_g
    r2_true_g = np.where(A_bar_g >= P_hi * X_bar_g, r2_end_g, 4.0 * P_hi * A_bar_g)

    # Fit R2_lo(r, y) = 1 + r^2 * y * sum_{i=0..4, j=0..3} c_{i,j} r^i y^j
    monos_R = [(i, j) for i in range(5) for j in range(4)]
    nR = len(monos_R)
    r2_fl = r2_true_g.ravel()
    lpR = highspy.Highs()
    lpR.setOptionValue("output_flag", False)
    for idx, (i, j) in enumerate(monos_R):
        lpR.addVar(-50.0, 50.0)
        lpR.changeColCost(idx, 1.0 / (j + 2.0) + 0.02 / ((i + 3.0) * (j + 2.0)))
    lpR.changeObjectiveSense(highspy.ObjSense.kMaximize)
    for m in range(len(r_fl)):
        rv, yv = r_fl[m], y_fl[m]
        if rv < 1e-9 or yv < 1e-9:
            ub = float(k_lo) * (3.0 - 2.0 * rv) - 6e-4
            lb = 1e-4
        else:
            fac = (rv**2) * yv
            ub = (r2_fl[m] - 1.0) / fac - 6e-4
            lb = 1e-4
        if ub < lb:
            ub = lb
        lpR.addRow(lb, ub, nR, list(range(nR)), [(rv**i) * (yv**j) for (i, j) in monos_R])
    lpR.run()
    cR = lpR.getSolution().col_value
    cR_q = [Fraction(int(round(v * D_X)), D_X) for v in cR]
    R2_lo_p = {(0, 0): Fraction(1)}
    for (i, j), cv in zip(monos_R, cR_q):
        if cv != 0:
            R2_lo_p[(i + 2, j + 1)] = cv
    R2_lo_g = p2_eval_float(R2_lo_p, RR, YY)
    min_r2_gap = float(np.min((r2_true_g[mask_ry] - R2_lo_g[mask_ry]) / ((RR[mask_ry]**2) * YY[mask_ry])))
    print(f"R2_lo: min((r2_true - R2_lo)/(r^2 y)) = {min_r2_gap:+.5f}, min((R2_lo-1)/(r^2 y)) = {float(np.min((R2_lo_g[mask_ry]-1)/((RR[mask_ry]**2)*YY[mask_ry]))):+.5f}")
    assert min_r2_gap > 1e-4

    # Fit F_poly(r, y) = 1 - r^2 * y * sum_{i=0..4, j=0..3} c_{i,j} r^i y^j
    lpF = highspy.Highs()
    lpF.setOptionValue("output_flag", False)
    for idx, (i, j) in enumerate(monos_R):
        lpF.addVar(-50.0, 50.0)
        lpF.changeColCost(idx, 2.0 / ((j + 2.0) * (j + 3.0)) + 0.01 / ((i + 3.0) * (j + 2.0)))
    lpF.changeObjectiveSense(highspy.ObjSense.kMaximize)
    R2_fl = R2_lo_g.ravel()
    QR_g = sum(float(cv) * (RR**i) * (YY**j) for (i, j), cv in zip(monos_R, cR_q))
    QR_fl = QR_g.ravel()
    for m in range(len(r_fl)):
        rv, yv = r_fl[m], y_fl[m]
        if rv < 1e-9 or yv < 1e-9:
            ub = QR_fl[m] - 6e-4
            lb = 1e-4
        else:
            fac = (rv**2) * yv
            ub = (1.0 - 1.0 / R2_fl[m]) / fac - 6e-4
            lb = 1e-4
        if ub < lb:
            ub = lb
        lpF.addRow(lb, ub, nR, list(range(nR)), [(rv**i) * (yv**j) for (i, j) in monos_R])
    lpF.run()
    cF = lpF.getSolution().col_value
    cF_q = [Fraction(int(round(v * D_X)), D_X) for v in cF]
    F_p = {(0, 0): Fraction(1)}
    for (i, j), cv in zip(monos_R, cF_q):
        if cv != 0:
            F_p[(i + 2, j + 1)] = -cv
    F_g = p2_eval_float(F_p, RR, YY)
    min_FR2 = float(np.min((F_g[mask_ry] * R2_lo_g[mask_ry] - 1.0) / ((RR[mask_ry]**2) * YY[mask_ry])))
    print(f"F_poly: min((F*R2-1)/(r^2 y)) = {min_FR2:+.5f}, min(F) = {float(np.min(F_g)):.5f}")
    assert min_FR2 > 1e-4

    # ============================================================
    # 3. Exact closed-form 1D & 2D polynomials and rational caps
    # ============================================================
    int_R2_p = p2_int_y_0_1(R2_lo_p)
    W_p = {(0, 0): Fraction(1), (0, 1): Fraction(-1)}
    y_p = {(0, 1): Fraction(1)}
    two_WF_p = p2_scale(p2_mul(W_p, F_p), Fraction(2))
    two_yWF_p = p2_mul(y_p, two_WF_p)
    pr_poly = p2_int_y_0_1(two_WF_p)
    br_poly = p2_int_y_0_1(two_yWF_p)
    Dr_p = p2_int_y_to_1(two_yWF_p)
    Pr_p = p2_int_y_to_1(two_WF_p)
    xi_tilde_p = p2_sub(Dr_p, p2_mul(y_p, Pr_p))

    e1_integrand_p = p2_mul(p2_mul({(0, 2): Fraction(1)}, W_p), p2_sub(F_p, {(1, 0): gamma / c_hi}))
    e1_int_poly = p2_int_y_0_1(e1_integrand_p)

    phi_y1_poly = [Fraction(0)] * (max(i for i, j in phi_bar_p) + 1)
    for (i, j), v in phi_bar_p.items():
        phi_y1_poly[i] += v
    phi_y1_poly = p1_trim(phi_y1_poly)

    one_m_zphi_poly = p1_sub([Fraction(1)], p1_mul(p1_scale(h_over_r_poly, z_hi), phi_y1_poly))
    off_rel_poly = p1_scale(p1_mul(p1_mul([Fraction(0), Fraction(1)], int_R2_p), p1_mul(h_poly, one_m_zphi_poly)), 4 * k_lo / (j_hi * j_hi))
    half_m_off_poly = p1_sub([Fraction(1, 2)], off_rel_poly)

    m_poly = p1_scale(p1_mul([Fraction(0), Fraction(1)], p1_mul(f_poly, int_R2_p)), Fraction(2) / (j_hi * j_hi))
    m1 = p1_eval(m_poly, Fraction(1))

    f_over_r = f_poly[1:]
    fh_over_r = p1_mul(f_over_r, h_poly)
    fh2_over_r = p1_mul(fh_over_r, h_poly)

    b1 = p1_eval(br_poly, Fraction(1))
    p1 = p1_eval(pr_poly, Fraction(1))
    one_mr = [Fraction(1), Fraction(-1)]

    P_poly = p1_sub([m1], m_poly)
    P_poly = p1_sub(P_poly, p1_scale(p1_sub([Fraction(1)], f_poly), Fraction(1, 2)))
    P_poly = p1_add(P_poly, p1_mul(half_m_off_poly, p1_mul(f_over_r, one_mr)))
    P_poly = p1_add(P_poly, p1_scale(p1_sub([b1], p1_mul(fh2_over_r, br_poly)), delta * delta / (4 * gamma)))
    P_div = p1_div_1mr(P_poly)

    rs_d = np.linspace(0.0, 1.0, 4001)
    P_div_v = p1_float(P_div, rs_d)
    P1_cap = ceil_frac(max(0.0, float(np.max(P_div_v))) + 1e-4, 10000)
    P2_cap = ceil_frac(max(0.0, float(np.max((1.0 - rs_d) * np.maximum(0.0, P_div_v)**2))) + 2e-5, 100000)
    # q1 >= sqrt(2 * P2_cap * e_target)
    q1_cap = ceil_frac(math.sqrt(2.0 * float(P2_cap) * float(e_target)) + 1e-6, 1000000)
    assert q1_cap * q1_cap >= 2 * P2_cap * e_target

    one_mf_div = p1_div_1mr(p1_sub([Fraction(1)], f_poly))
    L1_poly = p1_add(p1_scale(one_mf_div, Fraction(1, 2)), p1_scale(f_over_r, beta))
    L1_cap = ceil_frac(float(np.max(p1_float(L1_poly, rs_d))) + 1e-4, 10000)

    one_mf_sq_div = p1_mul(one_mf_div, p1_sub([Fraction(1)], f_poly))
    L2v_poly = p1_add(p1_scale(one_mf_sq_div, Fraction(1, 4)),
                      p1_mul(p1_add(p1_scale(p1_sub([Fraction(1)], f_poly), beta), p1_scale(f_poly, beta * beta)), f_over_r))
    L2h_poly = p1_add(p1_scale(one_mf_sq_div, Fraction(1, 4)),
                      p1_mul(p1_scale(p1_sub([Fraction(1)], f_poly), beta / 2), f_over_r))
    L2v_cap = ceil_frac(float(np.max(p1_float(L2v_poly, rs_d))) + 1e-4, 10000)
    L2h_cap = ceil_frac(float(np.max(p1_float(L2h_poly, rs_d))) + 1e-4, 10000)

    fh3_over_r2 = p1_mul(f_poly[2:], p1_mul(h_poly, p1_mul(h_poly, h_poly)))
    E1_poly = p1_scale(p1_mul(fh3_over_r2, e1_int_poly), j_hi * (delta**3) / (4 * gamma))
    E1_cap = ceil_frac(float(np.max(p1_float(E1_poly, rs_d))) + 2e-5, 100000)

    fh4_over_r3 = p1_mul(f_poly[3:], p1_mul(p1_mul(h_poly, h_poly), p1_mul(h_poly, h_poly)))
    drop_2d = p2_scale(p2_mul(p2_from_1d_r(fh4_over_r3), p2_mul({(0, 2): Fraction(1)}, Dr_p)), (delta**4) * c_hi / (4 * gamma))
    drop_cap = ceil_frac(float(np.max(p2_eval_float(drop_2d, RR, YY))) + 2e-5, 100000)

    # Hole loss Y_cap and traceless tau_cap
    f_v = p1_float(f_poly, rs_d)
    h_v = p1_float(h_poly, rs_d)
    rat_v = np.where(rs_d > 1e-9, f_v / np.maximum(h_v, 1e-18), 0.0)
    Y_cap = ceil_frac((3.0 / float(c_lo)) * float(np.max((rat_v**2) * (1.0 - rs_d) / np.maximum(rs_d**5, 1e-18))) + 2e-4, 10000)
    z0_v = np.minimum(1.0, rat_v**2)
    tau_v = 8.0 - 4.0 * z0_v - 4.0 * np.sqrt(np.maximum(0.0, (1.0 - z0_v) * (4.0 - z0_v)))
    tau_cap = ceil_frac(3.0 * float(np.max((tau_v**2) * (1.0 - rs_d) / np.maximum(rs_d**3, 1e-18))) + 2e-4, 10000)

    # Variance V(r) using exact reciprocal midpoint (1/j_lo + 1/j_hi) = (2/j_lo + 2/j_hi)/2!
    inv_j_sum = Fraction(1) / j_lo + Fraction(1) / j_hi
    mu1_mid = p1 * inv_j_sum - delta * b1
    # Clean exact rational mu_star ~ mu1_mid + 0.02
    mu_star = Fraction(int(round((float(mu1_mid) + 0.02) * 10000)), 10000)
    mu_mid_poly = p1_sub(p1_scale(p1_mul(p1_mul(f_poly, h_poly), pr_poly), inv_j_sum),
                         p1_scale(p1_mul(fh2_over_r, br_poly), delta))
    v0_poly = p1_mul(p1_mul(p1_mul(fh_over_r, fh_over_r), [Fraction(0), Fraction(1)]),
                     p1_mul(p1_mul(pr_poly, pr_poly), [Fraction(1), Fraction(-4) / (j_hi * j_hi)]))
    fh2_2d = p2_from_1d_r(fh2_over_r)
    xi_act_p = p2_scale(p2_mul(fh2_2d, xi_tilde_p), delta)
    two_g0_xi_p = p2_scale(
        p2_mul(fh2_2d, p2_add(p2_sub(p2_scale(p2_mul(p2_from_1d_r(pr_poly), y_p), Fraction(2)),
                                     p2_scale(p2_from_1d_r(br_poly), Fraction(2))), xi_tilde_p)),
        delta,
    )
    gap_H_p = p2_sub({(0, 0): 2 * mu_star}, two_g0_xi_p)
    assert float(np.min(p2_eval_float(gap_H_p, RR, YY))) > 0.05
    H_2d = p2_mul(xi_act_p, gap_H_p)
    neg_dH_p = p2_scale(p2_diff_y(H_2d), Fraction(-1))
    one_m_X_p = p2_sub({(0, 0): Fraction(1)}, X_bar_p)
    rec_poly = p2_int_y_0_1(p2_mul(neg_dH_p, one_m_X_p))

    diff_mu = p1_sub(mu_mid_poly, [mu_star])
    V_poly = p1_sub(p1_add(v0_poly, p1_mul(diff_mu, diff_mu)), rec_poly)
    V1 = p1_eval(V_poly, Fraction(1))
    V_div = p1_div_1mr(p1_sub(V_poly, [V1]))
    Vs_cap = ceil_frac(max(0.0, float(np.max(p1_float(V_div, rs_d)))) + 2e-4, 10000)

    # j-bracket drift on (mu_r - mu_star)^2:
    # |mu_r - mu_mid| <= delta_mu = (1/j_lo - 1/j_hi), |mu_mid - mu_star| <= 1 -> extra <= 2*delta_mu + delta_mu^2
    delta_mu = Fraction(1) / j_lo - Fraction(1) / j_hi
    V_cap = ceil_frac(float(V1 + Vs_cap * e_target + 2 * delta_mu + delta_mu * delta_mu) + 1e-6, 1000000)
    assert V_cap >= V1 + Vs_cap * e_target + 2 * delta_mu + delta_mu * delta_mu

    # ============================================================
    # 4. Optimize AM-GM scales (s1..s5) with k_rho <= 1 and M_star = 100001/100000
    # ============================================================
    M_star = Fraction(100001, 100000)  # universal Hausdorff bound: rho + sigma - 5*mu <= M_star (true max is 1!)
    d_fl, g_fl, e_fl = float(delta), float(gamma), float(e_target)
    L2v_f, L2h_f, V_f, tau_f, Y_f = float(L2v_cap), float(L2h_cap), float(V_cap), float(tau_cap), float(Y_cap)

    def amgm_obj(x):
        s1, s2, s3, s4 = x
        if min(x) <= 1e-4:
            return 1e9
        inv_8ds5 = (L2v_f - L2h_f) / (2.0 * s1) + 1.0 / (4.0 * d_fl * s4)
        if inv_8ds5 <= 1e-9:
            return 1e9
        s5 = 1.0 / (8.0 * d_fl * inv_8ds5)
        lam_rho = 0.5 * s1 + (s4 * s3) / (8.0 * d_fl)
        lam_B = (d_fl / (4.0 * g_fl)) * (0.5 * s2)
        if lam_rho > 2.0 * lam_B:
            return 1e9 + (lam_rho - 2.0 * lam_B) * 1e6
        C_const = (
            (L2h_f * e_fl) / (2.0 * s1)
            + 0.5 * s1
            + (d_fl / (4.0 * g_fl)) * (V_f / (2.0 * s2))
            + (s4 / (4.0 * d_fl)) * (4.0 + tau_f / (2.0 * s3) + s3)
            + e_fl / (8.0 * d_fl * s5)
            + (s5 * Y_f) / (8.0 * d_fl)
        )
        return C_const + (5.0 + float(M_star)) * lam_B

    res_amgm = minimize(amgm_obj, [0.058, 0.215, 0.32, 0.032], method="Nelder-Mead", options={"maxiter": 2000})
    s1_f, s2_f, s3_f, s4_f = res_amgm.x
    # Quantize s1, s2, s3, s4 to denominator 100000, ensuring lam_rho <= 2*lam_B strictly!
    D_S = 100000
    s1 = Fraction(int(round(s1_f * D_S)), D_S)
    s3 = Fraction(int(round(s3_f * D_S)), D_S)
    s4 = Fraction(int(round(s4_f * D_S)), D_S)
    # Require lam_rho <= 2*lam_B <=> (1/2)*s1 + (s3*s4)/(8*delta) <= (delta/(4*gamma))*s2
    lam_rho = s1 / 2 + (s3 * s4) / (8 * delta)
    s2_min = lam_rho * (4 * gamma) / delta
    s2 = Fraction(int(math.ceil(float(max(Fraction(int(round(s2_f * D_S)), D_S), s2_min)) * D_S)), D_S)
    lam_B = (delta / (4 * gamma)) * (s2 / 2)
    assert lam_rho <= 2 * lam_B

    # Choose s5 >= exact equality so e_v coefficient >= 0!
    # Coeff of e_v = (L2v_cap - L2h_cap)/(2*s1) + 1/(4*delta*s4) - 1/(8*delta*s5) >= 0
    # <=> 1/(8*delta*s5) <= (L2v_cap - L2h_cap)/(2*s1) + 1/(4*delta*s4)
    # <=> s5 >= 1 / (8*delta * [ (L2v_cap - L2h_cap)/(2*s1) + 1/(4*delta*s4) ])
    rhs_inv = (L2v_cap - L2h_cap) / (2 * s1) + Fraction(1) / (4 * delta * s4)
    s5_min = Fraction(1) / (8 * delta * rhs_inv)
    s5 = Fraction(int(math.ceil(float(s5_min) * D_S)), D_S)
    ev_coeff = (L2v_cap - L2h_cap) / (2 * s1) + Fraction(1) / (4 * delta * s4) - Fraction(1) / (8 * delta * s5)
    assert ev_coeff >= 0

    # Exact rational T35_cap!
    # Note: since ev_coeff >= 0 and e_v <= e_target, substitute e_v = e_target!
    C_const_ex = (
        (L2h_cap * e_target) / (2 * s1)
        + s1 / 2
        + (delta / (4 * gamma)) * (V_cap / (2 * s2))
        + (s4 / (4 * delta)) * (4 + tau_cap / (2 * s3) + s3)
        + e_target / (8 * delta * s5)
        + (s5 * Y_cap) / (8 * delta)
        + ev_coeff * e_target
    )
    T35_cap = C_const_ex + (5 + M_star) * lam_B

    # Final exact contradiction!
    t1_ex = P1_cap * e_target + q1_cap
    t2_ex = L1_cap * e_target
    t4_ex = E1_cap + drop_cap
    rhs_total = t1_ex + t2_ex + t4_ex + T35_cap
    margin_ex = m1 - rhs_total

    pl_upper_exact = (1 - e_target) * 4 / (j_lo * j_lo)
    pl_certified = Fraction(68820198, 10**8)  # 0.68820198
    assert pl_upper_exact < pl_certified

    print("\n" + "=" * 68)
    print("EXACT RATIONAL CERTIFICATE SUMMARY (C_114a = Pl(Q))")
    print("=" * 68)
    print(f"Target deficit e        = {e_target} ({float(e_target):.6f})")
    print(f"Certified bound Pl(Q)   < {pl_certified} ({float(pl_certified):.8f})")
    print(f"Exact (199/200)*4/j_lo^2= {float(pl_upper_exact):.12f}")
    print(f"m(1)                    = {float(m1):.8f}")
    print(f"RHS total               = {float(rhs_total):.8f}")
    print(f"  Term 1 (P u^2)        = {float(t1_ex):.8f}  (P1={float(P1_cap):.4f}, P2={float(P2_cap):.5f}, q1={float(q1_cap):.6f})")
    print(f"  Term 2 (<L_*>)        = {float(t2_ex):.8f}  (L1={float(L1_cap):.4f})")
    print(f"  Term 4 (E1 + drop)    = {float(t4_ex):.8f}  (E1={float(E1_cap):.5f}, drop={float(drop_cap):.5f})")
    print(f"  Term 3+5 (Hausdorff)  = {float(T35_cap):.8f}")
    print(f"CONTRADICTION MARGIN    = {float(margin_ex):+.8f}  (STRICTLY POSITIVE!)")
    print(f"Caps: V={float(V_cap):.6f} (V1={float(V1):.6f}, Vs={float(Vs_cap):.4f}), L2v={float(L2v_cap):.4f}, L2h={float(L2h_cap):.4f}, tau={float(tau_cap):.4f}, Y={float(Y_cap):.4f}")
    print(f"AM-GM scales: s1={s1}, s2={s2}, s3={s3}, s4={s4}, s5={s5}")
    print(f"lam_rho/(lam_B) - 1     = {float(lam_rho/lam_B - 1):.6f} <= 1 (M_star={M_star})")
    assert margin_ex > 0, f"Margin not positive: {float(margin_ex)}"

    # Save exact rational certificate JSON
    cert = {
        "schema_version": "c114a-pleijel-v1",
        "constant": "C_114a",
        "theorem": {
            "e_deficit": frac_to_pair(e_target),
            "nodal_count_factor": frac_to_pair(1 - e_target),
            "pl_upper_certified": frac_to_pair(pl_certified),
            "j_lo": frac_to_pair(j_lo),
            "j_hi": frac_to_pair(j_hi),
            "j0_series_terms_lo": 15,
            "j0_series_terms_hi": 16,
        },
        "parameters": {
            "delta": frac_to_pair(delta),
            "theta": frac_to_pair(theta),
            "mu_star": frac_to_pair(mu_star),
            "M_star_hausdorff": frac_to_pair(M_star),
            "f_poly_r": p1_to_list(f_poly),
            "h_poly_r": p1_to_list(h_poly),
        },
        "level_set_polynomials": {
            "X_bar_ry": p2_to_list(X_bar_p),
            "X_lo_ry": p2_to_list(X_lo_p),
            "L_ry": p2_to_list(L_p),
            "R2_lo_ry": p2_to_list(R2_lo_p),
            "F_ry": p2_to_list(F_p),
        },
        "rational_caps": {
            "P1_cap": frac_to_pair(P1_cap),
            "P2_cap": frac_to_pair(P2_cap),
            "q1_cap": frac_to_pair(q1_cap),
            "L1_cap": frac_to_pair(L1_cap),
            "L2v_cap": frac_to_pair(L2v_cap),
            "L2h_cap": frac_to_pair(L2h_cap),
            "E1_cap": frac_to_pair(E1_cap),
            "drop_cap": frac_to_pair(drop_cap),
            "Y_cap": frac_to_pair(Y_cap),
            "tau_cap": frac_to_pair(tau_cap),
            "Vs_cap": frac_to_pair(Vs_cap),
            "V_cap": frac_to_pair(V_cap),
        },
        "amgm_scales": {
            "s1": frac_to_pair(s1),
            "s2": frac_to_pair(s2),
            "s3": frac_to_pair(s3),
            "s4": frac_to_pair(s4),
            "s5": frac_to_pair(s5),
        },
    }

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificates")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "cert_c114a_record.json")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cert, fh, indent=2)
        fh.write("\n")
    print(f"\nWrote exact certificate to {out_path} ({os.path.getsize(out_path)} bytes) in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
