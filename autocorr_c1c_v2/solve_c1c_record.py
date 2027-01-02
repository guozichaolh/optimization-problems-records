#!/usr/bin/env python3
"""
Optimizer for C_1c (Barnard-Steinerberger Autocorrelation Constant Upper Bound, v2).
Targets m = 821477/2000000 = 0.4107385, strictly beating live SOTA [Kin2027-1c]
410739/1000000 = 0.410739* and [Guo2027-1c] 20537/50000 = 0.410740*.

Upgrades over [Guo2027-1c]:
  1) Exact LP-optimized degree-28 positive-Fourier nonnegative cosine kernel P with
     reduced curvature budget B <= 30 (cutting tail lambda by ~18%) and extended
     mid-range window z_mid = 0.245 (p_mid = 0.125), slashing inv_phi_mid.
  2) Quarter-thousandth monotone radius ladder r = r_4k / 4000 in [0.01200, 0.03200]
     with automatic per-band optimal (lam, h, s) and doubled-circle coverage extended
     from g = 0.132 up to g = 0.148.
  3) Exact far-doubling dispersion denominator phi_far_dbl = 1 - cos(w*(L_lo - 1 - 2*R_short))
     (replacing the crude 1/2 lower bound on |z| > L - 1 - 2*R_short) and sharpened
     annulus outer cutoff 0.3983 - r (using L_lo - 0.3983 > 1).
  4) Higher-degree (up to deg 54) exact signed trigonometric minorants via HiGHS LP
     with cutting-plane refinement.
"""
import json
import math
import pathlib
import sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog, minimize_scalar

W_FR = Fraction(4493409458, 10**9)
W = float(W_FR)
L_VAL = 2.0 * math.pi / W
D = 10**12
SCALE = 10**10
BARRIER_CAP = 1.05163


def moment_j(j, m):
    return 1.0 - 2.0 * m + 2.0 * m * math.sin(W * j) / (W * j)


def build_kernel_exact(m, deg=28, B_max=29.95, z_near=0.11, p_near=0.55, z_mid=0.245, p_mid=0.125):
    thetas = np.linspace(0.0, math.pi, 4001)
    jj = np.arange(deg + 1, dtype=np.float64)
    C_mat = np.cos(thetas[:, None] * jj[None, :])
    mj = np.array([1.0, 0.0] + [math.sqrt(max(0.0, moment_j(j, m))) for j in range(2, deg + 1)])
    b_row = ((jj * W) ** 2) / 2.0
    th1 = np.linspace(0.0, W * z_near, 80)
    th2 = np.linspace(0.0, W * z_mid, 140)
    C1 = np.cos(th1[:, None] * jj[None, :])
    C2 = np.cos(th2[:, None] * jj[None, :])
    A_ub = np.vstack([-C_mat, b_row[None, :], -C1, -C2])
    b_ub = np.concatenate([
        np.full(len(thetas), -2e-5),
        [B_max],
        np.full(len(th1), -p_near - 0.005),
        np.full(len(th2), -p_mid - 0.005),
    ])
    res = linprog(
        mj, A_ub=A_ub, b_ub=b_ub,
        A_eq=np.ones((1, deg + 1)), b_eq=[1.0],
        bounds=[(0.0, None)] * (deg + 1), method="highs",
    )
    if not res.success:
        raise RuntimeError(res.message)
    P_DEN = 10**7
    P_int = [int(round(v * P_DEN)) for v in res.x]
    P_int[0] = P_DEN - sum(P_int[1:])
    P_fl = np.array(P_int, dtype=np.float64) / P_DEN
    B_val = float(b_row @ P_fl)
    u_val = float(mj @ P_fl)
    min_P = float(np.min(C_mat @ P_fl))
    min_1 = float(np.min(C1 @ P_fl))
    min_2 = float(np.min(C2 @ P_fl))
    if not (B_val < 30.0 and min_P > 1e-5 and min_1 > p_near and min_2 > p_mid):
        raise RuntimeError(f"Kernel check failed: B={B_val}, min_P={min_P}, min_1={min_1}, min_2={min_2}")
    return P_int, P_DEN, u_val, float(P_fl[1]), B_val, min_P


def d_arc_4k_for(r_4k):
    # r = r_4k / 4000. d(r) = (1208 + r_4k) / 4000 = 0.302 + r
    return 1208 + r_4k


def ranges(kind, r_4k):
    r = r_4k / 4000.0
    k = (W * r) ** 2 / 2.0
    t0 = int(np.floor(np.sqrt(k / (2.0 - k)) * D))
    if kind == "arc":
        d_arc = d_arc_4k_for(r_4k) / 4000.0
        cut = int(np.ceil(np.tan(d_arc * W / 2.0) * D)) + 1
        return [(0, t0, 0), (t0, cut, 0), (cut, None, 1)]
    lo = int(np.ceil(np.tan(W * r) * D)) + 1
    hi = int(np.floor(np.tan((0.3983 - r) * W / 2.0) * D)) - 1
    return [(0, t0, 0), (t0, lo, 0), (lo, hi, 2), (hi, None, 0)]


def design_minorant(kind, r_4k, a, n, m_val, cost1=0.002, phases=16):
    r = r_4k / 4000.0
    k = (W * r) ** 2 / 2.0
    Mj = np.array([math.sqrt(max(0.0, moment_j(j, m_val))) for j in range(1, n + 1)])
    Mj[0] = cost1
    zz, yy = [], []
    for x, y, side in ranges(kind, r_4k):
        left = 2.0 * np.arctan(x / D)
        right = np.pi if y is None else 2.0 * np.arctan(y / D)
        grid = np.linspace(left, right, int(180 * (right - left)) + 3)
        if side == 0:
            val = np.zeros_like(grid)
        elif side == 1:
            val = np.ones_like(grid)
        else:
            val = np.cos(W * r) - np.cos(grid - W * r)
        zz.append(grid)
        yy.append(val)
        if kind == "arc":
            zz.append(-grid)
            yy.append(np.zeros_like(grid))
    z = np.concatenate(zz)
    Y = np.concatenate(yy)
    K = np.maximum(0.0, 1.0 - (1.0 - np.cos(z)) / k)
    ii = np.arange(1, n + 1)
    angles = np.array([0.0, np.pi]) if kind == "ann" else np.arange(phases) * 2.0 * np.pi / phases

    worst = 0.0
    for _ in range(8):
        Z = z[:, None] * ii
        C, S = np.cos(Z), np.sin(Z)
        mat = np.vstack([np.cos(t) * C.T + np.sin(t) * S.T for t in angles] + [[-K]])
        opt = linprog(
            Y, A_ub=mat, b_ub=np.r_[np.tile(Mj, len(angles)), -a],
            A_eq=np.ones((1, len(z))), b_eq=[1.0],
            method="highs-ds",
            options={"dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9},
        )
        if not opt.success:
            raise RuntimeError(opt.message)
        raw = opt.ineqlin.marginals
        cc = raw[:-1].reshape((-1, n)).T @ np.exp(1j * angles)
        if kind == "ann":
            cc = cc.real + 0j
        f0 = opt.eqlin.marginals[0]
        h = -raw[-1]

        zn, yn = [], []
        worst = 0.0
        for x, y, side in ranges(kind, r_4k):
            left = 2.0 * np.arctan(x / D)
            right = np.pi if y is None else 2.0 * np.arctan(y / D)
            for sign in ([1, -1] if kind == "arc" else [1]):
                def target(t):
                    if sign == -1 or side == 0:
                        return t * 0.0
                    if side == 1:
                        return t * 0.0 + 1.0
                    return np.cos(W * r) - np.cos(t - W * r)

                def slack(t):
                    phi = sign * np.asarray(t)[..., None] * ii
                    return (
                        target(t) - f0 - h * np.maximum(0.0, 1.0 - (1.0 - np.cos(t)) / k)
                        - np.cos(phi) @ cc.real - np.sin(phi) @ cc.imag
                    )

                grid = np.linspace(left, right, 2001)
                vals = slack(grid)
                for j in 1 + np.flatnonzero((vals[1:-1] <= vals[:-2]) & (vals[1:-1] < vals[2:])):
                    res = minimize_scalar(slack, method="bounded", bounds=(grid[j - 1], grid[j + 1]), options={"xatol": 1e-14})
                    if res.fun < -2e-10:
                        zn.append(sign * res.x)
                        yn.append(target(res.x))
                        worst = min(worst, res.fun)
        if not zn or worst > -2e-9:
            break
        z = np.r_[z, zn]
        Y = np.r_[Y, yn]
        K = np.maximum(0.0, 1.0 - (1.0 - np.cos(z)) / k)

    pad = max(3e-7, -worst + 3e-7)
    row = {
        "kind": kind,
        "r_4k": r_4k,
        "knots": [q[1] for q in ranges(kind, r_4k)[:-1]],
        "h": int(round(h * SCALE)),
        "cos": [int(round((f0 - pad) * SCALE))] + [int(round(t * SCALE)) for t in cc.real],
        "sin": [int(round(t * SCALE)) for t in cc.imag] if kind == "arc" else [],
    }
    if kind == "arc":
        row["d_4k"] = d_arc_4k_for(r_4k)
    return row


def find_lam_h_s(r_4k, g_lo_1k, g_hi_1k, dbl, m_val, u_val, U_val, B_int, delta_val, z_near=0.11, p_near=0.55, z_mid=0.245, p_mid=0.125):
    r = r_4k / 4000.0
    g_lo = g_lo_1k / 1000.0
    g_hi = g_hi_1k / 1000.0
    a0 = u_val - g_hi
    E = 4.0 * m_val * r / 3.0
    R_short = math.sqrt(r * r * (1.0 + g_hi / (a0 * (1.0 - B_int * r * r)))) + 1e-6
    phi_far_dbl = 1.0 - math.cos(W * (L_VAL - 1.0 - 2.0 * R_short)) - 1e-5
    inv_far_dbl = 1.0 / phi_far_dbl
    # find min s_4k with strict safety margin
    s_4k = None
    for sc in range(int(math.ceil(R_short * 4000)) + 2, 260):
        s = sc / 4000.0
        phi_s = 1.0 - math.cos(W * (s - R_short)) - 1e-5
        if phi_s <= 0:
            continue
        if dbl:
            if E * BARRIER_CAP + delta_val / phi_s <= a0 * a0 * p_near * 0.995:
                s_4k = sc
                break
        else:
            if delta_val / phi_s <= (E + delta_val * inv_far_dbl) * 0.995:
                s_4k = sc
                break
    if s_4k is None:
        raise RuntimeError(f"No s_4k for r_4k={r_4k} g=[{g_lo_1k},{g_hi_1k}] dbl={dbl}")
    s = s_4k / 4000.0
    lam_lo = int(math.ceil(4 * B_int * r * r * 10000)) + 2
    h_cands = list(range(r_4k, s_4k + 1))
    def check_lam(lam_10k):
        lam = lam_10k / 10000.0
        beta = B_int / lam
        if beta > 1.0 / (4 * r * r):
            return None
        for h_4k in h_cands:
            h = h_4k / 4000.0
            if 2.0 * (1.0 - beta * h * h) * (1.0 - B_int * (r + 0.5 * h) ** 2) < 1.0005:
                continue
            if h < 2.0 * r:
                c_mid = 2.0 - (h * h) / (2.0 * r * r)
                if c_mid * (1.0 - 4.0 * B_int * r * r) < 1.0005:
                    continue
                if c_mid * 0.5 * U_val > (a0 + lam * g_lo) * (1.0 - 4.0 * B_int * r * r) * 0.9995:
                    continue
            if h < s:
                if U_val > (a0 * (2.0 - B_int * s * s) + lam * g_lo * (1.0 - B_int * s * s)) * (1.0 - B_int * (r + 0.5 * s) ** 2) * 0.9995:
                    continue
            return (lam_10k, h_4k, s_4k)
        return None
    lo, hi = lam_lo, 10000
    ans = None
    while lo <= hi:
        mid = (lo + hi) // 2
        res = check_lam(mid)
        if res is not None:
            ans = res
            hi = mid - 1
        else:
            lo = mid + 1
    if ans is None:
        raise RuntimeError(f"No lam for r_4k={r_4k} g=[{g_lo_1k},{g_hi_1k}] dbl={dbl}")
    return ans


def main():
    m_num = int(sys.argv[1]) if len(sys.argv) > 1 else 821477
    m_den = int(sys.argv[2]) if len(sys.argv) > 2 else 2000000
    m_fr = Fraction(m_num, m_den)
    m_val = float(m_fr)
    B_INT = 30
    P_int, P_DEN, u_val, p1_val, B_val, min_P = build_kernel_exact(
        m_val, deg=28, B_max=29.95, z_near=0.11, p_near=0.55, z_mid=0.245, p_mid=0.125
    )
    delta_val = moment_j(1, m_val)
    delta_fr = Fraction(int(math.ceil(delta_val * 10**8)) + 2, 10**8)
    C_fr = Fraction(int(math.ceil(math.sqrt(float(delta_fr)) * 10**5)) + 1, 10**5)
    u_fr = Fraction(int(math.ceil(u_val * 10**6)) + 1, 10**6)
    p1_fr = Fraction(P_int[1], P_DEN)
    U_fr = Fraction(int(math.ceil(float(u_fr + p1_fr * C_fr) * 10**4)) + 1, 10**4)

    print(f"[KERNEL m={m_fr}={m_val:.7f}] u={float(u_fr):.6f}, p1={float(p1_fr):.6f}, delta={float(delta_fr):.8f}, C={float(C_fr):.5f}, U={float(U_fr):.4f}, B={B_val:.3f}, min_P={min_P:.5f}", flush=True)

    # Quarter-thousandth monotone radius ladder: (r_4k, g_lo_1k, g_hi_1k, dbl)
    BANDS = [
        (128,   0,   4, 1),  # r=32.00ms
        (120,   4,   8, 1),  # r=30.00ms
        (110,   8,  13, 1),  # r=27.50ms
        (100,  13,  19, 1),  # r=25.00ms
        ( 91,  19,  24, 1),  # r=22.75ms
        ( 85,  24,  27, 1),  # r=21.25ms
        ( 80,  27,  32, 1),  # r=20.00ms
        ( 76,  32,  36, 1),  # r=19.00ms
        ( 74,  36,  40, 1),  # r=18.50ms
        ( 73,  40,  42, 1),  # r=18.25ms
        ( 70,  42,  48, 1),  # r=17.50ms
        ( 67,  48,  53, 1),  # r=16.75ms
        ( 64,  53,  60, 1),  # r=16.00ms
        ( 61,  60,  67, 1),  # r=15.25ms
        ( 59,  67,  74, 1),  # r=14.75ms
        ( 57,  74,  82, 1),  # r=14.25ms
        ( 55,  82,  91, 1),  # r=13.75ms
        ( 53,  91, 101, 1),  # r=13.25ms
        ( 51, 101, 113, 1),  # r=12.75ms
        ( 49, 113, 126, 1),  # r=12.25ms
        ( 48, 126, 150, 1),  # r=12.00ms (doubled)
        ( 48, 150, 178, 0),  # r=12.00ms (tail 1)
        ( 48, 178, 189, 0),  # r=12.00ms (tail 2)
        ( 48, 189, 196, 0),  # r=12.00ms (tail 3)
        ( 48, 196, 225, 0),  # r=12.00ms (tail 4)
        ( 48, 225, 271, 0),  # r=12.00ms (tail 5)
    ]

    PLAN = []
    for r_4k, glo, ghi, dbl in BANDS:
        lam_10k, h_4k, s_4k = find_lam_h_s(r_4k, glo, ghi, dbl, m_val, float(u_fr), float(U_fr), B_INT, float(delta_fr))
        PLAN.append([r_4k, glo, ghi, lam_10k, h_4k, s_4k, dbl])
        print(f"  PLAN r={r_4k}/4000 g=[{glo:3d},{ghi:3d}] dbl={dbl}: lam={lam_10k}/10000 h={h_4k}/4000 s={s_4k}/4000", flush=True)

    # Design arc and ann minorants for every doubled r_4k at 2-3 a-points across its g-interval
    rows = []
    seen_dbl_r = {}
    for r_4k, glo, ghi, dbl in BANDS:
        if dbl:
            seen_dbl_r.setdefault(r_4k, []).append((glo, ghi))

    for r_4k, intervals in seen_dbl_r.items():
        g_min = min(x[0] for x in intervals) / 1000.0
        g_max = max(x[1] for x in intervals) / 1000.0
        a_hi = float(u_fr) - g_min
        a_lo = float(u_fr) - g_max
        if g_max - g_min >= 0.015:
            pts = [round(a_hi, 3), round(0.5 * (a_hi + a_lo), 3), round(a_lo, 3)]
        else:
            pts = [round(a_hi, 3), round(a_lo, 3)]
        deg_arc = 28 if r_4k >= 100 else (32 if r_4k >= 76 else 36)
        deg_ann = 46 if r_4k >= 60 else (50 if r_4k >= 50 else 54)
        for a_pt in pts:
            rows.append(design_minorant("arc", r_4k, a_pt, deg_arc, m_val, cost1=0.002))
            rows.append(design_minorant("ann", r_4k, a_pt, deg_ann, m_val, cost1=0.002))
        print(f"  designed arc(deg={deg_arc}) & ann(deg={deg_ann}) for r={r_4k}/4000 at a={pts}", flush=True)

    cert = {
        "schema": "c1c_fejer28_v3",
        "m": [m_fr.numerator, m_fr.denominator],
        "w": [W_FR.numerator, W_FR.denominator],
        "u": [u_fr.numerator, u_fr.denominator],
        "delta": [delta_fr.numerator, delta_fr.denominator],
        "C": [C_fr.numerator, C_fr.denominator],
        "U": [U_fr.numerator, U_fr.denominator],
        "B": B_INT,
        "z_mid": [245, 1000],
        "p_mid": [125, 1000],
        "z_near": [11, 100],
        "p_near": [55, 100],
        "kernel_den": P_DEN,
        "kernel_num": P_int,
        "plan": PLAN,
        "minorants": rows,
    }
    out_p = pathlib.Path(__file__).resolve().parent / "certificates" / "c1c_record_v2.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(cert, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote {out_p} ({len(rows)} minorants, {out_p.stat().st_size} bytes)", flush=True)


if __name__ == "__main__":
    main()
