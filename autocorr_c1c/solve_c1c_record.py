#!/usr/bin/env python3
"""
Optimizer for C_1c (Barnard-Steinerberger Autocorrelation Constant Upper Bound).
Targets m = 20537/50000 = 0.410740 (beating [Xu2026-1c] 205371/500000 = 0.410742 by -2.0e-6).

Upgrades over [Xu2026-1c]:
  1) Exact LP-optimized degree-24 positive-Fourier nonnegative cosine kernel P (B <= 36),
     slashing u from 0.40324 down to 0.403076 while lifting P(.11) >= 0.65 and P(.216) >= 0.205.
  2) Exact eigen-root frequency w = 4493409458 / 10^9.
  3) Continuous-gamma local envelope lemma (h = gamma*r) + theta-strengthened disjoint check,
     cutting lambda in half on g in [0.08, 0.19].
  4) Tight r-dependent opposite-arc cut d(r) = 0.302 + r (for r <= 0.028) and exact dispersion/
     transfer factors t/q_0 <= V/(Q+V) and rho*(2-rho) <= 1 for excess terms.
  5) Half-thousandth monotone radius ladder r in [0.0125, 0.032] with higher-degree arc & ann
     signed trigonometric minorants via HiGHS LP.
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
D = 10**12
SCALE = 10**10


def moment_j(j, m):
    return 1.0 - 2.0 * m + 2.0 * m * math.sin(W * j) / (W * j)


def build_kernel_exact(m, deg=24, B_max=35.95):
    thetas = np.linspace(0.0, math.pi, 4001)
    jj = np.arange(deg + 1, dtype=np.float64)
    C_mat = np.cos(thetas[:, None] * jj[None, :])
    mj = np.array([1.0, 0.0] + [math.sqrt(max(0.0, moment_j(j, m))) for j in range(2, deg + 1)])
    b_row = ((jj * W) ** 2) / 2.0
    th11 = np.linspace(0.0, W * 0.11, 80)
    th215 = np.linspace(0.0, W * 0.215, 140)
    C11 = np.cos(th11[:, None] * jj[None, :])
    C215 = np.cos(th215[:, None] * jj[None, :])
    A_ub = np.vstack([-C_mat, b_row[None, :], -C11, -C215])
    b_ub = np.concatenate([
        np.full(len(thetas), -2e-5),
        [B_max],
        np.full(len(th11), -0.655),
        np.full(len(th215), -0.210),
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
    min_11 = float(np.min(C11 @ P_fl))
    min_215 = float(np.min(C215 @ P_fl))
    if not (B_val < 36.0 and min_P > 1e-5 and min_11 > 0.65 and min_215 > 0.205):
        raise RuntimeError(f"Kernel check failed: B={B_val}, min_P={min_P}, min_11={min_11}, min_215={min_215}")
    return P_int, P_DEN, u_val, float(P_fl[1]), B_val, min_P


def d_arc_2k_for(r_2k):
    # r = r_2k / 2000. d(r) = (604 + r_2k) / 2000 guarantees L/2 + r - d < L - 1 and d + r + R_short < L - 1
    return 604 + r_2k


def ranges(kind, r_2k):
    r = r_2k / 2000.0
    k = (W * r) ** 2 / 2.0
    t0 = int(np.floor(np.sqrt(k / (2.0 - k)) * D))
    if kind == "arc":
        d_arc = d_arc_2k_for(r_2k) / 2000.0
        cut = int(np.ceil(np.tan(d_arc * W / 2.0) * D)) + 1
        return [(0, t0, 0), (t0, cut, 0), (cut, None, 1)]
    lo = int(np.ceil(np.tan(W * r) * D)) + 1
    hi = int(np.floor(np.tan((0.398 - r) * W / 2.0) * D)) - 1
    return [(0, t0, 0), (t0, lo, 0), (lo, hi, 2), (hi, None, 0)]


def design_minorant(kind, r_2k, a, n, m_val, cost1=0.002, phases=16):
    r = r_2k / 2000.0
    k = (W * r) ** 2 / 2.0
    Mj = np.array([math.sqrt(max(0.0, moment_j(j, m_val))) for j in range(1, n + 1)])
    Mj[0] = cost1
    zz, yy = [], []
    for x, y, side in ranges(kind, r_2k):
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
        for x, y, side in ranges(kind, r_2k):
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
        "r_2k": r_2k,
        "knots": [q[1] for q in ranges(kind, r_2k)[:-1]],
        "h": int(round(h * SCALE)),
        "cos": [int(round((f0 - pad) * SCALE))] + [int(round(t * SCALE)) for t in cc.real],
        "sin": [int(round(t * SCALE)) for t in cc.imag] if kind == "arc" else [],
    }
    if kind == "arc":
        row["d_2k"] = d_arc_2k_for(r_2k)
    return row


def main():
    m_num = int(sys.argv[1]) if len(sys.argv) > 1 else 20537
    m_den = int(sys.argv[2]) if len(sys.argv) > 2 else 50000
    m_fr = Fraction(m_num, m_den)
    m_val = float(m_fr)
    P_int, P_DEN, u_val, p1_val, B_val, min_P = build_kernel_exact(m_val, deg=24, B_max=35.95)
    delta_val = moment_j(1, m_val)
    delta_fr = Fraction(int(math.ceil(delta_val * 10**8)) + 2, 10**8)
    C_fr = Fraction(int(math.ceil(math.sqrt(float(delta_fr)) * 10**5)) + 1, 10**5)
    u_fr = Fraction(int(math.ceil(u_val * 10**6)) + 1, 10**6)
    p1_fr = Fraction(P_int[1], P_DEN)
    U_fr = Fraction(int(math.ceil(float(u_fr + p1_fr * C_fr) * 10**4)) + 1, 10**4)

    print(f"[KERNEL m={m_fr}={m_val:.7f}] u={float(u_fr):.6f}, p1={float(p1_fr):.6f}, delta={float(delta_fr):.8f}, C={float(C_fr):.5f}, U={float(U_fr):.4f}, B={B_val:.3f}, min_P={min_P:.5f}", flush=True)

    # Monotone radius-gap PLAN:
    # Each entry: [r_2k, g_lo_1k, g_hi_1k, lam_10k, h_2k, s_2k, doubled]
    # where r = r_2k/2000, g in [g_lo/1000, g_hi/1000], lam = lam_10k/10000, h = h_2k/2000, s = s_2k/2000
    PLAN = [
        [60,   0,   6, 1300,  60, 110, 1],   # r=30.0ms
        [54,   6,  14, 1050,  54, 110, 1],   # r=27.0ms
        [48,  14,  20,  830,  48, 110, 1],   # r=24.0ms
        [44,  20,  26,  700,  44, 110, 1],   # r=22.0ms
        [40,  26,  32,  580,  40, 110, 1],   # r=20.0ms
        [38,  32,  37,  525,  38, 110, 1],   # r=19.0ms
        [36,  37,  44,  470,  36, 110, 1],   # r=18.0ms
        [34,  44,  51,  420,  34, 110, 1],   # r=17.0ms
        [32,  51,  58,  370,  32, 110, 1],   # r=16.0ms
        [30,  58,  70,  330,  30, 110, 1],   # r=15.0ms
        [28,  70,  82,  290,  28, 110, 1],   # r=14.0ms
        [26,  82, 102,  250,  30, 110, 1],   # r=13.0ms, h=15.0ms
        [25, 102, 132,  230,  32, 110, 1],   # r=12.5ms, h=16.0ms
        [25, 132, 155,  230,  33, 100, 0],   # r=12.5ms, h=16.5ms, s=50ms
        [25, 155, 184,  750,  50, 100, 0],   # r=12.5ms, h=25.0ms, s=50ms
        [25, 184, 195, 1850,  50, 100, 0],   # r=12.5ms, h=25.0ms, s=50ms
        [25, 195, 265, 2200, 106, 106, 0],   # r=12.5ms, h=53.0ms, s=53ms
    ]

    DESIGN_PLAN = [
        ("arc", 60, [0.400, 0.395], 24, 0.002),
        ("arc", 54, [0.396, 0.388], 24, 0.002),
        ("arc", 48, [0.388, 0.382], 28, 0.002),
        ("arc", 44, [0.382, 0.376], 28, 0.002),
        ("arc", 40, [0.376, 0.370], 32, 0.002),
        ("arc", 38, [0.370, 0.365], 32, 0.002),
        ("arc", 36, [0.365, 0.358], 32, 0.002),
        ("arc", 34, [0.358, 0.351], 36, 0.002),
        ("arc", 32, [0.351, 0.344], 36, 0.002),
        ("arc", 30, [0.344, 0.332], 36, 0.002),
        ("arc", 28, [0.332, 0.320], 36, 0.002),
        ("arc", 26, [0.320, 0.300], 36, 0.002),
        ("arc", 25, [0.300, 0.285, 0.270], 36, 0.002),
        ("ann", 60, [0.400, 0.396], 44, 0.002),
        ("ann", 54, [0.396, 0.389], 44, 0.002),
        ("ann", 48, [0.388, 0.382], 44, 0.002),
        ("ann", 44, [0.382, 0.376], 44, 0.002),
        ("ann", 40, [0.376, 0.370], 44, 0.002),
        ("ann", 38, [0.370, 0.365], 44, 0.002),
        ("ann", 36, [0.365, 0.358], 44, 0.002),
        ("ann", 34, [0.358, 0.351], 44, 0.002),
        ("ann", 32, [0.351, 0.344], 44, 0.002),
        ("ann", 30, [0.344, 0.333], 44, 0.002),
        ("ann", 28, [0.332, 0.321], 44, 0.002),
        ("ann", 26, [0.320, 0.310, 0.301], 44, 0.002),
        ("ann", 25, [0.300, 0.290, 0.280, 0.270], 48, 0.002),
    ]

    rows = []
    for kind, r_2k, pts, deg_n, c1 in DESIGN_PLAN:
        for a in pts:
            row = design_minorant(kind, r_2k, a, deg_n, m_val, cost1=c1)
            rows.append(row)
            print(f"  designed {kind} r={r_2k/2:.1f}ms a={a:.3f} deg={deg_n}", flush=True)

    cert = {
        "schema": "c1c_fejer24_v2",
        "m": [m_fr.numerator, m_fr.denominator],
        "w": [W_FR.numerator, W_FR.denominator],
        "u": [u_fr.numerator, u_fr.denominator],
        "delta": [delta_fr.numerator, delta_fr.denominator],
        "C": [C_fr.numerator, C_fr.denominator],
        "U": [U_fr.numerator, U_fr.denominator],
        "B": 36,
        "z_mid": [215, 1000],
        "p_mid": [205, 1000],
        "z_near": [11, 100],
        "p_near": [65, 100],
        "kernel_den": P_DEN,
        "kernel_num": P_int,
        "plan": PLAN,
        "minorants": rows,
    }
    out_p = pathlib.Path(__file__).resolve().parent / "certificates" / "c1c_record.json"
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(cert, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote {out_p} ({len(rows)} minorants, {out_p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
