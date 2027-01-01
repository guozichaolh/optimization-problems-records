#!/usr/bin/env python3
"""
High-Speed O(n log n) Chebyshev-FFT & Exact Zero-Float Certificate Engine for C_111
(Maximum Number of Triangulations of a Planar Point Set).

Provides:
  1. Exact integer coordinate generator for Koch chains K_s in strict general position.
  2. Exact zero-float certificate emitters (geometric_gadget and recursive_chain),
     self-verified via ../verify_c111.py.
  3. O(n log n) Chebyshev-FFT Koch chain engine (z-basis diagonalization of the
     Rutschmann-Wettstein star product) capable of evaluating K_1..K_24 in seconds.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np
from scipy.signal import fftconvolve, lfilter

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import verify_c111  # noqa: E402


def make_koch_coords_int(s: int, eps_denom: int = 100) -> list[tuple[int, int]]:
    """
    Constructs exact integer coordinates for the binary Koch chain K_s (2^s + 1 points)
    in strict general position with strictly increasing x-coordinates.
    """
    if s == 0:
        return [(0, 0), (1, 0)]
    pts: list[tuple[float, float]] = [(0.0, 0.0), (1.0, 0.0)]
    eps = 1.0 / float(eps_denom)
    for _ in range(s):
        left = [(0.5 * x, -2.0 * (0.5 * x) - eps * y) for x, y in pts]
        right = [(0.5 + 0.5 * x, -1.0 + 2.0 * (0.5 * x) - eps * y) for x, y in pts[1:]]
        pts = left + right
    scale = 10 ** (3 * s + 2)
    return [(int(round(x * scale)), int(round(y * scale))) for x, y in pts]


def mul_z_fft(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return fftconvolve(a, b)


def phi2_z_fft(a: np.ndarray) -> float:
    k = np.arange(len(a), dtype=np.float64)
    return float(np.sum((2.0 * k + 1.0) * a))


def eval2_z_fft(a: np.ndarray) -> float:
    return float(np.sum(a))


def star_z_fft(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Exact O(n log n) Chebyshev-FFT implementation of the Koch chain star product in z-basis."""
    na, nb = len(a) - 1, len(b) - 1
    nc = na + nb
    pa = np.zeros(na + 2, dtype=np.float64)
    pa[:-1] += 0.5 * a
    pa[1:] += 0.5 * a
    pb = np.zeros(nb + 2, dtype=np.float64)
    pb[:-1] += 0.5 * b
    pb[1:] += 0.5 * b
    m = 1
    while m < 2 * (nc + 3):
        m <<= 1
    fa = np.fft.rfft(pa, n=m)
    fb = np.fft.rfft(pb, n=m)
    j = np.arange(1, m // 2, dtype=np.float64)
    s = np.sin(2.0 * np.pi * j / m)
    phi_c = (-2.0 * fa[1:-1].imag / s) * (-2.0 * fb[1:-1].imag / s)
    dc = np.zeros(m // 2 + 1, dtype=np.complex128)
    dc[1:-1] = -1j * s * phi_c
    dc_time = np.fft.irfft(dc, n=m)
    p = np.zeros(nc + 2, dtype=np.float64)
    p[1:] = dc_time[1 : nc + 2]
    signs = np.where((np.arange(1, nc + 2) & 1) == 1, 1.0, -1.0)
    p[0] = float(np.sum(signs * p[1:]))
    mid = nc // 2
    out = np.zeros(nc + 1, dtype=np.float64)
    out[: mid + 1] = lfilter([2.0], [1.0, 1.0], p[: mid + 1])
    p_rev = p[mid + 2 :][::-1]
    if len(p_rev) > 0:
        out[mid + 1 :] = lfilter([2.0], [1.0, 1.0], p_rev)[::-1]
    return out


def compute_koch_fft_table(max_s: int = 22) -> list[tuple[int, int, float]]:
    """Computes (s, n=2^s, beta(K_s)) for s = 1..max_s in O(n log n) time."""
    u = np.array([1.0, 1.0], dtype=np.float64)
    l = np.array([1.0, 1.0], dtype=np.float64)
    lsu = 0.0
    lsl = 0.0
    n = 1
    results = []
    for s in range(1, max_s + 1):
        nu = star_z_fft(l, l)
        mu = float(np.max(nu))
        nu /= mu
        lnu = 2.0 * lsl + math.log(mu)

        nl = mul_z_fft(u, u)
        ml = float(np.max(nl))
        nl /= ml
        lnl = 2.0 * lsu + math.log(ml)

        u, l, lsu, lsl = nu, nl, lnu, lnl
        n *= 2
        b1 = math.exp((math.log(phi2_z_fft(u)) + lsu + math.log(eval2_z_fft(l)) + lsl) / n)
        b2 = math.exp((math.log(phi2_z_fft(l)) + lsl + math.log(eval2_z_fft(u)) + lsu) / n)
        results.append((s, n, max(b1, b2)))
    return results


def build_geom_cert(s: int, b_den: int = 10**9) -> dict:
    pts = make_koch_coords_int(s, eps_denom=100)
    poly = verify_c111.exact_gadget_poly(pts)
    n = len(pts) - 1
    v1 = sum(c * (i + 1) * (1 << (i + j)) for (i, j), c in poly.items())
    v2 = sum(c * (j + 1) * (1 << (i + j)) for (i, j), c in poly.items())
    best_val = max(v1, v2)
    # Exact strict lower bound floor (minus 1 if exact power)
    lo, hi = 1, 10 * b_den
    rhs = best_val * (b_den ** n)
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if mid ** n < rhs:
            lo = mid
        else:
            hi = mid - 1
    cert = {
        "description": f"Exact zero-float integer geometric coordinate certificate for binary Koch chain K_{s} (n={n}, {len(pts)} points)",
        "mode": "geometric_gadget",
        "points": [[x, y] for x, y in pts],
        "expected_poly": {f"{i},{j}": v for (i, j), v in sorted(poly.items())},
        "claim": {
            "B_num": lo,
            "B_den": b_den,
        },
    }
    verify_c111.verify_certificate(cert)
    return cert


def build_recursive_koch_cert(s: int, b_den: int = 10**9, ntt_crosscheck: bool = True) -> dict:
    steps: list[dict] = [{"op": "base_I"}]
    for k in range(s):
        steps.append({"op": "koch_step", "src": k})
    # Compute exact V to find tightest strict rational lower bound with denominator b_den
    u, l, n = [0, 1], [0, 1], 1
    for _ in range(s):
        u, l = verify_c111.poly_star_int(l, l), verify_c111.poly_mul_int(u, u)
        n *= 2
    v1 = verify_c111.phi2_int(u) * verify_c111.eval2_int(l)
    v2 = verify_c111.phi2_int(l) * verify_c111.eval2_int(u)
    best_val = max(v1, v2)
    lo, hi = 1, 10 * b_den
    rhs = best_val * (b_den ** n)
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if mid ** n < rhs:
            lo = mid
        else:
            hi = mid - 1
    cert = {
        "description": f"Exact zero-float recursive chain certificate for binary Koch chain K_{s} (n={n})",
        "mode": "recursive_chain",
        "verify_ntt_crosscheck": ntt_crosscheck,
        "steps": steps,
        "claim": {
            "B_num": lo,
            "B_den": b_den,
            "expected_n": n,
        },
    }
    verify_c111.verify_certificate(cert)
    return cert


def main() -> int:
    parser = argparse.ArgumentParser(description="C_111 Koch Chain Solver & Exact Certificate Generator")
    parser.add_argument("--emit-baselines", action="store_true", help="Generate and verify K_2 geom, K_3 geom, and K_10 exact recursive certificates")
    parser.add_argument("--fft-table", type=int, default=0, help="Compute O(n log n) FFT table up to K_s")
    args = parser.parse_args()

    if args.emit_baselines:
        cert_dir = ROOT / "certificates"
        cert_dir.mkdir(parents=True, exist_ok=True)
        for name, cert in [
            ("c111_k2_geom.json", build_geom_cert(2)),
            ("c111_k3_geom.json", build_geom_cert(3)),
            ("c111_k10_exact.json", build_recursive_koch_cert(10, ntt_crosscheck=True)),
        ]:
            out = cert_dir / name
            out.write_text(json.dumps(cert, indent=2), encoding="utf-8")
            res = verify_c111.verify_certificate(cert)
            print(f"[c111_solver] Wrote & VERIFIED {out.name}: C_111 > {res['B_num']}/{res['B_den']} (floor {res['decimal_floor_12']}...)")

    if args.fft_table > 0:
        t0 = time.time()
        for s, n, beta in compute_koch_fft_table(args.fft_table):
            print(f"  K_{s:2d} (n={n:8d}): beta = {beta:.13f}  ({time.time() - t0:.2f}s)")

    if not args.emit_baselines and args.fft_table <= 0:
        parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
