using System;
using System.Diagnostics;
using System.IO;
using System.Numerics;
using System.Security.Cryptography;
using System.Text;
using System.Threading.Tasks;

namespace C111Certifier;

/// <summary>
/// 100% Zero-Float, 32-Thread Exact Integer / 3-Prime 60-Bit NTT Monotone Renormalization
/// Certifier for C_111 (Maximum Number of Triangulations of a Planar Point Set).
///
/// Zero float, zero double, zero Math.Exp/Log/Sqrt anywhere in this file.
/// </summary>
public static class Program
{
    // Three verified 60-bit NTT-friendly primes: p_i = c_i * 2^30 + 1 < 2^61
    // P1 * P2 * P3 > 2^179 (supports exact convolution of 52-bit ints up to length 2^22 with zero overflow)
    private const ulong P1 = 1152921493869428737UL;
    private const ulong G1 = 15UL;
    private const ulong P2 = 1152921484205752321UL;
    private const ulong G2 = 19UL;
    private const ulong P3 = 1152921477763301377UL;
    private const ulong G3 = 5UL;

    private const ulong INV_P1_P2 = 1152921484086447676UL;   // P1^{-1} mod P2
    private const ulong INV_P1P2_P3 = 358686681672543262UL;  // (P1*P2)^{-1} mod P3

    private const int PREC_F = 60;
    private const ulong SCALE_F = 1UL << PREC_F;
    private const ulong HALF_F = 1UL << (PREC_F - 1);

    // Rational bounds on pi: 314159265 / 10^8 < pi < 314159266 / 10^8
    private const ulong PI_LO_NUM = 314159265UL;
    private const ulong PI_UP_NUM = 314159266UL;
    private const ulong PI_DEN = 100000000UL;

    // -------------------------------------------------------------------------
    // Exact Integer Helpers (Zero Float)
    // -------------------------------------------------------------------------

    private static ulong ModPow(ulong a, ulong e, ulong mod)
    {
        ulong res = 1UL;
        ulong b = a % mod;
        while (e > 0)
        {
            if ((e & 1UL) != 0)
                res = (ulong)(((UInt128)res * b) % mod);
            b = (ulong)(((UInt128)b * b) % mod);
            e >>= 1;
        }
        return res;
    }

    private static ulong ISqrt(UInt128 n)
    {
        if (n == 0) return 0;
        if (n <= ulong.MaxValue)
        {
            ulong u = (ulong)n;
            ulong x = 1UL << ((BitOperations.Log2(u) >> 1) + 1);
            while (true)
            {
                ulong y = (x + u / x) >> 1;
                if (y >= x) return x;
                x = y;
            }
        }
        int bits = 0;
        UInt128 tmp = n;
        while (tmp > 0) { tmp >>= 1; bits++; }
        UInt128 x128 = UInt128.One << ((bits + 1) >> 1);
        while (true)
        {
            UInt128 y128 = (x128 + n / x128) >> 1;
            if (y128 >= x128) return (ulong)x128;
            x128 = y128;
        }
    }

    private static int BitLength(ulong v) => v == 0 ? 0 : 64 - BitOperations.LeadingZeroCount(v);

    private static int BitLength128(UInt128 v)
    {
        ulong hi = (ulong)(v >> 64);
        if (hi != 0) return 64 + BitLength(hi);
        return BitLength((ulong)v);
    }

    // -------------------------------------------------------------------------
    // 60-Bit Exact NTT (Single Prime, Parallel Outer Stages for Large N)
    // -------------------------------------------------------------------------

    private static void NttInPlace(ulong[] a, bool invert, ulong mod, ulong primRoot)
    {
        int n = a.Length;
        for (int i = 1, j = 0; i < n; i++)
        {
            int bit = n >> 1;
            for (; (j & bit) != 0; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) (a[i], a[j]) = (a[j], a[i]);
        }

        for (int len = 2; len <= n; len <<= 1)
        {
            ulong wlen = ModPow(primRoot, (mod - 1UL) / (ulong)len, mod);
            if (invert) wlen = ModPow(wlen, mod - 2UL, mod);
            int half = len >> 1;

            // Precompute twiddle factors for this stage
            ulong[] twiddles = new ulong[half];
            ulong w = 1UL;
            for (int k = 0; k < half; k++)
            {
                twiddles[k] = w;
                w = (ulong)(((UInt128)w * wlen) % mod);
            }

            int numBlocks = n / len;
            if (n >= 16384 && numBlocks >= 8)
            {
                Parallel.For(0, numBlocks, bIdx =>
                {
                    int i = bIdx * len;
                    for (int k = 0; k < half; k++)
                    {
                        ulong u = a[i + k];
                        ulong v = (ulong)(((UInt128)a[i + k + half] * twiddles[k]) % mod);
                        ulong sum = u + v;
                        if (sum >= mod) sum -= mod;
                        ulong diff = u >= v ? u - v : u + mod - v;
                        a[i + k] = sum;
                        a[i + k + half] = diff;
                    }
                });
            }
            else if (n >= 16384 && half >= 4096)
            {
                for (int i = 0; i < n; i += len)
                {
                    int baseIdx = i;
                    Parallel.For(0, half, k =>
                    {
                        ulong u = a[baseIdx + k];
                        ulong v = (ulong)(((UInt128)a[baseIdx + k + half] * twiddles[k]) % mod);
                        ulong sum = u + v;
                        if (sum >= mod) sum -= mod;
                        ulong diff = u >= v ? u - v : u + mod - v;
                        a[baseIdx + k] = sum;
                        a[baseIdx + k + half] = diff;
                    });
                }
            }
            else
            {
                for (int i = 0; i < n; i += len)
                {
                    for (int k = 0; k < half; k++)
                    {
                        ulong u = a[i + k];
                        ulong v = (ulong)(((UInt128)a[i + k + half] * twiddles[k]) % mod);
                        ulong sum = u + v;
                        if (sum >= mod) sum -= mod;
                        ulong diff = u >= v ? u - v : u + mod - v;
                        a[i + k] = sum;
                        a[i + k + half] = diff;
                    }
                }
            }
        }

        if (invert)
        {
            ulong invN = ModPow((ulong)n, mod - 2UL, mod);
            if (n >= 16384)
            {
                Parallel.For(0, n, i => { a[i] = (ulong)(((UInt128)a[i] * invN) % mod); });
            }
            else
            {
                for (int i = 0; i < n; i++) a[i] = (ulong)(((UInt128)a[i] * invN) % mod);
            }
        }
    }

    private static ulong[] ConvolveMod(ulong[] a, ulong[] b, int nttLen, ulong mod, ulong primRoot, bool isSquare)
    {
        ulong[] fa = new ulong[nttLen];
        for (int i = 0; i < a.Length; i++) fa[i] = a[i] % mod;
        NttInPlace(fa, false, mod, primRoot);

        if (isSquare)
        {
            Parallel.For(0, nttLen, i => { fa[i] = (ulong)(((UInt128)fa[i] * fa[i]) % mod); });
        }
        else
        {
            ulong[] fb = new ulong[nttLen];
            for (int i = 0; i < b.Length; i++) fb[i] = b[i] % mod;
            NttInPlace(fb, false, mod, primRoot);
            Parallel.For(0, nttLen, i => { fa[i] = (ulong)(((UInt128)fa[i] * fb[i]) % mod); });
        }

        NttInPlace(fa, true, mod, primRoot);
        return fa;
    }

    /// <summary>
    /// Exact 3-prime NTT convolution returning UInt128[] (requires every output < 2^128, checked at runtime).
    /// </summary>
    private static UInt128[] ConvolveExact128(ulong[] a, ulong[] b, bool isSquare = false)
    {
        int outLen = a.Length + b.Length - 1;
        int nttLen = 1;
        while (nttLen < outLen) nttLen <<= 1;

        // Run all 3 primes in parallel!
        ulong[]? c1 = null, c2 = null, c3 = null;
        Parallel.Invoke(
            () => c1 = ConvolveMod(a, b, nttLen, P1, G1, isSquare),
            () => c2 = ConvolveMod(a, b, nttLen, P2, G2, isSquare),
            () => c3 = ConvolveMod(a, b, nttLen, P3, G3, isSquare)
        );

        UInt128[] res = new UInt128[outLen];
        UInt128 p1p2 = (UInt128)P1 * P2;
        ulong maxT2 = (ulong)(UInt128.MaxValue / p1p2);

        Parallel.For(0, outLen, i =>
        {
            ulong r1 = c1![i];
            ulong r2 = c2![i];
            ulong r3 = c3![i];

            ulong r1ModP2 = r1 % P2;
            ulong diff1 = r2 >= r1ModP2 ? r2 - r1ModP2 : r2 + P2 - r1ModP2;
            ulong t1 = (ulong)(((UInt128)diff1 * INV_P1_P2) % P2);
            UInt128 v12 = (UInt128)r1 + (UInt128)t1 * P1;

            ulong v12ModP3 = (ulong)(v12 % P3);
            ulong diff2 = r3 >= v12ModP3 ? r3 - v12ModP3 : r3 + P3 - v12ModP3;
            ulong t2 = (ulong)(((UInt128)diff2 * INV_P1P2_P3) % P3);
            if (t2 > maxT2)
                throw new OverflowException($"CRT UInt128 overflow at index {i}: t2={t2}");
            UInt128 val = v12 + (UInt128)t2 * p1p2;
            if (val < v12)
                throw new OverflowException($"CRT UInt128 addition overflow at index {i}");
            res[i] = val;
        });

        return res;
    }

    /// <summary>
    /// Exact cross-correlation D[k] = sum_{r >= 0} a[k + r] * b[r] for k = 0..a.Length-1.
    /// </summary>
    private static UInt128[] XCorrExact128(ulong[] a, ulong[] b)
    {
        int nb = b.Length;
        ulong[] brev = new ulong[nb];
        for (int i = 0; i < nb; i++) brev[i] = b[nb - 1 - i];
        UInt128[] full = ConvolveExact128(a, brev, false);
        UInt128[] outArr = new UInt128[a.Length];
        Array.Copy(full, nb - 1, outArr, 0, a.Length);
        return outArr;
    }

    // -------------------------------------------------------------------------
    // Rational Hoeffding Upper Bound: ceil(2^60 * exp(-num / den))
    // Uses e^x = (e^{x/16})^16 >= (1 + y + y^2/2 + y^3/6 + y^4/24)^16 (100% integer)
    // -------------------------------------------------------------------------

    private static ulong ExpNegUpperScaled(UInt128 num, UInt128 den)
    {
        if (num == 0) return SCALE_F;
        if (num >= 44 * den) return 1UL; // e^{-44} < 2^{-63} < 2^{-60}

        // y = num / (16 * den). Use BigInteger only when num/den > 0 (fast, rare outside band)
        BigInteger N = (BigInteger)num;
        BigInteger D = (BigInteger)den * 16;
        BigInteger D2 = D * D;
        BigInteger D3 = D2 * D;
        BigInteger D4 = D2 * D2;
        BigInteger N2 = N * N;
        BigInteger N3 = N2 * N;
        BigInteger N4 = N2 * N2;
        BigInteger tNum = 24 * D4 + 24 * D3 * N + 12 * D2 * N2 + 4 * D * N3 + N4;
        BigInteger tDen = 24 * D4;

        const int R_SHIFT = 80;
        BigInteger r = (tNum << R_SHIFT) / tDen;
        for (int i = 0; i < 4; i++)
            r = (r * r) >> R_SHIFT;
        // e^x >= r / 2^80 => 2^60 * e^{-x} <= ceil(2^{140} / r)
        BigInteger val = ((BigInteger.One << (PREC_F + R_SHIFT)) + r - 1) / r;
        if (val >= SCALE_F) return SCALE_F;
        return (ulong)val;
    }

    // -------------------------------------------------------------------------
    // Rescaling, Trimming, Coarsening (100% Monotone Lower Bound)
    // -------------------------------------------------------------------------

    private static (ulong[] arr, int shift) RescaleFloor128(UInt128[] raw, int targetBits)
    {
        UInt128 maxVal = 0;
        for (int i = 0; i < raw.Length; i++)
            if (raw[i] > maxVal) maxVal = raw[i];
        int bl = BitLength128(maxVal);
        int sh = bl > targetBits ? bl - targetBits : 0;
        ulong[] res = new ulong[raw.Length];
        if (sh == 0)
        {
            for (int i = 0; i < raw.Length; i++) res[i] = (ulong)raw[i];
        }
        else
        {
            for (int i = 0; i < raw.Length; i++) res[i] = (ulong)(raw[i] >> sh);
        }
        return (res, sh);
    }

    private static (ulong[] arr, int shift) RescaleCeil128(UInt128[] raw, int targetBits)
    {
        UInt128 maxVal = 0;
        for (int i = 0; i < raw.Length; i++)
            if (raw[i] > maxVal) maxVal = raw[i];
        int bl = BitLength128(maxVal);
        int sh = bl > targetBits ? bl - targetBits : 0;
        ulong[] res = new ulong[raw.Length];
        if (sh == 0)
        {
            for (int i = 0; i < raw.Length; i++) res[i] = (ulong)raw[i];
        }
        else
        {
            UInt128 add = (UInt128.One << sh) - 1;
            for (int i = 0; i < raw.Length; i++) res[i] = (ulong)((raw[i] + add) >> sh);
        }
        return (res, sh);
    }

    private static ulong[] TrimTail(ulong[] arr, int dropBits)
    {
        ulong maxVal = 0;
        for (int i = 0; i < arr.Length; i++)
            if (arr[i] > maxVal) maxVal = arr[i];
        ulong thresh = dropBits >= 64 ? 0UL : (maxVal >> dropBits);
        int end = arr.Length;
        while (end > 1 && arr[end - 1] <= thresh) end--;
        if (end == arr.Length) return arr;
        ulong[] trimmed = new ulong[end];
        Array.Copy(arr, trimmed, end);
        return trimmed;
    }

    private static ulong[] CoarsenBy2(ulong[] arr)
    {
        int outLen = (arr.Length + 1) / 2;
        ulong[] outArr = new ulong[outLen];
        for (int i = 0; i < outLen; i++)
        {
            ulong v0 = arr[2 * i];
            ulong v1 = (2 * i + 1 < arr.Length) ? arr[2 * i + 1] : 0UL;
            outArr[i] = v0 < v1 ? v0 : v1;
        }
        return outArr;
    }

    // -------------------------------------------------------------------------
    // Core Step Operators: Mul & Star (h == 1 Exact-Wallis-Band, h >= 2 Blocks)
    // -------------------------------------------------------------------------

    private static (ulong[] arr, int shift) StepMul(ulong[] a, ulong h, int targetBits)
    {
        int B = a.Length;
        UInt128[] cp = ConvolveExact128(a, a, isSquare: true); // length 2B - 1
        // Every entry of out is <= h * cp[K], which could exceed UInt128 if h is huge (h up to 2^40)!
        // Factor out h: out[K] = h * min(cp[K-1], cp[K] - (cp[K] - cp[K-1])/h).
        // Even cleaner: compute in BigInteger only if h > 1 and max(cp) * h >= 2^128;
        // OR simply rescale cp down FIRST by sh_cp so cp_s[K] * h fits in UInt128!
        // WAIT: if we divide cp by 2^{sh_cp} (floor), then h * cp_s[K] <= h * cp[K] / 2^{sh_cp} (100% monotone lower bound!).
        // Check: we only need 52 bits in output, so keeping 64 bits in cp_s loses < 2^{-64}!
        UInt128 maxCp = 0;
        for (int i = 0; i < cp.Length; i++) if (cp[i] > maxCp) maxCp = cp[i];
        int cpBits = BitLength128(maxCp);
        int hBits = BitLength(h);
        int shPre = (cpBits + hBits > 125) ? (cpBits + hBits - 125) : 0;

        UInt128[] raw = new UInt128[2 * B];
        Parallel.For(0, 2 * B, K =>
        {
            UInt128 cPrev = (K - 1 >= 0) ? (cp[K - 1] >> shPre) : UInt128.Zero;
            UInt128 cCur = (K < cp.Length) ? (cp[K] >> shPre) : UInt128.Zero;
            UInt128 v1 = (UInt128)h * cPrev;
            UInt128 v2 = (UInt128)(h - 1UL) * cCur + cPrev;
            raw[K] = v1 < v2 ? v1 : v2;
        });

        var (res, shPost) = RescaleFloor128(raw, targetBits);
        return (res, shPre + shPost);
    }

    private static (ulong[] arr, int shift) StepStar(ulong[] a, ulong h, int targetBits)
    {
        int B = a.Length;
        UInt128[] cp = ConvolveExact128(a, a, isSquare: true); // length 2B - 1

        // Suffix sums of cp: sufCp[K] = sum_{M >= K} cp[M].
        // Since max(cp) < 2^126 and B < 2^20, sufCp could exceed 2^128 by a few bits; shift cp right by shCp first!
        // Note: shifting cp DOWN is a 100% monotone lower bound on Term 1 and Term 2!
        UInt128 maxCp = 0;
        for (int i = 0; i < cp.Length; i++) if (cp[i] > maxCp) maxCp = cp[i];
        int shCp = BitLength128(maxCp) > 96 ? BitLength128(maxCp) - 96 : 0;
        UInt128[] cpS = new UInt128[cp.Length];
        for (int i = 0; i < cp.Length; i++) cpS[i] = cp[i] >> shCp;

        UInt128[] sufCp = new UInt128[2 * B + 1];
        UInt128 accCp = 0;
        for (int M = 2 * B - 2; M >= 0; M--)
        {
            accCp += cpS[M];
            sufCp[M] = accCp;
        }

        // Prefix & suffix sums of a (a[i] < 2^54, B < 2^20 => sum < 2^74, fits in UInt128!)
        UInt128[] prefA = new UInt128[B];
        UInt128 accA = 0;
        for (int J = 0; J < B; J++) { accA += a[J]; prefA[J] = accA; }

        UInt128[] sufA = new UInt128[B + 1];
        accA = 0;
        for (int J = B - 1; J >= 0; J--) { accA += a[J]; sufA[J] = accA; }

        // Compute T_bar_unit[R] >= T_g[(R+1)*h - 1] / h (scaled by 2^0, i.e., actual T_bar = h * T_bar_unit,
        // wait: for exact integer ceiling without losing precision when h is huge, compute T_bar_scaled = ceil(2^PREC_F * T_g[r*] / h)!)
        // Wait: T_g[r*] = sum_{J} a[J] * W_J, where W_J <= h. So T_g[r*] / h <= sum(a) < 2^74!
        // Let's compute T_unit[R] = ceil(T_g[r*] * 2^12 / h) so we keep 12 extra fractional bits even when h is huge,
        // OR simply compute T_bar_raw[R] = ceil(sum_J a[J] * (2^PREC_F * W_J / h) / 2^PREC_F) -> wait:
        // If we keep T_unit[R] = ceil((sum_J a[J] * W_J_scaled) / 2^{PREC_F - 8}) where W_J_scaled = ceil(2^PREC_F * W_J / h) <= 2^PREC_F:
        // Then T_g[r*] <= h * T_unit[R] / 2^8! Even simpler: keep T_unit[R] = ceil(sum_J a[J] * W_J_scaled / 2^PREC_F)
        // when a[J] has 52 bits, ceil loses at most 1 out of 2^52!
        UInt128[] tUnit = new UInt128[B];

        if (h == 1UL)
        {
            // EXACT-IN-BAND CENTRAL-BINOMIAL RECURRENCE FOR h == 1 (ZERO Wallis slack, ZERO Hoeffding slack!)
            // Precompute exact 60-bit lower & upper bounds on d_0(R) = 2^{-(2R+1)} * C(2R, R):
            //   d_0(0) = 1/2, d_0(R) = d_0(R - 1) * (2R - 1) / (2R).
            // Use 80-bit internal precision so cumulative rounding over B <= 500,000 is < 2^{-60}!
            const int CB_SHIFT = 20;
            UInt128[] cbLo = new UInt128[B];
            UInt128[] cbUp = new UInt128[B];
            cbLo[0] = (UInt128)HALF_F << CB_SHIFT;
            cbUp[0] = (UInt128)HALF_F << CB_SHIFT;
            for (int r = 1; r < B; r++)
            {
                ulong num = (ulong)(2 * r - 1);
                ulong den = (ulong)(2 * r);
                cbLo[r] = (cbLo[r - 1] * num) / den;
                cbUp[r] = (cbUp[r - 1] * num + den - 1) / den;
            }

            Parallel.For(0, B, R =>
            {
                UInt128 totScaled = 0; // scaled by SCALE_F = 2^60
                if (R == 0)
                {
                    // F(0, j) = 2^{-j} for j = J + 1
                    for (int J = 0; J < B; J++)
                    {
                        if (J < PREC_F)
                            totScaled += (UInt128)a[J] << (PREC_F - 1 - J);
                        else
                        {
                            totScaled += sufA[J];
                            break;
                        }
                    }
                }
                else
                {
                    // At J = R (j = R + 1): F(R, R + 1) = 1/2 EXACT
                    totScaled += (UInt128)a[R] << (PREC_F - 1);

                    // Left side: J = R - 1 down to 0 (t = 0, 1, ..., R - 1; j = R - t)
                    UInt128 dCur = cbUp[R]; // scaled by 2^{PREC_F + CB_SHIFT}
                    UInt128 fCur = (UInt128)HALF_F << CB_SHIFT;
                    UInt128 oneScaled = (UInt128)SCALE_F << CB_SHIFT;
                    UInt128 roundUpMask = ((UInt128)1 << CB_SHIFT) - 1;
                    for (int t = 0; t < R; t++)
                    {
                        fCur += dCur;
                        int J = R - 1 - t;
                        if (fCur >= oneScaled)
                        {
                            totScaled += prefA[J] << PREC_F;
                            break;
                        }
                        UInt128 w = (fCur + roundUpMask) >> CB_SHIFT;
                        totScaled += (UInt128)a[J] * w;
                        ulong numR = 2UL * (ulong)(R - t);
                        ulong denR = (ulong)(2 * R - t);
                        dCur = (dCur * numR + denR - 1) / denR;
                    }

                    // Right side: J = R + 1 up to B - 1 (u = 1, 2, ...; j = R + 1 + u)
                    UInt128 eCur = cbLo[R]; // lower bound scaled by 2^{PREC_F + CB_SHIFT}
                    fCur = (UInt128)HALF_F << CB_SHIFT;
                    int rSqrt = (int)ISqrt((ulong)R);
                    int hoeffStart = 8 * rSqrt + 24;
                    for (int u = 1; R + u < B; u++)
                    {
                        int J = R + u;
                        ulong numR = (ulong)(2 * R + u);
                        ulong denR = 2UL * (ulong)(R + u);
                        eCur = (eCur * numR) / denR;
                        fCur = (fCur > eCur) ? (fCur - eCur) : 0;

                        UInt128 w = (fCur + roundUpMask) >> CB_SHIFT;
                        if (u >= hoeffStart)
                        {
                            UInt128 delta = (ulong)(u + 1);
                            UInt128 d = (ulong)(2 * R + u + 1);
                            UInt128 hNum = delta * delta;
                            UInt128 hDen = 2 * d;
                            if (hNum >= 44 * hDen)
                            {
                                totScaled += sufA[J];
                                break;
                            }
                            ulong hUp = ExpNegUpperScaled(hNum, hDen);
                            if (hUp < w) w = hUp;
                        }
                        if (w == 0) w = 1;
                        totScaled += (UInt128)a[J] * w;
                    }
                }
                tUnit[R] = (totScaled + SCALE_F - 1) >> PREC_F;
            });
        }
        else
        {
            // COARSE-BLOCK MODE (h >= 2):
            // Computes tUnit[R] >= T_g[(R+1)*h - 1] / h (native UInt128 fast path + BigInteger fallback for huge h)
            Parallel.For(0, B, R =>
            {
                UInt128 rStar = (UInt128)(ulong)(R + 1) * h - 1;
                ulong bandLeft = ISqrt((UInt128)(4UL * (ulong)(R + 1)) / h) + 2;
                int jStart = (int)((ulong)R > bandLeft ? (ulong)R - bandLeft : 0UL);
                UInt128 totScaled = jStart > 0 ? (prefA[jStart - 1] << PREC_F) : UInt128.Zero;

                for (int J = jStart; J <= R; J++)
                {
                    UInt128 num2 = (UInt128)(ulong)(2 * (R - J + 1)) * h - (h + 1UL);
                    UInt128 dMin = (UInt128)(ulong)(R + J + 1) * h;
                    UInt128 wScaled;
                    if (dMin < ((UInt128)1 << 46))
                    {
                        // Fast native UInt128 path: dMin * 8 * PI_LO_NUM < 2^78, << 48 < 2^126
                        UInt128 inside = ((dMin * (8UL * PI_LO_NUM)) << 48) / PI_DEN;
                        UInt128 sq = ISqrt(inside); // sq / 2^24 <= sqrt(8 * pi * dMin)
                        if (sq > 0)
                        {
                            UInt128 extra = ((num2 << (PREC_F + 24)) + sq - 1) / sq;
                            UInt128 wU = HALF_F + extra;
                            wScaled = wU >= SCALE_F ? SCALE_F : wU;
                        }
                        else wScaled = SCALE_F;
                    }
                    else
                    {
                        BigInteger inside = ((BigInteger)dMin * (8UL * PI_LO_NUM) << 64) / PI_DEN;
                        BigInteger sq = BigIntegerSqrtFloor(inside);
                        if (sq > 0)
                        {
                            BigInteger extra = (((BigInteger)num2 << (PREC_F + 32)) + sq - 1) / sq;
                            BigInteger wBig = (BigInteger)HALF_F + extra;
                            wScaled = wBig >= SCALE_F ? SCALE_F : (UInt128)wBig;
                        }
                        else wScaled = SCALE_F;
                    }
                    totScaled += (UInt128)a[J] * wScaled;
                }

                if (R + 1 < B)
                {
                    UInt128 wRight;
                    if (rStar < ((UInt128)1 << 46))
                    {
                        UInt128 inside = ((rStar * PI_LO_NUM) << 48) / PI_DEN;
                        UInt128 sq = ISqrt(inside); // sq / 2^24 <= sqrt(pi * rStar)
                        UInt128 denom = sq * h;
                        if (denom > 0)
                        {
                            UInt128 wNb = (((rStar + 1) << (PREC_F + 23)) + denom - 1) / denom;
                            wRight = wNb < HALF_F ? wNb : HALF_F;
                        }
                        else wRight = HALF_F;
                    }
                    else
                    {
                        BigInteger inside = ((BigInteger)rStar * PI_LO_NUM << 64) / PI_DEN;
                        BigInteger sq = BigIntegerSqrtFloor(inside);
                        BigInteger wNb = (((BigInteger)(rStar + 1) << (PREC_F + 31)) + sq * h - 1) / (sq * h);
                        wRight = wNb < HALF_F ? (UInt128)wNb : HALF_F;
                    }
                    totScaled += (UInt128)a[R + 1] * wRight;
                }

                for (int J = R + 2; J < B; J++)
                {
                    UInt128 delta = (UInt128)(ulong)(J - R - 1) * h + 2;
                    UInt128 d = (UInt128)(ulong)(J + R + 1) * h;
                    UInt128 hNum = delta * delta;
                    UInt128 hDen = 2 * d;
                    if (hNum >= 44 * hDen)
                    {
                        totScaled += sufA[J];
                        break;
                    }
                    ulong hUp = ExpNegUpperScaled(hNum, hDen);
                    if (hUp > HALF_F) hUp = HALF_F;
                    totScaled += (UInt128)a[J] * hUp;
                }

                tUnit[R] = (totScaled + SCALE_F - 1) >> PREC_F;
            });
        }

        // Rescale tUnit UP to <= 52 bits so XCorrExact128 fits in UInt128 with zero overflow!
        var (tScaled, shT) = RescaleCeil128(tUnit, 52);
        UInt128[] D = XCorrExact128(a, tScaled); // length B; true D_unit[M] <= D[M] << shT, true D[M] <= h * D_unit[M]

        // Combine Term 1, Term 2, Term 3 on each block K = 0..2B-1!
        // Recall:
        //   2 * out[K] = 2 * t1 + (h^2 * sufCp[K+1] + h*(h+1)/2 * cp[K]) - 2 * t3
        //   where t1 = min(h * cp[K-1], (h-1)*cp[K] + cp[K-1])
        //         t3 = max((h-1)*D_true[K] + D_true[K+1], h * D_true[K+1])
        // Divide EVERY term by h^2 (or keep in exact BigInteger/shifted UInt128):
        // Notice:
        //   (2 * t1) / h^2 <= 2 * cp / h  (exact floor: (2 * t1) / h^2)
        //   Term 2 / h^2 = sufCp[K+1] + ((h+1)/(2h)) * cp[K]
        //   (2 * t3) / h^2 = 2 * max(((h-1)/h) * D_unit[K] + (1/h) * D_unit[K+1], D_unit[K+1])
        // Even cleaner: work in exact BigInteger per K in parallel (only 2B iterations, takes < 5ms for B=131072!!),
        // keeping the EXACT integer formula without ANY division by h^2!
        // Wait: cpS[M] = cp[M] >> shCp, and D_unit[M] <= D[M] << shT.
        // Put both on the SAME scale: let shCommon = shCp.
        // Then:
        //   cp[M] >= cpS[M] << shCp
        //   D_unit[M] <= D[M] << shT  =>  D_unit[M] / 2^shCp <= ceil((D[M] << shT) / 2^shCp)
        // Actually BigInteger handles arbitrary h cleanly and fast in Parallel.For!
        BigInteger hBig = h;
        BigInteger h2Big = hBig * hBig;
        BigInteger hh1Big = hBig * (hBig + 1) / 2;

        BigInteger[] rawBig = new BigInteger[2 * B];
        Parallel.For(0, 2 * B, K =>
        {
            BigInteger cPrev = (K - 1 >= 0) ? ((BigInteger)cpS[K - 1] << shCp) : BigInteger.Zero;
            BigInteger cCur = (K < cpS.Length) ? ((BigInteger)cpS[K] << shCp) : BigInteger.Zero;
            BigInteger t1a = hBig * cPrev;
            BigInteger t1b = (hBig - 1) * cCur + cPrev;
            BigInteger t1 = t1a < t1b ? t1a : t1b;

            BigInteger t2Double = h2Big * ((BigInteger)sufCp[K + 1] << shCp) + hh1Big * cCur;

            BigInteger t3;
            if (K < B)
            {
                BigInteger dK = ((BigInteger)D[K] << shT) * hBig;
                BigInteger dK1 = (K + 1 < B) ? (((BigInteger)D[K + 1] << shT) * hBig) : BigInteger.Zero;
                BigInteger t3a = (hBig - 1) * dK + dK1;
                BigInteger t3b = hBig * dK1;
                t3 = t3a > t3b ? t3a : t3b;
            }
            else
            {
                t3 = BigInteger.Zero;
            }

            BigInteger valDouble = (t1 << 1) + t2Double - (t3 << 1);
            rawBig[K] = valDouble > 0 ? (valDouble >> 1) : BigInteger.Zero;
        });

        // Rescale rawBig DOWN to targetBits
        BigInteger maxBig = BigInteger.Zero;
        for (int i = 0; i < rawBig.Length; i++)
            if (rawBig[i] > maxBig) maxBig = rawBig[i];
        int bl = (int)maxBig.GetBitLength();
        int shOut = bl > targetBits ? bl - targetBits : 0;
        ulong[] res = new ulong[rawBig.Length];
        Parallel.For(0, rawBig.Length, i =>
        {
            res[i] = (ulong)(rawBig[i] >> shOut);
        });
        return (res, shOut);
    }

    private static BigInteger BigIntegerSqrtFloor(BigInteger n)
    {
        if (n <= 0) return BigInteger.Zero;
        int bl = (int)n.GetBitLength();
        BigInteger x = BigInteger.One << ((bl + 1) >> 1);
        while (true)
        {
            BigInteger y = (x + n / x) >> 1;
            if (y >= x) return x;
            x = y;
        }
    }

    // -------------------------------------------------------------------------
    // Zero-Float Repeated-Squaring Verification: P * 2^E > (B_num / B_den)^{2^s}
    // -------------------------------------------------------------------------

    private static bool VerifyPowerLowerBound(BigInteger P, long E, BigInteger bNum, BigInteger bDen, int s)
    {
        const int PREC = 256;
        // R_0 * 2^{F_0} >= bNum / bDen
        BigInteger R = ((bNum << PREC) + bDen - 1) / bDen;
        long F = -PREC;
        for (int k = 0; k < s; k++)
        {
            BigInteger Rsq = R * R;
            long Fsq = 2 * F;
            int bl = (int)Rsq.GetBitLength();
            int sh = bl > PREC ? bl - PREC : 0;
            if (sh > 0)
            {
                BigInteger mask = (BigInteger.One << sh) - 1;
                R = (Rsq + mask) >> sh;
                F = Fsq + sh;
            }
            else
            {
                R = Rsq;
                F = Fsq;
            }
        }
        // Need P * 2^E > R * 2^F
        long lhsTop = E + P.GetBitLength();
        long rhsTop = F + R.GetBitLength();
        if (lhsTop > rhsTop + 2) return true;
        if (lhsTop + 2 < rhsTop) return false;
        if (E >= F)
            return (P << (int)(E - F)) > R;
        else
            return P > (R << (int)(F - E));
    }

    /// <summary>
    /// Exact pure-integer binary search for the 15-decimal-place certified floor of (P * 2^E)^{1/2^s}.
    /// </summary>
    private static string ExactFloor15(BigInteger P, long E, int s)
    {
        BigInteger den = BigInteger.Parse("1000000000000000"); // 10^15
        BigInteger lo = BigInteger.Parse("8000000000000000");
        BigInteger hi = BigInteger.Parse("9200000000000000");
        while (lo < hi)
        {
            BigInteger mid = (lo + hi + 1) >> 1;
            if (VerifyPowerLowerBound(P, E, mid, den, s))
                lo = mid;
            else
                hi = mid - 1;
        }
        BigInteger intPart = lo / den;
        BigInteger fracPart = lo % den;
        return $"{intPart}.{fracPart:D15}";
    }

    // -------------------------------------------------------------------------
    // Built-In Exact BigInteger Self-Test (K_1 .. K_8)
    // -------------------------------------------------------------------------

    private static BigInteger[] PolyMulBig(BigInteger[] a, BigInteger[] b)
    {
        BigInteger[] res = new BigInteger[a.Length + b.Length - 1];
        for (int i = 0; i < a.Length; i++)
            if (!a[i].IsZero)
                for (int j = 0; j < b.Length; j++)
                    if (!b[j].IsZero)
                        res[i + j] += a[i] * b[j];
        return res;
    }

    private static BigInteger[] PolyStarBig(BigInteger[] a, BigInteger[] b)
    {
        int na = a.Length - 1, nb = b.Length - 1;
        BigInteger[] outArr = PolyMulBig(a, b);
        BigInteger[] sNext = new BigInteger[nb + 1];
        for (int r = na - 1; r >= 0; r--)
        {
            BigInteger ar1 = a[r + 1];
            BigInteger[] sCur = new BigInteger[nb + 1];
            BigInteger acc = BigInteger.Zero;
            for (int s = nb - 1; s >= 0; s--)
            {
                acc = ar1 * b[s + 1] + sNext[s] + acc;
                sCur[s] = acc;
                outArr[r + s + 1] += acc;
            }
            sNext = sCur;
        }
        return outArr;
    }

    private static void RunSelfTest()
    {
        BigInteger[] uEx = { 0, 1 };
        BigInteger[] lEx = { 0, 1 };
        ulong[] au = { 2UL };
        ulong[] al = { 2UL };
        long eu = 0, el = 0;

        for (int s = 1; s <= 8; s++)
        {
            BigInteger[] nuEx = PolyStarBig(lEx, lEx);
            BigInteger[] nlEx = PolyMulBig(uEx, uEx);
            uEx = nuEx; lEx = nlEx;

            var (nu, shu) = StepStar(al, 1UL, 52);
            long neu = 2 * el + shu;
            var (nl, shl) = StepMul(au, 1UL, 52);
            long nel = 2 * eu + shl;
            au = nu; eu = neu;
            al = nl; el = nel;

            for (int k = 1; k < uEx.Length; k++)
            {
                BigInteger exactU = uEx[k] << k;
                BigInteger lbU = (k - 1 < au.Length) ? ((BigInteger)au[k - 1] << (int)eu) : BigInteger.Zero;
                if (lbU > exactU)
                    throw new Exception($"SELF-TEST FAILED: U lower bound violated at s={s}, k={k}!");

                BigInteger exactL = lEx[k] << k;
                BigInteger lbL = (k - 1 < al.Length) ? ((BigInteger)al[k - 1] << (int)el) : BigInteger.Zero;
                if (lbL > exactL)
                    throw new Exception($"SELF-TEST FAILED: L lower bound violated at s={s}, k={k}!");
            }
        }
        Console.WriteLine("[SELF-TEST] Exact BigInteger DP coefficient-wise lower bound verified for K_1..K_8: PASS!");
    }

    // -------------------------------------------------------------------------
    // Main Entrypoint
    // -------------------------------------------------------------------------

    public static int Main(string[] args)
    {
        int sTarget = 64;
        int bMax = 65536;
        int bMaxLate = 0;
        int lateS = 26;
        int dropBits = 48;
        int targetBits = 52;
        string? outJson = null;

        for (int i = 0; i < args.Length; i++)
        {
            if (args[i] == "--s" && i + 1 < args.Length) sTarget = int.Parse(args[++i]);
            else if (args[i] == "--bmax" && i + 1 < args.Length) bMax = int.Parse(args[++i]);
            else if (args[i] == "--bmax-late" && i + 1 < args.Length) bMaxLate = int.Parse(args[++i]);
            else if (args[i] == "--late-s" && i + 1 < args.Length) lateS = int.Parse(args[++i]);
            else if (args[i] == "--drop" && i + 1 < args.Length) dropBits = int.Parse(args[++i]);
            else if (args[i] == "--out" && i + 1 < args.Length) outJson = args[++i];
        }
        if (bMaxLate <= 0) bMaxLate = bMax;

        var sw = Stopwatch.StartNew();
        RunSelfTest();

        ulong[] au = { 1UL << 50 };
        ulong[] al = { 1UL << 50 };
        long eu = -49, el = -49;
        ulong hu = 1UL, hl = 1UL;

        for (int s = 1; s <= sTarget; s++)
        {
            var (nu, shu) = StepStar(al, hl, targetBits);
            long neu = 2 * el + shu;
            ulong nhu = hl;

            var (nl, shl) = StepMul(au, hu, targetBits);
            long nel = 2 * eu + shl;
            ulong nhl = hu;

            nu = TrimTail(nu, dropBits);
            nl = TrimTail(nl, dropBits);

            int curBMax = s >= lateS ? bMaxLate : bMax;
            while (nu.Length > curBMax) { nu = CoarsenBy2(nu); nhu *= 2UL; }
            while (nl.Length > curBMax) { nl = CoarsenBy2(nl); nhl *= 2UL; }

            au = nu; eu = neu; hu = nhu;
            al = nl; el = nel; hl = nhl;

            if (s == 10 || s == 15 || s == 20 || s == 21 || s == 22 || s == 23 || s == 24 || s == 25 || s == 30 || s == 40 || s == 50 || s == 58 || s == sTarget)
            {
                BigInteger su = BigInteger.Zero, sl = BigInteger.Zero;
                BigInteger pu = BigInteger.Zero, pl = BigInteger.Zero;
                BigInteger huBig = hu, hlBig = hl;
                for (int I = 0; I < au.Length; I++)
                {
                    BigInteger aVal = au[I];
                    su += aVal;
                    pu += aVal * (huBig * (2 * (BigInteger)I * huBig + huBig + 3) / 2);
                }
                su *= huBig;
                for (int I = 0; I < al.Length; I++)
                {
                    BigInteger aVal = al[I];
                    sl += aVal;
                    pl += aVal * (hlBig * (2 * (BigInteger)I * hlBig + hlBig + 3) / 2);
                }
                sl *= hlBig;

                BigInteger v1 = pu * sl;
                BigInteger v2 = pl * su;
                BigInteger bestP = v1 >= v2 ? v1 : v2;
                long bestE = eu + el;
                string floor15 = ExactFloor15(bestP, bestE, s);
                Console.WriteLine($"s={s,2} (B_u={au.Length,6}, h_u={hu,11}, B_l={al.Length,6}, h_l={hl,11}): certified C_111 > {floor15}  ({sw.ElapsedMilliseconds}ms)");

                if (s == sTarget && outJson != null)
                {
                    string digitsOnly = floor15.Replace(".", "");
                    string json = "{\n"
                        + $"  \"mode\": \"monotone_renorm_cs\",\n"
                        + $"  \"s_target\": {sTarget},\n"
                        + $"  \"B_max\": {bMax},\n"
                        + $"  \"B_max_late\": {bMaxLate},\n"
                        + $"  \"late_s\": {lateS},\n"
                        + $"  \"drop_bits\": {dropBits},\n"
                        + $"  \"target_bits\": {targetBits},\n"
                        + $"  \"claim\": {{\n"
                        + $"    \"B_num\": {digitsOnly},\n"
                        + $"    \"B_den\": 1000000000000000\n"
                        + $"  }},\n"
                        + $"  \"certified_floor_15\": \"{floor15}\",\n"
                        + $"  \"elapsed_ms\": {sw.ElapsedMilliseconds}\n"
                        + "}\n";
                    File.WriteAllText(outJson, json, Encoding.UTF8);
                }
            }
        }
        return 0;
    }
}
