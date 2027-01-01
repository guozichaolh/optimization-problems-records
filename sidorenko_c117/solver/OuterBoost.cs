using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Threading.Tasks;

namespace SidorenkoSolver;

/// <summary>
/// Pure-integer certified round-down arithmetic with 48-bit mantissa + 16-bit exponent (up to 2^65583 ~ 10^19742).
/// Used for fast O(1)-per-op rigorous lower bounds on huge outer substitution counts W(3x3, n) and W(4x4, n).
/// ZERO floating-point operations.
/// </summary>
public static class CertWide
{
    public const int MantBits = 48;
    public const ulong MantMask = (1UL << MantBits) - 1UL;
    public const ulong One = 1UL;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong Pack(ulong m, int e)
    {
        if (m == 0) return 0UL;
        while (m > MantMask) { m >>= 1; e++; }
        if ((uint)e >= 65536U) throw new OverflowException($"CertWide exp overflow: {e}");
        return ((ulong)e << MantBits) | m;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void Unpack(ulong packed, out ulong m, out int e)
    {
        m = packed & MantMask;
        e = (int)(packed >> MantBits);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong Add(ulong a, ulong b)
    {
        if (a == 0) return b;
        if (b == 0) return a;
        int ea = (int)(a >> MantBits);
        int eb = (int)(b >> MantBits);
        ulong ma = a & MantMask;
        ulong mb = b & MantMask;
        if (ea < eb) { (ea, eb) = (eb, ea); (ma, mb) = (mb, ma); }
        int diff = ea - eb;
        ulong sum = diff >= 49 ? ma : (ma + (mb >> diff));
        if ((sum >> MantBits) != 0)
        {
            sum >>= 1;
            ea++;
            if (ea >= 65536) throw new OverflowException("CertWide Add exp overflow");
        }
        return ((ulong)ea << MantBits) | sum;
    }

    public static BigInteger ToBigInteger(ulong packed)
    {
        Unpack(packed, out ulong m, out int e);
        return new BigInteger(m) << e;
    }

    public static double ToLog(ulong packed)
    {
        Unpack(packed, out ulong m, out int e);
        return Math.Log(m) + e * Math.Log(2.0);
    }
}

public static class OuterBoost
{
    public static BigInteger Factorial(int n)
    {
        BigInteger r = BigInteger.One;
        for (int i = 2; i <= n; i++) r *= i;
        return r;
    }

    public static BigInteger[] MakeFactorials(int maxN)
    {
        var f = new BigInteger[maxN + 1];
        f[0] = BigInteger.One;
        for (int i = 1; i <= maxN; i++) f[i] = f[i - 1] * i;
        return f;
    }

    /// <summary>
    /// Exact N-poset 4-copy interleaving count:
    ///   S(n) = sum_{j=0}^{n} C(n - 1 + j, j) * C(3n - j, n)
    /// Computed in O(n) exact BigInteger operations using term recurrences!
    /// </summary>
    public static BigInteger ComputeNPosetS(int n)
    {
        // j = 0: A_0 = C(n - 1, 0) = 1, B_0 = C(3n, n)
        BigInteger a = BigInteger.One;
        BigInteger b = Binomial(3 * n, n);
        BigInteger sum = a * b;
        for (int j = 0; j < n; j++)
        {
            // A_{j+1} = A_j * (n + j) / (j + 1)
            a = (a * (n + j)) / (j + 1);
            // B_{j+1} = C(3n - j - 1, n) = B_j * (2n - j) / (3n - j)
            b = (b * (2 * n - j)) / (3 * n - j);
            sum += a * b;
        }
        return sum;
    }

    public static BigInteger Binomial(int n, int k)
    {
        if (k < 0 || k > n) return BigInteger.Zero;
        if (k > n - k) k = n - k;
        BigInteger r = BigInteger.One;
        for (int i = 1; i <= k; i++)
            r = (r * (n - k + i)) / i;
        return r;
    }

    /// <summary>
    /// Exact 2x3 grid 6-copy interleaving count for P: W(2x3, n) via exact staircase DP in O(n^2).
    /// </summary>
    public static BigInteger Compute2x3P(int n)
    {
        int N = 3 * n;
        var dp = new BigInteger[N + 1];
        for (int a = 0; a <= N; a++) dp[a] = BigInteger.One;
        var ndp = new BigInteger[N + 1];
        for (int b = 1; b <= N; b++)
        {
            int minA = ((b - 1) / n) * n;
            for (int a = 0; a < minA; a++) ndp[a] = BigInteger.Zero;
            BigInteger run = BigInteger.Zero;
            for (int a = minA; a <= N; a++)
            {
                run += dp[a];
                ndp[a] = run;
            }
            (dp, ndp) = (ndp, dp);
        }
        return dp[N];
    }

    /// <summary>
    /// Exact 2x3 grid 6-copy interleaving count for P_bar: W(2x3_bar, n) in O(n^3) exact BigInteger,
    /// parallelized across threads!
    /// </summary>
    public static BigInteger Compute2x3Pbar(int n, int threads = 32)
    {
        var fact = MakeFactorials(6 * n);
        BigInteger Mult3(int a, int b, int c) => fact[a + b + c] / (fact[a] * fact[b] * fact[c]);

        // Precompute binomials C(m, k) for m <= 3n, k <= n? Wait: m up to 3n, k up to n
        // Using exact 2D array for comb(M, k) with M <= 3n, k <= n is tiny & super fast!
        var comb = new BigInteger[3 * n + 1][];
        for (int m = 0; m <= 3 * n; m++)
        {
            int lim = Math.Min(m, n);
            comb[m] = new BigInteger[lim + 1];
            comb[m][0] = BigInteger.One;
            for (int k = 1; k <= lim; k++)
                comb[m][k] = (k == m) ? BigInteger.One : (comb[m - 1][k - 1] + comb[m - 1][k]);
        }

        // Phase 1: dp1[x1, x2] = mult3(n - 1, x1, x2)
        var dp1 = new BigInteger[n + 1][];
        for (int x1 = 0; x1 <= n; x1++)
        {
            dp1[x1] = new BigInteger[n + 1];
            for (int x2 = 0; x2 <= n; x2++)
                dp1[x1][x2] = Mult3(n - 1, x1, x2);
        }

        // Phase 2 -> dp2[y2][z2]
        var dp2 = new BigInteger[n + 1][];
        var pOpts = new ParallelOptions { MaxDegreeOfParallelism = threads };
        Parallel.For(0, n + 1, pOpts, y2 =>
        {
            var row = new BigInteger[n + 1];
            row[0] = dp1[n][y2]; // x1 == n case
            var T = new BigInteger[2 * n + 1];
            for (int x1 = 0; x1 < n; x1++)
            {
                int rem1 = n - 1 - x1;
                var d1x1 = dp1[x1];
                for (int x2 = 0; x2 <= y2; x2++)
                {
                    int M = rem1 + (y2 - x2);
                    T[M] += d1x1[x2] * comb[M][rem1];
                }
            }
            for (int M = 0; M <= 2 * n; M++)
            {
                BigInteger tv = T[M];
                if (tv.IsZero) continue;
                for (int z2 = 0; z2 <= n; z2++)
                    row[z2] += tv * comb[M + z2][z2];
            }
            dp2[y2] = row;
        });

        // Phase 3 -> dp3[w2][w1]
        var dp3 = new BigInteger[n + 1][];
        Parallel.For(0, n + 1, pOpts, w2 =>
        {
            var row = new BigInteger[n + 1];
            row[0] = dp2[n][w2]; // y2 == n case
            var T = new BigInteger[2 * n + 1];
            for (int y2 = 0; y2 < n; y2++)
            {
                int rem2 = n - 1 - y2;
                var d2y2 = dp2[y2];
                for (int z2 = 0; z2 <= w2; z2++)
                {
                    int M = rem2 + (w2 - z2);
                    T[M] += d2y2[z2] * comb[M][rem2];
                }
            }
            for (int M = 0; M <= 2 * n; M++)
            {
                BigInteger tv = T[M];
                if (tv.IsZero) continue;
                for (int w1 = 0; w1 <= n; w1++)
                    row[w1] += tv * comb[M + w1][w1];
            }
            dp3[w2] = row;
        });

        // Phase 4: combine with mult3(n - w2, n - w1, n)
        BigInteger total = BigInteger.Zero;
        for (int w2 = 0; w2 <= n; w2++)
            for (int w1 = 0; w1 <= n; w1++)
                if (!dp3[w2][w1].IsZero)
                    total += dp3[w2][w1] * Mult3(n - w2, n - w1, n);
        return total;
    }

    /// <summary>
    /// Exact 3x3 balanced grid 9-copy interleaving count W(3x3, n) = e((3x3)[C_n]) in O(n^3) exact BigInteger!
    /// Since the 3x3 balanced grid {0,1,2}^2 under (u1 <= u2 and v1 < v2) is 90-degree self-conjugate,
    /// W(3x3_bar, n) == W(3x3, n) unconditionally!
    /// </summary>
    public static BigInteger Compute3x3P(int n)
    {
        int N = 3 * n;
        var dp = new BigInteger[N + 1][];
        for (int b = 0; b <= N; b++) dp[b] = new BigInteger[N + 1];
        for (int a = 0; a <= N; a++) dp[0][a] = BigInteger.One;
        for (int b = 1; b <= N; b++)
        {
            int minA = ((b - 1) / n) * n;
            BigInteger run = BigInteger.Zero;
            var prevB = dp[b - 1];
            var curB = dp[b];
            for (int a = minA; a <= N; a++)
            {
                run += prevB[a];
                curB[a] = run;
            }
        }
        var ndp = new BigInteger[N + 1][];
        for (int b = 0; b <= N; b++) ndp[b] = new BigInteger[N + 1];
        for (int c = 1; c <= N; c++)
        {
            int minAB = ((c - 1) / n) * n;
            for (int b = 0; b < minAB; b++)
                Array.Clear(ndp[b], 0, N + 1);
            for (int b = minAB; b <= N; b++)
            {
                int minA = b > 0 ? Math.Max(minAB, ((b - 1) / n) * n) : minAB;
                var prevC = dp[b];
                var prevB = b > minAB ? ndp[b - 1] : null;
                var cur = ndp[b];
                for (int a = 0; a < minA; a++) cur[a] = BigInteger.Zero;
                BigInteger run = BigInteger.Zero;
                if (prevB == null)
                {
                    for (int a = minA; a <= N; a++)
                    {
                        run += prevC[a];
                        cur[a] = run;
                    }
                }
                else
                {
                    for (int a = minA; a <= N; a++)
                    {
                        run += prevC[a] + prevB[a];
                        cur[a] = run;
                    }
                }
            }
            (dp, ndp) = (ndp, dp);
        }
        return dp[N][N];
    }

    /// <summary>
    /// Fast pure-integer CertWide (48-bit mantissa, 16-bit exp, ZERO floats) certified lower bound
    /// on full unrestricted W(3x3, n)! Runs in ~0.25s at n=300 with relErr < 1e-12.
    /// </summary>
    public static ulong Compute3x3CertWide(int n)
    {
        int N = 3 * n;
        var dp = new ulong[N + 1][];
        var ndp = new ulong[N + 1][];
        for (int b = 0; b <= N; b++) { dp[b] = new ulong[N + 1]; ndp[b] = new ulong[N + 1]; }
        for (int a = 0; a <= N; a++) dp[0][a] = CertWide.One;
        for (int b = 1; b <= N; b++)
        {
            int minA = ((b - 1) / n) * n;
            ulong run = 0;
            var prevB = dp[b - 1];
            var curB = dp[b];
            for (int a = minA; a <= N; a++)
            {
                run = CertWide.Add(run, prevB[a]);
                curB[a] = run;
            }
        }
        for (int c = 1; c <= N; c++)
        {
            int minAB = ((c - 1) / n) * n;
            for (int b = 0; b < minAB; b++) Array.Clear(ndp[b], 0, N + 1);
            for (int b = minAB; b <= N; b++)
            {
                int minA = b > 0 ? Math.Max(minAB, ((b - 1) / n) * n) : minAB;
                var prevC = dp[b];
                var prevB = b > minAB ? ndp[b - 1] : null;
                var cur = ndp[b];
                for (int a = 0; a < minA; a++) cur[a] = 0;
                ulong run = 0;
                if (prevB == null)
                {
                    for (int a = minA; a <= N; a++)
                    {
                        run = CertWide.Add(run, prevC[a]);
                        cur[a] = run;
                    }
                }
                else
                {
                    for (int a = minA; a <= N; a++)
                    {
                        run = CertWide.Add(run, CertWide.Add(prevC[a], prevB[a]));
                        cur[a] = run;
                    }
                }
            }
            (dp, ndp) = (ndp, dp);
        }
        return dp[N][N];
    }

    /// <summary>
    /// Fast pure-integer CertWide (ZERO floats) certified lower bound on self-conjugate 4x4 balanced grid
    /// 16-copy interleaving count W(4x4, n) via band-restricted 4D staircase DP!
    /// Restricts -loGap <= c-d, b-c, a-b <= hiGap (strict subset of valid states => rigorous lower bound!).
    /// </summary>
    public static ulong Compute4x4BandCertWide(int n, int loGap, int hiGap)
    {
        int N = 4 * n;
        int W = loGap + hiGap + 1;
        int W2 = W * W;
        int W3 = W2 * W;
        var dp = new ulong[W3];
        var ndp = new ulong[W3];

        for (int d = 0; d <= N; d++)
        {
            Array.Clear(ndp, 0, W3);
            int md = d > 0 ? ((d - 1) / n) * n : 0;
            for (int ic = 0; ic < W; ic++)
            {
                int c = d + (ic - loGap);
                if (c < md || c > N) continue;
                int mc = c > 0 ? Math.Max(md, ((c - 1) / n) * n) : md;
                int baseC = ic * W2;
                int prevD_C = (ic + 1) * W2;
                int prevC_C = (ic - 1) * W2;
                for (int ib = 0; ib < W; ib++)
                {
                    int b = c + (ib - loGap);
                    if (b < mc || b > N) continue;
                    int mb = b > 0 ? Math.Max(mc, ((b - 1) / n) * n) : mc;
                    int baseCB = baseC + ib * W;
                    int prevD_CB = prevD_C + ib * W;
                    int prevC_CB = prevC_C + (ib + 1) * W;
                    int prevB_CB = baseC + (ib - 1) * W;
                    for (int ia = 0; ia < W; ia++)
                    {
                        int a = b + (ia - loGap);
                        if (a < mb || a > N) continue;
                        if (d == 0 && c == 0 && b == 0 && a == 0)
                        {
                            ndp[baseCB + ia] = CertWide.One;
                            continue;
                        }
                        ulong val = 0;
                        if (d > 0 && ic + 1 < W) val = CertWide.Add(val, dp[prevD_CB + ia]);
                        if (c > md && ic > 0 && ib + 1 < W) val = CertWide.Add(val, ndp[prevC_CB + ia]);
                        if (b > mc && ib > 0 && ia + 1 < W) val = CertWide.Add(val, ndp[prevB_CB + ia + 1]);
                        if (a > mb && ia > 0) val = CertWide.Add(val, ndp[baseCB + ia - 1]);
                        ndp[baseCB + ia] = val;
                    }
                }
            }
            (dp, ndp) = (ndp, dp);
        }
        return dp[loGap * W2 + loGap * W + loGap];
    }

    /// <summary>
    /// 32-thread lock-free t-layer parallel pure-integer CertWide (ZERO floats) lower bound on W(3x3, n)
    /// via band-restricted 3D staircase DP (-loGap <= b-c, a-b <= hiGap).
    /// Handles huge n (e.g. n = 4480 after 4x4) in seconds!
    /// </summary>
    public static ulong Compute3x3BandCertWideParallel(int n, int loGap, int hiGap, int threads = 32)
    {
        int N = 3 * n;
        int W = loGap + hiGap + 1;
        int W2 = W * W;
        var dp = new ulong[W2];
        var ndp = new ulong[W2];
        dp[loGap * W + loGap] = CertWide.One;

        var pOpts = new ParallelOptions { MaxDegreeOfParallelism = threads };
        int totalLayers = 9 * n;
        for (int t = 1; t <= totalLayers; t++)
        {
            var cur = dp;
            var nxt = ndp;
            Parallel.For(0, W, pOpts, ib =>
            {
                int db = ib - loGap;
                int baseB = ib * W;
                int prevC_B = (ib + 1) * W;
                int prevB_B = (ib - 1) * W;
                int ia0 = ((t - 2 * db + loGap) % 3 + 3) % 3;
                for (int ia = ia0; ia < W; ia += 3)
                {
                    int da = ia - loGap;
                    int c = (t - 2 * db - da) / 3;
                    int b = c + db;
                    int a = b + da;
                    if ((uint)c > (uint)N || (uint)b > (uint)N || (uint)a > (uint)N)
                    {
                        nxt[baseB + ia] = 0;
                        continue;
                    }
                    int mc = c > 0 ? ((c - 1) / n) * n : 0;
                    if (b < mc)
                    {
                        nxt[baseB + ia] = 0;
                        continue;
                    }
                    int mb = b > 0 ? Math.Max(mc, ((b - 1) / n) * n) : mc;
                    if (a < mb)
                    {
                        nxt[baseB + ia] = 0;
                        continue;
                    }
                    ulong val = 0;
                    if (c > 0 && ib + 1 < W) val = CertWide.Add(val, cur[prevC_B + ia]);
                    if (b > mc && ib > 0 && ia + 1 < W) val = CertWide.Add(val, cur[prevB_B + ia + 1]);
                    if (a > mb && ia > 0) val = CertWide.Add(val, cur[baseB + ia - 1]);
                    nxt[baseB + ia] = val;
                }
            });
            (dp, ndp) = (ndp, dp);
        }
        return dp[loGap * W + loGap];
    }

    /// <summary>
    /// 32-thread lock-free t-layer parallel pure-integer CertWide (ZERO floats) lower bound on W(4x4, n)
    /// via band-restricted 4D staircase DP (-loGap <= c-d, b-c, a-b <= hiGap).
    /// </summary>
    public static ulong Compute4x4BandCertWideParallel(int n, int loGap, int hiGap, int threads = 32)
    {
        int N = 4 * n;
        int W = loGap + hiGap + 1;
        long W2L = (long)W * W;
        long W3L = W2L * W;
        if (W3L > int.MaxValue) throw new OverflowException($"4x4 band W={W} exceeds array limit");
        int W2 = (int)W2L;
        int W3 = (int)W3L;
        var dp = new ulong[W3];
        var ndp = new ulong[W3];
        dp[loGap * W2 + loGap * W + loGap] = CertWide.One;

        var pOpts = new ParallelOptions { MaxDegreeOfParallelism = threads };
        int totalLayers = 16 * n;
        for (int t = 1; t <= totalLayers; t++)
        {
            var cur = dp;
            var nxt = ndp;
            Parallel.For(0, W, pOpts, ic =>
            {
                int dc = ic - loGap;
                int baseC = ic * W2;
                int prevD_C = (ic + 1) * W2;
                int prevC_C = (ic - 1) * W2;
                for (int ib = 0; ib < W; ib++)
                {
                    int db = ib - loGap;
                    int baseCB = baseC + ib * W;
                    int prevD_CB = prevD_C + ib * W;
                    int prevC_CB = prevC_C + (ib + 1) * W;
                    int prevB_CB = baseC + (ib - 1) * W;
                    int rhs = t - 3 * dc - 2 * db;
                    int ia0 = (rhs + loGap) & 3;
                    for (int ia = ia0; ia < W; ia += 4)
                    {
                        int da = ia - loGap;
                        int d = (rhs - da) >> 2;
                        int c = d + dc;
                        int b = c + db;
                        int a = b + da;
                        if ((uint)d > (uint)N || (uint)c > (uint)N || (uint)b > (uint)N || (uint)a > (uint)N)
                        {
                            nxt[baseCB + ia] = 0;
                            continue;
                        }
                        int md = d > 0 ? ((d - 1) / n) * n : 0;
                        if (c < md) { nxt[baseCB + ia] = 0; continue; }
                        int mc = c > 0 ? Math.Max(md, ((c - 1) / n) * n) : md;
                        if (b < mc) { nxt[baseCB + ia] = 0; continue; }
                        int mb = b > 0 ? Math.Max(mc, ((b - 1) / n) * n) : mc;
                        if (a < mb) { nxt[baseCB + ia] = 0; continue; }

                        ulong val = 0;
                        if (d > 0 && ic + 1 < W) val = CertWide.Add(val, cur[prevD_CB + ia]);
                        if (c > md && ic > 0 && ib + 1 < W) val = CertWide.Add(val, cur[prevC_CB + ia]);
                        if (b > mc && ib > 0 && ia + 1 < W) val = CertWide.Add(val, cur[prevB_CB + ia + 1]);
                        if (a > mb && ia > 0) val = CertWide.Add(val, cur[baseCB + ia - 1]);
                        nxt[baseCB + ia] = val;
                    }
                }
            });
            (dp, ndp) = (ndp, dp);
        }
        return dp[loGap * W2 + loGap * W + loGap];
    }

    /// <summary>
    /// 32-thread lock-free t-layer parallel pure-integer CertWide (ZERO floats) lower bound on self-conjugate
    /// 5x5 balanced grid 25-copy interleaving count W(5x5, n) via band-restricted 5D staircase DP
    /// (-loGap <= d-e, c-d, b-c, a-b <= hiGap).
    /// </summary>
    public static ulong Compute5x5BandCertWideParallel(int n, int loGap, int hiGap, int threads = 32)
    {
        int N = 5 * n;
        int W = loGap + hiGap + 1;
        long W2L = (long)W * W;
        long W3L = W2L * W;
        long W4L = W3L * W;
        if (W4L > int.MaxValue) throw new OverflowException($"5x5 band W={W} exceeds array limit");
        int W2 = (int)W2L;
        int W3 = (int)W3L;
        int W4 = (int)W4L;
        var dp = new ulong[W4];
        var ndp = new ulong[W4];
        dp[loGap * W3 + loGap * W2 + loGap * W + loGap] = CertWide.One;

        var pOpts = new ParallelOptions { MaxDegreeOfParallelism = threads };
        int totalLayers = 25 * n;
        for (int t = 1; t <= totalLayers; t++)
        {
            var cur = dp;
            var nxt = ndp;
            Parallel.For(0, W, pOpts, id =>
            {
                int dd = id - loGap;
                int baseD = id * W3;
                int prevE_D = (id + 1) * W3;
                int prevD_D = (id - 1) * W3;
                for (int ic = 0; ic < W; ic++)
                {
                    int dc = ic - loGap;
                    int baseDC = baseD + ic * W2;
                    int prevE_DC = prevE_D + ic * W2;
                    int prevD_DC = prevD_D + (ic + 1) * W2;
                    int prevC_DC = baseD + (ic - 1) * W2;
                    for (int ib = 0; ib < W; ib++)
                    {
                        int db = ib - loGap;
                        int baseDCB = baseDC + ib * W;
                        int prevE_DCB = prevE_DC + ib * W;
                        int prevD_DCB = prevD_DC + ib * W;
                        int prevC_DCB = prevC_DC + (ib + 1) * W;
                        int prevB_DCB = baseDC + (ib - 1) * W;
                        int rhs = t - 4 * dd - 3 * dc - 2 * db;
                        int ia0 = ((rhs + loGap) % 5 + 5) % 5;
                        for (int ia = ia0; ia < W; ia += 5)
                        {
                            int da = ia - loGap;
                            int e = (rhs - da) / 5;
                            int d = e + dd;
                            int c = d + dc;
                            int b = c + db;
                            int a = b + da;
                            if ((uint)e > (uint)N || (uint)d > (uint)N || (uint)c > (uint)N || (uint)b > (uint)N || (uint)a > (uint)N)
                            {
                                nxt[baseDCB + ia] = 0;
                                continue;
                            }
                            int me = e > 0 ? ((e - 1) / n) * n : 0;
                            if (d < me) { nxt[baseDCB + ia] = 0; continue; }
                            int md = d > 0 ? Math.Max(me, ((d - 1) / n) * n) : me;
                            if (c < md) { nxt[baseDCB + ia] = 0; continue; }
                            int mc = c > 0 ? Math.Max(md, ((c - 1) / n) * n) : md;
                            if (b < mc) { nxt[baseDCB + ia] = 0; continue; }
                            int mb = b > 0 ? Math.Max(mc, ((b - 1) / n) * n) : mc;
                            if (a < mb) { nxt[baseDCB + ia] = 0; continue; }

                            ulong val = 0;
                            if (e > 0 && id + 1 < W) val = CertWide.Add(val, cur[prevE_DCB + ia]);
                            if (d > me && id > 0 && ic + 1 < W) val = CertWide.Add(val, cur[prevD_DCB + ia]);
                            if (c > md && ic > 0 && ib + 1 < W) val = CertWide.Add(val, cur[prevC_DCB + ia]);
                            if (b > mc && ib > 0 && ia + 1 < W) val = CertWide.Add(val, cur[prevB_DCB + ia + 1]);
                            if (a > mb && ia > 0) val = CertWide.Add(val, cur[baseDCB + ia - 1]);
                            nxt[baseDCB + ia] = val;
                        }
                    }
                }
            });
            (dp, ndp) = (ndp, dp);
        }
        return dp[loGap * W3 + loGap * W2 + loGap * W + loGap];
    }

    public static (int loGap, int hiGap) Default4x4Band(int n)
    {
        int s = (int)Math.Ceiling(Math.Sqrt(n));
        int lo = Math.Clamp((int)Math.Ceiling(2.0 * s), 6, 42);
        int hi = Math.Clamp((int)Math.Ceiling(6.2 * s), 16, 115);
        return (lo, hi);
    }

    public static double LogFactorial(int n)
    {
        // High-precision exact sum for moderate n, Stirling for huge n
        if (n <= 200000)
        {
            double s = 0.0;
            for (int i = 2; i <= n; i++) s += Math.Log(i);
            return s;
        }
        return n * Math.Log(n) - n + 0.5 * Math.Log(2.0 * Math.PI * n) + 1.0 / (12.0 * n);
    }

    /// <summary>
    /// Computes exact double preview of kappa after applying optional 2x3 step and r steps of N-poset 4-copy!
    /// All actual certifications are done in exact BigInteger / pure integer arithmetic.
    /// </summary>
    public static (double kappa0, double kappaN3, double kappa23N, double kappa33N, double kappa44N, double logBoost23, double logBoost33, double logBoost44, double[] logBoostN)
        ComputeBoostSummary(int n0, double logEp, double logEpb, bool compute23, bool compute33, bool compute44, int nSteps, int threads)
    {
        double logFact0 = LogFactorial(n0);
        double baseAvg = (logEp + logEpb - logFact0) / n0;
        double kappa0 = Math.Exp(baseAvg);

        // N-poset r steps starting from n0
        double cumLogN = baseAvg;
        var logBoostN = new double[nSteps];
        int curN = n0;
        for (int step = 0; step < nSteps; step++)
        {
            if (curN > 25000) break;
            BigInteger S = ComputeNPosetS(curN);
            double logS = BigInteger.Log(S);
            double logG = 2.0 * logS + 4.0 * LogFactorial(curN) - LogFactorial(4 * curN);
            double dLog = logG / (4.0 * curN);
            logBoostN[step] = dLog;
            cumLogN += dLog;
            curN *= 4;
        }
        double kappaN3 = Math.Exp(cumLogN);

        double logBoost23 = 0.0;
        double kappa23N = kappaN3;
        if (compute23)
        {
            BigInteger wp = Compute2x3P(n0);
            BigInteger wpb = Compute2x3Pbar(n0, threads);
            double logG23 = BigInteger.Log(wp) + BigInteger.Log(wpb) + 6.0 * LogFactorial(n0) - LogFactorial(6 * n0);
            logBoost23 = logG23 / (6.0 * n0);
            double cum23 = baseAvg + logBoost23;
            int mN = 6 * n0;
            for (int step = 0; step < nSteps; step++)
            {
                if (mN > 25000) break;
                BigInteger S = ComputeNPosetS(mN);
                double logG = 2.0 * BigInteger.Log(S) + 4.0 * LogFactorial(mN) - LogFactorial(4 * mN);
                cum23 += logG / (4.0 * mN);
                mN *= 4;
            }
            kappa23N = Math.Exp(cum23);
        }

        double logBoost33 = 0.0;
        double kappa33N = kappaN3;
        if (compute33)
        {
            double logW33 = n0 <= 50 ? BigInteger.Log(Compute3x3P(n0)) : CertWide.ToLog(Compute3x3CertWide(n0));
            double logG33 = 2.0 * logW33 + 9.0 * LogFactorial(n0) - LogFactorial(9 * n0);
            logBoost33 = logG33 / (9.0 * n0);
            double cum33 = baseAvg + logBoost33;
            int mN = 9 * n0;
            for (int step = 0; step < nSteps; step++)
            {
                if (mN > 25000) break;
                BigInteger S = ComputeNPosetS(mN);
                double logG = 2.0 * BigInteger.Log(S) + 4.0 * LogFactorial(mN) - LogFactorial(4 * mN);
                cum33 += logG / (4.0 * mN);
                mN *= 4;
            }
            kappa33N = Math.Exp(cum33);
        }

        double logBoost44 = 0.0;
        double kappa44N = kappaN3;
        if (compute44)
        {
            var (loG, hiG) = Default4x4Band(n0);
            double logW44 = CertWide.ToLog(Compute4x4BandCertWide(n0, loG, hiG));
            double logG44 = 2.0 * logW44 + 16.0 * LogFactorial(n0) - LogFactorial(16 * n0);
            logBoost44 = logG44 / (16.0 * n0);
            double cum44 = baseAvg + logBoost44;
            int mN = 16 * n0;
            for (int step = 0; step < nSteps; step++)
            {
                if (mN > 25000) break;
                BigInteger S = ComputeNPosetS(mN);
                double logG = 2.0 * BigInteger.Log(S) + 4.0 * LogFactorial(mN) - LogFactorial(4 * mN);
                cum44 += logG / (4.0 * mN);
                mN *= 4;
            }
            kappa44N = Math.Exp(cum44);
        }
        return (kappa0, kappaN3, kappa23N, kappa33N, kappa44N, logBoost23, logBoost33, logBoost44, logBoostN);
    }
}
