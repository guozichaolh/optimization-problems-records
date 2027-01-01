using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Threading;
using System.Threading.Tasks;

namespace SidorenkoSolver;

/// <summary>
/// 100% pure-integer certified round-down arithmetic (64-bit packed):
///   bits 0..51 : 52-bit unsigned integer mantissa M in [0, 2^52 - 1]
///   bits 52..63: 12-bit unsigned integer exponent E in [0, 4095]
/// ZERO floating-point operations. Every shift is integer floor division (>>),
/// rigorously guaranteeing Value(Add(a,b)) <= Value(a)+Value(b) and Value(Mul(a,b)) <= Value(a)*Value(b).
/// </summary>
public static class CertLow
{
    public const int MantBits = 52;
    public const ulong MantMask = (1UL << MantBits) - 1UL;
    public const ulong One = 1UL;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong Pack(ulong m, int e)
    {
        if (m == 0) return 0UL;
        while (m > MantMask)
        {
            m >>= 1;
            e++;
        }
        if ((uint)e >= 4096U) throw new OverflowException($"CertLow exponent overflow: {e}");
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
        if (ea < eb)
        {
            (ea, eb) = (eb, ea);
            (ma, mb) = (mb, ma);
        }
        int diff = ea - eb;
        ulong sum = diff >= 53 ? ma : (ma + (mb >> diff));
        if ((sum >> MantBits) != 0)
        {
            sum >>= 1;
            ea++;
            if (ea >= 4096) throw new OverflowException("CertLow Add exponent overflow");
        }
        return ((ulong)ea << MantBits) | sum;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong Mul(ulong a, ulong b)
    {
        if (a == 0 || b == 0) return 0UL;
        int ea = (int)(a >> MantBits);
        int eb = (int)(b >> MantBits);
        ulong ma = a & MantMask;
        ulong mb = b & MantMask;
        UInt128 prod = (UInt128)ma * mb;
        int e = ea + eb;
        ulong hi = (ulong)(prod >> 64);
        int bitLen = hi != 0
            ? 64 + (64 - BitOperations.LeadingZeroCount(hi))
            : 64 - BitOperations.LeadingZeroCount((ulong)prod);
        if (bitLen > MantBits)
        {
            int shift = bitLen - MantBits;
            prod >>= shift;
            e += shift;
        }
        if (e >= 4096) throw new OverflowException($"CertLow Mul exponent overflow: {e}");
        return ((ulong)e << MantBits) | (ulong)prod;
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

/// <summary>
/// Ultra-compact 32-bit pure-integer certified round-down arithmetic (4 bytes/state!):
///   bits 0..20 : 21-bit unsigned integer mantissa M in [0, 2^21 - 1]
///   bits 21..31: 11-bit unsigned integer exponent E in [0, 2047] (up to 2^2047 ~ 10^616!)
/// Every shift is exact unsigned integer floor division (>>).
/// </summary>
public static class CertLow32
{
    public const int MantBits = 21;
    public const uint MantMask = (1U << MantBits) - 1U;
    public const uint One = 1U;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint Add(uint a, uint b)
    {
        if (a == 0) return b;
        if (b == 0) return a;
        int ea = (int)(a >> MantBits);
        int eb = (int)(b >> MantBits);
        uint ma = a & MantMask;
        uint mb = b & MantMask;
        if (ea < eb)
        {
            (ea, eb) = (eb, ea);
            (ma, mb) = (mb, ma);
        }
        int diff = ea - eb;
        uint sum = diff >= 22 ? ma : (ma + (mb >> diff));
        if ((sum >> MantBits) != 0)
        {
            sum >>= 1;
            ea++;
            if (ea >= 2048) throw new OverflowException("CertLow32 Add exponent overflow");
        }
        return ((uint)ea << MantBits) | sum;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong ToCertLow64(uint a)
    {
        if (a == 0) return 0UL;
        ulong m = a & MantMask;
        int e = (int)(a >> MantBits);
        return CertLow.Pack(m, e);
    }
}

/// <summary>
/// Compact dense storage for a finished DP layer (ZERO empty hash slots!).
/// Key is 96-bit (Lo: ulong, Hi: uint) -> 12 bytes/key (supports up to 19 chains x 5 bits = 95 bits!).
/// Value is either ulong (8B, 14-digit precision) or uint (4B, 6-digit precision).
/// </summary>
public sealed class DenseShard
{
    public ulong[] Lo;
    public uint[] Hi;
    public ulong[]? Val64;
    public uint[]? Val32;
    public int Count;

    public DenseShard(int count, bool use32)
    {
        Count = count;
        Lo = new ulong[count];
        Hi = new uint[count];
        if (use32) Val32 = new uint[count];
        else Val64 = new ulong[count];
    }
}

/// <summary>
/// Open-addressed linear-probing shard table with zero struct padding:
///   Lo[cap] (8B) + Hi[cap] (4B) + Val64[cap] (8B) = 20 bytes/slot (or 16 bytes/slot in Val32 mode!)
/// Empty sentinel: Hi[slot] == uint.MaxValue.
/// </summary>
public sealed class ShardTable96
{
    private const uint EmptyHi = uint.MaxValue;
    public ulong[] Lo;
    public uint[] Hi;
    public ulong[]? Val64;
    public uint[]? Val32;
    public readonly bool Use32;
    public int Mask;
    public int Count;
    private int _growAt;

    public ShardTable96(int initialCapPow2, bool use32)
    {
        Use32 = use32;
        int cap = Math.Max(16, initialCapPow2);
        Lo = new ulong[cap];
        Hi = new uint[cap];
        Array.Fill(Hi, EmptyHi);
        if (use32) Val32 = new uint[cap];
        else Val64 = new ulong[cap];
        Mask = cap - 1;
        Count = 0;
        _growAt = (int)(cap * 0.84);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static ulong Hash96(ulong lo, uint hi)
    {
        ulong h = lo ^ ((ulong)hi * 0x9E3779B97F4A7C15UL);
        h ^= h >> 30;
        h *= 0xBF58476D1CE4E5B9UL;
        h ^= h >> 27;
        h *= 0x94D049BB133111EBUL;
        h ^= h >> 31;
        return h;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void AddValue64(ulong lo, uint hi, ulong val)
    {
        if (Count >= _growAt) Grow();
        int mask = Mask;
        int slot = (int)(Hash96(lo, hi) & (uint)mask);
        var arrHi = Hi;
        var arrLo = Lo;
        var arrVal = Val64!;
        while (true)
        {
            uint h = arrHi[slot];
            if (h == hi && arrLo[slot] == lo)
            {
                arrVal[slot] = CertLow.Add(arrVal[slot], val);
                return;
            }
            if (h == EmptyHi)
            {
                arrLo[slot] = lo;
                arrHi[slot] = hi;
                arrVal[slot] = val;
                Count++;
                return;
            }
            slot = (slot + 1) & mask;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void AddValue32(ulong lo, uint hi, uint val)
    {
        if (Count >= _growAt) Grow();
        int mask = Mask;
        int slot = (int)(Hash96(lo, hi) & (uint)mask);
        var arrHi = Hi;
        var arrLo = Lo;
        var arrVal = Val32!;
        while (true)
        {
            uint h = arrHi[slot];
            if (h == hi && arrLo[slot] == lo)
            {
                arrVal[slot] = CertLow32.Add(arrVal[slot], val);
                return;
            }
            if (h == EmptyHi)
            {
                arrLo[slot] = lo;
                arrHi[slot] = hi;
                arrVal[slot] = val;
                Count++;
                return;
            }
            slot = (slot + 1) & mask;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryGetValueAs64(ulong lo, uint hi, out ulong val64)
    {
        int mask = Mask;
        int slot = (int)(Hash96(lo, hi) & (uint)mask);
        var arrHi = Hi;
        var arrLo = Lo;
        while (true)
        {
            uint h = arrHi[slot];
            if (h == hi && arrLo[slot] == lo)
            {
                val64 = Use32 ? CertLow32.ToCertLow64(Val32![slot]) : Val64![slot];
                return true;
            }
            if (h == EmptyHi)
            {
                val64 = 0;
                return false;
            }
            slot = (slot + 1) & mask;
        }
    }

    public DenseShard CompactAndRelease()
    {
        var dense = new DenseShard(Count, Use32);
        var arrHi = Hi;
        var arrLo = Lo;
        int dst = 0;
        if (Use32)
        {
            var srcV = Val32!;
            var dstV = dense.Val32!;
            for (int i = 0; i < arrHi.Length; i++)
            {
                if (arrHi[i] != EmptyHi)
                {
                    dense.Lo[dst] = arrLo[i];
                    dense.Hi[dst] = arrHi[i];
                    dstV[dst] = srcV[i];
                    dst++;
                }
            }
        }
        else
        {
            var srcV = Val64!;
            var dstV = dense.Val64!;
            for (int i = 0; i < arrHi.Length; i++)
            {
                if (arrHi[i] != EmptyHi)
                {
                    dense.Lo[dst] = arrLo[i];
                    dense.Hi[dst] = arrHi[i];
                    dstV[dst] = srcV[i];
                    dst++;
                }
            }
        }
        Lo = Array.Empty<ulong>();
        Hi = Array.Empty<uint>();
        Val64 = null;
        Val32 = null;
        return dense;
    }

    private void Grow()
    {
        int newCap = Lo.Length * 2;
        var newLo = new ulong[newCap];
        var newHi = new uint[newCap];
        Array.Fill(newHi, EmptyHi);
        int newMask = newCap - 1;
        var oldLo = Lo;
        var oldHi = Hi;
        if (Use32)
        {
            var oldV = Val32!;
            var newV = new uint[newCap];
            for (int i = 0; i < oldHi.Length; i++)
            {
                uint h = oldHi[i];
                if (h != EmptyHi)
                {
                    ulong l = oldLo[i];
                    int slot = (int)(Hash96(l, h) & (uint)newMask);
                    while (newHi[slot] != EmptyHi) slot = (slot + 1) & newMask;
                    newLo[slot] = l;
                    newHi[slot] = h;
                    newV[slot] = oldV[i];
                }
            }
            Val32 = newV;
        }
        else
        {
            var oldV = Val64!;
            var newV = new ulong[newCap];
            for (int i = 0; i < oldHi.Length; i++)
            {
                uint h = oldHi[i];
                if (h != EmptyHi)
                {
                    ulong l = oldLo[i];
                    int slot = (int)(Hash96(l, h) & (uint)newMask);
                    while (newHi[slot] != EmptyHi) slot = (slot + 1) & newMask;
                    newLo[slot] = l;
                    newHi[slot] = h;
                    newV[slot] = oldV[i];
                }
            }
            Val64 = newV;
        }
        Lo = newLo;
        Hi = newHi;
        Mask = newMask;
        _growAt = (int)(newCap * 0.84);
    }
}

public sealed class DpResult
{
    public ulong CertPacked;
    public ulong CertMant;
    public int CertExp;
    public BigInteger? ExactCount;
    public long MaxLayerStates;
    public long TotalTransitions;
    public double Seconds;
    public bool UsedMitm;
    public bool UsedVal32;
}

public static class CertifiedDpEngine
{
    private const int NumShards = 512;
    private const int ShardShift = 55; // top 9 bits of 64-bit hash -> 0..511!

    public static DpResult CountCertifiedLowerBound(
        Poset2D poset, int threads = 32, bool useMitm = true, bool verbose = false, bool useVal32 = false)
    {
        int n = poset.N;
        int w = poset.Width;
        int bpc = poset.BitsPerChain;
        // Pack each chain cleanly into either Lo (bits 0..63) or Hi (bits 0..31) WITHOUT crossing the 64-bit boundary!
        // Compute per-chain bit offsets:
        int chainsInLo = 64 / bpc;
        int chainsInHi = 31 / bpc; // reserve bit 31 (so Hi never hits uint.MaxValue sentinel!)
        if (w > chainsInLo + chainsInHi)
            throw new InvalidOperationException($"State key exceeds 95 bits (w={w}, bpc={bpc}, maxW={chainsInLo + chainsInHi})");

        bool doMitm = useMitm && poset.IsDualSymmetric;
        int targetLayer = doMitm ? (n / 2) : n;

        uint hMask = (1U << bpc) - 1U;
        int[] bitOff = new int[w];
        bool[] inHi = new bool[w];
        ulong[] incLo = new ulong[w];
        uint[] incHi = new uint[w];
        for (int c = 0; c < w; c++)
        {
            if (c < chainsInLo)
            {
                inHi[c] = false;
                bitOff[c] = c * bpc;
                incLo[c] = 1UL << bitOff[c];
            }
            else
            {
                inHi[c] = true;
                bitOff[c] = (c - chainsInLo) * bpc;
                incHi[c] = 1U << bitOff[c];
            }
        }
        int[] chainLens = poset.ChainLens;
        var reqs = poset.Reqs;

        var sw = Stopwatch.StartNew();

        // Start with layer 0 as a compact DenseShard array
        var curDense = new DenseShard[NumShards];
        int s0 = (int)(ShardTable96.Hash96(0UL, 0U) >> ShardShift);
        for (int s = 0; s < NumShards; s++)
            curDense[s] = new DenseShard(s == s0 ? 1 : 0, useVal32);
        curDense[s0].Lo[0] = 0UL;
        curDense[s0].Hi[0] = 0U;
        if (useVal32) curDense[s0].Val32![0] = CertLow32.One;
        else curDense[s0].Val64![0] = CertLow.One;

        ShardTable96[]? finalTables = null;
        long prevTotal = 1;
        long curTotal = 1;
        long maxLayerStates = 1;
        long totalTrans = 0;

        var shardLocks = new object[NumShards];
        for (int s = 0; s < NumShards; s++) shardLocks[s] = new object();
        var pOpts = new ParallelOptions { MaxDegreeOfParallelism = threads };

        for (int step = 0; step < targetLayer; step++)
        {
            // Smart growth-ratio predictor avoids 3x-4x hash table over-allocation near middle layers!
            double growth = step == 0 ? 4.0 : Math.Clamp((double)curTotal / Math.Max(1L, prevTotal), 1.01, 1.85);
            double estNext = curTotal * growth;
            int estSlotsPerShard = Math.Max(16, (int)((estNext / 0.81) / NumShards));
            int initPow2 = 16;
            while (initPow2 < estSlotsPerShard) initPow2 <<= 1;

            var nextShards = new ShardTable96[NumShards];
            for (int s = 0; s < NumShards; s++) nextShards[s] = new ShardTable96(initPow2, useVal32);

            long layerTrans = 0;
            const int BatchCap = 16;

            Parallel.For(0, NumShards, pOpts,
                () => (
                    bufLo: CreateBatchUlong(NumShards, BatchCap),
                    bufHi: CreateBatchUint(NumShards, BatchCap),
                    bufV64: useVal32 ? null : CreateBatchUlong(NumShards, BatchCap),
                    bufV32: useVal32 ? CreateBatchUint(NumShards, BatchCap) : null,
                    bufCnt: new int[NumShards],
                    heights: new int[w],
                    localTrans: 0L
                ),
                (srcShard, _, tls) =>
                {
                    var dense = curDense[srcShard];
                    int cnt = dense.Count;
                    if (cnt == 0) return tls;
                    var dLo = dense.Lo;
                    var dHi = dense.Hi;
                    var dV64 = dense.Val64;
                    var dV32 = dense.Val32;
                    int[] h = tls.heights;
                    var bufLo = tls.bufLo;
                    var bufHi = tls.bufHi;
                    var bufV64 = tls.bufV64;
                    var bufV32 = tls.bufV32;
                    var bufCnt = tls.bufCnt;

                    for (int idx = 0; idx < cnt; idx++)
                    {
                        ulong lo = dLo[idx];
                        uint hi = dHi[idx];
                        ulong v64 = useVal32 ? 0UL : dV64![idx];
                        uint v32 = useVal32 ? dV32![idx] : 0U;

                        // Fast 64-bit / 32-bit direct register unpack!
                        for (int c = 0; c < chainsInLo && c < w; c++)
                            h[c] = (int)((lo >> bitOff[c]) & hMask);
                        for (int c = chainsInLo; c < w; c++)
                            h[c] = (int)((hi >> bitOff[c]) & hMask);

                        for (int c = 0; c < w; c++)
                        {
                            int hc = h[c];
                            if (hc >= chainLens[c]) continue;
                            var rlist = reqs[c][hc];
                            bool ok = true;
                            for (int r = 0; r < rlist.Length; r++)
                            {
                                if (h[rlist[r].Chain] < rlist[r].MinHeight)
                                {
                                    ok = false;
                                    break;
                                }
                            }
                            if (!ok) continue;

                            ulong nlo = lo + incLo[c];
                            uint nhi = hi + incHi[c];
                            int dst = (int)(ShardTable96.Hash96(nlo, nhi) >> ShardShift);
                            int bc = bufCnt[dst];
                            bufLo[dst][bc] = nlo;
                            bufHi[dst][bc] = nhi;
                            if (useVal32) bufV32![dst][bc] = v32;
                            else bufV64![dst][bc] = v64;
                            bc++;
                            if (bc == BatchCap)
                            {
                                lock (shardLocks[dst])
                                {
                                    var dstTbl = nextShards[dst];
                                    var bLo = bufLo[dst];
                                    var bHi = bufHi[dst];
                                    if (useVal32)
                                    {
                                        var bV = bufV32![dst];
                                        for (int j = 0; j < BatchCap; j++)
                                            dstTbl.AddValue32(bLo[j], bHi[j], bV[j]);
                                    }
                                    else
                                    {
                                        var bV = bufV64![dst];
                                        for (int j = 0; j < BatchCap; j++)
                                            dstTbl.AddValue64(bLo[j], bHi[j], bV[j]);
                                    }
                                }
                                bc = 0;
                            }
                            bufCnt[dst] = bc;
                            tls.localTrans++;
                        }
                    }
                    return tls;
                },
                tls =>
                {
                    for (int dst = 0; dst < NumShards; dst++)
                    {
                        int bc = tls.bufCnt[dst];
                        if (bc > 0)
                        {
                            lock (shardLocks[dst])
                            {
                                var dstTbl = nextShards[dst];
                                var bLo = tls.bufLo[dst];
                                var bHi = tls.bufHi[dst];
                                if (useVal32)
                                {
                                    var bV = tls.bufV32![dst];
                                    for (int j = 0; j < bc; j++)
                                        dstTbl.AddValue32(bLo[j], bHi[j], bV[j]);
                                }
                                else
                                {
                                    var bV = tls.bufV64![dst];
                                    for (int j = 0; j < bc; j++)
                                        dstTbl.AddValue64(bLo[j], bHi[j], bV[j]);
                                }
                            }
                        }
                    }
                    Interlocked.Add(ref layerTrans, tls.localTrans);
                });

            // Immediately release curDense before compacting nextShards!
            curDense = Array.Empty<DenseShard>();
            totalTrans += layerTrans;
            prevTotal = curTotal;

            long nextTotal = 0;
            for (int s = 0; s < NumShards; s++) nextTotal += nextShards[s].Count;
            curTotal = nextTotal;
            if (nextTotal > maxLayerStates) maxLayerStates = nextTotal;

            if (step == targetLayer - 1)
            {
                finalTables = nextShards;
            }
            else
            {
                // Compact nextShards into dense arrays (zero empty slots, frees ~40% RAM immediately!)
                var newDense = new DenseShard[NumShards];
                Parallel.For(0, NumShards, pOpts, s =>
                {
                    newDense[s] = nextShards[s].CompactAndRelease();
                });
                curDense = newDense;
                nextShards = null!;
                if (nextTotal > 40_000_000)
                    GC.Collect(2, GCCollectionMode.Forced, blocking: true, compacting: false);
                else if (nextTotal > 15_000_000)
                    GC.Collect(2, GCCollectionMode.Optimized, blocking: false);
            }

            if (verbose && (step % 15 == 0 || step == targetLayer - 1))
                Console.WriteLine($"  [step {step + 1,3}/{targetLayer}] states={nextTotal,12:N0}  max={maxLayerStates,12:N0}  elapsed={sw.Elapsed.TotalSeconds:F2}s");
        }

        ulong finalPacked;
        if (!doMitm)
        {
            ulong fullLo = 0UL;
            uint fullHi = 0U;
            for (int c = 0; c < w; c++)
            {
                if (!inHi[c]) fullLo |= ((ulong)chainLens[c]) << bitOff[c];
                else fullHi |= ((uint)chainLens[c]) << bitOff[c];
            }
            int sFull = (int)(ShardTable96.Hash96(fullLo, fullHi) >> ShardShift);
            if (!finalTables![sFull].TryGetValueAs64(fullLo, fullHi, out finalPacked))
                throw new InvalidOperationException("Final full-ideal state missing!");
        }
        else
        {
            bool isOdd = (n & 1) == 1;
            var invSrcChain = poset.InvDualSrcChain;
            var invSrcPos = poset.InvDualSrcPos;
            const uint EmptyHi = uint.MaxValue;

            ulong[] shardSums = new ulong[NumShards];
            Parallel.For(0, NumShards, pOpts, srcShard =>
            {
                var table = finalTables![srcShard];
                var arrLo = table.Lo;
                var arrHi = table.Hi;
                var arrV64 = table.Val64;
                var arrV32 = table.Val32;
                int[] h = new int[w];
                ulong localSum = 0UL;

                for (int idx = 0; idx < arrHi.Length; idx++)
                {
                    uint hi = arrHi[idx];
                    if (hi == EmptyHi) continue;
                    ulong lo = arrLo[idx];
                    ulong valI = useVal32 ? CertLow32.ToCertLow64(arrV32![idx]) : arrV64![idx];

                    for (int c = 0; c < chainsInLo && c < w; c++)
                        h[c] = (int)((lo >> bitOff[c]) & hMask);
                    for (int c = chainsInLo; c < w; c++)
                        h[c] = (int)((hi >> bitOff[c]) & hMask);

                    if (!isOdd)
                    {
                        ComputeDualIdealKey96(h, w, chainLens, inHi, bitOff, invSrcChain, invSrcPos, out ulong dlo, out uint dhi);
                        int dst = (int)(ShardTable96.Hash96(dlo, dhi) >> ShardShift);
                        if (!finalTables[dst].TryGetValueAs64(dlo, dhi, out ulong valJ))
                            throw new InvalidOperationException("MITM dual ideal missing (even N)!");
                        localSum = CertLow.Add(localSum, CertLow.Mul(valI, valJ));
                    }
                    else
                    {
                        for (int c = 0; c < w; c++)
                        {
                            int hc = h[c];
                            if (hc >= chainLens[c]) continue;
                            var rlist = reqs[c][hc];
                            bool ok = true;
                            for (int r = 0; r < rlist.Length; r++)
                            {
                                if (h[rlist[r].Chain] < rlist[r].MinHeight)
                                {
                                    ok = false;
                                    break;
                                }
                            }
                            if (!ok) continue;

                            h[c] = hc + 1;
                            ComputeDualIdealKey96(h, w, chainLens, inHi, bitOff, invSrcChain, invSrcPos, out ulong dlo, out uint dhi);
                            h[c] = hc;
                            int dst = (int)(ShardTable96.Hash96(dlo, dhi) >> ShardShift);
                            if (!finalTables[dst].TryGetValueAs64(dlo, dhi, out ulong valJ))
                                throw new InvalidOperationException("MITM dual ideal missing (odd N)!");
                            localSum = CertLow.Add(localSum, CertLow.Mul(valI, valJ));
                        }
                    }
                }
                shardSums[srcShard] = localSum;
            });

            finalPacked = 0UL;
            for (int s = 0; s < NumShards; s++)
                finalPacked = CertLow.Add(finalPacked, shardSums[s]);
        }

        sw.Stop();
        CertLow.Unpack(finalPacked, out ulong mant, out int exp);
        return new DpResult
        {
            CertPacked = finalPacked,
            CertMant = mant,
            CertExp = exp,
            MaxLayerStates = maxLayerStates,
            TotalTransitions = totalTrans,
            Seconds = sw.Elapsed.TotalSeconds,
            UsedMitm = doMitm,
            UsedVal32 = useVal32
        };
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void ComputeDualIdealKey96(
        int[] h, int w, int[] chainLens, bool[] inHi, int[] bitOff,
        int[][] invSrcChain, int[][] invSrcPos, out ulong dlo, out uint dhi)
    {
        dlo = 0UL;
        dhi = 0U;
        for (int c = 0; c < w; c++)
        {
            int lo = 0, hi = chainLens[c];
            var sc = invSrcChain[c];
            var sp = invSrcPos[c];
            while (lo < hi)
            {
                int mid = (lo + hi) >> 1;
                if (h[sc[mid]] <= sp[mid]) lo = mid + 1;
                else hi = mid;
            }
            if (lo > 0)
            {
                if (!inHi[c]) dlo |= ((ulong)lo) << bitOff[c];
                else dhi |= ((uint)lo) << bitOff[c];
            }
        }
    }

    private static ulong[][] CreateBatchUlong(int n, int cap)
    {
        var arr = new ulong[n][];
        for (int i = 0; i < n; i++) arr[i] = new ulong[cap];
        return arr;
    }

    private static uint[][] CreateBatchUint(int n, int cap)
    {
        var arr = new uint[n][];
        for (int i = 0; i < n; i++) arr[i] = new uint[cap];
        return arr;
    }

    public static DpResult CountExactBigInt(Poset2D poset, bool useMitm = true)
    {
        int n = poset.N;
        int w = poset.Width;
        int bpc = poset.BitsPerChain;
        bool doMitm = useMitm && poset.IsDualSymmetric;
        int targetLayer = doMitm ? (n / 2) : n;

        uint hMask = (1U << bpc) - 1U;
        int[] shifts = new int[w];
        UInt128[] incBits = new UInt128[w];
        for (int c = 0; c < w; c++)
        {
            shifts[c] = c * bpc;
            incBits[c] = UInt128.One << (c * bpc);
        }
        int[] chainLens = poset.ChainLens;
        var reqs = poset.Reqs;
        var sw = Stopwatch.StartNew();

        var cur = new Dictionary<UInt128, BigInteger>(64) { [UInt128.Zero] = BigInteger.One };
        long maxSt = 1, trans = 0;
        int[] h = new int[w];

        for (int step = 0; step < targetLayer; step++)
        {
            var next = new Dictionary<UInt128, BigInteger>(cur.Count * 2);
            foreach (var kv in cur)
            {
                UInt128 key = kv.Key;
                BigInteger val = kv.Value;
                for (int c = 0; c < w; c++) h[c] = (int)((ulong)(key >> shifts[c]) & hMask);
                for (int c = 0; c < w; c++)
                {
                    int hc = h[c];
                    if (hc >= chainLens[c]) continue;
                    var rlist = reqs[c][hc];
                    bool ok = true;
                    for (int r = 0; r < rlist.Length; r++)
                        if (h[rlist[r].Chain] < rlist[r].MinHeight) { ok = false; break; }
                    if (!ok) continue;

                    UInt128 nkey = key + incBits[c];
                    if (next.TryGetValue(nkey, out var old)) next[nkey] = old + val;
                    else next[nkey] = val;
                    trans++;
                }
            }
            cur = next;
            if (cur.Count > maxSt) maxSt = cur.Count;
        }

        BigInteger total;
        if (!doMitm)
        {
            UInt128 fullKey = UInt128.Zero;
            for (int c = 0; c < w; c++) fullKey |= ((UInt128)chainLens[c]) << shifts[c];
            total = cur[fullKey];
        }
        else
        {
            bool isOdd = (n & 1) == 1;
            total = BigInteger.Zero;
            foreach (var kv in cur)
            {
                UInt128 key = kv.Key;
                BigInteger valI = kv.Value;
                for (int c = 0; c < w; c++) h[c] = (int)((ulong)(key >> shifts[c]) & hMask);
                if (!isOdd)
                {
                    UInt128 dk = ComputeDualIdealKey128(h, w, chainLens, shifts, poset.InvDualSrcChain, poset.InvDualSrcPos);
                    total += valI * cur[dk];
                }
                else
                {
                    for (int c = 0; c < w; c++)
                    {
                        int hc = h[c];
                        if (hc >= chainLens[c]) continue;
                        var rlist = reqs[c][hc];
                        bool ok = true;
                        for (int r = 0; r < rlist.Length; r++)
                            if (h[rlist[r].Chain] < rlist[r].MinHeight) { ok = false; break; }
                        if (!ok) continue;
                        h[c] = hc + 1;
                        UInt128 dk = ComputeDualIdealKey128(h, w, chainLens, shifts, poset.InvDualSrcChain, poset.InvDualSrcPos);
                        h[c] = hc;
                        total += valI * cur[dk];
                    }
                }
            }
        }
        sw.Stop();
        return new DpResult
        {
            ExactCount = total,
            MaxLayerStates = maxSt,
            TotalTransitions = trans,
            Seconds = sw.Elapsed.TotalSeconds,
            UsedMitm = doMitm
        };
    }

    private static UInt128 ComputeDualIdealKey128(
        int[] h, int w, int[] chainLens, int[] shifts, int[][] invSrcChain, int[][] invSrcPos)
    {
        UInt128 dualKey = UInt128.Zero;
        for (int c = 0; c < w; c++)
        {
            int lo = 0, hi = chainLens[c];
            var sc = invSrcChain[c];
            var sp = invSrcPos[c];
            while (lo < hi)
            {
                int mid = (lo + hi) >> 1;
                if (h[sc[mid]] <= sp[mid]) lo = mid + 1;
                else hi = mid;
            }
            if (lo > 0) dualKey |= ((UInt128)lo) << shifts[c];
        }
        return dualKey;
    }

    public static BigInteger CountBruteBitmask(Poset2D poset)
    {
        int n = poset.N;
        if (n > 20) throw new ArgumentException("Brute bitmask only for N <= 20");
        int[] predMask = new int[n];
        for (int i = 0; i < n; i++) predMask[i] = (int)poset.PredBits[i][0];
        var dp = new BigInteger[1 << n];
        dp[0] = BigInteger.One;
        int full = (1 << n) - 1;
        for (int mask = 0; mask < full; mask++)
        {
            BigInteger v = dp[mask];
            if (v.IsZero) continue;
            for (int i = 0; i < n; i++)
            {
                if ((mask & (1 << i)) == 0 && (mask & predMask[i]) == predMask[i])
                    dp[mask | (1 << i)] += v;
            }
        }
        return dp[full];
    }
}
