using System;
using System.Diagnostics;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

namespace GenC42a;

readonly struct Iv
{
    public readonly long Lo;
    public readonly long Hi;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public Iv(long lo, long hi) { Lo = lo; Hi = hi; }
}

struct Box8
{
    public uint Idx0, Idx1, Idx2, Idx3, Idx4, Idx5, Idx6, Idx7;
    public byte Sh0, Sh1, Sh2, Sh3, Sh4, Sh5, Sh6, Sh7;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public uint GetIdx(int d) => d switch
    {
        0 => Idx0, 1 => Idx1, 2 => Idx2, 3 => Idx3,
        4 => Idx4, 5 => Idx5, 6 => Idx6, _ => Idx7
    };

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public byte GetSh(int d) => d switch
    {
        0 => Sh0, 1 => Sh1, 2 => Sh2, 3 => Sh3,
        4 => Sh4, 5 => Sh5, 6 => Sh6, _ => Sh7
    };

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void SplitLeft(int d)
    {
        switch (d)
        {
            case 0: Sh0++; Idx0 <<= 1; break;
            case 1: Sh1++; Idx1 <<= 1; break;
            case 2: Sh2++; Idx2 <<= 1; break;
            case 3: Sh3++; Idx3 <<= 1; break;
            case 4: Sh4++; Idx4 <<= 1; break;
            case 5: Sh5++; Idx5 <<= 1; break;
            case 6: Sh6++; Idx6 <<= 1; break;
            default: Sh7++; Idx7 <<= 1; break;
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void SplitRight(int d)
    {
        switch (d)
        {
            case 0: Sh0++; Idx0 = (Idx0 << 1) | 1u; break;
            case 1: Sh1++; Idx1 = (Idx1 << 1) | 1u; break;
            case 2: Sh2++; Idx2 = (Idx2 << 1) | 1u; break;
            case 3: Sh3++; Idx3 = (Idx3 << 1) | 1u; break;
            case 4: Sh4++; Idx4 = (Idx4 << 1) | 1u; break;
            case 5: Sh5++; Idx5 = (Idx5 << 1) | 1u; break;
            case 6: Sh6++; Idx6 = (Idx6 << 1) | 1u; break;
            default: Sh7++; Idx7 = (Idx7 << 1) | 1u; break;
        }
    }
}

struct LeafResult
{
    public int Rule;
    public int HMode;
    public int M2Mode;
    public long Ex, Ey, M0x, M0y;
    public double Margin;
}

class SlabJob
{
    public int SIdx;
    public long TLoNum, THiNum;
    public Iv TIv;
    public long IHi, VLo, VHi;
    public long Leaves;
    public long[] RuleCounts = new long[4];
    public int MaxDepth;
    public bool Ok;
    public string TmpPath;
}

static class Program
{
    const int SH = 40;
    const long SC = 1L << SH;
    const long SC_M1 = SC - 1;

    // Target q = 5044/10000 = 1261/2500 = 0.5044
    const long Q_NUM = 5044;
    const long Q_DEN = 10000;
    const long C_NUM = 96525;
    const long C_DEN = 100000;

    static Iv Q_IV, Q2_IV, R_IV, XI_IV, C_IV, ONE_IV, TWO_IV, HALF_IV, QUARTER_IV;
    static Iv ONE_PLUS_R_IV, ONE_MINUS_R_IV, TWO_R_IV, TWO_DIV_R_IV, R_PLUS_INV_R_IV;
    static Iv INV108_IV, F25_324_IV, INV48_IV, INV16_IV, K29_1000_IV, C37_100_IV, NINETEEN_100_IV;
    static long C0_HI;

    static readonly long[] HB_NUMS = { 24, 36, 44, 56, 68 };
    static Iv[] HB_A, HB_NEG_A, HB_B4;

    static readonly long[] M2B_NUMS = { 48, 58, 68 };
    static Iv[] M2B_A, M2B_NEG_A, M2B_B4;

    static readonly Iv[] M2A_C = new Iv[4];
    static readonly Iv[] M2A_V = new Iv[4];

    static readonly int[] M2_MODES = { 1, 8, 9, 10, 11, 12, 13, 7, 2, 3, 4, 5, 6 };

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Int128 FloorDiv(Int128 a, Int128 b)
    {
        if (a >= 0) return a / b;
        return -((-a + b - 1) / b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Int128 CeilDiv(Int128 a, Int128 b)
    {
        if (a >= 0) return (a + b - 1) / b;
        return -((-a) / b);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static long IsqrtFloor(Int128 n)
    {
        if (n <= 0) return 0;
        double approx = Math.Sqrt((double)n);
        Int128 x = (Int128)approx;
        if (x < 0) x = 0;
        while ((x + 1) * (x + 1) <= n) x++;
        while (x * x > n) x--;
        return (long)x;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static long IsqrtCeil(Int128 n)
    {
        if (n <= 0) return 0;
        long f = IsqrtFloor(n);
        if ((Int128)f * f < n) return f + 1;
        return f;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvPt(long x) => new Iv(x, x);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvConst(long num, long den)
    {
        Int128 s = (Int128)num << SH;
        return new Iv((long)FloorDiv(s, den), (long)CeilDiv(s, den));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvAdd(Iv a, Iv b) => new Iv(a.Lo + b.Lo, a.Hi + b.Hi);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvSub(Iv a, Iv b) => new Iv(a.Lo - b.Hi, a.Hi - b.Lo);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvNeg(Iv a) => new Iv(-a.Hi, -a.Lo);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvClampNN(Iv a) => new Iv(a.Lo < 0 ? 0 : a.Lo, a.Hi < 0 ? 0 : a.Hi);

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvMul(Iv a, Iv b)
    {
        if (a.Lo >= 0 && b.Lo >= 0)
            return new Iv((long)(((Int128)a.Lo * b.Lo) >> SH), (long)(((Int128)a.Hi * b.Hi + SC_M1) >> SH));
        Int128 p1 = (Int128)a.Lo * b.Lo;
        Int128 p2 = (Int128)a.Lo * b.Hi;
        Int128 p3 = (Int128)a.Hi * b.Lo;
        Int128 p4 = (Int128)a.Hi * b.Hi;
        Int128 mn = p1, mx = p1;
        if (p2 < mn) mn = p2;
        if (p3 < mn) mn = p3;
        if (p4 < mn) mn = p4;
        if (p2 > mx) mx = p2;
        if (p3 > mx) mx = p3;
        if (p4 > mx) mx = p4;
        return new Iv((long)(mn >> SH), (long)((mx + SC_M1) >> SH));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvSq(Iv a)
    {
        if (a.Lo >= 0)
            return new Iv((long)(((Int128)a.Lo * a.Lo) >> SH), (long)(((Int128)a.Hi * a.Hi + SC_M1) >> SH));
        if (a.Hi <= 0)
            return new Iv((long)(((Int128)a.Hi * a.Hi) >> SH), (long)(((Int128)a.Lo * a.Lo + SC_M1) >> SH));
        Int128 p1 = (Int128)a.Lo * a.Lo;
        Int128 p2 = (Int128)a.Hi * a.Hi;
        Int128 mx = p1 > p2 ? p1 : p2;
        return new Iv(0, (long)((mx + SC_M1) >> SH));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvDivPos(Iv a, Iv b)
    {
        Int128 lo = a.Lo >= 0 ? FloorDiv((Int128)a.Lo << SH, b.Hi) : FloorDiv((Int128)a.Lo << SH, b.Lo);
        Int128 hi = a.Hi >= 0 ? CeilDiv((Int128)a.Hi << SH, b.loOrHi(b.Lo)) : CeilDiv((Int128)a.Hi << SH, b.Hi);
        return new Iv((long)lo, (long)hi);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static long loOrHi(this Iv _, long v) => v;

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv IvSqrtNN(Iv a)
    {
        long alo = a.Lo < 0 ? 0 : a.Lo;
        long ahi = a.Hi < 0 ? 0 : a.Hi;
        return new Iv(IsqrtFloor((Int128)alo << SH), IsqrtCeil((Int128)ahi << SH));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static long IvSqrtHi(Iv a)
    {
        if (a.Hi <= 0) return 0;
        return IsqrtCeil((Int128)a.Hi << SH);
    }

    static void InitConstants()
    {
        // Sanity check arithmetic shift on negative Int128
        if ((((Int128)(-1)) >> SH) != -1) throw new Exception("Int128 right shift not arithmetic!");

        Q_IV = IvConst(Q_NUM, Q_DEN);
        Q2_IV = IvConst(Q_NUM * Q_NUM, Q_DEN * Q_DEN);
        R_IV = IvSqrtNN(IvConst(1, 2));
        long xiNum = 4 * Q_NUM * Q_NUM - Q_DEN * Q_DEN;
        long xiDen = 4 * Q_DEN * Q_DEN;
        XI_IV = IvConst(xiNum, xiDen);
        C_IV = IvConst(C_NUM, C_DEN);
        ONE_IV = IvPt(SC);
        TWO_IV = IvPt(2 * SC);
        HALF_IV = IvPt(SC >> 1);
        QUARTER_IV = IvPt(SC >> 2);
        ONE_PLUS_R_IV = IvAdd(ONE_IV, R_IV);
        ONE_MINUS_R_IV = IvSub(ONE_IV, R_IV);
        TWO_R_IV = IvMul(TWO_IV, R_IV);
        TWO_DIV_R_IV = IvDivPos(TWO_IV, R_IV);
        R_PLUS_INV_R_IV = IvAdd(R_IV, IvDivPos(ONE_IV, R_IV));

        INV108_IV = IvConst(1, 108);
        F25_324_IV = IvConst(25, 324);
        INV48_IV = IvConst(1, 48);
        INV16_IV = IvConst(1, 16);
        K29_1000_IV = IvConst(29, 1000);
        C37_100_IV = IvConst(37, 100);
        NINETEEN_100_IV = IvConst(19, 100);

        Iv t1 = IvDivPos(IvAdd(R_IV, IvConst(41, 500)), IvConst(5, 8));
        Iv t2a = IvDivPos(ONE_IV, ONE_MINUS_R_IV);
        Iv t2b = IvConst(2000, 533);
        long mHi = t2a.Hi > t2b.Hi ? t2a.Hi : t2b.Hi;
        C0_HI = t1.Hi + mHi;

        M2A_C[0] = IvConst(1, 4); M2A_V[0] = IvConst(7, 48);
        M2A_C[1] = IvConst(1, 2); M2A_V[1] = IvConst(1, 12);
        M2A_C[2] = IvConst(3, 4); M2A_V[2] = IvConst(7, 48);
        M2A_C[3] = IvConst(1, 1); M2A_V[3] = IvConst(1, 3);

        Iv q2DivC = IvDivPos(Q2_IV, C_IV);
        HB_A = new Iv[HB_NUMS.Length];
        HB_NEG_A = new Iv[HB_NUMS.Length];
        HB_B4 = new Iv[HB_NUMS.Length];
        for (int i = 0; i < HB_NUMS.Length; i++)
        {
            Iv b0 = IvConst(HB_NUMS[i], 100);
            Iv poly = IvSub(IvMul(TWO_IV, b0), IvMul(QUARTER_IV, IvSq(b0)));
            HB_A[i] = IvMul(QUARTER_IV, IvSub(q2DivC, IvMul(poly, C_IV)));
            HB_NEG_A[i] = IvNeg(HB_A[i]);
            HB_B4[i] = IvMul(QUARTER_IV, b0);
        }

        M2B_A = new Iv[M2B_NUMS.Length];
        M2B_NEG_A = new Iv[M2B_NUMS.Length];
        M2B_B4 = new Iv[M2B_NUMS.Length];
        for (int i = 0; i < M2B_NUMS.Length; i++)
        {
            Iv b0 = IvConst(M2B_NUMS[i], 100);
            Iv poly = IvSub(IvMul(TWO_IV, b0), IvMul(QUARTER_IV, IvSq(b0)));
            M2B_A[i] = IvMul(QUARTER_IV, IvSub(q2DivC, IvMul(poly, C_IV)));
            M2B_NEG_A[i] = IvNeg(M2B_A[i]);
            M2B_B4[i] = IvMul(QUARTER_IV, b0);
        }
    }

    static bool CheckIHiExact(long tHiNum, long iHi)
    {
        if (iHi < 0) return false;
        if (iHi >= (SC >> 1)) return true;
        BigInteger lhs = 40 * BigInteger.Pow(iHi, 5) * BigInteger.Pow(SC, 3) * BigInteger.Pow(10, 48);
        BigInteger rhs = 97 * BigInteger.Pow((BigInteger)C0_HI * tHiNum, 8);
        return lhs >= rhs;
    }

    static long ComputeIHi(long tHiNum)
    {
        double c0t = ((double)C0_HI / (double)SC) * ((double)tHiNum / 1e6);
        double approx = Math.Pow(2.425 * Math.Pow(c0t, 8.0), 0.2);
        long iHi = (long)Math.Ceiling(approx * (double)SC) + 100;
        if (iHi > (SC >> 1)) iHi = SC >> 1;
        while (!CheckIHiExact(tHiNum, iHi)) iHi += 100;
        return iHi;
    }

    static void ComputeSlabBounds(long tLoNum, long tHiNum, out long iHiOut, out long vLoOut, out long vHiOut)
    {
        long iHi = ComputeIHi(tHiNum);
        Iv tHiIv = IvConst(tHiNum, 1000000);
        long vh = IvAdd(R_IV, tHiIv).Hi;
        for (int it = 0; it < 25; it++)
        {
            Iv vhIv = IvPt(vh);
            Iv dv = IvSqrtNN(IvMul(vhIv, IvAdd(IvMul(TWO_IV, IvMul(XI_IV, vhIv)), IvMul(TWO_IV, tHiIv))));
            Iv num = IvAdd(ONE_IV, IvAdd(dv, IvAdd(IvDivPos(tHiIv, R_IV),
                IvMul(R_IV, IvMul(IvAdd(R_IV, tHiIv), IvPt(iHi))))));
            long next = IvDivPos(num, R_PLUS_INV_R_IV).Hi;
            if (next < vh) vh = next;
            else break;
        }
        Iv vhFin = IvPt(vh);
        Iv dvFin = IvSqrtNN(IvMul(vhFin, IvAdd(IvMul(TWO_IV, IvMul(XI_IV, vhFin)), IvMul(TWO_IV, tHiIv))));
        long vLo = IvDivPos(IvSub(ONE_IV, dvFin), R_PLUS_INV_R_IV).Lo;

        // Verify outer-arc exclusion
        Iv tIv = new Iv((long)FloorDiv((Int128)tLoNum << SH, 1000000), (long)CeilDiv((Int128)tHiNum << SH, 1000000));
        Iv sIv = IvAdd(R_IV, tIv);
        Iv rV = IvDivPos(sIv, new Iv(vLo, vh));
        long baseSqLo = IvMul(NINETEEN_100_IV, IvSq(rV)).Lo;
        long baseLo = baseSqLo > 0 ? IsqrtFloor((Int128)baseSqLo << SH) : 0;
        long shiftHi = IvDivPos(IvMul(IvPt(iHi), IvAdd(sIv, Q_IV)), IvPt(vLo)).Hi;
        if (baseLo - shiftHi <= Q_IV.Hi)
            throw new Exception($"Outer-arc check failed for slab [{tLoNum}, {tHiNum}]!");

        iHiOut = iHi;
        vLoOut = vLo;
        vHiOut = vh;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static Iv MapDyadic(Iv range, uint idx, byte sh)
    {
        Int128 w = (Int128)range.Hi - range.Lo;
        long lo = range.Lo + (long)((w * idx) >> sh);
        long hi = range.Lo + (long)((w * (idx + 1) + (((Int128)1 << sh) - 1)) >> sh);
        return new Iv(lo, hi);
    }

    static long SelectM2(int mode, Iv s, Iv v, Iv vM, Iv mNorm, Iv gamM, Iv invK, Iv tIv, Iv h,
                         long q0Hi, long remNumHi, long wSubLo, long tTermHi)
    {
        if (mode == 0) return mNorm.Hi;
        if (mode == 1)
        {
            Iv rg = IvMul(R_IV, gamM);
            if (rg.Lo <= 0) return mNorm.Hi;
            Iv cg = IvDivPos(TWO_IV, rg);
            Iv varFac = IvAdd(IvMul(s, INV108_IV), IvMul(vM, F25_324_IV));
            long rn = remNumHi < 0 ? 0 : remNumHi;
            long sq = IvSqrtHi(IvMul(varFac, IvPt(rn)));
            long baseV = SC - wSubLo + tTermHi;
            Iv num = new Iv(baseV + (long)(((Int128)cg.Lo * sq) >> SH),
                            baseV + (long)(((Int128)cg.Hi * sq + SC_M1) >> SH));
            Iv den = new Iv(SC + cg.Lo, SC + cg.Hi);
            return IvDivPos(num, den).Hi;
        }
        if (mode == 7)
        {
            Iv rg = IvMul(R_IV, gamM);
            if (rg.Lo <= 0) return mNorm.Hi;
            Iv cg = IvDivPos(TWO_IV, rg);
            Iv varFac = IvAdd(IvMul(s, INV48_IV), IvMul(vM, INV16_IV));
            long rn = remNumHi < 0 ? 0 : remNumHi;
            long sq = IvSqrtHi(IvMul(varFac, IvPt(rn)));
            long baseV = SC - wSubLo + tTermHi;
            Iv num = new Iv(baseV + (long)(((Int128)cg.Lo * sq) >> SH),
                            baseV + (long)(((Int128)cg.Hi * sq + SC_M1) >> SH));
            Iv den = new Iv(SC + cg.Lo, SC + cg.Hi);
            return IvDivPos(num, den).Hi;
        }
        if (mode >= 8 && mode <= 13)
        {
            // Modes 8..10: Family 1 (c=57/100, lam=3/10, K_var=29/1000)
            // Modes 11..13: Family 2 (c=29/50, lam=7/25, K_var=29/1000)
            bool fam2 = mode >= 11;
            int bi = fam2 ? (mode - 11) : (mode - 8);
            Iv rg = IvMul(R_IV, gamM);
            if (rg.Lo <= 0) return mNorm.Hi;
            Iv denom = new Iv(SC + rg.Lo, SC + rg.Hi);
            Iv cRD = IvDivPos(M2B_NEG_A[bi], denom);
            if (cRD.Lo <= 0) return mNorm.Hi;
            Iv cV = IvAdd(IvDivPos(M2B_A[bi], denom), M2B_B4[bi]);
            long cVPosHi = cV.Hi > 0 ? cV.Hi : 0;
            Iv tDivV = IvDivPos(tIv, v);
            Iv dFac = new Iv(C37_100_IV.Lo + invK.Lo, C37_100_IV.Hi + invK.Hi);
            long termDHi = IvMul(cRD, IvMul(dFac, tDivV)).Hi;
            long oneMinusHLo = SC - h.Hi;
            long numLinHi = cVPosHi + termDHi - oneMinusHLo;
            Iv cRDr = IvMul(cRD, R_IV);
            if (cRDr.Lo <= 0) return mNorm.Hi;
            Iv linScale = IvDivPos(v, cRDr);
            long linHi;
            if (numLinHi >= 0)
                linHi = (long)(((Int128)numLinHi * linScale.Hi + SC_M1) >> SH);
            else
                linHi = (long)CeilDiv((Int128)numLinHi * linScale.Lo, SC);
            long rn = remNumHi < 0 ? 0 : remNumHi;
            long sq = IvSqrtHi(IvMul(K29_1000_IV, IvMul(vM, IvPt(rn))));
            long lamTerm = fam2
                ? (long)CeilDiv((Int128)7 * linHi, 25)
                : (long)CeilDiv((Int128)3 * linHi, 10);
            long b2Hi = sq + lamTerm;
            Iv cg = IvDivPos(TWO_IV, rg);
            Iv cgB2 = IvMul(cg, IvPt(b2Hi));
            long baseV = SC - wSubLo + tTermHi;
            Iv num = new Iv(baseV + cgB2.Lo, baseV + cgB2.Hi);
            Iv den = new Iv(SC + cg.Lo, SC + cg.Hi);
            return IvDivPos(num, den).Hi;
        }
        if (mode == 2)
        {
            Iv varFac = IvAdd(IvMul(s, INV48_IV), IvMul(vM, INV16_IV));
            long q0p = q0Hi < 0 ? 0 : q0Hi;
            long sq = IvSqrtHi(IvMul(varFac, IvPt(q0p)));
            Iv lin = IvMul(HALF_IV, IvMul(IvSub(gamM, R_IV), vM));
            long b2rHi = lin.Hi + sq;
            long numHi = SC - wSubLo + tTermHi + 4 * b2rHi;
            return (long)CeilDiv(numHi, 5);
        }
        int k = mode - 3;
        long q0p2 = q0Hi < 0 ? 0 : q0Hi;
        long sq2 = IvSqrtHi(IvMul(IvMul(s, M2A_V[k]), IvPt(q0p2)));
        Iv lin2 = IvMul(M2A_C[k], IvMul(IvSub(gamM, R_IV), vM));
        long b2rHi2 = lin2.Hi + sq2;
        long numHi2 = SC - wSubLo + tTermHi + 4 * b2rHi2;
        return (long)CeilDiv(numHi2, 5);
    }

    static LeafResult CheckBox(SlabJob sl, in Box8 b)
    {
        LeafResult res = new LeafResult { Rule = -1, HMode = -1, M2Mode = 0, Margin = -1e9 };
        Iv tIv = MapDyadic(sl.TIv, b.Idx7, b.Sh7);
        Iv vRange = new Iv(sl.VLo, sl.VHi);
        Iv invKRange = new Iv(0, sl.IHi);
        Iv unitRange = new Iv(0, SC);
        Iv uReRange = new Iv(-SC, SC);
        Iv hRange = new Iv(C_IV.Lo, SC);
        long yLim = (44L * SC) / 100L;
        Iv yImRange = new Iv(-yLim, yLim);

        Iv v = MapDyadic(vRange, b.Idx0, b.Sh0);
        Iv invK = MapDyadic(invKRange, b.Idx1, b.Sh1);
        Iv th = MapDyadic(unitRange, b.Idx2, b.Sh2);
        Iv z = MapDyadic(unitRange, b.Idx3, b.Sh3);
        Iv uRe = MapDyadic(uReRange, b.Idx4, b.Sh4);
        Iv h = MapDyadic(hRange, b.Idx5, b.Sh5);
        Iv yIm = MapDyadic(yImRange, b.Idx6, b.Sh6);

        Iv s = new Iv(R_IV.Lo + tIv.Lo, R_IV.Hi + tIv.Hi);

        Iv cEta = IvMul(ONE_MINUS_R_IV, IvAdd(s, Q_IV));
        long thLb2 = (long)(((Int128)tIv.Lo << SH) / (2 * ((Int128)cEta.Hi + tIv.Hi)));
        long thMinLo = invK.Lo > thLb2 ? invK.Lo : thLb2;
        if (th.Hi < thMinLo) { res.Rule = 0; res.HMode = -1; return res; }
        if (th.Lo < thMinLo) th = new Iv(thMinLo, th.Hi);

        Iv sInvK = IvMul(s, invK);
        Iv vM = new Iv(v.Lo - sInvK.Hi, v.Hi - sInvK.Lo);
        if (vM.Hi <= 0) { res.Rule = 0; res.HMode = -1; return res; }
        if (vM.Lo <= 0) return res;

        Iv vDivR = IvDivPos(v, R_IV);
        Iv thTDivR = IvDivPos(IvMul(th, tIv), R_IV);
        Iv mNorm = new Iv(SC - vDivR.Hi + thTDivR.Lo, SC - vDivR.Lo + thTDivR.Hi);
        if (mNorm.Hi <= 0) { res.Rule = 0; res.HMode = -1; return res; }
        if (mNorm.Lo <= 0) return res;

        Iv gamM = IvDivPos(mNorm, vM);
        if (gamM.Lo <= 0) return res;

        Iv oneMinusTh = new Iv(SC - th.Hi, SC - th.Lo);
        Iv thMinusInvK = IvClampNN(new Iv(th.Lo - invK.Hi, th.Hi - invK.Lo));
        Iv q0T1 = IvMul(TWO_IV, IvMul(XI_IV, vM));
        Iv q0T2 = IvMul(TWO_IV, IvMul(oneMinusTh, tIv));
        Iv q0T3 = IvMul(TWO_IV, IvMul(Q2_IV, IvMul(ONE_PLUS_R_IV, IvMul(thMinusInvK, tIv))));
        Iv Q0 = new Iv(q0T1.Lo + q0T2.Lo - q0T3.Hi, q0T1.Hi + q0T2.Hi - q0T3.Lo);

        Iv rpv = IvMul(R_PLUS_INV_R_IV, v);
        Iv rsinv = IvMul(R_IV, sInvK);
        Iv diffM = new Iv(SC - rpv.Hi + thTDivR.Lo + rsinv.Lo, SC - rpv.Lo + thTDivR.Hi + rsinv.Hi);
        Iv remSub = IvDivPos(IvSq(diffM), vM);
        Iv remNum = new Iv(Q0.Lo - remSub.Hi, Q0.Hi - remSub.Lo);
        if (remNum.Hi < 0) { res.Rule = 0; res.HMode = -1; return res; }

        int bestHMode = -1;
        {
            Iv rg = IvMul(R_IV, gamM);
            Iv denom = new Iv(SC + rg.Lo, SC + rg.Hi);
            long rn = remNum.Hi < 0 ? 0 : remNum.Hi;
            long sqVmRn = IvSqrtHi(IvMul(vM, IvPt(rn)));
            long rSqDivVHi = IvDivPos(IvMul(R_IV, IvPt(sqVmRn)), v).Hi;
            Iv tDivV = IvDivPos(tIv, v);
            long dTDivVHi = IvMul(new Iv(C37_100_IV.Lo + invK.Lo, C37_100_IV.Hi + invK.Hi), tDivV).Hi;
            long hLbMax = h.Lo;
            for (int bi = 0; bi < HB_NUMS.Length; bi++)
            {
                Iv cV = IvAdd(IvDivPos(HB_A[bi], denom), HB_B4[bi]);
                long cVPosHi = cV.Hi > 0 ? cV.Hi : 0;
                Iv cRD = IvDivPos(HB_NEG_A[bi], denom);
                long absLo = cRD.Lo < 0 ? -cRD.Lo : cRD.Lo;
                long absHi = cRD.Hi < 0 ? -cRD.Hi : cRD.Hi;
                long cRDAbsHi = absLo > absHi ? absLo : absHi;
                long cRDPosHi = cRD.Hi > 0 ? cRD.Hi : 0;
                long termRHi = (long)(((Int128)cRDAbsHi * rSqDivVHi + SC_M1) >> SH);
                long termDHi = (long)(((Int128)cRDPosHi * dTDivVHi + SC_M1) >> SH);
                long epsHi = cVPosHi + termRHi + termDHi;
                long candHLb = SC - epsHi;
                if (candHLb > hLbMax)
                {
                    hLbMax = candHLb;
                    bestHMode = bi;
                }
            }
            if (h.Hi < hLbMax) { res.Rule = 0; res.HMode = bestHMode; return res; }
            if (bestHMode >= 0) h = new Iv(hLbMax, h.Hi);
        }

        Iv halfS2 = IvMul(HALF_IV, IvSq(s));
        Iv PVal = new Iv(Q2_IV.Lo - halfS2.Hi, Q2_IV.Hi - halfS2.Lo);
        if (PVal.Hi <= 0) { res.Rule = 0; res.HMode = -1; return res; }
        Iv PValNN = new Iv(PVal.Lo < 0 ? 0 : PVal.Lo, PVal.Hi);

        Iv twoZP = IvMul(TWO_IV, IvMul(z, PValNN));
        Iv sq2zP = IvSqrtNN(twoZP);
        Iv uSq2 = IvMul(uRe, sq2zP);
        Iv reMu = IvDivPos(new Iv(s.Lo + uSq2.Lo, s.Hi + uSq2.Hi), TWO_R_IV);
        Iv uReSq = IvSq(uRe);
        Iv imMuSq = IvAdd(IvMul(HALF_IV, IvSq(new Iv(s.Lo - uSq2.Hi, s.Hi - uSq2.Lo))),
                          IvMul(new Iv(SC - uReSq.Hi, SC - uReSq.Lo), twoZP));
        Iv imMu = IvSqrtNN(imMuSq);

        Iv yImSq = IvSq(yIm);
        Iv yRe = IvSqrtNN(new Iv(SC - yImSq.Hi, SC - yImSq.Lo));
        Iv rV = IvDivPos(s, v);
        Iv tauK = IvDivPos(invK, v);

        Iv rReMu = IvMul(R_IV, reMu);
        Iv rImMu = IvMul(R_IV, imMu);
        Iv smuRe = new Iv(s.Lo - rReMu.Hi, s.Hi - rReMu.Lo);
        Iv smuIm = new Iv(-rImMu.Hi, -rImMu.Lo);
        Iv ysmuRe = IvSub(IvMul(yRe, smuRe), IvMul(yIm, smuIm));
        Iv ysmuIm = IvAdd(IvMul(yRe, smuIm), IvMul(yIm, smuRe));
        Iv rVyRe = IvMul(rV, yRe);
        Iv rVyIm = IvMul(rV, yIm);
        Iv tkRe = IvMul(tauK, ysmuRe);
        Iv tkIm = IvMul(tauK, ysmuIm);
        Iv w0Re = new Iv(2 * h.Lo - rVyRe.Hi - tkRe.Hi, 2 * h.Hi - rVyRe.Lo - tkRe.Lo);
        Iv w0Im = new Iv(-rVyIm.Hi - tkIm.Hi, -rVyIm.Lo - tkIm.Lo);
        Iv w0Sq = IvAdd(IvSq(w0Re), IvSq(w0Im));
        if (w0Sq.Lo > Q2_IV.Hi) { res.Rule = 1; res.HMode = bestHMode; return res; }

        Iv thT = IvMul(th, tIv);
        long wSubBase = IvDivPos(new Iv(v.Lo - thT.Hi, v.Hi - thT.Lo), R_IV).Lo;
        if (wSubBase < 0) wSubBase = 0;
        long wSubLo = (long)(((Int128)wSubBase * invK.Lo) >> SH);
        Iv svDiff = IvClampNN(new Iv(s.Lo - v.Hi, s.Hi - v.Lo));
        long v1SubLo = IvMul(TWO_DIV_R_IV, IvMul(svDiff, invK)).Lo;
        if (v1SubLo > 0) wSubLo += v1SubLo;

        long minHtHi = th.Hi < (SC >> 1) ? th.Hi : (SC >> 1);
        long tTermHi = IvDivPos(IvMul(TWO_IV, IvMul(IvPt(minHtHi), IvPt(tIv.Hi))), R_IV).Hi;

        int bestMode = 0;
        long m2Hi = mNorm.Hi;
        for (int mi = 0; mi < M2_MODES.Length; mi++)
        {
            int m = M2_MODES[mi];
            long cand = SelectM2(m, s, v, vM, mNorm, gamM, invK, tIv, h, Q0.Hi, remNum.hiOrLo(remNum.Hi), wSubLo, tTermHi);
            if (cand < m2Hi) { m2Hi = cand; bestMode = m; }
        }

        Iv hyRe = IvMul(h, yRe);
        Iv hyIm = IvMul(h, yIm);
        Iv rhyRe = new Iv(rV.Lo - hyRe.Hi, rV.Hi - hyRe.Lo);
        Iv rhyIm = new Iv(-hyIm.Hi, -hyIm.Lo);

        Iv vhIv = IvMul(v, h);
        Iv vhyRe = IvMul(vhIv, yRe);
        Iv vhyIm = IvMul(vhIv, yIm);
        Iv vrhyRe = new Iv(s.Lo - vhyRe.Hi, s.Hi - vhyRe.Lo);
        Iv vrhyIm = new Iv(-vhyIm.Hi, -vhyIm.Lo);
        long vdSqLo = IvAdd(IvSq(vrhyRe), IvSq(vrhyIm)).Lo;
        if (vdSqLo < 0) vdSqLo = 0;
        long sig2Hi = IvMul(new Iv(SC - z.Hi, SC - z.Lo), PValNN).Hi;
        if (sig2Hi < 0) sig2Hi = 0;
        long radArgHi = m2Hi - vdSqLo;
        if (radArgHi < 0) radArgHi = 0;

        Iv remVar = IvDivPos(IvClampNN(remNum), v);
        Iv sTauK = IvMul(s, tauK);
        Iv scaleV = new Iv(SC - sTauK.Hi < 0 ? 0 : SC - sTauK.Hi, SC - sTauK.Lo);
        long bUHi = IvMul(tauK, IvMul(s, Q_IV)).Hi;
        long srHi = IvSqrtHi(new Iv((long)(((Int128)sig2Hi * radArgHi) >> SH),
                                    (long)(((Int128)sig2Hi * radArgHi + SC_M1) >> SH)));
        long bHi = IvDivPos(new Iv((long)(((Int128)scaleV.Lo * srHi) >> SH),
                                   (long)(((Int128)scaleV.Hi * srHi + SC_M1) >> SH)), mNorm).Hi + bUHi;
        Iv vMDivMNorm = IvDivPos(vM, mNorm);
        long rvHi = IvSqrtHi(remVar);
        long kHi = (long)(((Int128)vMDivMNorm.Hi * rvHi + SC_M1) >> SH);
        if (kHi < 0) kHi = 0;

        Iv fac1 = IvMul(vMDivMNorm, R_IV);
        Iv c1Re = IvMul(fac1, IvSub(IvMul(reMu, rhyRe), IvMul(imMu, rhyIm)));
        Iv c1Im = IvMul(fac1, IvAdd(IvMul(reMu, rhyIm), IvMul(imMu, rhyRe)));
        Iv c2Re = IvMul(h, w0Re);
        Iv c2Im = IvMul(h, w0Im);
        Iv hSq = IvSq(h);
        long r2Hi = IvSqrtHi(IvClampNN(IvMul(new Iv(SC - hSq.Hi, SC - hSq.Lo),
                                             new Iv(Q2_IV.Lo - w0Sq.Hi, Q2_IV.Hi - w0Sq.Lo))));

        Iv dRe = new Iv(c1Re.Lo - c2Re.Hi, c1Re.Hi - c2Re.Lo);
        Iv dIm = new Iv(c1Im.Lo - c2Im.Hi, c1Im.Hi - c2Im.Lo);
        Iv dist = IvSqrtNN(IvAdd(IvSq(dRe), IvSq(dIm)));
        Iv c2Norm = IvSqrtNN(IvAdd(IvSq(c2Re), IvSq(c2Im)));
        long mMin = c2Norm.Lo - r2Hi;
        if (mMin < 0) mMin = 0;
        Iv mMinSq = IvSq(IvPt(mMin));
        long sqTerm = IvSqrtHi(IvClampNN(new Iv(Q2_IV.Lo - mMinSq.Hi, Q2_IV.Hi - mMinSq.Lo)));
        long kTerm = (long)(((Int128)kHi * sqTerm + SC_M1) >> SH);
        if (dist.Lo - r2Hi - bHi - kTerm > 0)
        {
            res.Rule = 2;
            res.HMode = bestHMode;
            res.M2Mode = bestMode;
            return res;
        }

        // Rule 3 separating hyperplane search
        double c1x = 0.5 * (c1Re.Lo + c1Re.Hi) / (double)SC;
        double c1y = 0.5 * (c1Im.Lo + c1Im.Hi) / (double)SC;
        double c2x = 0.5 * (c2Re.Lo + c2Re.Hi) / (double)SC;
        double c2y = 0.5 * (c2Im.Lo + c2Im.Hi) / (double)SC;
        double Kf = (double)kHi / (double)SC;
        double r2f = (double)r2Hi / (double)SC;
        double Bf = (double)bHi / (double)SC;
        double qf = (double)Q_NUM / (double)Q_DEN;

        double dx = c1x - c2x, dy = c1y - c2y;
        double dn = Math.Sqrt(dx * dx + dy * dy);
        double mx = c2x, my = c2y;
        if (dn > 1e-12)
        {
            double st = dn < r2f ? dn : r2f;
            mx = c2x + st * dx / dn;
            my = c2y + st * dy / dn;
        }
        double mn = Math.Sqrt(mx * mx + my * my);
        if (mn > qf * 0.99) { mx *= qf * 0.99 / mn; my *= qf * 0.99 / mn; }
        double step = r2f * 0.3 + 1e-5;
        for (int it = 0; it < 20; it++)
        {
            double d1 = Math.Sqrt((mx - c1x) * (mx - c1x) + (my - c1y) * (my - c1y));
            double n2 = mx * mx + my * my;
            double s0 = Math.Sqrt(Math.Max(1e-12, qf * qf - n2));
            double val = d1 - Bf - Kf * s0;
            double gx = (d1 > 1e-12 ? (mx - c1x) / d1 : 0.0) + Kf * mx / s0;
            double gy = (d1 > 1e-12 ? (my - c1y) / d1 : 0.0) + Kf * my / s0;
            double gn = Math.Sqrt(gx * gx + gy * gy);
            if (gn < 1e-12) break;
            double nx = mx - step * gx / gn;
            double ny = my - step * gy / gn;
            double d2 = Math.Sqrt((nx - c2x) * (nx - c2x) + (ny - c2y) * (ny - c2y));
            if (d2 > r2f && d2 > 1e-12) { nx = c2x + (nx - c2x) * r2f / d2; ny = c2y + (ny - c2y) * r2f / d2; }
            double nn = Math.Sqrt(nx * nx + ny * ny);
            if (nn > qf * 0.995) { nx *= qf * 0.995 / nn; ny *= qf * 0.995 / nn; }
            double nd1 = Math.Sqrt((nx - c1x) * (nx - c1x) + (ny - c1y) * (ny - c1y));
            double ns0 = Math.Sqrt(Math.Max(1e-12, qf * qf - nx * nx - ny * ny));
            if (nd1 - Bf - Kf * ns0 < val) { mx = nx; my = ny; }
            else step *= 0.5;
        }

        double exF = c1x - mx, eyF = c1y - my;
        double en = Math.Sqrt(exF * exF + eyF * eyF);
        if (en < 1e-6)
        {
            exF = c1x - c2x; eyF = c1y - c2y;
            en = Math.Sqrt(exF * exF + eyF * eyF);
        }
        if (en < 1e-12) { exF = 1.0; eyF = 0.0; en = 1.0; }
        exF /= en; eyF /= en;

        long exI = (long)Math.Round(exF * 10000.0, MidpointRounding.AwayFromZero);
        long eyI = (long)Math.Round(eyF * 10000.0, MidpointRounding.AwayFromZero);
        if (exI == 0 && eyI == 0) exI = 10000;
        long m0xI = (long)Math.Round(mx * 10000.0, MidpointRounding.AwayFromZero);
        long m0yI = (long)Math.Round(my * 10000.0, MidpointRounding.AwayFromZero);

        Iv eNorm = IvSqrtNN(IvConst(exI * exI + eyI * eyI, 100000000L));
        Iv eRe = IvDivPos(IvConst(exI, 10000), eNorm);
        Iv eIm = IvDivPos(IvConst(eyI, 10000), eNorm);
        Iv m0Re = IvConst(m0xI, 10000);
        Iv m0Im = IvConst(m0yI, 10000);
        Iv m0Sq = IvAdd(IvSq(m0Re), IvSq(m0Im));
        Iv s0Sq = new Iv(Q2_IV.Lo - m0Sq.Hi, Q2_IV.Hi - m0Sq.Lo);
        if (s0Sq.Lo > 0)
        {
            Iv s0 = IvSqrtNN(s0Sq);
            if (s0.Lo > 0)
            {
                Iv ks = IvDivPos(IvPt(kHi), s0);
                Iv kmx = IvMul(ks, m0Re);
                Iv kmy = IvMul(ks, m0Im);
                Iv wRe = new Iv(eRe.Lo - kmx.Hi, eRe.Hi - kmx.Lo);
                Iv wIm = new Iv(eIm.Lo - kmy.Hi, eIm.Hi - kmy.Lo);
                Iv wNorm = IvSqrtNN(IvAdd(IvSq(wRe), IvSq(wIm)));
                Iv term1 = IvAdd(IvMul(c1Re, eRe), IvMul(c1Im, eIm));
                Iv term2 = IvAdd(IvMul(c2Re, wRe), IvMul(c2Im, wIm));
                Iv term3 = IvMul(ks, Q2_IV);
                Iv term4 = new Iv((long)(((Int128)r2Hi * wNorm.Lo) >> SH),
                                  (long)(((Int128)r2Hi * wNorm.Hi + SC_M1) >> SH));
                long marginInt = term1.Lo - term2.Hi - term3.Hi - term4.Hi - bHi;
                res.Margin = (double)marginInt / (double)SC;
                if (marginInt > 0)
                {
                    res.Rule = 3;
                    res.HMode = bestHMode;
                    res.M2Mode = bestMode;
                    res.Ex = exI; res.Ey = eyI;
                    res.M0x = m0xI; res.M0y = m0yI;
                    return res;
                }
            }
        }
        return res;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    static long hiOrLo(this Iv _, long v) => v;

    static bool SolveBox(SlabJob sl, StreamWriter sw, in Box8 b, int depth)
    {
        LeafResult r = CheckBox(sl, in b);
        if (r.Rule >= 0)
        {
            sl.Leaves++;
            sl.RuleCounts[r.Rule]++;
            if (depth > sl.MaxDepth) sl.MaxDepth = depth;
            if (r.Rule == 0 || r.Rule == 1)
            {
                sw.Write("L "); sw.Write(r.Rule); sw.Write(' '); sw.Write(r.HMode); sw.Write('\n');
            }
            else if (r.Rule == 2)
            {
                sw.Write("L 2 "); sw.Write(r.HMode); sw.Write(' '); sw.Write(r.M2Mode); sw.Write('\n');
            }
            else
            {
                sw.Write("L 3 "); sw.Write(r.HMode); sw.Write(' '); sw.Write(r.M2Mode);
                sw.Write(' '); sw.Write(r.Ex); sw.Write(' '); sw.Write(r.Ey);
                sw.Write(' '); sw.Write(r.M0x); sw.Write(' '); sw.Write(r.M0y); sw.Write('\n');
            }
            return true;
        }
        if (depth >= 58)
        {
            Console.Error.WriteLine($"DEPTH LIMIT HIT at slab {sl.SIdx} [{sl.TLoNum}, {sl.THiNum}], margin={r.Margin:F6}");
            return false;
        }
        int bestD = -1;
        int bestClosed = -1;
        double bestScore = -1e18;
        for (int d = 0; d < 8; d++)
        {
            if (b.GetSh(d) >= 22) continue;
            Box8 left = b; left.SplitLeft(d);
            Box8 right = b; right.SplitRight(d);
            LeafResult rl = CheckBox(sl, in left);
            LeafResult rr = CheckBox(sl, in right);
            int closed = (rl.Rule >= 0 ? 1 : 0) + (rr.Rule >= 0 ? 1 : 0);
            double score;
            if (closed == 2)
            {
                bestD = d;
                bestClosed = 2;
                break;
            }
            else if (closed == 1)
            {
                score = (rl.Rule >= 0) ? rr.Margin : rl.Margin;
            }
            else
            {
                score = 0.5 * (rl.Margin + rr.Margin);
            }
            if (closed > bestClosed || (closed == bestClosed && score > bestScore))
            {
                bestClosed = closed;
                bestScore = score;
                bestD = d;
            }
        }
        if (bestD < 0) bestD = depth % 8;
        sw.Write("S "); sw.Write(bestD); sw.Write('\n');
        Box8 bLeft = b; bLeft.SplitLeft(bestD);
        Box8 bRight = b; bRight.SplitRight(bestD);
        if (!SolveBox(sl, sw, in bLeft, depth + 1)) return false;
        if (!SolveBox(sl, sw, in bRight, depth + 1)) return false;
        return true;
    }

    static int Main(string[] args)
    {
        if (args.Length < 1)
        {
            Console.Error.WriteLine("Usage: GenC42a <out_cert.txt.gz>");
            return 1;
        }
        string outPath = args[0];
        InitConstants();

        long[] edges = {
            0, 600, 1200, 1800, 2400, 2900, 3300, 3650, 3950, 4200,
            4400, 4560, 4700, 4820, 4940, 5050, 5160, 5270, 5380, 5480,
            5580, 5675, 5770, 5865, 5955, 6045, 6135, 6223
        };
        int numSlabs = edges.Length - 1;
        string tmpDir = Path.Combine(Path.GetTempPath(), $"c42a_5044_{Environment.ProcessId}");
        Directory.CreateDirectory(tmpDir);

        var swAll = Stopwatch.StartNew();
        SlabJob[] jobs = new SlabJob[numSlabs];
        for (int s = 0; s < numSlabs; s++)
        {
            var job = new SlabJob
            {
                SIdx = s,
                TLoNum = edges[s],
                THiNum = edges[s + 1],
                TIv = new Iv((long)FloorDiv((Int128)edges[s] << SH, 1000000),
                             (long)CeilDiv((Int128)edges[s + 1] << SH, 1000000)),
                TmpPath = Path.Combine(tmpDir, $"slab_{s:D2}.txt")
            };
            ComputeSlabBounds(job.TLoNum, job.THiNum, out job.IHi, out job.VLo, out job.VHi);
            jobs[s] = job;
        }

        Parallel.For(0, numSlabs, new ParallelOptions { MaxDegreeOfParallelism = Math.Min(numSlabs, Environment.ProcessorCount) }, s =>
        {
            var sl = jobs[s];
            var t0 = Stopwatch.StartNew();
            using (var fs = new FileStream(sl.TmpPath, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 18))
            using (var writer = new StreamWriter(fs, new UTF8Encoding(false), 1 << 18))
            {
                writer.NewLine = "\n";
                writer.Write($"SLAB {sl.TLoNum} {sl.THiNum} {sl.IHi} {sl.VLo} {sl.VHi}\n");
                Box8 root = default;
                sl.Ok = SolveBox(sl, writer, in root, 0);
            }
            Console.WriteLine($"Slab {sl.SIdx,2} [{sl.TLoNum,4}, {sl.THiNum,4}]: {sl.Leaves,8} leaves (max_depth={sl.MaxDepth,2}, ok={sl.Ok}, {t0.Elapsed.TotalSeconds:F2}s)");
        });

        bool allOk = true;
        long totalLeaves = 0;
        long[] rc = new long[4];
        int maxDepth = 0;
        for (int s = 0; s < numSlabs; s++)
        {
            if (!jobs[s].Ok) allOk = false;
            totalLeaves += jobs[s].Leaves;
            for (int i = 0; i < 4; i++) rc[i] += jobs[s].RuleCounts[i];
            if (jobs[s].MaxDepth > maxDepth) maxDepth = jobs[s].MaxDepth;
        }

        if (!allOk)
        {
            Console.Error.WriteLine("FAILED!");
            return 1;
        }

        Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(outPath))!);
        using (var outFs = new FileStream(outPath, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
        using (var gz = new GZipStream(outFs, CompressionLevel.SmallestSize))
        {
            byte[] header = Encoding.ASCII.GetBytes($"C42A_LB_CERT {Q_NUM} {Q_DEN} {numSlabs}\n");
            gz.Write(header, 0, header.Length);
            byte[] buf = new byte[1 << 16];
            for (int s = 0; s < numSlabs; s++)
            {
                using (var inFs = new FileStream(jobs[s].TmpPath, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 18))
                {
                    int n;
                    while ((n = inFs.Read(buf, 0, buf.Length)) > 0)
                        gz.Write(buf, 0, n);
                }
                File.Delete(jobs[s].TmpPath);
            }
        }
        try { Directory.Delete(tmpDir, true); } catch { }

        Console.WriteLine($"SUCCESS! q = {Q_NUM}/{Q_DEN} CERTIFIED across {numSlabs} slabs!");
        Console.WriteLine($"Total leaves: {totalLeaves} (R0={rc[0]}, R1={rc[1]}, R2={rc[2]}, R3={rc[3]}), max_depth={maxDepth}, wall={swAll.Elapsed.TotalSeconds:F2}s");
        Console.WriteLine($"Output: {outPath} ({new FileInfo(outPath).Length} bytes)");
        return 0;
    }
}
