using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;
using System.Threading.Tasks;

namespace C115SixHex;

/// <summary>
/// Standalone ZERO-FLOAT rigorous Int128 interval verifier (scale 2^96, 60-bit exact rational weights,
/// exact floor/ceil directed rounding, ZERO double/float anywhere in this file).
/// Verifies both 3hex (8,767 D_3 orbits) and 6hex_tri (648,906 D_3 orbits) in ~3 seconds!
/// </summary>
public static class IntervalVerifier
{
    public const int ScaleBits = 96;
    public const int WeightBits = 60;
    private const ulong WeightRemMask = (1UL << WeightBits) - 1UL;

    public readonly record struct Interval(Int128 Lo, Int128 Hi);
    public readonly record struct PosWeight(ulong Lo, ulong Hi);

    public static PosWeight MakePosWeight(BigInteger num, BigInteger den)
    {
        if (num < 0 || den <= 0 || num > den)
            throw new InvalidOperationException("Weight must lie in [0, 1]");
        if (num.IsZero) return new PosWeight(0UL, 0UL);
        BigInteger q = BigInteger.DivRem(num << WeightBits, den, out BigInteger rem);
        if (q < 0 || q > (BigInteger.One << WeightBits))
            throw new OverflowException("PosWeight out of 60-bit range");
        ulong lo = (ulong)q;
        ulong hi = rem.IsZero ? lo : checked(lo + 1UL);
        if (hi > (1UL << WeightBits))
            throw new OverflowException("PosWeight upper bound exceeds 2^WeightBits");
        return new PosWeight(lo, hi);
    }

    public static Interval MakeRationalInterval(BigInteger num, BigInteger den)
    {
        if (den <= 0) throw new InvalidOperationException("Denominator must be positive");
        BigInteger scaled = num << ScaleBits;
        BigInteger q = BigInteger.DivRem(scaled, den, out BigInteger rem);
        BigInteger minAllowed = (BigInteger)Int128.MinValue + 2;
        BigInteger maxAllowed = (BigInteger)Int128.MaxValue - 2;
        if (q < minAllowed || q > maxAllowed)
            throw new OverflowException($"Rational interval scaled value out of Int128 bounds: {q}");
        if (rem.IsZero)
        {
            Int128 v = (Int128)q;
            return new Interval(v, v);
        }
        if (scaled.Sign >= 0)
        {
            Int128 lo = (Int128)q;
            return new Interval(lo, checked(lo + 1));
        }
        else
        {
            Int128 hi = (Int128)q;
            return new Interval(checked(hi - 1), hi);
        }
    }

    private static Int128 MulFloor(Int128 x, ulong w)
    {
        if (x == 0 || w == 0) return 0;
        if (x == Int128.MinValue) throw new OverflowException("Int128.MinValue overflow in MulFloor");
        bool neg = x < 0;
        UInt128 mag = neg ? (UInt128)(-x) : (UInt128)x;
        ulong hi64 = (ulong)(mag >> 64);
        ulong lo64 = (ulong)mag;
        UInt128 pLo = (UInt128)lo64 * w;
        UInt128 pHi = checked((UInt128)hi64 * w + (pLo >> 64));
        if (pHi >= (UInt128.One << 122)) throw new OverflowException("Int128 product overflow in MulFloor");
        UInt128 q = (pHi << 4) + ((ulong)pLo >> WeightBits);
        bool remNz = ((ulong)pLo & WeightRemMask) != 0;
        if (!neg)
        {
            if (q > (UInt128)Int128.MaxValue) throw new OverflowException("MulFloor positive overflow");
            return (Int128)q;
        }
        UInt128 magOut = remNz ? q + 1 : q;
        if (magOut > (UInt128)Int128.MaxValue) throw new OverflowException("MulFloor negative overflow");
        return -(Int128)magOut;
    }

    private static Int128 MulCeil(Int128 x, ulong w)
    {
        if (x == 0 || w == 0) return 0;
        if (x == Int128.MinValue) throw new OverflowException("Int128.MinValue overflow in MulCeil");
        bool neg = x < 0;
        UInt128 mag = neg ? (UInt128)(-x) : (UInt128)x;
        ulong hi64 = (ulong)(mag >> 64);
        ulong lo64 = (ulong)mag;
        UInt128 pLo = (UInt128)lo64 * w;
        UInt128 pHi = checked((UInt128)hi64 * w + (pLo >> 64));
        if (pHi >= (UInt128.One << 122)) throw new OverflowException("Int128 product overflow in MulCeil");
        UInt128 q = (pHi << 4) + ((ulong)pLo >> WeightBits);
        bool remNz = ((ulong)pLo & WeightRemMask) != 0;
        if (!neg)
        {
            UInt128 magOut = remNz ? q + 1 : q;
            if (magOut > (UInt128)Int128.MaxValue) throw new OverflowException("MulCeil positive overflow");
            return (Int128)magOut;
        }
        if (q > (UInt128)Int128.MaxValue) throw new OverflowException("MulCeil negative overflow");
        return -(Int128)q;
    }

    private static void AddMulPos(ref Int128 accLo, ref Int128 accHi, Int128 xLo, Int128 xHi, PosWeight w)
    {
        checked
        {
            accLo += xLo >= 0 ? MulFloor(xLo, w.Lo) : MulFloor(xLo, w.Hi);
            accHi += xHi >= 0 ? MulCeil(xHi, w.Hi) : MulCeil(xHi, w.Lo);
        }
    }

    private static (Int128[] Lo, Int128[] Hi) LiftFlatInterval(
        Int128[] inLo, Int128[] inHi, int degIn, StepTable tab,
        PosWeight[] w0A, PosWeight[] w1A, PosWeight[] w1B,
        BigInteger[] law0A, BigInteger[] law1A, BigInteger[] law1B, BigInteger D2)
    {
        int nBig = tab.NBig;
        int K = tab.K;
        int degOut = degIn + tab.DegInc;
        int sIn = degIn + 1;
        int sOut = degOut + 1;
        var outLo = new Int128[nBig * sOut];
        var outHi = new Int128[nBig * sOut];

        PosWeight[]? pw0 = null;
        PosWeight[]? pw1 = null;
        if (tab.IsTwoCell)
        {
            pw0 = new PosWeight[K];
            pw1 = new PosWeight[K];
            for (int pid = 0; pid < K; pid++)
            {
                BigInteger s0 = BigInteger.Zero, s1 = BigInteger.Zero;
                foreach (var (j0, j1) in tab.PartPairs![pid])
                {
                    if (tab.IsA0) { s0 += law0A[j0] * law1B[j1]; s1 += law1A[j0] * law1B[j1]; }
                    else { s0 += law1B[j0] * law0A[j1]; s1 += law1B[j0] * law1A[j1]; }
                }
                pw0[pid] = MakePosWeight(s0, D2);
                pw1[pid] = MakePosWeight(s1, D2);
            }
        }

        Parallel.For(0, nBig, wi =>
        {
            int dstOff = wi * sOut;
            int tOff = wi * K;
            if (!tab.IsTwoCell)
            {
                bool isA = tab.IsA0;
                for (int j = 0; j < 5; j++)
                {
                    int si = tab.Targets[tOff + j];
                    if (si < 0) continue;
                    int srcOff = si * sIn;
                    if (isA)
                    {
                        var wa0 = w0A[j];
                        var wa1 = w1A[j];
                        for (int d = 0; d <= degIn; d++)
                        {
                            Int128 xLo = inLo[srcOff + d], xHi = inHi[srcOff + d];
                            if (xLo == 0 && xHi == 0) continue;
                            AddMulPos(ref outLo[dstOff + d], ref outHi[dstOff + d], xLo, xHi, wa0);
                            AddMulPos(ref outLo[dstOff + d + 1], ref outHi[dstOff + d + 1], xLo, xHi, wa1);
                        }
                    }
                    else
                    {
                        var wb1 = w1B[j];
                        for (int d = 0; d <= degIn; d++)
                        {
                            Int128 xLo = inLo[srcOff + d], xHi = inHi[srcOff + d];
                            if (xLo == 0 && xHi == 0) continue;
                            AddMulPos(ref outLo[dstOff + d], ref outHi[dstOff + d], xLo, xHi, wb1);
                        }
                    }
                }
            }
            else
            {
                for (int pid = 0; pid < K; pid++)
                {
                    int si = tab.Targets[tOff + pid];
                    if (si < 0) continue;
                    int srcOff = si * sIn;
                    var w0 = pw0![pid];
                    var w1 = pw1![pid];
                    for (int d = 0; d <= degIn; d++)
                    {
                        Int128 xLo = inLo[srcOff + d], xHi = inHi[srcOff + d];
                        if (xLo == 0 && xHi == 0) continue;
                        AddMulPos(ref outLo[dstOff + d], ref outHi[dstOff + d], xLo, xHi, w0);
                        AddMulPos(ref outLo[dstOff + d + 1], ref outHi[dstOff + d + 1], xLo, xHi, w1);
                    }
                }
            }
        });
        return (outLo, outHi);
    }

    private static (Int128[] Lo, Int128[] Hi) ElevateFlatInterval(Int128[] inLo, Int128[] inHi, int nWords, int degIn, int steps)
    {
        if (steps < 0) throw new InvalidOperationException($"Negative elevation steps ({steps}); subpatch must contain at least one A-cell");
        if (steps == 0) return (inLo, inHi);
        Int128[] curLo = inLo, curHi = inHi;
        int dCur = degIn;
        for (int s = 0; s < steps; s++)
        {
            int sIn = dCur + 1, sOut = dCur + 2;
            var nLo = new Int128[nWords * sOut];
            var nHi = new Int128[nWords * sOut];
            Parallel.For(0, nWords, wi =>
            {
                int iOff = wi * sIn, oOff = wi * sOut;
                checked
                {
                    for (int d = 0; d < sIn; d++)
                    {
                        Int128 a = curLo[iOff + d], b = curHi[iOff + d];
                        nLo[oOff + d] += a; nLo[oOff + d + 1] += a;
                        nHi[oOff + d] += b; nHi[oOff + d + 1] += b;
                    }
                }
            });
            curLo = nLo; curHi = nHi; dCur++;
        }
        return (curLo, curHi);
    }

    private static BigInteger ParseStrictBigInt(JsonElement el, string label)
    {
        if (el.ValueKind != JsonValueKind.Number)
            throw new InvalidOperationException($"Non-integer JSON value in {label}");
        string raw = el.GetRawText();
        if (raw.Contains('.') || raw.Contains('e') || raw.Contains('E'))
            throw new InvalidOperationException($"Float literal rejected in {label}: {raw}");
        return BigInteger.Parse(raw, CultureInfo.InvariantCulture);
    }

    private static BigInteger ReadBigInt(JsonElement root, string prop)
    {
        if (!root.TryGetProperty(prop, out var el))
            throw new InvalidOperationException($"Missing integer field: {prop}");
        return ParseStrictBigInt(el, $"field {prop}");
    }

    private static ulong ReadUInt64Strict(JsonElement obj, string prop)
    {
        if (!obj.TryGetProperty(prop, out var el))
            throw new InvalidOperationException($"Missing integer field: {prop}");
        BigInteger v = ParseStrictBigInt(el, $"field {prop}");
        if (v < 0 || v > ulong.MaxValue)
            throw new InvalidOperationException($"UInt64 out of range in {prop}: {v}");
        return (ulong)v;
    }

    public static (string Status, int NumOrbits, int FinalDeg, int Entries, Int128 MinLo, Int128 MinHi) VerifyCertificateInterval(string jsonPath)
    {
        var sw = Stopwatch.StartNew();
        using var doc = JsonDocument.Parse(File.ReadAllText(jsonPath));
        var root = doc.RootElement;

        string patchName = root.GetProperty("patch").GetString() ?? throw new InvalidOperationException("Missing patch");
        int sigma = (int)ReadBigInt(root, "sigma");
        if (sigma != 1 && sigma != -1) throw new InvalidOperationException($"Invalid sigma: {sigma}");

        BigInteger Q = ReadBigInt(root, "Q");
        BigInteger P = ReadBigInt(root, "P");
        BigInteger R = ReadBigInt(root, "R");
        BigInteger M = ReadBigInt(root, "M");
        BigInteger QDel = ReadBigInt(root, "Q_del");
        BigInteger QB = ReadBigInt(root, "Q_B");
        BigInteger QA0 = ReadBigInt(root, "Q_A0");
        BigInteger QA1 = ReadBigInt(root, "Q_A1");
        int weightDeg = root.TryGetProperty("weight_deg", out var wdEl) ? (int)ParseStrictBigInt(wdEl, "field weight_deg") : 1;

        if (Q <= 0 || M <= 0 || QDel <= 0 || weightDeg < 0 || weightDeg > 4)
            throw new InvalidOperationException("Invalid scale or weight_deg");
        if (!(P > 0 && P < Q && R > 0 && R < Q))
            throw new InvalidOperationException("P or R out of (0, Q)");
        if (!(QB > 0 && QB <= QDel && QA0 > 0 && QA0 <= QDel && QA1 > 0 && QA1 <= QDel))
            throw new InvalidOperationException("Exterior keep probabilities out of range");

        BigInteger D = Q * Q * Q;
        BigInteger D2 = D * D;
        BigInteger u0 = Q * R * R;
        BigInteger v0 = R * R * R;
        BigInteger u1 = P * Q * Q + P * P * (Q - P);
        BigInteger v1 = P * P * (3 * Q - 2 * P);
        BigInteger du = u1 - u0;
        BigInteger dv = v1 - v0;
        if (du <= 0 || dv <= 0) throw new InvalidOperationException("du <= 0 or dv <= 0");

        BigInteger[] law0A = { D - 3 * u0 + 2 * v0, u0 - v0, u0 - v0, u0 - v0, v0 };
        BigInteger[] law1A = { D - 3 * u1 + 2 * v1, u1 - v1, u1 - v1, u1 - v1, v1 };
        BigInteger[] law1B = (BigInteger[])law1A.Clone();
        if (law0A.Any(x => x <= 0) || law1A.Any(x => x <= 0))
            throw new InvalidOperationException("Cell law not strictly positive");

        BigInteger martiniVal = 3 * u0 * u1 - v0 * v1 - D2;
        if (sigma * martiniVal >= 0)
            throw new InvalidOperationException($"Martini sign check failed: sigma*D^2*G = {sigma * martiniVal}");

        if (QB * u1 <= QDel * v1 || QB * (D - u1) <= 2 * QDel * (u1 - v1))
            throw new InvalidOperationException("Exterior B-cell law not strictly positive");
        BigInteger[] pa1 = { QA0 * u0 - QDel * v0, QA0 * u1 + QA1 * u0 - QDel * (v0 + v1), QA1 * u1 - QDel * v1 };
        BigInteger[] pa2 = {
            QA0 * (D - u0) - 2 * QDel * (u0 - v0),
            QA0 * (D - u1) + QA1 * (D - u0) - 2 * QDel * ((u0 - v0) + (u1 - v1)),
            QA1 * (D - u1) - 2 * QDel * (u1 - v1),
        };
        if (pa1.Any(x => x <= 0) || pa2.Any(x => x <= 0))
            throw new InvalidOperationException("Exterior A-cell law not strictly positive");

        PosWeight[] w0A = law0A.Select(x => MakePosWeight(x, D)).ToArray();
        PosWeight[] w1A = law1A.Select(x => MakePosWeight(x, D)).ToArray();
        PosWeight[] w1B = law1B.Select(x => MakePosWeight(x, D)).ToArray();

        var (sCells, gCell) = LatticeCore.PatchCells(patchName);
        var portsS = LatticeCore.BoundaryWalk(sCells);
        int nPortsS = portsS.Count;
        if (portsS.Select(p => p.OutCell).Distinct().Count() != nPortsS)
            throw new InvalidOperationException("Exterior cells not pairwise distinct");
        int nAS = sCells.Count(z => LatticeCore.CellSign(z) == 1);

        var d3Perms = new List<int[]>();
        foreach (var (perm, iso) in LatticeCore.FindColourPreservingIsometries(sCells, sCells))
            if (iso.Apply(gCell) == gCell) d3Perms.Add(perm);
        if (d3Perms.Count != 6) throw new InvalidOperationException($"Expected 6 D_3 symmetries");

        var subpatches = new Dictionary<string, HashSet<Cell>>();
        foreach (var prop in root.GetProperty("subpatches").EnumerateObject())
        {
            var pts = new HashSet<Cell>();
            foreach (var c in prop.Value.EnumerateArray())
            {
                if (c.ValueKind != JsonValueKind.Array || c.GetArrayLength() != 2)
                    throw new InvalidOperationException($"Subpatch {prop.Name} coordinate must be a 2-element array");
                int cx = (int)ParseStrictBigInt(c[0], $"subpatches[{prop.Name}][0]");
                int cy = (int)ParseStrictBigInt(c[1], $"subpatches[{prop.Name}][1]");
                pts.Add(new Cell(cx, cy));
            }
            if (!pts.IsSubsetOf(sCells)) throw new InvalidOperationException($"Subpatch {prop.Name} not subset of S");
            LatticeCore.BoundaryWalk(pts);
            subpatches[prop.Name] = pts;
        }

        // Parse & validate entries (supports per-subpatch degree up to weightDeg + n_A(T) - 1)
        var subNA = subpatches.ToDictionary(kv => kv.Key, kv => kv.Value.Count(z => LatticeCore.CellSign(z) == 1));
        var isoCache = new Dictionary<(string, string), List<int[]>>();
        var parsedEntries = new List<(string TidA, ulong Wa, string TidB, ulong Wb, BigInteger[] Coeffs)>();
        var subDeg = new Dictionary<string, int>();
        int entryCount = 0;
        foreach (var ent in root.GetProperty("entries").EnumerateArray())
        {
            entryCount++;
            string tidA = ent.GetProperty("tid_a").GetString()!;
            string tidB = ent.GetProperty("tid_b").GetString()!;
            ulong wa = ReadUInt64Strict(ent, "wa");
            ulong wb = ReadUInt64Strict(ent, "wb");
            var ta = subpatches[tidA];
            var tb = subpatches[tidB];
            int nAt = subNA[tidA];
            if (nAt < 1 || subNA[tidB] != nAt)
                throw new InvalidOperationException($"Subpatch {tidA} must contain at least one A-cell (got {nAt})");
            int maxLen = weightDeg + nAt;
            var coeffsList = new List<BigInteger>();
            foreach (var ce in ent.GetProperty("coeffs").EnumerateArray())
                coeffsList.Add(ParseStrictBigInt(ce, $"entries[{entryCount - 1}].coeffs"));
            if (coeffsList.Count < 1 || coeffsList.Count > maxLen)
                throw new InvalidOperationException($"coeffs length {coeffsList.Count} outside [1, {maxLen}] for {tidA}");

            int nPa = LatticeCore.BoundaryWalk(ta).Count;
            if (nPa != LatticeCore.BoundaryWalk(tb).Count) throw new InvalidOperationException("Boundary length mismatch");
            var wsT = LatticeCore.GetWords(nPa);
            if (LatticeCore.FindWordIdx(wsT, wa) < 0 || LatticeCore.FindWordIdx(wsT, wb) < 0)
                throw new InvalidOperationException("Invalid packed word");

            if (!isoCache.TryGetValue((tidA, tidB), out var perms))
            {
                perms = LatticeCore.FindColourPreservingIsometries(ta, tb).Select(x => x.Perm).ToList();
                isoCache[(tidA, tidB)] = perms;
            }
            bool matched = false;
            foreach (var perm in perms)
                if (LatticeCore.PermuteWordPacked(wa, perm) == wb) { matched = true; break; }
            if (!matched) throw new InvalidOperationException($"No isometry maps ({tidA}, {wa}) -> ({tidB}, {wb})");

            int edeg = coeffsList.Count - 1;
            if (!subDeg.TryGetValue(tidA, out int curDa) || edeg > curDa) subDeg[tidA] = edeg;
            if (!subDeg.TryGetValue(tidB, out int curDb) || edeg > curDb) subDeg[tidB] = edeg;
            parsedEntries.Add((tidA, wa, tidB, wb, coeffsList.ToArray()));
        }

        var subContribs = new Dictionary<string, Dictionary<ulong, BigInteger[]>>();
        foreach (var (tidA, wa, tidB, wb, coeffsArr) in parsedEntries)
        {
            int da = subDeg[tidA];
            var caPoly = ExactVerifier.ElevateSingle(coeffsArr, da - (coeffsArr.Length - 1));
            if (!subContribs.TryGetValue(tidA, out var ca)) subContribs[tidA] = ca = new Dictionary<ulong, BigInteger[]>();
            if (!ca.TryGetValue(wa, out var pa)) ca[wa] = pa = new BigInteger[da + 1];
            for (int i = 0; i <= da; i++) pa[i] += dv * caPoly[i];

            int db = subDeg[tidB];
            var cbPoly = ExactVerifier.ElevateSingle(coeffsArr, db - (coeffsArr.Length - 1));
            if (!subContribs.TryGetValue(tidB, out var cb)) subContribs[tidB] = cb = new Dictionary<ulong, BigInteger[]>();
            if (!cb.TryGetValue(wb, out var pb)) cb[wb] = pb = new BigInteger[db + 1];
            for (int i = 0; i <= db; i++) pb[i] -= dv * cbPoly[i];
        }

        bool useM14Hub = false;
        HashSet<Cell> midCells;
        if (patchName == "6hex_tri")
        {
            var v10Cells = new HashSet<Cell>(LatticeCore.PatchCells("3hex").Cells.Concat(ExactVerifier.Corner0));
            var m14Cells = ExactVerifier.BuildM14Cells(sCells);
            if (subContribs.Keys.All(tid => subpatches[tid].IsSubsetOf(v10Cells)))
                midCells = v10Cells;
            else if (subContribs.Keys.All(tid => subpatches[tid].IsSubsetOf(m14Cells)))
            {
                midCells = m14Cells;
                useM14Hub = true;
            }
            else
                midCells = v10Cells;
        }
        else
        {
            midCells = sCells;
        }
        int nPortsMid = LatticeCore.BoundaryWalk(midCells).Count;
        int nMid = LatticeCore.ExpectedWordCounts[nPortsMid];
        int nAMid = midCells.Count(z => LatticeCore.CellSign(z) == 1);
        int dMid = nAMid - 1 + weightDeg;
        var midLo = new Int128[nMid * (dMid + 1)];
        var midHi = new Int128[nMid * (dMid + 1)];

        var stepCache = new Dictionary<string, StepTable>();
        StepTable GetCachedStep(HashSet<Cell> cur, Cell[] step)
        {
            string key = string.Join(";", cur.OrderBy(z => z).Select(z => $"{z.X},{z.Y}")) + "|" +
                         string.Join(";", step.Select(z => $"{z.X},{z.Y}"));
            if (!stepCache.TryGetValue(key, out var tab))
                stepCache[key] = tab = LatticeCore.BuildStepTable(cur, step);
            return tab;
        }

        // 1. Lift base derivative term {g} -> midCells
        {
            var ws3 = LatticeCore.GetWords(3);
            var gLo = new Int128[ws3.Length];
            var gHi = new Int128[ws3.Length];
            for (int wi = 0; wi < ws3.Length; wi++)
            {
                ulong w = ws3[wi];
                int l0 = (int)(w & 15), l1 = (int)((w >> 4) & 15), l2 = (int)((w >> 8) & 15);
                int nOpp = 0;
                if ((l0 == 0 && l1 == 1) || (l0 == 1 && l1 == 0)) nOpp++;
                if ((l1 == 0 && l2 == 1) || (l1 == 1 && l2 == 0)) nOpp++;
                if ((l2 == 0 && l0 == 1) || (l2 == 1 && l0 == 0)) nOpp++;
                BigInteger lVal = nOpp * du - (nOpp == 2 ? dv : BigInteger.Zero);
                var iv = MakeRationalInterval(-sigma * lVal, D);
                gLo[wi] = iv.Lo; gHi[wi] = iv.Hi;
            }
            var cur = new HashSet<Cell> { gCell };
            Int128[] cLo = gLo, cHi = gHi;
            int dCur = 0;
            foreach (var st in LatticeCore.FindStepPlan(cur, midCells))
            {
                var tab = GetCachedStep(cur, st);
                (cLo, cHi) = LiftFlatInterval(cLo, cHi, dCur, tab, w0A, w1A, w1B, law0A, law1A, law1B, D2);
                dCur += tab.DegInc;
                foreach (var z in st) cur.Add(z);
            }
            (cLo, cHi) = ElevateFlatInterval(cLo, cHi, nMid, dCur, dMid - dCur);
            checked
            {
                for (int i = 0; i < midLo.Length; i++) { midLo[i] += cLo[i]; midHi[i] += cHi[i]; }
            }
        }

        // 2. Lift subpatch contributions inside midCells
        BigInteger mdScale = M * D;
        var directToS = new List<string>();
        foreach (var (tid, wordMap) in subContribs)
        {
            var tCells = subpatches[tid];
            if (!tCells.IsSubsetOf(midCells)) { directToS.Add(tid); continue; }
            int nPt = LatticeCore.BoundaryWalk(tCells).Count;
            var wsT = LatticeCore.GetWords(nPt);
            int dT = subDeg[tid];
            int wStride = dT + 1;
            var cLo = new Int128[wsT.Length * wStride];
            var cHi = new Int128[wsT.Length * wStride];
            foreach (var (w, poly) in wordMap)
            {
                int wi = LatticeCore.FindWordIdx(wsT, w);
                for (int k = 0; k <= dT; k++)
                {
                    var iv = MakeRationalInterval(poly[k], mdScale);
                    cLo[wi * wStride + k] = iv.Lo;
                    cHi[wi * wStride + k] = iv.Hi;
                }
            }
            var cur = new HashSet<Cell>(tCells);
            int dCur = dT;
            foreach (var st in LatticeCore.FindStepPlan(cur, midCells))
            {
                var tab = GetCachedStep(cur, st);
                (cLo, cHi) = LiftFlatInterval(cLo, cHi, dCur, tab, w0A, w1A, w1B, law0A, law1A, law1B, D2);
                dCur += tab.DegInc;
                foreach (var z in st) cur.Add(z);
            }
            (cLo, cHi) = ElevateFlatInterval(cLo, cHi, nMid, dCur, dMid - dCur);
            Parallel.For(0, midLo.Length, i => { checked { midLo[i] += cLo[i]; midHi[i] += cHi[i]; } });
        }

        // 3. Lift midCells -> S
        Int128[] sLo = midLo, sHi = midHi;
        int dS = dMid;
        int nS = LatticeCore.ExpectedWordCounts[nPortsS];
        if (patchName == "6hex_tri")
        {
            var cur = new HashSet<Cell>(midCells);
            List<Cell[]> tailSteps = useM14Hub
                ? LatticeCore.FindStepPlan(midCells, sCells)
                : new List<Cell[]>
                {
                    new[] { ExactVerifier.Corner1[0] },
                    new[] { ExactVerifier.Corner1[1], ExactVerifier.Corner1[2] },
                    new[] { ExactVerifier.Corner2[0] },
                    new[] { ExactVerifier.Corner2[1], ExactVerifier.Corner2[2] },
                };
            foreach (var st in tailSteps)
            {
                var tab = GetCachedStep(cur, st);
                (sLo, sHi) = LiftFlatInterval(sLo, sHi, dS, tab, w0A, w1A, w1B, law0A, law1A, law1B, D2);
                dS += tab.DegInc;
                foreach (var z in st) cur.Add(z);
            }
            foreach (var tid in directToS)
            {
                var tCells = subpatches[tid];
                int nPt = LatticeCore.BoundaryWalk(tCells).Count;
                var wsT = LatticeCore.GetWords(nPt);
                int dT = subDeg[tid];
                int wStride = dT + 1;
                var cLo = new Int128[wsT.Length * wStride];
                var cHi = new Int128[wsT.Length * wStride];
                foreach (var (w, poly) in subContribs[tid])
                {
                    int wi = LatticeCore.FindWordIdx(wsT, w);
                    for (int k = 0; k <= dT; k++)
                    {
                        var iv = MakeRationalInterval(poly[k], mdScale);
                        cLo[wi * wStride + k] = iv.Lo;
                        cHi[wi * wStride + k] = iv.Hi;
                    }
                }
                var c2 = new HashSet<Cell>(tCells);
                int dCur2 = dT;
                foreach (var st in LatticeCore.FindStepPlan(c2, sCells))
                {
                    var tab = GetCachedStep(c2, st);
                    (cLo, cHi) = LiftFlatInterval(cLo, cHi, dCur2, tab, w0A, w1A, w1B, law0A, law1A, law1B, D2);
                    dCur2 += tab.DegInc;
                    foreach (var z in st) c2.Add(z);
                }
                (cLo, cHi) = ElevateFlatInterval(cLo, cHi, nS, dCur2, dS - dCur2);
                Parallel.For(0, sLo.Length, i => { checked { sLo[i] += cLo[i]; sHi[i] += cHi[i]; } });
            }
        }

        // 4. Exterior-port deletions (zero-float directed rounding!)
        var drops = LatticeCore.BuildDropTables(nPortsS);
        PosWeight wQB = MakePosWeight(QB, QDel);
        PosWeight wRemB = MakePosWeight(QDel - QB, QDel);
        PosWeight wQA0 = MakePosWeight(QA0, QDel);
        PosWeight wQA1 = MakePosWeight(QA1, QDel);
        PosWeight wRemA0 = MakePosWeight(QDel - QA0, QDel);
        PosWeight wRemA1 = MakePosWeight(QDel - QA1, QDel);

        for (int pidx = 0; pidx < nPortsS; pidx++)
        {
            int[] dt = drops[pidx];
            bool extIsA = LatticeCore.CellSign(portsS[pidx].OutCell) == 1;
            int sIn = dS + 1;
            if (extIsA)
            {
                int sOut = dS + 2;
                var nLo = new Int128[nS * sOut];
                var nHi = new Int128[nS * sOut];
                Parallel.For(0, nS, wi =>
                {
                    int dw = dt[wi];
                    int iOff = wi * sIn, oOff = wi * sOut;
                    if (dw == wi)
                    {
                        // Fixed point: q_A(t) + (1 - q_A(t)) = (X + Y) identically (ZERO rounding error!)
                        checked
                        {
                            for (int d = 0; d < sIn; d++)
                            {
                                Int128 a = sLo[iOff + d], b = sHi[iOff + d];
                                nLo[oOff + d] += a; nLo[oOff + d + 1] += a;
                                nHi[oOff + d] += b; nHi[oOff + d + 1] += b;
                            }
                        }
                        return;
                    }
                    for (int d = 0; d < sIn; d++)
                    {
                        Int128 a = sLo[iOff + d], b = sHi[iOff + d];
                        if (a != 0 || b != 0)
                        {
                            AddMulPos(ref nLo[oOff + d], ref nHi[oOff + d], a, b, wQA0);
                            AddMulPos(ref nLo[oOff + d + 1], ref nHi[oOff + d + 1], a, b, wQA1);
                        }
                    }
                    if (dw >= 0)
                    {
                        int dOff = dw * sIn;
                        for (int d = 0; d < sIn; d++)
                        {
                            Int128 a = sLo[dOff + d], b = sHi[dOff + d];
                            if (a != 0 || b != 0)
                            {
                                AddMulPos(ref nLo[oOff + d], ref nHi[oOff + d], a, b, wRemA0);
                                AddMulPos(ref nLo[oOff + d + 1], ref nHi[oOff + d + 1], a, b, wRemA1);
                            }
                        }
                    }
                });
                sLo = nLo; sHi = nHi; dS++;
            }
            else
            {
                // In-place using idempotency! Fixed points dw == wi are unchanged!
                Parallel.For(0, nS, wi =>
                {
                    int dw = dt[wi];
                    if (dw == wi) return;
                    int iOff = wi * sIn;
                    int dOff = dw >= 0 ? dw * sIn : -1;
                    for (int d = 0; d < sIn; d++)
                    {
                        Int128 accLo = 0, accHi = 0;
                        AddMulPos(ref accLo, ref accHi, sLo[iOff + d], sHi[iOff + d], wQB);
                        if (dw >= 0) AddMulPos(ref accLo, ref accHi, sLo[dOff + d], sHi[dOff + d], wRemB);
                        sLo[iOff + d] = accLo;
                        sHi[iOff + d] = accHi;
                    }
                });
            }
        }

        // 5. D_3 orbit summation & strict positivity check (minLo > 0!)
        var wsS = LatticeCore.GetWords(nPortsS);
        int stride = dS + 1;
        var visited = new bool[nS];
        var orbList = new List<int[]>();
        for (int wi = 0; wi < nS; wi++)
        {
            if (visited[wi]) continue;
            var mem = new HashSet<int>();
            ulong w = wsS[wi];
            foreach (var perm in d3Perms)
            {
                int pi = LatticeCore.FindWordIdx(wsS, LatticeCore.PermuteWordPacked(w, perm));
                mem.Add(pi);
                visited[pi] = true;
            }
            orbList.Add(mem.ToArray());
        }

        var minLos = new Int128[orbList.Count];
        var minHis = new Int128[orbList.Count];
        Parallel.For(0, orbList.Count, oi =>
        {
            var mem = orbList[oi];
            Int128 bLo = Int128.MaxValue, bHi = Int128.MaxValue;
            checked
            {
                for (int d = 0; d < stride; d++)
                {
                    Int128 sumLo = 0, sumHi = 0;
                    for (int m = 0; m < mem.Length; m++)
                    {
                        int off = mem[m] * stride + d;
                        sumLo += sLo[off];
                        sumHi += sHi[off];
                    }
                    if (sumLo < bLo) { bLo = sumLo; bHi = sumHi; }
                }
            }
            minLos[oi] = bLo;
            minHis[oi] = bHi;
        });

        Int128 globalMinLo = Int128.MaxValue, globalMinHi = Int128.MaxValue;
        for (int oi = 0; oi < orbList.Count; oi++)
        {
            if (minLos[oi] < globalMinLo) { globalMinLo = minLos[oi]; globalMinHi = minHis[oi]; }
        }

        if (globalMinLo <= 0)
            throw new InvalidOperationException($"ZERO-FLOAT INTERVAL VERIFICATION FAILED: minLo = {globalMinLo} <= 0 (minHi = {globalMinHi})");

        Console.WriteLine($"[C# ZERO-FLOAT INT128 VERIFIED] patch={patchName}, sigma={sigma:+0;-0}, P={P}/{Q}, orbits={orbList.Count}, deg={dS}, entries={entryCount}, min_lo={globalMinLo}, min_hi={globalMinHi}, scale=2^{ScaleBits} ({sw.ElapsedMilliseconds}ms)");
        return ("PASS", orbList.Count, dS, entryCount, globalMinLo, globalMinHi);
    }
}
