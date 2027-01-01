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
/// Standalone ZERO-FLOAT exact BigInteger verifier for C_115 = p_c(K) certificates
/// on both 3hex (13 cells, 8,767 D_3 orbits) and 6hex_tri (22 cells, 648,906 D_3 orbits).
/// </summary>
public static class ExactVerifier
{
    public static readonly Cell[] Corner0 = { new(-1, 2), new(-2, 4), new(-1, 5) };
    public static readonly Cell[] Corner1 = { new(5, -4), new(7, -5), new(8, -4) };
    public static readonly Cell[] Corner2 = { new(5, 5), new(7, 4), new(8, 2) };

    public static BigInteger[] ElevateSingle(BigInteger[] poly, int steps)
    {
        if (steps < 0) throw new InvalidOperationException($"Negative elevation steps ({steps})");
        var cur = poly;
        for (int s = 0; s < steps; s++)
        {
            var nxt = new BigInteger[cur.Length + 1];
            for (int i = 0; i < cur.Length; i++)
            {
                var v = cur[i];
                if (!v.IsZero) { nxt[i] += v; nxt[i + 1] += v; }
            }
            cur = nxt;
        }
        return cur;
    }

    public static HashSet<Cell> BuildM14Cells(HashSet<Cell> sCells)
        => sCells.Where(u => sCells.Contains(new Cell(u.X - 3, u.Y))).ToHashSet();

    public static BigInteger[][] ElevateBatch(BigInteger[][] vec, int steps)
    {
        if (steps < 0) throw new InvalidOperationException($"Negative elevation steps ({steps}); subpatch must contain at least one A-cell");
        if (steps == 0) return vec;
        int n = vec.Length;
        int dIn = vec[0].Length - 1;
        int dOut = dIn + steps;
        var outVec = new BigInteger[n][];
        Parallel.For(0, n, wi =>
        {
            var cur = vec[wi];
            for (int s = 0; s < steps; s++)
            {
                var nxt = new BigInteger[cur.Length + 1];
                for (int i = 0; i < cur.Length; i++)
                {
                    var v = cur[i];
                    if (!v.IsZero)
                    {
                        nxt[i] += v;
                        nxt[i + 1] += v;
                    }
                }
                cur = nxt;
            }
            outVec[wi] = cur;
        });
        return outVec;
    }

    public static BigInteger[][] LiftBatchExact(
        BigInteger[][] vec,
        StepTable tab,
        BigInteger[] law0A,
        BigInteger[] law1A,
        BigInteger[] law1B)
    {
        int nBig = tab.NBig;
        int K = tab.K;
        int dIn = vec[0].Length - 1;
        int dOut = dIn + tab.DegInc;
        var outVec = new BigInteger[nBig][];

        BigInteger[]? pw0 = null;
        BigInteger[]? pw1 = null;
        if (tab.IsTwoCell)
        {
            pw0 = new BigInteger[K];
            pw1 = new BigInteger[K];
            for (int pid = 0; pid < K; pid++)
            {
                BigInteger s0 = BigInteger.Zero, s1 = BigInteger.Zero;
                foreach (var (j0, j1) in tab.PartPairs![pid])
                {
                    if (tab.IsA0)
                    {
                        s0 += law0A[j0] * law1B[j1];
                        s1 += law1A[j0] * law1B[j1];
                    }
                    else
                    {
                        s0 += law1B[j0] * law0A[j1];
                        s1 += law1B[j0] * law1A[j1];
                    }
                }
                pw0[pid] = s0;
                pw1[pid] = s1;
            }
        }

        Parallel.For(0, nBig, wi =>
        {
            var acc = new BigInteger[dOut + 1];
            int baseOff = wi * K;
            if (!tab.IsTwoCell)
            {
                bool isA = tab.IsA0;
                for (int j = 0; j < 5; j++)
                {
                    int si = tab.Targets[baseOff + j];
                    if (si < 0) continue;
                    var src = vec[si];
                    if (isA)
                    {
                        BigInteger w0 = law0A[j], w1 = law1A[j];
                        for (int d = 0; d <= dIn; d++)
                        {
                            var v = src[d];
                            if (!v.IsZero)
                            {
                                acc[d] += v * w0;
                                acc[d + 1] += v * w1;
                            }
                        }
                    }
                    else
                    {
                        BigInteger w1 = law1B[j];
                        for (int d = 0; d <= dIn; d++)
                        {
                            var v = src[d];
                            if (!v.IsZero) acc[d] += v * w1;
                        }
                    }
                }
            }
            else
            {
                for (int pid = 0; pid < K; pid++)
                {
                    int si = tab.Targets[baseOff + pid];
                    if (si < 0) continue;
                    var src = vec[si];
                    BigInteger w0 = pw0![pid], w1 = pw1![pid];
                    for (int d = 0; d <= dIn; d++)
                    {
                        var v = src[d];
                        if (!v.IsZero)
                        {
                            acc[d] += v * w0;
                            acc[d + 1] += v * w1;
                        }
                    }
                }
            }
            outVec[wi] = acc;
        });
        return outVec;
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

    public static (string Status, int NumOrbits, int FinalDeg, int Entries, BigInteger MinCoeff) VerifyCertificateFile(string jsonPath)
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

        BigInteger martiniVal = 3 * u0 * u1 - v0 * v1 - D * D;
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

        var (sCells, gCell) = LatticeCore.PatchCells(patchName);
        var portsS = LatticeCore.BoundaryWalk(sCells);
        int nPortsS = portsS.Count;
        if (portsS.Select(p => p.OutCell).Distinct().Count() != nPortsS)
            throw new InvalidOperationException("Exterior cells not pairwise distinct");
        int nAS = sCells.Count(z => LatticeCore.CellSign(z) == 1);

        var d3Perms = new List<int[]>();
        foreach (var (perm, iso) in LatticeCore.FindColourPreservingIsometries(sCells, sCells))
            if (iso.Apply(gCell) == gCell) d3Perms.Add(perm);
        if (d3Perms.Count != 6) throw new InvalidOperationException($"Expected 6 D_3 symmetries, got {d3Perms.Count}");

        // Parse subpatches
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
            var caPoly = ElevateSingle(coeffsArr, da - (coeffsArr.Length - 1));
            if (!subContribs.TryGetValue(tidA, out var ca)) subContribs[tidA] = ca = new Dictionary<ulong, BigInteger[]>();
            if (!ca.TryGetValue(wa, out var pa)) ca[wa] = pa = new BigInteger[da + 1];
            for (int i = 0; i <= da; i++) pa[i] += dv * caPoly[i];

            int db = subDeg[tidB];
            var cbPoly = ElevateSingle(coeffsArr, db - (coeffsArr.Length - 1));
            if (!subContribs.TryGetValue(tidB, out var cb)) subContribs[tidB] = cb = new Dictionary<ulong, BigInteger[]>();
            if (!cb.TryGetValue(wb, out var pb)) cb[wb] = pb = new BigInteger[db + 1];
            for (int i = 0; i <= db; i++) pb[i] -= dv * cbPoly[i];
        }

        // Factor through V10 or M14 when patch == 6hex_tri
        bool useM14Hub = false;
        HashSet<Cell> midCells;
        if (patchName == "6hex_tri")
        {
            var v10Cells = new HashSet<Cell>(LatticeCore.PatchCells("3hex").Cells.Concat(Corner0));
            var m14Cells = BuildM14Cells(sCells);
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
        var wsMid = LatticeCore.GetWords(nPortsMid);
        int nAMid = midCells.Count(z => LatticeCore.CellSign(z) == 1);
        int dMid = nAMid - 1 + weightDeg;
        var totalMid = new BigInteger[wsMid.Length][];
        for (int i = 0; i < wsMid.Length; i++) totalMid[i] = new BigInteger[dMid + 1];

        var stepCache = new Dictionary<string, StepTable>();
        StepTable GetCachedStep(HashSet<Cell> cur, Cell[] step)
        {
            string key = string.Join(";", cur.OrderBy(z => z).Select(z => $"{z.X},{z.Y}")) + "|" +
                         string.Join(";", step.Select(z => $"{z.X},{z.Y}"));
            if (!stepCache.TryGetValue(key, out var tab))
                stepCache[key] = tab = LatticeCore.BuildStepTable(cur, step);
            return tab;
        }

        void AccumulateInto(BigInteger[][] target, BigInteger[][] src, int targetDeg)
        {
            var elev = ElevateBatch(src, targetDeg - (src[0].Length - 1));
            Parallel.For(0, target.Length, wi =>
            {
                var dst = target[wi];
                var s = elev[wi];
                for (int d = 0; d <= targetDeg; d++) dst[d] += s[d];
            });
        }

        // 1. Lift base derivative term {g} into midCells
        {
            var ws3 = LatticeCore.GetWords(3);
            var vecG = new BigInteger[ws3.Length][];
            for (int wi = 0; wi < ws3.Length; wi++)
            {
                ulong w = ws3[wi];
                int l0 = (int)(w & 15), l1 = (int)((w >> 4) & 15), l2 = (int)((w >> 8) & 15);
                int nOpp = 0;
                if ((l0 == 0 && l1 == 1) || (l0 == 1 && l1 == 0)) nOpp++;
                if ((l1 == 0 && l2 == 1) || (l1 == 1 && l2 == 0)) nOpp++;
                if ((l2 == 0 && l0 == 1) || (l2 == 1 && l0 == 0)) nOpp++;
                BigInteger lVal = nOpp * du - (nOpp == 2 ? dv : BigInteger.Zero);
                vecG[wi] = new[] { -sigma * M * lVal };
            }
            var cur = new HashSet<Cell> { gCell };
            var vec = vecG;
            foreach (var st in LatticeCore.FindStepPlan(cur, midCells))
            {
                var tab = GetCachedStep(cur, st);
                vec = LiftBatchExact(vec, tab, law0A, law1A, law1B);
                foreach (var z in st) cur.Add(z);
            }
            AccumulateInto(totalMid, vec, dMid);
        }

        // 2. Lift all subpatch contributions (into midCells if subset, else directly into S)
        var directToS = new List<string>();
        foreach (var (tid, wordMap) in subContribs)
        {
            var tCells = subpatches[tid];
            if (!tCells.IsSubsetOf(midCells)) { directToS.Add(tid); continue; }
            int nPt = LatticeCore.BoundaryWalk(tCells).Count;
            var wsT = LatticeCore.GetWords(nPt);
            BigInteger scaleD = BigInteger.Pow(D, tCells.Count - 1);
            int dT = subDeg[tid];
            var vec = new BigInteger[wsT.Length][];
            for (int i = 0; i < wsT.Length; i++) vec[i] = new BigInteger[dT + 1];
            foreach (var (w, poly) in wordMap)
            {
                int wi = LatticeCore.FindWordIdx(wsT, w);
                for (int k = 0; k <= dT; k++) vec[wi][k] = poly[k] * scaleD;
            }
            var cur = new HashSet<Cell>(tCells);
            foreach (var st in LatticeCore.FindStepPlan(cur, midCells))
            {
                var tab = GetCachedStep(cur, st);
                vec = LiftBatchExact(vec, tab, law0A, law1A, law1B);
                foreach (var z in st) cur.Add(z);
            }
            AccumulateInto(totalMid, vec, dMid);
        }

        // 3. Lift midCells -> S
        BigInteger[][] totalS;
        int dBase = nAS - 1 + weightDeg;
        if (patchName == "6hex_tri")
        {
            var cur = new HashSet<Cell>(midCells);
            var vec = totalMid;
            List<Cell[]> tailSteps = useM14Hub
                ? LatticeCore.FindStepPlan(midCells, sCells)
                : new List<Cell[]>
                {
                    new[] { Corner1[0] },
                    new[] { Corner1[1], Corner1[2] },
                    new[] { Corner2[0] },
                    new[] { Corner2[1], Corner2[2] },
                };
            foreach (var st in tailSteps)
            {
                var tab = GetCachedStep(cur, st);
                vec = LiftBatchExact(vec, tab, law0A, law1A, law1B);
                foreach (var z in st) cur.Add(z);
            }
            totalS = vec;
            // Handle any subpatch not inside midCells
            foreach (var tid in directToS)
            {
                var tCells = subpatches[tid];
                int nPt = LatticeCore.BoundaryWalk(tCells).Count;
                var wsT = LatticeCore.GetWords(nPt);
                BigInteger scaleD = BigInteger.Pow(D, tCells.Count - 1);
                int dT = subDeg[tid];
                var v2 = new BigInteger[wsT.Length][];
                for (int i = 0; i < wsT.Length; i++) v2[i] = new BigInteger[dT + 1];
                foreach (var (w, poly) in subContribs[tid])
                {
                    int wi = LatticeCore.FindWordIdx(wsT, w);
                    for (int k = 0; k <= dT; k++) v2[wi][k] = poly[k] * scaleD;
                }
                var c2 = new HashSet<Cell>(tCells);
                foreach (var st in LatticeCore.FindStepPlan(c2, sCells))
                {
                    var tab = GetCachedStep(c2, st);
                    v2 = LiftBatchExact(v2, tab, law0A, law1A, law1B);
                    foreach (var z in st) c2.Add(z);
                }
                AccumulateInto(totalS, v2, dBase);
            }
        }
        else
        {
            totalS = totalMid;
        }

        // 4. In-place exact exterior-port deletion using idempotency drop[drop[w]] == drop[w]!
        var drops = LatticeCore.BuildDropTables(nPortsS);
        BigInteger remB = QDel - QB;
        BigInteger remA0 = QDel - QA0;
        BigInteger remA1 = QDel - QA1;
        for (int pidx = 0; pidx < nPortsS; pidx++)
        {
            int[] dt = drops[pidx];
            bool extIsA = LatticeCore.CellSign(portsS[pidx].OutCell) == 1;
            int dCur = totalS[0].Length - 1;
            if (extIsA)
            {
                // Phase 1: non-fixed points (dt[wi] != wi), reading unmodified fixed points dt[wi]
                Parallel.For(0, totalS.Length, wi =>
                {
                    int dw = dt[wi];
                    if (dw == wi) return;
                    var src = totalS[wi];
                    var nxt = new BigInteger[dCur + 2];
                    for (int d = 0; d <= dCur; d++)
                    {
                        var v = src[d];
                        if (!v.IsZero) { nxt[d] += v * QA0; nxt[d + 1] += v * QA1; }
                    }
                    if (dw >= 0)
                    {
                        var sd = totalS[dw];
                        for (int d = 0; d <= dCur; d++)
                        {
                            var v = sd[d];
                            if (!v.IsZero) { nxt[d] += v * remA0; nxt[d + 1] += v * remA1; }
                        }
                    }
                    totalS[wi] = nxt;
                });
                // Phase 2: fixed points (dt[wi] == wi) -> q_A(t) + (1 - q_A(t)) = Q_del * (X + Y)
                Parallel.For(0, totalS.Length, wi =>
                {
                    if (dt[wi] != wi) return;
                    var src = totalS[wi];
                    var nxt = new BigInteger[dCur + 2];
                    for (int d = 0; d <= dCur; d++)
                    {
                        var v = src[d];
                        if (!v.IsZero) { var qv = v * QDel; nxt[d] += qv; nxt[d + 1] += qv; }
                    }
                    totalS[wi] = nxt;
                });
            }
            else
            {
                Parallel.For(0, totalS.Length, wi =>
                {
                    int dw = dt[wi];
                    if (dw == wi) return;
                    var src = totalS[wi];
                    var nxt = new BigInteger[dCur + 1];
                    for (int d = 0; d <= dCur; d++)
                    {
                        var v = src[d];
                        if (!v.IsZero) nxt[d] += v * QB;
                    }
                    if (dw >= 0)
                    {
                        var sd = totalS[dw];
                        for (int d = 0; d <= dCur; d++)
                        {
                            var v = sd[d];
                            if (!v.IsZero) nxt[d] += v * remB;
                        }
                    }
                    totalS[wi] = nxt;
                });
                Parallel.For(0, totalS.Length, wi =>
                {
                    if (dt[wi] != wi) return;
                    var src = totalS[wi];
                    var nxt = new BigInteger[dCur + 1];
                    for (int d = 0; d <= dCur; d++)
                        if (!src[d].IsZero) nxt[d] = src[d] * QDel;
                    totalS[wi] = nxt;
                });
            }
        }

        // 5. D_3 orbit summation & strict positivity check
        var wsS = LatticeCore.GetWords(nPortsS);
        int finalDeg = totalS[0].Length - 1;
        var visited = new bool[wsS.Length];
        int numOrbits = 0;
        BigInteger? minCoeff = null;
        var orbList = new List<int[]>();
        for (int wi = 0; wi < wsS.Length; wi++)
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
            numOrbits++;
        }

        var mins = new BigInteger[orbList.Count];
        Parallel.For(0, orbList.Count, oi =>
        {
            var mem = orbList[oi];
            BigInteger localMin = BigInteger.Zero;
            bool first = true;
            for (int d = 0; d <= finalDeg; d++)
            {
                BigInteger s = BigInteger.Zero;
                for (int m = 0; m < mem.Length; m++) s += totalS[mem[m]][d];
                if (first || s < localMin) { localMin = s; first = false; }
            }
            mins[oi] = localMin;
        });
        foreach (var mv in mins)
            if (minCoeff is null || mv < minCoeff.Value) minCoeff = mv;

        if (minCoeff is null || minCoeff.Value <= 0)
            throw new InvalidOperationException($"VERIFICATION FAILED: min_bernstein_coeff = {minCoeff} <= 0");

        Console.WriteLine($"[C# ZERO-FLOAT VERIFIED] patch={patchName}, sigma={sigma:+0;-0}, P={P}/{Q}, orbits={numOrbits}, deg={finalDeg}, entries={entryCount}, min_coeff={minCoeff.Value} ({sw.ElapsedMilliseconds}ms)");
        return ("PASS", numOrbits, finalDeg, entryCount, minCoeff.Value);
    }
}
