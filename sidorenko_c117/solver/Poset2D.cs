using System;
using System.Collections.Generic;
using System.Linq;

namespace SidorenkoSolver;

public readonly struct ReqConstraint
{
    public readonly int Chain;
    public readonly int MinHeight;
    public ReqConstraint(int chain, int minHeight) { Chain = chain; MinHeight = minHeight; }
}

public sealed class Poset2D
{
    public int N { get; }
    public (long U, long V)[] Points { get; }
    public string Name { get; }

    // Dilworth chain decomposition
    public int Width { get; }
    public int MaxChainLen { get; }
    public int BitsPerChain { get; }
    public int[] ChainLens { get; }
    public int[][] ChainElems { get; } // ChainElems[c][pos] = elem index in 0..N-1
    public int[] ElemToChain { get; }
    public int[] ElemToPos { get; }

    // Transitively reduced predecessor constraints for adding ChainElems[c][pos]
    public ReqConstraint[][][] Reqs { get; } // Reqs[c][pos] -> array of (otherChain, minHeight)

    // Predecessor bitsets (for small-N verification & transitive reduction)
    public ulong[][] PredBits { get; } // PredBits[i][word] = 1 iff elem j <_P elem i

    // Self-conjugacy & 180-deg dual symmetry (explicitly verified!)
    public bool IsSelfConjugate { get; }
    public int[]? ConjMap { get; } // P -> P_bar bijection

    public bool IsDualSymmetric { get; }
    public int[]? DualMap { get; } // P -> P^op order-reversing bijection

    // For fast MITM 180-deg complement mapping:
    // DualChain[c], DualPos[c][pos] = where DualMap[ChainElems[c][pos]] lives!
    // Wait: if we map a downset I of size k to J = DualMap(P \ I):
    // Since DualMap reverses P, for each chain c', elements of c' in J are a prefix!
    // Specifically, an element e = ChainElems[c'][p'] is in J iff DualMap^-1(e) is NOT in I!
    // Let InvDualMap[e] = DualMap^-1(e). Since DualMap is an involution (or bijection),
    // for each chain c' and pos p', let (srcC, srcP) = (ElemToChain[InvDualMap[e]], ElemToPos[InvDualMap[e]]).
    // Wait: even cleaner! Because DualMap reverses chains, DualMap(C_c) is a chain of P^op = chain of P reversed,
    // though Patience sorting might assign elements of DualMap(C_c) to different chains!
    // So to compute J = DualMap(P \ I) in O(N) or O(W) for ANY ideal I:
    //   Actually, for each chain c, if I has height h_c, then the elements of P \ I in chain c are pos >= h_c.
    //   Even faster: for each chain c' of J, J's height h'_{c'} is the count of elements in chain c' whose
    //   InvDualMap(e) is NOT in I! Even simpler: since J is GUARANTEED to be a valid downset of P,
    //   its elements in chain c' form a contiguous prefix [0 .. h'_{c'} - 1]!
    //   So we just check where the boundary is — OR precompute for each (c, pos) its DualTargetChain[c][pos]
    //   and DualTargetPos[c][pos], and note that for each c', h'_{c'} = max { p' + 1 : InvDual(c', p') not in I }!
    //   WAIT EVEN FASTER:
    //     Since I has height h_c on chain c, element (c, p) is in P \ I iff p >= h_c.
    //     In particular, if I is stored as heights h[0..W-1], then for each target chain c':
    //     we can find h'[c'] by binary search or checking the (at most W) source chains,
    //     OR simply: DualMap maps the MINIMAL elements of P \ I (only <= W elements!!) to the MAXIMAL elements of J!!
    //     Wait: an ideal J is uniquely determined by its maximal elements, OR we just loop over target chains c'
    //     from the top/middle using a small lookup table: for each (c', p') store (srcChain, srcPos);
    //     binary search p' in [0..len(c')-1] for the largest p' with h[srcChain] <= srcPos takes O(W log L) = ~80 ops!!
    public int[][] InvDualSrcChain { get; }
    public int[][] InvDualSrcPos { get; }

    public Poset2D(string name, (long U, long V)[] rawPoints)
    {
        Name = name;
        // Deduplicate & sort by L1 = (U ASC, V ASC)
        var uniq = rawPoints.Distinct().OrderBy(p => p.U).ThenBy(p => p.V).ToArray();
        Points = uniq;
        N = uniq.Length;

        int words = (N + 63) / 64;
        PredBits = new ulong[N][];
        for (int i = 0; i < N; i++) PredBits[i] = new ulong[words];

        // Balanced 2D poset:
        //   L1 = (U ASC, V ASC)
        //   L2 = (V ASC, U DESC)
        //   P     = L1 cap L2      : i <_P j      iff U_i <= U_j && V_i < V_j
        //   P_bar = L1 cap rev(L2) : i <_{Pbar} j iff U_i < U_j  && V_i >= V_j
        for (int i = 0; i < N; i++)
        {
            long ui = uniq[i].U, vi = uniq[i].V;
            for (int j = i + 1; j < N; j++)
            {
                // Since sorted by (U ASC, V ASC), ui <= uj always.
                if (vi < uniq[j].V)
                {
                    PredBits[j][i >> 6] |= 1UL << (i & 63);
                }
            }
        }

        // Verify self-conjugacy via 90-degree rotation (U, V) -> (-V, U)
        var coordToIdx = new Dictionary<(long, long), int>(N);
        for (int i = 0; i < N; i++) coordToIdx[uniq[i]] = i;

        int[] conj = new int[N];
        bool selfConj = true;
        for (int i = 0; i < N; i++)
        {
            // Check phi(u, v) = (-v, u):
            //   u1' <= u2' && v1' < v2'  <=>  -v1 <= -v2 && u1 < u2  <=>  v1 >= v2 && u1 < u2  <=>  i <_{P_bar} j !!
            //   So phi maps P_bar isomorphically onto P (hence phi^-1 maps P onto P_bar)!
            var rot = (-uniq[i].V, uniq[i].U);
            if (!coordToIdx.TryGetValue(rot, out int j))
            {
                selfConj = false;
                break;
            }
            conj[i] = j;
        }
        if (selfConj)
        {
            // Double-check bijection + exact order isomorphism on ALL pairs
            bool[] seen = new bool[N];
            for (int i = 0; i < N; i++)
            {
                if (seen[conj[i]]) { selfConj = false; break; }
                seen[conj[i]] = true;
            }
            if (selfConj)
            {
                for (int i = 0; i < N && selfConj; i++)
                {
                    for (int j = i + 1; j < N; j++)
                    {
                        bool inPbar = (uniq[i].U < uniq[j].U) && (uniq[i].V >= uniq[j].V);
                        int ci = conj[i], cj = conj[j];
                        bool inP_mapped = (uniq[ci].U <= uniq[cj].U) && (uniq[ci].V < uniq[cj].V);
                        if (inPbar != inP_mapped) { selfConj = false; break; }
                    }
                }
            }
        }
        IsSelfConjugate = selfConj;
        ConjMap = selfConj ? conj : null;

        // Verify 180-degree dual symmetry: (U, V) -> (-U, -V) (or shifted center 2*cU - U, 2*cV - V!)
        long sumU = 0, sumV = 0;
        for (int i = 0; i < N; i++) { sumU += uniq[i].U; sumV += uniq[i].V; }
        bool dualSym = (N > 0) && ((2 * sumU) % N == 0) && ((2 * sumV) % N == 0);
        int[] dual = new int[N];
        if (dualSym)
        {
            long twoCu = (2 * sumU) / N;
            long twoCv = (2 * sumV) / N;
            for (int i = 0; i < N; i++)
            {
                var opp = (twoCu - uniq[i].U, twoCv - uniq[i].V);
                if (!coordToIdx.TryGetValue(opp, out int j))
                {
                    dualSym = false;
                    break;
                }
                dual[i] = j;
            }
            if (dualSym)
            {
                for (int i = 0; i < N && dualSym; i++)
                {
                    for (int j = 0; j < N; j++)
                    {
                        if (i == j) continue;
                        bool lt = (uniq[i].U <= uniq[j].U) && (uniq[i].V < uniq[j].V);
                        int di = dual[i], dj = dual[j];
                        bool revLt = (uniq[dj].U <= uniq[di].U) && (uniq[dj].V < uniq[di].V);
                        if (lt != revLt) { dualSym = false; break; }
                    }
                }
            }
        }
        IsDualSymmetric = dualSym;
        DualMap = dualSym ? dual : null;

        // Dilworth minimum chain decomposition via Patience sorting on (U ASC, V ASC)
        // Since sorted by (U ASC, V ASC), attaching elem to chain with largest tail V < elem.V
        // yields an exact minimum chain partition!
        var chains = new List<List<int>>();
        for (int i = 0; i < N; i++)
        {
            long v = uniq[i].V;
            int bestC = -1;
            long bestV = long.MinValue;
            for (int c = 0; c < chains.Count; c++)
            {
                long tv = uniq[chains[c][^1]].V;
                if (tv < v && tv > bestV)
                {
                    bestV = tv;
                    bestC = c;
                }
            }
            if (bestC >= 0) chains[bestC].Add(i);
            else chains.Add(new List<int> { i });
        }

        Width = chains.Count;
        ChainLens = chains.Select(c => c.Count).ToArray();
        ChainElems = chains.Select(c => c.ToArray()).ToArray();
        MaxChainLen = ChainLens.Length > 0 ? ChainLens.Max() : 0;
        int bpc = 1;
        while ((1 << bpc) <= MaxChainLen) bpc++;
        BitsPerChain = bpc;

        ElemToChain = new int[N];
        ElemToPos = new int[N];
        for (int c = 0; c < Width; c++)
        {
            for (int p = 0; p < ChainLens[c]; p++)
            {
                int e = ChainElems[c][p];
                ElemToChain[e] = c;
                ElemToPos[e] = p;
            }
        }

        // Build transitively reduced predecessor requirements Reqs[c][pos]:
        // Element e = ChainElems[c][pos] requires, for each other chain c2 != c,
        // h[c2] >= maxPredHeight[c2] where maxPredHeight[c2] = 1 + max{ p2 : ChainElems[c2][p2] <_P e }.
        // Transitive reduction: if ChainElems[c2][p2] <_P ChainElems[c][pos-1], that requirement is ALREADY
        // satisfied whenever h[c] == pos (since (c, pos-1) is already in the ideal!), AND if
        // ChainElems[c2][p2] <_P ChainElems[c3][p3] where (c3, p3+1) is ALSO required, we can drop (c2, p2+1)!
        Reqs = new ReqConstraint[Width][][];
        for (int c = 0; c < Width; c++)
        {
            Reqs[c] = new ReqConstraint[ChainLens[c]][];
            for (int pos = 0; pos < ChainLens[c]; pos++)
            {
                int e = ChainElems[c][pos];
                int prevE = pos > 0 ? ChainElems[c][pos - 1] : -1;

                // Raw required max element index on each other chain c2
                int[] rawMaxPos = new int[Width];
                Array.Fill(rawMaxPos, -1);
                for (int c2 = 0; c2 < Width; c2++)
                {
                    if (c2 == c) continue;
                    for (int p2 = ChainLens[c2] - 1; p2 >= 0; p2--)
                    {
                        int e2 = ChainElems[c2][p2];
                        if ((PredBits[e][e2 >> 6] & (1UL << (e2 & 63))) != 0)
                        {
                            rawMaxPos[c2] = p2;
                            break;
                        }
                    }
                }

                // Remove any (c2, p2) already implied by prevE or by another (c3, p3)!
                var reduced = new List<ReqConstraint>();
                for (int c2 = 0; c2 < Width; c2++)
                {
                    int p2 = rawMaxPos[c2];
                    if (p2 < 0) continue;
                    int e2 = ChainElems[c2][p2];

                    // Implied by prevE?
                    if (prevE >= 0 && (PredBits[prevE][e2 >> 6] & (1UL << (e2 & 63))) != 0)
                        continue;

                    // Implied by another required (c3, p3)?
                    bool implied = false;
                    for (int c3 = 0; c3 < Width; c3++)
                    {
                        if (c3 == c2 || rawMaxPos[c3] < 0) continue;
                        int e3 = ChainElems[c3][rawMaxPos[c3]];
                        if ((PredBits[e3][e2 >> 6] & (1UL << (e2 & 63))) != 0)
                        {
                            implied = true;
                            break;
                        }
                    }
                    if (!implied)
                        reduced.Add(new ReqConstraint(c2, p2 + 1));
                }
                Reqs[c][pos] = reduced.ToArray();
            }
        }

        // Precompute InvDualSrcChain/Pos for O(W log L) MITM dual ideal lookup
        InvDualSrcChain = new int[Width][];
        InvDualSrcPos = new int[Width][];
        if (IsDualSymmetric && DualMap != null)
        {
            int[] invDual = new int[N];
            for (int i = 0; i < N; i++) invDual[DualMap[i]] = i;
            for (int c = 0; c < Width; c++)
            {
                InvDualSrcChain[c] = new int[ChainLens[c]];
                InvDualSrcPos[c] = new int[ChainLens[c]];
                for (int p = 0; p < ChainLens[c]; p++)
                {
                    int src = invDual[ChainElems[c][p]];
                    InvDualSrcChain[c][p] = ElemToChain[src];
                    InvDualSrcPos[c][p] = ElemToPos[src];
                }
            }
        }
    }

    public Poset2D Conjugate()
    {
        var pts = new (long U, long V)[N];
        for (int i = 0; i < N; i++) pts[i] = (-Points[i].V, Points[i].U);
        return new Poset2D(Name + "_conj", pts);
    }

    // ---- Shape Generators ----
    public static (long X, long Y)[] MakeDisc(int r2)
    {
        int r = (int)Math.Ceiling(Math.Sqrt(r2));
        var pts = new List<(long, long)>();
        for (int x = -r; x <= r; x++)
            for (int y = -r; y <= r; y++)
                if (x * x + y * y <= r2)
                    pts.Add((x, y));
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeHalfDisc(int fourR2)
    {
        // Half-integer centered disc: (2x+1)^2 + (2y+1)^2 <= fourR2
        int r = (int)Math.Ceiling(Math.Sqrt(fourR2) / 2.0) + 1;
        var pts = new List<(long, long)>();
        for (int x = -r; x <= r; x++)
            for (int y = -r; y <= r; y++)
            {
                long a = 2L * x + 1, b = 2L * y + 1;
                if (a * a + b * b <= fourR2)
                    pts.Add((a, b));
            }
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeSquare(int side)
    {
        var pts = new List<(long, long)>();
        for (int i = 0; i < side; i++)
            for (int j = 0; j < side; j++)
                pts.Add((2L * i - (side - 1), 2L * j - (side - 1)));
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeOctagon(int side, int cut)
    {
        var pts = new List<(long, long)>();
        for (int i = 0; i < side; i++)
            for (int j = 0; j < side; j++)
            {
                int d1 = i + j;
                int d2 = (side - 1 - i) + j;
                int d3 = i + (side - 1 - j);
                int d4 = (side - 1 - i) + (side - 1 - j);
                if (Math.Min(Math.Min(d1, d2), Math.Min(d3, d4)) >= cut)
                    pts.Add((2L * i - (side - 1), 2L * j - (side - 1)));
            }
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeSuperellipse(double p, double radius, bool halfInt)
    {
        int lim = (int)Math.Ceiling(radius) + 1;
        var pts = new List<(long, long)>();
        double rp = Math.Pow(radius, p) + 1e-9;
        if (!halfInt)
        {
            for (int x = -lim; x <= lim; x++)
                for (int y = -lim; y <= lim; y++)
                    if (Math.Pow(Math.Abs(x), p) + Math.Pow(Math.Abs(y), p) <= rp)
                        pts.Add((x, y));
        }
        else
        {
            for (int x = -lim; x <= lim; x++)
                for (int y = -lim; y <= lim; y++)
                {
                    double fx = x + 0.5, fy = y + 0.5;
                    if (Math.Pow(Math.Abs(fx), p) + Math.Pow(Math.Abs(fy), p) <= rp)
                        pts.Add((2L * x + 1, 2L * y + 1));
                }
        }
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeTrimmedDisc(int r2, int maxAbs)
    {
        // Disc x^2 + y^2 <= r2 intersected with square |x| <= maxAbs, |y| <= maxAbs (shaves protruding spikes!)
        var pts = new List<(long, long)>();
        for (int x = -maxAbs; x <= maxAbs; x++)
            for (int y = -maxAbs; y <= maxAbs; y++)
                if (x * x + y * y <= r2)
                    pts.Add((x, y));
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeTrimmedHalfDisc(int fourR2, int maxAbsTwo)
    {
        int lim = maxAbsTwo / 2 + 1;
        var pts = new List<(long, long)>();
        for (int x = -lim; x <= lim; x++)
            for (int y = -lim; y <= lim; y++)
            {
                long a = 2L * x + 1, b = 2L * y + 1;
                if (Math.Abs(a) <= maxAbsTwo && Math.Abs(b) <= maxAbsTwo && a * a + b * b <= fourR2)
                    pts.Add((a, b));
            }
        return pts.ToArray();
    }

    public static (long X, long Y)[] MakeUvSquircle(double p, int targetWidth, long tiltA, long tiltB, bool halfInt)
    {
        // Pure 90-degree-symmetric UV-aligned squircle: |u|^p + |v|^p <= R^p on the tilted lattice
        // (u, v) = (tiltA*x + tiltB*y, -tiltB*x + tiltA*y), adding exact C4 orbits in ascending L_p radius
        // up to the maximum orbit that preserves Dilworth width <= targetWidth and max chain length <= targetWidth.
        int lim = targetWidth + 6;
        var raw = new List<(double score, long x, long y)>();
        for (int x = -lim; x <= lim; x++)
        {
            for (int y = -lim; y <= lim; y++)
            {
                long px = halfInt ? 2L * x + 1 : x;
                long py = halfInt ? 2L * y + 1 : y;
                double u = tiltA * px + tiltB * py;
                double v = -tiltB * px + tiltA * py;
                double score = Math.Pow(Math.Pow(Math.Abs(u), p) + Math.Pow(Math.Abs(v), p), 1.0 / p);
                raw.Add((score, px, py));
            }
        }
        raw.Sort((a, b) => a.score.CompareTo(b.score));

        var seen = new HashSet<(long, long)>();
        var orbits = new List<(double score, List<(long, long)> pts)>();
        foreach (var (sc, x, y) in raw)
        {
            if (seen.Contains((x, y))) continue;
            var orb = new HashSet<(long, long)> { (x, y), (-y, x), (-x, -y), (y, -x) };
            foreach (var q in orb) seen.Add(q);
            orbits.Add((sc, orb.OrderBy(q => q.Item1).ThenBy(q => q.Item2).ToList()));
        }

        static (int w, int l) ComputeWL(List<(long, long)> xyList, long ta, long tb)
        {
            var uv = new (long U, long V)[xyList.Count];
            for (int i = 0; i < xyList.Count; i++)
                uv[i] = (ta * xyList[i].Item1 + tb * xyList[i].Item2, -tb * xyList[i].Item1 + ta * xyList[i].Item2);
            Array.Sort(uv, (a, b) => a.U != b.U ? a.U.CompareTo(b.U) : a.V.CompareTo(b.V));
            var tails = new List<long>();
            var lens = new List<int>();
            for (int i = 0; i < uv.Length; i++)
            {
                long v = uv[i].V;
                int bestC = -1;
                long bestV = long.MinValue;
                for (int c = 0; c < tails.Count; c++)
                {
                    if (tails[c] < v && tails[c] > bestV) { bestV = tails[c]; bestC = c; }
                }
                if (bestC >= 0) { tails[bestC] = v; lens[bestC]++; }
                else { tails.Add(v); lens.Add(1); }
            }
            return (tails.Count, lens.Count > 0 ? lens.Max() : 0);
        }

        var chosen = new List<(long, long)>();
        foreach (var (_, orb) in orbits)
        {
            var cand = new List<(long, long)>(chosen.Count + orb.Count);
            cand.AddRange(chosen);
            cand.AddRange(orb);
            var (w, l) = ComputeWL(cand, tiltA, tiltB);
            if (w <= targetWidth && l <= targetWidth)
            {
                chosen = cand;
            }
            else if (chosen.Count > (int)(targetWidth * targetWidth * 0.55))
            {
                break;
            }
        }
        return chosen.ToArray();
    }

    public static (long X, long Y)[] MakeBoxSquircle(double p, int maxAbs, double rCut, long tiltA, long tiltB, bool halfInt)
    {
        // 90-degree self-conjugate UV-aligned squircle |u|^p + |v|^p <= rCut^p clipped to the axis-aligned
        // lattice box |x| <= maxAbs, |y| <= maxAbs (guaranteeing Dilworth width <= M and max chain length <= M).
        int lim = halfInt ? (maxAbs / 2 + 2) : (maxAbs + 2);
        var pts = new List<(long, long)>();
        for (int x = -lim; x <= lim; x++)
        {
            for (int y = -lim; y <= lim; y++)
            {
                long px = halfInt ? 2L * x + 1 : x;
                long py = halfInt ? 2L * y + 1 : y;
                if (Math.Abs(px) > maxAbs || Math.Abs(py) > maxAbs) continue;
                double u = tiltA * px + tiltB * py;
                double v = -tiltB * px + tiltA * py;
                double sc = Math.Pow(Math.Pow(Math.Abs(u), p) + Math.Pow(Math.Abs(v), p), 1.0 / p);
                if (sc <= rCut) pts.Add((px, py));
            }
        }
        return pts.ToArray();
    }

    public static Poset2D FromXY(string name, (long X, long Y)[] xy, long tiltA, long tiltB)
    {
        var uv = new (long U, long V)[xy.Length];
        for (int i = 0; i < xy.Length; i++)
        {
            long x = xy[i].X, y = xy[i].Y;
            uv[i] = (tiltA * x + tiltB * y, -tiltB * x + tiltA * y);
        }
        return new Poset2D(name, uv);
    }
}
