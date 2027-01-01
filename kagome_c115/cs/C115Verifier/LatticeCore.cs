using System;
using System.Collections.Concurrent;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;

namespace C115SixHex;

public readonly record struct Cell(int X, int Y) : IComparable<Cell>
{
    public int CompareTo(Cell other)
    {
        int c = X.CompareTo(other.X);
        return c != 0 ? c : Y.CompareTo(other.Y);
    }
}

public readonly record struct Port(Cell InCell, Cell OutCell);

public readonly record struct IsoTransform(int Pwr, int Sw, int Dx, int Dy)
{
    public Cell Apply(Cell z)
    {
        int i = Sw != 0 ? z.Y : z.X;
        int j = Sw != 0 ? z.X : z.Y;
        for (int p = 0; p < Pwr; p++)
        {
            int ni = -i - j;
            int nj = i;
            i = ni;
            j = nj;
        }
        return new Cell(i + Dx, j + Dy);
    }
}

public sealed class StepTable
{
    public required int NBig { get; init; }
    public required int NSmall { get; init; }
    public required int K { get; init; }
    public required int DegInc { get; init; }
    public required bool IsTwoCell { get; init; }
    public required bool IsA0 { get; init; }
    public required int[] Targets { get; init; } // [wi * K + pid] -> small word idx or -1
    public List<(int J0, int J1)>[]? PartPairs { get; init; }
}

public static class LatticeCore
{
    public static readonly int[] ExpectedWordCounts =
        { 0, 0, 0, 6, 30, 140, 630, 2772, 12012, 51480, 218790, 923780, 3879876 };

    public static readonly (int A, int B)[][] Merges1Cell =
    {
        Array.Empty<(int, int)>(),
        new[] { (0, 1) },
        new[] { (1, 2) },
        new[] { (2, 0) },
        new[] { (0, 1), (1, 2) },
    };

    private static readonly ConcurrentDictionary<int, ulong[]> WordsCache = new();
    private static readonly Dictionary<int, List<byte[]>> UnmarkedMemo = new() { [0] = new List<byte[]> { Array.Empty<byte>() } };

    public static int Mod3(int x) => ((x % 3) + 3) % 3;

    public static int CellSign(Cell z)
    {
        int r1 = Mod3(z.X);
        int r2 = Mod3(z.Y);
        if (r1 == 1 && r2 == 1) return 1;
        if (r1 == 2 && r2 == 2) return -1;
        throw new InvalidOperationException($"Invalid honeycomb cell: {z}");
    }

    public static Cell[] Neighbors(Cell z)
    {
        int s = CellSign(z);
        return new[]
        {
            new Cell(z.X + s, z.Y + s),
            new Cell(z.X - 2 * s, z.Y + s),
            new Cell(z.X + s, z.Y - 2 * s),
        };
    }

    public static Cell[] HexCells(Cell center)
    {
        if (Mod3(center.X) != 0 || Mod3(center.Y) != 0)
            throw new InvalidOperationException($"Hex center not in 3Z^2: {center}");
        int cx = center.X, cy = center.Y;
        return new[]
        {
            new Cell(cx + 1, cy + 1),
            new Cell(cx - 1, cy + 2),
            new Cell(cx - 2, cy + 1),
            new Cell(cx - 1, cy - 1),
            new Cell(cx + 1, cy - 2),
            new Cell(cx + 2, cy - 1),
        };
    }

    public static (HashSet<Cell> Cells, Cell GCell) PatchCells(string name)
    {
        Cell g = new(4, 1);
        Cell[] centers = name switch
        {
            "3hex" => new[] { new Cell(3, 0), new Cell(6, 0), new Cell(3, 3) },
            "6hex_tri" => new[] { new Cell(3, 0), new Cell(6, 0), new Cell(3, 3), new Cell(6, -3), new Cell(6, 3), new Cell(0, 3) },
            _ => throw new ArgumentException($"Unknown patch: {name}"),
        };
        var s = new HashSet<Cell>();
        foreach (var c in centers)
            foreach (var z in HexCells(c))
                s.Add(z);
        return (s, g);
    }

    public static bool TryBoundaryWalk(HashSet<Cell> cells, out List<Port> ports)
    {
        ports = new List<Port>();
        if (cells.Count == 0) return false;

        Cell start = cells.Min();
        var vis = new HashSet<Cell> { start };
        var st = new Stack<Cell>();
        st.Push(start);
        while (st.Count > 0)
        {
            var u = st.Pop();
            foreach (var nb in Neighbors(u))
                if (cells.Contains(nb) && vis.Add(nb))
                    st.Push(nb);
        }
        if (vis.Count != cells.Count) return false;

        var sorted = cells.ToList();
        sorted.Sort();
        Cell sx = default, sy = default;
        bool foundStart = false;
        foreach (var x in sorted)
        {
            foreach (var y in Neighbors(x))
            {
                if (!cells.Contains(y))
                {
                    sx = x; sy = y; foundStart = true; break;
                }
            }
            if (foundStart) break;
        }
        if (!foundStart) return false;

        Cell cx = sx, cy = sy;
        while (true)
        {
            if (!cells.Contains(cy))
            {
                var p = new Port(cx, cy);
                if (ports.Count > 0 && p == ports[0]) break;
                ports.Add(p);
            }
            else
            {
                (cx, cy) = (cy, cx);
            }
            var nbrs = Neighbors(cx);
            int idx = nbrs[0] == cy ? 0 : (nbrs[1] == cy ? 1 : 2);
            cy = nbrs[(idx + 2) % 3];
        }

        int totalCuts = 0;
        var cutSet = new HashSet<Port>();
        foreach (var u in cells)
            foreach (var v in Neighbors(u))
                if (!cells.Contains(v)) { totalCuts++; cutSet.Add(new Port(u, v)); }

        if (ports.Count != totalCuts || cutSet.Count != ports.Count) return false;
        foreach (var p in ports) if (!cutSet.Contains(p)) return false;
        return true;
    }

    public static List<Port> BoundaryWalk(HashSet<Cell> cells)
    {
        if (!TryBoundaryWalk(cells, out var ports))
            throw new InvalidOperationException("Patch is not connected and simply connected");
        return ports;
    }

    public static List<(int[] Perm, IsoTransform Iso)> FindColourPreservingIsometries(HashSet<Cell> t1, HashSet<Cell> t2)
    {
        var results = new List<(int[], IsoTransform)>();
        if (t1.Count != t2.Count) return results;
        var ports1 = BoundaryWalk(t1);
        var ports2 = BoundaryWalk(t2);
        if (ports1.Count != ports2.Count) return results;

        var p1Idx = new Dictionary<Port, int>();
        for (int i = 0; i < ports1.Count; i++) p1Idx[ports1[i]] = i;

        Cell m2 = t2.Min();
        var t1Sorted = t1.ToList();
        t1Sorted.Sort();
        var seenPerms = new HashSet<string>();

        for (int pwr = 0; pwr < 3; pwr++)
        {
            for (int sw = 0; sw < 2; sw++)
            {
                var lin = new IsoTransform(pwr, sw, 0, 0);
                foreach (var z in t1Sorted)
                {
                    var fz = lin.Apply(z);
                    int dx = m2.X - fz.X;
                    int dy = m2.Y - fz.Y;
                    if (Mod3(dx) != 0 || Mod3(dy) != 0) continue;
                    var iso = new IsoTransform(pwr, sw, dx, dy);
                    bool match = true;
                    foreach (var u in t1)
                    {
                        var fu = iso.Apply(u);
                        if (!t2.Contains(fu) || CellSign(fu) != CellSign(u)) { match = false; break; }
                    }
                    if (!match) continue;

                    var invPort = new Dictionary<Port, int>();
                    foreach (var kv in p1Idx)
                    {
                        var fp = new Port(iso.Apply(kv.Key.InCell), iso.Apply(kv.Key.OutCell));
                        invPort[fp] = kv.Value;
                    }
                    var perm = new int[ports2.Count];
                    for (int i = 0; i < ports2.Count; i++) perm[i] = invPort[ports2[i]];
                    string key = string.Join(",", perm);
                    if (seenPerms.Add(key))
                        results.Add((perm, iso));
                }
            }
        }
        return results;
    }

    private static List<byte[]> GenNcUnmarked(int m)
    {
        if (UnmarkedMemo.TryGetValue(m, out var cached)) return cached;
        var outList = new List<byte[]>();
        int lim = 1 << (m - 1);
        var pos = new List<int>(m);
        var gaps = new List<int>(m);
        var cur = new byte[m];

        for (int mask = 0; mask < lim; mask++)
        {
            pos.Clear();
            pos.Add(0);
            for (int j = 0; j < m - 1; j++)
                if (((mask >> j) & 1) != 0) pos.Add(j + 1);
            gaps.Clear();
            for (int i = 0; i < pos.Count; i++)
            {
                int nxt = i + 1 < pos.Count ? pos[i + 1] : m;
                gaps.Add(nxt - pos[i] - 1);
            }
            var gparts = new List<byte[]>[gaps.Count];
            for (int i = 0; i < gaps.Count; i++) gparts[i] = GenNcUnmarked(gaps[i]);

            void Combine(int idx, int writePos, int nextLbl)
            {
                if (idx == gaps.Count)
                {
                    var copy = new byte[m];
                    Array.Copy(cur, copy, m);
                    outList.Add(copy);
                    return;
                }
                cur[writePos] = 0;
                int g = gaps[idx];
                if (g == 0)
                {
                    Combine(idx + 1, writePos + 1, nextLbl);
                }
                else
                {
                    foreach (var gp in gparts[idx])
                    {
                        int mx = 0;
                        for (int k = 0; k < g; k++)
                        {
                            int x = gp[k];
                            cur[writePos + 1 + k] = (byte)(x + nextLbl);
                            if (x > mx) mx = x;
                        }
                        Combine(idx + 1, writePos + 1 + g, nextLbl + mx + 1);
                    }
                }
            }
            Combine(0, 0, 1);
        }
        UnmarkedMemo[m] = outList;
        return outList;
    }

    public static ulong NormPacked(ReadOnlySpan<int> raw, int n, int m0, int m1)
    {
        if (m0 == m1) return ulong.MaxValue;
        int firstM = -1;
        bool has0 = false, has1 = false;
        for (int i = 0; i < n; i++)
        {
            int r = raw[i];
            if (r == m0) { has0 = true; if (firstM == -1) firstM = m0; }
            else if (r == m1) { has1 = true; if (firstM == -1) firstM = m1; }
        }
        if (!(has0 && has1)) return ulong.MaxValue;
        int secondM = firstM == m0 ? m1 : m0;

        Span<int> map = stackalloc int[20];
        map.Fill(-1);
        map[firstM] = 0;
        map[secondM] = 1;
        int nxt = 2;
        ulong outW = 0;
        for (int i = 0; i < n; i++)
        {
            int r = raw[i];
            int v = map[r];
            if (v < 0)
            {
                v = nxt++;
                map[r] = v;
            }
            outW |= (ulong)v << (4 * i);
        }
        return outW;
    }

    public static ulong PermuteWordPacked(ulong w, int[] perm)
    {
        int n = perm.Length;
        Span<int> raw = stackalloc int[16];
        for (int i = 0; i < n; i++) raw[i] = (int)((w >> (4 * perm[i])) & 15UL);
        return NormPacked(raw, n, 0, 1);
    }

    public static ulong[] GetWords(int n)
    {
        return WordsCache.GetOrAdd(n, static k =>
        {
            List<byte[]> unm;
            lock (UnmarkedMemo) { unm = GenNcUnmarked(k); }
            var ws = new List<ulong>(ExpectedWordCounts[k]);
            Span<int> raw = stackalloc int[16];
            foreach (var p in unm)
            {
                int nb = 0;
                for (int i = 0; i < k; i++) { raw[i] = p[i]; if (p[i] > nb) nb = p[i]; }
                nb++;
                if (nb < 2) continue;
                for (int b0 = 0; b0 < nb; b0++)
                    for (int b1 = b0 + 1; b1 < nb; b1++)
                        ws.Add(NormPacked(raw, k, b0, b1));
            }
            var arr = ws.ToArray();
            Array.Sort(arr);
            if (arr.Length != ExpectedWordCounts[k])
                throw new InvalidOperationException($"Words({k}) mismatch: {arr.Length} != {ExpectedWordCounts[k]}");
            return arr;
        });
    }

    public static int FindWordIdx(ulong[] sortedWords, ulong pw) => Array.BinarySearch(sortedWords, pw);

    public static int UfFind(Span<int> par, int a)
    {
        while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; }
        return a;
    }

    public static void UfUnion(Span<int> par, int a, int b)
    {
        int ra = UfFind(par, a);
        int rb = UfFind(par, b);
        if (ra != rb)
        {
            if (rb < ra) (ra, rb) = (rb, ra);
            par[rb] = ra;
        }
    }

    public static StepTable BuildStepTable(HashSet<Cell> curCells, Cell[] step)
    {
        var nxtCells = new HashSet<Cell>(curCells);
        foreach (var z in step) nxtCells.Add(z);
        var portsBig = BoundaryWalk(nxtCells);
        var portsSmall = BoundaryWalk(curCells);
        int nBig = portsBig.Count, nSmall = portsSmall.Count;
        var pbigIdx = new Dictionary<Port, int>(nBig);
        for (int i = 0; i < nBig; i++) pbigIdx[portsBig[i]] = i;

        var wsBig = GetWords(nBig);
        var wsSmall = GetWords(nSmall);

        if (step.Length == 1)
        {
            Cell z = step[0];
            bool isA = CellSign(z) == 1;
            var nbrs = Neighbors(z);
            int[] legSrc = new int[3];
            for (int k = 0; k < 3; k++)
                legSrc[k] = pbigIdx.TryGetValue(new Port(z, nbrs[k]), out int pi) ? pi : -(k + 1);
            var outSpec = new (int Kind, int Val)[nSmall];
            for (int i = 0; i < nSmall; i++)
            {
                var p = portsSmall[i];
                if (p.OutCell == z)
                {
                    int idx = nbrs[0] == p.InCell ? 0 : (nbrs[1] == p.InCell ? 1 : 2);
                    outSpec[i] = (1, idx);
                }
                else
                {
                    outSpec[i] = (0, pbigIdx[p]);
                }
            }
            var targets = new int[wsBig.Length * 5];
            Parallel.For(0, wsBig.Length, wi =>
            {
                ulong w = wsBig[wi];
                Span<int> warr = stackalloc int[16];
                for (int i = 0; i < nBig; i++) warr[i] = (int)((w >> (4 * i)) & 15UL);
                Span<int> legLbl = stackalloc int[3];
                for (int k = 0; k < 3; k++) legLbl[k] = legSrc[k] >= 0 ? warr[legSrc[k]] : (12 + k);
                Span<int> par = stackalloc int[16];
                Span<int> raw = stackalloc int[16];
                int baseOff = wi * 5;
                for (int j = 0; j < 5; j++)
                {
                    for (int k = 0; k < 16; k++) par[k] = k;
                    foreach (var (a, b) in Merges1Cell[j]) UfUnion(par, legLbl[a], legLbl[b]);
                    int m0 = UfFind(par, 0), m1 = UfFind(par, 1);
                    if (m0 == m1) { targets[baseOff + j] = -1; continue; }
                    for (int i = 0; i < nSmall; i++)
                    {
                        var (kind, val) = outSpec[i];
                        raw[i] = kind == 1 ? UfFind(par, legLbl[val]) : UfFind(par, warr[val]);
                    }
                    ulong pw = NormPacked(raw, nSmall, m0, m1);
                    targets[baseOff + j] = pw == ulong.MaxValue ? -1 : FindWordIdx(wsSmall, pw);
                }
            });
            return new StepTable
            {
                NBig = wsBig.Length,
                NSmall = wsSmall.Length,
                K = 5,
                DegInc = isA ? 1 : 0,
                IsTwoCell = false,
                IsA0 = isA,
                Targets = targets,
            };
        }
        else
        {
            Cell z0 = step[0], z1 = step[1];
            var nb0 = Neighbors(z0);
            var nb1 = Neighbors(z1);
            bool isA0 = CellSign(z0) == 1;
            int sh0 = nb0[0] == z1 ? 0 : (nb0[1] == z1 ? 1 : 2);
            int sh1 = nb1[0] == z0 ? 0 : (nb1[1] == z0 ? 1 : 2);
            var extPorts = new List<Port>(4);
            int[] leg6Node = new int[6];
            for (int k = 0; k < 3; k++)
            {
                if (k == sh0) leg6Node[k] = 4;
                else { leg6Node[k] = extPorts.Count; extPorts.Add(new Port(z0, nb0[k])); }
            }
            for (int k = 0; k < 3; k++)
            {
                if (k == sh1) leg6Node[3 + k] = 4;
                else { leg6Node[3 + k] = extPorts.Count; extPorts.Add(new Port(z1, nb1[k])); }
            }

            var partPairsDict = new Dictionary<int, List<(int, int)>>();
            Span<int> p5 = stackalloc int[5];
            Span<int> mp = stackalloc int[5];
            for (int j0 = 0; j0 < 5; j0++)
            {
                for (int j1 = 0; j1 < 5; j1++)
                {
                    for (int k = 0; k < 5; k++) p5[k] = k;
                    foreach (var (a, b) in Merges1Cell[j0]) UfUnion(p5, leg6Node[a], leg6Node[b]);
                    foreach (var (a, b) in Merges1Cell[j1]) UfUnion(p5, leg6Node[3 + a], leg6Node[3 + b]);
                    mp.Fill(-1);
                    int nxt = 0, key = 0;
                    for (int e = 0; e < 4; e++)
                    {
                        int r = UfFind(p5, e);
                        if (mp[r] < 0) mp[r] = nxt++;
                        key = (key << 3) | mp[r];
                    }
                    if (!partPairsDict.TryGetValue(key, out var lst)) partPairsDict[key] = lst = new List<(int, int)>();
                    lst.Add((j0, j1));
                }
            }
            var uniqueKeys = partPairsDict.Keys.OrderBy(x => x).ToArray();
            int K = uniqueKeys.Length;
            var partPairs = new List<(int, int)>[K];
            var partMerges = new (int, int)[K][];
            for (int pid = 0; pid < K; pid++)
            {
                int key = uniqueKeys[pid];
                partPairs[pid] = partPairsDict[key];
                int[] p = { (key >> 9) & 7, (key >> 6) & 7, (key >> 3) & 7, key & 7 };
                var mgs = new List<(int, int)>();
                for (int i = 0; i < 4; i++)
                    for (int j = i + 1; j < 4; j++)
                        if (p[i] == p[j]) { mgs.Add((i, j)); break; }
                partMerges[pid] = mgs.ToArray();
            }

            int[] extSrc = new int[4];
            for (int e = 0; e < 4; e++)
                extSrc[e] = pbigIdx.TryGetValue(extPorts[e], out int pi) ? pi : -(e + 1);
            var outSpec = new (int Kind, int Val)[nSmall];
            for (int i = 0; i < nSmall; i++)
            {
                var p = portsSmall[i];
                if (p.OutCell == z0 || p.OutCell == z1)
                    outSpec[i] = (1, extPorts.IndexOf(new Port(p.OutCell, p.InCell)));
                else
                    outSpec[i] = (0, pbigIdx[p]);
            }

            var targets = new int[wsBig.Length * K];
            Parallel.For(0, wsBig.Length, wi =>
            {
                ulong w = wsBig[wi];
                Span<int> warr = stackalloc int[16];
                for (int i = 0; i < nBig; i++) warr[i] = (int)((w >> (4 * i)) & 15UL);
                Span<int> elbl = stackalloc int[4];
                for (int e = 0; e < 4; e++) elbl[e] = extSrc[e] >= 0 ? warr[extSrc[e]] : (12 + e);
                Span<int> par = stackalloc int[16];
                Span<int> raw = stackalloc int[16];
                int baseOff = wi * K;
                for (int pid = 0; pid < K; pid++)
                {
                    for (int k = 0; k < 16; k++) par[k] = k;
                    foreach (var (a, b) in partMerges[pid]) UfUnion(par, elbl[a], elbl[b]);
                    int m0 = UfFind(par, 0), m1 = UfFind(par, 1);
                    if (m0 == m1) { targets[baseOff + pid] = -1; continue; }
                    for (int i = 0; i < nSmall; i++)
                    {
                        var (kind, val) = outSpec[i];
                        raw[i] = kind == 1 ? UfFind(par, elbl[val]) : UfFind(par, warr[val]);
                    }
                    ulong pw = NormPacked(raw, nSmall, m0, m1);
                    targets[baseOff + pid] = pw == ulong.MaxValue ? -1 : FindWordIdx(wsSmall, pw);
                }
            });
            return new StepTable
            {
                NBig = wsBig.Length,
                NSmall = wsSmall.Length,
                K = K,
                DegInc = 1,
                IsTwoCell = true,
                IsA0 = isA0,
                Targets = targets,
                PartPairs = partPairs,
            };
        }
    }

    public static List<Cell[]> FindStepPlan(HashSet<Cell> startCells, HashSet<Cell> targetCells)
    {
        var cur = new HashSet<Cell>(targetCells);
        var peel = new List<Cell[]>();
        while (!cur.SetEquals(startCells))
        {
            var rem = cur.Where(z => !startCells.Contains(z)).OrderBy(z => z).ToList();
            Cell[]? bestStep = null;
            int bestPorts = int.MaxValue, bestLen = int.MaxValue;
            int curPorts = BoundaryWalk(cur).Count;

            foreach (var z in rem)
            {
                cur.Remove(z);
                if (TryBoundaryWalk(cur, out var pts))
                {
                    if (pts.Count < bestPorts || (pts.Count == bestPorts && 1 < bestLen))
                    {
                        bestPorts = pts.Count; bestLen = 1; bestStep = new[] { z };
                    }
                }
                cur.Add(z);
            }
            if (bestPorts >= curPorts)
            {
                var remSet = new HashSet<Cell>(rem);
                foreach (var z0 in rem)
                {
                    foreach (var z1 in Neighbors(z0))
                    {
                        if (remSet.Contains(z1) && z0.CompareTo(z1) < 0)
                        {
                            cur.Remove(z0); cur.Remove(z1);
                            if (TryBoundaryWalk(cur, out var pts))
                            {
                                if (pts.Count < bestPorts || (pts.Count == bestPorts && 2 < bestLen))
                                {
                                    bestPorts = pts.Count; bestLen = 2; bestStep = new[] { z0, z1 };
                                }
                            }
                            cur.Add(z0); cur.Add(z1);
                        }
                    }
                }
            }
            if (bestStep is null) throw new InvalidOperationException("No simply-connected 1/2-cell step plan found");
            peel.Add(bestStep);
            foreach (var z in bestStep) cur.Remove(z);
        }
        peel.Reverse();
        return peel;
    }

    public static int[][] BuildDropTables(int nPorts)
    {
        var ws = GetWords(nPorts);
        var drops = new int[nPorts][];
        for (int pidx = 0; pidx < nPorts; pidx++)
        {
            int p = pidx;
            var dt = new int[ws.Length];
            Parallel.For(0, ws.Length, wi =>
            {
                ulong w = ws[wi];
                Span<int> raw = stackalloc int[16];
                for (int i = 0; i < nPorts; i++) raw[i] = (int)((w >> (4 * i)) & 15UL);
                raw[p] = 15;
                ulong pw = NormPacked(raw, nPorts, 0, 1);
                dt[wi] = pw == ulong.MaxValue ? -1 : FindWordIdx(ws, pw);
            });
            drops[pidx] = dt;
        }
        return drops;
    }
}
