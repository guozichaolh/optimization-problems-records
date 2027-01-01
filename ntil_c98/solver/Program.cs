using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Text;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;

namespace NtilSolver;

struct Orbit
{
    public int C0, C1, C2, C3;
    public byte Size; // 1, 2, or 4
    public int Fx, Fy; // Fold-row indices for rot4; or Row/Col of C0 for other symmetries
    public bool IsDiagPair;
}

sealed class LnsWorker
{
    public readonly int N;
    public readonly int M;
    public readonly bool IsRot4;
    public readonly ushort[,] Gcd;
    public readonly Orbit[] AllOrbits;
    public readonly int NumOrbits;

    public readonly int[] BlockCount;
    public readonly bool[] Occupied;
    public readonly int[] ActiveCells;
    public readonly int[] CellPos;
    public int NumPts;

    public readonly int[] ActiveOrbits;
    public readonly int[] OrbitPos;
    public int NumActiveOrbits;

    public readonly int[] FoldDeg;
    public readonly int[] FoldFree;
    public readonly int[] RowDeg;
    public readonly int[] ColDeg;
    public readonly int[] RowFree;
    public readonly int[] ColFree;

    public readonly int[] FreeBuf;
    public readonly int[] IncFreeBuf;
    public readonly int[] FreeMark;
    public int MarkGen;
    public int IncFreeCnt;
    public bool TrackIncFree;
    public readonly int[] RemovedBuf;
    public readonly int[] AddedBuf;
    public readonly int[] CellToOrbit;
    public readonly int[] CandBuf;
    public readonly Dictionary<int, int> SlopeSeen = new(256);

    // Pre-allocated DFS buffers (depth <= 16)
    private readonly int[][] _dfsAlive;

    public LnsWorker(int n, bool isRot4, ushort[,] gcd, Orbit[] allOrbits)
    {
        N = n;
        M = n / 2;
        IsRot4 = isRot4;
        Gcd = gcd;
        AllOrbits = allOrbits;
        NumOrbits = allOrbits.Length;

        int n2 = n * n;
        BlockCount = new int[n2];
        Occupied = new bool[n2];
        ActiveCells = new int[2 * n + 16];
        CellPos = new int[n2];
        Array.Fill(CellPos, -1);

        ActiveOrbits = new int[2 * n + 16];
        OrbitPos = new int[NumOrbits];
        Array.Fill(OrbitPos, -1);

        FoldDeg = new int[Math.Max(1, M)];
        FoldFree = new int[Math.Max(1, M)];
        RowDeg = new int[n];
        ColDeg = new int[n];
        RowFree = new int[n];
        ColFree = new int[n];

        FreeBuf = new int[NumOrbits];
        IncFreeBuf = new int[NumOrbits];
        FreeMark = new int[NumOrbits];
        RemovedBuf = new int[64];
        AddedBuf = new int[128];
        CandBuf = new int[NumOrbits];
        CellToOrbit = new int[n2];
        Array.Fill(CellToOrbit, -1);
        for (int i = 0; i < NumOrbits; i++)
        {
            Orbit o = allOrbits[i];
            CellToOrbit[o.C0] = i;
            if (o.Size >= 2) CellToOrbit[o.C1] = i;
            if (o.Size == 4) { CellToOrbit[o.C2] = i; CellToOrbit[o.C3] = i; }
        }

        _dfsAlive = new int[24][];
        for (int d = 0; d < 24; d++) _dfsAlive[d] = new int[256];
    }

    public void Clear()
    {
        Array.Clear(BlockCount, 0, BlockCount.Length);
        Array.Clear(Occupied, 0, Occupied.Length);
        for (int i = 0; i < NumPts; i++) CellPos[ActiveCells[i]] = -1;
        NumPts = 0;
        for (int i = 0; i < NumActiveOrbits; i++) OrbitPos[ActiveOrbits[i]] = -1;
        NumActiveOrbits = 0;
        Array.Clear(FoldDeg, 0, FoldDeg.Length);
        Array.Clear(RowDeg, 0, RowDeg.Length);
        Array.Clear(ColDeg, 0, ColDeg.Length);
    }

    private void AddCell(int cell)
    {
        int n = N;
        int x1 = cell / n;
        int y1 = cell - x1 * n;
        int[] bc = BlockCount;
        int[] ac = ActiveCells;
        ushort[,] gcd = Gcd;
        int cnt = NumPts;

        for (int i = 0; i < cnt; i++)
        {
            int c2 = ac[i];
            int x2 = c2 / n;
            int y2 = c2 - x2 * n;
            int dx = x2 - x1;
            int dy = y2 - y1;
            int adx = dx < 0 ? -dx : dx;
            int ady = dy < 0 ? -dy : dy;
            int g = gcd[adx, ady];
            dx /= g;
            dy /= g;

            int cx = x1 + dx, cy = y1 + dy;
            while ((uint)cx < (uint)n && (uint)cy < (uint)n)
            {
                int cc = cx * n + cy;
                if (cc != c2) bc[cc]++;
                cx += dx;
                cy += dy;
            }
            cx = x1 - dx; cy = y1 - dy;
            while ((uint)cx < (uint)n && (uint)cy < (uint)n)
            {
                int cc = cx * n + cy;
                if (cc != c2) bc[cc]++;
                cx -= dx;
                cy -= dy;
            }
        }

        Occupied[cell] = true;
        CellPos[cell] = cnt;
        ActiveCells[cnt] = cell;
        NumPts = cnt + 1;
        RowDeg[x1]++;
        ColDeg[y1]++;
    }

    private void RemoveCell(int cell)
    {
        int pos = CellPos[cell];
        int last = ActiveCells[--NumPts];
        ActiveCells[pos] = last;
        CellPos[last] = pos;
        CellPos[cell] = -1;
        Occupied[cell] = false;

        int n = N;
        int x1 = cell / n;
        int y1 = cell - x1 * n;
        RowDeg[x1]--;
        ColDeg[y1]--;

        bool track = TrackIncFree;
        int mg = MarkGen;
        if (track && BlockCount[cell] == 0)
        {
            int oi0 = CellToOrbit[cell];
            if (oi0 >= 0 && FreeMark[oi0] != mg) { FreeMark[oi0] = mg; IncFreeBuf[IncFreeCnt++] = oi0; }
        }

        int[] bc = BlockCount;
        int[] ac = ActiveCells;
        ushort[,] gcd = Gcd;
        int cnt = NumPts;

        for (int i = 0; i < cnt; i++)
        {
            int c2 = ac[i];
            int x2 = c2 / n;
            int y2 = c2 - x2 * n;
            int dx = x2 - x1;
            int dy = y2 - y1;
            int adx = dx < 0 ? -dx : dx;
            int ady = dy < 0 ? -dy : dy;
            int g = gcd[adx, ady];
            dx /= g;
            dy /= g;

            int cx = x1 + dx, cy = y1 + dy;
            while ((uint)cx < (uint)n && (uint)cy < (uint)n)
            {
                int cc = cx * n + cy;
                if (cc != c2)
                {
                    if (--bc[cc] == 0 && track && !Occupied[cc])
                    {
                        int oi = CellToOrbit[cc];
                        if (oi >= 0 && FreeMark[oi] != mg) { FreeMark[oi] = mg; IncFreeBuf[IncFreeCnt++] = oi; }
                    }
                }
                cx += dx;
                cy += dy;
            }
            cx = x1 - dx; cy = y1 - dy;
            while ((uint)cx < (uint)n && (uint)cy < (uint)n)
            {
                int cc = cx * n + cy;
                if (cc != c2)
                {
                    if (--bc[cc] == 0 && track && !Occupied[cc])
                    {
                        int oi = CellToOrbit[cc];
                        if (oi >= 0 && FreeMark[oi] != mg) { FreeMark[oi] = mg; IncFreeBuf[IncFreeCnt++] = oi; }
                    }
                }
                cx -= dx;
                cy -= dy;
            }
        }
    }

    public bool TryAddOrbit(int oIdx)
    {
        if (OrbitPos[oIdx] >= 0) return false;
        Orbit o = AllOrbits[oIdx];
        if (Occupied[o.C0] || BlockCount[o.C0] != 0) return false;

        if (o.Size == 1)
        {
            AddCell(o.C0);
        }
        else if (o.Size == 2)
        {
            if (Occupied[o.C1] || BlockCount[o.C1] != 0) return false;
            AddCell(o.C0);
            if (BlockCount[o.C1] != 0) { RemoveCell(o.C0); return false; }
            AddCell(o.C1);
        }
        else
        {
            if (Occupied[o.C1] || BlockCount[o.C1] != 0) return false;
            if (Occupied[o.C2] || BlockCount[o.C2] != 0) return false;
            if (Occupied[o.C3] || BlockCount[o.C3] != 0) return false;
            AddCell(o.C0);
            if (BlockCount[o.C1] != 0) { RemoveCell(o.C0); return false; }
            AddCell(o.C1);
            if (BlockCount[o.C2] != 0) { RemoveCell(o.C1); RemoveCell(o.C0); return false; }
            AddCell(o.C2);
            if (BlockCount[o.C3] != 0) { RemoveCell(o.C2); RemoveCell(o.C1); RemoveCell(o.C0); return false; }
            AddCell(o.C3);
        }

        OrbitPos[oIdx] = NumActiveOrbits;
        ActiveOrbits[NumActiveOrbits++] = oIdx;
        if (IsRot4)
        {
            FoldDeg[o.Fx]++;
            FoldDeg[o.Fy]++;
        }
        return true;
    }

    public void RemoveOrbit(int oIdx)
    {
        int pos = OrbitPos[oIdx];
        int last = ActiveOrbits[--NumActiveOrbits];
        ActiveOrbits[pos] = last;
        OrbitPos[last] = pos;
        OrbitPos[oIdx] = -1;

        Orbit o = AllOrbits[oIdx];
        if (o.Size == 1) RemoveCell(o.C0);
        else if (o.Size == 2) { RemoveCell(o.C1); RemoveCell(o.C0); }
        else { RemoveCell(o.C3); RemoveCell(o.C2); RemoveCell(o.C1); RemoveCell(o.C0); }

        if (IsRot4)
        {
            FoldDeg[o.Fx]--;
            FoldDeg[o.Fy]--;
        }
    }

    public void BeginIncFree()
    {
        MarkGen++;
        IncFreeCnt = 0;
        TrackIncFree = true;
    }

    public int CollectFreeOrbits(bool useInc = false)
    {
        int cnt = 0;
        int[] bc = BlockCount;
        bool[] occ = Occupied;
        Orbit[] orbs = AllOrbits;
        if (useInc)
        {
            TrackIncFree = false;
            for (int i = 0; i < IncFreeCnt; i++)
            {
                int oi = IncFreeBuf[i];
                if (OrbitPos[oi] >= 0) continue;
                int c0 = orbs[oi].C0;
                if (!occ[c0] && bc[c0] == 0) FreeBuf[cnt++] = oi;
            }
            return cnt;
        }
        int total = NumOrbits;
        for (int i = 0; i < total; i++)
        {
            if (OrbitPos[i] >= 0) continue;
            int c0 = orbs[i].C0;
            if (!occ[c0] && bc[c0] == 0) FreeBuf[cnt++] = i;
        }
        return cnt;
    }

    public int GreedyPackFromFree(Random rng, bool recordAdded, int addedOffset = 0, int jitter = 4, bool useInc = false)
    {
        int added = addedOffset;
        int freeCnt = CollectFreeOrbits(useInc);
        if (freeCnt == 0) return added;

        if (freeCnt <= 2)
        {
            if (freeCnt == 2 && rng.Next(2) == 0) (FreeBuf[0], FreeBuf[1]) = (FreeBuf[1], FreeBuf[0]);
            for (int i = 0; i < freeCnt; i++)
            {
                int oIdx = FreeBuf[i];
                if (TryAddOrbit(oIdx))
                {
                    if (recordAdded && added < AddedBuf.Length) AddedBuf[added] = oIdx;
                    added++;
                }
            }
            return added;
        }

        int n = N;
        int[] bc = BlockCount;
        bool[] occ = Occupied;
        Orbit[] orbs = AllOrbits;

        if (IsRot4)
        {
            int m = M;
            int[] ff = FoldFree;
            int[] fd = FoldDeg;
            while (freeCnt > 0)
            {
                int chosen;
                if (freeCnt > 1500)
                {
                    int rp = rng.Next(freeCnt);
                    chosen = FreeBuf[rp];
                    FreeBuf[rp] = FreeBuf[--freeCnt];
                }
                else
                {
                    Array.Clear(ff, 0, m);
                    for (int i = 0; i < freeCnt; i++)
                    {
                        Orbit o = orbs[FreeBuf[i]];
                        ff[o.Fx]++;
                        if (o.Fy != o.Fx) ff[o.Fy]++;
                    }
                    int bestScore = int.MaxValue;
                    int bestPos = 0;
                    int ties = 0;
                    for (int i = 0; i < freeCnt; i++)
                    {
                        Orbit o = orbs[FreeBuf[i]];
                        int sx = ff[o.Fx] - (2 - fd[o.Fx]);
                        int sy = ff[o.Fy] - (2 - fd[o.Fy]);
                        int minS = sx < sy ? sx : sy;
                        int score = (minS << 4) + ((sx + sy) << 1) + (jitter > 0 ? rng.Next(jitter) : 0);
                        if (score < bestScore) { bestScore = score; bestPos = i; ties = 1; }
                        else if (score == bestScore) { if (rng.Next(++ties) == 0) bestPos = i; }
                    }
                    chosen = FreeBuf[bestPos];
                    FreeBuf[bestPos] = FreeBuf[--freeCnt];
                }
                if (TryAddOrbit(chosen))
                {
                    if (recordAdded && added < AddedBuf.Length) AddedBuf[added] = chosen;
                    added++;
                    int wIdx = 0;
                    for (int i = 0; i < freeCnt; i++)
                    {
                        int oi = FreeBuf[i];
                        int c0 = orbs[oi].C0;
                        if (!occ[c0] && bc[c0] == 0) FreeBuf[wIdx++] = oi;
                    }
                    freeCnt = wIdx;
                }
            }
        }
        else
        {
            int[] rf = RowFree;
            int[] cf = ColFree;
            int[] rd = RowDeg;
            int[] cd = ColDeg;
            while (freeCnt > 0)
            {
                Array.Clear(rf, 0, n);
                Array.Clear(cf, 0, n);
                for (int i = 0; i < freeCnt; i++)
                {
                    Orbit o = orbs[FreeBuf[i]];
                    rf[o.Fx]++;
                    cf[o.Fy]++;
                }
                int bestScore = int.MaxValue;
                int bestPos = 0;
                int ties = 0;
                for (int i = 0; i < freeCnt; i++)
                {
                    Orbit o = orbs[FreeBuf[i]];
                    int sx = rf[o.Fx] - (2 - rd[o.Fx]);
                    int sy = cf[o.Fy] - (2 - cd[o.Fy]);
                    int minS = sx < sy ? sx : sy;
                    int score = (minS << 4) + ((sx + sy) << 1) + (jitter > 0 ? rng.Next(jitter) : 0);
                    if (score < bestScore) { bestScore = score; bestPos = i; ties = 1; }
                    else if (score == bestScore) { if (rng.Next(++ties) == 0) bestPos = i; }
                }
                int chosen = FreeBuf[bestPos];
                FreeBuf[bestPos] = FreeBuf[--freeCnt];
                if (TryAddOrbit(chosen))
                {
                    if (recordAdded && added < AddedBuf.Length) AddedBuf[added] = chosen;
                    added++;
                    int wIdx = 0;
                    for (int i = 0; i < freeCnt; i++)
                    {
                        int oi = FreeBuf[i];
                        int c0 = orbs[oi].C0;
                        if (!occ[c0] && bc[c0] == 0) FreeBuf[wIdx++] = oi;
                    }
                    freeCnt = wIdx;
                }
            }
        }
        return added;
    }

    // Exact bounded Branch-and-Bound repair targeting targetOrbits (rot4 / any fixed-size orbit)
    public bool BbRepair(int targetOrbits, int[] prevCands, int prevLen, int depth, ref int nodesLeft, Random rng)
    {
        if (NumActiveOrbits >= targetOrbits) return true;
        if (nodesLeft <= 0 || depth >= 22) return false;
        nodesLeft--;

        int[] alive = _dfsAlive[depth];
        int aLen = 0;
        int maxLen = alive.Length;
        int[] bc = BlockCount;
        bool[] occ = Occupied;
        Orbit[] orbs = AllOrbits;

        for (int i = 0; i < prevLen && aLen < maxLen; i++)
        {
            int oi = prevCands[i];
            int c0 = orbs[oi].C0;
            if (!occ[c0] && bc[c0] == 0) alive[aLen++] = oi;
        }

        int need = targetOrbits - NumActiveOrbits;
        if (aLen < need) return false;

        if (IsRot4)
        {
            int m = M;
            int[] ff = FoldFree;
            int[] fd = FoldDeg;
            Array.Clear(ff, 0, m);
            for (int i = 0; i < aLen; i++)
            {
                Orbit o = orbs[alive[i]];
                ff[o.Fx]++;
                if (o.Fy != o.Fx) ff[o.Fy]++;
            }
            int cap = 0;
            for (int r = 0; r < m; r++)
            {
                int rem = 2 - fd[r];
                if (rem > 0) cap += rem < ff[r] ? rem : ff[r];
            }
            if ((cap >> 1) < need) return false;

            int bestIdx = 0, bestSc = int.MaxValue;
            for (int i = 0; i < aLen; i++)
            {
                Orbit o = orbs[alive[i]];
                int sx = ff[o.Fx] - (2 - fd[o.Fx]);
                int sy = ff[o.Fy] - (2 - fd[o.Fy]);
                int sc = ((sx < sy ? sx : sy) << 3) + sx + sy + rng.Next(3);
                if (sc < bestSc) { bestSc = sc; bestIdx = i; }
            }
            (alive[0], alive[bestIdx]) = (alive[bestIdx], alive[0]);
        }

        int pick = alive[0];
        // Compact remaining into alive[0..aLen-2] after copying pick
        // Use next depth's slice cleanly by passing alive[1..] via shifting
        int remLen = aLen - 1;
        for (int i = 0; i < remLen; i++) alive[i] = alive[i + 1];

        if (TryAddOrbit(pick))
        {
            if (BbRepair(targetOrbits, alive, remLen, depth + 1, ref nodesLeft, rng)) return true;
            RemoveOrbit(pick);
        }
        if (remLen >= need && nodesLeft > 0)
        {
            if (BbRepair(targetOrbits, alive, remLen, depth + 1, ref nodesLeft, rng)) return true;
        }
        return false;
    }

    public int PickLowBlockOrbit(Random rng, int maxBlock)
    {
        int[] bc = BlockCount;
        bool[] occ = Occupied;
        Orbit[] orbs = AllOrbits;
        int total = NumOrbits;
        if (total > 8000)
        {
            // Fast O(1) random sampling for large grids (avoids 150k full scans!)
            int bestOi = -1;
            int bestB = int.MaxValue;
            for (int s = 0; s < 256; s++)
            {
                int i = rng.Next(total);
                if (OrbitPos[i] >= 0) continue;
                int c0 = orbs[i].C0;
                if (!occ[c0])
                {
                    int b = bc[c0];
                    if (b >= 1 && b <= maxBlock) return i;
                    if (b >= 1 && b < bestB) { bestB = b; bestOi = i; }
                }
            }
            return bestOi;
        }
        int cnt = 0;
        for (int i = 0; i < total; i++)
        {
            if (OrbitPos[i] >= 0) continue;
            int c0 = orbs[i].C0;
            if (!occ[c0])
            {
                int b = bc[c0];
                if (b >= 1 && b <= maxBlock) CandBuf[cnt++] = i;
            }
        }
        if (cnt == 0) return -1;
        return CandBuf[rng.Next(cnt)];
    }

    public bool EjectBlockersForOrbit(int oIdx, Random rng, int maxRemove, ref int removedCnt)
    {
        Orbit o = AllOrbits[oIdx];
        int n = N;
        ushort[,] gcd = Gcd;
        int cellCount = o.Size;

        for (int ci = 0; ci < cellCount; ci++)
        {
            int p = ci == 0 ? o.C0 : (ci == 1 ? o.C1 : (ci == 2 ? o.C2 : o.C3));
            while (BlockCount[p] > 0)
            {
                if (removedCnt >= maxRemove) return false;
                int px = p / n, py = p - px * n;
                SlopeSeen.Clear();
                int victimOrbit = -1;

                for (int i = 0; i < NumPts; i++)
                {
                    int q = ActiveCells[i];
                    int qx = q / n, qy = q - qx * n;
                    int dx = qx - px, dy = qy - py;
                    if (dx < 0 || (dx == 0 && dy < 0)) { dx = -dx; dy = -dy; }
                    int g = gcd[dx, dy < 0 ? -dy : dy];
                    dx /= g; dy /= g;
                    int key = (dx << 14) | (dy + 4096);
                    if (SlopeSeen.TryGetValue(key, out int q0))
                    {
                        int chosen = rng.Next(2) == 0 ? q0 : q;
                        victimOrbit = CellToOrbit[chosen];
                        break;
                    }
                    SlopeSeen[key] = q;
                }

                if (victimOrbit < 0 || OrbitPos[victimOrbit] < 0) return false;
                RemovedBuf[removedCnt++] = victimOrbit;
                RemoveOrbit(victimOrbit);
            }
        }
        return true;
    }

    public List<(int x, int y)> ExtractPoints()
    {
        var list = new List<(int x, int y)>(NumPts);
        for (int i = 0; i < NumPts; i++)
        {
            int c = ActiveCells[i];
            list.Add((c / N, c % N));
        }
        return list;
    }

    public static bool ExactVerify(int n, List<(int x, int y)> pts)
    {
        var seen = new HashSet<int>();
        foreach (var (x, y) in pts)
        {
            if (x < 0 || x >= n || y < 0 || y >= n) return false;
            if (!seen.Add(x * n + y)) return false;
        }
        int k = pts.Count;
        var slopes = new HashSet<long>();
        for (int i = 0; i < k; i++)
        {
            slopes.Clear();
            int xi = pts[i].x, yi = pts[i].y;
            for (int j = i + 1; j < k; j++)
            {
                int dx = pts[j].x - xi;
                int dy = pts[j].y - yi;
                if (dx < 0 || (dx == 0 && dy < 0)) { dx = -dx; dy = -dy; }
                int g = GcdInt(dx, dy < 0 ? -dy : dy);
                dx /= g; dy /= g;
                long key = ((long)dx << 20) | (uint)(dy + 10000);
                if (!slopes.Add(key)) return false;
            }
        }
        return true;
    }

    private static int GcdInt(int a, int b)
    {
        while (b != 0) { int t = a % b; a = b; b = t; }
        return a == 0 ? 1 : a;
    }
}

class Program
{
    static ushort[,] BuildGcdTable(int n)
    {
        var tbl = new ushort[n, n];
        for (int a = 0; a < n; a++)
        {
            for (int b = 0; b < n; b++)
            {
                int x = a, y = b;
                while (y != 0) { int t = x % y; x = y; y = t; }
                tbl[a, b] = (ushort)(x == 0 ? 1 : x);
            }
        }
        return tbl;
    }

    static Orbit[] BuildOrbits(int n, string sym)
    {
        var list = new List<Orbit>();
        var visited = new bool[n * n];
        int n1 = n - 1;

        if (sym == "rot4")
        {
            for (int x = 0; x < n; x++)
            {
                for (int y = 0; y < n; y++)
                {
                    int c0 = x * n + y;
                    if (visited[c0]) continue;
                    int c1 = (n1 - y) * n + x;
                    int c2 = (n1 - x) * n + (n1 - y);
                    int c3 = y * n + (n1 - x);
                    visited[c0] = visited[c1] = visited[c2] = visited[c3] = true;
                    int fx = Math.Min(x, n1 - x);
                    int fy = Math.Min(y, n1 - y);
                    if (c0 == c1)
                        list.Add(new Orbit { C0 = c0, Size = 1, Fx = fx, Fy = fy });
                    else
                        list.Add(new Orbit { C0 = c0, C1 = c1, C2 = c2, C3 = c3, Size = 4, Fx = fx, Fy = fy });
                }
            }
        }
        else if (sym == "rct4")
        {
            for (int d = 0; d < n / 2; d++)
            {
                int c0 = d * n + d;
                int c1 = (n1 - d) * n + (n1 - d);
                visited[c0] = visited[c1] = true;
                list.Add(new Orbit { C0 = c0, C1 = c1, Size = 2, Fx = d, Fy = d, IsDiagPair = true });
            }
            for (int d = 0; d < n; d++) visited[d * n + (n1 - d)] = true;
            for (int x = 0; x < n; x++)
            {
                for (int y = 0; y < n; y++)
                {
                    int c0 = x * n + y;
                    if (visited[c0]) continue;
                    int c1 = (n1 - y) * n + x;
                    int c2 = (n1 - x) * n + (n1 - y);
                    int c3 = y * n + (n1 - x);
                    visited[c0] = visited[c1] = visited[c2] = visited[c3] = true;
                    list.Add(new Orbit { C0 = c0, C1 = c1, C2 = c2, C3 = c3, Size = 4, Fx = x, Fy = y });
                }
            }
        }
        else if (sym == "rot2")
        {
            for (int x = 0; x < n; x++)
            {
                for (int y = 0; y < n; y++)
                {
                    int c0 = x * n + y;
                    if (visited[c0]) continue;
                    int c1 = (n1 - x) * n + (n1 - y);
                    visited[c0] = visited[c1] = true;
                    if (c0 == c1)
                        list.Add(new Orbit { C0 = c0, Size = 1, Fx = x, Fy = y });
                    else
                        list.Add(new Orbit { C0 = c0, C1 = c1, Size = 2, Fx = x, Fy = y });
                }
            }
        }
        else
        {
            for (int c = 0; c < n * n; c++)
                list.Add(new Orbit { C0 = c, Size = 1, Fx = c / n, Fy = c % n });
        }

        return list.ToArray();
    }

    static void SaveCert(string path, int n, string sym, List<(int x, int y)> pts)
    {
        pts.Sort((p, q) => p.x != q.x ? p.x.CompareTo(q.x) : p.y.CompareTo(q.y));
        var sb = new StringBuilder();
        sb.AppendLine("{");
        sb.AppendLine($"  \"n\": {n},");
        sb.AppendLine($"  \"count\": {pts.Count},");
        sb.AppendLine($"  \"defect\": {2 * n - pts.Count},");
        sb.AppendLine($"  \"symmetry\": \"{sym}\",");
        sb.Append("  \"points\": [");
        for (int i = 0; i < pts.Count; i++)
        {
            if (i > 0) sb.Append(", ");
            sb.Append($"[{pts[i].x}, {pts[i].y}]");
        }
        sb.AppendLine("]");
        sb.AppendLine("}");
        Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(path))!);
        File.WriteAllText(path, sb.ToString(), new UTF8Encoding(false));
    }

    static int[]? LoadSeedOrbits(string seedPath, int n, Orbit[] orbits)
    {
        using var doc = JsonDocument.Parse(File.ReadAllText(seedPath));
        var ptsEl = doc.RootElement.GetProperty("points");
        var cellToOrbit = new int[n * n];
        Array.Fill(cellToOrbit, -1);
        for (int i = 0; i < orbits.Length; i++)
        {
            Orbit o = orbits[i];
            cellToOrbit[o.C0] = i;
            if (o.Size >= 2) cellToOrbit[o.C1] = i;
            if (o.Size == 4) { cellToOrbit[o.C2] = i; cellToOrbit[o.C3] = i; }
        }
        var picked = new HashSet<int>();
        foreach (var item in ptsEl.EnumerateArray())
        {
            int x = item[0].GetInt32();
            int y = item[1].GetInt32();
            if (x >= 0 && x < n && y >= 0 && y < n)
            {
                int oi = cellToOrbit[x * n + y];
                if (oi >= 0) picked.Add(oi);
            }
        }
        var arr = new int[picked.Count];
        picked.CopyTo(arr);
        return arr;
    }

    static List<(int x, int y)>? RunLns(int n, string sym, int targetPts, int threads, double seconds, string? outPath, string? seedPath, bool quiet)
    {
        var gcd = BuildGcdTable(n);
        var orbits = BuildOrbits(n, sym);
        bool isRot4 = sym == "rot4";
        var sw = Stopwatch.StartNew();
        using var cts = new CancellationTokenSource();

        int globalBest = 0;
        List<(int x, int y)>? bestSol = null;
        int[]? bestOrbitSnapshot = null;
        if (!string.IsNullOrEmpty(seedPath) && File.Exists(seedPath))
            bestOrbitSnapshot = LoadSeedOrbits(seedPath, n, orbits);
        object solLock = new();
        long totalIters = 0;
        long totalBbHits = 0;

        if (!quiet)
        {
            Console.WriteLine($"=== NtilSolver FoldMRV+BB+Ejection {threads}T | n={n} sym={sym} orbits={orbits.Length} target={targetPts} ({seconds:F1}s) ===");
        }

        var tasks = new Task[threads];
        for (int t = 0; t < threads; t++)
        {
            int tid = t;
            tasks[t] = Task.Run(() =>
            {
                var rng = new Random(unchecked((int)DateTime.UtcNow.Ticks ^ (tid * 1000003 + n * 131)));
                var w = new LnsWorker(n, isRot4, gcd, orbits);
                int jitter = (tid % 4) * 3; // 0, 3, 6, 9
                int[]? initSnap = Volatile.Read(ref bestOrbitSnapshot);
                if (initSnap != null)
                {
                    for (int i = 0; i < initSnap.Length; i++) w.TryAddOrbit(initSnap[i]);
                    w.GreedyPackFromFree(rng, recordAdded: false, jitter: jitter);
                }
                else
                {
                    w.GreedyPackFromFree(rng, recordAdded: false, jitter: jitter);
                }

                void ReportIfBest()
                {
                    int cur = w.NumPts;
                    if (cur > Volatile.Read(ref globalBest))
                    {
                        var pts = w.ExtractPoints();
                        if (LnsWorker.ExactVerify(n, pts))
                        {
                            lock (solLock)
                            {
                                if (cur > globalBest)
                                {
                                    globalBest = cur;
                                    bestSol = pts;
                                    var snap = new int[w.NumActiveOrbits];
                                    Array.Copy(w.ActiveOrbits, snap, w.NumActiveOrbits);
                                    Volatile.Write(ref bestOrbitSnapshot, snap);
                                    if (!quiet)
                                    {
                                        Console.WriteLine($"  [n={n} {sym}] t={sw.Elapsed.TotalSeconds:F2}s | T{tid} NEW BEST count={globalBest}/{2 * n} (defect={2 * n - globalBest})");
                                    }
                                    if (!string.IsNullOrEmpty(outPath)) SaveCert(outPath, n, sym, pts);
                                    if (globalBest >= targetPts) cts.Cancel();
                                }
                            }
                        }
                    }
                }
                ReportIfBest();

                long iters = 0;
                int sinceImprove = 0;
                int localBest = w.NumPts;
                int maxRuin = sym == "none" ? 8 : (sym == "rot2" ? 7 : 7);
                double acceptWorseProb = sym == "none"
                    ? (0.08 + (tid % 4) * 0.08)   // 8%, 16%, 24%, 32% for 1-point downhill escape!
                    : (tid % 4) * 0.015;
                int maxWorsePts = sym == "none" ? 2 : 4;

                while (!cts.IsCancellationRequested && sw.Elapsed.TotalSeconds < seconds)
                {
                    iters++;
                    int beforePts = w.NumPts;
                    int beforeOrbs = w.NumActiveOrbits;

                    if (sinceImprove > 10_000)
                    {
                        w.Clear();
                        int[]? snap = Volatile.Read(ref bestOrbitSnapshot);
                        if (snap != null && rng.NextDouble() < 0.85)
                        {
                            for (int i = 0; i < snap.Length; i++) w.TryAddOrbit(snap[i]);
                            int kick = 2 + rng.Next(maxRuin);
                            for (int k = 0; k < kick && w.NumActiveOrbits > 0; k++)
                                w.RemoveOrbit(w.ActiveOrbits[rng.Next(w.NumActiveOrbits)]);
                            w.GreedyPackFromFree(rng, recordAdded: false, jitter: jitter);
                        }
                        else
                        {
                            w.GreedyPackFromFree(rng, recordAdded: false, jitter: jitter + 4);
                        }
                        localBest = w.NumPts;
                        sinceImprove = 0;
                        ReportIfBest();
                        continue;
                    }

                    int r = 0;
                    int added = 0;
                    double roll = rng.NextDouble();

                    // Mode A (25% near peak): Exact Bounded Branch-and-Bound Repair (for ALL symmetries!)
                    if (roll < 0.25 && beforePts >= Volatile.Read(ref globalBest) - maxWorsePts)
                    {
                        w.BeginIncFree();
                        r = sym == "none" ? (2 + rng.Next(5)) : (3 + rng.Next(5));
                        if (r > w.NumActiveOrbits) r = w.NumActiveOrbits;
                        for (int k = 0; k < r; k++)
                        {
                            int oIdx = w.ActiveOrbits[rng.Next(w.NumActiveOrbits)];
                            w.RemovedBuf[k] = oIdx;
                            w.RemoveOrbit(oIdx);
                        }
                        int freeCnt = w.CollectFreeOrbits(useInc: true);
                        if (freeCnt >= r + 1)
                        {
                            int budget = 500;
                            if (w.BbRepair(beforeOrbs + 1, w.FreeBuf, freeCnt, 0, ref budget, rng))
                            {
                                Interlocked.Increment(ref totalBbHits);
                                localBest = Math.Max(localBest, w.NumPts);
                                sinceImprove = 0;
                                ReportIfBest();
                                continue;
                            }
                        }
                        added = w.GreedyPackFromFree(rng, recordAdded: true, jitter: jitter, useInc: true);
                    }
                    // Mode B (50%): Conflict-Directed Ejection Chain
                    else if (roll < 0.75)
                    {
                        int maxBlk = rng.NextDouble() < 0.55 ? 1 : (rng.NextDouble() < 0.75 ? 2 : 3);
                        int cand = w.PickLowBlockOrbit(rng, maxBlk);
                        if (cand < 0) cand = w.PickLowBlockOrbit(rng, 6);
                        if (cand >= 0)
                        {
                            w.BeginIncFree();
                            if (w.EjectBlockersForOrbit(cand, rng, maxRuin + 2, ref r) && w.TryAddOrbit(cand))
                            {
                                w.AddedBuf[added++] = cand;
                                added = w.GreedyPackFromFree(rng, recordAdded: true, addedOffset: added, jitter: jitter, useInc: true);
                            }
                            else
                            {
                                w.TrackIncFree = false;
                                for (int k = 0; k < r; k++) w.TryAddOrbit(w.RemovedBuf[k]);
                                sinceImprove++;
                                continue;
                            }
                        }
                        else
                        {
                            sinceImprove++;
                            continue;
                        }
                    }
                    // Mode C (25%): Random Ruin + Fold-MRV Recreate
                    else
                    {
                        w.BeginIncFree();
                        r = 1 + rng.Next(maxRuin);
                        if (rng.NextDouble() < 0.55) r = 1 + rng.Next(Math.Min(3, maxRuin));
                        if (r > w.NumActiveOrbits) r = w.NumActiveOrbits;
                        for (int k = 0; k < r; k++)
                        {
                            int oIdx = w.ActiveOrbits[rng.Next(w.NumActiveOrbits)];
                            w.RemovedBuf[k] = oIdx;
                            w.RemoveOrbit(oIdx);
                        }
                        added = w.GreedyPackFromFree(rng, recordAdded: true, jitter: jitter, useInc: true);
                    }

                    int afterPts = w.NumPts;
                    if (afterPts > beforePts)
                    {
                        if (afterPts > localBest) { localBest = afterPts; sinceImprove = 0; }
                        ReportIfBest();
                    }
                    else if (afterPts == beforePts)
                    {
                        sinceImprove++;
                    }
                    else if (afterPts >= Volatile.Read(ref globalBest) - maxWorsePts && afterPts >= beforePts - maxWorsePts && rng.NextDouble() < acceptWorseProb)
                    {
                        sinceImprove++;
                    }
                    else
                    {
                        for (int k = added - 1; k >= 0; k--) w.RemoveOrbit(w.AddedBuf[k]);
                        for (int k = 0; k < r; k++) w.TryAddOrbit(w.RemovedBuf[k]);
                        sinceImprove++;
                    }
                }
                Interlocked.Add(ref totalIters, iters);
            });
        }

        Task.WaitAll(tasks);

        if (!quiet)
        {
            Console.WriteLine($"Done in {sw.Elapsed.TotalSeconds:F2}s | iters={totalIters:N0} ({totalIters / Math.Max(0.01, sw.Elapsed.TotalSeconds):N0}/s) bbHits={totalBbHits} best={globalBest}/{2 * n}");
        }
        return bestSol;
    }

    static int RunSelfTest()
    {
        Console.WriteLine("=== NtilSolver FoldMRV+BB SelfTest ===");
        var tests = new (int n, string sym, int target)[]
        {
            (10, "rot4", 20),
            (9, "rct4", 18),
            (20, "rot4", 40),
            (17, "rct4", 34),
            (30, "rot4", 60),
        };
        foreach (var (n, sym, target) in tests)
        {
            var sol = RunLns(n, sym, target, Math.Min(8, Environment.ProcessorCount), 4.0, null, null, quiet: true);
            if (sol == null || sol.Count < target || !LnsWorker.ExactVerify(n, sol))
            {
                Console.Error.WriteLine($"FAIL selftest n={n} sym={sym} got={(sol == null ? 0 : sol.Count)} < {target}");
                return 1;
            }
            Console.WriteLine($"  PASS n={n} sym={sym} count={sol.Count}/{2 * n} (exact verified)");
        }
        Console.WriteLine("SELFTEST PASS");
        return 0;
    }

    static int Main(string[] args)
    {
        if (args.Length > 0 && args[0] == "--selftest") return RunSelfTest();

        int n = 104;
        string sym = "rot4";
        int target = -1;
        int threads = Environment.ProcessorCount;
        double seconds = 20.0;
        string? outPath = null;
        string? seedPath = null;

        for (int i = 0; i < args.Length; i++)
        {
            switch (args[i])
            {
                case "--n": n = int.Parse(args[++i]); break;
                case "--sym": sym = args[++i]; break;
                case "--target": target = int.Parse(args[++i]); break;
                case "--threads": threads = int.Parse(args[++i]); break;
                case "--seconds": seconds = double.Parse(args[++i]); break;
                case "--out": outPath = args[++i]; break;
                case "--seed": seedPath = args[++i]; break;
            }
        }
        if (target < 0) target = 2 * n;

        RunLns(n, sym, target, threads, seconds, outPath, seedPath, quiet: false);
        return 0;
    }
}
