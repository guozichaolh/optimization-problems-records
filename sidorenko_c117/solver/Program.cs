using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text.Json;

namespace SidorenkoSolver;

public static class Program
{
    public static int Main(string[] args)
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        if (args.Length == 0)
        {
            PrintUsage();
            return 1;
        }

        string cmd = args[0].ToLowerInvariant();
        if (cmd == "--selftest") return RunSelfTest();
        if (cmd == "--eval") return RunEval(args);
        if (cmd == "--scan") return RunShapeScan(args);
        if (cmd == "--optimize-boundary") return RunBoundaryOptimizer(args);
        if (cmd == "--boost-report") return RunBoostReport(args);
        if (cmd == "--boost-chain") return RunBoostChain(args);

        PrintUsage();
        return 1;
    }

    private static void PrintUsage()
    {
        Console.WriteLine("SidorenkoSolver (C_117 Reverse Sidorenko Constant for Linear Extensions)");
        Console.WriteLine("Usage:");
        Console.WriteLine("  --selftest");
        Console.WriteLine("  --eval <shape> <p1> [p2] --tilt <a> <b> --threads <T> [--exact] [--val32] [--boost23] [--boost33] [--boost44] [--nsteps <K>] [--out <file.json>]");
        Console.WriteLine("    shapes: disc <r2> | halfdisc <4r2> | square <side> | octagon <side> <cut> | trimdisc <r2> <maxAbs> | trimhalf <4r2> <maxAbs2> | super <p> <R> <0|1> | uvsquircle <p> <targetW> <tiltA> <tiltB> <0|1> | boxsquircle <p> <maxAbs> <rCut> <tiltA> <tiltB> <0|1> | json <file>");
        Console.WriteLine("  --boost-report <cert.json> [lo44] [hi44]");
        Console.WriteLine("  --scan <threads>");
        Console.WriteLine("  --optimize-boundary <baseShape> <p1> [p2] <tiltA> <tiltB> <threads> <outJson>");
    }

    private static int RunSelfTest()
    {
        Console.WriteLine("=== SidorenkoSolver Self-Test ===");
        int passed = 0;

        // 1. Test CertLow arithmetic invariants on random + edge cases
        var rng = new Random(12345);
        for (int t = 0; t < 5000; t++)
        {
            ulong ma = (ulong)rng.Next(1, 1_000_000) * (ulong)rng.Next(1, 1_000_000);
            int ea = rng.Next(0, 200);
            ulong mb = (ulong)rng.Next(1, 1_000_000) * (ulong)rng.Next(1, 1_000_000);
            int eb = rng.Next(0, 200);
            ulong pa = CertLow.Pack(ma, ea);
            ulong pb = CertLow.Pack(mb, eb);
            BigInteger ba = CertLow.ToBigInteger(pa);
            BigInteger bb = CertLow.ToBigInteger(pb);
            if (ba > (new BigInteger(ma) << ea)) throw new Exception("CertLow Pack upper violation!");
            BigInteger bAdd = CertLow.ToBigInteger(CertLow.Add(pa, pb));
            if (bAdd > ba + bb) throw new Exception("CertLow Add upper violation!");
            BigInteger bMul = CertLow.ToBigInteger(CertLow.Mul(pa, pb));
            if (bMul > ba * bb) throw new Exception("CertLow Mul upper violation!");
        }
        Console.WriteLine("  [PASS] CertLow 5,000 random Pack/Add/Mul rigorous round-down checks");
        passed++;

        // 1b. Test CertLow32 round-down invariants
        for (int t = 0; t < 5000; t++)
        {
            uint ma = (uint)rng.Next(1, 1 << 21);
            int ea = rng.Next(0, 500);
            uint mb = (uint)rng.Next(1, 1 << 21);
            int eb = rng.Next(0, 500);
            uint pa = ((uint)ea << CertLow32.MantBits) | ma;
            uint pb = ((uint)eb << CertLow32.MantBits) | mb;
            BigInteger ba = CertLow.ToBigInteger(CertLow32.ToCertLow64(pa));
            BigInteger bb = CertLow.ToBigInteger(CertLow32.ToCertLow64(pb));
            BigInteger bAdd = CertLow.ToBigInteger(CertLow32.ToCertLow64(CertLow32.Add(pa, pb)));
            if (bAdd > ba + bb) throw new Exception("CertLow32 Add upper violation!");
        }
        Console.WriteLine("  [PASS] CertLow32 5,000 random Add rigorous round-down checks");
        passed++;

        // 2. Test Brute Bitmask vs Exact Chain DP (Full & MITM) vs CertLow DP (Full & MITM)
        var smallCases = new (string name, Poset2D poset)[]
        {
            ("N-poset (m=4)", new Poset2D("N", new (long, long)[]{(0,0),(0,1),(1,0),(1,1)})),
            ("Disc R2=2 (n=9) tilt(1,1)", Poset2D.FromXY("d2_11", Poset2D.MakeDisc(2), 1, 1)),
            ("Disc R2=2 (n=9) tilt(2,1)", Poset2D.FromXY("d2_21", Poset2D.MakeDisc(2), 2, 1)),
            ("Disc R2=4 (n=13) tilt(1,1)", Poset2D.FromXY("d4_11", Poset2D.MakeDisc(4), 1, 1)),
            ("Disc R2=4 (n=13) tilt(2,1)", Poset2D.FromXY("d4_21", Poset2D.MakeDisc(4), 2, 1)),
            ("Square 4x4 (n=16) tilt(2,1)", Poset2D.FromXY("sq4_21", Poset2D.MakeSquare(4), 2, 1)),
            ("HalfDisc 4R2=18 (n=16) tilt(2,1)", Poset2D.FromXY("hd18_21", Poset2D.MakeHalfDisc(18), 2, 1)),
            ("Asymmetric tri (n=10)", new Poset2D("tri", new (long, long)[]{(0,0),(0,1),(0,2),(0,3),(1,0),(1,1),(1,2),(2,0),(2,1),(3,0)})),
        };

        foreach (var (name, poset) in smallCases)
        {
            BigInteger brute = CertifiedDpEngine.CountBruteBitmask(poset);
            var exFull = CertifiedDpEngine.CountExactBigInt(poset, useMitm: false);
            var exMitm = CertifiedDpEngine.CountExactBigInt(poset, useMitm: true);
            var clFull = CertifiedDpEngine.CountCertifiedLowerBound(poset, threads: 4, useMitm: false);
            var clMitm = CertifiedDpEngine.CountCertifiedLowerBound(poset, threads: 4, useMitm: true);

            if (exFull.ExactCount != brute)
                throw new Exception($"ExactFull mismatch on {name}: {exFull.ExactCount} != {brute}");
            if (exMitm.ExactCount != brute)
                throw new Exception($"ExactMitm mismatch on {name}: {exMitm.ExactCount} != {brute}");
            BigInteger cf = CertLow.ToBigInteger(clFull.CertPacked);
            BigInteger cm = CertLow.ToBigInteger(clMitm.CertPacked);
            if (cf > brute || cm > brute)
                throw new Exception($"CertLow exceeded brute on {name}: cf={cf}, cm={cm}, brute={brute}");
            // For N <= 16, e(P) < 2^52 so CertLow must be EXACT!
            if (brute < (BigInteger.One << 52) && (cf != brute || cm != brute))
                throw new Exception($"CertLow lost bits on exact small {name}: cf={cf}, cm={cm}, brute={brute}");

            // Check self-conjugacy when claimed
            if (poset.IsSelfConjugate)
            {
                BigInteger conjBrute = CertifiedDpEngine.CountBruteBitmask(poset.Conjugate());
                if (conjBrute != brute)
                    throw new Exception($"Self-conjugate mismatch on {name}: {conjBrute} != {brute}");
            }
            Console.WriteLine($"  [PASS] {name,-34} n={poset.N,2}, w={poset.Width,2}, e(P)={brute}, selfConj={poset.IsSelfConjugate}, dualSym={poset.IsDualSymmetric}");
            passed++;
        }

        // 3. Test medium case (Disc R^2=25, n=81, tilt(2,1)): ExactBigInt vs CertLow MITM (exact <= check + 13-digit match!)
        var med = Poset2D.FromXY("d25_21", Poset2D.MakeDisc(25), 2, 1);
        var medExact = CertifiedDpEngine.CountExactBigInt(med, useMitm: true);
        var medCert = CertifiedDpEngine.CountCertifiedLowerBound(med, threads: 8, useMitm: true, useVal32: false);
        var medCert32 = CertifiedDpEngine.CountCertifiedLowerBound(med, threads: 8, useMitm: true, useVal32: true);
        BigInteger medLow = CertLow.ToBigInteger(medCert.CertPacked);
        BigInteger medLow32 = CertLow.ToBigInteger(medCert32.CertPacked);
        if (medLow > medExact.ExactCount!.Value)
            throw new Exception("CertLow exceeded ExactBigInt on Disc R^2=25!");
        if (medLow32 > medExact.ExactCount!.Value)
            throw new Exception("CertLow32 exceeded ExactBigInt on Disc R^2=25!");
        double relErr = 1.0 - Math.Exp(BigInteger.Log(medLow) - BigInteger.Log(medExact.ExactCount.Value));
        double relErr32 = 1.0 - Math.Exp(BigInteger.Log(medLow32) - BigInteger.Log(medExact.ExactCount.Value));
        if (relErr > 1e-12)
            throw new Exception($"CertLow relative error too large: {relErr}");
        if (relErr32 > 1e-4)
            throw new Exception($"CertLow32 relative error too large: {relErr32}");
        double kapMed = Math.Exp((2.0 * BigInteger.Log(medExact.ExactCount.Value) - OuterBoost.LogFactorial(med.N)) / med.N);
        Console.WriteLine($"  [PASS] Disc R2=25 tilt(2,1) n=81: Cert64 relErr={relErr:E2}, Cert32 relErr={relErr32:E2}, kappa={kapMed:F8} (t64={medCert.Seconds:F3}s, t32={medCert32.Seconds:F3}s)");
        passed++;

        // 4. Verify OuterBoost N-poset (n=1,2,3) and 2x3 (n=1,2) against direct wreath product Q[C_n]!
        // Place outer points at strictly separated coords matching balanced order:
        //   u_outer = qu * 10000 + qv * 100,  v_outer = qv * 10000 - qu * 100
        // Check: u1 <= u2 && v1 < v2 <=> (qu1 < qu2 && qv1 < qv2) || (qu1 == qu2 && qv1 < qv2) <=> qu1 <= qu2 && qv1 < qv2!
        // And every distinct (qu, qv) is separated by >= 100 in both U and V so a tiny chain of length n fits strictly inside!
        for (int n = 1; n <= 3; n++)
        {
            var ptsN = new List<(long, long)>();
            foreach (var (qu, qv) in new (long, long)[] { (0, 0), (0, 1), (1, 0), (1, 1) })
                for (int r = 0; r < n; r++)
                    ptsN.Add((qu * 10000 + qv * 100 + r, qv * 10000 - qu * 100 + r));
            var pN = new Poset2D($"N_C{n}", ptsN.ToArray());
            BigInteger directN = CertifiedDpEngine.CountBruteBitmask(pN);
            BigInteger formN = OuterBoost.ComputeNPosetS(n);
            if (directN != formN) throw new Exception($"N-poset formula mismatch at n={n}: {formN} != {directN}");
        }
        for (int n = 1; n <= 2; n++)
        {
            var pts23 = new List<(long, long)>();
            for (int qu = 0; qu < 2; qu++)
                for (int qv = 0; qv < 3; qv++)
                    for (int r = 0; r < n; r++)
                        pts23.Add((qu * 10000 + qv * 100 + r, qv * 10000 - qu * 100 + r));
            var p23 = new Poset2D($"2x3_C{n}", pts23.ToArray());
            BigInteger directP = CertifiedDpEngine.CountBruteBitmask(p23);
            BigInteger directPb = CertifiedDpEngine.CountBruteBitmask(p23.Conjugate());
            BigInteger formP = OuterBoost.Compute2x3P(n);
            BigInteger formPb = OuterBoost.Compute2x3Pbar(n, threads: 4);
            // Note: in p23.Conjugate(), each internal chain C_n becomes an antichain A_n (e(A_n) = n!),
            // so e(p23.Conjugate()) == W(2x3_bar, n) * (n!)^6!
            BigInteger expectedPb = formPb * BigInteger.Pow(OuterBoost.Factorial(n), 6);
            if (directP != formP || directPb != expectedPb)
                throw new Exception($"2x3 formula mismatch at n={n}: P({formP} vs {directP}), Pb({expectedPb} vs {directPb})");
        }
        // Verify 3x3 self-conjugate outer boost against direct wreath product (3x3)[C_n] for n=1,2!
        for (int n = 1; n <= 2; n++)
        {
            var pts33 = new List<(long, long)>();
            for (int qu = 0; qu < 3; qu++)
                for (int qv = 0; qv < 3; qv++)
                    for (int r = 0; r < n; r++)
                        pts33.Add((qu * 10000 + qv * 100 + r, qv * 10000 - qu * 100 + r));
            var p33 = new Poset2D($"3x3_C{n}", pts33.ToArray());
            BigInteger direct33 = CertifiedDpEngine.CountExactBigInt(p33, useMitm: false).ExactCount!.Value;
            BigInteger direct33b = CertifiedDpEngine.CountExactBigInt(p33.Conjugate(), useMitm: false).ExactCount!.Value;
            BigInteger form33 = OuterBoost.Compute3x3P(n);
            BigInteger expected33b = form33 * BigInteger.Pow(OuterBoost.Factorial(n), 9);
            if (direct33 != form33 || direct33b != expected33b)
                throw new Exception($"3x3 formula mismatch at n={n}: P({form33} vs {direct33}), Pb({expected33b} vs {direct33b})");
            BigInteger cw33 = CertWide.ToBigInteger(OuterBoost.Compute3x3CertWide(n));
            if (cw33 > direct33 || (direct33 < (BigInteger.One << 48) && cw33 != direct33))
                throw new Exception($"3x3 CertWide mismatch at n={n}: {cw33} vs {direct33}");
        }
        // Verify 4x4 Band CertWide (seq & parallel) against direct (4x4)[C_1] = 6563518, plus 3x3 band & 5x5 (n=1)!
        {
            var pts44 = new List<(long, long)>();
            for (int qu = 0; qu < 4; qu++)
                for (int qv = 0; qv < 4; qv++)
                    pts44.Add((qu * 10000 + qv * 100, qv * 10000 - qu * 100));
            var p44 = new Poset2D("4x4_C1", pts44.ToArray());
            BigInteger direct44 = CertifiedDpEngine.CountExactBigInt(p44, useMitm: false).ExactCount!.Value;
            BigInteger full44 = CertWide.ToBigInteger(OuterBoost.Compute4x4BandCertWide(1, 4, 4));
            BigInteger full44Par = CertWide.ToBigInteger(OuterBoost.Compute4x4BandCertWideParallel(1, 4, 4, 4));
            BigInteger tight44 = CertWide.ToBigInteger(OuterBoost.Compute4x4BandCertWide(1, 1, 2));
            BigInteger tight44Par = CertWide.ToBigInteger(OuterBoost.Compute4x4BandCertWideParallel(1, 1, 2, 4));
            if (full44 != direct44 || full44Par != direct44 || tight44 != tight44Par || tight44 > direct44 || tight44 <= 0)
                throw new Exception($"4x4 CertWide mismatch at n=1: full={full44}/{full44Par}, tight={tight44}/{tight44Par}, direct={direct44}");

            // Check 4x4 parallel == sequential at n=10 band=[-3,+8]
            ulong seq10 = OuterBoost.Compute4x4BandCertWide(10, 3, 8);
            ulong par10 = OuterBoost.Compute4x4BandCertWideParallel(10, 3, 8, 8);
            if (seq10 != par10)
                throw new Exception($"4x4 parallel vs seq mismatch at n=10: {par10} != {seq10}");

            // Check 3x3 parallel band == exact at n=4
            BigInteger ex33_4 = OuterBoost.Compute3x3P(4);
            BigInteger par33_4 = CertWide.ToBigInteger(OuterBoost.Compute3x3BandCertWideParallel(4, 12, 12, 4));
            if (par33_4 != ex33_4)
                throw new Exception($"3x3 parallel band mismatch at n=4: {par33_4} != {ex33_4}");

            // Check 5x5 parallel band against direct (5x5)[C_1] (25 elements)
            var pts55 = new List<(long, long)>();
            for (int qu = 0; qu < 5; qu++)
                for (int qv = 0; qv < 5; qv++)
                    pts55.Add((qu * 10000 + qv * 100, qv * 10000 - qu * 100));
            var p55 = new Poset2D("5x5_C1", pts55.ToArray());
            BigInteger direct55 = CertifiedDpEngine.CountExactBigInt(p55, useMitm: true).ExactCount!.Value;
            BigInteger full55 = CertWide.ToBigInteger(OuterBoost.Compute5x5BandCertWideParallel(1, 5, 5, 4));
            BigInteger tight55 = CertWide.ToBigInteger(OuterBoost.Compute5x5BandCertWideParallel(1, 1, 2, 4));
            if (full55 > direct55 || (direct55 < (BigInteger.One << 48) && full55 != direct55) || tight55 > direct55 || tight55 <= 0)
                throw new Exception($"5x5 CertWide mismatch at n=1: full={full55}, tight={tight55}, direct={direct55}");
        }
        Console.WriteLine("  [PASS] OuterBoost N-poset (n=1..3), 2x3 (n=1..2), 3x3 (n=1..4), 4x4 (n=1,10 par=seq), and 5x5 (n=1) match direct wreath product!");
        passed++;

        Console.WriteLine($"ALL {passed} SELF-TESTS PASSED!");
        return 0;
    }

    private static (string name, (long, long)[] xy, int nextArg) ParseShape(string[] args, int idx)
    {
        string shape = args[idx].ToLowerInvariant();
        if (shape == "disc")
        {
            int r2 = int.Parse(args[idx + 1]);
            return ($"disc_r2_{r2}", Poset2D.MakeDisc(r2), idx + 2);
        }
        if (shape == "halfdisc")
        {
            int fr2 = int.Parse(args[idx + 1]);
            return ($"halfdisc_4r2_{fr2}", Poset2D.MakeHalfDisc(fr2), idx + 2);
        }
        if (shape == "square")
        {
            int s = int.Parse(args[idx + 1]);
            return ($"square_{s}x{s}", Poset2D.MakeSquare(s), idx + 2);
        }
        if (shape == "octagon")
        {
            int s = int.Parse(args[idx + 1]);
            int cut = int.Parse(args[idx + 2]);
            return ($"octagon_{s}x{s}_c{cut}", Poset2D.MakeOctagon(s, cut), idx + 3);
        }
        if (shape == "trimdisc")
        {
            int r2 = int.Parse(args[idx + 1]);
            int ma = int.Parse(args[idx + 2]);
            return ($"trimdisc_r2_{r2}_m{ma}", Poset2D.MakeTrimmedDisc(r2, ma), idx + 3);
        }
        if (shape == "trimhalf")
        {
            int fr2 = int.Parse(args[idx + 1]);
            int ma2 = int.Parse(args[idx + 2]);
            return ($"trimhalf_4r2_{fr2}_m{ma2}", Poset2D.MakeTrimmedHalfDisc(fr2, ma2), idx + 3);
        }
        if (shape == "super")
        {
            double p = double.Parse(args[idx + 1]);
            double r = double.Parse(args[idx + 2]);
            bool half = int.Parse(args[idx + 3]) != 0;
            return ($"super_p{p:F2}_r{r:F2}_{(half ? "h" : "i")}", Poset2D.MakeSuperellipse(p, r, half), idx + 4);
        }
        if (shape == "uvsquircle")
        {
            double p = double.Parse(args[idx + 1]);
            int tw = int.Parse(args[idx + 2]);
            long ta = long.Parse(args[idx + 3]);
            long tb = long.Parse(args[idx + 4]);
            bool half = int.Parse(args[idx + 5]) != 0;
            return ($"uvsquircle_p{p:F2}_w{tw}_{(half ? "h" : "i")}", Poset2D.MakeUvSquircle(p, tw, ta, tb, half), idx + 6);
        }
        if (shape == "boxsquircle")
        {
            double p = double.Parse(args[idx + 1]);
            int ma = int.Parse(args[idx + 2]);
            double rc = double.Parse(args[idx + 3]);
            long ta = long.Parse(args[idx + 4]);
            long tb = long.Parse(args[idx + 5]);
            bool half = int.Parse(args[idx + 6]) != 0;
            return ($"boxsquircle_p{p:F2}_m{ma}_r{rc:F1}_{(half ? "h" : "i")}", Poset2D.MakeBoxSquircle(p, ma, rc, ta, tb, half), idx + 7);
        }
        if (shape == "json")
        {
            string path = args[idx + 1];
            using var doc = JsonDocument.Parse(File.ReadAllText(path));
            var arr = doc.RootElement.GetProperty("xy_points");
            var list = new List<(long, long)>();
            foreach (var item in arr.EnumerateArray())
                list.Add((item[0].GetInt64(), item[1].GetInt64()));
            string nm = doc.RootElement.TryGetProperty("name", out var np) ? np.GetString()! : Path.GetFileNameWithoutExtension(path);
            return (nm, list.ToArray(), idx + 2);
        }
        throw new ArgumentException($"Unknown shape: {shape}");
    }

    private static int RunEval(string[] args)
    {
        var (shapeName, xy, i) = ParseShape(args, 1);
        long tiltA = 1, tiltB = 1;
        int threads = 32;
        bool exact = false;
        bool val32 = false;
        bool boost23 = false;
        bool boost33 = false;
        bool boost44 = false;
        int nSteps = 2;
        string? outPath = null;
        bool verbose = true;

        while (i < args.Length)
        {
            string flag = args[i].ToLowerInvariant();
            if (flag == "--tilt") { tiltA = long.Parse(args[i + 1]); tiltB = long.Parse(args[i + 2]); i += 3; }
            else if (flag == "--threads") { threads = int.Parse(args[i + 1]); i += 2; }
            else if (flag == "--exact") { exact = true; i++; }
            else if (flag == "--val32") { val32 = true; i++; }
            else if (flag == "--boost23") { boost23 = true; i++; }
            else if (flag == "--boost33") { boost33 = true; i++; }
            else if (flag == "--boost44") { boost44 = true; i++; }
            else if (flag == "--nsteps") { nSteps = int.Parse(args[i + 1]); i += 2; }
            else if (flag == "--out") { outPath = args[i + 1]; i += 2; }
            else if (flag == "--quiet") { verbose = false; i++; }
            else throw new ArgumentException($"Unknown flag: {args[i]}");
        }

        string fullName = $"{shapeName}_t{tiltA}_{tiltB}";
        var poset = Poset2D.FromXY(fullName, xy, tiltA, tiltB);
        Console.WriteLine($"=== Evaluating {fullName}: N={poset.N}, Width={poset.Width}, MaxChainLen={poset.MaxChainLen}, Bits={poset.Width * poset.BitsPerChain}, SelfConj={poset.IsSelfConjugate}, DualSym={poset.IsDualSymmetric}, Val32={val32} ===");

        DpResult resP, resPb;
        if (exact)
        {
            resP = CertifiedDpEngine.CountExactBigInt(poset, useMitm: true);
            resPb = poset.IsSelfConjugate ? resP : CertifiedDpEngine.CountExactBigInt(poset.Conjugate(), useMitm: true);
        }
        else
        {
            resP = CertifiedDpEngine.CountCertifiedLowerBound(poset, threads, useMitm: true, verbose: verbose, useVal32: val32);
            resPb = poset.IsSelfConjugate ? resP : CertifiedDpEngine.CountCertifiedLowerBound(poset.Conjugate(), threads, useMitm: true, verbose: verbose, useVal32: val32);
        }

        double logEp = exact ? BigInteger.Log(resP.ExactCount!.Value) : CertLow.ToLog(resP.CertPacked);
        double logEpb = exact ? BigInteger.Log(resPb.ExactCount!.Value) : CertLow.ToLog(resPb.CertPacked);

        var (k0, kN, k23N, k33N, k44N, logB23, logB33, logB44, logBN) = OuterBoost.ComputeBoostSummary(poset.N, logEp, logEpb, boost23, boost33, boost44, nSteps, threads);
        Console.WriteLine($"  Result: maxStates={Math.Max(resP.MaxLayerStates, resPb.MaxLayerStates):N0}, time={resP.Seconds:F2}s, MITM={resP.UsedMitm}");
        if (exact)
            Console.WriteLine($"  Exact e(P) digits={resP.ExactCount!.Value.ToString().Length}");
        else
            Console.WriteLine($"  CertLow e(P) >= {resP.CertMant} * 2^{resP.CertExp}");
        Console.WriteLine($"  kappa_0 (base)         = {k0:F12}");
        Console.WriteLine($"  kappa (N^{nSteps})          = {kN:F12}");
        if (boost23)
            Console.WriteLine($"  kappa (2x3 + N^{nSteps})    = {k23N:F12}");
        if (boost33)
            Console.WriteLine($"  kappa (3x3 + N^{nSteps})    = {k33N:F12}");
        if (boost44)
            Console.WriteLine($"  kappa (4x4 + N^{nSteps})    = {k44N:F12}");

        if (outPath != null)
        {
            SaveCertificateJson(outPath, fullName, xy, tiltA, tiltB, poset, resP, resPb, exact, boost23, boost33, boost44, nSteps, k0, kN, k23N, k33N, k44N);
            Console.WriteLine($"  Saved certificate JSON to {outPath}");
        }
        return 0;
    }

    private static void SaveCertificateJson(
        string path, string name, (long X, long Y)[] xy, long tiltA, long tiltB,
        Poset2D poset, DpResult resP, DpResult resPb, bool exact, bool boost23, bool boost33, bool boost44, int nSteps,
        double k0, double kN, double k23N, double k33N, double k44N)
    {
        Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(path))!);
        var (b44Lo, b44Hi) = OuterBoost.Default4x4Band(poset.N);
        var obj = new
        {
            name,
            n = poset.N,
            tilt = new[] { tiltA, tiltB },
            width = poset.Width,
            max_chain_len = poset.MaxChainLen,
            is_self_conjugate = poset.IsSelfConjugate,
            is_dual_symmetric = poset.IsDualSymmetric,
            used_mitm = resP.UsedMitm,
            used_val32 = resP.UsedVal32,
            exact_mode = exact,
            max_layer_states = Math.Max(resP.MaxLayerStates, resPb.MaxLayerStates),
            dp_seconds = Math.Round(resP.Seconds, 3),
            e_P_exact = exact ? resP.ExactCount!.Value.ToString() : null,
            e_Pbar_exact = exact ? resPb.ExactCount!.Value.ToString() : null,
            e_P_cert_mant = exact ? (ulong?)null : resP.CertMant,
            e_P_cert_exp = exact ? (int?)null : resP.CertExp,
            e_Pbar_cert_mant = exact ? (ulong?)null : resPb.CertMant,
            e_Pbar_cert_exp = exact ? (int?)null : resPb.CertExp,
            boost_2x3 = boost23,
            boost_3x3 = boost33,
            boost_4x4 = boost44,
            boost_4x4_band = boost44 ? new[] { b44Lo, b44Hi } : null,
            boost_n_steps = nSteps,
            kappa_base_approx = k0,
            kappa_N_boost_approx = kN,
            kappa_2x3_N_boost_approx = k23N,
            kappa_3x3_N_boost_approx = k33N,
            kappa_4x4_N_boost_approx = k44N,
            xy_points = xy.Select(p => new[] { p.X, p.Y }).ToArray(),
            uv_points = poset.Points.Select(p => new[] { p.U, p.V }).ToArray()
        };
        File.WriteAllText(path, JsonSerializer.Serialize(obj, new JsonSerializerOptions { WriteIndented = true }));
    }

    private static int RunShapeScan(string[] args)
    {
        int threads = args.Length >= 2 ? int.Parse(args[1]) : 32;
        Console.WriteLine($"=== Fast Pareto Shape & Tilt Scan (threads={threads}) ===");
        var candidates = new List<(string label, (long, long)[] xy, long ta, long tb)>();

        // 1. Compare tilts on Disc R^2=50 (n=161) and HalfDisc 4R^2=200 (n=156)
        var d50 = Poset2D.MakeDisc(50);
        foreach (var (ta, tb) in new (long, long)[] { (1, 1), (2, 1), (3, 2), (5, 3), (7, 4), (8, 5), (3, 1) })
            candidates.Add(($"Disc_r50_t{ta}_{tb}", d50, ta, tb));

        // 2. Compare shapes around n=160..230 at tilt (2,1) and (1,1)
        foreach (int r2 in new[] { 50, 58, 65, 72 })
        {
            var d = Poset2D.MakeDisc(r2);
            candidates.Add(($"Disc_r{r2}_t1_1", d, 1, 1));
            candidates.Add(($"Disc_r{r2}_t2_1", d, 2, 1));
            int mr = (int)Math.Floor(Math.Sqrt(r2));
            var td = Poset2D.MakeTrimmedDisc(r2, mr - 1);
            if (td.Length < d.Length)
                candidates.Add(($"TrimDisc_r{r2}_m{mr - 1}_t2_1", td, 2, 1));
        }

        foreach (int fr2 in new[] { 202, 234, 266, 290 })
        {
            var hd = Poset2D.MakeHalfDisc(fr2);
            candidates.Add(($"HalfDisc_{fr2}_t1_1", hd, 1, 1));
            candidates.Add(($"HalfDisc_{fr2}_t2_1", hd, 2, 1));
        }

        foreach (var (s, c) in new[] { (14, 2), (14, 3), (15, 3), (16, 3), (16, 4) })
        {
            var oct = Poset2D.MakeOctagon(s, c);
            candidates.Add(($"Oct_{s}x{s}_c{c}_t1_1", oct, 1, 1));
            candidates.Add(($"Oct_{s}x{s}_c{c}_t2_1", oct, 2, 1));
        }

        foreach (double p in new[] { 1.8, 2.0, 2.2, 2.5, 3.0 })
        {
            var se = Poset2D.MakeSuperellipse(p, 7.6, halfInt: true);
            candidates.Add(($"Super_p{p:F1}_r7.6_t2_1", se, 2, 1));
        }

        Console.WriteLine($"{"Name",-26} {"N",4} {"W",3} {"MaxStates",12} {"Time(s)",8} {"kappa_0",12} {"kappa_N3",12}");
        foreach (var (label, xy, ta, tb) in candidates)
        {
            var poset = Poset2D.FromXY(label, xy, ta, tb);
            var res = CertifiedDpEngine.CountCertifiedLowerBound(poset, threads, useMitm: true, verbose: false);
            double logEp = CertLow.ToLog(res.CertPacked);
            double logEpb = poset.IsSelfConjugate ? logEp : CertLow.ToLog(CertifiedDpEngine.CountCertifiedLowerBound(poset.Conjugate(), threads, useMitm: true, verbose: false).CertPacked);
            var (k0, kN, _, _, _, _, _, _, _) = OuterBoost.ComputeBoostSummary(poset.N, logEp, logEpb, false, false, false, 3, threads);
            Console.WriteLine($"{label,-26} {poset.N,4} {poset.Width,3} {res.MaxLayerStates,12:N0} {res.Seconds,8:F2} {k0,12:F8} {kN,12:F8}");
        }
        return 0;
    }

    /// <summary>
    /// Greedy 90-degree symmetric orbit hill-climber on boundary orbits (size 4 or 8)!
    /// Starts from a base 90-deg symmetric shape and adds/removes boundary orbits to maximize kappa_0
    /// (or kappa_0 subject to a max-state budget)!
    /// </summary>
    private static int RunBoundaryOptimizer(string[] args)
    {
        var (shapeName, xy0, i) = ParseShape(args, 1);
        long tiltA = long.Parse(args[i]);
        long tiltB = long.Parse(args[i + 1]);
        int threads = int.Parse(args[i + 2]);
        string outJson = args[i + 3];

        // Build all 90-deg + reflection (D4) orbits inside bounding box
        var curSet = new HashSet<(long, long)>(xy0);
        bool isHalf = xy0.All(p => (p.Item1 & 1) != 0 && (p.Item2 & 1) != 0);
        int step = isHalf ? 2 : 1;
        long maxCoord = xy0.Max(p => Math.Max(Math.Abs(p.Item1), Math.Abs(p.Item2))) + step;

        var orbits = new List<List<(long, long)>>();
        var seenPt = new HashSet<(long, long)>();
        for (long x = isHalf ? 1 : 0; x <= maxCoord; x += step)
        {
            for (long y = isHalf ? 1 : 0; y <= x; y += step)
            {
                if (seenPt.Contains((x, y))) continue;
                var orb = new HashSet<(long, long)>
                {
                    (x, y), (-y, x), (-x, -y), (y, -x),
                    (y, x), (-x, y), (-y, -x), (x, -y)
                };
                foreach (var q in orb) seenPt.Add(q);
                orbits.Add(orb.OrderBy(q => q.Item1).ThenBy(q => q.Item2).ToList());
            }
        }

        double EvalSet(HashSet<(long, long)> pts, out long maxSt, out DpResult dpRes, out Poset2D pos)
        {
            pos = Poset2D.FromXY("opt", pts.ToArray(), tiltA, tiltB);
            dpRes = CertifiedDpEngine.CountCertifiedLowerBound(pos, threads, useMitm: true, verbose: false);
            maxSt = dpRes.MaxLayerStates;
            double logEp = CertLow.ToLog(dpRes.CertPacked);
            return Math.Exp((2.0 * logEp - OuterBoost.LogFactorial(pos.N)) / pos.N);
        }

        double bestK = EvalSet(curSet, out long bestSt, out var bestRes, out var bestPos);
        Console.WriteLine($"Start {shapeName} tilt({tiltA},{tiltB}): N={curSet.Count}, maxSt={bestSt:N0}, kappa_0={bestK:F9}");
        long stateCap = Math.Max(bestSt * 3 / 2, 2_000_000L);

        for (int round = 0; round < 12; round++)
        {
            bool improved = false;
            int bestOrb = -1;
            bool bestAdd = false;
            double roundBestK = bestK;

            // Consider toggling orbits near the boundary (distance within +/- 1.5 steps of current max radius)
            double maxR2 = curSet.Max(p => (double)p.Item1 * p.Item1 + (double)p.Item2 * p.Item2);
            double minR2 = maxR2 * 0.55;
            double hiR2 = maxR2 * 1.18;

            for (int oi = 0; oi < orbits.Count; oi++)
            {
                var orb = orbits[oi];
                double r2 = (double)orb[0].Item1 * orb[0].Item1 + (double)orb[0].Item2 * orb[0].Item2;
                if (r2 < minR2 || r2 > hiR2) continue;
                bool present = curSet.Contains(orb[0]);
                var cand = new HashSet<(long, long)>(curSet);
                if (present) { foreach (var q in orb) cand.Remove(q); }
                else { foreach (var q in orb) cand.Add(q); }
                if (cand.Count < 20) continue;

                // Quick width check before running DP
                var testPos = Poset2D.FromXY("t", cand.ToArray(), tiltA, tiltB);
                if (testPos.Width > bestPos.Width + 1) continue;

                double k = EvalSet(cand, out long st, out _, out _);
                if (st <= stateCap && k > roundBestK + 1e-9)
                {
                    roundBestK = k;
                    bestOrb = oi;
                    bestAdd = !present;
                    improved = true;
                }
            }

            if (!improved) break;
            var chosen = orbits[bestOrb];
            if (bestAdd) { foreach (var q in chosen) curSet.Add(q); }
            else { foreach (var q in chosen) curSet.Remove(q); }
            bestK = EvalSet(curSet, out bestSt, out bestRes, out bestPos);
            Console.WriteLine($"  Round {round + 1}: {(bestAdd ? "ADD" : "REM")} orbit ({chosen[0].Item1},{chosen[0].Item2}) size={chosen.Count} -> N={curSet.Count}, W={bestPos.Width}, maxSt={bestSt:N0}, kappa_0={bestK:F9}");
        }

        double logEp = CertLow.ToLog(bestRes.CertPacked);
        var (k0, kN, k23N, k33N, k44N, _, _, _, _) = OuterBoost.ComputeBoostSummary(bestPos.N, logEp, logEp, true, true, true, 2, threads);
        SaveCertificateJson(outJson, $"{shapeName}_opt_t{tiltA}_{tiltB}", curSet.ToArray(), tiltA, tiltB, bestPos, bestRes, bestRes, false, true, true, true, 2, k0, kN, k23N, k33N, k44N);
        Console.WriteLine($"Saved optimized shape to {outJson}: N={bestPos.N}, kappa_0={k0:F9}, kappa_N2={kN:F9}, kappa_33N2={k33N:F9}, kappa_44N2={k44N:F9}");
        return 0;
    }

    private static int RunBoostReport(string[] args)
    {
        string certPath = args[1];
        using var doc = JsonDocument.Parse(File.ReadAllText(certPath));
        var root = doc.RootElement;
        string name = root.GetProperty("name").GetString()!;
        int n = root.GetProperty("n").GetInt32();
        ulong mP = root.GetProperty("e_P_cert_mant").GetUInt64();
        int eP = root.GetProperty("e_P_cert_exp").GetInt32();
        ulong mPb = root.GetProperty("e_Pbar_cert_mant").GetUInt64();
        int ePb = root.GetProperty("e_Pbar_cert_exp").GetInt32();
        double logEp = Math.Log(mP) + eP * Math.Log(2.0);
        double logEpb = Math.Log(mPb) + ePb * Math.Log(2.0);
        var (defLo, defHi) = OuterBoost.Default4x4Band(n);
        int lo = args.Length >= 3 ? int.Parse(args[2]) : defLo;
        int hi = args.Length >= 4 ? int.Parse(args[3]) : defHi;
        var sw = Stopwatch.StartNew();
        ulong cw44 = OuterBoost.Compute4x4BandCertWide(n, lo, hi);
        sw.Stop();
        CertWide.Unpack(cw44, out ulong m44, out int e44);
        double baseAvg = (logEp + logEpb - OuterBoost.LogFactorial(n)) / n;
        double logG44 = 2.0 * CertWide.ToLog(cw44) + 16.0 * OuterBoost.LogFactorial(n) - OuterBoost.LogFactorial(16 * n);
        double cum44 = baseAvg + logG44 / (16.0 * n);
        double kap44_0 = Math.Exp(cum44);
        int mN = 16 * n;
        for (int step = 0; step < 2; step++)
        {
            BigInteger S = OuterBoost.ComputeNPosetS(mN);
            double logG = 2.0 * BigInteger.Log(S) + 4.0 * OuterBoost.LogFactorial(mN) - OuterBoost.LogFactorial(4 * mN);
            cum44 += logG / (4.0 * mN);
            mN *= 4;
        }
        Console.WriteLine($"=== 4x4 Band Boost Report for {name} (n={n}, band=[-{lo},+{hi}], W={lo + hi + 1}, time={sw.Elapsed.TotalSeconds:F2}s) ===");
        Console.WriteLine($"  W_cert(4x4, {n}) >= {m44} * 2^{e44}");
        Console.WriteLine($"  kappa (4x4 only)  = {kap44_0:F12}");
        Console.WriteLine($"  kappa (4x4 + N^2) = {Math.Exp(cum44):F12}");
        return 0;
    }

    /// <summary>
    /// Usage: --boost-chain <cert.json> <threads> <step1> [step2 ...]
    /// Steps: 4x4:lo:hi | 5x5:lo:hi | 3x3:lo:hi | 3x3:exact | N4
    /// </summary>
    private static int RunBoostChain(string[] args)
    {
        string certPath = args[1];
        int threads = int.Parse(args[2]);
        using var doc = JsonDocument.Parse(File.ReadAllText(certPath));
        var root = doc.RootElement;
        string name = root.GetProperty("name").GetString()!;
        int n = root.GetProperty("n").GetInt32();
        ulong mP = root.GetProperty("e_P_cert_mant").GetUInt64();
        int eP = root.GetProperty("e_P_cert_exp").GetInt32();
        ulong mPb = root.GetProperty("e_Pbar_cert_mant").GetUInt64();
        int ePb = root.GetProperty("e_Pbar_cert_exp").GetInt32();
        double logEp = Math.Log(mP) + eP * Math.Log(2.0);
        double logEpb = Math.Log(mPb) + ePb * Math.Log(2.0);
        double cum = (logEp + logEpb - OuterBoost.LogFactorial(n)) / n;
        int curN = n;
        Console.WriteLine($"=== Boost Chain for {name} (n={n}, base kappa_0={Math.Exp(cum):F12}, threads={threads}) ===");
        for (int i = 3; i < args.Length; i++)
        {
            string spec = args[i];
            var parts = spec.Split(':');
            string kind = parts[0].ToLowerInvariant();
            var sw = Stopwatch.StartNew();
            if (kind == "4x4")
            {
                int lo = int.Parse(parts[1]), hi = int.Parse(parts[2]);
                ulong cw = OuterBoost.Compute4x4BandCertWideParallel(curN, lo, hi, threads);
                sw.Stop();
                CertWide.Unpack(cw, out ulong m, out int e);
                double logG = 2.0 * CertWide.ToLog(cw) + 16.0 * OuterBoost.LogFactorial(curN) - OuterBoost.LogFactorial(16 * curN);
                double dAvg = logG / (16.0 * curN);
                cum += dAvg;
                Console.WriteLine($"  [4x4 band=[-{lo},+{hi}] W={lo + hi + 1}] {curN} -> {16 * curN}: W_cert >= {m} * 2^{e}, dLog={dAvg:F9}, kappa={Math.Exp(cum):F12} ({sw.Elapsed.TotalSeconds:F2}s)");
                curN *= 16;
            }
            else if (kind == "5x5")
            {
                int lo = int.Parse(parts[1]), hi = int.Parse(parts[2]);
                ulong cw = OuterBoost.Compute5x5BandCertWideParallel(curN, lo, hi, threads);
                sw.Stop();
                CertWide.Unpack(cw, out ulong m, out int e);
                double logG = 2.0 * CertWide.ToLog(cw) + 25.0 * OuterBoost.LogFactorial(curN) - OuterBoost.LogFactorial(25 * curN);
                double dAvg = logG / (25.0 * curN);
                cum += dAvg;
                Console.WriteLine($"  [5x5 band=[-{lo},+{hi}] W={lo + hi + 1}] {curN} -> {25 * curN}: W_cert >= {m} * 2^{e}, dLog={dAvg:F9}, kappa={Math.Exp(cum):F12} ({sw.Elapsed.TotalSeconds:F2}s)");
                curN *= 25;
            }
            else if (kind == "3x3")
            {
                ulong cw;
                string label;
                if (parts.Length >= 3)
                {
                    int lo = int.Parse(parts[1]), hi = int.Parse(parts[2]);
                    cw = OuterBoost.Compute3x3BandCertWideParallel(curN, lo, hi, threads);
                    label = $"3x3 band=[-{lo},+{hi}] W={lo + hi + 1}";
                }
                else
                {
                    cw = OuterBoost.Compute3x3CertWide(curN);
                    label = "3x3 exact";
                }
                sw.Stop();
                CertWide.Unpack(cw, out ulong m, out int e);
                double logG = 2.0 * CertWide.ToLog(cw) + 9.0 * OuterBoost.LogFactorial(curN) - OuterBoost.LogFactorial(9 * curN);
                double dAvg = logG / (9.0 * curN);
                cum += dAvg;
                Console.WriteLine($"  [{label}] {curN} -> {9 * curN}: W_cert >= {m} * 2^{e}, dLog={dAvg:F9}, kappa={Math.Exp(cum):F12} ({sw.Elapsed.TotalSeconds:F2}s)");
                curN *= 9;
            }
            else if (kind == "n4")
            {
                BigInteger S = OuterBoost.ComputeNPosetS(curN);
                sw.Stop();
                double logG = 2.0 * BigInteger.Log(S) + 4.0 * OuterBoost.LogFactorial(curN) - OuterBoost.LogFactorial(4 * curN);
                double dAvg = logG / (4.0 * curN);
                cum += dAvg;
                Console.WriteLine($"  [N4 exact] {curN} -> {4 * curN}: dLog={dAvg:F9}, kappa={Math.Exp(cum):F12} ({sw.Elapsed.TotalSeconds:F2}s)");
                curN *= 4;
            }
            else
            {
                throw new ArgumentException($"Unknown boost step: {spec}");
            }
        }
        Console.WriteLine($"FINAL certified kappa (N={curN:N0}) = {Math.Exp(cum):F12}");
        return 0;
    }
}
