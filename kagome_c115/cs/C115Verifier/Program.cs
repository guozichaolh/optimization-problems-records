using System;

namespace C115SixHex;

/// <summary>
/// Standalone ZERO-FLOAT CLI entrypoint for exact BigInteger (--mode verify)
/// and overflow-checked Int128 directed-rounding interval (--mode verify-interval)
/// verification of C_115 = p_c(K) certificates on 3hex and 6hex_tri.
/// </summary>
public static class Program
{
    public static int Main(string[] args)
    {
        string mode = "";
        string certPath = "";
        for (int i = 0; i < args.Length; i++)
        {
            if (args[i] == "--mode" && i + 1 < args.Length) mode = args[++i];
            else if (args[i] == "--cert" && i + 1 < args.Length) certPath = args[++i];
        }

        if (string.IsNullOrEmpty(certPath))
        {
            Console.Error.WriteLine("Usage: C115Verifier --mode <verify|verify-interval> --cert <certificate.json>");
            return 1;
        }

        if (mode == "verify")
        {
            ExactVerifier.VerifyCertificateFile(certPath);
            return 0;
        }
        if (mode == "verify-interval")
        {
            IntervalVerifier.VerifyCertificateInterval(certPath);
            return 0;
        }

        Console.Error.WriteLine($"Unknown mode: {mode}");
        return 1;
    }
}
