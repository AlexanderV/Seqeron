// S3.6, rows R4 - R6: the plain console program of the package (see S36Probe.csproj). It prints the lines of the measurement code (S36-COST, S36-MEM, S36-DOCOF) and nothing that names this machine.
using SuffixTree.Esa.Tests.S3.Collections;

namespace S36Probe;

internal static class Program
{
    private static int Main(string[] args)
    {
        if (args.Length == 0)
        {
            Console.WriteLine("usage: S36Probe <memory|cost|docof> --n <symbols> --r <records> [--level Header|Sections|Structure]");
            return 2;
        }

        string mode = args[0];
        long n = 10_000_000, r = 1_000;
        string level = "Structure";
        for (int i = 1; i + 1 < args.Length; i += 2)
        {
            if (args[i] == "--n") n = long.Parse(args[i + 1], System.Globalization.CultureInfo.InvariantCulture);
            else if (args[i] == "--r") r = long.Parse(args[i + 1], System.Globalization.CultureInfo.InvariantCulture);
            else if (args[i] == "--level") level = args[i + 1];
        }

        switch (mode)
        {
            case "memory":
                {
                    bool met = true;
                    foreach ((string _, double peak, long _, double _) in MemoryProbe.Run(n, r, Console.WriteLine, level)) met &= peak <= 320.0;
                    Console.WriteLine(met ? "S36-MEM-VERDICT peak <= 320 MB in every phase" : "S36-MEM-VERDICT a peak above 320 MB");
                    return met ? 0 : 1;
                }

            case "cost":
                {
                    (double ratio, double nul) = BuildCostProbe.Run(n, r, Console.WriteLine);
                    Console.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"S36-COST-VERDICT n={n} r={r} ratio={ratio:F4} null={nul:F4} {(ratio <= 1.05 ? "met" : "NOT MET")}"));
                    return ratio <= 1.05 ? 0 : 1;
                }

            case "docof":
                {
                    DocumentOfProbe.Run(n, r, Console.WriteLine, out double median, out long allocated);
                    bool met = allocated == 0 && (r < 100_000 || median <= 130.0);
                    Console.WriteLine(string.Create(System.Globalization.CultureInfo.InvariantCulture, $"S36-DOCOF-VERDICT n={n} r={r} median_ns={median:F1} allocated={allocated} {(met ? "met" : "NOT MET")}"));
                    return met ? 0 : 1;
                }

            default:
                Console.WriteLine("unknown mode " + mode);
                return 2;
        }
    }
}
