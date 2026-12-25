// S3.7, rows R3 and R4: the plain console program of the package (see S37Probe.csproj). It prints the lines of the measurement code (S37-LIST, S37-COUNT, S37-KCOMMON, S37-WALK) and nothing that names this machine.
using System.Globalization;
using SuffixTree.Esa.Tests.S3.CollectionQueries;

namespace S37Probe;

internal static class Program
{
    private static int Main(string[] args)
    {
        if (args.Length == 0)
        {
            Console.WriteLine("usage: S37Probe <list|count|memory|kcommon|walk> --n <letters> --r <records>");
            return 2;
        }

        string mode = args[0];
        long n = 10_000_000, r = 1_000;
        for (int i = 1; i + 1 < args.Length; i += 2)
        {
            if (args[i] == "--n") n = long.Parse(args[i + 1], CultureInfo.InvariantCulture);
            else if (args[i] == "--r") r = long.Parse(args[i + 1], CultureInfo.InvariantCulture);
        }

        switch (mode)
        {
            case "list":
                {
                    bool met = true;
                    foreach ((long _, double ns) in ListingProbe.Run(n, r, Console.WriteLine)) met &= ns <= 120.0;
                    Console.WriteLine(met ? "S37-LIST-VERDICT every interval size <= 120 ns per occurrence" : "S37-LIST-VERDICT a size above 120 ns per occurrence");
                    return met ? 0 : 1;
                }

            case "count":
                {
                    (double ns, _) = CountingProbe.Run(n, r, Console.WriteLine, alsoKCommon: false);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-COUNT-VERDICT n={n} r={r} ns_per_symbol={ns:F1} {(ns <= 40.0 ? "met" : "NOT MET")}"));
                    return ns <= 40.0 ? 0 : 1;
                }

            case "memory":
                {
                    (_, double above) = CountingProbe.Run(n, r, Console.WriteLine, alsoKCommon: true);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-MEM-VERDICT n={n} r={r} peak_above_open_mb={above:F1} {(above <= 320.0 ? "met" : "NOT MET")}"));
                    return above <= 320.0 ? 0 : 1;
                }

            case "kcommon":
                {
                    (double ns, double above) = CountingProbe.RunKCommon(n, r, Console.WriteLine);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-KCOMMON-VERDICT n={n} r={r} ns_per_symbol={ns:F1} peak_above_open_mb={above:F1} reported"));
                    return 0;
                }

            case "walk":
                {
                    double ratio = WalkCostProbe.Run(n, r, Console.WriteLine);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-WALK-VERDICT n={n} r={r} ratio={ratio:F3} {(ratio <= 1.10 ? "met" : "NOT MET")}"));
                    return ratio <= 1.10 ? 0 : 1;
                }

            default:
                Console.WriteLine("unknown mode " + mode);
                return 2;
        }
    }
}
