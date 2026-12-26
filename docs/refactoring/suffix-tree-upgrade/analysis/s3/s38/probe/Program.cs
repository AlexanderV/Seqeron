// S3.8, rows R3, R4 and R6: the plain console program of the package (see S38Probe.csproj). It prints the lines of the measurement code (S38-BUILD, S38-LIST, S38-DOCOF, S38-COUNT, S38-MEM) and nothing that names a path of the machine.
using System.Globalization;
using SuffixTree.Esa.Tests.S3.DerivedSections;

namespace S38Probe;

internal static class Program
{
    private static int Main(string[] args)
    {
        if (args.Length == 0)
        {
            Console.WriteLine("usage: S38Probe <build|list|docof|count|memory> --n <letters> --r <records>");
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
            case "build":
                {
                    (double a, _, _) = DerivedProbes.BuildCost(n, r, Console.WriteLine);
                    double limit = r <= 1_000 ? 100.0 : 200.0;
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S38-BUILD-VERDICT n={n} r={r} docarray_ns_per_symbol={a:F1} limit={limit} {(a <= limit ? "met" : "NOT MET")}"));
                    return a <= limit ? 0 : 1;
                }

            case "list":
                {
                    bool met = true;
                    foreach ((long target, double ns, _) in DerivedProbes.Listing(n, r, Console.WriteLine))
                    {
                        if (target >= 1_000) met &= ns <= 25.0;
                    }

                    Console.WriteLine(met ? "S38-LIST-VERDICT every cell of 10^3 occurrences and more <= 25 ns per occurrence" : "S38-LIST-VERDICT a cell of 10^3 occurrences or more above 25 ns per occurrence");
                    return met ? 0 : 1;
                }

            case "docof":
                {
                    (double bits, double search, double nullRatio) = DerivedProbes.DocumentOfCost(n, r, Console.WriteLine);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S38-DOCOF-VERDICT n={n} r={r} bits_ns={bits:F1} search_ns={search:F1} null_ratio={nullRatio:F3} {(bits <= 25.0 ? "met" : "NOT MET")}"));
                    return bits <= 25.0 ? 0 : 1;
                }

            case "count":
                {
                    (double cold, double warm) = DerivedProbes.StoredCountCost(n, r, Console.WriteLine);
                    Console.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S38-COUNT-VERDICT n={n} r={r} cold_ns={cold:F0} warm_ns={warm:F0} {(cold <= 1000.0 ? "met" : "NOT MET")}"));
                    return cold <= 1000.0 ? 0 : 1;
                }

            case "memory":
                {
                    bool met = true;
                    foreach ((string _, double above) in DerivedProbes.Memory(n, r, Console.WriteLine)) met &= above <= 320.0;
                    Console.WriteLine(met ? "S38-MEM-VERDICT every figure <= 320 MB above the open index" : "S38-MEM-VERDICT a figure above 320 MB");
                    return met ? 0 : 1;
                }

            default:
                Console.WriteLine("unknown mode " + mode);
                return 2;
        }
    }
}
