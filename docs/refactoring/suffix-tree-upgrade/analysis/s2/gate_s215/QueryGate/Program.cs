using System.Diagnostics;
using SuffixTree.Esa;
using SuffixTree.Indexing;

// The engine side of the 1,500 queries of the S2.15 gate (row G2.7; docs/refactoring/suffix-tree-upgrade/PROGRESS-S2.md, "S2.15 pre-registered gate rows").
//   dotnet QueryGate.dll <container> <queries.tsv> <answers.tsv>
// Opens the container with the public SuffixIndexFactory.OpenIndex (Header validation, Checked access) and answers every query two ways: the 32-bit facade (CountOccurrences, and FindAllOccurrences while the count is at most
// 2,000,000) and the long surface (LongCount, and every occurrence through the paged Locate). The hash is the sum of mix64(position) modulo 2^64 over all occurrences (the multiset hash of g2_oracle.c). The answer line is
//   <index> TAB <LongCount> TAB <hash of the paged Locate> TAB <CountOccurrences> TAB <1 if FindAllOccurrences gave the same hash and count, 0 if not, - if skipped (more than 2,000,000 occurrences)>
// An exception of a query is written as the answer "ERROR" (count -1) and counted as a mismatch by g2_queries.py. Nothing is timed here.
static class Program
{
    private const int FindAllLimit = 2_000_000;

    private static ulong Mix64(ulong x)
    {
        ulong z = unchecked(x + 0x9E3779B97F4A7C15UL);
        z = unchecked((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL);
        z = unchecked((z ^ (z >> 27)) * 0x94D049BB133111EBUL);
        return z ^ (z >> 31);
    }

    private static int Main(string[] args)
    {
        if (args.Length != 3) { Console.Error.WriteLine("usage: QueryGate <container> <queries.tsv> <answers.tsv>"); return 2; }
        var options = new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked };
        long t0 = Stopwatch.GetTimestamp();
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(args[0], options);
        Console.WriteLine($"opened {args[0]}: {tree.TextLength} symbols in {(Stopwatch.GetTimestamp() - t0) / (double)Stopwatch.Frequency:F3} s");
        var page = new long[1 << 16];
        int errors = 0;
        using var output = new StreamWriter(args[2]);
        foreach (string line in File.ReadLines(args[1]))
        {
            string[] f = line.Split('\t');
            if (f.Length < 3) continue;
            int index = int.Parse(f[0]);
            string pattern = f[2];
            try
            {
                long count = tree.LongCount(pattern);
                ulong hash = 0;
                long seen = 0;
                int got;
                while ((got = tree.Locate(pattern, seen, page)) > 0)
                {
                    for (int i = 0; i < got; i++) hash = unchecked(hash + Mix64((ulong)page[i]));
                    seen += got;
                }
                if (seen != count) throw new InvalidOperationException($"LongCount {count} but Locate gave {seen}");
                int count32 = tree.CountOccurrences(pattern);
                string check = "-";
                if (count <= FindAllLimit)
                {
                    IReadOnlyList<int> all = tree.FindAllOccurrences(pattern);
                    ulong h2 = 0;
                    foreach (int p in all) h2 = unchecked(h2 + Mix64((ulong)p));
                    check = all.Count == count && h2 == hash ? "1" : "0";
                }
                output.WriteLine($"{index}\t{count}\t{hash:x16}\t{count32}\t{check}");
            }
            catch (Exception e)
            {
                errors++;
                output.WriteLine($"{index}\t-1\tERROR\t-1\t0");
                Console.Error.WriteLine($"query {index}: {e.GetType().Name}: {e.Message}");
            }
        }
        Console.WriteLine($"answered, {errors} errors");
        return errors == 0 ? 0 : 1;
    }
}
