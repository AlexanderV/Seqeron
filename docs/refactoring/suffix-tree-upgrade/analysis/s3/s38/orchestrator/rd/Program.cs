using System.Diagnostics;
using SuffixTree.Esa;

// reads-only probe, compiled against the S3.7 head and the S3.8 head: a container WITHOUT the sections
// rd <container> <pats> <rounds> : per round the ns per occurrence of ListDocuments (cells of 10^3 and 10^5 occurrences), ns of DocumentOf at random positions, ns of CountDocuments (warm)
static class P
{
    static ulong S;
    static ulong Next() { ulong z = (S += 0x9E3779B97F4A7C15UL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL; return z ^ (z >> 31); }
    static int Main(string[] a)
    {
        var dna = StrandAlphabet.Dna; int rounds = int.Parse(a[2]);
        var pats = File.ReadLines(a[1]).Select(l => l.Split('\t')).GroupBy(x => long.Parse(x[0])).ToDictionary(g => g.Key, g => g.Select(x => (x[1], long.Parse(x[2]))).ToArray());
        using var tree = EsaSuffixTreeFactory.Open(a[0], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
        var ci = CollectionIndex.Open(tree); var map = ci.Documents; var buf = new long[map.Count + 4];
        S = 99; const int M = 1 << 20; var pos = new long[M]; for (int i = 0; i < M; i++) pos[i] = (long)(Next() % (ulong)map.TextLength);
        long sink = 0;
        foreach (long key in new long[] { 1000, 100000 })
        {
            var set = pats[key]; long occ = set.Sum(x => x.Item2); var t = new double[rounds];
            for (int w = 0; w < 2; w++) foreach (var (p, _) in set) sink += ci.ListDocuments(p, StrandMode.Forward, dna, 0, buf);
            for (int r = 0; r < rounds; r++) { long t0 = Stopwatch.GetTimestamp(); foreach (var (p, _) in set) sink += ci.ListDocuments(p, StrandMode.Forward, dna, 0, buf); t[r] = (Stopwatch.GetTimestamp() - t0) * 1e9 / Stopwatch.Frequency / occ; }
            Array.Sort(t); Console.WriteLine($"list occ~{key} {t[rounds / 2]:F2} ns/occ");
        }
        {
            var t = new double[rounds];
            for (int w = 0; w < 2; w++) for (int i = 0; i < M; i++) sink += map.DocumentOf(pos[i]);
            for (int r = 0; r < rounds; r++) { long t0 = Stopwatch.GetTimestamp(); for (int i = 0; i < M; i++) sink += map.DocumentOf(pos[i]); t[r] = (Stopwatch.GetTimestamp() - t0) * 1e9 / Stopwatch.Frequency / M; }
            Array.Sort(t); Console.WriteLine($"docof {t[rounds / 2]:F2} ns");
        }
        {
            var t = new double[rounds];
            for (int w = 0; w < 2; w++) for (int i = 0; i < M; i++) sink += map.DocumentOf(pos[i], out long o) + o;
            for (int r = 0; r < rounds; r++) { long t0 = Stopwatch.GetTimestamp(); for (int i = 0; i < M; i++) sink += map.DocumentOf(pos[i], out long o) + o; t[r] = (Stopwatch.GetTimestamp() - t0) * 1e9 / Stopwatch.Frequency / M; }
            Array.Sort(t); Console.WriteLine($"docof+offset {t[rounds / 2]:F2} ns");
        }
        {
            var set = pats[1000]; var t = new double[rounds];
            for (int w = 0; w < 2; w++) foreach (var (p, _) in set) sink += ci.CountDocuments(p, StrandMode.Forward, dna);
            for (int r = 0; r < rounds; r++) { long t0 = Stopwatch.GetTimestamp(); for (int k = 0; k < 20; k++) foreach (var (p, _) in set) sink += ci.CountDocuments(p, StrandMode.Forward, dna); t[r] = (Stopwatch.GetTimestamp() - t0) * 1e3 / Stopwatch.Frequency / (20 * set.Length); }
            Array.Sort(t); Console.WriteLine($"countdocs warm {t[rounds / 2]:F3} us");
        }
        Console.WriteLine($"[{sink & 1}]");
        return 0;
    }
}
