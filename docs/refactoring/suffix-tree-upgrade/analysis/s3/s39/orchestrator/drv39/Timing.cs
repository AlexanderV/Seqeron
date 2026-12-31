using System.Diagnostics;
using System.Reflection;
using SuffixTree.Esa;
using Seqeron.Genomics.Chromosome;

static class Tm
{
    sealed class Rng(ulong s)
    {
        ulong _s = s;
        public ulong Next() { _s += 0x9E3779B97F4A7C15UL; ulong z = _s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL; return z ^ (z >> 31); }
        public int N(int n) => (int)(Next() % (ulong)n);
    }

    // shapes of 10^6 anchors in one group (int-sized coordinates): 1 clustered chains of 1..40, 2 sparse (every anchor farther than -g from the next), 3 long chains of 300..1000
    public static List<(int, int, int)> Shape(int shape, int n, ulong seed)
    {
        var r = new Rng(seed); var list = new List<(int, int, int)>(n);
        int q = 0;
        while (list.Count < n)
        {
            int k = shape == 1 ? 1 + r.N(40) : shape == 2 ? 1 : 300 + r.N(701);
            int diag = r.N(1_000_000); int pe = q;
            for (int i = 0; i < k && list.Count < n; i++)
            {
                int ln = shape == 1 ? 20 + r.N(101) : shape == 2 ? 65 + r.N(40) : 20 + r.N(41);
                int gap = shape == 1 ? r.N(91) : shape == 2 ? 95 + r.N(900) : r.N(21);
                int qq = pe + gap;
                if (shape == 1 && r.N(100) < 5) qq = Math.Max(q, pe - 1 - r.N(Math.Max(1, ln - 1)));
                int drift = shape == 1 ? r.N(7) - 3 : r.N(4) - 1;
                diag = Math.Max(0, diag + (shape == 2 ? 0 : drift));
                list.Add((qq + diag, qq, ln));
                if (shape == 1 && r.N(100) < 3) list.Add((qq + diag, qq, ln + r.N(30)));
                pe = qq + ln;
            }
            q = pe + 200;
        }
        if (list.Count > n) list.RemoveRange(n, list.Count - n);
        return list;
    }

    static double Calib()
    {
        var r = new Rng(7); var a = new ulong[1 << 20]; var times = new double[5];
        for (int t = 0; t < 5; t++) { for (int i = 0; i < a.Length; i++) a[i] = r.Next(); var sw = Stopwatch.StartNew(); Array.Sort(a); times[t] = sw.Elapsed.TotalMilliseconds; }
        Array.Sort(times); return times[2];
    }

    static double Med(List<double> v) { var s = v.OrderBy(x => x).ToList(); return s[s.Count / 2]; }

    public static void Time(int shape, int n, int rounds, ulong seed)
    {
        var triples = Shape(shape, n, seed);
        var anchors = triples.Select(t => new Anchor(0, t.Item1, t.Item2, t.Item3, Strand.Forward)).ToArray();
        var opt = new ChainOptions();
        var gt = typeof(GenomeAssemblyAnalyzer).GetNestedType("MgapsClusterer", BindingFlags.NonPublic)!;
        var clusterer = gt.GetConstructors(BindingFlags.Public | BindingFlags.Instance)[0].Invoke([5, 90L, 65L, 0.12]);
        var cluster = gt.GetMethod("Cluster", BindingFlags.Public | BindingFlags.Instance)!;
        double c0 = Calib();
        var a = new List<double>(); var b = new List<double>(); long gCl = -1, pCl = -1; long gMatches = 0, pMatches = 0;
        for (int round = -2; round < rounds; round++)
        {
            GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect();
            var sw = Stopwatch.StartNew();
            dynamic res = cluster.Invoke(clusterer, [triples])!;
            double ta = sw.Elapsed.TotalMilliseconds;
            long gc = 0, gm = 0; foreach (var ch in res) { gc++; gm += ch.Count; }
            GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect();
            sw.Restart();
            IReadOnlyList<ChainCluster> pr = MatchChaining.Cluster(anchors, opt);
            double tb = sw.Elapsed.TotalMilliseconds;
            long pc = pr.Count, pm = pr.Sum(c => (long)c.Matches.Count);
            if (round >= 0) { a.Add(ta); b.Add(tb); }
            gCl = gc; pCl = pc; gMatches = gm; pMatches = pm;
            if (gc != pc || gm != pm) Console.WriteLine($"RESULT DIFFERENCE round {round}: genomics {gc} clusters {gm} matches, product {pc} clusters {pm} matches");
        }
        double c1 = Calib();
        Console.WriteLine($"shape S{shape} n={n} seed={seed} rounds={rounds}: genomics median {Med(a):F1} ms (min {a.Min():F1} max {a.Max():F1}), product median {Med(b):F1} ms (min {b.Min():F1} max {b.Max():F1}), ratio {Med(b) / Med(a):F3}, clusters {pCl} matches {pMatches}, calib before {c0:F1} ms after {c1:F1} ms, per-round ratios " + string.Join(' ', a.Zip(b, (x, y) => (y / x).ToString("F2"))));
    }

    static long RssAnon() { foreach (var l in File.ReadLines("/proc/self/status")) if (l.StartsWith("RssAnon:", StringComparison.Ordinal)) return long.Parse(l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1]) * 1024; return -1; }

    struct Count : IChainSink { public long Clusters, Matches; public void Add(long d, Strand s, ReadOnlySpan<ChainMatch> m) { Clusters++; Matches += m.Length; } }

    // memory: cell 1 = 2 groups of 5e6 (one document, both strands), 2 = 16 groups of 625000 (8 documents x 2 strands), 3 = pooled model, 2 groups, 4 = one group of 7,777,777
    public static void Mem(int cell, long total)
    {
        int n = (int)total; var arr = new Anchor[n]; var r = new Rng(99); long q = 0, diag = 5_000_000; int k = 0;
        int groups = cell == 2 ? 16 : cell == 4 ? 1 : 2; if (cell == 4) { n = 7_777_777; arr = new Anchor[n]; }
        int per = n / groups; long[] lens = cell == 3 ? [2_000_000_000L] : [];
        for (int i = 0; i < n; i++)
        {
            int g = Math.Min(i / per, groups - 1); int ln = 20 + r.N(101);
            if (k == 0) { k = 1 + r.N(40); q += 200; diag = r.N(1_000_000); }
            long gap = r.N(91); q += gap; diag = Math.Max(0, diag + r.N(7) - 3);
            long doc = cell == 2 ? g / 2 : 0; Strand st = cell == 1 || cell == 3 ? (g == 0 ? Strand.Forward : Strand.Reverse) : cell == 2 ? (Strand)(g % 2) : Strand.Forward;
            arr[i] = new Anchor(doc, q + diag, q, ln, st); q += ln; k--;
            if ((i + 1) % per == 0) { q = 0; k = 0; }
        }
        // per-group q must be non-decreasing in input order only for sorted input: leave as generated (sorted per group)
        GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect(2, GCCollectionMode.Aggressive, true, true);
        long baseline = RssAnon(); long peak = baseline; bool stop = false;
        var th = new Thread(() => { while (!stop) { long v = RssAnon(); if (v > peak) peak = v; Thread.Sleep(10); } }); th.Start();
        var sink = new Count(); var opt = new ChainOptions();
        var sw = Stopwatch.StartNew(); string r2 = "ok";
        try { if (cell == 3) MatchChaining.ClusterPooled<Count>(arr, lens, opt, ref sink); else MatchChaining.Cluster<Count>(arr, opt, ref sink); } catch (Exception e) { r2 = e.GetType().Name + ": " + e.Message.Split('.')[0]; }
        double ms = sw.Elapsed.TotalMilliseconds; stop = true; th.Join();
        Console.WriteLine($"cell {cell}: anchors {n}, groups {groups}, {r2}, clusters {sink.Clusters}, matches {sink.Matches}, {ms:F0} ms, baseline {baseline / 1_000_000} MB, peak {peak / 1_000_000} MB, delta {(peak - baseline) / 1_000_000} MB (limit 320)");
    }

    public static void Alloc()
    {
        var opt = new ChainOptions();
        foreach (var len in new[] { 70, 10 })
        {
            int n = 100_000; var arr = new Anchor[n];
            for (int i = 0; i < n; i++) arr[i] = new Anchor(i % 2, 1000L * (i / 2), 1000L * (i / 2), len, Strand.Forward);
            var s = new Count(); MatchChaining.Cluster<Count>(arr, opt, ref s);
            var res = new List<long>();
            for (int t = 0; t < 7; t++) { var sk = new Count(); long b0 = GC.GetAllocatedBytesForCurrentThread(); MatchChaining.Cluster<Count>(arr, opt, ref sk); res.Add(GC.GetAllocatedBytesForCurrentThread() - b0); }
            Console.WriteLine($"streaming, {n} anchors in 2 groups, length {len}: clusters {s.Clusters}, allocated bytes per call (7 calls): {string.Join(' ', res)}; bound 8n+32k+80c+256g+1MiB = {8L * n + 32L * (n / 2) + 80 + 256 * 2 + (1 << 20)}");
        }
    }
}
