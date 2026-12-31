using SuffixTree.Esa;

static class Limits
{
    static Anchor[] Singles(int n, int docs = 1, bool both = false)
    {
        var a = new Anchor[n];
        for (int i = 0; i < n; i++) a[i] = new Anchor(i % docs, 1000L * i, 1000L * i, 70, both && (i & 1) == 1 ? Strand.Reverse : Strand.Forward);
        return a;
    }

    static Anchor[] Chain(int n, bool both = false)
    {
        var a = new Anchor[n];
        for (int i = 0; i < n; i++) a[i] = new Anchor(0, 1000 + i * 21L, i * 21L, 20, both && i >= n / 2 ? Strand.Reverse : Strand.Forward);
        return a;
    }

    struct Sink : IChainSink
    {
        public int N;
        public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches) { N++; }
    }

    static string Try(Func<int> f, out bool ok)
    {
        try { int n = f(); ok = true; return "ok " + n; }
        catch (Exception e) { ok = false; return e.GetType().Name + ": " + (e is ArgumentException ae ? "[" + ae.ParamName + "] " : "") + e.Message; }
    }

    static void Scan(string name, Func<long, int> run)
    {
        long lo = 0, hi = 1L << 40;
        while (lo < hi) { long mid = (lo + hi) / 2; Try(() => run(mid), out bool ok); if (ok) hi = mid; else lo = mid + 1; }
        string below = lo > 0 ? Try(() => run(lo - 1), out _) : "-";
        string at = Try(() => run(lo), out _);
        Console.WriteLine($"{name}: smallest accepted budget {lo}; at it: {at}; one below: {below}");
    }

    public static void Run()
    {
        Scan("Cluster 100 singletons 1 group", b => MatchChaining.Cluster(Singles(100), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("Cluster 100 singletons 2 strands", b => MatchChaining.Cluster(Singles(100, 1, true), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("Cluster 100 singletons 4 groups", b => MatchChaining.Cluster(Singles(100, 2, true), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("Cluster chain 3000 1 group", b => MatchChaining.Cluster(Chain(3000), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("Cluster chain 3000 2 strands", b => MatchChaining.Cluster(Chain(3000, true), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("ClusterPooled 100 singletons 1 group", b => MatchChaining.ClusterPooled(Singles(100), [200_000L], new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("ClusterPooled 100 singletons 2 docs 2 strands", b => MatchChaining.ClusterPooled(Singles(100, 2, true), [200_000L, 200_000L], new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("ClusterPooled chain 3000", b => MatchChaining.ClusterPooled(Chain(3000, true), [200_000L], new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("stream 100 singletons 2 strands", b => { var s = new Sink(); var o = new ChainOptions(stateBudgetBytes: b); var a = Singles(100, 1, true); MatchChaining.Cluster<Sink>(a, o, ref s); return s.N; });
        Scan("Cluster IEnumerable buffer 1000", b => MatchChaining.Cluster(Enumerable.Range(0, 1000).Select(i => new Anchor(0, 1000L * i, 1000L * i, 70, Strand.Forward)), new ChainOptions(stateBudgetBytes: b)).Count);
        Scan("Cluster List 1000 (read in place)", b => MatchChaining.Cluster(Singles(1000).ToList(), new ChainOptions(stateBudgetBytes: b)).Count);
        foreach (var (n, b) in new[] { (0L, 0L), (1L, 8L), (1L, 7L), (2L, 16L), (10L, 80L), (10L, 79L), (10L, 100L), (10L, 136L), (100L, 3599L), (100L, 3600L), (1000L, 40000L), (1_000_000L, 280_000_000L), (7_777_777L, 280_000_000L), (7_777_778L, 280_000_000L), (10_000_000L, 280_000_000L), (40_000_000L, 280_000_000L), (int.MaxValue, long.MaxValue) })
            Console.WriteLine($"MaxGroupAnchors({n},{b}) = {MatchChaining.MaxGroupAnchors(n, b)}");
        foreach (var (n, k) in new[] { (0L, 0L), (1L, 1L), (100L, 50L), (100L, 100L), (7_777_777L, 7_777_777L), (10_000_000L, 5_000_000L), (int.MaxValue, int.MaxValue), (int.MaxValue, 0L) })
            Console.WriteLine($"StateBytes({n},{k}) = {MatchChaining.StateBytes(n, k)}");
        // hints: a collection that reports a huge count must not allocate it
        var three = new[] { new Anchor(0, 1000, 0, 70, Strand.Forward), new Anchor(0, 5000, 4000, 70, Strand.Forward) };
        foreach (long hint in new[] { 2L, 100L, 1_000_000L, 50_000_000L, int.MaxValue })
        {
            long before = GC.GetAllocatedBytesForCurrentThread();
            string r = Try(() => MatchChaining.Cluster(new BigCount(hint, three), new ChainOptions(stateBudgetBytes: 100_000_000)).Count, out _);
            long bytes = GC.GetAllocatedBytesForCurrentThread() - before;
            Console.WriteLine($"hint {hint} budget 100 MB: {r}; allocated {(bytes > 50_000_000 ? ">50MB" : bytes > 1_000_000 ? "1-50MB" : "<1MB")}");
        }
    }
}
