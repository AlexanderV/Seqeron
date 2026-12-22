using System.Diagnostics;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Runtime.Loader;

// S2.15b row P2: what the locate of the cell prot_1m:mem:4 costs in allocations and collections, on two builds side by side in ONE process (two load contexts, blocks A B B A, as abapp does).
//   usage: LocateProbe <pattern file> <op: locate|count_present|count_absent> <threads> <seconds> <blocks> <specA> <specB>      spec = <dir>|mem:<text file>  (or idx:/file: <container>, as abapp)
// prints, once: the size in bytes of the struct SaView of each build (Unsafe.SizeOf through reflection) and the bytes that ONE call allocates on the calling thread (GC.GetAllocatedBytesForCurrentThread over a sweep of the
// patterns of the operation, after warm-up: exact, per call); then per block the throughput of each spec, the bytes allocated per call (GC.GetTotalAllocatedBytes over the pass / calls), the collections of each generation
// per second, the share of the pass spent in GC pauses (GC.GetTotalPauseDuration); at the end the medians over the blocks, and the median of the per-block ratios B / A of the throughput.
sealed class Ctx(string dir) : AssemblyLoadContext(false)
{
    protected override Assembly? Load(AssemblyName n) { string p = Path.Combine(dir, n.Name + ".dll"); return File.Exists(p) ? LoadFromAssemblyPath(p) : null; }
}

sealed record V(string Spec, Func<string, int> Count, Func<string, IReadOnlyList<int>> Locate, Assembly Asm);

static class P
{
    const BindingFlags All = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static;

    static V Make(string spec)
    {
        string[] parts = spec.Split('|'); string dir = parts[0], kind = parts[1];
        var ctx = new Ctx(dir); Assembly asm = ctx.LoadFromAssemblyPath(Path.Combine(dir, "SuffixTree.Esa.dll"));
        object tree;
        if (kind.StartsWith("mem:"))
        {
            Type f = asm.GetType("SuffixTree.Esa.EsaSuffixTreeFactory")!;
            MethodInfo m = f.GetMethod("Create", All, null, new[] { typeof(string) }, null) ?? f.GetMethod("CreateEsa", All, null, new[] { typeof(string) }, null)!;
            tree = m.Invoke(null, new object[] { File.ReadAllText(kind[4..]) })!;
        }
        else
        {
            Type f = asm.GetType("SuffixTree.Esa.SuffixIndexFactory")!; Type ot = asm.GetType("SuffixTree.Esa.EsaOpenOptions")!;
            MethodInfo m = f.GetMethod("Open", All, null, new[] { typeof(string), ot }, null)!; object opts = Activator.CreateInstance(ot)!;
            string head = kind[..kind.IndexOf(':')];
            if (head.EndsWith("T")) ot.GetProperty("Access")!.SetValue(opts, Enum.ToObject(asm.GetType("SuffixTree.Esa.EsaAccessMode")!, 1));
            tree = m.Invoke(null, new object?[] { kind[(kind.IndexOf(':') + 1)..], opts })!;
            if (head.StartsWith("idx")) tree = tree.GetType().GetProperty("Index", All)!.GetValue(tree)!;
        }
        Type t = tree.GetType();
        MethodInfo c = t.GetMethod("CountOccurrences", All, null, new[] { typeof(string) }, null)!;
        MethodInfo l = t.GetMethod("FindAllOccurrences", All, null, new[] { typeof(string) }, null)!;
        return new V(spec, (Func<string, int>)Delegate.CreateDelegate(typeof(Func<string, int>), tree, c), (Func<string, IReadOnlyList<int>>)Delegate.CreateDelegate(typeof(Func<string, IReadOnlyList<int>>), tree, l), asm);
    }

    static int SizeOf(Assembly asm, string name)
    {
        Type? t = asm.GetType("SuffixTree.Esa." + name); if (t is null) return -1;
        return (int)typeof(Unsafe).GetMethod("SizeOf")!.MakeGenericMethod(t).Invoke(null, null)!;
    }

    static long sink;

    sealed record Stat(double Ops, double Secs, long Bytes, int G0, int G1, int G2, double Pause)
    {
        public double Rate => Ops / Secs;
        public double BytesPerCall => Bytes / Ops;
        public double G0PerSec => G0 / Secs;
        public double PausePct => 100 * Pause / Secs;
    }

    static Stat Pass(V v, int op, string[] pats, int th, double secs)
    {
        long total = 0; var go = new ManualResetEventSlim(); var sw = new Stopwatch();
        long b0 = GC.GetTotalAllocatedBytes(false); int g0 = GC.CollectionCount(0), g1 = GC.CollectionCount(1), g2 = GC.CollectionCount(2); TimeSpan p0 = GC.GetTotalPauseDuration();
        var ts = Enumerable.Range(0, th).Select(k => new Thread(() =>
        {
            go.Wait(); long ops = 0, sk = 0; int i = k * 97;
            var end = Stopwatch.GetTimestamp() + (long)(secs * Stopwatch.Frequency);
            while (Stopwatch.GetTimestamp() < end) { for (int j = 0; j < 64; j++) { sk += op == 1 ? v.Locate(pats[i++ % pats.Length]).Count : v.Count(pats[i++ % pats.Length]); ops++; } }
            Interlocked.Add(ref total, ops); Interlocked.Add(ref sink, sk);
        })).ToList();
        ts.ForEach(x => x.Start()); sw.Start(); go.Set(); ts.ForEach(x => x.Join()); sw.Stop();
        return new Stat(total, sw.Elapsed.TotalSeconds, GC.GetTotalAllocatedBytes(false) - b0, GC.CollectionCount(0) - g0, GC.CollectionCount(1) - g1, GC.CollectionCount(2) - g2, (GC.GetTotalPauseDuration() - p0).TotalSeconds);
    }

    static double Exact(V v, int op, string[] pats)
    {
        long sk = 0; foreach (string p in pats) sk += op == 1 ? v.Locate(p).Count : v.Count(p);   // warm
        long b0 = GC.GetAllocatedBytesForCurrentThread();
        foreach (string p in pats) sk += op == 1 ? v.Locate(p).Count : v.Count(p);
        long b1 = GC.GetAllocatedBytesForCurrentThread(); Interlocked.Add(ref sink, sk);
        return (b1 - b0) / (double)pats.Length;
    }

    static double Med(IEnumerable<double> x) { var l = x.OrderBy(y => y).ToList(); return l[l.Count / 2]; }

    // burst mode: one thread, K calls per burst timed with the performance counter, bursts of A and B alternating A B B A; the per-call cost of a burst is its time / K. The minimum and the low quantiles of the bursts are what the
    // path costs when nothing disturbs it (a virtual machine perturbs a pass of 0.3 s by +-10 %, a burst of 0.2 ms rarely): the figure is speed(B)/speed(A) = cost(A)/cost(B) at the same quantile (below 1 = B slower).
    //   usage: LocateProbe burst <pattern file> <op> <K> <rounds> <specA> <specB>
    static void Burst(string[] a)
    {
        string[] lines = File.ReadAllLines(a[1]);
        string[][] w = { lines.Where(l => l[0] == 'P').Select(l => l[2..]).ToArray(), lines.Where(l => l[0] == 'L').Select(l => l[2..]).ToArray(), lines.Where(l => l[0] == 'A').Select(l => l[2..]).ToArray() };
        string opn = a[2]; int op = opn == "locate" ? 1 : opn == "count_present" ? 0 : 2; int K = int.Parse(a[3]), rounds = int.Parse(a[4]);
        V A = Make(a[5]), B = Make(a[6]); string[] pats = w[op];
        for (int wu = 0; wu < 6; wu++) foreach (V v in new[] { A, B }) for (int o = 0; o < 3; o++) foreach (string p in w[o]) sink += o == 1 ? v.Locate(p).Count : v.Count(p);
        var ta = new List<double>(); var tb = new List<double>(); int idx = 0; double freq = Stopwatch.Frequency;
        double One(V v)
        {
            long sk = 0; long t0 = Stopwatch.GetTimestamp();
            if (op == 1) for (int j = 0; j < K; j++) sk += v.Locate(pats[idx++ % pats.Length]).Count; else for (int j = 0; j < K; j++) sk += v.Count(pats[idx++ % pats.Length]);
            long t1 = Stopwatch.GetTimestamp(); sink += sk; return (t1 - t0) * 1e9 / freq / K;
        }
        for (int r = 0; r < rounds; r++)
        {
            if (r % 2 == 0) { ta.Add(One(A)); tb.Add(One(B)); tb.Add(One(B)); ta.Add(One(A)); } else { tb.Add(One(B)); ta.Add(One(A)); ta.Add(One(A)); tb.Add(One(B)); }
        }
        ta.Sort(); tb.Sort(); int n = ta.Count;
        double Q(List<double> x, double f) => x[Math.Min(x.Count - 1, (int)(f * x.Count))];
        Console.WriteLine($"BURST {opn} K {K} bursts {n} per spec  ns/call  A: min {ta[0]:F1} p05 {Q(ta, .05):F1} p25 {Q(ta, .25):F1} p50 {Q(ta, .5):F1}   B: min {tb[0]:F1} p05 {Q(tb, .05):F1} p25 {Q(tb, .25):F1} p50 {Q(tb, .5):F1}");
        Console.WriteLine($"BURST {opn} speed B/A  min {ta[0] / tb[0]:F4}  p05 {Q(ta, .05) / Q(tb, .05):F4}  p25 {Q(ta, .25) / Q(tb, .25):F4}  p50 {Q(ta, .5) / Q(tb, .5):F4}");
        Console.WriteLine("sink " + sink);
    }

    static void Main(string[] a)
    {
        if (a[0] == "burst") { Burst(a); return; }
        string[] lines = File.ReadAllLines(a[0]);
        string[][] w = { lines.Where(l => l[0] == 'P').Select(l => l[2..]).ToArray(), lines.Where(l => l[0] == 'L').Select(l => l[2..]).ToArray(), lines.Where(l => l[0] == 'A').Select(l => l[2..]).ToArray() };
        string opn = a[1]; int op = opn == "locate" ? 1 : opn == "count_present" ? 0 : 2; int th = int.Parse(a[2]); double secs = double.Parse(a[3]); int blocks = int.Parse(a[4]);
        V A = Make(a[5]), B = Make(a[6]); string[] pats = w[op];
        for (int wu = 0; wu < 4; wu++) foreach (V v in new[] { A, B }) for (int o = 0; o < 3; o++) foreach (string p in w[o]) sink += o == 1 ? v.Locate(p).Count : v.Count(p);
        Console.WriteLine($"SIZEOF SaView A {SizeOf(A.Asm, "SaView")} B {SizeOf(B.Asm, "SaView")}  CompactLcp(ref type) -  ChildTable A {SizeOf(A.Asm, "ChildTable")} B {SizeOf(B.Asm, "ChildTable")}");
        Console.WriteLine($"EXACT bytes per {opn} call on the calling thread: A {Exact(A, op, pats):F2}  B {Exact(B, op, pats):F2}   (patterns {pats.Length}, mean hits per locate not shown)");
        var ra = new List<Stat>(); var rb = new List<Stat>(); var pr = new List<double>();
        for (int i = 0; i < blocks; i++)
        {
            Stat x1, y1, y2, x2;
            if (i % 2 == 0) { x1 = Pass(A, op, pats, th, secs); y1 = Pass(B, op, pats, th, secs); y2 = Pass(B, op, pats, th, secs); x2 = Pass(A, op, pats, th, secs); }
            else { y1 = Pass(B, op, pats, th, secs); x1 = Pass(A, op, pats, th, secs); x2 = Pass(A, op, pats, th, secs); y2 = Pass(B, op, pats, th, secs); }
            ra.Add(x1); ra.Add(x2); rb.Add(y1); rb.Add(y2); pr.Add((y1.Rate + y2.Rate) / (x1.Rate + x2.Rate));
        }
        pr.Sort();
        foreach (var (name, r) in new[] { ("A", ra), ("B", rb) })
            Console.WriteLine($"PROBE {opn} threads {th} {name}: calls/s {Med(r.Select(s => s.Rate)):F0}  bytes/call {Med(r.Select(s => s.BytesPerCall)):F2}  gen0/s {Med(r.Select(s => s.G0PerSec)):F1}  gen1 per pass {Med(r.Select(s => (double)s.G1)):F1}  gen2 per pass {Med(r.Select(s => (double)s.G2)):F1}  GC pause % of the pass {Med(r.Select(s => s.PausePct)):F2}");
        Console.WriteLine($"PROBE {opn} threads {th} B/A median-of-paired {Med(pr):F4}  p25 {pr[pr.Count / 4]:F4} p75 {pr[3 * pr.Count / 4]:F4}  n {pr.Count}");
        Console.WriteLine("sink " + sink);
    }
}
