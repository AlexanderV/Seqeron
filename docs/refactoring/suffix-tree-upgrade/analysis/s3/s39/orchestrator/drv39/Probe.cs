using System.Collections;
using System.Globalization;
using SuffixTree.Esa;

sealed class BigCount(long count, IEnumerable<Anchor> items) : ICollection<Anchor>
{
    public int Count => (int)count;
    public bool IsReadOnly => true;
    public IEnumerator<Anchor> GetEnumerator() => items.GetEnumerator();
    IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    public void Add(Anchor item) => throw new NotSupportedException();
    public void Clear() => throw new NotSupportedException();
    public bool Contains(Anchor item) => throw new NotSupportedException();
    public void CopyTo(Anchor[] array, int arrayIndex) => throw new NotSupportedException();
    public bool Remove(Anchor item) => throw new NotSupportedException();
}

struct CountSink : IChainSink
{
    public int Clusters; public CancellationTokenSource? Cts; public int CancelAfter;
    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches) { Clusters++; if (Cts != null && Clusters >= CancelAfter) Cts.Cancel(); }
}

static class Probe
{
    static long Hwm()
    {
        foreach (var l in File.ReadLines("/proc/self/status")) if (l.StartsWith("VmHWM:", StringComparison.Ordinal)) return long.Parse(l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1]) / 1024;
        return -1;
    }
    static long RssAnon()
    {
        foreach (var l in File.ReadLines("/proc/self/status")) if (l.StartsWith("RssAnon:", StringComparison.Ordinal)) return long.Parse(l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1]) / 1024;
        return -1;
    }
    static string T(string name, Action a)
    {
        try { a(); return name + ": no exception"; }
        catch (Exception e) { return name + ": " + e.GetType().Name + " param=" + (e is ArgumentException ae ? ae.ParamName : "-") + " msg=" + e.Message.Replace('\n', ' ').Split('.')[0]; }
    }
    public static void Run(string[] a)
    {
        var good = new[] { new Anchor(0, 0, 0, 100, Strand.Forward) };
        var o = new ChainOptions();
        if (a[0] == "args")
        {
            Console.WriteLine(T("Cluster(null,o)", () => MatchChaining.Cluster(null!, o)));
            Console.WriteLine(T("Cluster(a,null)", () => MatchChaining.Cluster(good, null!)));
            Console.WriteLine(T("ClusterPooled(null)", () => MatchChaining.ClusterPooled(null!, [200L], o)));
            Console.WriteLine(T("ClusterPooled(lengths null)", () => MatchChaining.ClusterPooled(good, null!, o)));
            Console.WriteLine(T("ClusterPooled(options null)", () => MatchChaining.ClusterPooled(good, [200L], null!)));
            foreach (var (n, f) in new (string, Func<ChainOptions>)[]
            {
                ("minCluster 0", () => new ChainOptions(minClusterLength: 0)), ("minCluster -5", () => new ChainOptions(minClusterLength: -5)),
                ("maxGap -1", () => new ChainOptions(maxGap: -1)), ("factor NaN", () => new ChainOptions(diagonalFactor: double.NaN)),
                ("factor +inf", () => new ChainOptions(diagonalFactor: double.PositiveInfinity)), ("factor -inf", () => new ChainOptions(diagonalFactor: double.NegativeInfinity)),
                ("factor -0.001", () => new ChainOptions(diagonalFactor: -0.001)), ("diagDiff -1", () => new ChainOptions(diagonalDifference: -1)), ("budget 0", () => new ChainOptions(stateBudgetBytes: 0)),
                ("factor -0.0 (ok?)", () => new ChainOptions(diagonalFactor: -0.0)), ("factor double.MaxValue (ok)", () => new ChainOptions(diagonalFactor: double.MaxValue)),
            }) Console.WriteLine(T("options " + n, () => f()));
            Anchor Mk(long d = 0, long r = 0, long q = 0, long l = 10, Strand s = Strand.Forward) => new(d, r, q, l, s);
            var bad = new (string, Anchor)[]
            {
                ("len 0", Mk(l: 0)), ("len -1", Mk(l: -1)), ("doc -1", Mk(d: -1)), ("ref -1", Mk(r: -1)), ("qry -1", Mk(q: -1)), ("strand 2", Mk(s: (Strand)2)), ("strand -1", Mk(s: (Strand)(-1))), ("strand 255", Mk(s: (Strand)255)),
                ("ref+len overflow", Mk(r: long.MaxValue - 5, l: 10)), ("qry+len overflow", Mk(q: long.MaxValue - 5, l: 10)), ("ref+len == max", Mk(r: long.MaxValue - 10, l: 10)),
            };
            foreach (var (n, an) in bad) Console.WriteLine(T("Cluster anchor " + n + " (at index 2, doc " + an.DocumentId + ")", () => MatchChaining.Cluster(new[] { Mk(), Mk(), an }, o)));
            Console.WriteLine(T("Pooled doc beyond", () => MatchChaining.ClusterPooled(new[] { Mk(d: 3) }, [100L, 100L], o)));
            Console.WriteLine(T("Pooled leaves doc", () => MatchChaining.ClusterPooled(new[] { Mk(r: 95, l: 10) }, [100L, 100L], o)));
            Console.WriteLine(T("Pooled negative length", () => MatchChaining.ClusterPooled(new[] { Mk() }, [100L, -1L], o)));
            Console.WriteLine(T("Pooled sum overflow", () => MatchChaining.ClusterPooled(new[] { Mk() }, [long.MaxValue - 5, 10L], o)));
            Console.WriteLine(T("Pooled one doc at the edge (ok)", () => MatchChaining.ClusterPooled(new[] { Mk(r: 90, l: 10) }, [100L], o)));
            Console.WriteLine(T("Pooled empty doc list no anchors (ok)", () => MatchChaining.ClusterPooled(Array.Empty<Anchor>(), Array.Empty<long>(), o)));
            Console.WriteLine(T("Pooled empty doc list, anchor", () => MatchChaining.ClusterPooled(new[] { Mk() }, Array.Empty<long>(), o)));
            // refusal before output
            var sink = new CountSink();
            try { MatchChaining.Cluster<CountSink>(new[] { Mk(l: 100), Mk(l: 100, q: 200), Mk(l: 0) }, o, ref sink); } catch (ArgumentException) { }
            Console.WriteLine("refusal before output: clusters handed over = " + sink.Clusters);
            // cancellation
            var cts = new CancellationTokenSource(); cts.Cancel();
            Console.WriteLine(T("cancelled before", () => MatchChaining.Cluster(good, o, cts.Token)));
            var many = new List<Anchor>();
            for (int i = 0; i < 50; i++) many.Add(new Anchor(0, 1000 * i, 1000 * i, 100, Strand.Forward));
            var cts2 = new CancellationTokenSource(); var sk = new CountSink { Cts = cts2, CancelAfter = 3 };
            try { MatchChaining.Cluster<CountSink>(many.ToArray(), o, ref sk, cts2.Token); Console.WriteLine("cancel by sink: completed, clusters " + sk.Clusters); } catch (OperationCanceledException) { Console.WriteLine("cancel by sink: OperationCanceledException after " + sk.Clusters + " clusters"); }
            // empty / one
            var empty = MatchChaining.Cluster(Array.Empty<Anchor>(), o); Console.WriteLine("empty input: clusters " + empty.Count);
            var one = MatchChaining.Cluster(good, o); Console.WriteLine("one anchor of 100: clusters " + one.Count + " matches " + one[0].Matches.Count + " extent " + one[0].ReferenceStart + ".." + one[0].ReferenceEnd);
            var oneShort = MatchChaining.Cluster(new[] { new Anchor(0, 0, 0, 64, Strand.Forward) }, o); Console.WriteLine("one anchor of 64 (<65): clusters " + oneShort.Count);
            // immutability through the interface
            var m = (IList<ChainMatch>)one[0].Matches; Console.WriteLine(T("Matches IList.Add", () => m.Add(default)));
            Console.WriteLine("StateBytes(10,3)=" + MatchChaining.StateBytes(10, 3) + " MaxGroupAnchors(10, 100)=" + MatchChaining.MaxGroupAnchors(10, 100) + " MaxGroupAnchors(10,79)=" + MatchChaining.MaxGroupAnchors(10, 79));
            Console.WriteLine(T("StateBytes(-1,0)", () => MatchChaining.StateBytes(-1, 0))); Console.WriteLine(T("StateBytes(2^31,0)", () => MatchChaining.StateBytes(1L << 31, 0))); Console.WriteLine(T("StateBytes(5,6)", () => MatchChaining.StateBytes(5, 6)));
            Console.WriteLine(T("MaxGroupAnchors(5,-1)", () => MatchChaining.MaxGroupAnchors(5, -1)));
            Console.WriteLine(T("ForwardQueryStart short", () => one[0].ForwardQueryStart(10)));
        }
        else if (a[0] == "lazy")
        {
            long n = long.Parse(a[1]); int docs = int.Parse(a[2]);
            IEnumerable<Anchor> Gen() { for (long i = 0; i < n; i++) yield return new Anchor(i % docs, (i / docs) * 200, (i / docs) * 200, a.Length > 3 ? long.Parse(a[3]) : 100, Strand.Forward); }
            long before = RssAnon(); long peak = before; bool stop = false;
            var th = new Thread(() => { while (!stop) { long v = RssAnon(); if (v > peak) peak = v; Thread.Sleep(10); } }); th.Start();
            string r;
            try { var res = MatchChaining.Cluster(Gen(), o); r = "clusters " + res.Count; res = null; }
            catch (Exception e) { r = e.GetType().Name + ": " + e.Message.Split('.')[0]; }
            stop = true; th.Join();
            Console.WriteLine($"lazy enumerable of {n} anchors over {docs} documents ({n * 40 / 1_000_000} MB as anchors): {r}; RssAnon peak minus before = {peak - before} MB");
        }
        else if (a[0] == "fwd")
        {
            var o2 = new ChainOptions();
            var an = new List<Anchor>();
            for (int d = 0; d < 3; d++)
                foreach (var st in new[] { Strand.Forward, Strand.Reverse })
                    for (int i = 0; i < 4; i++) an.Add(new Anchor(d, 1000L * d + 30 * i, 500 + 25 * i + 7 * d, 40, st));
            foreach (var cl in MatchChaining.Cluster(an, o2))
                foreach (long ql in new long[] { cl.QueryEnd, cl.QueryEnd + 7, 10_000_000_000L })
                    Console.WriteLine($"doc {cl.DocumentId} {cl.Strand} q [{cl.QueryStart},{cl.QueryEnd}) r [{cl.ReferenceStart},{cl.ReferenceEnd}) len {cl.Length} L {ql}: fwd [{cl.ForwardQueryStart(ql)},{cl.ForwardQueryEnd(ql)})");
        }
        else if (a[0] == "cancelbuf")
        {
            foreach (long cancelAt in new long[] { 100, 65_535, 65_536, 65_537, 69_999 })
            {
                foreach (bool pooled in new[] { false, true })
                {
                    var cts = new CancellationTokenSource(); long pulled = 0;
                    IEnumerable<Anchor> Gen() { for (long i = 0; i < 70_000; i++) { pulled++; if (i == cancelAt) cts.Cancel(); yield return new Anchor(0, 1000L * i, 1000L * i, 70, Strand.Forward); } }
                    string r;
                    try { r = (pooled ? MatchChaining.ClusterPooled(Gen(), [100_000_000L], new ChainOptions(), cts.Token) : MatchChaining.Cluster(Gen(), new ChainOptions(), cts.Token)).Count.ToString(); }
                    catch (Exception e) { r = e.GetType().Name; }
                    Console.WriteLine($"cancel at item {cancelAt} pooled {pooled}: {r}, items pulled {pulled}");
                }
            }
        }
        else if (a[0] == "edge")
        {
            var ctor = typeof(ChainOptions).GetConstructors().First(c => c.GetParameters().Length == 5);
            // the defaults are read from the metadata of the loaded assembly: a C# optional parameter is baked into the caller, so new ChainOptions() would not see a changed default
            var d = (ChainOptions)ctor.Invoke(ctor.GetParameters().Select(p => p.DefaultValue).ToArray());
            Console.WriteLine($"defaults: c {d.MinClusterLength} g {d.MaxGap} d {d.DiagonalFactor.ToString("R", CultureInfo.InvariantCulture)} D {d.DiagonalDifference} budget {d.StateBudgetBytes} default {MatchChaining.DefaultStateBudgetBytes}");
            long M = long.MaxValue;
            foreach (long[] lens in new[] { new[] { M }, new[] { M - 1 }, new[] { M - 1, 0 }, new[] { M - 2, 0 }, new[] { M - 2, 1 }, new[] { M - 3, 1 }, new[] { M - 2, 0, 0 }, new[] { 4_000_000_000L, 4_000_000_000L }, Array.Empty<long>() })
            {
                string r;
                try { r = "ok " + MatchChaining.ClusterPooled(Array.Empty<Anchor>(), lens, d).Count; } catch (Exception e) { r = e.GetType().Name + " [" + (e as ArgumentException)?.ParamName + "] " + e.Message; }
                Console.WriteLine($"pooled lengths [{string.Join(",", lens)}]: {r}");
            }
            foreach (var (refo, qo, len) in new[] { (0L, M - 70, 70L), (0L, M - 70, 71L), (M - 70, 0L, 70L), (M - 70, 0L, 71L), (M - 71, 0L, 70L), (0L, M - 71, 70L), (M, 0L, 1L), (0L, M, 1L), (M - 1, 0L, 1L), (0L, M - 1, 1L) })
            {
                string r;
                try { r = "ok " + MatchChaining.Cluster([new Anchor(0, refo, qo, len, Strand.Forward)], new ChainOptions(minClusterLength: 1)).Count; } catch (Exception e) { r = e.GetType().Name + " " + e.Message; }
                Console.WriteLine($"anchor ref {refo} qry {qo} len {len}: {r}");
            }
            long[] none = Array.Empty<long>();
            foreach (var (n, b) in new[] { (1, 7L), (1, 8L), (1, 20L), (1, 35L), (1, 36L), (2, 15L), (2, 16L), (2, 71L), (2, 72L), (100, 799L), (100, 800L), (100, 831L), (100, 832L), (100, 3599L) })
            {
                var arr = new Anchor[n];
                for (int i = 0; i < n; i++) arr[i] = new Anchor(0, 1000L * i, 1000L * i, 70, Strand.Forward);
                string r;
                try { r = "ok " + MatchChaining.Cluster(arr, new ChainOptions(stateBudgetBytes: b)).Count; } catch (Exception e) { r = e.GetType().Name + " " + e.Message; }
                Console.WriteLine($"{n} singletons budget {b}: {r}");
            }
        }
        else if (a[0] == "known")
        {
            long count = long.Parse(a[1]);
            long before = RssAnon();
            string r;
            try { var res = MatchChaining.Cluster(new BigCount(count, good), o); r = "result clusters " + res.Count; }
            catch (Exception e) { r = e.GetType().Name + ": " + e.Message.Split('.')[0]; }
            Console.WriteLine($"known count {count} ({count * 40 / 1_000_000} MB of anchors, budget 280 MB), 1 anchor yielded: {r}; RssAnon before {before} MB, VmHWM {Hwm()} MB, RssAnon after {RssAnon()} MB");
        }
    }
}
