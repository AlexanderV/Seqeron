#pragma warning disable
#nullable disable
// ST-S3 work package S3-0, rows M13 and M17 (pre-registered in PROGRESS-S3.md): what the EXISTING single-query path reaches when many queries run on 1, 2 and 4 threads over one
// shared tree, and what one query allocates. Only the public surface is used: EsaSuffixTree.LongCount(ReadOnlySpan<char>), Locate(ReadOnlySpan<char>, skip, Span<long>),
// CountOccurrences(string), TryFind, SuffixIndexFactory.OpenIndex, EsaIndexBuilder.Build.
//
// A batch is 10^5 patterns cut from the text (seed 5): 20-mers for count, 8-mers for locate (a page of 64 positions). The patterns are char arrays made before the clock starts, so the
// loop allocates nothing. T threads take contiguous chunks of the batch; the threads are started before the clock and released by an event, the clock stops when the last one is done.
// The thread counts are rotated from round to round (1,2,4 | 2,4,1 | 4,1,2) so that no count is always first; 2 warm-up rounds, then --reps rounds (default 7).
//
// commands:  batch --text dna_10m.txt --backing mem|file --reps 7 [--sorted]
//            (a container is built beside the text file under --work and removed at the end)
using System.Diagnostics;

namespace SuffixTree.Esa.S3Probe;

internal static class BatchProbe
{
    internal static int Run(Opts o)
    {
        string file = o.Str("text"), backing = o.Str("backing", "mem");
        int reps = o.Int("reps", 7), nq = o.Int("queries", 100_000);
        string work = o.Str("work", Path.Combine(Util.Dir("SEQERON_BENCH_DIR", "/tmp/stbench"), "s30", "work"));
        Directory.CreateDirectory(work);
        string path = Util.DataFile(file);
        byte[] text = Util.LoadText(path);
        string tag = (text.Length >= 50_000_000 ? "1e8" : "1e7") + "-" + backing;
        string container = Path.Combine(work, "batch.sesa");
        EsaSuffixTree tree;
        double t0 = Util.Now();
        if (backing == "file")
        {
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(path), container, new EsaBuildOptions { Fsync = false });
            tree = SuffixIndexFactory.OpenIndex(container);
            Out.Hdr($"container of {text.Length} symbols built and opened in {Util.Now() - t0:F1} s ({new FileInfo(container).Length / 1e6:F0} MB); RssAnon {Util.RssAnonMb():F0} MB");
        }
        else
        {
            tree = Util.BuildIndex(text);
            Out.Hdr($"index of {text.Length} symbols built in {Util.Now() - t0:F1} s; RssAnon {Util.RssAnonMb():F0} MB");
        }
        try
        {
            // the first queries of a file-backed tree touch cold pages: one pass of the whole batch before any timing
            var rng = new Random(5);
            char[][] p20 = Cut(text, nq, 20, rng), p8 = Cut(text, nq, 8, rng);
            if (o.Has("sorted")) { Array.Sort(p20, Cmp); Array.Sort(p8, Cmp); tag += "-sorted"; }
            Out.Hdr($"{nq} patterns of 20 and 8 letters (seed 5){(o.Has("sorted") ? ", sorted" : "")}; reps {reps}; RssAnon before the loops {Util.RssAnonMb():F0} MB");
            Allocation(tree, p20, p8, tag);
            foreach (var (name, pats, op) in new (string, char[][], Func<EsaSuffixTree, char[], long[], long>)[]
            {
                ("count 20-mers", p20, (t, p, page) => t.LongCount(p)),
                ("locate 8-mers", p8, (t, p, page) => { int got = t.Locate(p, 0, page); return got + (got > 0 ? page[0] : 0); }),
            })
            {
                var times = new Dictionary<int, List<double>> { [1] = new(), [2] = new(), [4] = new() };
                long check1 = -1; bool same = true;
                int[][] orders = { new[] { 1, 2, 4 }, new[] { 2, 4, 1 }, new[] { 4, 1, 2 } };
                for (int round = -2; round < reps; round++)
                {
                    foreach (int th in orders[(round + 2) % 3])
                    {
                        double s = RunBatch(tree, pats, op, th, out long sum);
                        if (th == 1) { if (check1 < 0) check1 = sum; else if (sum != check1) same = false; }
                        else if (check1 >= 0 && sum != check1) same = false;
                        if (round >= 0) times[th].Add(s);
                    }
                }
                double m1 = Util.Median(times[1]), m2 = Util.Median(times[2]), m4 = Util.Median(times[4]);
                Out.Row("M13-" + tag, $"{name} queries/s at 1 thread", nq / m1, "q/s", Util.Range(times[1].Select(x => nq / x).ToList()) + $" reps {reps}");
                Out.Row("M13-" + tag, $"{name} queries/s at 2 threads", nq / m2, "q/s", Util.Range(times[2].Select(x => nq / x).ToList()));
                Out.Row("M13-" + tag, $"{name} queries/s at 4 threads", nq / m4, "q/s", Util.Range(times[4].Select(x => nq / x).ToList()));
                Out.Row("M13-" + tag, $"{name} factor 2 threads", m1 / m2, "x", "T(1) / T(2)");
                Out.Row("M13-" + tag, $"{name} factor 4 threads", m1 / m4, "x", "T(1) / T(4); gate number 3.5");
                Out.Row("M13-" + tag, $"{name} us per query at 1 thread", m1 / nq * 1e6, "us");
                Out.Row("M13-" + tag, $"{name} answers equal across thread counts", same ? 1 : 0, "bool");
            }
            Out.Row("M13-" + tag, "RssAnon at the end", Util.RssAnonMb(), "MB");
        }
        finally
        {
            tree.Dispose();
            if (backing == "file") { try { File.Delete(container); } catch { } }
        }
        return 0;
    }

    private static int Cmp(char[] a, char[] b) => a.AsSpan().SequenceCompareTo(b);

    private static char[][] Cut(byte[] text, int count, int len, Random rng)
    {
        var r = new char[count][];
        for (int i = 0; i < count; i++)
        {
            int at = rng.Next(0, text.Length - len);
            r[i] = new char[len];
            for (int k = 0; k < len; k++) r[i][k] = (char)text[at + k];
        }
        return r;
    }

    /// <summary>One run of the batch on <paramref name="threads"/> threads; returns the seconds from the release of the threads to the last one done.</summary>
    private static double RunBatch(EsaSuffixTree tree, char[][] pats, Func<EsaSuffixTree, char[], long[], long> op, int threads, out long checksum)
    {
        var gate = new ManualResetEventSlim(false);
        var done = new CountdownEvent(threads);
        var sums = new long[threads];
        var ths = new Thread[threads];
        for (int t = 0; t < threads; t++)
        {
            int id = t;
            ths[t] = new Thread(() =>
            {
                int from = (int)((long)pats.Length * id / threads), to = (int)((long)pats.Length * (id + 1) / threads);
                var page = new long[64];
                long s = 0;
                gate.Wait();
                for (int i = from; i < to; i++) s += op(tree, pats[i], page);
                sums[id] = s;
                done.Signal();
            }) { IsBackground = true };
            ths[t].Start();
        }
        double t0 = Util.Now();
        gate.Set();
        done.Wait();
        double s2 = Util.Now() - t0;
        foreach (var th in ths) th.Join();
        checksum = sums.Sum();
        return s2;
    }

    private static void Allocation(EsaSuffixTree tree, char[][] p20, char[][] p8, string tag)
    {
        var page = new long[64];
        string[] s20 = p20.Take(20_000).Select(c => new string(c)).ToArray();
        long A(Action a) { long b0 = GC.GetAllocatedBytesForCurrentThread(); a(); return GC.GetAllocatedBytesForCurrentThread() - b0; }
        for (int w = 0; w < 2; w++) { foreach (var p in p20.Take(10_000)) tree.LongCount(p); }
        var rows = new (string, Func<long>)[]
        {
            ("LongCount(ReadOnlySpan<char>)", () => A(() => { foreach (var p in p20) tree.LongCount(p); })),
            ("Locate(ReadOnlySpan<char>, skip, Span<long>)", () => A(() => { foreach (var p in p8) tree.Locate(p, 0, page); })),
            ("TryFind(ReadOnlySpan<char>)", () => A(() => { foreach (var p in p20) tree.TryFind(p, out _); })),
            ("CountOccurrences(string)", () => A(() => { foreach (var s in s20) tree.CountOccurrences(s); })),
        };
        foreach (var (name, f) in rows)
        {
            var v = new List<double>();
            long calls = name.StartsWith("CountOcc") ? s20.Length : p20.Length;
            for (int i = 0; i < 5; i++) v.Add(f() / (double)calls);
            Out.Row("M17-" + tag, $"{name} bytes per call", Util.Median(v), "B", Util.Range(v) + $" median of 5 over {calls} calls");
        }
    }
}
