using System.Diagnostics;
using System.Text;
using SuffixTree.Esa;

sealed class Sampler : IDisposable
{
    public long Peak; private readonly Thread _t; private volatile bool _stop; public long Base;
    public Sampler() { Base = RssAnon0(); Peak = Base; _t = new Thread(() => { while (!_stop) { long v = RssAnon0(); if (v > Peak) Peak = v; Thread.Sleep(5); } }) { IsBackground = true }; _t.Start(); }
    static long RssAnon0() { foreach (string l in File.ReadLines("/proc/self/status")) if (l.StartsWith("RssAnon:")) return long.Parse(l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1]) * 1024; return -1; }
    public void Dispose() { _stop = true; _t.Join(); }
}
static class P
{
    static ulong S;
    static ulong Next() { ulong z = (S += 0x9E3779B97F4A7C15UL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL; return z ^ (z >> 31); }
    static int Main(string[] a)
    {
        var dna = StrandAlphabet.Dna;
        switch (a[0])
        {
            case "gen": // gen <fasta> <n> <r> <seed>
            {
                long n = long.Parse(a[2]), r = long.Parse(a[3]); S = ulong.Parse(a[4]);
                const string L = "ACGT";
                var fam = new char[1 << 16]; for (int i = 0; i < fam.Length; i++) fam[i] = L[(int)(Next() & 3)];
                using var w = new StreamWriter(a[1], false, new UTF8Encoding(false), 1 << 20);
                long per = n / r, rem = n - per * r; var line = new char[80];
                for (long d = 0; d < r; d++)
                {
                    long len = per + (d == r - 1 ? rem : 0);
                    w.Write(">d"); w.Write(d); w.Write('\n');
                    long pos = 0; int fill = 0; bool fromFam = false; int famAt = 0; int run = 0;
                    while (pos < len)
                    {
                        if (run == 0) { fromFam = (Next() % 10) < 3; famAt = (int)(Next() % (ulong)(fam.Length - 4096)); run = 1000 + (int)(Next() % 3000); }
                        char c = fromFam ? ((Next() % 100) == 0 ? L[(int)(Next() & 3)] : fam[famAt++]) : L[(int)(Next() & 3)];
                        run--; line[fill++] = c; pos++;
                        if (fill == 80) { w.Write(line, 0, 80); w.Write('\n'); fill = 0; }
                    }
                    if (fill > 0) { w.Write(line, 0, fill); w.Write('\n'); }
                }
                return 0;
            }
            case "build": // build <fasta> <target> [array] [count] [bits]
            {
                var o = new EsaBuildOptions { Threads = 4, Fsync = false, IncludeDocArray = a.Contains("array"), IncludeDocCount = a.Contains("count"), IncludeDocBits = a.Contains("bits") };
                if (File.Exists(a[2])) File.Delete(a[2]);
                var sw = Stopwatch.StartNew(); using var sm = new Sampler();
                EsaIndexBuilder.Build(IIndexInput.FromFasta(a[1], new FastaOptions { Separator = '#' }), a[2], o);
                Console.WriteLine($"build {Path.GetFileName(a[2])} {sw.Elapsed.TotalSeconds:F1} s  peakAnon-base {(sm.Peak - sm.Base) / 1e6:F1} MB (base {sm.Base / 1e6:F1})");
                return 0;
            }
            case "add": // add <container> array|count|bits [n]
            {
                long n = a.Length > 3 ? long.Parse(a[3]) : 0;
                using var sm = new Sampler(); var sw = Stopwatch.StartNew();
                long bytes = a[2] switch { "array" => EsaDerivedSections.AddDocArraySection(a[1], fsync: false), "count" => EsaDerivedSections.AddDocCountSection(a[1], fsync: false), _ => EsaDerivedSections.AddDocBitsSection(a[1], fsync: false) };
                double s = sw.Elapsed.TotalSeconds;
                Console.WriteLine($"add {a[2]} {Path.GetFileName(a[1])} {s:F2} s  {(n > 0 ? s * 1e9 / n : 0):F1} ns/symbol  wrote {bytes} B  peakAnon-base {(sm.Peak - sm.Base) / 1e6:F1} MB");
                return 0;
            }
            case "pats": // pats <fasta> <container> <out> : patterns cut from the text, bucketed by occurrence count
            {
                var sb = new StringBuilder(); using var rd = new StreamReader(a[1]); string? ln; int need = 40_000_000;
                while ((ln = rd.ReadLine()) != null && sb.Length < need) if (!ln.StartsWith('>')) sb.Append(ln);
                string text = sb.ToString();
                using var tree = EsaSuffixTreeFactory.Open(a[2], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var ci = CollectionIndex.Open(tree);
                long[] targets = [10, 1000, 100_000, 10_000_000];
                var found = targets.ToDictionary(t => t, _ => new List<(string, long)>());
                S = 12345;
                for (int tries = 0; tries < 400_000 && found.Values.Any(l => l.Count < 25); tries++)
                {
                    int k = 2 + (int)(Next() % 24); int p = (int)(Next() % (ulong)(text.Length - k)); string pat = text.Substring(p, k);
                    long c = ci.LongCount(pat, StrandMode.Forward, dna);
                    foreach (long t in targets) if (c >= t / 3 && c <= t * 3 && found[t].Count < 25 && !found[t].Any(x => x.Item1 == pat)) found[t].Add((pat, c));
                }
                using var w = new StreamWriter(a[3]);
                foreach (var t in targets) foreach (var (pat, c) in found[t]) w.WriteLine($"{t}\t{pat}\t{c}");
                Console.WriteLine(string.Join(" ", targets.Select(t => $"{t}:{found[t].Count}")));
                return 0;
            }
            case "list": // list <containerWith> <containerWithout> <pats> <rounds>
            {
                int rounds = int.Parse(a[4]);
                var pats = File.ReadLines(a[3]).Select(l => l.Split('\t')).GroupBy(x => long.Parse(x[0])).ToDictionary(g => g.Key, g => g.Select(x => (x[1], long.Parse(x[2]))).ToArray());
                using var tA = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                using var tB = EsaSuffixTreeFactory.Open(a[2], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var A = CollectionIndex.Open(tA); var B = CollectionIndex.Open(tB);
                Console.WriteLine($"A sections {A.Sections}  B sections {B.Sections}  r={A.Documents.Count}");
                var buf = new long[A.Documents.Count + 4];
                using var sm = new Sampler();
                foreach (var kv in pats.OrderBy(k => k.Key))
                {
                    var set = kv.Value; long occ = set.Sum(x => x.Item2);
                    double[] ta = new double[rounds], tb = new double[rounds], tn = new double[rounds];
                    for (int w = 0; w < 2; w++) foreach (var (p, _) in set) { A.ListDocuments(p, StrandMode.Forward, dna, 0, buf); B.ListDocuments(p, StrandMode.Forward, dna, 0, buf); }
                    for (int rd = 0; rd < rounds; rd++)
                    {
                        long t0 = Stopwatch.GetTimestamp(); foreach (var (p, _) in set) A.ListDocuments(p, StrandMode.Forward, dna, 0, buf); long t1 = Stopwatch.GetTimestamp();
                        foreach (var (p, _) in set) B.ListDocuments(p, StrandMode.Forward, dna, 0, buf); long t2 = Stopwatch.GetTimestamp();
                        foreach (var (p, _) in set) A.ListDocuments(p, StrandMode.Forward, dna, 0, buf); long t3 = Stopwatch.GetTimestamp();
                        ta[rd] = (t1 - t0) * 1e9 / Stopwatch.Frequency / occ; tb[rd] = (t2 - t1) * 1e9 / Stopwatch.Frequency / occ; tn[rd] = (t3 - t2) * 1e9 / Stopwatch.Frequency / occ;
                    }
                    Array.Sort(ta); Array.Sort(tb); Array.Sort(tn);
                    Console.WriteLine($"occ~{kv.Key,9}  patterns {set.Length}  occurrences {occ}  with-section {ta[rounds / 2]:F1} ns/occ (min {ta[0]:F1} max {ta[^1]:F1})  without {tb[rounds / 2]:F1}  null(A again) {tn[rounds / 2]:F1}  ratio A/B {ta[rounds / 2] / tb[rounds / 2]:F3}");
                }
                Console.WriteLine($"read peakAnon-base {(sm.Peak - sm.Base) / 1e6:F1} MB");
                return 0;
            }
            case "docof": // docof <containerWith> <containerWithout> <rounds>
            {
                int rounds = int.Parse(a[3]);
                using var tA = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                using var tB = EsaSuffixTreeFactory.Open(a[2], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var mA = DocumentMap.Of(tA)!; var mB = DocumentMap.Of(tB)!;
                Console.WriteLine($"A HasDocBits {mA.HasDocBits}  B {mB.HasDocBits}  n={mA.TextLength} r={mA.Count}");
                S = 99; const int M = 1 << 20; var pos = new long[M]; for (int i = 0; i < M; i++) pos[i] = (long)(Next() % (ulong)mA.TextLength);
                double[] ta = new double[rounds], tb = new double[rounds], tn = new double[rounds]; long sink = 0;
                for (int w = 0; w < 2; w++) for (int i = 0; i < M; i++) { sink += mA.DocumentOf(pos[i]); sink += mB.DocumentOf(pos[i]); }
                using var sm = new Sampler();
                for (int rd = 0; rd < rounds; rd++)
                {
                    long t0 = Stopwatch.GetTimestamp(); for (int i = 0; i < M; i++) sink += mA.DocumentOf(pos[i]); long t1 = Stopwatch.GetTimestamp();
                    for (int i = 0; i < M; i++) sink += mB.DocumentOf(pos[i]); long t2 = Stopwatch.GetTimestamp();
                    for (int i = 0; i < M; i++) sink += mA.DocumentOf(pos[i]); long t3 = Stopwatch.GetTimestamp();
                    ta[rd] = (t1 - t0) * 1e9 / Stopwatch.Frequency / M; tb[rd] = (t2 - t1) * 1e9 / Stopwatch.Frequency / M; tn[rd] = (t3 - t2) * 1e9 / Stopwatch.Frequency / M;
                }
                Array.Sort(ta); Array.Sort(tb); Array.Sort(tn);
                Console.WriteLine($"DocumentOf  bits {ta[rounds / 2]:F1} ns (min {ta[0]:F1} max {ta[^1]:F1})  binary search {tb[rounds / 2]:F1} ns  null(A again) {tn[rounds / 2]:F1}  ratio {ta[rounds / 2] / tb[rounds / 2]:F3}  [{sink & 1}]  peakAnon-base {(sm.Peak - sm.Base) / 1e6:F1} MB");
                return 0;
            }
            case "count": // count <container> <pats>  (cold/warm single calls of CountDocuments of patterns with >= 1000 occurrences)
            {
                var pats = File.ReadLines(a[2]).Select(l => l.Split('\t')).Where(x => long.Parse(x[0]) >= 1000).Select(x => x[1]).Take(60).ToArray();
                using var tree = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var ci = CollectionIndex.Open(tree);
                var cold = new double[pats.Length]; var warm = new double[pats.Length]; long sink = 0;
                for (int i = 0; i < pats.Length; i++) { long t0 = Stopwatch.GetTimestamp(); sink += ci.CountDocuments(pats[i], StrandMode.Forward, dna); cold[i] = (Stopwatch.GetTimestamp() - t0) * 1e6 / Stopwatch.Frequency; }
                for (int i = 0; i < pats.Length; i++) { long t0 = Stopwatch.GetTimestamp(); for (int k = 0; k < 200; k++) sink += ci.CountDocuments(pats[i], StrandMode.Forward, dna); warm[i] = (Stopwatch.GetTimestamp() - t0) * 1e6 / Stopwatch.Frequency / 200; }
                Array.Sort(cold); Array.Sort(warm);
                Console.WriteLine($"CountDocuments sections {ci.Sections}: first call per pattern (cold pages if dropped): median {cold[cold.Length / 2]:F1} us (min {cold[0]:F1} max {cold[^1]:F1}); warm median {warm[warm.Length / 2]:F2} us  [{sink & 1}]");
                return 0;
            }
            case "alloc": // alloc <container> <pats>
            {
                var pats = File.ReadLines(a[2]).Select(l => l.Split('\t')).Where(x => long.Parse(x[0]) is >= 1000 and <= 100000).Select(x => x[1]).Take(10).ToArray();
                using var tree = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var ci = CollectionIndex.Open(tree); var map = ci.Documents; var buf = new long[ci.Documents.Count + 4]; long sink = 0;
                foreach (string p in pats) { sink += ci.ListDocuments(p, StrandMode.Forward, dna, 0, buf); sink += ci.CountDocuments(p, StrandMode.Forward, dna); }
                sink += map.DocumentOf(1);
                long b0 = GC.GetAllocatedBytesForCurrentThread();
                for (int i = 0; i < 100_000; i++) sink += ci.ListDocuments(pats[i % pats.Length], StrandMode.Forward, dna, 0, buf);
                long b1 = GC.GetAllocatedBytesForCurrentThread();
                for (int i = 0; i < 100_000; i++) sink += ci.CountDocuments(pats[i % pats.Length], StrandMode.Forward, dna);
                long b2 = GC.GetAllocatedBytesForCurrentThread();
                for (int i = 0; i < 100_000; i++) sink += map.DocumentOf((i * 7919L) % map.TextLength);
                long b3 = GC.GetAllocatedBytesForCurrentThread();
                Console.WriteLine($"alloc per 10^5 calls: ListDocuments {b1 - b0} B, CountDocuments {b2 - b1} B, DocumentOf {b3 - b2} B  sections {ci.Sections} [{sink & 1}]");
                return 0;
            }
            case "ab": // ab <with> <without> <pats>: A/B equality of every read at scale
            {
                using var tA = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                using var tB = EsaSuffixTreeFactory.Open(a[2], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var A = CollectionIndex.Open(tA); var B = CollectionIndex.Open(tB);
                var bufA = new long[A.Documents.Count + 4]; var bufB = new long[A.Documents.Count + 4];
                long bad = 0, n = 0, refusedB = 0;
                foreach (var l in File.ReadLines(a[3]))
                {
                    string p = l.Split('\t')[1];
                    foreach (var mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
                    {
                        long ca = A.CountDocuments(p, mode, dna), cb;
                        try { cb = B.CountDocuments(p, mode, dna); } catch (NotSupportedException) { cb = ca; refusedB++; }
                        int wa = A.ListDocuments(p, mode, dna, 0, bufA), wb = B.ListDocuments(p, mode, dna, 0, bufB);
                        n++;
                        if (ca != cb || wa != wb || !bufA.AsSpan(0, wa).SequenceEqual(bufB.AsSpan(0, wb)) || ca != wa) { bad++; Console.WriteLine($"DIFF {p} mode {mode}: count {ca}/{cb} list {wa}/{wb}"); }
                        int sk = Math.Max(0, wa / 3); var pa = new long[5]; var pb = new long[5];
                        int xa = A.ListDocuments(p, mode, dna, sk, pa), xb = B.ListDocuments(p, mode, dna, sk, pb);
                        if (xa != xb || !pa.AsSpan(0, xa).SequenceEqual(pb.AsSpan(0, xb))) { bad++; Console.WriteLine($"PAGE DIFF {p} {mode}"); }
                    }
                }
                S = 7; long m = 0; var mA = A.Documents; var mB = B.Documents;
                for (int i = 0; i < 4_000_000; i++)
                {
                    long pos = (long)(Next() % (ulong)mA.TextLength);
                    long d1 = mA.DocumentOf(pos, out long o1), d2 = mB.DocumentOf(pos, out long o2); m++;
                    if (d1 != d2 || o1 != o2 || mA.DocumentOf(pos) != d2) { bad++; Console.WriteLine($"DocumentOf DIFF at {pos}: {d1}/{o1} vs {d2}/{o2}"); if (bad > 20) break; }
                }
                // every start and every end of a document
                for (long d = 0; d < mA.Count; d += Math.Max(1, mA.Count / 100000))
                {
                    long st = mA.Start(d), ln2 = mA.Length(d);
                    foreach (long pos in new[] { st - 1, st, st + ln2 - 1, st + ln2 })
                        if (pos >= 0 && pos < mA.TextLength) { if (mA.DocumentOf(pos) != mB.DocumentOf(pos)) { bad++; Console.WriteLine($"edge DocumentOf DIFF at {pos}"); } m++; }
                }
                Console.WriteLine($"ab {Path.GetFileName(a[1])} sections {A.Sections} vs {B.Sections}: {n} listing/count cases, {m} DocumentOf positions, differences {bad}; the container without sections refused the count by name {refusedB} times (its pass does not fit the budget)");
                return bad == 0 ? 0 : 1;
            }

            case "readsA": // readsA <container> <pats>: RssAnon peak above the open index of the reads through the sections, alone
            {
                var pats = File.ReadLines(a[2]).Select(l => l.Split('\t')).Select(x => (long.Parse(x[0]), x[1])).ToArray();
                using var tree = EsaSuffixTreeFactory.Open(a[1], new EsaOpenOptions { Validation = EsaValidationLevel.Header });
                var ci = CollectionIndex.Open(tree); var map = ci.Documents; var buf = new long[Math.Min(map.Count, 8_388_608) + 4];
                GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect();
                long sink = 0; using var sm = new Sampler();
                foreach (var (_, p) in pats) { sink += ci.ListDocuments(p, StrandMode.Both, dna, 0, buf); sink += ci.CountDocuments(p, StrandMode.Both, dna); }
                S = 5; for (int i = 0; i < 2_000_000; i++) sink += map.DocumentOf((long)(Next() % (ulong)map.TextLength));
                Console.WriteLine($"readsA {Path.GetFileName(a[1])} sections {ci.Sections} r={map.Count}: peak RssAnon above the open index {(sm.Peak - sm.Base) / 1e6:F1} MB (the output buffer of {buf.Length * 8 / 1e6:F1} MB is the caller's and is counted) [{sink & 1}]");
                return 0;
            }
            case "cal": // calibration: fixed workloads
            {
                var best = new double[3];
                for (int k = 0; k < 3; k++) { var sw = Stopwatch.StartNew(); ulong x = 1; for (long i = 0; i < 1_500_000_000L; i++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; } best[k] = sw.Elapsed.TotalSeconds + (x == 0 ? 1 : 0); }
                var big = new int[1 << 24]; for (int i = 0; i < big.Length; i++) big[i] = (int)((i * 2654435761L + 12345) & ((1 << 24) - 1));
                var sw2 = Stopwatch.StartNew(); int p = 0; for (int i = 0; i < 40_000_000; i++) p = big[p];
                Console.WriteLine($"cal xorshift 1.5e9: {string.Join(" ", best.Select(b => b.ToString("F2")))} s; chase 64MB x4e7: {sw2.Elapsed.TotalSeconds:F2} s [{p & 1}]");
                return 0;
            }
        }
        return 2;
    }
}
