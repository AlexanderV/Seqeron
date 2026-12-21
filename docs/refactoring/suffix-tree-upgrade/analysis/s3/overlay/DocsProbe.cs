#pragma warning disable
#nullable disable
// ST-S3 work package S3-0, rows M8 - M12 (pre-registered in PROGRESS-S3.md): what a collection of documents costs in an enhanced suffix array.
//
// A collection is made from a DNA text by cutting it at r - 1 random points (seeded) and joining the records with ONE separator letter ('#'); the record starts are kept
// in a table. Everything is measured over the in-memory index of that text (the arrays are the same ones that a container maps).
//   M8   the document array DA[rank] = the document of SA[rank], bit packed at ceil(log2 r) bits: its size and its build time from the suffix array.
//   M9   position -> document: binary search over the starts against a rank bitvector (one bit per position, a cumulative count per 512 bits).
//   M10  document listing for an interval of the suffix array: the slice of SA and the starts, against a scan of DA (ns per occurrence, interval sizes 10 .. 10^7).
//   M11  document counting: Hui's colour counting over the lcp-interval tree, one count per interval stored at its first l-index (bit packed at ceil(log2 (r + 1)) bits):
//        build time, size, and the check of the stored count against listing on sampled patterns.
//   M12  (a) wrong counts of a text WITHOUT a separator (patterns of single records, random strings, windows over a border); (b) the build time of the text with the separator
//        letter (5 letters, 3 bits per symbol) against the same text without it (4 letters, 2 bits).
//
// commands:  docs --text dna_10m.txt --r 24,1000,100000 --what da,docof,list,dc
//            docs --text dna_10m.txt --what build,cross        (M12 a, b; --r 1000 --reps 3)
//            docs --text prot_1m.txt --what cross --r 50000     (the 20-letter text, string path)
using System.Numerics;

namespace SuffixTree.Esa.S3Probe;

internal static class DocsProbe
{
    private const byte Sep = (byte)'#';
    private static int _alpha = 4; // the size of the alphabet without the separator: the base of the logarithm that picks a pattern length for a wanted interval size

    internal static int Run(Opts o)
    {
        string file = o.Str("text");
        var what = o.Str("what", "da,docof,list,dc").Split(',');
        var rs = o.Str("r", "1000").Split(',').Select(int.Parse).ToArray();
        int reps = o.Int("reps", 3);
        byte[] text = Util.LoadText(Util.DataFile(file));
        string tag = text.Length >= 50_000_000 ? "1e8" : text.Length >= 5_000_000 ? "1e7" : "1e6";
        Out.Hdr($"text {file}: {text.Length} symbols; r = {string.Join(',', rs)}; what = {string.Join(',', what)}");
        if (what.Contains("cross")) foreach (int r in rs) Cross(text, file, r, tag, o);
        if (what.Contains("build")) BuildCost(text, rs[0], tag, reps);
        foreach (int r in rs)
        {
            if (!what.Any(w => w is "da" or "docof" or "list" or "dc")) break;
            Out.Hdr($"---- r = {r}");
            var (sep, starts) = MakeCollection(text, r, 100 + r);
            double t0 = Util.Now();
            int letters = sep.Distinct().Count();
            _alpha = Math.Max(2, letters - 1);
            using EsaSuffixTree tree = letters <= PackedDnaText.MaxLetters ? Util.BuildIndex(sep) : EsaSuffixTreeFactory.CreateEsa(new string(sep.Select(b => (char)b).ToArray()));
            Out.Hdr($"index of {sep.Length} symbols ({letters} letters) built in {Util.Now() - t0:F1} s; RssAnon {Util.RssAnonMb():F0} MB");
            EsaIndex index = tree.Index;
            int[] sa = index.Sa.Array;
            int w = Math.Max(1, 32 - BitOperations.LeadingZeroCount((uint)(r - 1)));
            ulong[] da = null;
            string row = $"-{tag}-r{r}";
            if (what.Contains("da") || what.Contains("list") || what.Contains("dc")) da = BuildDa(sa, starts, w, row, reps);
            if (what.Contains("docof")) DocOf(sa.Length, starts, row);
            if (what.Contains("list")) ListDocs(tree, sa, starts, da, w, r, row, reps);
            if (what.Contains("dc")) DocCount(tree, index, sa, starts, da, w, r, row, reps);
        }
        return 0;
    }

    // ------------------------------------------------------------------------------------------------ the collection

    internal static (byte[] Text, int[] Starts) MakeCollection(byte[] text, int r, int seed)
    {
        var rng = new Random(seed);
        var cuts = new SortedSet<int>();
        while (cuts.Count < r - 1) cuts.Add(rng.Next(1, text.Length));
        var sep = new byte[text.Length + r - 1];
        var starts = new int[r];
        int from = 0, at = 0, k = 0;
        foreach (int cut in cuts.Append(text.Length))
        {
            starts[k] = at;
            Buffer.BlockCopy(text, from, sep, at, cut - from);
            at += cut - from;
            from = cut;
            k++;
            if (k < r) sep[at++] = Sep;
        }
        return (sep, starts);
    }

    /// <summary>The document of a position: the number of starts at or before it, minus one (a separator belongs to the record that it ends).</summary>
    private static int DocOf(int[] starts, int pos)
    {
        int lo = 0, hi = starts.Length; // first start greater than pos
        while (lo < hi) { int mid = (lo + hi) >>> 1; if (starts[mid] <= pos) lo = mid + 1; else hi = mid; }
        return lo - 1;
    }

    // ------------------------------------------------------------------------------------------------ M8

    private static void Put(ulong[] a, long i, int w, int v)
    {
        long bit = i * w; int word = (int)(bit >> 6), sh = (int)(bit & 63);
        a[word] |= (ulong)(uint)v << sh;
        if (sh + w > 64) a[word + 1] |= (ulong)(uint)v >> (64 - sh);
    }

    private static int Get(ulong[] a, long i, int w)
    {
        long bit = i * w; int word = (int)(bit >> 6), sh = (int)(bit & 63);
        ulong v = a[word] >> sh;
        if (sh + w > 64) v |= a[word + 1] << (64 - sh);
        return (int)(v & ((1UL << w) - 1));
    }

    private static ulong[] BuildDa(int[] sa, int[] starts, int w, string row, int reps)
    {
        int n1 = sa.Length; // n + 1 ranks; rank 0 is the empty suffix
        ulong[] da = null;
        var times = new List<double>();
        double rss0 = Util.RssAnonMb();
        for (int rep = 0; rep < reps; rep++)
        {
            da = new ulong[((long)n1 * w + 63) / 64 + 1];
            double t = Util.Seconds(() =>
            {
                for (int i = 1; i < n1; i++) Put(da, i, w, DocOf(starts, sa[i]));
            });
            times.Add(t / (n1 - 1) * 1e9);
        }
        // check: 1,000,000 sampled ranks against the definition
        var rng = new Random(77);
        long bad = 0;
        for (int k = 0; k < 1_000_000; k++) { int i = rng.Next(1, n1); if (Get(da, i, w) != DocOf(starts, sa[i])) bad++; }
        Out.Row("M8" + row, "DA bits per symbol", w, "bits", "ceil(log2 r)");
        Out.Row("M8" + row, "DA bytes", da.Length * 8L, "bytes", $"{da.Length * 8.0 / n1:F3} B/symbol");
        Out.Row("M8" + row, "DA build ns/symbol", Util.Median(times), "ns", Util.Range(times) + $" reps {reps}");
        Out.Row("M8" + row, "DA build seconds", Util.Median(times) * (n1 - 1) / 1e9, "s");
        Out.Row("M8" + row, "sampled ranks that differ", bad, "count", "1,000,000 sampled");
        Out.Row("M8" + row, "RssAnon added by the pass", Util.RssAnonMb() - rss0, "MB", "the array itself is the output");
        return da;
    }

    // ------------------------------------------------------------------------------------------------ M9

    private static void DocOf(int n1, int[] starts, string row)
    {
        int count = 10_000_000;
        var rng = new Random(88);
        var pos = new int[count];
        for (int i = 0; i < count; i++) pos[i] = rng.Next(0, n1 - 1);
        var bits = new ulong[(n1 + 63) / 64 + 8];
        foreach (int s in starts) bits[s >> 6] |= 1UL << (s & 63);
        var cum = new uint[(bits.Length >> 3) + 1];
        uint acc = 0;
        for (int b = 0; b < bits.Length; b++) { if ((b & 7) == 0) cum[b >> 3] = acc; acc += (uint)BitOperations.PopCount(bits[b]); }
        long RankDoc(int p)
        {
            int word = p >> 6; int blockStart = word & ~7;
            long r = cum[word >> 3];
            for (int b = blockStart; b < word; b++) r += BitOperations.PopCount(bits[b]);
            r += BitOperations.PopCount(bits[word] & (ulong.MaxValue >> (63 - (p & 63))));
            return r - 1;
        }
        var tb = new List<double>(); var tr = new List<double>();
        long sb = 0, sr = 0;
        for (int round = -1; round < 5; round++)
        {
            double a = Util.Seconds(() => { long s = 0; for (int i = 0; i < count; i++) s += DocOf(starts, pos[i]); sb = s; });
            double b = Util.Seconds(() => { long s = 0; for (int i = 0; i < count; i++) s += RankDoc(pos[i]); sr = s; });
            if (round >= 0) { tb.Add(a / count * 1e9); tr.Add(b / count * 1e9); }
        }
        Out.Row("M9" + row, "binary search on the starts ns/lookup", Util.Median(tb), "ns", Util.Range(tb) + " 10^7 random positions, 5 repeats");
        Out.Row("M9" + row, "rank bitvector ns/lookup", Util.Median(tr), "ns", Util.Range(tr));
        Out.Row("M9" + row, "binary search / bitvector", Util.Median(tb) / Util.Median(tr), "ratio");
        Out.Row("M9" + row, "bitvector bytes per symbol", (bits.Length * 8.0 + cum.Length * 4.0) / n1, "B/symbol");
        Out.Row("M9" + row, "starts bytes", starts.Length * 4L, "bytes");
        Out.Row("M9" + row, "checksums equal", sb == sr ? 1 : 0, "bool", $"{sb} / {sr}");
    }

    // ------------------------------------------------------------------------------------------------ M10

    private static List<(int Lo, int Hi)> Intervals(EsaSuffixTree tree, byte[] sepText, int target, int how, int seed)
    {
        // patterns cut from the text; the length is chosen so that the expected size is the target; intervals whose size is within a factor of 2
        var rng = new Random(seed);
        var res = new List<(int, int)>();
        int n = sepText.Length;
        int k = Math.Max(1, (int)Math.Round(Math.Log(n / (double)target, _alpha)));
        int tries = 0;
        while (res.Count < how && tries++ < 4000)
        {
            int kk = Math.Max(1, k + rng.Next(-1, 2));
            int at = rng.Next(0, n - kk);
            var pat = new char[kk];
            bool ok = true;
            for (int i = 0; i < kk; i++) { pat[i] = (char)sepText[at + i]; if (pat[i] == '#') ok = false; }
            if (!ok) continue;
            if (!tree.TryFind(pat, out var locus)) continue;
            long cnt = locus.Hi - locus.Lo + 1;
            if (cnt >= target / 2 && cnt <= target * 2L) res.Add(((int)locus.Lo, (int)locus.Hi));
        }
        return res;
    }

    private static void ListDocs(EsaSuffixTree tree, int[] sa, int[] starts, ulong[] da, int w, int r, string row, int reps)
    {
        // rebuild the text from the index (the same bytes that were indexed)
        var sepText = new byte[sa.Length - 1];
        for (int i = 0; i < sepText.Length; i++) sepText[i] = (byte)tree.Text[i];
        var stamp = new int[r];
        int epoch = 0;
        foreach (int target in new[] { 10, 1000, 100_000, 10_000_000 })
        {
            if (target > sepText.Length / 6) continue;
            var ivs = Intervals(tree, sepText, target, 20, 5 + target);
            if (ivs.Count == 0) { Out.Row("M10" + row, $"size ~{target}", "no pattern found", "-"); continue; }
            long occ = ivs.Sum(v => (long)(v.Hi - v.Lo + 1));
            var t1 = new List<double>(); var t2 = new List<double>();
            long d1 = 0, d2 = 0;
            for (int round = -1; round < reps + 2; round++)
            {
                double a = Util.Seconds(() =>
                {
                    long dist = 0;
                    foreach (var (lo, hi) in ivs)
                    {
                        epoch++;
                        for (int i = lo; i <= hi; i++) { int d = DocOf(starts, sa[i]); if (stamp[d] != epoch) { stamp[d] = epoch; dist++; } }
                    }
                    d1 = dist;
                });
                double b = Util.Seconds(() =>
                {
                    long dist = 0;
                    foreach (var (lo, hi) in ivs)
                    {
                        epoch++;
                        for (int i = lo; i <= hi; i++) { int d = Get(da, i, w); if (stamp[d] != epoch) { stamp[d] = epoch; dist++; } }
                    }
                    d2 = dist;
                });
                if (round >= 0) { t1.Add(a / occ * 1e9); t2.Add(b / occ * 1e9); }
            }
            Out.Row("M10" + row, $"size ~{target} intervals {ivs.Count} occurrences {occ}: slice+starts ns/occurrence", Util.Median(t1), "ns", Util.Range(t1));
            Out.Row("M10" + row, $"size ~{target}: DA scan ns/occurrence", Util.Median(t2), "ns", Util.Range(t2));
            Out.Row("M10" + row, $"size ~{target}: slice+starts / DA scan", Util.Median(t1) / Util.Median(t2), "ratio", $"distinct documents equal: {d1 == d2}");
        }
    }

    // ------------------------------------------------------------------------------------------------ M11

    private static void DocCount(EsaSuffixTree tree, EsaIndex index, int[] sa, int[] starts, ulong[] da, int w, int r, string row, int reps)
    {
        int n = sa.Length - 1;
        CompactLcp lcp = index.Lcp;
        int wc = Math.Max(1, 32 - BitOperations.LeadingZeroCount((uint)r));
        var dc = new ulong[((long)(n + 1) * wc + 63) / 64 + 1];
        var times = new List<double>();
        double rss0 = Util.RssAnonMb();
        int peakDepth = 0;
        for (int rep = 0; rep < Math.Min(reps, 2); rep++)
        {
            Array.Clear(dc);
            var last = new int[r]; Array.Fill(last, -1);
            int cap = 64;
            var stLcp = new int[cap]; var stLb = new int[cap]; var stDup = new int[cap]; var stFirst = new int[cap];
            int top = 0; stLcp[0] = 0; stLb[0] = 0; stDup[0] = 0; stFirst[0] = 0;
            double t = Util.Seconds(() =>
            {
                for (int i = 1; i <= n + 1; i++)
                {
                    int cur = i <= n ? lcp[i] : -1;
                    int lb = i - 1, carry = 0;
                    while (cur < stLcp[top])
                    {
                        int leaves = (i - 1) - Math.Max(stLb[top], 1) + 1;
                        int count = leaves - stDup[top];
                        if (top > 0 || cur < 0) Put(dc, stFirst[top], wc, count);
                        lb = stLb[top];
                        int dup = stDup[top];
                        top--;
                        if (top >= 0 && cur <= stLcp[top]) { stDup[top] += dup; carry = 0; }
                        else carry = dup;
                        if (top < 0) break;
                    }
                    if (i > n) break;
                    if (cur > stLcp[top])
                    {
                        top++;
                        if (top == stLcp.Length) { cap *= 2; Array.Resize(ref stLcp, cap); Array.Resize(ref stLb, cap); Array.Resize(ref stDup, cap); Array.Resize(ref stFirst, cap); }
                        stLcp[top] = cur; stLb[top] = lb; stDup[top] = carry; stFirst[top] = i;
                        if (top > peakDepth) peakDepth = top;
                    }
                    // the leaf of rank i
                    int doc = Get(da, i, w);
                    int p = last[doc];
                    if (p >= 0)
                    {
                        int lo = 0, hi = top; // deepest frame with lb <= p
                        while (lo < hi) { int mid = (lo + hi + 1) >> 1; if (stLb[mid] <= p) lo = mid; else hi = mid - 1; }
                        stDup[lo]++;
                    }
                    last[doc] = i;
                }
            });
            times.Add(t);
        }
        Out.Row("M11" + row, "colour counting build seconds", Util.Median(times), "s", Util.Range(times) + $" reps {times.Count}");
        Out.Row("M11" + row, "colour counting ns/symbol", Util.Median(times) / n * 1e9, "ns");
        Out.Row("M11" + row, "count bits per rank (dense, at the first l-index)", wc, "bits", "ceil(log2 (r + 1))");
        Out.Row("M11" + row, "dense array bytes", dc.Length * 8L, "bytes", $"{dc.Length * 8.0 / n:F3} B/symbol; sparse over internal nodes only: about 0.62 x that plus a rank directory");
        Out.Row("M11" + row, "stack peak frames", peakDepth, "count");
        Out.Row("M11" + row, "RssAnon added beyond the arrays (stack, last[r])", Util.RssAnonMb() - rss0 - dc.Length * 8e-6, "MB", "approximate: includes the DA of M8 when it was built in this process");
        // check against listing on sampled patterns, and the cost of a query
        var sepText = new byte[n];
        for (int i = 0; i < n; i++) sepText[i] = (byte)tree.Text[i];
        EsaNavigator nav = index.CreateNavigator();
        var rng = new Random(99);
        int checkedCount = 0, wrong = 0;
        var stamp = new int[r]; int epoch = 0;
        var tList = new List<double>(); var tStored = new List<double>();
        foreach (int target in new[] { 10, 1000, 100_000 })
        {
            if (target > n / 6) continue;
            var items = new List<(int First, int Lo, int Hi)>();
            int tries = 0;
            while (items.Count < 40 && tries++ < 20000)
            {
                int k = Math.Max(1, (int)Math.Round(Math.Log(n / (double)target, _alpha))) + rng.Next(-1, 2);
                int at = rng.Next(0, n - Math.Max(1, k));
                var pat = new char[Math.Max(1, k)]; bool ok = true;
                for (int i = 0; i < pat.Length; i++) { pat[i] = (char)sepText[at + i]; if (pat[i] == '#') ok = false; }
                if (!ok) continue;
                if (!tree.TryFind(pat, out var locus)) continue;
                long cnt = locus.Hi - locus.Lo + 1;
                if (cnt < target / 2 || cnt > target * 2L) continue;
                // the node of the pattern: descent with the production navigator (the lowest explicit node at or below the locus)
                EsaNode node = nav.Root; int len = 0; EsaNode lastNode = nav.Root;
                bool good = true;
                while (len < pat.Length)
                {
                    if (!nav.TryGetChild(node, pat[len], out EsaNode child)) { good = false; break; }
                    int el = nav.LengthOf(child); int kq = 1; len++;
                    while (kq < el && len < pat.Length && nav.GetEdgeSymbol(child, kq) == pat[len]) { kq++; len++; }
                    lastNode = child; node = child;
                    if (kq < el && len < pat.Length) { good = false; break; }
                    if (len >= pat.Length) break;
                }
                if (!good) continue;
                int first = lastNode.Lb == lastNode.Rb ? -1 : index.Child.FirstLIndex(lastNode.Lb, lastNode.Rb, lastNode.LastChild);
                items.Add((first, lastNode.Lb, lastNode.Rb));
            }
            if (items.Count == 0) continue;
            // the check against listing, and the two costs in batch loops (one timer pair around the loop, not around each query)
            foreach (var (first, lo, hi) in items)
            {
                int stored = first < 0 ? 1 : Get(dc, first, wc);
                epoch++; int dist = 0;
                for (int i = lo; i <= hi; i++) { int d = Get(da, i, w); if (stamp[d] != epoch) { stamp[d] = epoch; dist++; } }
                checkedCount++;
                if (dist != stored) wrong++;
            }
            var tl = new List<double>(); var ts = new List<double>();
            long guard = 0;
            for (int round = -1; round < 5; round++)
            {
                double a = Util.Seconds(() =>
                {
                    foreach (var (first, lo, hi) in items)
                    {
                        epoch++; int dist = 0;
                        for (int i = lo; i <= hi; i++) { int d = Get(da, i, w); if (stamp[d] != epoch) { stamp[d] = epoch; dist++; } }
                        guard += dist;
                    }
                });
                double b = Util.Seconds(() => { for (int rep = 0; rep < 1000; rep++) foreach (var (first, lo, hi) in items) guard += first < 0 ? 1 : Get(dc, first, wc); });
                if (round >= 0) { tl.Add(a / items.Count * 1e9); ts.Add(b / (1000.0 * items.Count) * 1e9); }
            }
            Out.Row("M11" + row, $"size ~{target}: listing + mark ns/query (distinct documents of the interval from DA)", Util.Median(tl), "ns", Util.Range(tl) + $" {items.Count} patterns, mean interval {items.Average(v => v.Hi - v.Lo + 1.0):F0}, guard {guard}");
            Out.Row("M11" + row, $"size ~{target}: stored count read ns/query (hot: the same cells again and again, a cold read is one cache miss; the node of the pattern is found by the same descent for both and is not timed)", Util.Median(ts), "ns", Util.Range(ts));
        }
        Out.Row("M11" + row, "stored count != brute count (sampled patterns)", wrong, "count", $"of {checkedCount} checked");
    }

    // ------------------------------------------------------------------------------------------------ M12 (b)

    private static void BuildCost(byte[] text, int r, string tag, int reps)
    {
        var (sep, _) = MakeCollection(text, r, 5 + r);
        var tp = new List<double>(); var ts = new List<double>();
        for (int rep = -1; rep < reps; rep++)
        {
            double a = Util.Seconds(() => { using var t = Util.BuildIndex(text); });
            double b = Util.Seconds(() => { using var t = Util.BuildIndex(sep); });
            if (rep >= 0) { tp.Add(a); ts.Add(b); }
        }
        Out.Row($"M12b-{tag}", "build without separator (4 letters, 2 bits) s", Util.Median(tp), "s", Util.Range(tp) + $" reps {reps}");
        Out.Row($"M12b-{tag}", $"build with {r - 1} separators (5 letters, 3 bits) s", Util.Median(ts), "s", Util.Range(ts));
        Out.Row($"M12b-{tag}", "with / without", Util.Median(ts) / Util.Median(tp), "ratio", "rule: <= 1.05");
        Out.Row($"M12b-{tag}", "packed text bytes per symbol", "0.25 / 0.375", "B/symbol", "2 bits against 3 bits (arithmetic of the TEXT section rule)");
    }

    // ------------------------------------------------------------------------------------------------ M12 (a)

    private static void Cross(byte[] text, string file, int r, string tag, Opts o)
    {
        var rng = new Random(123);
        var cuts = new SortedSet<int>();
        while (cuts.Count < r - 1) cuts.Add(rng.Next(1, text.Length));
        var bounds = cuts.ToArray(); // a record boundary lies BEFORE position bounds[i]
        bool dna = !file.StartsWith("prot");
        using EsaSuffixTree tree = dna ? Util.BuildIndex(text) : EsaSuffixTreeFactory.CreateEsa(new string(text.Select(b => (char)b).ToArray()));
        string alpha = dna ? "ACGT" : new string(text.Select(b => (char)b).Distinct().OrderBy(c => c).ToArray());
        int perKind = o.Int("patterns", 100_000) / 3;
        bool Crosses(long p, int len)
        {
            int idx = Array.BinarySearch(bounds, (int)(p + 1)); // a boundary b with p < b < p + len
            if (idx < 0) idx = ~idx;
            return idx < bounds.Length && bounds[idx] < p + len;
        }
        var page = new long[100_000];
        foreach (int len in dna ? new[] { 4, 8, 12, 16, 20 } : new[] { 4, 6, 8, 12 })
        {
            foreach (string kind in new[] { "window in one record", "random string", "window over a border" })
            {
                int made = 0, wrong = 0, skipped = 0, zeroExact = 0;
                for (int tries = 0; made + skipped < perKind && tries < perKind * 4; tries++)
                {
                    char[] pat = new char[len];
                    if (kind == "random string") for (int i = 0; i < len; i++) pat[i] = alpha[rng.Next(alpha.Length)];
                    else
                    {
                        int p;
                        if (kind == "window over a border") { int b = bounds[rng.Next(bounds.Length)]; p = b - rng.Next(1, len); }
                        else { p = rng.Next(0, text.Length - len); if (Crosses(p, len)) continue; }
                        if (p < 0 || p + len > text.Length) continue;
                        for (int i = 0; i < len; i++) pat[i] = (char)text[p + i];
                    }
                    long count = tree.LongCount(pat);
                    if (count > page.Length) { skipped++; continue; }
                    int got = tree.Locate(pat, 0, page);
                    long exact = 0;
                    for (int i = 0; i < got; i++) if (!Crosses(page[i], len)) exact++;
                    made++;
                    if (exact != count) wrong++;
                    if (exact == 0 && count > 0) zeroExact++;
                }
                Out.Row($"M12a-{tag}-r{r}", $"length {len}, {kind}: patterns / wrong counts / of them present only across a border / skipped (count > {page.Length})", $"{made} / {wrong} / {zeroExact} / {skipped}", "count");
            }
        }
    }
}
