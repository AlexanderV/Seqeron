#pragma warning disable
#nullable disable
// ST-S3 work package S3-0, rows M1 - M5 and M7 (pre-registered in PROGRESS-S3.md): matching statistics ms[] by three algorithms and the cost of the forms of the result.
//
//   (A) suffix links: the production generic walk (the private helpers ExtendMatch, TryConsumeSymbol and FollowSuffixLinkAndRescan of SuffixTreeAlgorithms, COPIED here so that the loop
//       can write ms[]; the navigator is the production EsaNavigator, so the cost of a link, a child lookup and an edge symbol is the product's).
//   (B) a locus walk by PSI (ADR-001 section 5, candidate O4): the state is the lcp-interval of the match and its length, a suffix link of a locus is the production kernel
//       EsaNavigationPack.SuffixLink applied to a pseudo node whose depth is the match length, so no explicit node is walked and nothing is rescanned.
//   (C) repeated descent: for every start the descent from the root with the same navigator (TryGetChild and the edge symbols).
//   brute force: the definition, for the small cases.
// ms[i] is the length of the longest prefix of q[i..] that occurs in the text (Chang and Lawler), indexed by the START of the suffix of the query.
//
// commands:  ms-self  [--cases 2000 --seed 1]                                   row M1 (small)
//            ms       --text dna_10m.txt|dna_100m.txt --reps 5                    rows M1 (large), M2, M3, M4
//            forms    --text dna_10m.txt --reps 7                                row M5
//            reads    --text dna_100m.txt --reads 20000 --reps 5                 row M7
using System.Runtime.CompilerServices;
using SuffixTree;

namespace SuffixTree.Esa.S3Probe;

internal interface IMsSink { void Add(int start, int length, int lo, int hi); }

internal struct ArraySink : IMsSink
{
    internal int[] A;
    public void Add(int start, int length, int lo, int hi) => A[start] = length;
}

internal struct SumSink : IMsSink
{
    internal long Sum;
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public void Add(int start, int length, int lo, int hi) => Sum += length + (hi - lo);
}

/// <summary>The rule on ms[]: the interval (i, i + ms[i]) whose right end is larger than that of i - 1 and whose length is at least MinLen (supermaximal, M6).</summary>
internal struct SmemSink : IMsSink
{
    internal int PrevEnd, MinLen;
    internal long Count, Hits;
    public void Add(int start, int length, int lo, int hi)
    {
        int end = start + length;
        if (end > PrevEnd)
        {
            PrevEnd = end;
            if (length >= MinLen) { Count++; Hits += hi - lo + 1; }
        }
    }
}

internal sealed class IfaceSink : IMsSink
{
    internal long Sum;
    public void Add(int start, int length, int lo, int hi) => Sum += length + (hi - lo);
}

internal static class MsCore
{
    // ------------------------------------------------------------------------------------------------ (A) the production walk, copied

    internal static void WalkLinks<TNav, TSink>(ref TNav nav, ReadOnlySpan<char> q, ref TSink sink)
        where TNav : struct, ISuffixTreeNavigator<EsaNode> where TSink : struct, IMsSink
    {
        EsaNode node = nav.Root, edge = nav.NullNode;
        int offset = 0, len = 0, depth = 0;
        for (int s = 0; s < q.Length; s++)
        {
            ExtendMatch(ref nav, q, s, q.Length - s, ref node, ref edge, ref offset, ref len, ref depth);
            EsaNode loc = nav.IsNull(edge) ? node : edge;
            sink.Add(s, len, loc.Lb, loc.Rb);
            if (len > 0)
                FollowSuffixLinkAndRescan(ref nav, q, s + len, ref node, ref edge, ref offset, ref len, ref depth);
        }
    }

    /// <summary>The same loop with the array written in place (no sink at all).</summary>
    internal static void WalkLinksArray<TNav>(ref TNav nav, ReadOnlySpan<char> q, int[] ms) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        EsaNode node = nav.Root, edge = nav.NullNode;
        int offset = 0, len = 0, depth = 0;
        for (int s = 0; s < q.Length; s++)
        {
            ExtendMatch(ref nav, q, s, q.Length - s, ref node, ref edge, ref offset, ref len, ref depth);
            ms[s] = len;
            if (len > 0)
                FollowSuffixLinkAndRescan(ref nav, q, s + len, ref node, ref edge, ref offset, ref len, ref depth);
        }
    }

    /// <summary>The same loop through an interface sink (a reference type: no specialisation).</summary>
    internal static void WalkLinksIface<TNav>(ref TNav nav, ReadOnlySpan<char> q, IMsSink sink) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        EsaNode node = nav.Root, edge = nav.NullNode;
        int offset = 0, len = 0, depth = 0;
        for (int s = 0; s < q.Length; s++)
        {
            ExtendMatch(ref nav, q, s, q.Length - s, ref node, ref edge, ref offset, ref len, ref depth);
            EsaNode loc = nav.IsNull(edge) ? node : edge;
            sink.Add(s, len, loc.Lb, loc.Rb);
            if (len > 0)
                FollowSuffixLinkAndRescan(ref nav, q, s + len, ref node, ref edge, ref offset, ref len, ref depth);
        }
    }

    internal static void ExtendMatch<TNav>(ref TNav nav, ReadOnlySpan<char> source, int start, int maxLength,
        ref EsaNode node, ref EsaNode edge, ref int edgeOffset, ref int length, ref int nodeDepth) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        while (length < maxLength)
        {
            if (!TryConsumeSymbol(ref nav, source[start + length], ref node, ref edge, ref edgeOffset, ref length, ref nodeDepth))
                return;
        }
    }

    internal static bool TryConsumeSymbol<TNav>(ref TNav nav, int symbol, ref EsaNode currentNode, ref EsaNode currentEdge,
        ref int edgeOffset, ref int currentMatchLen, ref int currentNodeDepth) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        if (!nav.IsNull(currentEdge))
        {
            if (nav.GetEdgeSymbol(currentEdge, edgeOffset) != symbol)
                return false;
            edgeOffset++;
            currentMatchLen++;
            if (edgeOffset >= nav.LengthOf(currentEdge))
            {
                currentNodeDepth += nav.LengthOf(currentEdge);
                currentNode = currentEdge;
                currentEdge = nav.NullNode;
                edgeOffset = 0;
            }
            return true;
        }
        if (!nav.TryGetChild(currentNode, symbol, out var nextChild) || nav.IsNull(nextChild))
            return false;
        currentEdge = nextChild;
        edgeOffset = 1;
        currentMatchLen++;
        if (edgeOffset >= nav.LengthOf(currentEdge))
        {
            currentNodeDepth += nav.LengthOf(currentEdge);
            currentNode = currentEdge;
            currentEdge = nav.NullNode;
            edgeOffset = 0;
        }
        return true;
    }

    internal static void FollowSuffixLinkAndRescan<TNav>(ref TNav nav, ReadOnlySpan<char> source, int sourceIndex, ref EsaNode currentNode,
        ref EsaNode currentEdge, ref int edgeOffset, ref int currentMatchLen, ref int currentNodeDepth) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        if (!nav.IsRoot(currentNode))
        {
            currentNode = nav.GetSuffixLink(currentNode);
            currentNodeDepth--;
        }
        currentMatchLen--;
        int nodeDepth = currentNodeDepth;
        int remaining = currentMatchLen - nodeDepth;
        if (remaining > 0)
        {
            int pos = sourceIndex - remaining;
            currentEdge = nav.NullNode;
            edgeOffset = 0;
            while (remaining > 0)
            {
                if (!nav.TryGetChild(currentNode, source[pos], out var nc) || nav.IsNull(nc))
                    break;
                int edgeLen = nav.LengthOf(nc);
                if (edgeLen <= remaining)
                {
                    pos += edgeLen;
                    remaining -= edgeLen;
                    currentNodeDepth += edgeLen;
                    currentNode = nc;
                }
                else
                {
                    currentEdge = nc;
                    edgeOffset = remaining;
                    remaining = 0;
                }
            }
        }
        else
        {
            currentEdge = nav.NullNode;
            edgeOffset = 0;
        }
    }

    // ------------------------------------------------------------------------------------------------ (B) the locus walk by PSI

    internal static void WalkLocus<TSink>(EsaIndex index, ref EsaNavigator nav, EsaNavigationPack pack, ReadOnlySpan<char> q, ref TSink sink)
        where TSink : struct, IMsSink
    {
        int n = index.Length;
        ChildTable child = index.Child;
        CompactLcp lcp = index.Lcp;
        LcpPyramid pyramid = pack.Pyramid;
        Buf<int> sa = pack.Sa;
        int lo = 0, hi = n, d = 0, pd = 0, pos = n, l = 0;
        bool lc = true;
        int m = q.Length;
        for (int s = 0; s < m; s++)
        {
            while (s + l < m)
            {
                int c = q[s + l];
                if (l < d)
                {
                    int sym = nav.GetEdgeSymbol(new EsaNode(lo, hi, d, 0, pos, lc), l);
                    if (sym != c) break;
                    l++;
                }
                else
                {
                    if (!nav.TryGetChild(new EsaNode(lo, hi, d, pd, pos, lc), c, out EsaNode ch)) break;
                    lo = ch.Lb; hi = ch.Rb; d = ch.Depth; pd = ch.ParentDepth; pos = ch.Pos; lc = ch.LastChild;
                    l++;
                }
            }
            sink.Add(s, l, lo, hi);
            if (l == 0) continue;
            l--;
            if (l == 0) { lo = 0; hi = n; d = 0; pd = 0; pos = n; lc = true; continue; }
            // the kernel (c2) of ADR-001 section 5 applied to the LOCUS: the interval of value t = l (already decremented) that holds Psi(lo) and Psi(hi); no explicit node, no rescan
            int a = (int)pack.Psi(lo, "ms");            // PSI of the first rank (ISA[SA[rank] + 1] in memory, the PSI section in place for a container)
            int b = lo == hi ? a : (int)pack.Psi(hi, "ms");
            pyramid.Borders(a, b, l, out int left, out int right, out int lv, out int rv);
            lo = left; hi = right - 1; pd = Math.Max(lv, rv); lc = lv > rv; pos = sa[lo];
            d = lo == hi ? n - pos + 1 : lcp[child.FirstLIndex(lo, hi, lc)];
        }
    }

    // ------------------------------------------------------------------------------------------------ (C) repeated descent

    internal static void Descent<TNav>(ref TNav nav, ReadOnlySpan<char> q, int[] ms, int from, int count) where TNav : struct, ISuffixTreeNavigator<EsaNode>
    {
        int m = q.Length;
        for (int s = from; s < from + count; s++)
        {
            EsaNode node = nav.Root;
            int len = 0;
            while (s + len < m)
            {
                if (!nav.TryGetChild(node, q[s + len], out EsaNode child) || nav.IsNull(child)) break;
                int edgeLen = nav.LengthOf(child);
                int k = 1;
                len++;
                while (k < edgeLen && s + len < m && nav.GetEdgeSymbol(child, k) == q[s + len]) { k++; len++; }
                if (k < edgeLen) break;
                node = child;
            }
            ms[s] = len;
        }
    }

    // ------------------------------------------------------------------------------------------------ the definition

    internal static int[] Brute(string text, ReadOnlySpan<char> q)
    {
        var ms = new int[q.Length];
        for (int s = 0; s < q.Length; s++)
        {
            int best = 0;
            for (int r = 0; r < text.Length; r++)
            {
                int k = 0;
                while (r + k < text.Length && s + k < q.Length && text[r + k] == q[s + k]) k++;
                if (k > best) best = k;
            }
            ms[s] = best;
        }
        return ms;
    }
}

internal sealed class MsPull : IEnumerator<int>
{
    private readonly char[] _q;
    private EsaNavigator _nav;
    private EsaNode _node, _edge;
    private int _offset, _len, _depth, _s = -1;

    internal MsPull(EsaNavigator nav, char[] q) { _nav = nav; _q = q; _node = nav.Root; _edge = nav.NullNode; }
    public int Current { get; private set; }
    object System.Collections.IEnumerator.Current => Current;
    public bool MoveNext()
    {
        if (_s >= 0 && _len > 0) MsCore.FollowSuffixLinkAndRescan(ref _nav, _q, _s + _len, ref _node, ref _edge, ref _offset, ref _len, ref _depth);
        _s++;
        if (_s >= _q.Length) return false;
        MsCore.ExtendMatch(ref _nav, _q, _s, _q.Length - _s, ref _node, ref _edge, ref _offset, ref _len, ref _depth);
        Current = _len;
        return true;
    }
    public void Reset() => throw new NotSupportedException();
    public void Dispose() { }
}

internal static class MsProbe
{
    // ================================================================================== M1 small

    internal static int SelfTest(Opts o)
    {
        int cases = o.Int("cases", 2000), seed = o.Int("seed", 1);
        var rng = new Random(seed);
        long compared = 0, diffAB = 0, diffAC = 0, diffAbrute = 0, queries = 0;
        string firstDiff = null;
        for (int c = 0; c < cases; c++)
        {
            string text = MakeText(rng, c);
            using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(text);
            EsaIndex index = tree.Index;
            EsaNavigator nav = index.CreateNavigator();
            EsaNavigationPack pack = index.Navigation;
            foreach (string q in MakeQueries(rng, text))
            {
                queries++;
                int[] brute = MsCore.Brute(text, q);
                var a = new int[q.Length]; var sa = new ArraySink { A = a };
                MsCore.WalkLinks(ref nav, q, ref sa);
                var b = new int[q.Length]; var sb = new ArraySink { A = b };
                MsCore.WalkLocus(index, ref nav, pack, q, ref sb);
                var cc = new int[q.Length];
                MsCore.Descent(ref nav, q, cc, 0, q.Length);
                for (int i = 0; i < q.Length; i++)
                {
                    compared++;
                    if (a[i] != brute[i]) { diffAbrute++; firstDiff ??= $"A vs brute: text {Short(text)} query {Short(q)} at {i}: {a[i]} vs {brute[i]}"; }
                    if (a[i] != b[i]) { diffAB++; firstDiff ??= $"A vs B: text {Short(text)} query {Short(q)} at {i}: {a[i]} vs {b[i]}"; }
                    if (a[i] != cc[i]) { diffAC++; firstDiff ??= $"A vs C: text {Short(text)} query {Short(q)} at {i}: {a[i]} vs {cc[i]}"; }
                }
            }
        }
        Out.Hdr($"M1 small: {cases} texts (seed {seed}), {queries} queries, {compared} positions compared");
        Out.Row("M1-small", "texts", cases, "count");
        Out.Row("M1-small", "queries", queries, "count");
        Out.Row("M1-small", "positions", compared, "count");
        Out.Row("M1-small", "diff A-brute", diffAbrute, "count");
        Out.Row("M1-small", "diff A-B", diffAB, "count");
        Out.Row("M1-small", "diff A-C", diffAC, "count");
        if (firstDiff != null) Out.Hdr("first difference: " + firstDiff);
        return diffAB + diffAC + diffAbrute == 0 ? 0 : 1;
    }

    private static string Short(string s) => s.Length <= 60 ? s : s[..60] + "..(" + s.Length + ")";

    /// <summary>The smallest case in which the locus walk and the production walk differ (a debugging aid of this program).</summary>
    internal static int Shrink(Opts o)
    {
        var rng = new Random(o.Int("seed", 3));
        for (int len = 2; len <= 12; len++)
            for (int t = 0; t < 20000; t++)
            {
                string text = new string(Enumerable.Range(0, len).Select(_ => (char)('a' + rng.Next(2))).ToArray());
                string q = new string(Enumerable.Range(0, len).Select(_ => (char)('a' + rng.Next(2))).ToArray());
                using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(text);
                EsaIndex index = tree.Index; EsaNavigator nav = index.CreateNavigator(); EsaNavigationPack pack = index.Navigation;
                var a = new int[q.Length]; var sa = new ArraySink { A = a }; MsCore.WalkLinks(ref nav, q, ref sa);
                var b = new int[q.Length]; var sb = new ArraySink { A = b }; MsCore.WalkLocus(index, ref nav, pack, q, ref sb);
                if (!a.SequenceEqual(b)) { Console.WriteLine($"text {text} query {q}\n A {string.Join(' ', a)}\n B {string.Join(' ', b)}\n SA {string.Join(' ', index.SuffixArray)}"); return 1; }
            }
        return 0;
    }

    internal static string MakeText(Random r, int c)
    {
        int family = c % 9;
        int n = r.Next(1, 301);
        var sb = new System.Text.StringBuilder();
        switch (family)
        {
            case 0: for (int i = 0; i < n; i++) sb.Append((char)('a' + r.Next(2))); break;
            case 1: for (int i = 0; i < n; i++) sb.Append((char)('A' + r.Next(4))); break;
            case 2: for (int i = 0; i < n; i++) sb.Append((char)('A' + r.Next(20))); break;
            case 3: sb.Append('a', n); break;
            case 4: for (int i = 0; i < n; i++) sb.Append(i % 2 == 0 ? 'a' : 'b'); break;
            case 5: // Fibonacci word
            {
                string x = "a", y = "ab";
                while (y.Length < n) { string z = y + x; x = y; y = z; }
                sb.Append(y.AsSpan(0, Math.Min(n, y.Length)));
                break;
            }
            case 6: for (int i = 0; i < n; i++) sb.Append(System.Numerics.BitOperations.PopCount((uint)i) % 2 == 0 ? 'a' : 'b'); break; // Thue-Morse
            case 7: // de Bruijn B(2, k), cut to n
            {
                int k = Math.Max(2, (int)Math.Ceiling(Math.Log2(n + 1)));
                var seq = DeBruijn(k);
                for (int i = 0; i < n; i++) sb.Append(seq[i % seq.Length] == 0 ? 'a' : 'b');
                break;
            }
            default: // repeat-rich: blocks that recur, with a few substitutions
            {
                string block = new string(Enumerable.Range(0, r.Next(3, 20)).Select(_ => (char)('A' + r.Next(4))).ToArray());
                while (sb.Length < n)
                {
                    if (r.Next(10) == 0) sb.Append((char)('A' + r.Next(4)));
                    else sb.Append(block);
                }
                sb.Length = n;
                break;
            }
        }
        return sb.ToString();
    }

    private static int[] DeBruijn(int k)
    {
        var a = new int[k * 2]; var seq = new List<int>();
        void Db(int t, int p)
        {
            if (t > k) { if (k % p == 0) for (int i = 1; i <= p; i++) seq.Add(a[i]); }
            else { a[t] = a[t - p]; Db(t + 1, p); for (int j = a[t - p] + 1; j < 2; j++) { a[t] = j; Db(t + 1, t); } }
        }
        Db(1, 1);
        return seq.ToArray();
    }

    internal static IEnumerable<string> MakeQueries(Random r, string text)
    {
        char[] alpha = text.Distinct().OrderBy(x => x).ToArray();
        int m = r.Next(1, 120);
        yield return new string(Enumerable.Range(0, m).Select(_ => alpha[r.Next(alpha.Length)]).ToArray());
        int w = Math.Min(text.Length, r.Next(1, 150));
        int at = r.Next(0, text.Length - w + 1);
        yield return new string(text.Substring(at, w).Select(ch => r.Next(100) == 0 ? alpha[r.Next(alpha.Length)] : ch).ToArray());
        yield return text;
        yield return new string(text.Reverse().ToArray());
        yield return "";
        yield return "\u0001";
    }

    // ================================================================================== M1 large, M2, M3, M4

    private static string _containerToDelete;

    private static EsaSuffixTree Build(Opts o, out byte[] text)
    {
        string file = o.Str("text"), backing = o.Str("backing", "mem");
        text = Util.LoadText(Util.DataFile(file));
        double t = Util.Now();
        EsaSuffixTree tree;
        if (backing == "file")
        {
            string work = o.Str("work", Path.Combine(Util.Dir("SEQERON_BENCH_DIR", null), "s30", "work"));
            Directory.CreateDirectory(work);
            _containerToDelete = Path.Combine(work, "ms.sesa");
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(Util.DataFile(file)), _containerToDelete, new EsaBuildOptions { Fsync = false });
            tree = SuffixIndexFactory.OpenIndex(_containerToDelete);
            Out.Hdr($"container of {file}: {text.Length} symbols built and opened in {Util.Now() - t:F1} s ({new FileInfo(_containerToDelete).Length / 1e6:F0} MB); RssAnon {Util.RssAnonMb():F0} MB");
        }
        else
        {
            tree = Util.BuildIndex(text);
            Out.Hdr($"index of {file}: {text.Length} symbols built in {Util.Now() - t:F1} s; RssAnon {Util.RssAnonMb():F0} MB");
        }
        EsaIndex index = tree.Index;
        t = Util.Now();
        _ = index.Navigation; // the navigation pack (ISA or PSI in place, and the LCP pyramid) outside the timed region
        Out.Hdr($"navigation pack built in {Util.Now() - t:F1} s; RssAnon {Util.RssAnonMb():F0} MB; backing {backing}");
        return tree;
    }

    private static void Cleanup() { if (_containerToDelete != null) { try { File.Delete(_containerToDelete); } catch { } } }

    internal static int Large(Opts o)
    {
        string file = o.Str("text");
        int reps = o.Int("reps", 5), m = o.Int("m", 2_000_000), mSmall = o.Int("m-desc01", 200_000), dmain = o.Int("dm", m);
        using EsaSuffixTree tree = Build(o, out byte[] text);
        EsaIndex index = tree.Index;
        EsaNavigator nav = index.CreateNavigator();
        EsaNavigationPack pack = index.Navigation;
        string tag = (file.Contains("100m") ? "1e8" : "1e7") + "-" + o.Str("backing", "mem");
        int bad = 0;
        var kinds = new (string name, char[] q, int dm)[]
        {
            ("random", Util.RandomQuery(m, 1), dmain),
            ("div1", Util.DivergedWindow(text, m, 0.01, 2, out _), dmain),
            ("div01", Util.DivergedWindow(text, m, 0.001, 3, out _), mSmall),
        };
        Out.Hdr($"queries: random (seed 1), window with 1 % substitutions (seed 2), with 0.1 % (seed 3), {m} symbols; repeated descent on the first {dmain} starts of the first two and the first {mSmall} of the 0.1 % query; reps {reps} after 2 warm-up rounds");
        foreach (var (name, q, dm) in kinds)
        {
            var a = new int[q.Length]; var b = new int[q.Length]; var c = new int[q.Length];
            char[] qs = q;
            // ---- M1 large: equality
            var sa = new ArraySink { A = a }; MsCore.WalkLinks(ref nav, qs, ref sa);
            var sb = new ArraySink { A = b }; MsCore.WalkLocus(index, ref nav, pack, qs, ref sb);
            MsCore.Descent(ref nav, qs, c, 0, dm);
            long dAB = 0, dAC = 0;
            for (int i = 0; i < q.Length; i++) if (a[i] != b[i]) dAB++;
            for (int i = 0; i < dm; i++) if (a[i] != c[i]) dAC++;
            double mean = a.Average(x => (double)x);
            Out.Row($"M1-large-{tag}", $"{name} positions A-B", q.Length, "count");
            Out.Row($"M1-large-{tag}", $"{name} positions A-C", dm, "count");
            Out.Row($"M1-large-{tag}", $"{name} diff A-B", dAB, "count");
            Out.Row($"M1-large-{tag}", $"{name} diff A-C", dAC, "count");
            Out.Row($"M2-{tag}", $"{name} mean ms", mean, "symbols");
            bad += (int)(dAB + dAC);
            // ---- timing: A, B, C, A (null) alternately
            var tA = new List<double>(); var tB = new List<double>(); var tC = new List<double>(); var tA2 = new List<double>();
            for (int round = reps > 0 ? -2 : 0; round < reps; round++) // reps = 0: the equality checks only (row M1, the extra run), no timing
            {
                double x1 = Util.Seconds(() => { var s = new ArraySink { A = a }; MsCore.WalkLinks(ref nav, qs, ref s); });
                double x2 = Util.Seconds(() => { var s = new ArraySink { A = b }; MsCore.WalkLocus(index, ref nav, pack, qs, ref s); });
                double x3 = Util.Seconds(() => MsCore.Descent(ref nav, qs, c, 0, dm));
                double x4 = Util.Seconds(() => { var s = new ArraySink { A = a }; MsCore.WalkLinks(ref nav, qs, ref s); });
                if (round >= 0) { tA.Add(x1 / q.Length * 1e9); tB.Add(x2 / q.Length * 1e9); tC.Add(x3 / dm * 1e9); tA2.Add(x4 / q.Length * 1e9); }
            }
            if (reps > 0)
            {
            Out.Row($"M2-{tag}", $"{name} A links ns/symbol", Util.Median(tA), "ns", Util.Range(tA));
            Out.Row($"M2-{tag}", $"{name} B locus ns/symbol", Util.Median(tB), "ns", Util.Range(tB));
            Out.Row($"M2-{tag}", $"{name} C descent ns/symbol", Util.Median(tC), "ns", Util.Range(tC) + $" on {dm} starts");
            Out.Row($"M2-{tag}", $"{name} A' links ns/symbol (null)", Util.Median(tA2), "ns", Util.Range(tA2));
            Out.Row($"M2-{tag}", $"{name} C/A", Util.Median(tC) / Util.Median(tA), "ratio", "descent time over suffix-link time");
            Out.Row($"M2-{tag}", $"{name} null A'/A", Util.Median(tA2) / Util.Median(tA), "ratio");
            Out.Row($"M3-{tag}", $"{name} A/B", Util.Median(tA) / Util.Median(tB), "ratio", "production links over locus walk");
            Out.Row($"M4-{tag}", $"{name} A rate", 1e3 / Util.Median(tA), "M symbols/s");
            Out.Row($"M4-{tag}", $"{name} B rate", 1e3 / Util.Median(tB), "M symbols/s");
            Out.Row($"M4-{tag}", $"{name} A time of 3e9 symbols", Util.Median(tA) * 3e9 / 1e9 / 3600, "h");
            // the public production call on the same query (anchors with an unreachable minimum length: only the matching-statistics walk runs)
            string qstr = new string(q);
            var tP = new List<double>();
            for (int round = -1; round < Math.Min(reps, 3); round++)
            {
                double x = Util.Seconds(() => tree.FindExactMatchAnchors(qstr, int.MaxValue));
                if (round >= 0) tP.Add(x / q.Length * 1e9);
            }
            Out.Row($"M2-{tag}", $"{name} public anchors walk ns/symbol", Util.Median(tP), "ns", Util.Range(tP) + " (end-indexed walk of the production code, minLength = int.MaxValue)");
            }
        }
        Out.Row($"M1-large-{tag}", "differences in all", bad, "count");
        Out.Row($"M2-{tag}", "RssAnon at the end", Util.RssAnonMb(), "MB");
        Cleanup();
        return bad == 0 ? 0 : 1;
    }

    // ================================================================================== M5 the forms of the result

    internal static int Forms(Opts o)
    {
        string file = o.Str("text");
        int reps = o.Int("reps", 7), m = o.Int("m", 2_000_000);
        using EsaSuffixTree tree = Build(o, out byte[] text);
        EsaIndex index = tree.Index;
        EsaNavigator nav = index.CreateNavigator();
        char[] q = Util.DivergedWindow(text, m, 0.01, 2, out _);
        var arr = new int[m];
        var t1 = new List<double>(); var t2 = new List<double>(); var t3 = new List<double>(); var t4 = new List<double>();
        long guard = 0;
        for (int round = -2; round < reps; round++)
        {
            double x1 = Util.Seconds(() => MsCore.WalkLinksArray(ref nav, q, arr));
            double x2 = Util.Seconds(() => { var s = new SumSink(); MsCore.WalkLinks(ref nav, q, ref s); guard += s.Sum; });
            double x3 = Util.Seconds(() => { var s = new IfaceSink(); MsCore.WalkLinksIface(ref nav, q, s); guard += s.Sum; });
            double x4 = Util.Seconds(() => { using var p = new MsPull(nav, q); long sum = 0; while (p.MoveNext()) sum += p.Current; guard += sum; });
            if (round >= 0) { t1.Add(x1 / m * 1e9); t2.Add(x2 / m * 1e9); t3.Add(x3 / m * 1e9); t4.Add(x4 / m * 1e9); }
        }
        string tag = (file.Contains("100m") ? "1e8" : "1e7") + "-" + o.Str("backing", "mem");
        Out.Row($"M5-{tag}", "1 array the caller owns (no sink) ns/symbol", Util.Median(t1), "ns", Util.Range(t1));
        Out.Row($"M5-{tag}", "2 struct sink (generic) ns/symbol", Util.Median(t2), "ns", Util.Range(t2));
        Out.Row($"M5-{tag}", "3 interface sink ns/symbol", Util.Median(t3), "ns", Util.Range(t3));
        Out.Row($"M5-{tag}", "4 pull (IEnumerator) ns/symbol", Util.Median(t4), "ns", Util.Range(t4));
        Out.Row($"M5-{tag}", "2/1", Util.Median(t2) / Util.Median(t1), "ratio", "struct sink over array fill; rule: <= 1.05");
        Out.Row($"M5-{tag}", "3/1", Util.Median(t3) / Util.Median(t1), "ratio");
        Out.Row($"M5-{tag}", "4/1", Util.Median(t4) / Util.Median(t1), "ratio");
        Out.Row($"M5-{tag}", "bytes of an int[] ms for 1e7 / 1e8 / 3e9 query symbols", "4.0e7 / 4.0e8 / 1.2e10", "bytes", "arithmetic: 4 bytes per symbol (8 with long)");
        Out.Hdr("checksum guard " + guard);
        Cleanup();
        return 0;
    }

    // ================================================================================== M7 reads

    internal static int Reads(Opts o)
    {
        string file = o.Str("text");
        int nReads = o.Int("reads", 20000), reps = o.Int("reps", 5), len = o.Int("len", 150), minLen = o.Int("minlen", 19), threads = o.Int("threads", 4);
        using EsaSuffixTree tree = Build(o, out byte[] text);
        EsaIndex index = tree.Index;
        EsaNavigator nav = index.CreateNavigator();
        EsaNavigationPack pack = index.Navigation;
        var reads = new char[nReads][];
        var strs = new string[nReads];
        for (int i = 0; i < nReads; i++)
        {
            reads[i] = Util.DivergedWindow(text, len, 0.01, 1000 + i, out _);
            strs[i] = new string(reads[i]);
        }
        string tag = (file.Contains("100m") ? "1e8" : "1e7") + "-" + o.Str("backing", "mem");
        long hitsA = 0, hitsB = 0, hitsC = 0, smemB = 0, smemA = 0;
        var lists = new List<double>[5]; for (int i = 0; i < 5; i++) lists[i] = new();
        for (int round = -1; round < reps; round++)
        {
            long ha = 0, hb = 0, hc = 0, sb = 0, sa = 0;
            double a = Util.Seconds(() => { foreach (string s in strs) ha += tree.FindMaximalExactMatches(s, minLen).Count; });
            double b = Util.Seconds(() => { foreach (string s in strs) hb += tree.FindExactMatchAnchors(s, minLen).Count; });
            double c = Util.Seconds(() => { foreach (char[] r in reads) { var s = new SmemSink { MinLen = minLen }; MsCore.WalkLocus(index, ref nav, pack, r, ref s); sb += s.Count; hc += s.Hits; } });
            double d = Util.Seconds(() => { foreach (char[] r in reads) { var s = new SmemSink { MinLen = minLen }; MsCore.WalkLinks(ref nav, r, ref s); sa += s.Count; } });
            if (round >= 0) { lists[0].Add(a); lists[1].Add(b); lists[2].Add(c); lists[3].Add(d); }
            hitsA = ha; hitsB = hb; hitsC = hc; smemB = sb; smemA = sa;
        }
        Out.Row($"M7-{tag}", "(a) production MEM (minLength 19) reads/s/thread", nReads / Util.Median(lists[0]), "reads/s", Util.Range(lists[0].Select(x => nReads / x).ToList()));
        Out.Row($"M7-{tag}", "(b) production anchors reads/s/thread", nReads / Util.Median(lists[1]), "reads/s");
        Out.Row($"M7-{tag}", "(c) locus walk + SMEM rule reads/s/thread", nReads / Util.Median(lists[2]), "reads/s", Util.Range(lists[2].Select(x => nReads / x).ToList()));
        Out.Row($"M7-{tag}", "(d) link walk + SMEM rule reads/s/thread", nReads / Util.Median(lists[3]), "reads/s");
        Out.Row($"M7-{tag}", "(c)/(a)", Util.Median(lists[0]) / Util.Median(lists[2]), "ratio", "speed of the SMEM rule over production MEM");
        Out.Row($"M7-{tag}", "MEMs per read (a)", hitsA / (double)nReads, "count");
        Out.Row($"M7-{tag}", "anchors per read (b)", hitsB / (double)nReads, "count");
        Out.Row($"M7-{tag}", "SMEMs per read (c) / (d)", $"{smemB / (double)nReads:F2} / {smemA / (double)nReads:F2}", "count", $"occurrences per read {hitsC / (double)nReads:F2}");
        foreach (var variant in new[] { "a", "c" })
        {
            var tt = new List<double>();
            for (int round = -1; round < reps; round++)
            {
                double x = Util.Seconds(() =>
                {
                    var ths = new Thread[threads];
                    for (int t = 0; t < threads; t++)
                    {
                        int tid = t;
                        ths[t] = new Thread(() =>
                        {
                            EsaNavigator tnav = nav;
                            long sink = 0;
                            for (int i = tid; i < nReads; i += threads)
                            {
                                if (variant == "a") sink += tree.FindMaximalExactMatches(strs[i], minLen).Count;
                                else { var s = new SmemSink { MinLen = minLen }; MsCore.WalkLocus(index, ref tnav, pack, reads[i], ref s); sink += s.Count; }
                            }
                            GC.KeepAlive(sink);
                        });
                        ths[t].Start();
                    }
                    foreach (var th in ths) th.Join();
                });
                if (round >= 0) tt.Add(x);
            }
            Out.Row($"M7-{tag}", $"({variant}) reads/s at {threads} threads (all)", nReads / Util.Median(tt), "reads/s", Util.Range(tt.Select(x => nReads / x).ToList()));
        }
        Out.Row($"M7-{tag}", "RssAnon at the end", Util.RssAnonMb(), "MB");
        Cleanup();
        return 0;
    }
}
